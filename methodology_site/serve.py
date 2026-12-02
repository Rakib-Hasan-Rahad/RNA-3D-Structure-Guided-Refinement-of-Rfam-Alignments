#!/usr/bin/env python3
"""Local server for the RfamAlign3D methodology workflow site (Python 3 standard library only).

    python3 serve.py                 # http://127.0.0.1:8790/
    python3 serve.py --port 8791 --repo ../RfamAlign3D

Serves the site and, read-only, the project files it documents:
  /f/repo/<path>     raw file from the RfamAlign3D repository (default ../RfamAlign3D)
  /f/stages/<path>   intermediate Step 2 stage files kept in this folder (data/step2_stages/)
JSON API (all read-only, paths are "repo:<path>" or "stages:<path>"):
  /api/meta?path=           size, type, modified time
  /api/ls?path=             directory listing
  /api/table?path=&offset=&limit=&q=&where=col:value[|value]  TSV/CSV (.gz ok): header + matching rows
  /api/text?path=&max=&q=   text preview (.gz decompressed); with q only matching lines (grep)
  /api/xlsx?path=&sheet=&limit=   sheets and first rows of an .xlsx workbook
  /api/sql?q=               SELECT on outputs/05_results/step2_r8/rfamalign3d.sqlite, opened read-only
Binds to 127.0.0.1 only. No file is ever written.
"""
import argparse
import csv
import gzip
import io
import json
import mimetypes
import os
import re
import sqlite3
import sys
import time
import urllib.parse
import webbrowser
import zipfile
import xml.etree.ElementTree as ET
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(1 << 30)
ROOTS = {}
DB_REL = "outputs/05_results/step2_r8/rfamalign3d.sqlite"


def resolve(vpath):
    """'repo:outputs/x.tsv' -> absolute path inside that root (no escaping the root)."""
    if ":" not in vpath:
        raise ValueError("path must start with repo: or stages:")
    root_key, rel = vpath.split(":", 1)
    root = ROOTS.get(root_key)
    if root is None:
        raise ValueError(f"unknown root {root_key}")
    full = os.path.realpath(os.path.join(root, rel.lstrip("/")))
    if full != root and not full.startswith(root + os.sep):
        raise ValueError("path outside root")
    if not os.path.exists(full):
        raise FileNotFoundError(vpath)
    return full


def opener(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "r", encoding="utf-8", errors="replace", newline="")


def api_meta(qs):
    p = resolve(qs["path"])
    st = os.stat(p)
    return {"path": qs["path"], "bytes": st.st_size, "is_dir": os.path.isdir(p),
            "modified": time.strftime("%Y-%m-%d %H:%M", time.localtime(st.st_mtime))}


def api_ls(qs):
    p = resolve(qs["path"])
    if not os.path.isdir(p):
        raise ValueError("not a directory")
    items = []
    names = sorted(os.listdir(p), key=lambda n: (not os.path.isdir(os.path.join(p, n)), n.lower()))
    for n in names:
        if n.startswith(".") or n == "__pycache__":
            continue
        fp = os.path.join(p, n)
        try:
            st = os.stat(fp)
        except OSError:
            continue
        items.append({"name": n, "dir": os.path.isdir(fp), "bytes": st.st_size,
                      "modified": time.strftime("%Y-%m-%d", time.localtime(st.st_mtime))})
    limit = int(qs.get("limit", 2000))
    return {"path": qs["path"], "total": len(items), "items": items[:limit]}


def api_table(qs):
    p = resolve(qs["path"])
    offset = max(0, int(qs.get("offset", 0)))
    limit = min(2000, max(1, int(qs.get("limit", 100))))
    q = qs.get("q", "").strip(" \r\n").lower()
    where = qs.get("where", "")
    delim = "," if re.search(r"\.csv(\.gz)?$", p) else "\t"
    t0 = time.time()
    with opener(p) as f:
        r = csv.reader(f, delimiter=delim)
        header = next(r, [])
        wcol, wval = None, None
        if where and ":" in where:
            c, wval = where.split(":", 1)
            wcol = header.index(c) if c in header else None
        rows, matched, scanned, truncated = [], 0, 0, False
        for row in r:
            scanned += 1
            if wcol is not None and (wcol >= len(row) or row[wcol] not in wval.split("|")):
                continue
            if q and q not in "\t".join(row).lower():
                continue
            if offset <= matched < offset + limit:
                rows.append(row)
            matched += 1
            if time.time() - t0 > 20:
                truncated = True
                break
    return {"path": qs["path"], "header": header, "rows": rows, "offset": offset, "matched": matched,
            "total": scanned, "filtered": bool(q or wcol is not None), "truncated": truncated}


def api_text(qs):
    p = resolve(qs["path"])
    mx = min(4_000_000, int(qs.get("max", 400_000)))
    q = qs.get("q", "").strip(" \r\n").lower()
    if q:
        out, n, pending = [], 0, 0
        lim = int(qs.get("limit", 200))
        after = min(200, int(qs.get("after", 0)))
        plain = qs.get("plain") == "1"
        stop = qs.get("first") == "1"
        with opener(p) as f:
            for i, line in enumerate(f, 1):
                if pending:
                    out.append(line.rstrip() if plain else f"{i}: {line.rstrip()}")
                    pending -= 1
                    if not pending and stop and len(out) and n >= lim:
                        break
                    continue
                if q in line.lower():
                    n += 1
                    if n <= lim:
                        out.append(line.rstrip() if plain else f"{i}: {line.rstrip()}")
                        pending = after
                    elif stop:
                        break
                if stop and n >= lim and not pending:
                    break
        return {"path": qs["path"], "text": "\n".join(out), "matches": n, "truncated": n > lim}
    size = os.path.getsize(p)
    if qs.get("start"):
        start, count = max(1, int(qs["start"])), min(2000, int(qs.get("count", 40)))
        out = []
        with opener(p) as f:
            for i, line in enumerate(f, 1):
                if i >= start:
                    out.append(line.rstrip("\n"))
                if len(out) >= count:
                    break
        return {"path": qs["path"], "text": "\n".join(out), "truncated": False, "bytes": size}
    with opener(p) as f:
        txt = f.read(mx + 1)
    return {"path": qs["path"], "text": txt[:mx], "truncated": len(txt) > mx, "bytes": size}


NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
      "pr": "http://schemas.openxmlformats.org/package/2006/relationships"}


def col_index(ref):
    letters = re.match(r"[A-Z]+", ref).group(0)
    n = 0
    for ch in letters:
        n = n * 26 + ord(ch) - 64
    return n - 1


def api_xlsx(qs):
    p = resolve(qs["path"])
    limit = min(2000, int(qs.get("limit", 300)))
    with zipfile.ZipFile(p) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = {r.get("Id"): r.get("Target") for r in rels.findall("pr:Relationship", NS)}
        sheets = []
        for s in wb.find("m:sheets", NS):
            rid = s.get("{%s}id" % NS["r"])
            t = target[rid].lstrip("/")
            sheets.append((s.get("name"), t if t.startswith("xl/") else "xl/" + t))
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
                shared.append("".join(t.text or "" for t in si.iter("{%s}t" % NS["m"])))
        name = qs.get("sheet") or sheets[0][0]
        path = dict(sheets)[name]
        rows, total = [], 0
        for ev, el in ET.iterparse(io.BytesIO(z.read(path))):
            if el.tag != "{%s}row" % NS["m"]:
                continue
            total += 1
            if len(rows) <= limit:
                vals = {}
                for c in el.findall("m:c", NS):
                    t = c.get("t")
                    v = c.find("m:v", NS)
                    if t == "s" and v is not None:
                        val = shared[int(v.text)]
                    elif t == "inlineStr":
                        val = "".join(x.text or "" for x in c.iter("{%s}t" % NS["m"]))
                    else:
                        val = v.text if v is not None else ""
                    vals[col_index(c.get("r"))] = val
                width = max(vals) + 1 if vals else 0
                rows.append([vals.get(i, "") for i in range(width)])
            el.clear()
    header = rows[0] if rows else []
    return {"path": qs["path"], "sheets": [s for s, _ in sheets], "sheet": name, "header": header,
            "rows": rows[1:limit + 1], "total": max(0, total - 1), "matched": max(0, total - 1), "offset": 0}


def api_sql(qs):
    q = qs.get("q", "").strip().rstrip(";")
    if not re.match(r"(?is)^\s*(select|with|pragma\s+table_info)\b", q) or ";" in q:
        raise ValueError("only a single SELECT / WITH / PRAGMA table_info statement is allowed")
    db = resolve("repo:" + DB_REL)
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    deadline = time.time() + 15
    con.set_progress_handler(lambda: 1 if time.time() > deadline else 0, 10000)
    try:
        cur = con.execute(q)
        header = [d[0] for d in cur.description or []]
        rows = cur.fetchmany(1001)
    finally:
        con.close()
    return {"header": header, "rows": [["" if v is None else v for v in r] for r in rows[:1000]],
            "truncated": len(rows) > 1000, "matched": len(rows[:1000]), "total": len(rows[:1000]), "offset": 0}


def api_tar(qs):
    """List an archive's members, or read the first lines of one member (read-only, stops early)."""
    import tarfile
    p = resolve(qs["path"])
    member = qs.get("member")
    lines = min(400, int(qs.get("lines", 20)))
    out = []
    with tarfile.open(p, "r|*") as t:
        for m in t:
            if member:
                if m.name == member or m.name.endswith("/" + member):
                    f = t.extractfile(m)
                    txt = []
                    for _ in range(lines):
                        b = f.readline()
                        if not b:
                            break
                        txt.append(b.decode("utf-8", "replace").rstrip("\n"))
                    return {"path": qs["path"], "member": m.name, "size": m.size, "text": "\n".join(txt)}
                continue
            out.append({"name": m.name, "size": m.size, "dir": m.isdir()})
            if len(out) >= int(qs.get("limit", 300)):
                break
    if member:
        raise FileNotFoundError(member)
    return {"path": qs["path"], "members": out}


API = {"tar": api_tar, "meta": api_meta, "ls": api_ls, "table": api_table, "text": api_text, "xlsx": api_xlsx, "sql": api_sql}


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=HERE, **kw)

    def log_message(self, fmt, *args):
        pass

    def end_headers(self):
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def send_json(self, obj, code=200):
        body = json.dumps(obj, default=str).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_POST(self):
        self.send_error(405)

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        if u.path.startswith("/api/"):
            name = u.path[5:]
            qs = {k: v[-1] for k, v in urllib.parse.parse_qs(u.query).items()}
            fn = API.get(name)
            if not fn:
                return self.send_json({"error": "unknown endpoint"}, 404)
            try:
                return self.send_json(fn(qs))
            except FileNotFoundError as e:
                return self.send_json({"error": f"file not found: {e}"}, 404)
            except Exception as e:  # noqa: BLE001 - report to the page
                return self.send_json({"error": f"{type(e).__name__}: {e}"}, 400)
        if u.path.startswith("/f/"):
            parts = urllib.parse.unquote(u.path[3:]).split("/", 1)
            try:
                full = resolve(f"{parts[0]}:{parts[1] if len(parts) > 1 else ''}")
            except Exception:
                return self.send_error(404)
            if os.path.isdir(full):
                return self.send_error(404)
            ctype = mimetypes.guess_type(full)[0] or "application/octet-stream"
            if re.search(r"\.(tsv|sto|aln|diff|md|yaml|yml|ct|mca|log|sha256|txt|pdb|cif|py|stdout|stderr|tsv\.gz)$", full):
                ctype = "text/plain; charset=utf-8" if not full.endswith(".gz") else "application/gzip"
            st = os.stat(full)
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(st.st_size))
            if "download" in u.query:
                self.send_header("Content-Disposition", f'attachment; filename="{os.path.basename(full)}"')
            self.end_headers()
            with open(full, "rb") as fh:
                while True:
                    b = fh.read(1 << 20)
                    if not b:
                        break
                    self.wfile.write(b)
            return
        return super().do_GET()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8793)
    ap.add_argument("--repo", default=os.path.join(HERE, ".."))
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    ROOTS["repo"] = os.path.realpath(a.repo)
    ROOTS["stages"] = os.path.realpath(os.path.join(HERE, "data", "step2_stages"))
    if not os.path.isdir(ROOTS["repo"]):
        sys.exit(f"repository not found: {ROOTS['repo']} (use --repo)")
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    url = f"http://127.0.0.1:{a.port}/"
    print(f"Rfam3DRealign methodology site: {url}\n  repository: {ROOTS['repo']}\n  Ctrl+C to stop")
    if not a.no_browser:
        try:
            webbrowser.open(url)
        except Exception:
            pass
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
