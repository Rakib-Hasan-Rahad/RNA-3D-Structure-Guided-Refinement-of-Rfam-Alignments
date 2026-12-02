/* RfamAlign3D methodology site: rendering, file viewer, pair tracer, explorer, SQL console. No dependencies. */
(function () {
"use strict";
const S = window.SITE;
let FACTS = {}, FILES = {}, PAIRS = [];
const $ = (sel, el) => (el || document).querySelector(sel);
const esc = s => String(s == null ? "" : s).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmt = n => (typeof n === "number" ? n.toLocaleString("en-US") : n);
const kb = b => b == null ? "" : b < 1024 ? b + " B" : b < 1048576 ? (b / 1024).toFixed(1) + " KB" : b < 1073741824 ? (b / 1048576).toFixed(1) + " MB" : (b / 1073741824).toFixed(2) + " GB";
const base = p => p.split(":").pop().split("/").filter(Boolean).pop() || p;
const rawUrl = p => "/f/" + p.replace(":", "/").split("/").map(encodeURIComponent).join("/");
const api = async (name, params) => {
  const r = await fetch("/api/" + name + "?" + new URLSearchParams(params));
  const j = await r.json();
  if (j.error) throw new Error(j.error);
  return j;
};

/* ---------- numbers from facts.json: {{a.b.c}} and {{a.b|pct}} ---------- */
function getPath(obj, path) {
  let cur = obj;
  for (const k of path.split(".")) {
    if (cur == null) return undefined;
    cur = cur[k];
  }
  return cur;
}
function fill(text) {
  return String(text).replace(/\{\{([^}|]+?)(?:\|(pct))?\}\}/g, (m, p, f) => {
    // keys may contain '|' (e.g. whole_chain_hits.yes|genome_assembly); try the longest match first
    let v = getPath(FACTS, p);
    if (v === undefined && f) { v = getPath(FACTS, p + "|" + f); f = null; }
    if (v === undefined) return "…";
    if (f === "pct") return (100 * v).toFixed(1) + "%";
    return fmt(v);
  }).replace(/\{\{([^}]+)\}\}/g, (m, p) => { const v = getPath(FACTS, p); return v === undefined ? "…" : fmt(v); });
}

/* ---------- theme ---------- */
function initTheme() {
  let t = null;
  try { t = localStorage.getItem("ra3d-theme"); } catch (e) {}
  if (t) document.documentElement.dataset.theme = t;
  $("#theme").onclick = () => {
    const dark = document.documentElement.dataset.theme ? document.documentElement.dataset.theme === "dark" : matchMedia("(prefers-color-scheme: dark)").matches;
    const nt = dark ? "light" : "dark";
    document.documentElement.dataset.theme = nt;
    try { localStorage.setItem("ra3d-theme", nt); } catch (e) {}
  };
}

/* ---------- sidebar ---------- */
function nav() {
  const h = [];
  h.push(`<a href="#/" data-r="">Overview</a>`);
  for (const g of S.groups) {
    h.push(`<div class="navg">${esc(g.title)}</div>`);
    for (const s of S.steps.filter(x => x.group === g.id)) h.push(`<a href="#/step/${s.id}" data-r="step/${s.id}"><span class="num">${esc(s.num)}</span>${esc(s.title)}</a>`);
  }
  h.push(`<div class="navg">Explore the data</div>`);
  h.push(`<a href="#/trace" data-r="trace"><span class="num">⇢</span>Trace one pair through every step</a>`);
  h.push(`<a href="#/files" data-r="files"><span class="num">▤</span>File explorer</a>`);
  h.push(`<a href="#/sql" data-r="sql"><span class="num">⌗</span>Query the study database</a>`);
  h.push(`<div class="navg">Reference</div>`);
  for (const [d, t] of [["METHODS", "Methods (repository)"], ["DECISIONS", "Decisions and revisions"], ["LIMITATIONS", "Limitations"], ["DATA_DICTIONARY", "Data dictionary"], ["REPRODUCE", "Reproduce"]])
    h.push(`<a href="#/doc/${d}" data-r="doc/${d}"><span class="num">¶</span>${t}</a>`);
  h.push(`<a href="#/glossary" data-r="glossary"><span class="num">≡</span>Glossary</a>`);
  $("#nav").innerHTML = h.join("");
}
function markNav(r) {
  document.querySelectorAll("#nav a").forEach(a => a.classList.toggle("on", a.dataset.r === r || (r.startsWith(a.dataset.r + "/") && a.dataset.r)));
}

/* ---------- search over the narrative ---------- */
function initSearch() {
  const inp = $("#q"), out = $("#qres");
  const idx = [];
  for (const s of S.steps) {
    idx.push({ t: `${s.num} ${s.title}`, h: `#/step/${s.id}`, x: (s.title + " " + s.summary).toLowerCase() });
    s.tasks.forEach((k, i) => idx.push({ t: `${s.num} · ${k.t}`, h: `#/step/${s.id}/${i}`, x: [k.t, k.what, k.why, (k.how || []).join(" "), (k.ex || []).map(e => e.text).join(" ")].join(" ").toLowerCase() }));
    const io = ioOf(s);
    [...io.inputs, ...io.outputs].forEach(f => idx.push({ t: base(f.p), h: `#/step/${s.id}`, x: [f.p, f.d, f.why || "", (f.use || []).join(" ")].join(" ").toLowerCase(), file: f.p }));
    s.scripts.forEach(f => idx.push({ t: base(f[0]), h: `#/step/${s.id}`, x: (f[0] + " " + f[1]).toLowerCase(), file: f[0] }));
  }
  inp.oninput = () => {
    const q = inp.value.trim().toLowerCase();
    if (q.length < 2) { out.innerHTML = ""; out.hidden = true; return; }
    const hits = idx.filter(e => q.split(/\s+/).every(w => e.x.includes(w))).slice(0, 14);
    out.hidden = false;
    out.innerHTML = hits.length ? hits.map(e => `<a href="${e.h}">${esc(e.t)}${e.file ? `<small>${esc(e.file)}</small>` : ""}</a>`).join("") : `<div class="muted pad">No match</div>`;
  };
  out.onclick = () => { out.hidden = true; inp.value = ""; };
}

/* ---------- small components ---------- */
function fileMeta(p) {
  const m = FILES[p];
  if (!m) return "";
  if (m.dir) return `folder · ${fmt(m.entries)} items`;
  const parts = [kb(m.bytes)];
  if (m.rows != null) parts.push(`${fmt(m.rows)} rows`);
  if (m.columns) parts.push(`${m.columns.length} columns`);
  return parts.join(" · ");
}
function fileCard(p, desc) {
  const m = FILES[p] || {};
  const cols = m.columns ? `<details class="cols"><summary>Columns (${m.columns.length})</summary><div>${m.columns.map(c => `<code>${esc(c)}</code>`).join(" ")}</div></details>` : "";
  return `<div class="fcard">
    <div class="fhead"><span class="ficon">${icon(p, m)}</span><div><div class="fname">${esc(base(p))}</div><div class="fpath">${esc(p.replace(/^repo:/, "RfamAlign3D/").replace(/^stages:/, "step2 stage files/"))}</div></div></div>
    <div class="fdesc">${desc ? fill(desc) : ""}</div>
    <div class="fmeta">${fileMeta(p)}</div>${cols}
    <div class="fbtn"><button class="btn" data-open="${esc(p)}">${m.dir ? "Browse" : "Preview"}</button>${m.dir ? "" : `<a class="btn ghost" href="${rawUrl(p)}" target="_blank" rel="noopener">Raw</a><a class="btn ghost" href="${rawUrl(p)}?download" download>Download</a>`}</div>
  </div>`;
}
function icon(p, m) {
  if (m && m.dir) return "📁";
  if (/\.(tsv|csv)(\.gz)?$/.test(p)) return "▦";
  if (/\.xlsx$/.test(p)) return "▦";
  if (/\.(png|jpg|svg)$/.test(p)) return "▨";
  if (/\.pdf$/.test(p)) return "▤";
  if (/\.py$/.test(p)) return "λ";
  if (/\.json/.test(p)) return "{}";
  return "≣";
}
function bars(rows, opts = {}) {
  const max = Math.max(...rows.map(r => r[1]), 1);
  return `<div class="bars ${opts.stacked ? "stacked" : ""}">${rows.map(([l, v, extra]) => `<div class="bar" title="${esc(l)}: ${fmt(v)}${extra ? " — " + esc(extra) : ""}" ${opts.click ? `data-q="${esc(opts.click(l))}" data-file="${esc(opts.file)}"` : ""}>
      <div class="bl">${esc(l)}</div><div class="bt"><div class="bf ${opts.cls || ""}" style="width:${Math.max(0.6, 100 * v / max)}%"></div></div><div class="bv">${fmt(v)}</div></div>`).join("")}</div>`;
}

/* ---------- overview ---------- */
function pageOverview() {
  const F = FACTS.funnel || {};
  const steps = S.steps.map(s => `<a class="pstep ${s.group}" href="#/step/${s.id}"><b>${esc(s.num)}</b><span>${esc(s.title)}</span><i>${esc(s.tag)}</i></a>`).join(`<span class="parrow">→</span>`);
  const funnel = (title, rows, note) => `<div class="card"><h3>${title}</h3>${bars(rows || [], { cls: "acc", stacked: true })}<p class="muted small">${note}</p></div>`;
  return `<section class="hero">
      <h1>${esc(S.title)}</h1>
      <p class="lede">${esc(S.subtitle)}. Each step lists its inputs, the script that ran, every output file (click to open it), and each task with <b>what</b> was done, <b>why</b> it was done that way, and a <b>real example</b> from the data.</p>
      <div class="kpis">
        ${kpi(FACTS.step1 && FACTS.step1.families, "Rfam 15.1 families searched")}
        ${kpi(FACTS.chain_review && FACTS.chain_review.rows, "chain intervals reviewed")}
        ${kpi(FACTS.staged_files, "verified natural chains used")}
        ${kpi(FACTS.pairs && FACTS.pairs.n, "pairs run with STAR3D")}
        ${kpi(FACTS.step3 && FACTS.step3.status && FACTS.step3.status.valid_alignment, "aligned pairs (analysis-ready)")}
      </div>
    </section>
    <section><h2>The pipeline</h2><p class="muted">Each step reads only the frozen outputs of the previous one and writes to its own folder under <code>outputs/</code>. Click a step.</p><div class="pipe">${steps}</div></section>
    <section><h2>From 4,227 families to the analysis-ready cohort</h2><p class="muted">Counts are computed from the output files by <code>build_site.py</code>. Hover a bar for the exact number.</p>
      <div class="grid3">
        ${funnel("Families", F.families, "Family outcomes: <code>family_status.tsv</code>.")}
        ${funnel("PDB chains", F.chains, "Per-chain decisions: <code>chain_review.tsv</code>.")}
        ${funnel("Pairs", F.pairs, "Every combination considered: <code>pair_candidates.tsv</code>.")}
      </div></section>
    <section class="grid2">
      <div class="card"><h3>How to use this site</h3><ul class="tight">
        <li><b>Steps</b> (left): purpose, inputs → scripts → outputs, key numbers, tasks with justification and examples.</li>
        <li><b>Preview</b> on any file opens it here: tables are searchable, filterable by column, sortable and paged; JSON, Markdown, Stockholm, PDB, alignment and diff files open as text; workbooks by sheet.</li>
        <li><b>Show in data</b> next to an example opens the file already filtered to that example.</li>
        <li><b>Trace one pair</b> follows a single pair from its two seed rows to its STAR3D alignment and comparison, loading the real rows at every step.</li>
        <li><b>Query the study database</b> runs read-only SQL on <code>rfamalign3d.sqlite</code>.</li></ul></div>
      <div class="card"><h3>Where the files live</h3><ul class="tight">
        <li><code>RfamAlign3D/</code>: the repository (inputs, scripts, outputs, docs). Read live, never modified.</li>
        <li><code>step2 stage files/</code>: intermediate Step 2 tables (s01/s02 discovery, screening, metadata) copied into this site's <code>data/step2_stages/</code>, because the cleaned repository keeps only the frozen snapshot.</li>
        <li>Large release archives (raw STAR3D runs, BLAST XML, pinned inputs) are present locally; if a folder is empty, unpack the archive as described in <a href="#/doc/REPRODUCE">Reproduce</a>.</li></ul></div>
    </section>`;
}
const kpi = (v, l) => `<div class="kpi"><b>${v == null ? "…" : fmt(v)}</b><span>${esc(l)}</span></div>`;

/* ---------- per-step file lists (io.js overrides content.js) ---------- */
const IO = window.IO || {};
function ioOf(s) {
  const x = IO[s.id] || {};
  const norm = (list, fallback) => (list || fallback.map(f => ({ p: f[0], d: f[1] })));
  return { inputs: norm(x.inputs, s.inputs), outputs: norm(x.outputs, s.outputs), flow: x.flow || [], product: x.product || "" };
}

/* ---------- live previews ---------- */
function peekBox(f, small) {
  if (!f.peek) return "";
  return `<div class="peek ${small ? "small" : ""}" data-peek='${esc(JSON.stringify(Object.assign({ p: f.p }, f.peek)))}'><div class="muted small pad8">Loading preview…</div></div>`;
}
async function renderPeek(el) {
  const k = JSON.parse(el.dataset.peek);
  const p = k.p;
  const pre = t => `<pre class="code peekpre">${/\.diff$/.test(p) ? t.split("\n").map(l => `<span class="${l.startsWith("+") && !l.startsWith("+++") ? "dadd" : l.startsWith("-") && !l.startsWith("---") ? "ddel" : l.startsWith("@@") ? "dhunk" : ""}">${esc(l)}</span>`).join("\n") : esc(t).split("\n").map(l => /^#=GR \S+\s+[0-9][A-Za-z0-9]{3}_[A-Za-z0-9]{1,4}_SS/.test(l) ? `<mark class="pdbln">${l}</mark>` : l).join("\n")}</pre>`;
  const tbl = (header, rows, cols) => {
    const idx = cols ? cols.map(c => header.indexOf(c)).filter(i => i >= 0) : header.map((h, i) => i).slice(0, 9);
    return `<div class="tscroll"><table class="dt"><thead><tr>${idx.map(i => `<th>${esc(header[i])}</th>`).join("")}</tr></thead><tbody>${rows.map(r => `<tr>${idx.map(i => `<td title="${esc(r[i])}">${esc((r[i] || "").length > 70 ? r[i].slice(0, 70) + "…" : r[i])}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  };
  let h = "", foot = "";
  if (k.k === "table") {
    const d = await api("table", { path: p, where: k.where || "", q: k.q || "", limit: k.n || 5 });
    h = tbl(d.header, d.rows, k.cols);
    foot = `${d.filtered ? `${fmt(d.matched)} matching of ` : ""}${fmt(d.total)} rows · ${d.header.length} columns${k.cols && k.cols.length < d.header.length ? ` (${k.cols.length} shown)` : ""}`;
  } else if (k.k === "grep") {
    const d = await api("text", { path: p, q: k.q, after: k.after || 0, limit: k.n || 3, plain: 1, first: 1 });
    let t = d.text;
    if (k.json) { t = t.split("\n").map(l => { try { return JSON.stringify(JSON.parse(l), null, 1); } catch (e) { return l; } }).join("\n\n"); }
    h = pre(t || "(no matching line)");
    foot = `lines matching “${esc(k.q.replace(/\t/g, "⇥"))}”${k.after ? ` + ${k.after} following` : ""}`;
  } else if (k.k === "lines") {
    const d = await api("text", { path: p, start: 1, count: k.n || 20 });
    h = pre(d.text);
    foot = `first ${k.n || 20} lines · ${kb(d.bytes)}`;
  } else if (k.k === "ranges") {
    const parts = [];
    for (const [a, n] of k.ranges) { const d = await api("text", { path: p, start: a, count: n }); parts.push(d.text); }
    h = pre(parts.join("\n   ⋮\n"));
    foot = `excerpt from ${esc(base(p))}`;
  } else if (k.k === "tar") {
    const d = await api("tar", { path: p, member: k.member, lines: k.n || 10 });
    h = pre(d.text);
    foot = `archive member ${esc(d.member)} (${kb(d.size)}), first ${k.n || 10} lines`;
  } else if (k.k === "tarlist") {
    const d = await api("tar", { path: p, limit: k.n || 20 });
    h = pre(d.members.map(m => `${m.dir ? "d" : "-"} ${String(m.size).padStart(9)}  ${m.name}`).join("\n"));
    foot = `first ${d.members.length} archive members`;
  } else if (k.k === "dir") {
    const d = await api("ls", { path: p });
    h = pre(d.items.slice(0, 12).map(it => `${it.dir ? "📁" : "  "} ${it.name}${it.dir ? "/" : ""}  ${it.dir ? "" : kb(it.bytes)}`).join("\n") + (d.total > 12 ? `\n   … ${fmt(d.total - 12)} more` : ""));
    foot = `folder · ${fmt(d.total)} items`;
  } else if (k.k === "img") {
    h = `<img class="peekimg" src="${rawUrl(p)}" alt="">`;
  } else if (k.k === "xlsx") {
    const d = await api("xlsx", { path: p, limit: 5 });
    h = tbl(d.header, d.rows) ;
    foot = `sheets: ${d.sheets.map(esc).join(", ")} · showing “${esc(d.sheet)}”`;
  } else if (k.k === "sql") {
    const d = await api("sql", { q: k.q });
    h = tbl(d.header, d.rows.map(r => r.map(String)));
    foot = `query: ${esc(k.q)}`;
  }
  el.innerHTML = h + `<div class="peekfoot">${foot}${k.p !== el.closest("[data-file]")?.dataset.file && k.p ? ` · <button class="linkbtn" data-open="${esc(k.p)}">open ${esc(base(k.p))}</button>` : ""}</div>`;
}
let peekObs = null;
function initPeeks(root) {
  if (peekObs) peekObs.disconnect();
  peekObs = new IntersectionObserver(es => es.forEach(e => {
    if (!e.isIntersecting) return;
    peekObs.unobserve(e.target);
    renderPeek(e.target).catch(err => { e.target.innerHTML = `<div class="muted small pad8">Preview not available: ${esc(err.message)}</div>`; });
  }), { rootMargin: "400px" });
  (root || document).querySelectorAll("[data-peek]").forEach(el => peekObs.observe(el));
}
function inputCard(f, num) {
  const m = FILES[f.p] || {};
  return `<article class="incard" data-file="${esc(f.p)}">
    <div class="inleft">
      <div class="inhead"><span class="innum">${num}</span><div><div class="fname">${esc(base(f.p))}</div><div class="fpath">${esc(f.p.replace(/^repo:/, "RfamAlign3D/").replace(/^stages:/, "site data/step2_stages/"))}</div></div></div>
      <p class="fdesc">${fill(f.d || "")}${fileMeta(f.p) ? ` <span class="fmeta">· ${fileMeta(f.p)}</span>` : ""}</p>
      ${f.why ? `<div class="inwhy"><h5>Why this step needs it</h5><p>${fill(f.why)}</p></div>` : ""}
      ${f.use ? `<div class="inuse"><h5>How this step uses it</h5><ul>${f.use.map(u => `<li>${fill(u)}</li>`).join("")}</ul></div>` : ""}
      <div class="fbtn"><button class="btn small" data-open="${esc(f.p)}">${m.dir ? "Browse folder" : "Open full file"}</button>${m.dir ? "" : `<a class="btn ghost small" href="${rawUrl(f.p)}" target="_blank" rel="noopener">Raw</a><a class="btn ghost small" href="${rawUrl(f.p)}?download" download>Download</a>`}</div>
    </div>
    <div class="inright"><h5>What it looks like</h5>${peekBox(f)}${f.read ? `<div class="howread"><b>How to read it:</b> ${fill(f.read)}</div>` : ""}</div>
  </article>`;
}
function outputCard(f) {
  const m = FILES[f.p] || {};
  return `<article class="outcard" data-file="${esc(f.p)}">
    <div class="fhead"><span class="ficon">${icon(f.p, m)}</span><div><div class="fname">${esc(base(f.p))}</div><div class="fpath">${esc(f.p.replace(/^repo:/, "RfamAlign3D/").replace(/^stages:/, "site data/step2_stages/"))}</div></div></div>
    <div class="fdesc">${fill(f.d || "")} <span class="fmeta">${fileMeta(f.p) ? "· " + fileMeta(f.p) : ""}</span></div>
    ${peekBox(f, true)}
    ${f.read ? `<div class="howread small"><b>How to read it:</b> ${fill(f.read)}</div>` : ""}
    ${f.next ? `<div class="next">→ <b>Used next:</b> ${fill(f.next)}</div>` : ""}
    <div class="fbtn"><button class="btn small" data-open="${esc(f.p)}">${m.dir ? "Browse folder" : "Open full file"}</button>${m.dir ? "" : `<a class="btn ghost small" href="${rawUrl(f.p)}" target="_blank" rel="noopener">Raw</a><a class="btn ghost small" href="${rawUrl(f.p)}?download" download>Download</a>`}</div>
  </article>`;
}
function journey(cur) {
  const idx = S.steps.findIndex(s => s.id === cur);
  const nodes = S.steps.map((s, i) => {
    const io = ioOf(s);
    if (i < idx) return `<a class="jn done" href="#/step/${s.id}"><span class="jb">✓ ${esc(s.num)}</span><div><b>${esc(s.title)}</b><span>${fill(io.product)}</span></div></a>`;
    if (i > idx) return `<a class="jn todo" href="#/step/${s.id}"><span class="jb">${esc(s.num)}</span><div><b>${esc(s.title)}</b><span>${fill(io.product)}</span></div></a>`;
    return `<div class="jn cur"><span class="jb">${esc(s.num)}</span><div class="jcur"><b>This step: ${esc(s.title)}</b>
      <div class="jin">${io.inputs.map(f => `<button class="jchip" data-open="${esc(f.p)}">${esc(base(f.p))}</button>`).join("")}</div>
      <div class="jarrow">↓</div>
      ${io.flow.map((n, j) => `<div class="jproc"><span class="jpn">${j + 1}</span><div><b>${fill(n[0])}</b><small>${fill(n[1] || "")}</small></div></div><div class="jarrow">↓</div>`).join("")}
      <div class="jprod"><b>Data after this step</b><span>${fill(io.product)}</span><div class="jin">${io.outputs.map(f => `<button class="jchip out" data-open="${esc(f.p)}">${esc(base(f.p))}</button>`).join("")}</div></div></div></div>`;
  });
  return `<div class="journey">${nodes.join(`<div class="jlink"></div>`)}<div class="jlink"></div><div class="jn final ${idx === S.steps.length - 1 ? "reached" : ""}"><span class="jb">★</span><div><b>Final dataset</b><span>${fill(window.IO_FINAL || "")}</span></div></div></div>`;
}

/* ---------- step page ---------- */
function pageStep(id, focus) {
  const i = S.steps.findIndex(s => s.id === id);
  const s = S.steps[i];
  if (!s) return `<p>Unknown step.</p>`;
  const prev = S.steps[i - 1], next = S.steps[i + 1];
  const io = ioOf(s);
  const flow = `<div class="flow">
      <div class="fcol"><h4>Inputs</h4>${io.inputs.map(f => chip(f.p, f.d)).join("")}</div>
      <div class="farrow">→</div>
      <div class="fcol mid"><h4>Scripts</h4>${s.scripts.map(f => chip(f[0], f[1], "script")).join("")}</div>
      <div class="farrow">→</div>
      <div class="fcol"><h4>Outputs</h4>${io.outputs.map(f => chip(f.p, f.d, "out")).join("")}</div></div>`;
  const stats = s.stats.length ? `<div class="kpis small">${s.stats.map(([l, v]) => `<div class="kpi"><b>${esc(fill(v))}</b><span>${esc(l)}</span></div>`).join("")}</div>` : "";
  const tasks = s.tasks.map((k, j) => `<details class="task" id="task-${j}" ${j === (focus == null ? 0 : +focus) ? "open" : ""}>
      <summary><span class="tn">${s.num}.${j + 1}</span>${esc(k.t)}</summary>
      <div class="tbody">
        <div class="what"><h5>What was done</h5><p>${fill(k.what)}</p>${k.how ? `<ul>${k.how.map(x => `<li>${fill(x)}</li>`).join("")}</ul>` : ""}</div>
        <div class="why"><h5>Why this way</h5><p>${fill(k.why)}</p></div>
        ${(k.ex || []).length ? `<div class="exs"><h5>Example${k.ex.length > 1 ? "s" : ""} from the data</h5>${k.ex.map(e => `<div class="ex"><p>${fill(e.text)}</p>${e.peek ? peekBox({ p: e.file, peek: e.peek }, true) : ""}${e.file ? `<button class="btn small" data-open="${esc(e.file)}" data-q="${esc(e.q || "")}">Show in data: ${esc(base(e.file))}${e.q ? ` <span class="q">“${esc(e.q.replace(/\t/g, "⇥"))}”</span>` : ""}</button>` : ""}</div>`).join("")}</div>` : ""}
      </div></details>`).join("");
  const cmds = s.scripts.map(f => `<div class="cmd"><code>${esc(f[1])}</code><button class="copy" data-copy="${esc(f[1])}" title="Copy">⧉</button><button class="btn ghost small" data-open="${esc(f[0])}">${esc(base(f[0]))}</button></div>`).join("");
  return `<div class="crumb"><a href="#/">Overview</a> / ${esc(S.groups.find(g => g.id === s.group).title)}</div>
    <h1><span class="stepnum">${esc(s.num)}</span>${esc(s.title)}</h1>
    <p class="lede">${fill(s.summary)}</p>
    ${stats}
    <section><h2>Inputs → scripts → outputs</h2><p class="muted small">Click any box to open the file.</p>${flow}</section>
    <div id="stepviz"></div>
    <section><h2>Tasks, with justification and examples</h2>${tasks}</section>
    <section><h2>Input files: why we need each one and what it looks like</h2><p class="muted small">Each preview below is read live from the file itself.</p>${io.inputs.map((f, j) => inputCard(f, j + 1)).join("")}</section>
    <section><h2>Output files: what this step produces</h2><div class="ogrid">${io.outputs.map(f => outputCard(f)).join("")}</div></section>
    <section><h2>How to run it</h2>${cmds}</section>
    ${s.checks && s.checks.length ? `<section><h2>Checks that must pass</h2><ul class="checks">${s.checks.map(c => `<li>${fill(c)}</li>`).join("")}</ul></section>` : ""}
    <section><h2>Flowchart: from raw data to the final dataset</h2><p class="muted small">Steps already done are collapsed to the data they produced; this step is expanded into its sub-steps; later steps are faded. Click any box.</p>${journey(s.id)}</section>
    <div class="pn">${prev ? `<a href="#/step/${prev.id}">← ${esc(prev.num)} ${esc(prev.title)}</a>` : "<span></span>"}${next ? `<a href="#/step/${next.id}">${esc(next.num)} ${esc(next.title)} →</a>` : ""}</div>`;
}
function chip(p, d, cls) {
  return `<button class="chip ${cls || ""}" data-open="${esc(p)}" title="${esc(fill(d || ""))}"><b>${esc(base(p))}</b><small>${esc(fileMeta(p) || (cls === "script" ? "script" : ""))}</small></button>`;
}

/* step-specific charts drawn from facts */
function stepViz(id) {
  const el = $("#stepviz");
  if (!el) return;
  const F = FACTS;
  const sec = (t, inner, note) => `<section><h2>${t}</h2>${note ? `<p class="muted small">${note}</p>` : ""}<div class="card">${inner}</div></section>`;
  const dict = (o, keyfn) => Object.entries(o || {}).sort((a, b) => b[1] - a[1]).map(([k, v]) => [k === "" ? "(none: not searchable, unknown residues)" : keyfn ? keyfn(k) : k, v]);
  let h = "";
  if (id === "s1" && F.step1) h = sec("What the inventory found", bars([["seed rows", F.step1.seed_rows], ["explicit row→chain links", F.step1.links], ["rows with a link", F.step1.link_rows], ["PDB entries linked", F.step1.link_entries], ["families with ≥1 link", F.step1.families_with_link], ["families with ≥2 linked sequences", F.step1.families_2plus_linked_seqs], ["unresolved leads", F.step1.leads]]));
  if (id === "s21" && F.stages) h = sec("Discovery results", `<div class="grid2"><div><h4>Evidence records by source</h4>${bars(dict(F.stages.evidence_by_source))}</div><div><h4>Family discovery status</h4>${bars(dict(F.stages.family_discovery), { click: k => k, file: "stages:family_discovery.tsv" })}</div><div><h4>Candidate chain screening</h4>${bars(dict(F.stages.chain_screening), { click: k => k, file: "stages:candidate_chains.tsv" })}</div><div><h4>Interval row identity</h4>${bars(dict(F.stages.interval_status), { click: k => k, file: "stages:candidate_intervals.tsv" })}</div></div>`, "Click a bar to open the rows behind it.");
  if (id === "s22" && F.stages) h = sec("PDB entry status", bars(dict(F.stages.entry_status), { click: k => k, file: "stages:entry_metadata.tsv" }));
  if (id === "s23" && F.origin) {
    const acc = [], rej = [];
    for (const [k, v] of Object.entries(F.origin.whole_chain_hits || {})) (k.startsWith("yes|") ? acc : rej).push([k.split("|")[1], v]);
    h = sec("Whole-chain hits: accepted and rejected by the independence rule", `<div class="grid2"><div><h4>Accepted (independent)</h4>${bars(acc.sort((a, b) => b[1] - a[1]), { cls: "ok" })}</div><div><h4>Rejected (not independent)</h4>${bars(rej.sort((a, b) => b[1] - a[1]), { cls: "bad" })}</div></div>
      <h4>Outcome of every current check</h4>${bars(dict(F.origin.outcomes), { click: k => k, file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/sequence_evidence.tsv" })}
      <h4>Search route of every check ever cached</h4>${bars(dict(F.origin.routes))}`, "Each hit is one exact whole-chain match in one NCBI record; a check can have several.");
  }
  if (id === "s24" && F.chain_review) h = sec("Technical status of reviewed chains", bars(dict(F.chain_review.technical), { click: k => k === "(not reviewed)" ? "" : k, file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv" }), "'(not reviewed)' = chains decided before the coordinate review was needed (ambiguous rows, no possible partner, cannot outrank).");
  if (id === "s25" && F.chain_review) h = sec("Why chains did or did not enter a pair", `<div class="grid2"><div><h4>Decision : reason (all ${fmt(F.chain_review.rows)} intervals)</h4>${bars(dict(F.chain_review.reasons), { click: k => k.split(":").pop(), file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv" })}</div><div><h4>Chain combinations</h4>${bars(dict(F.pair_candidates), { click: k => k, file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/pair_candidates.tsv" })}<h4>Selected pairs by family</h4>${bars(dict(F.pairs && F.pairs.by_family), { click: k => k.split(" ")[0], file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv" })}</div></div>`, "Click a bar to open the matching rows.");
  if (id === "s27" && F.family_outcomes) h = sec("Outcome of all 4,227 families", bars(dict(F.family_outcomes), { click: k => k, file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/family_status.tsv" }) + `<h4>Acceptance gates</h4><div class="gates">${Object.entries(F.step2_gates || {}).map(([k, v]) => `<span class="gate ${v ? "ok" : "bad"}">${v ? "✓" : "✗"} ${esc(k)}</span>`).join("")}</div>`);
  if (id === "s3" && F.step3) h = sec("STAR3D runs", `<div class="grid3"><div><h4>Status</h4>${bars(dict(F.step3.status))}</div><div><h4>Where they ran</h4>${bars(dict(F.step3.environment))}</div><div><h4>Reused or new (R8)</h4>${bars(dict(F.step3.source))}</div></div>`);
  if (id === "s4" && F.step4) {
    const o = F.step4.overall;
    const cats = [["same_partner", o.same_partner, "c-same"], ["different_partner", o.different_partner, "c-diff"], ["rfam_only", o.rfam_only, "c-rfam"], ["star3d_only", o.star3d_only, "c-star"]];
    const tot = cats.reduce((a, c) => a + c[1], 0);
    const stack = `<div class="stack">${cats.map(([k, v, c]) => `<div class="${c}" style="width:${100 * v / tot}%" title="${k}: ${fmt(v)} (${(100 * v / tot).toFixed(1)}%)"></div>`).join("")}</div>
      <div class="legend">${cats.map(([k, v, c]) => `<span><i class="${c}"></i>${k} <b>${fmt(v)}</b> (${(100 * v / tot).toFixed(1)}%)</span>`).join("")}</div>`;
    const fam = (F.step4.family_overall || []);
    const fcols = fam.length ? Object.keys(fam[0]) : [];
    h = sec("Outcome of every assessable RNA A nucleotide", stack + `<p class="muted small">Denominator ${fmt(o.denominator)} assessable nucleotides; 'neither' (${fmt(o.neither)}) and unassessable (${fmt(o.unassessable_total)}) excluded.</p>
        <h4>By family</h4><div class="tscroll"><table class="dt"><thead><tr>${fcols.map(c => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${fam.map(r => `<tr>${fcols.map(c => `<td>${esc(r[c])}</td>`).join("")}</tr>`).join("")}</tbody></table></div>
        <div class="grid2"><div><h4>Pattern of each different-partner nucleotide</h4>${bars(dict(F.step4.patterns), { click: k => k, file: "repo:outputs/04_comparison/step2_r8/diagnostics/disagreement_diagnostics.tsv.gz" })}</div>
        <div><h4>Offset along RNA B (STAR3D − Rfam), most common</h4>${bars(Object.entries(F.step4.offsets || {}).map(([k, v]) => [(+k > 0 ? "+" : "") + k + " positions", v]))}</div></div>
        <h4>Internal consistency checks</h4><div class="gates">${Object.entries(F.step4.checks || {}).map(([k, v]) => `<span class="gate ${v ? "ok" : "bad"}">${v ? "✓" : "✗"} ${esc(k)}</span>`).join("")}</div>`);
  }
  if (id === "s6" && F.step6) {
    const c = F.step6.claims || [];
    h = sec("Claim → evidence table (claim_evidence.tsv)", `<div class="tscroll"><table class="dt"><thead><tr><th>Claim</th><th>Value</th><th>Denominator</th><th>Status</th></tr></thead><tbody>${c.map(r => `<tr><td>${esc(r.claim)}</td><td>${esc(r.value)}</td><td>${esc(r.denominator)}</td><td>${esc(r.status)}</td></tr>`).join("")}</tbody></table></div>`) +
      sec("Figures", `<div class="figs">${["fig1_workflow", "fig2_results", "fig3_correction"].map(f => `<figure><img src="${rawUrl("repo:outputs/06_audit/step2_r8/figures/" + f + ".png")}" alt="${f}" loading="lazy" data-open="repo:outputs/06_audit/step2_r8/figures/${f}.png"><figcaption>${f}.png</figcaption></figure>`).join("")}</div>`);
  }
  el.innerHTML = h;
}

/* ---------- modal file viewer ---------- */
const V = { path: null, q: "", where: "", offset: 0, limit: 100, data: null, sort: null, hidden: new Set() };
function openFile(p, q, where) {
  const m = FILES[p];
  $("#modal").hidden = false;
  document.body.classList.add("noscroll");
  $("#mtitle").textContent = base(p);
  $("#mpath").textContent = p.replace(/^repo:/, "RfamAlign3D/").replace(/^stages:/, "step2 stage files/");
  $("#mraw").href = rawUrl(p);
  $("#mdl").href = rawUrl(p) + "?download";
  Object.assign(V, { path: p, q: q || "", where: where || "", offset: 0, sort: null, hidden: new Set() });
  const body = $("#mbody");
  body.innerHTML = `<div class="muted pad">Loading…</div>`;
  if ((m && m.dir) || /\/$/.test(p) || (!/\.[A-Za-z0-9]+$/.test(base(p)) && !m)) return viewDir(p);
  if (/\.(tsv|csv)(\.gz)?$/.test(p)) return viewTable();
  if (/\.xlsx$/.test(p)) return viewXlsx(p);
  if (/\.(png|jpe?g|gif|svg)$/i.test(p)) { body.innerHTML = `<div class="imgv"><img src="${rawUrl(p)}" alt=""></div>`; return; }
  if (/\.pdf$/i.test(p)) { body.innerHTML = `<iframe class="pdfv" src="${rawUrl(p)}"></iframe>`; return; }
  if (/\.(sqlite|tar\.gz|tgz|zip|jar|docx|xml)$/i.test(p)) {
    api("meta", { path: p }).then(mm => { body.innerHTML = `<div class="pad"><p>Binary file (${kb(mm.bytes)}). Use <b>Download</b>${/sqlite$/.test(p) ? ", or query it on the <a href=\"#/sql\" onclick=\"document.getElementById('mclose').click()\">SQL page</a>" : ""}.</p></div>`; }).catch(e => { body.innerHTML = errBox(e); });
    return;
  }
  return viewText(p, q);
}
const errBox = e => `<div class="err">${esc(e.message || e)}<br><span class="muted small">If a folder from a release archive is missing, see Reproduce → section 2.</span></div>`;
function closeModal() { $("#modal").hidden = true; document.body.classList.remove("noscroll"); }

async function viewDir(p) {
  const body = $("#mbody");
  try {
    const d = await api("ls", { path: p.replace(/\/$/, "") });
    const up = p.includes("/") ? p.replace(/\/?[^/]+\/?$/, "") : null;
    body.innerHTML = `<div class="pad"><p class="muted small">${fmt(d.total)} items${d.total > d.items.length ? ` (first ${d.items.length} shown)` : ""}. Click to open.</p>
      <table class="dt ls"><thead><tr><th>Name</th><th>Size</th><th>Modified</th></tr></thead><tbody>
      ${up && up.includes(":") && up.split(":")[1] ? `<tr data-open="${esc(up)}"><td>📁 ..</td><td></td><td></td></tr>` : ""}
      ${d.items.map(it => `<tr data-open="${esc(p.replace(/\/$/, "") + "/" + it.name)}${it.dir ? "/" : ""}"><td>${it.dir ? "📁" : icon(it.name, {})} ${esc(it.name)}</td><td>${it.dir ? "" : kb(it.bytes)}</td><td>${esc(it.modified)}</td></tr>`).join("")}
      </tbody></table></div>`;
  } catch (e) { body.innerHTML = errBox(e); }
}

async function viewTable(append) {
  const body = $("#mbody");
  let d;
  try {
    d = await api("table", { path: V.path, q: V.q, where: V.where, offset: V.offset, limit: V.limit });
  } catch (e) { body.innerHTML = errBox(e); return; }
  V.data = d;
  const cols = d.header;
  const whereCol = V.where ? V.where.split(":")[0] : "";
  const whereVal = V.where ? V.where.slice(whereCol.length + 1) : "";
  body.innerHTML = `<div class="tv">
    <div class="tbar">
      <input id="tq" type="search" placeholder="Search all columns (case-insensitive)…" value="${esc(V.q)}">
      <select id="twc"><option value="">column = value…</option>${cols.map(c => `<option ${c === whereCol ? "selected" : ""}>${esc(c)}</option>`).join("")}</select>
      <input id="twv" placeholder="exact value" value="${esc(whereVal)}">
      <button class="btn" id="tgo">Apply</button><button class="btn ghost" id="tclr">Clear</button>
      <details class="colpick"><summary class="btn ghost">Columns</summary><div>${cols.map((c, i) => `<label><input type="checkbox" data-ci="${i}" ${V.hidden.has(i) ? "" : "checked"}> ${esc(c)}</label>`).join("")}</div></details>
    </div>
    <div class="tinfo">${d.filtered ? `<b>${fmt(d.matched)}</b> matching rows of ${fmt(d.total)}` : `<b>${fmt(d.total)}</b> rows`} · ${cols.length} columns · showing ${d.rows.length ? fmt(d.offset + 1) + "–" + fmt(d.offset + d.rows.length) : "0"}${d.truncated ? " · search stopped after 20 s" : ""}
      <span class="pager"><button class="btn ghost small" id="tprev" ${d.offset ? "" : "disabled"}>‹ Prev</button><button class="btn ghost small" id="tnext" ${d.offset + d.rows.length < d.matched ? "" : "disabled"}>Next ›</button></span>
      <span class="muted small">Click a header to sort this page · click a row for all fields</span></div>
    <div class="tscroll big"><table class="dt" id="tt"></table></div></div>`;
  drawTable();
  $("#tq").onkeydown = e => { if (e.key === "Enter") $("#tgo").click(); };
  $("#twv").onkeydown = e => { if (e.key === "Enter") $("#tgo").click(); };
  $("#tgo").onclick = () => { V.q = $("#tq").value; const c = $("#twc").value; V.where = c ? c + ":" + $("#twv").value : ""; V.offset = 0; viewTable(); };
  $("#tclr").onclick = () => { V.q = ""; V.where = ""; V.offset = 0; viewTable(); };
  $("#tprev").onclick = () => { V.offset = Math.max(0, V.offset - V.limit); viewTable(); };
  $("#tnext").onclick = () => { V.offset += V.limit; viewTable(); };
  body.querySelectorAll("[data-ci]").forEach(cb => cb.onchange = () => { const i = +cb.dataset.ci; cb.checked ? V.hidden.delete(i) : V.hidden.add(i); drawTable(); });
}
function drawTable() {
  const d = V.data, t = $("#tt");
  let rows = d.rows.slice();
  if (V.sort) {
    const [ci, dir] = V.sort;
    const num = rows.every(r => r[ci] === "" || !isNaN(+r[ci]));
    rows.sort((a, b) => { const x = a[ci] || "", y = b[ci] || ""; return dir * (num ? (+x) - (+y) : x.localeCompare(y)); });
  }
  const vis = d.header.map((c, i) => i).filter(i => !V.hidden.has(i));
  const q = V.q.toLowerCase();
  const hl = v => { const s = esc(v); if (!q) return s; const i = String(v).toLowerCase().indexOf(q); if (i < 0) return s; const raw = String(v); return esc(raw.slice(0, i)) + "<mark>" + esc(raw.slice(i, i + q.length)) + "</mark>" + esc(raw.slice(i + q.length)); };
  t.innerHTML = `<thead><tr><th class="rn">#</th>${vis.map(i => `<th data-sort="${i}">${esc(d.header[i])}${V.sort && V.sort[0] === i ? (V.sort[1] > 0 ? " ▲" : " ▼") : ""}</th>`).join("")}</tr></thead>
    <tbody>${rows.map((r, k) => `<tr data-row="${d.rows.indexOf(r)}"><td class="rn">${fmt(d.offset + d.rows.indexOf(r) + 1)}</td>${vis.map(i => `<td title="${esc((r[i] || "").slice(0, 500))}">${hl((r[i] || "").length > 160 ? r[i].slice(0, 160) + "…" : r[i])}</td>`).join("")}</tr>`).join("")}</tbody>`;
  t.querySelectorAll("th[data-sort]").forEach(th => th.onclick = () => { const i = +th.dataset.sort; V.sort = V.sort && V.sort[0] === i ? [i, -V.sort[1]] : [i, 1]; drawTable(); });
  t.querySelectorAll("tr[data-row]").forEach(tr => tr.onclick = () => rowDetail(d.header, d.rows[+tr.dataset.row]));
}
function rowDetail(header, row) {
  const pane = document.createElement("div");
  pane.className = "rowpane";
  pane.innerHTML = `<div class="rphead"><b>Row detail</b><button class="x">×</button></div><table class="kv">${header.map((h, i) => `<tr><th>${esc(h)}</th><td>${prettyCell(row[i])}</td></tr>`).join("")}</table>`;
  $("#mbody").appendChild(pane);
  pane.querySelector(".x").onclick = () => pane.remove();
}
function prettyCell(v) {
  v = v == null ? "" : String(v);
  if (/^[\[{]/.test(v)) { try { return `<pre>${esc(JSON.stringify(JSON.parse(v), null, 1))}</pre>`; } catch (e) {} }
  if (/^[ACGUTN.\-acgu]{30,}$/.test(v)) return `<pre class="seq">${esc(v)}</pre>`;
  return esc(v);
}

async function viewText(p, q) {
  const body = $("#mbody");
  const big = /\.gz$/.test(p);
  const doLoad = async (qq) => {
    let d;
    try { d = await api("text", qq ? { path: p, q: qq, limit: 300 } : { path: p, max: big ? 60000 : 600000 }); } catch (e) { body.innerHTML = errBox(e); return; }
    let content, mode = "pre";
    const t = d.text;
    if (!qq && /\.json$/.test(p)) { try { content = jsonView(JSON.parse(t)); mode = "html"; } catch (e) { content = esc(t); } }
    else if (!qq && /\.md$/.test(p)) { content = md(t); mode = "md"; }
    else if (/\.diff$/.test(p)) content = t.split("\n").map(l => `<span class="${l.startsWith("+") && !l.startsWith("+++") ? "dadd" : l.startsWith("-") && !l.startsWith("---") ? "ddel" : l.startsWith("@@") ? "dhunk" : ""}">${esc(l)}</span>`).join("\n");
    else if (/\.jsonl\.gz$/.test(p)) content = t.split("\n").map(l => { const m = l.match(/^(\d+): (.*)$/); const raw = m ? m[2] : l; try { return (m ? `<span class="ln">line ${m[1]}</span>\n` : "") + esc(JSON.stringify(JSON.parse(raw), null, 1)); } catch (e) { return esc(l); } }).join("\n\n");
    else content = esc(t);
    body.innerHTML = `<div class="tv"><div class="tbar"><input id="xq" type="search" placeholder="Find lines containing… (whole file)" value="${esc(qq || "")}"><button class="btn" id="xgo">Find</button><button class="btn ghost" id="xclr">Show start of file</button>
      ${/\.md$/.test(p) ? `<button class="btn ghost" id="xraw">Raw / rendered</button>` : ""}</div>
      <div class="tinfo">${qq ? `<b>${fmt(d.matches)}</b> matching lines${d.truncated ? " (first 300 shown)" : ""}` : `${kb(d.bytes)}${d.truncated ? " · preview truncated, use Raw for the full file" : ""}`}</div>
      ${mode === "md" ? `<div class="mdv" id="xmd">${content}</div><pre class="code" id="xpre" hidden>${esc(t)}</pre>` : mode === "html" ? `<div class="jsonv">${content}</div>` : `<pre class="code">${content}</pre>`}</div>`;
    $("#xgo").onclick = () => doLoad($("#xq").value.trim());
    $("#xq").onkeydown = e => { if (e.key === "Enter") $("#xgo").click(); };
    $("#xclr").onclick = () => doLoad("");
    if ($("#xraw")) $("#xraw").onclick = () => { $("#xmd").hidden = !$("#xmd").hidden; $("#xpre").hidden = !$("#xpre").hidden; };
  };
  doLoad(q || (big ? "" : ""));
}
function jsonView(o, depth = 0) {
  if (o === null) return `<span class="jn">null</span>`;
  if (Array.isArray(o)) {
    if (!o.length) return "[]";
    if (o.every(x => typeof x !== "object" || x === null) && o.length <= 12) return `[${o.map(x => jsonView(x, depth + 1)).join(", ")}]`;
    return `<details ${depth < 2 ? "open" : ""}><summary>[${o.length}]</summary><div class="ji">${o.map((x, i) => `<div><span class="jk">${i}</span>: ${jsonView(x, depth + 1)}</div>`).join("")}</div></details>`;
  }
  if (typeof o === "object") {
    const ks = Object.keys(o);
    if (!ks.length) return "{}";
    return `<details ${depth < 2 ? "open" : ""}><summary>{${ks.length}}</summary><div class="ji">${ks.map(k => `<div><span class="jk">${esc(k)}</span>: ${jsonView(o[k], depth + 1)}</div>`).join("")}</div></details>`;
  }
  if (typeof o === "string") return `<span class="js">"${esc(o.length > 400 ? o.slice(0, 400) + "…" : o)}"</span>`;
  if (typeof o === "boolean") return `<span class="jb ${o ? "ok" : "bad"}">${o}</span>`;
  return `<span class="jnum">${o}</span>`;
}
async function viewXlsx(p, sheet) {
  const body = $("#mbody");
  try {
    const d = await api("xlsx", sheet ? { path: p, sheet } : { path: p });
    body.innerHTML = `<div class="tv"><div class="tabs">${d.sheets.map(s => `<button class="tab ${s === d.sheet ? "on" : ""}" data-sheet="${esc(s)}">${esc(s)}</button>`).join("")}</div>
      <div class="tinfo">${fmt(d.total)} rows in sheet “${esc(d.sheet)}”${d.total > d.rows.length ? ` (first ${d.rows.length} shown; the same data is in the TSV files)` : ""}</div>
      <div class="tscroll big"><table class="dt"><thead><tr>${d.header.map(h => `<th>${esc(h)}</th>`).join("")}</tr></thead><tbody>${d.rows.map(r => `<tr>${d.header.map((h, i) => `<td>${esc((r[i] || "").slice(0, 200))}</td>`).join("")}</tr>`).join("")}</tbody></table></div></div>`;
    body.querySelectorAll("[data-sheet]").forEach(b => b.onclick = () => viewXlsx(p, b.dataset.sheet));
  } catch (e) { body.innerHTML = errBox(e); }
}

/* ---------- minimal markdown ---------- */
function md(src) {
  const lines = src.replace(/\r/g, "").split("\n");
  const out = [];
  let i = 0;
  const inline = s => esc(s).replace(/`([^`]+)`/g, "<code>$1</code>").replace(/\*\*([^*]+)\*\*/g, "<b>$1</b>").replace(/(^|[^*])\*([^*\s][^*]*)\*/g, "$1<i>$2</i>").replace(/&lt;(https?:\/\/[^&]+)&gt;/g, '<a href="$1" target="_blank" rel="noopener">$1</a>').replace(/\[([^\]]+)\]\((https?:[^)]+)\)/g, '<a href="$2" target="_blank" rel="noopener">$1</a>');
  while (i < lines.length) {
    const l = lines[i];
    if (/^```/.test(l)) { const buf = []; i++; while (i < lines.length && !/^```/.test(lines[i])) buf.push(lines[i++]); i++; out.push(`<pre class="code">${esc(buf.join("\n"))}</pre>`); continue; }
    const h = l.match(/^(#{1,4})\s+(.*)/);
    if (h) { out.push(`<h${h[1].length + 1}>${inline(h[2])}</h${h[1].length + 1}>`); i++; continue; }
    if (/^\|/.test(l)) {
      const rows = [];
      while (i < lines.length && /^\|/.test(lines[i])) rows.push(lines[i++]);
      const cells = r => r.replace(/^\||\|$/g, "").split("|").map(c => c.trim());
      const body = rows.filter((r, k) => !(k === 1 && /^\|[\s:|-]+\|?$/.test(r)));
      out.push(`<div class="tscroll"><table class="dt"><thead><tr>${cells(body[0]).map(c => `<th>${inline(c)}</th>`).join("")}</tr></thead><tbody>${body.slice(1).map(r => `<tr>${cells(r).map(c => `<td>${inline(c)}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`);
      continue;
    }
    if (/^\s*([-*]|\d+\.)\s+/.test(l)) {
      const ol = /^\s*\d+\./.test(l), items = [];
      while (i < lines.length && /^\s*([-*]|\d+\.)\s+/.test(lines[i])) {
        let it = lines[i++].replace(/^\s*([-*]|\d+\.)\s+/, "");
        while (i < lines.length && /^\s{2,}\S/.test(lines[i]) && !/^\s*([-*]|\d+\.)\s+/.test(lines[i])) it += " " + lines[i++].trim();
        items.push(`<li>${inline(it)}</li>`);
      }
      out.push(ol ? `<ol>${items.join("")}</ol>` : `<ul>${items.join("")}</ul>`);
      continue;
    }
    if (!l.trim()) { i++; continue; }
    const buf = [l];
    i++;
    while (i < lines.length && lines[i].trim() && !/^(#|\||```|\s*([-*]|\d+\.)\s)/.test(lines[i])) buf.push(lines[i++]);
    out.push(`<p>${inline(buf.join(" "))}</p>`);
  }
  return out.join("\n");
}

/* ---------- docs, glossary ---------- */
async function pageDoc(name) {
  const p = `repo:docs/${name}.md`;
  setMain(`<div class="crumb"><a href="#/">Overview</a> / Reference</div><div class="docbar"><button class="btn ghost small" data-open="${p}">Open as file</button></div><div class="mdv" id="doc">Loading…</div>`);
  try { const d = await api("text", { path: p, max: 1000000 }); $("#doc").innerHTML = md(d.text); } catch (e) { $("#doc").innerHTML = errBox(e); }
}
function pageGlossary() {
  return `<h1>Glossary</h1><dl class="gloss">${S.glossary.map(([t, d]) => `<dt>${esc(t)}</dt><dd>${esc(d)}</dd>`).join("")}</dl>`;
}

/* ---------- explorer ---------- */
async function pageFiles(p) {
  p = p || "";
  const roots = `<div class="tabs"><a class="tab ${!p.startsWith("stages:") ? "on" : ""}" href="#/files/repo:">RfamAlign3D repository</a><a class="tab ${p.startsWith("stages:") ? "on" : ""}" href="#/files/stages:">Step 2 stage files</a></div>`;
  if (!p) p = "repo:";
  const [root, rel] = p.split(":");
  const crumbs = [`<a href="#/files/${root}:">${root === "repo" ? "RfamAlign3D" : "step2 stage files"}</a>`];
  let acc = "";
  (rel || "").split("/").filter(Boolean).forEach(seg => { acc += (acc ? "/" : "") + seg; crumbs.push(`<a href="#/files/${root}:${encodeURI(acc)}">${esc(seg)}</a>`); });
  setMain(`<h1>File explorer</h1><p class="muted">Browse every file the pipeline read or wrote. Folders open here; files open in the viewer.</p>${roots}<div class="crumb big">${crumbs.join(" / ")}</div><div id="lst">Loading…</div>`);
  try {
    const d = await api("ls", { path: p });
    const where = {};
    S.steps.forEach(s => { const io = ioOf(s); [...io.inputs.map(f => f.p), ...io.outputs.map(f => f.p), ...s.scripts.map(f => f[0])].forEach(p => { (where[p] = where[p] || new Set()).add(s.num); }); });
    $("#lst").innerHTML = `<p class="muted small">${fmt(d.total)} items${d.total > d.items.length ? ` (first ${d.items.length})` : ""}</p><div class="tscroll"><table class="dt ls"><thead><tr><th>Name</th><th>Size</th><th>Modified</th><th>Used in step</th></tr></thead><tbody>${d.items.map(it => {
      const vp = `${root}:${rel ? rel.replace(/\/$/, "") + "/" : ""}${it.name}`;
      const st = where[vp] ? [...where[vp]].join(", ") : "";
      return it.dir ? `<tr class="dir" onclick="location.hash='#/files/${esc(encodeURI(vp))}'"><td>📁 ${esc(it.name)}</td><td></td><td>${esc(it.modified)}</td><td>${st}</td></tr>`
        : `<tr data-open="${esc(vp)}"><td>${icon(it.name, {})} ${esc(it.name)}</td><td>${kb(it.bytes)}</td><td>${esc(it.modified)}</td><td>${st}</td></tr>`;
    }).join("")}</tbody></table></div>`;
  } catch (e) { $("#lst").innerHTML = errBox(e); }
}

/* ---------- SQL ---------- */
const SQL_EX = [
  ["Tables and row counts", "SELECT table_name, source_file, rows FROM provenance ORDER BY table_name"],
  ["Pairs per family with STAR3D status", "SELECT family, step3_status, COUNT(*) AS pairs, ROUND(AVG(rmsd),2) AS mean_rmsd FROM runs GROUP BY family, step3_status ORDER BY pairs DESC"],
  ["Outcome counts (RNA A side)", "SELECT category, COUNT(*) AS n FROM residue_comparisons WHERE side='A' GROUP BY category ORDER BY n DESC"],
  ["Why chains were not used", "SELECT decision, reason, COUNT(*) AS n FROM chain_review GROUP BY decision, reason ORDER BY n DESC"],
  ["Origin checks by independence basis", "SELECT independence_basis, disposition, COUNT(*) AS n FROM origin_checks GROUP BY 1,2 ORDER BY n DESC"],
  ["One pair, nucleotide by nucleotide", "SELECT ungapped_position, nucleotide, rfam_column, category, rfam_partner, star3d_partner FROM residue_comparisons WHERE pair_id LIKE 'RF00522%' AND side='A' ORDER BY ungapped_position"],
  ["Largest disagreement regions", "SELECT region_id, pair_id, side, length, ss_composition FROM regions ORDER BY length DESC LIMIT 25"],
  ["Claims and their evidence", "SELECT claim, value, denominator, status FROM claim_evidence"]
];
function pageSql() {
  setMain(`<h1>Query the study database</h1><p class="lede">Read-only SQL on <code>outputs/05_results/step2_r8/rfamalign3d.sqlite</code>, the database every reported number comes from. One SELECT per run; up to 1,000 rows are shown.</p>
    <div class="exq">${SQL_EX.map((e, i) => `<button class="btn ghost small" data-sq="${i}">${esc(e[0])}</button>`).join("")}</div>
    <textarea id="sq" spellcheck="false">${esc(SQL_EX[0][1])}</textarea>
    <div class="row"><button class="btn" id="srun">Run (Ctrl+Enter)</button><span id="sinfo" class="muted small"></span></div>
    <div id="sout"></div><h2>Tables</h2><div id="sschema" class="schema">Loading…</div>`);
  const run = async () => {
    $("#sinfo").textContent = "running…";
    try {
      const d = await api("sql", { q: $("#sq").value });
      $("#sinfo").textContent = `${fmt(d.rows.length)} rows${d.truncated ? " (truncated at 1,000)" : ""}`;
      $("#sout").innerHTML = `<div class="tscroll big"><table class="dt"><thead><tr>${d.header.map(h => `<th>${esc(h)}</th>`).join("")}</tr></thead><tbody>${d.rows.map(r => `<tr>${r.map(v => `<td>${esc(String(v).slice(0, 200))}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
    } catch (e) { $("#sinfo").textContent = ""; $("#sout").innerHTML = errBox(e); }
  };
  $("#srun").onclick = run;
  $("#sq").onkeydown = e => { if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) run(); };
  document.querySelectorAll("[data-sq]").forEach(b => b.onclick = () => { $("#sq").value = SQL_EX[+b.dataset.sq][1]; run(); });
  run();
  api("sql", { q: "SELECT name FROM sqlite_master WHERE type='table' ORDER BY name" }).then(async d => {
    const parts = [];
    for (const [n] of d.rows) {
      const c = await api("sql", { q: `PRAGMA table_info("${n}")` });
      parts.push(`<details><summary><b>${esc(n)}</b> <span class="muted small">${c.rows.length} columns</span></summary><div>${c.rows.map(r => `<code data-ins="${esc(r[1])}">${esc(r[1])}</code>`).join(" ")}</div><button class="btn ghost small" data-sel="${esc(n)}">SELECT * FROM ${esc(n)} LIMIT 100</button></details>`);
    }
    $("#sschema").innerHTML = parts.join("");
    document.querySelectorAll("[data-sel]").forEach(b => b.onclick = () => { $("#sq").value = `SELECT * FROM ${b.dataset.sel} LIMIT 100`; run(); window.scrollTo({ top: 0, behavior: "smooth" }); });
  }).catch(e => { $("#sschema").innerHTML = errBox(e); });
}

/* ---------- pair tracer ---------- */
const SNAP = "repo:outputs/02_structure_preparation/snapshots/step2_r8/";
function pageTrace(pid) {
  const fams = [...new Set(PAIRS.map(p => p.family + " " + p.fid))].sort();
  const cur = PAIRS.find(p => p.id === pid) || PAIRS.find(p => p.family === "RF00522") || PAIRS[0];
  setMain(`<h1>Trace one pair through every step</h1>
    <p class="lede">Pick any of the ${fmt(PAIRS.length)} pairs. Each panel below loads the real rows for this pair from the file that step wrote, so you can follow it from the two Rfam seed rows to the STAR3D alignment and the nucleotide-level comparison.</p>
    <div class="picker"><select id="pf"><option value="">All families</option>${fams.map(f => `<option ${cur && f.startsWith(cur.family) ? "selected" : ""}>${esc(f)}</option>`).join("")}</select>
      <input id="ps" type="search" placeholder="Filter by PDB, species…"><select id="pp"></select></div>
    <div id="trace"></div>`);
  const fill2 = () => {
    const f = $("#pf").value.split(" ")[0], s = $("#ps").value.toLowerCase();
    const list = PAIRS.filter(p => (!f || p.family === f) && (!s || (p.q + p.t + p.qs + p.ts + p.id).toLowerCase().includes(s)));
    $("#pp").innerHTML = list.slice(0, 600).map(p => `<option value="${esc(p.id)}" ${cur && p.id === cur.id ? "selected" : ""}>${esc(p.q)} (${esc(p.qs.replace(/ \(\d+\)$/, ""))}) ↔ ${esc(p.t)} (${esc(p.ts.replace(/ \(\d+\)$/, ""))}) · ${p.status === "valid_alignment" ? (p.rate !== "" ? p.rate + "% differ" : "aligned") : "no alignment"}</option>`).join("");
  };
  $("#pf").onchange = () => { fill2(); };
  $("#ps").oninput = fill2;
  $("#pp").onchange = () => { location.hash = "#/trace/" + encodeURIComponent($("#pp").value); };
  fill2();
  if (cur) trace(cur);
}
function panel(id, num, title, file, note) {
  return `<section class="tp" id="${id}"><div class="tph"><span class="tn">${esc(num)}</span><h3>${esc(title)}</h3>${file ? `<button class="btn ghost small" data-open="${esc(file)}">Open file</button>` : ""}</div>${note ? `<p class="muted small">${note}</p>` : ""}<div class="tpb">Loading…</div></section>`;
}
function miniTable(header, rows, keep) {
  const idx = keep ? keep.map(k => header.indexOf(k)).filter(i => i >= 0) : header.map((h, i) => i);
  return `<div class="tscroll"><table class="dt"><thead><tr>${idx.map(i => `<th>${esc(header[i])}</th>`).join("")}</tr></thead><tbody>${rows.map(r => `<tr>${idx.map(i => `<td title="${esc(r[i])}">${esc((r[i] || "").length > 90 ? r[i].slice(0, 90) + "…" : r[i])}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
}
function kvTable(header, row, keep) {
  return `<table class="kv">${(keep || header).filter(k => header.includes(k)).map(k => `<tr><th>${esc(k)}</th><td>${prettyCell(row[header.indexOf(k)])}</td></tr>`).join("")}</table>`;
}
async function setPanel(id, fn) {
  const el = document.querySelector("#" + id + " .tpb");
  try { el.innerHTML = await fn(); } catch (e) { el.innerHTML = errBox(e); }
}
async function trace(p) {
  const runDir = `repo:outputs/03_star3d/step2_r8/returned/runs/${p.id}`;
  $("#trace").innerHTML = `<div class="card pairhead"><div><b>${esc(p.family)} ${esc(p.fid)}</b> · pair <code>${esc(p.id)}</code></div>
      <div class="ab"><div><span class="tag">RNA A (query)</span><b>${esc(p.q)}</b><br>${esc(p.qs)}<br><small>seed row ${esc(p.qr)}</small></div><div class="abx">↔</div><div><span class="tag">RNA B (target)</span><b>${esc(p.t)}</b><br>${esc(p.ts)}<br><small>seed row ${esc(p.tr)}</small></div></div>
      <div class="muted small">STAR3D: ${esc(p.status)}${p.rmsd ? ` · RMSD ${esc(p.rmsd)} Å` : ""}${p.rate !== "" ? ` · ${esc(p.rate)}% of assessable RNA A nucleotides differ` : ""} ·
      <a href="http://127.0.0.1:8770/#/pair/${encodeURIComponent(p.id)}" target="_blank" rel="noopener">open in local results browser (port 8770)</a> ·
      <a href="https://rakib-hasan-rahad.github.io/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/#/pair/${encodeURIComponent(p.id)}" target="_blank" rel="noopener">public results browser</a></div></div>
    ${panel("t1", "1", "Step 1 · the two Rfam seed rows", "repo:outputs/01_inventory/seed_rows.jsonl.gz", "Gapped rows as they appear in the seed alignment; the columns where both have a nucleotide are Rfam's correspondences.")}
    ${panel("t2", "2.1", "Step 2 s01 · candidate intervals (exact whole-row match)", "stages:candidate_intervals.tsv")}
    ${panel("t3", "2.3–2.5", "Step 2 · chain review: species, origin decision, technical status", SNAP + "chain_review.tsv")}
    ${panel("t4", "2.3", "Step 2 s03 · natural-origin evidence for each chain", "repo:cache/origin", "Exact whole-chain hits in independent records (cache/origin/<sequence>_<taxon>.json).")}
    ${panel("t5", "2.5", "Step 2 s05 · how this pair was chosen among alternatives", SNAP + "pair_candidates.tsv", "All chain combinations for the same two sequences, with their ranking key.")}
    ${panel("t6", "2.6", "Step 2 · staged STAR3D input files", SNAP + "inputs_star3d")}
    ${panel("t7", "2.6", "Step 2 · residue crosswalk of RNA A", SNAP + "residue_crosswalk.tsv.gz")}
    ${panel("t8", "2.6", "Step 2 · frozen Rfam reference for this pair", SNAP + "rfam_pair_reference.tsv.gz", "Written before STAR3D ran.")}
    ${panel("t9", "3", "Step 3 · the STAR3D run", runDir)}
    ${panel("t10", "4", "Step 4 · nucleotide-by-nucleotide comparison (RNA A)", "repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", "Each square is one RNA A nucleotide, coloured by outcome. Hover for its Rfam and STAR3D partners; click to see the row.")}
    ${panel("t11", "4", "Step 4 · pair scores and disagreement regions", "repo:outputs/04_comparison/step2_r8/pair_scores.tsv")}
    ${panel("t12", "6", "Step 6 · base pairs of RNA A (FR3D) and whether each alignment keeps them", "repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz")}`;
  setPanel("t1", async () => {
    const out = [];
    for (const [lab, row] of [["A", p.qr], ["B", p.tr]]) {
      const d = await api("text", { path: "repo:outputs/01_inventory/seed_rows.jsonl.gz", q: `"seed_row_id": "${row}"`, limit: 3 });
      let j = null;
      for (const line of d.text.split("\n")) { const m = line.match(/^\d+: (.*)$/); if (!m) continue; try { const o = JSON.parse(m[1]); if (o.family === p.family && o.seed_row_id === row) { j = o; break; } } catch (e) {} }
      out.push(j ? { lab, j } : { lab, j: { seed_row_id: row, original_gapped_sequence: "(not found)" } });
    }
    const a = out[0].j.original_gapped_sequence || "", b = out[1].j.original_gapped_sequence || "";
    const both = [...a].map((c, i) => /[A-Za-z]/.test(c) && /[A-Za-z]/.test(b[i] || "") ? "|" : " ").join("");
    return `<pre class="aln"><span class="lab">A ${esc(out[0].j.seed_row_id)}</span>\n${esc(a)}\n${esc(both)}\n${esc(b)}\n<span class="lab">B ${esc(out[1].j.seed_row_id)}</span></pre>
      <p class="muted small">'|' marks columns where both rows have a nucleotide (${both.split("|").length - 1} Rfam correspondences). Ungapped lengths: ${esc(out[0].j.ungapped_length)} and ${esc(out[1].j.ungapped_length)}.</p>`;
  });
  setPanel("t2", async () => {
    const rows = [];
    let header = [];
    for (const c of [p.qc, p.tc]) { const d = await api("table", { path: "stages:candidate_intervals.tsv", where: "candidate_id:" + c, limit: 5 }); header = d.header; rows.push(...d.rows); }
    return rows.length ? miniTable(header, rows, ["candidate_id", "pdb_id", "auth_chain", "seqres_start", "seqres_end", "screening_status", "row_basis", "seed_row_id", "deposited_length", "sources"]) : `<p class="muted">Interval added by the wildcard re-screen (s04); see wildcard_rescreen.tsv.</p>`;
  });
  let crRows = [];
  setPanel("t3", async () => {
    const out = [];
    for (const [lab, c] of [["RNA A", p.qc], ["RNA B", p.tc]]) {
      const d = await api("table", { path: SNAP + "chain_review.tsv", where: "candidate_id:" + c, limit: 2 });
      if (d.rows[0]) { crRows.push([d.header, d.rows[0]]); out.push(`<div><h4>${lab}: ${esc(c)}</h4>${kvTable(d.header, d.rows[0], ["species_name", "species_basis", "decision", "reason", "origin_evidence", "technical_status", "observed_fraction", "backbone_complete_fraction", "interval_length", "deposited_length", "method", "resolution", "doc_description", "evidence_key"])}</div>`); }
    }
    return `<div class="grid2">${out.join("")}</div>`;
  }).then(() => setPanel("t4", async () => {
    const out = [];
    for (const [hdr, row] of crRows) {
      const key = row[hdr.indexOf("evidence_key")] || "";
      const [sha, tax] = key.split("|");
      if (!sha) { out.push(`<p class="muted">No evidence key.</p>`); continue; }
      const f = `repo:cache/origin/${sha.slice(0, 20)}_${tax}.json`;
      let d;
      try { d = JSON.parse((await api("text", { path: f })).text); } catch (e) {
        try { d = JSON.parse((await api("text", { path: `repo:cache/origin_exact_local/${sha.slice(0, 20)}_${tax}.json` })).text); } catch (e2) { out.push(`<p class="muted">Evidence file not found for ${esc(key)}.</p>`); continue; }
      }
      const hits = (d.whole_chain_hits || []).map(h => [h.record, h.title, h.independence_basis, h.independent, h.exact_confirmed, `${h.start}-${h.end} ${h.strand}`]);
      out.push(`<div><h4>${esc(row[hdr.indexOf("candidate_id")])} · ${esc(d.species_name)} · ${esc(d.deposited_length)} nt · outcome <b>${esc(d.outcome)}</b> <button class="btn ghost small" data-open="${esc(f)}">evidence JSON</button></h4>${hits.length ? miniTable(["record", "title", "independence_basis", "independent", "exact_confirmed", "location"], hits) : `<p class="muted small">No whole-chain hit.</p>`}</div>`);
    }
    return out.join("");
  }));
  setPanel("t5", async () => {
    let d = await api("table", { path: SNAP + "pair_candidates.tsv", q: p.qc + "|" + p.tc, limit: 5 });
    if (!d.rows.length) d = await api("table", { path: SNAP + "pair_candidates.tsv", q: p.tc + "|" + p.qc, limit: 5 });
    if (!d.rows.length) return `<p class="muted">Combination not found.</p>`;
    const sp = d.rows[0][d.header.indexOf("seq_pair")];
    const all = await api("table", { path: SNAP + "pair_candidates.tsv", where: "seq_pair:" + sp, limit: 40 });
    return `<p class="small">Sequence pair <code>${esc(sp)}</code>: ${fmt(all.matched)} chain combinations; exactly one is <b>selected</b>.</p>` + miniTable(all.header, all.rows.sort((a, b) => (a[3] === "selected" ? -1 : b[3] === "selected" ? 1 : 0)));
  });
  setPanel("t6", async () => {
    const out = [];
    for (const stem of [p.qstem, p.tstem]) {
      const f = `${SNAP}inputs_star3d/${stem}.pdb`;
      const t = await api("text", { path: f, max: 2400 });
      out.push(`<div><h4>${esc(stem)}.pdb <button class="btn ghost small" data-open="${esc(f)}">full file</button> <button class="btn ghost small" data-open="${esc(SNAP + "inputs_star3d/" + stem + ".conversion.tsv")}">conversion table</button></h4><pre class="code small">${esc(t.text)}</pre></div>`);
    }
    return `<div class="grid2">${out.join("")}</div>`;
  });
  setPanel("t7", async () => {
    const d = await api("table", { path: SNAP + "residue_crosswalk.tsv.gz", where: "candidate_id:" + p.qc, limit: 400 });
    return `<p class="small">${fmt(d.matched)} nucleotides of RNA A.</p>` + miniTable(d.header, d.rows, ["rfam_column", "row_char", "ungapped_position", "label_seq_id", "auth_chain", "auth_seq_num", "auth_ins_code", "comp_id", "parent", "observed", "staged_chain", "staged_resid"]);
  });
  setPanel("t8", async () => {
    const d = await api("table", { path: SNAP + "rfam_pair_reference.tsv.gz", where: "pair_id:" + p.id, limit: 500 });
    return `<p class="small">${fmt(d.matched)} alignment columns.</p>` + miniTable(d.header, d.rows, ["rfam_column", "rf_class", "query_char", "target_char", "query_residue", "target_residue", "query_has_coords", "target_has_coords", "relation"].filter(k => d.header.includes(k)).concat(d.header.includes("relation") ? [] : d.header.slice(-1)));
  });
  setPanel("t9", async () => {
    let res, aln = "", out = "";
    try { res = JSON.parse((await api("text", { path: runDir + "/result.json" })).text); } catch (e) { return errBox(e); }
    const alnF = `${runDir}/out/${p.id}__forward.aln`;
    if (res.status === "valid_alignment") { try { aln = (await api("text", { path: alnF, max: 6000 })).text; } catch (e) {} }
    if (!aln) { try { out = (await api("text", { path: runDir + "/align.stdout", max: 3000 })).text; } catch (e2) {} }
    return `<div class="grid2"><div><h4>result.json (run identity)</h4>${kvTable(["status", "command", "direction", "parameters", "jar sha256", "input A sha256", "input B sha256", "declared / parsed", "RMSD", "elapsed (s)"],
      [res.status, res.identity.cmd, res.identity.direction, res.identity.parameters, res.identity.jar, res.identity.a_sha256, res.identity.b_sha256, res.parsed ? res.parsed.declared + " / " + res.parsed.parsed : "", res.parsed ? res.parsed.rmsd : "", res.elapsed_s])}
      <p><button class="btn ghost small" data-open="${esc(runDir + "/result.json")}">result.json</button> <button class="btn ghost small" data-open="${esc(runDir + "/align.stdout")}">align.stdout</button> ${aln ? `<button class="btn ghost small" data-open="${esc(alnF + ".pdb")}">superposition .aln.pdb</button>` : ""}</p></div>
      <div><h4>${aln ? "STAR3D mapping (.aln)" : "STAR3D output"}</h4><pre class="code small tall">${esc(aln || out || "(empty)")}</pre></div></div>`;
  });
  setPanel("t10", async () => {
    if (p.status !== "valid_alignment") return `<p class="muted">No STAR3D alignment for this pair, so nothing to compare.</p>`;
    const d = await api("table", { path: "repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", where: "pair_id:" + p.id, limit: 2000 });
    const H = k => d.header.indexOf(k);
    const A = d.rows.filter(r => r[H("side")] === "A").sort((x, y) => +x[H("ungapped_position")] - +y[H("ungapped_position")]);
    const cls = { same_partner: "c-same", different_partner: "c-diff", rfam_only: "c-rfam", star3d_only: "c-star", neither: "c-none" };
    const cnt = {};
    A.forEach(r => cnt[r[H("category")]] = (cnt[r[H("category")]] || 0) + 1);
    window.__traceRows = { header: d.header, rows: A };
    return `<div class="strip">${A.map((r, i) => `<span class="nt ${cls[r[H("category")]] || ""} ${r[H("coords")] === "no" || r[H("coords")] === "False" ? "nocoord" : ""}" data-tr="${i}" title="${esc(r[H("unit_id")])} (${esc(r[H("nucleotide")])}, col ${esc(r[H("rfam_column")])})\n${esc(r[H("category")])}\nRfam → ${esc(r[H("rfam_partner")] || "—")}\nSTAR3D → ${esc(r[H("star3d_partner")] || "—")}">${esc(r[H("nucleotide")])}</span>`).join("")}</div>
      <div class="legend">${Object.entries(cls).map(([k, c]) => `<span><i class="${c}"></i>${k} <b>${cnt[k] || 0}</b></span>`).join("")}</div>
      <details><summary class="small">Show the ${A.length} rows</summary>${miniTable(d.header, A, ["ungapped_position", "nucleotide", "rfam_column", "rf_class", "ss_context", "coords", "category", "rfam_partner", "star3d_partner", "raw_line"])}</details>`;
  });
  setPanel("t11", async () => {
    if (p.status !== "valid_alignment") return `<p class="muted">Not scored (no alignment).</p>`;
    const s = await api("table", { path: "repo:outputs/04_comparison/step2_r8/pair_scores.tsv", where: "pair_id:" + p.id, limit: 1 });
    const r = await api("table", { path: "repo:outputs/04_comparison/step2_r8/regions.tsv", where: "pair_id:" + p.id, limit: 200 });
    return `<div class="grid2"><div><h4>pair_scores.tsv</h4>${s.rows[0] ? kvTable(s.header, s.rows[0]) : ""}</div><div><h4>Disagreement regions (${fmt(r.matched)})</h4>${r.rows.length ? miniTable(r.header, r.rows, ["side", "length", "start_unit", "end_unit", "rf_composition", "ss_composition", "region_id"]) : `<p class="muted small">None: the two alignments agree wherever both map.</p>`}</div></div>`;
  });
  setPanel("t12", async () => {
    if (p.status !== "valid_alignment") return `<p class="muted">Not evaluated (no alignment).</p>`;
    const d = await api("table", { path: "repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz", where: "pair_id:" + p.id, limit: 2000 });
    const H = k => d.header.indexOf(k);
    const rows = d.rows.filter(r => r[H("annotator")] === "FR3D" && r[H("direction")] === "A->B");
    return `<p class="small">${fmt(rows.length)} FR3D base pairs of RNA A (direction A→B). <code>rfam_class</code> / <code>star3d_class</code> = yes when that alignment maps the pair onto a pair of the same Leontis–Westhof class in RNA B (empty when an endpoint is unmapped or has no coordinates; see <code>*_state</code>).</p>` +
      miniTable(d.header, rows.slice(0, 300), ["u1", "u2", "source_class", "n1", "n2", "type", "cat1", "cat2", "rfam_state", "rfam_class", "star3d_state", "star3d_class"]);
  });
}

/* ---------- routing ---------- */
function setMain(html) { $("#main").innerHTML = html; }
function route() {
  const h = decodeURIComponent(location.hash.replace(/^#\/?/, ""));
  const parts = h.split("/");
  closeModal();
  if (!h) { setMain(pageOverview()); markNav(""); }
  else if (parts[0] === "step") { setMain(pageStep(parts[1], parts[2])); stepViz(parts[1]); initPeeks(); markNav("step/" + parts[1]); if (parts[2] != null) setTimeout(() => { const t = $("#task-" + parts[2]); if (t) t.scrollIntoView({ behavior: "smooth", block: "start" }); }, 50); }
  else if (parts[0] === "trace") { pageTrace(parts.slice(1).join("/")); markNav("trace"); }
  else if (parts[0] === "files") { pageFiles(parts.slice(1).join("/")); markNav("files"); }
  else if (parts[0] === "sql") { pageSql(); markNav("sql"); }
  else if (parts[0] === "doc") { pageDoc(parts[1]); markNav("doc/" + parts[1]); }
  else if (parts[0] === "glossary") { setMain(pageGlossary()); markNav("glossary"); }
  if (!(parts[0] === "step" && parts[2] != null)) window.scrollTo(0, 0);
  document.body.classList.remove("navopen");
}

/* ---------- global clicks ---------- */
document.addEventListener("click", e => {
  const o = e.target.closest("[data-open]");
  if (o) { e.preventDefault(); openFile(o.dataset.open, o.dataset.q, o.dataset.where); return; }
  const b = e.target.closest(".bar[data-file]");
  if (b) { openFile(b.dataset.file, b.dataset.q); return; }
  const c = e.target.closest("[data-copy]");
  if (c) { navigator.clipboard && navigator.clipboard.writeText(c.dataset.copy); c.textContent = "✓"; setTimeout(() => c.textContent = "⧉", 900); return; }
  const nt = e.target.closest("[data-tr]");
  if (nt && window.__traceRows) { const t = window.__traceRows; const r = t.rows[+nt.dataset.tr]; $("#modal").hidden = false; $("#mtitle").textContent = "Nucleotide"; $("#mpath").textContent = r[t.header.indexOf("unit_id")]; $("#mbody").innerHTML = `<div class="pad">${kvTable(t.header, r)}</div>`; return; }
});
document.addEventListener("keydown", e => { if (e.key === "Escape") closeModal(); });

async function init() {
  initTheme();
  nav();
  initSearch();
  $("#mclose").onclick = closeModal;
  $("#modal").onclick = e => { if (e.target.id === "modal") closeModal(); };
  $("#burger").onclick = () => document.body.classList.toggle("navopen");
  try {
    [FACTS, FILES, PAIRS] = await Promise.all(["data/facts.json", "data/files.json", "data/pairs.json"].map(u => fetch(u).then(r => r.json())));
  } catch (e) {
    $("#main").innerHTML = `<div class="err">Could not load data/*.json. Run <code>python3 build_site.py</code>, then <code>python3 serve.py</code>, and open the address it prints (opening index.html directly from disk does not work).</div>`;
    return;
  }
  window.addEventListener("hashchange", route);
  route();
}
init();
})();
