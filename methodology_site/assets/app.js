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
// relative URLs: served by serve.py at the site root, or as a static copy (results browser, folder methodology/)
const rawUrl = p => "f/" + p.replace(":", "/").split("/").map(encodeURIComponent).join("/");
const api = async (name, params) => {
  let r, j;
  try { r = await fetch("api/" + name + "?" + new URLSearchParams(params)); j = await r.json(); }
  catch (e) { throw new Error("File previews need the local server (python3 methodology_site/serve.py); the Raw and Download links work in this copy."); }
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
    if (g.id === "analysis" && window.ANALYSIS) for (const p of window.ANALYSIS.pages) h.push(`<a href="#/analysis/${p.id}" data-r="analysis/${p.id}"><span class="num">${esc(p.num)}</span>${esc(p.title)}</a>`);
  }
  h.push(`<div class="navg">Explore the data</div>`);
  h.push(`<a href="#/files" data-r="files"><span class="num">▤</span>File explorer</a>`);
  h.push(`<div class="navg">Reference</div>`);
  for (const [d, t] of [["PLAN", "Methods and build plan"], ["DECISIONS", "Decisions and their reasons"]])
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
    <div class="fhead"><span class="ficon">${icon(p, m)}</span><div><div class="fname">${esc(base(p))}</div><div class="fpath">${esc(p.replace(/^repo:/, "Rfam3DRealign/").replace(/^stages:/, "step2 stage files/"))}</div></div></div>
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

/* ---------- hover explanations ---------- */
const TIPS = window.TIPS || {}, TERMS = window.TERMS || {};
const plain = h => String(h || "").replace(/<[^>]+>/g, "");
function tipFor(label) {
  const k = plain(label).trim().toLowerCase();
  if (TIPS[k]) return TIPS[k];
  const fam = k.match(/^(rf\d{5})\s+(.*)$/);
  if (fam) return `Rfam family ${fam[1].toUpperCase()} (${fam[2]}): number of RNA pairs selected in this family.`;
  for (const [t, d] of Object.entries(TERMS)) if (k === t) return d;
  return "";
}
const tipAttr = (label, extra) => { const t = [tipFor(label), extra].filter(Boolean).join(" "); return t ? ` data-tip="${esc(t)}" tabindex="0"` : ""; };
function gloss(html) {
  const terms = Object.keys(TERMS).sort((a, b) => b.length - a.length);
  if (!terms.length) return html;
  const re = new RegExp("\\b(" + terms.map(t => t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&")).join("|") + ")(s?)\\b", "gi");
  const used = new Set();
  return String(html).split(/(<[^>]+>)/).map((seg, i, arr) => {
    if (seg.startsWith("<")) return seg;
    const prev = arr.slice(0, i).join("");
    if (/<(code|a|button)[^>]*>[^<]*$/i.test(prev)) return seg;
    return seg.replace(re, (m, w, pl) => { const key = w.toLowerCase(); if (used.has(key)) return m; used.add(key);
      return `<span class="term" data-tip="${esc(TERMS[key])}" tabindex="0">${m}</span>`; });
  }).join("");
}
(function () {
  const el = () => document.getElementById("tip");
  const show = (t, x, y) => { const d = el(); if (!d) return; d.textContent = t; d.hidden = false;
    const r = d.getBoundingClientRect(); let L = x + 14, T = y + 16;
    if (L + r.width > innerWidth - 8) L = innerWidth - r.width - 8; if (T + r.height > innerHeight - 8) T = y - r.height - 12;
    d.style.left = Math.max(8, L) + "px"; d.style.top = Math.max(8, T) + "px"; };
  document.addEventListener("mouseover", e => { const t = e.target.closest("[data-tip]"); if (t) show(t.dataset.tip, e.clientX, e.clientY); });
  document.addEventListener("mousemove", e => { const t = e.target.closest("[data-tip]"); if (t && !el().hidden) show(t.dataset.tip, e.clientX, e.clientY); else if (!t && el()) el().hidden = true; });
  document.addEventListener("mouseout", e => { if (e.target.closest("[data-tip]") && !e.relatedTarget?.closest?.("[data-tip]") && el()) el().hidden = true; });
  document.addEventListener("focusin", e => { const t = e.target.closest("[data-tip]"); if (t) { const r = t.getBoundingClientRect(); show(t.dataset.tip, r.left, r.bottom); } });
  document.addEventListener("focusout", () => { if (el()) el().hidden = true; });
})();

function bars(rows, opts = {}) {
  const max = Math.max(...rows.map(r => r[1]), 1);
  return `<div class="bars ${opts.stacked ? "stacked" : ""}">${rows.map(([l, v, extra]) => `<div class="bar"${tipAttr(l, fmt(v) + (opts.click ? " — select to open the corresponding rows." : ""))} ${opts.click ? `data-q="${esc(opts.click(l))}" data-file="${esc(opts.file)}"` : ""}>
      <div class="bl">${esc(l)}</div><div class="bt"><div class="bf ${opts.cls || ""}" style="width:${Math.max(0.6, 100 * v / max)}%"></div></div><div class="bv">${fmt(v)}</div></div>`).join("")}</div>`;
}

/* ---------- overview ---------- */
function pageOverview() {
  const F = FACTS.funnel || {};
  const steps = S.steps.map(s => `<a class="pstep ${s.group}" href="#/step/${s.id}" data-tip="${esc(plain(fill(s.summary)))}"><b>${esc(s.num)}</b><span>${esc(s.title)}</span><i>${esc(s.tag)}</i></a>`).join(`<span class="parrow">→</span>`);
  const funnel = (title, rows, note) => `<div class="card"><h3>${title}</h3>${bars(rows || [], { cls: "acc", stacked: true })}<p class="muted small">${note}</p></div>`;
  return `<section class="hero">
      <h1>${esc(S.title)}</h1>
      <p class="lede">${esc(S.subtitle)}. Each step states its purpose, inputs, scripts and outputs, and documents every task with its procedure, rationale and an example from the data.</p>
      <div class="kpis">
        ${kpi(FACTS.step1 && FACTS.step1.families, "Rfam 15.1 families searched")}
        ${kpi(FACTS.funnel_counts && FACTS.funnel_counts.with_3d.chains, "chains matching a seed sequence")}
        ${kpi(FACTS.funnel_counts && FACTS.funnel_counts.usable.chains, "chains with complete, unmodified regions")}
        ${kpi(FACTS.pairs && FACTS.pairs.n, "RNA pairs")}
        ${kpi(FACTS.step3 && FACTS.step3.aligned, "aligned pairs (analysis-ready)")}
      </div>
    </section>
    <section><h2>The pipeline</h2><p class="muted">Each step reads the outputs of the previous step. Select a step for details.</p><div class="pipe">${steps}</div></section>
    <section><h2>Dataset construction</h2><p class="muted">All counts are computed from the output files. Hover over a bar for its definition and exact value.</p>
      <div class="grid3">
        ${funnel("Families", F.families, "Source: <code>outputs_realign/r2/candidate_review.tsv</code>.")}
        ${funnel("PDB chains", F.chains, "Source: <code>candidate_review.tsv</code>.")}
        ${funnel("Pairs", F.pairs, "Source: <code>outputs_realign/r4/pairs.tsv</code>.")}
      </div></section>
    <section class="grid2">
      <div class="card"><h3>Navigation</h3><ul class="tight">
        <li><b>Steps</b> (left): purpose, data flow, key figures and tasks with procedure, rationale and examples.</li>
        <li><b>Preview</b> on any file opens it here: tables are searchable, filterable by column, sortable and paged; JSON, Markdown, Stockholm, PDB, alignment and diff files open as text; workbooks by sheet.</li>
        <li><b>Show in data</b> next to an example opens the file already filtered to that example.</li>
                <li><b>Results</b>: figures and per-pair results are provided in the results website.</li></ul></div>
      <div class="card"><h3>File locations</h3><ul class="tight">
        <li><code>Rfam3DRealign/</code>: project folder containing inputs, scripts and outputs; files are served read-only.</li>
        <li><code>outputs_realign/</code>: outputs of this analysis (r2 dataset construction, r3 alignments, r4 comparison, r5 FR3D, r6 figures).</li>
        <li><code>outputs/</code>: previously computed results reused where inputs are identical (inventory, structure review, STAR3D runs, FR3D annotations).</li></ul></div>
    </section>`;
}
const kpi = (v, l) => `<div class="kpi"${tipAttr(l)}><b>${v == null ? "…" : fmt(v)}</b><span>${esc(l)}</span></div>`;

/* ---------- per-step file lists (io.js overrides content.js) ---------- */
const IO = window.IO || {};
function ioOf(s) {
  const x = IO[s.id] || {};
  const norm = (list, fallback) => (list || (fallback || []).map(f => ({ p: f[0], d: f[1] })));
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
      <div class="inhead"><span class="innum">${num}</span><div><div class="fname">${esc(base(f.p))}</div><div class="fpath">${esc(f.p.replace(/^repo:/, "Rfam3DRealign/").replace(/^stages:/, "site data/step2_stages/"))}</div></div></div>
      <p class="fdesc">${fill(f.d || "")}${fileMeta(f.p) ? ` <span class="fmeta">· ${fileMeta(f.p)}</span>` : ""}</p>
      ${f.why ? `<div class="inwhy"><h5>Role in this step</h5><p>${fill(f.why)}</p></div>` : ""}
      ${f.use ? `<div class="inuse"><h5>Usage</h5><ul>${f.use.map(u => `<li>${fill(u)}</li>`).join("")}</ul></div>` : ""}
      <div class="fbtn"><button class="btn small" data-open="${esc(f.p)}">${m.dir ? "Browse folder" : "Open full file"}</button>${m.dir ? "" : `<a class="btn ghost small" href="${rawUrl(f.p)}" target="_blank" rel="noopener">Raw</a><a class="btn ghost small" href="${rawUrl(f.p)}?download" download>Download</a>`}</div>
    </div>
    <div class="inright"><h5>Preview</h5>${peekBox(f)}${f.read ? `<div class="howread"><b>Format:</b> ${fill(f.read)}</div>` : ""}</div>
  </article>`;
}
function outputCard(f) {
  const m = FILES[f.p] || {};
  return `<article class="outcard" data-file="${esc(f.p)}">
    <div class="fhead"><span class="ficon">${icon(f.p, m)}</span><div><div class="fname">${esc(base(f.p))}</div><div class="fpath">${esc(f.p.replace(/^repo:/, "Rfam3DRealign/").replace(/^stages:/, "site data/step2_stages/"))}</div></div></div>
    <div class="fdesc">${fill(f.d || "")} <span class="fmeta">${fileMeta(f.p) ? "· " + fileMeta(f.p) : ""}</span></div>
    ${peekBox(f, true)}
    ${f.read ? `<div class="howread small"><b>Format:</b> ${fill(f.read)}</div>` : ""}
    ${f.next ? `<div class="next">→ <b>Used in:</b> ${fill(f.next)}</div>` : ""}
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
  const stats = s.stats.length ? `<div class="kpis small">${s.stats.map(([l, v, tip]) => `<div class="kpi"${tip ? ` data-tip="${esc(tip)}" tabindex="0"` : tipAttr(l)}><b>${esc(fill(v))}</b><span>${esc(l)}</span></div>`).join("")}</div>` : "";
  const tasks = s.tasks.map((k, j) => `<details class="task" id="task-${j}" ${j === (focus == null ? 0 : +focus) ? "open" : ""}>
      <summary><span class="tn">${s.num}.${j + 1}</span>${esc(k.t)}</summary>
      <div class="tbody">
        <div class="what"><h5>Procedure</h5><p>${gloss(fill(k.what))}</p>${k.how ? `<ul>${k.how.map(x => `<li>${gloss(fill(x))}</li>`).join("")}</ul>` : ""}${(k.tables || (k.table ? [k.table] : [])).map(taskTable).join("")}${[...(k.figs || []), ...(k.fig ? [k.fig] : [])].map(f => `<figure class="taskfig"><img src="${rawUrl(f[0])}" alt="" loading="lazy" data-open="${esc(f[0])}"><figcaption>${gloss(fill(f[1]))}</figcaption></figure>`).join("")}${k.refs ? taskRefs(k.refs) : ""}</div>
        <div class="why"><h5>Rationale</h5><p>${gloss(fill(k.why))}</p></div>
        ${(k.ex || []).length ? `<div class="exs"><h5>Example${k.ex.length > 1 ? "s" : ""}</h5>${k.ex.map(e => `<div class="ex"><p>${gloss(fill(e.text))}</p>${e.peek ? peekBox({ p: e.file, peek: e.peek }, true) : ""}${e.file ? `<button class="btn small" data-open="${esc(e.file)}" data-q="${esc(e.q || "")}">Show in data: ${esc(base(e.file))}${e.q ? ` <span class="q">“${esc(e.q.replace(/\t/g, "⇥"))}”</span>` : ""}</button>` : ""}</div>`).join("")}</div>` : ""}
      </div></details>`).join("");
  const cmds = s.scripts.map(f => `<div class="cmd"><code>${esc(f[1])}</code><button class="copy" data-copy="${esc(f[1])}" title="Copy">⧉</button><button class="btn ghost small" data-open="${esc(f[0])}">${esc(base(f[0]))}</button></div>`).join("");
  return `<div class="crumb"><a href="#/">Overview</a> / ${esc(S.groups.find(g => g.id === s.group).title)}</div>
    <h1><span class="stepnum">${esc(s.num)}</span>${esc(s.title)}</h1>
    ${s.purpose ? `<div class="purpose"><h5>Purpose</h5><p>${gloss(fill(s.purpose))}</p></div>` : ""}
    ${s.defs ? defsBox(s.defs) : ""}
    <p class="lede">${gloss(fill(s.summary))}</p>
    ${stats}
    <section><h2>Data flow</h2><p class="muted small">Select a file to open it.</p>${flow}</section>
    <div id="stepviz"></div>
    <section><h2>Tasks</h2>${tasks}</section>
    <section><h2>Input files</h2><p class="muted small">Previews are read directly from the files.</p>${io.inputs.map((f, j) => inputCard(f, j + 1)).join("")}</section>
    <section><h2>Output files</h2><div class="ogrid">${io.outputs.map(f => outputCard(f)).join("")}</div></section>
    <section><h2>Execution</h2>${cmds}</section>
    ${s.checks && s.checks.length ? `<section><h2>Checks that must pass</h2><ul class="checks">${s.checks.map(c => `<li>${fill(c)}</li>`).join("")}</ul></section>` : ""}
    <section><h2>Workflow position</h2><p class="muted small">Position of this step in the workflow: completed steps are shown with their output data; select any step.</p>${journey(s.id)}</section>
    <div class="pn">${prev ? `<a href="#/step/${prev.id}">← ${esc(prev.num)} ${esc(prev.title)}</a>` : "<span></span>"}${next ? `<a href="#/step/${next.id}">${esc(next.num)} ${esc(next.title)} →</a>` : ""}</div>`;
}
function chip(p, d, cls) {
  return `<button class="chip ${cls || ""}" data-open="${esc(p)}" title="${esc(fill(d || ""))}"><b>${esc(base(p))}</b><small>${esc(fileMeta(p) || (cls === "script" ? "script" : ""))}</small></button>`;
}

/* step-specific charts drawn from facts */
// a small reference table and literature references inside a task
function taskTable(t) {
  return `<div class="ttab">${t.title ? `<h5>${esc(t.title)}</h5>` : ""}<table><tr>${t.head.map(h => `<th>${esc(h)}</th>`).join("")}</tr>${t.rows.map(r => `<tr>${r.map((c, j) => `<td>${j ? esc(fill(c)) : `<b>${esc(fill(c))}</b>`}</td>`).join("")}</tr>`).join("")}</table>${t.note ? `<p class="small muted">${esc(t.note)}</p>` : ""}</div>`;
}
function taskRefs(rs) {
  return `<div class="trefs"><h5>References</h5><ol>${rs.map(r => `<li>${esc(r.text)}${r.doi ? ` <a href="https://doi.org/${esc(r.doi)}" target="_blank" rel="noopener">doi:${esc(r.doi)}</a>` : ""}</li>`).join("")}</ol></div>`;
}

// definitions and the main formula of a step, shown at the top of its page
function defsBox(d) {
  return `<div class="defs"><h5>Definitions</h5><dl>${d.items.map(([t, x]) => `<dt>${esc(t)}</dt><dd>${esc(fill(x))}</dd>`).join("")}</dl>
    <div class="defs-formula">${esc(d.formula)}</div>${d.note ? `<p class="small">${esc(fill(d.note))}</p>` : ""}</div>`;
}

function stepViz(id) {
  const el = $("#stepviz");
  if (!el) return;
  const F = FACTS;
  const sec = (t, inner, note) => `<section><h2>${t}</h2>${note ? `<p class="muted small">${note}</p>` : ""}<div class="card">${inner}</div></section>`;
  const dict = (o, keyfn) => Object.entries(o || {}).sort((a, b) => b[1] - a[1]).map(([k, v]) => [k === "" ? "(none: not searchable, unknown residues)" : keyfn ? keyfn(k) : k, v]);
  let h = "";
  const R2 = "repo:outputs_realign/r2/";
  if (id === "s2" && F.stages) h = sec("Candidate chains", `<div class="grid2"><div><h4>Evidence records by source</h4>${bars(dict(F.stages.evidence_by_source))}</div><div><h4>Sequence-identity screening</h4>${bars(dict(F.stages.chain_screening), { click: k => k, file: "stages:candidate_chains.tsv" })}</div></div>`);
  if (["s2", "s3", "s4"].includes(id) && F.exclusions) h += sec("Inclusion and exclusion of regions", bars(dict(F.exclusions), { click: k => k, file: R2 + "candidate_review.tsv" }), "Select a bar to open the corresponding rows.");
  if (id === "s5" && F.pairs) h = sec("Pairs by family", bars(dict(F.pairs.by_family), { click: k => k.split(" ")[0], file: R2 + "pairs.tsv" }));
  if (id === "s6" && F.cropcheck) h = sec("Sensitivity to region restriction (previous dataset)", bars([["pairs compared", F.cropcheck.pairs], ["identical correspondences", F.cropcheck.identical], ["differing correspondences", F.cropcheck.pairs - F.cropcheck.identical]]));
  if (id === "s7" && F.step3) h = sec("STAR3D alignment outcomes", bars(dict(F.step3.status)) + `<h4>Provenance</h4>` + bars(dict(F.step3.how)));
  if (id === "s8" && F.step4) {
    h = sec("Try the calculation", `<p>Three pages apply the definitions of this step: an editable <a href="#/analysis/example">worked example</a> (a hairpin realigned by hand, with every matching, base pair and rate recomputed), a <a href="#/analysis/pair">pair calculator</a> that recomputes the disagreement and base-pair outcomes of any aligned pair and checks them against the analysis output, and a plain-language explanation of <a href="#/analysis/evaluation">how the evaluation works</a>.</p>`) + sec("Matchings (all aligned pairs)", bars(dict(F.step4.matchings)) + `<h4>Differing correspondences (made by one method only), by kind</h4>` + bars(dict(F.step4.categories), { click: k => ({ "differing: shared residue in A": "conflict_A", "differing: shared residue in B": "conflict_B", "differing: shared residues in A and B": "conflict_AB", "differing: no shared residue": "unmatched_other" })[k] || k, file: "repo:outputs_realign/r4/inconsistent_matchings.tsv.gz" })) +
      sec("Figures", `<div class="figs">${["fig_methods_a4", "fig3_matching_cases", "fig4_disagreement_by_family", "fig5_basepairs_consistent", "fig6_basepairs_inconsistent", "fig9_basepairs_rates", "fig7_geometric_check", "fig11_method_comparison", "fig12_method_proximity", "fig13_method_basepairs", "fig10_evaluation", "fig8_case_study_5S"].map(f => `<figure><img src="${rawUrl("repo:outputs_realign/r6/figures/" + f + ".png")}" alt="${f}" loading="lazy" data-open="repo:outputs_realign/r6/figures/${f}.png"><figcaption>${f}.png</figcaption></figure>`).join("")}</div>`);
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
  $("#mpath").textContent = p.replace(/^repo:/, "Rfam3DRealign/").replace(/^stages:/, "step2 stage files/");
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
  const p = ({ PLAN: "repo:PLAN.md", DECISIONS: "repo:docs/DECISIONS_v2.md" })[name] || `repo:docs/${name}.md`;
  setMain(`<div class="crumb"><a href="#/">Overview</a> / Reference</div><div class="docbar"><button class="btn ghost small" data-open="${p}">Open as file</button></div><div class="mdv" id="doc">Loading…</div>`);
  try { const d = await api("text", { path: p, max: 1000000 }); $("#doc").innerHTML = md(d.text); }
  catch (e) {
    // static copy (no server): the document itself is bundled under f/repo/, read it directly
    try { const r = await fetch(rawUrl(p)); if (!r.ok) throw new Error(r.status); $("#doc").innerHTML = md(await r.text()); }
    catch (e2) { $("#doc").innerHTML = errBox(e); }
  }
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
  } catch (e) {
    // static copy (no server, e.g. the published results browser): list the files the steps link to, with direct links
    const where = {};
    S.steps.forEach(s => { const io = ioOf(s); [...io.inputs.map(f => f.p), ...io.outputs.map(f => f.p), ...s.scripts.map(f => f[0])].forEach(q => { (where[q] = where[q] || new Set()).add(s.num); }); });
    const L = Object.entries(FILES || {}).filter(([k, m]) => k.startsWith("repo:") && !m.dir).sort((a, b) => a[0].localeCompare(b[0]));
    $("#lst").innerHTML = `<p class="muted small">Folder browsing needs the local server (python3 methodology_site/serve.py). This copy lists the ${L.length} files the steps link to; files over 25 MB (pinned inputs) are fetched by setup.sh and are not included here.</p><div class="tscroll"><table class="dt ls"><thead><tr><th>File</th><th>Size</th><th>Used in step</th><th></th></tr></thead><tbody>${L.map(([k, m]) => `<tr><td>${icon(k, {})} ${esc(k.slice(5))}</td><td>${kb(m.bytes)}</td><td>${where[k] ? [...where[k]].join(", ") : ""}</td><td>${m.bytes > 25 * 1048576 ? `<span class="muted small">not included</span>` : `<a href="${rawUrl(k)}" target="_blank" rel="noopener">Raw</a>`}</td></tr>`).join("")}</tbody></table></div>`;
  }
}

/* ---------- SQL ---------- */

function setMain(html) { $("#main").innerHTML = html; }
const RAH = { esc, fmt, rawUrl, tipAttr, facts: () => FACTS };
function route() {
  const h = decodeURIComponent(location.hash.replace(/^#\/?/, ""));
  const parts = h.split("/");
  closeModal();
  if (!h) { setMain(pageOverview()); markNav(""); }
  else if (parts[0] === "step") { setMain(pageStep(parts[1], parts[2])); stepViz(parts[1]); initPeeks(); markNav("step/" + parts[1]); if (parts[2] != null) setTimeout(() => { const t = $("#task-" + parts[2]); if (t) t.scrollIntoView({ behavior: "smooth", block: "start" }); }, 50); }
  else if (parts[0] === "files") { pageFiles(parts.slice(1).join("/")); markNav("files"); }
  else if (parts[0] === "doc") { pageDoc(parts[1]); markNav("doc/" + parts[1]); }
  else if (parts[0] === "glossary") { setMain(pageGlossary()); markNav("glossary"); }
  else if (parts[0] === "analysis" && window.ANALYSIS) { window.ANALYSIS.render(parts[1], parts.slice(2), RAH); markNav("analysis/" + (parts[1] || "example")); }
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
