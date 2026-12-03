/* Analysis pages of the methodology site: an editable worked example and a calculator for every aligned pair.
   Every number is computed in the browser with the definitions of r4_analysis.py / r4b_metrics.py:
     matchings: consistent = in both alignments; differing = made by one method only (kinds: shares its A residue, its B
     residue, both, or no residue with the other alignment). Disagreement = differing / (consistent + differing)
     (= 1 - Jaccard similarity).
     base pairs: a residue aligned by one method only counts as matched differently; base pairs with a residue aligned by
     neither method are left out; case = number of residues matched differently (0, 1, 2). */
(function () {
"use strict";
const RF = "#D55E00", ST = "#0072B2";
let RA;   // helpers exported by app.js
const $ = (s, el) => (el || document).querySelector(s);
const pct = (n, d) => d ? (100 * n / d).toFixed(1) + "%" : "–";
const CASE = { cons: "consistent", A: "differing: shared residue in A", B: "differing: shared residue in B", AB: "differing: shared residues in A and B", none: "differing: no shared residue" };

/* ---------------- core definitions (shared by both pages) ---------------- */
function classify(R, S) {
  // R, S: arrays of [a, b] (one-to-one). Returns every distinct matching with its case.
  const key = m => m[0] + "\u0001" + m[1];
  const Rk = new Set(R.map(key)), Sk = new Set(S.map(key));
  const Ra = new Map(R), Sa = new Map(S), Rb = new Map(R.map(([a, b]) => [b, a])), Sb = new Map(S.map(([a, b]) => [b, a]));
  const out = [];
  for (const m of R) if (Sk.has(key(m))) out.push({ a: m[0], b: m[1], in: "both", c: "cons" });
  for (const [meth, mine, oa, ob, ok] of [["Rfam", R, Sa, Sb, Sk], ["STAR3D", S, Ra, Rb, Rk]])
    for (const m of mine) {
      if (ok.has(key(m))) continue;
      const ca = oa.has(m[0]), cb = ob.has(m[1]);
      out.push({ a: m[0], b: m[1], in: meth, c: ca && cb ? "AB" : ca ? "A" : cb ? "B" : "none", oa: oa.get(m[0]), ob: ob.get(m[1]) });
    }
  const n = { cons: 0, A: 0, B: 0, AB: 0, none: 0 };
  out.forEach(m => n[m.c]++);
  n.dif = n.A + n.B + n.AB + n.none;  // differing = every matching made by one method only
  return { list: out, n, Ra, Sa, Rb, Sb };
}
const flip = c => c.length === 3 ? c[0] + c[2] + c[1] : c;
function basePairs(pairsA, pairsB, seqA, seqB, K) {
  // pairsX: [{i, j, cls}] annotated in RNA X; returns one row per base pair and side
  const has = (P, x, y, c) => P.some(p => (p.i === x && p.j === y && p.cls === c) || (p.i === y && p.j === x && flip(p.cls) === c));
  const rows = [];
  for (const [side, P, Q, seq, tseq, M1, M2] of [["A", pairsA, pairsB, seqA, seqB, K.Ra, K.Sa], ["B", pairsB, pairsA, seqB, seqA, K.Rb, K.Sb]])
    for (const p of P) {
      const r = { side, i: p.i, j: p.j, cls: p.cls, letters: (seq[p.i] || "?") + (seq[p.j] || "?") };
      r.type = p.cls === "cWW" && ["AU", "UA", "GC", "CG", "GU", "UG"].includes(r.letters) ? "canonical" : "noncanonical";
      r.ri = M1.get(p.i); r.rj = M1.get(p.j); r.si = M2.get(p.i); r.sj = M2.get(p.j);
      // evaluated unless a residue is aligned by neither method; a residue aligned by one method only counts as different
      r.joint = !((r.ri == null && r.si == null) || (r.rj == null && r.sj == null));
      r.rd = r.joint ? (r.ri != r.si) + (r.rj != r.sj) : null;
      r.rk = r.ri != null && r.rj != null && has(Q, r.ri, r.rj, p.cls);
      r.sk = r.si != null && r.sj != null && has(Q, r.si, r.sj, p.cls);
      r.tl = r.ri != null && r.rj != null ? (tseq[r.ri] || "?") + (tseq[r.rj] || "?") : "";
      rows.push(r);
    }
  return rows;
}
function bpSummary(rows) {
  const j = rows.filter(r => r.joint), at = j.filter(r => r.rd > 0), out = { joint: j.length, excluded: rows.length - j.length, at: at.length };
  for (const t of ["canonical", "noncanonical"]) {
    const x = j.filter(r => r.type === t), c = x.filter(r => r.rd === 0), d = x.filter(r => r.rd > 0), kept = c.filter(r => r.rk);
    out[t] = { n: x.length, c0: c.length, c1: x.filter(r => r.rd === 1).length, c2: x.filter(r => r.rd === 2).length, kept: kept.length,
      subst: kept.filter(r => r.letters !== r.tl).length, d: d.length,
      ro: d.filter(r => r.rk && !r.sk).length, so: d.filter(r => r.sk && !r.rk).length, both: d.filter(r => r.rk && r.sk).length, none: d.filter(r => !r.rk && !r.sk).length };
  }
  out.nonc_at = at.filter(r => r.type === "noncanonical").length;
  return out;
}

/* ---------------- drawing ---------------- */
function strip(K, seqA, seqB, idsA, idsB, opt) {
  // idsX: residue identifiers in order; matchings drawn as lines (consistent grey, Rfam orange, STAR3D blue)
  const w = opt.w || 26, h = opt.h || 120, x0 = 34, pad = 6;
  const xa = new Map(idsA.map((r, k) => [r, x0 + k * w])), xb = new Map(idsB.map((r, k) => [r, x0 + k * w]));
  const W = x0 + Math.max(idsA.length, idsB.length) * w + 10, yA = 26, yB = h - 26;
  let s = `<svg class="anl-strip" ${opt.fit ? `width="100%" style="max-width:${W}px;height:auto"` : `width="${W}" height="${h}"`} viewBox="0 0 ${W} ${h}" role="img" aria-label="Rfam and STAR3D matchings">`;
  s += `<text x="4" y="${yA + 4}" class="lab">A</text><text x="4" y="${yB + 4}" class="lab">B</text>`;
  for (const m of K.list) {
    if (!xa.has(m.a) || !xb.has(m.b)) continue;
    const col = m.c === "cons" ? "var(--muted)" : m.in === "Rfam" ? RF : ST, off = m.c === "cons" ? 0 : m.in === "Rfam" ? -2 : 2;
    s += `<line x1="${xa.get(m.a) + off}" y1="${yA + 9}" x2="${xb.get(m.b) + off}" y2="${yB - 11}" stroke="${col}" stroke-width="${m.c === "cons" ? 1.2 : 2.2}" opacity="${m.c === "cons" ? 0.55 : 1}"><title>${RA.esc(`A ${m.a} – B ${m.b}: ${m.in === "both" ? "both alignments" : m.in + " only"} (${CASE[m.c]})`)}</title></line>`;
  }
  const every = w < 20 ? 5 : 1;
  idsA.forEach((r, k) => s += `<text x="${xa.get(r)}" y="${yA + 4}" class="nt" text-anchor="middle">${RA.esc(seqA[r] || "")}</text>` + (opt.nums && k % every === 0 ? `<text x="${xa.get(r)}" y="${yA - 10}" class="num" text-anchor="middle">${RA.esc(r)}</text>` : ""));
  idsB.forEach((r, k) => s += `<text x="${xb.get(r)}" y="${yB + 4}" class="nt" text-anchor="middle">${RA.esc(seqB[r] || "")}</text>` + (opt.nums && k % every === 0 ? `<text x="${xb.get(r)}" y="${yB + 20}" class="num" text-anchor="middle">${RA.esc(r)}</text>` : ""));
  return s + `</svg>`;
}
const legend = `<div class="anl-legend"><span><i style="background:${RF}"></i>Rfam only</span><span><i style="background:${ST}"></i>STAR3D only</span><span><i style="background:var(--muted)"></i>both alignments (consistent)</span></div>`;
function caseTiles(n) {
  return `<div class="anl-tiles">${[["Consistent", n.cons, "cons"], ["Differing: shared residue in A", n.A, "A"], ["Differing: shared residue in B", n.B, "B"], ["Differing: shared in A and B", n.AB, "AB"], ["Differing: no shared residue", n.none, "none"]]
    .map(([l, v, c]) => `<div class="anl-tile c-${c}"${RA.tipAttr(CASE[c])}><b>${RA.fmt(v)}</b><span>${l}</span></div>`).join("")}</div>`;
}
function formula(n) {
  return `<div class="anl-formula">Disagreement = <span class="fr">differing</span> / (<span class="fr">consistent</span> + <span class="fr">differing</span>)
    = ${RA.fmt(n.dif)} / (${RA.fmt(n.cons)} + ${RA.fmt(n.dif)}) = <b>${pct(n.dif, n.cons + n.dif)}</b>
    <div class="note">Differing = ${RA.fmt(n.A)} (shared residue in A) + ${RA.fmt(n.B)} (in B) + ${RA.fmt(n.AB)} (in both) + ${RA.fmt(n.none)} (no shared residue) = ${RA.fmt(n.dif)}.</div></div>`;
}

/* ---------------- page 1: worked example ---------------- */
const TOY = {
  A: "GGCGAAAGCC", B: "GACGAAAGUC",
  pA: [{ i: 1, j: 10, cls: "cWW" }, { i: 2, j: 9, cls: "cWW" }, { i: 3, j: 8, cls: "cWW" }, { i: 5, j: 7, cls: "tSH" }],
  pB: [{ i: 1, j: 10, cls: "cWW" }, { i: 2, j: 9, cls: "cWW" }, { i: 3, j: 8, cls: "cWW" }, { i: 5, j: 7, cls: "tSH" }],
  presets: {
    "Identical alignments": { R: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], S: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10] },
    "STAR3D shifts the loop by one position": { R: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], S: [1, 2, 3, 0, 4, 5, 6, 8, 9, 10] },
    "STAR3D shifts one strand of the stem": { R: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], S: [1, 2, 3, 4, 5, 6, 7, 9, 10, 0] },
    "STAR3D aligns only part of the RNA": { R: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], S: [0, 0, 0, 4, 5, 6, 7, 0, 0, 0] }
  }
};
let toy = { R: [], S: [] };
function toyLoad(name) { const p = TOY.presets[name]; toy = { R: p.R.slice(), S: p.S.slice(), name }; }
function toyPairs(arr) { return arr.map((b, k) => b ? [k + 1, b] : null).filter(Boolean); }
function toyRender() {
  const el = $("#anl-toy");
  if (!el) return;
  const seqA = Object.fromEntries([...TOY.A].map((c, k) => [k + 1, c])), seqB = Object.fromEntries([...TOY.B].map((c, k) => [k + 1, c]));
  const ids = [...TOY.A].map((c, k) => k + 1);
  const K = classify(toyPairs(toy.R), toyPairs(toy.S));
  const opts = (sel, k, meth) => `<select data-k="${k}" data-m="${meth}" aria-label="${meth} partner of A${k + 1}"><option value="0">–</option>${ids.map(b => `<option value="${b}"${sel === b ? " selected" : ""}>B${b} ${TOY.B[b - 1]}</option>`).join("")}</select>`;
  const rows = K.list.filter(m => m.c !== "cons").sort((x, y) => x.a - y.a || x.b - y.b);
  const bp = basePairs(TOY.pA, TOY.pB, seqA, seqB, K), sm = bpSummary(bp);
  const exp = m => m.c === "A" ? `A${m.a} is aligned to B${m.b} by ${m.in} and to B${m.oa} by the other method`
    : m.c === "B" ? `B${m.b} is aligned to A${m.a} by ${m.in} and to A${m.ob} by the other method`
    : m.c === "AB" ? `A${m.a} also goes to B${m.oa} and B${m.b} to A${m.ob} in the other alignment`
    : `neither A${m.a} nor B${m.b} is aligned by the other method`;
  el.innerHTML = `
  <div class="anl-presets">${Object.keys(TOY.presets).map(n => `<button class="btn small ${toy.name === n ? "" : "ghost"}" data-preset="${RA.esc(n)}">${RA.esc(n)}</button>`).join("")}</div>
  <div class="grid2 anl-grid">
    <div class="card"><h4>Alignments (edit the partners)</h4>
      <table class="anl-edit"><tr><th>A residue</th><th style="color:${RF}">Rfam partner</th><th style="color:${ST}">STAR3D partner</th></tr>
      ${ids.map(k => `<tr><td>A${k} <b>${TOY.A[k - 1]}</b></td><td>${opts(toy.R[k - 1], k - 1, "R")}</td><td>${opts(toy.S[k - 1], k - 1, "S")}</td></tr>`).join("")}</table>
      <p class="note">Each alignment is one-to-one: choosing a B residue already used by the same method frees it from the other A residue.</p></div>
    <div class="card"><h4>Matchings</h4><div class="anl-scroll">${strip(K, seqA, seqB, ids, ids, { w: 30, h: 130, nums: true, fit: true })}</div>${legend}
      ${caseTiles(K.n)}${formula(K.n)}</div>
  </div>
  <div class="card"><h4>Differing matchings (present in one alignment only)</h4>
    ${rows.length ? `<div class="anl-scroll"><table><tr><th>Matching</th><th>In</th><th>Case</th><th>Why</th></tr>${rows.map(m => `<tr><td>A${m.a}–B${m.b}</td><td style="color:${m.in === "Rfam" ? RF : ST}">${m.in}</td><td>${CASE[m.c]}</td><td class="note">${exp(m)}</td></tr>`).join("")}</table></div>` : `<p class="note">None: the two alignments are identical.</p>`}</div>
  <div class="card"><h4>Base pairs carried through both alignments</h4>
    <p class="note">RNA A has the pairs 1–10, 2–9, 3–8 (cWW) and 5–7 (tSH, noncanonical); RNA B has the same pairs, with A–U at 2–9 where A has G–C. Each pair is carried to the other RNA by each alignment.</p>
    <div class="anl-scroll"><table class="anl-nw"><tr><th>In</th><th>Pair</th><th>Class</th><th>Type</th><th>Evaluated?</th><th>Residues matched differently</th><th style="color:${RF}">Rfam: partners, kept?</th><th style="color:${ST}">STAR3D: partners, kept?</th><th>Bases</th></tr>
    ${bp.map(r => `<tr class="${r.joint ? "" : "dim"}"><td>${r.side}</td><td>${r.i}–${r.j}</td><td>${r.cls}</td><td>${r.type}</td><td>${r.joint ? "yes" : "no: a residue aligned by neither method"}</td><td>${r.joint ? r.rd : "–"}</td>
      <td>${r.ri && r.rj ? `${r.ri}–${r.rj} ${r.rk ? "✓" : "✗"}` : "not aligned"}</td><td>${r.si && r.sj ? `${r.si}–${r.sj} ${r.sk ? "✓" : "✗"}` : "not aligned"}</td>
      <td>${r.letters}${r.tl ? " → " + r.tl + (r.rd === 0 && r.rk && r.tl !== r.letters ? " (substitution)" : "") : ""}</td></tr>`).join("")}</table></div>
    <div class="grid2"><div>${bpBlock(sm)}</div><div>${rateBlock(sm)}</div></div></div>`;
  el.querySelectorAll("[data-preset]").forEach(b => b.onclick = () => { toyLoad(b.dataset.preset); toyRender(); });
  el.querySelectorAll("select[data-m]").forEach(s => s.onchange = () => {
    const arr = s.dataset.m === "R" ? toy.R : toy.S, k = +s.dataset.k, v = +s.value;
    if (v) arr.forEach((x, q) => { if (x === v && q !== k) arr[q] = 0; });
    arr[k] = v; toy.name = null; toyRender();
  });
}
function bpBlock(s) {
  const t = s.canonical, u = s.noncanonical;
  return `<h4>Three cases (evaluated base pairs: ${s.joint}; left out, a residue aligned by neither method: ${s.excluded})</h4>
  <table><tr><th></th><th>Canonical</th><th>Noncanonical</th></tr>
  <tr><td>both residues matched the same (consistent)</td><td>${t.c0}</td><td>${u.c0}</td></tr>
  <tr><td>one residue matched differently</td><td>${t.c1}</td><td>${u.c1}</td></tr>
  <tr><td>both residues matched differently</td><td>${t.c2}</td><td>${u.c2}</td></tr>
  <tr><td>consistent: conserved / with substitution</td><td>${t.kept} / ${t.subst}</td><td>${u.kept} / ${u.subst}</td></tr>
  <tr><td>at a disagreement: kept by Rfam only / STAR3D only / both / neither</td><td>${t.ro} / ${t.so} / ${t.both} / ${t.none}</td><td>${u.ro} / ${u.so} / ${u.both} / ${u.none}</td></tr></table>`;
}
function rateBlock(s) {
  const t = s.canonical, u = s.noncanonical;
  return `<h4>Rates</h4><div class="anl-formula">Rate A = noncanonical pairs at a disagreement / all pairs at a disagreement = ${s.nonc_at} / ${s.at} = <b>${pct(s.nonc_at, s.at)}</b></div>
  <div class="anl-formula">Rate B (canonical) = ${t.d} / ${t.n} = <b>${pct(t.d, t.n)}</b><br>Rate B (noncanonical) = ${u.d} / ${u.n} = <b>${pct(u.d, u.n)}</b></div>
  <div class="anl-formula">Substitution = conserved with different bases / conserved = ${t.subst + u.subst} / ${t.kept + u.kept} = <b>${pct(t.subst + u.subst, t.kept + u.kept)}</b></div>`;
}
function totals() {
  const F = RA.facts(), m = F.metrics;
  if (!m) return "";
  const c = m.categories, ann = ["FR3D", "MC-Annotate"];
  const row = (a) => {
    const d = m.base_pairs[a], t = d.canonical, u = d.noncanonical, ta = t.at_disagreement.all, ua = u.at_disagreement.all;
    return `<tr><td>${a}</td><td>${RA.fmt(d.evaluated_n)}</td><td>${d.rate_a_noncanonical_pct}%</td><td>${t.rate_b_at_disagreement_pct}% / ${u.rate_b_at_disagreement_pct}%</td>
      <td>${ta.kept_rfam_pct}% / ${ta.kept_star3d_pct}%</td><td>${ua.kept_rfam_pct}% / ${ua.kept_star3d_pct}%</td><td>${t.consistent.conserved_pct}% (${t.consistent.substituted_pct_of_conserved}% substituted)</td></tr>`;
  };
  return `<div class="card"><h4>The same calculation over all ${RA.fmt(m.all.pairs)} aligned pairs</h4>
    ${caseTiles({ cons: c.consistent, A: c.conflict_A, B: c.conflict_B, AB: c.conflict_AB, none: c.unmatched_other })}
    ${formula({ cons: c.consistent, A: c.conflict_A, B: c.conflict_B, AB: c.conflict_AB, none: c.unmatched_other, dif: c.conflict_A + c.conflict_B + c.conflict_AB + c.unmatched_other })}
    <p class="note">In the ${m.star3d_coverage_ge_0_9.pairs} pairs in which STAR3D aligns at least 90% of the Rfam correspondences: ${m.star3d_coverage_ge_0_9.disagreement_pct}%.</p>
    <div class="anl-scroll"><table><tr><th>Annotator</th><th>Base pairs evaluated</th><th>Rate A</th><th>Rate B canonical / noncanonical</th><th>Canonical at a disagreement kept, Rfam / STAR3D</th><th>Noncanonical at a disagreement kept, Rfam / STAR3D</th><th>Consistent canonical conserved</th></tr>${ann.map(row).join("")}</table></div>
    <p class="note">Source: <button class="linkbtn" data-open="repo:outputs_realign/r4/metrics.json">metrics.json</button> (r4b_metrics.py).</p></div>`;
}
const DEFS = `<div class="defs"><h5>Definitions</h5><dl>
  <dt>Consistent</dt><dd>a residue correspondence made by both methods (present in the Rfam and in the STAR3D alignment).</dd>
  <dt>Differing</dt><dd>a residue correspondence made by only one method. It includes all four kinds: (1) it shares its residue in A with a different correspondence of the other alignment; (2) it shares its residue in B; (3) it shares both; (4) it shares no residue, because the other method leaves both residues unaligned (“no matching is also different from matching”).</dd></dl>
  <div class="defs-formula">Disagreement = differing / (consistent + differing)</div><p class="small">Equal to 1 − Jaccard similarity of the two alignments.</p></div>`;
function pageExample(el) {
  if (!toy.name && !toy.R.length) toyLoad("STAR3D shifts the loop by one position");
  el.innerHTML = `<div class="crumb"><a href="#/">Overview</a> / Analysis</div><h1>Worked example: counting disagreements</h1>
  <div class="purpose"><h5>Purpose</h5><p>Show, on a small hairpin that can be edited, exactly how matchings are classified, how the disagreement is calculated and how base pairs are evaluated. The definitions are those used for the full dataset.</p></div>${DEFS}
  <p>Select a scenario or change any partner; every number below is recomputed. Rfam aligns the hairpin column by column; STAR3D proposes another alignment.</p>
  <div id="anl-toy"></div>${totals()}`;
  toyRender();
}

/* ---------------- page 2: calculator for any aligned pair ---------------- */
let INDEX = null;
const DATA = "repo:outputs_realign/results_site/data/";
async function pagePair(el, pid) {
  el.innerHTML = `<div class="crumb"><a href="#/">Overview</a> / Analysis</div><h1>Pair calculator</h1>
  <div class="purpose"><h5>Purpose</h5><p>Recompute, for any aligned pair, the matching cases, the disagreement and the base-pair outcomes directly from the Rfam and STAR3D alignments, and check them against the values produced by r4_analysis.py.</p></div>${DEFS}
  <div class="anl-controls"><select id="anl-fam" aria-label="Family"></select><select id="anl-pair" aria-label="Pair"></select></div><div id="anl-out"><p class="muted">Loading…</p></div>`;
  try { if (!INDEX) INDEX = await fetch(RA.rawUrl(DATA + "pairs_index.json")).then(r => r.json()); }
  catch (e) { $("#anl-out").innerHTML = `<div class="err">Pair data not found. Run scripts/realign/r7_results_site.py.</div>`; return; }
  const ok = INDEX.filter(p => p.st === "ok");
  pid = pid || (ok.find(p => p.id.includes("9j1m") && p.id.includes("9n5t")) || ok[0]).id;
  const cur = ok.find(p => p.id === pid) || ok[0];
  const fams = [...new Set(ok.map(p => p.fam))];
  $("#anl-fam").innerHTML = fams.map(f => `<option value="${f}"${f === cur.fam ? " selected" : ""}>${f} ${RA.esc((ok.find(p => p.fam === f) || {}).fn || "")} (${ok.filter(p => p.fam === f).length} pairs)</option>`).join("");
  const fill = f => { $("#anl-pair").innerHTML = ok.filter(p => p.fam === f).sort((x, y) => (y.dis || 0) - (x.dis || 0)).map(p => `<option value="${RA.esc(p.id)}"${p.id === cur.id ? " selected" : ""}>${RA.esc(p.a)} – ${RA.esc(p.b)} · ${pct(p.dif, p.cons + p.dif)}</option>`).join(""); };
  fill(cur.fam);
  $("#anl-fam").onchange = () => { fill($("#anl-fam").value); location.hash = "#/analysis/pair/" + encodeURIComponent($("#anl-pair").value); };
  $("#anl-pair").onchange = () => { location.hash = "#/analysis/pair/" + encodeURIComponent($("#anl-pair").value); };
  let d;
  try { d = await fetch(RA.rawUrl(DATA + "pairs/" + cur.id + ".json")).then(r => r.json()); }
  catch (e) { $("#anl-out").innerHTML = `<div class="err">Could not load the pair.</div>`; return; }
  renderPair(d, cur);
}
function renderPair(d, idx) {
  const K = classify(d.rfam, d.star3d), n = K.n;
  const seqA = Object.fromEntries(d.A.residues), seqB = Object.fromEntries(d.B.residues);
  const idsA = d.A.residues.map(r => r[0]), idsB = d.B.residues.map(r => r[0]);
  const agree = n.cons === idx.cons && n.dif === idx.dif && n.dif === d.differing && n.none === d.differing_no_shared_residue && n.none === idx.nos;
  const rows = K.list.filter(m => m.c !== "cons");
  const bpRows = ann => d.base_pairs.filter(x => x[0] === ann);
  const bpCheck = d.base_pairs.every(x => {
    const M1 = x[1] === "A" ? K.Ra : K.Rb, M2 = x[1] === "A" ? K.Sa : K.Sb;
    const joint = [M1.get(x[2]), M1.get(x[3]), M2.get(x[2]), M2.get(x[3])].every(v => v != null);
    const ev = !((M1.get(x[2]) == null && M2.get(x[2]) == null) || (M1.get(x[3]) == null && M2.get(x[3]) == null));
    const rd = ev ? String((M1.get(x[2]) != M2.get(x[2])) + (M1.get(x[3]) != M2.get(x[3]))) : "";
    return (joint ? "yes" : "no") === x[10] && rd === String(x[11]);
  });
  const out = $("#anl-out");
  out.innerHTML = `
  <div class="grid2"><div class="card"><b>RNA A</b> ${RA.esc(d.A.chain)} · <i>${RA.esc(d.A.species)}</i><br><span class="note">region ${RA.esc(d.A.region)} · seed ${RA.esc(d.A.seed_row)}</span></div>
  <div class="card"><b>RNA B</b> ${RA.esc(d.B.chain)} · <i>${RA.esc(d.B.species)}</i><br><span class="note">region ${RA.esc(d.B.region)} · seed ${RA.esc(d.B.seed_row)}</span></div></div>
  <div class="card"><h4>Matchings: ${d.rfam.length} Rfam, ${d.star3d.length} STAR3D</h4>${caseTiles(n)}${formula(n)}
    <p class="${agree ? "okline" : "err"}">${agree ? "✓ Identical to the values written by r4_analysis.py (outputs_realign/r4/pairs.tsv)." : "Differs from r4_analysis.py output."}</p>
    <div class="anl-scroll" id="anl-strip">${strip(K, seqA, seqB, idsA, idsB, { w: 14, h: 120, nums: true })}</div>${legend}</div>
  <div class="card"><h4>Differing matchings, present in one alignment only (${rows.length})</h4>
    ${rows.length ? `<div class="anl-scroll anl-tall"><table><tr><th>In</th><th>A residue</th><th>B residue</th><th>Case</th><th>Other alignment places</th></tr>${rows.sort((x, y) => String(x.a).localeCompare(String(y.a), undefined, { numeric: true })).map(m => `<tr><td style="color:${m.in === "Rfam" ? RF : ST}">${m.in}</td><td>${RA.esc(m.a)} ${RA.esc(seqA[m.a] || "")}</td><td>${RA.esc(m.b)} ${RA.esc(seqB[m.b] || "")}</td><td>${CASE[m.c]}</td><td class="note">${m.oa != null ? `A ${RA.esc(m.a)} → B ${RA.esc(m.oa)}` : ""}${m.oa != null && m.ob != null ? "; " : ""}${m.ob != null ? `B ${RA.esc(m.b)} → A ${RA.esc(m.ob)}` : ""}${m.oa == null && m.ob == null ? "residues not aligned" : ""}</td></tr>`).join("")}</table></div>` : `<p class="note">None.</p>`}</div>
  <div class="card"><h4>Base pairs</h4><div class="anl-controls"><select id="anl-ann" aria-label="Annotator"><option>FR3D</option><option>MC-Annotate</option></select></div><div id="anl-bp"></div>
    <p class="${bpCheck ? "okline" : "err"}">${bpCheck ? "✓ The case of every base pair recomputed here equals residues_differing in base_pairs.tsv.gz." : "Base-pair cases differ from base_pairs.tsv.gz."}</p></div>
  <div class="card"><h4>Distances to the two proposed partners (${d.geometry.length} residues)</h4>
    ${d.geometry.length ? `<div class="anl-scroll anl-tall"><table><tr><th>Residue</th><th style="color:${RF}">Rfam partner</th><th>C1′–C1′ (Å)</th><th style="color:${ST}">STAR3D partner</th><th>C1′–C1′ (Å)</th><th>Closer</th></tr>${d.geometry.map(g => `<tr><td>${g[0]} ${RA.esc(g[1])}</td><td>${RA.esc(g[2])}</td><td>${g[4] === "" ? "–" : (+g[4]).toFixed(1)}</td><td>${RA.esc(g[3])}</td><td>${g[5] === "" ? "–" : (+g[5]).toFixed(1)}</td><td>${RA.esc(g[6] || "–")}</td></tr>`).join("")}</table></div>` : `<p class="note">No residue is placed differently.</p>`}
    <p class="note">Distances in the STAR3D superposition; source geometry.tsv.gz.</p></div>`;
  const drawBp = () => {
    const ann = $("#anl-ann").value, R = bpRows(ann);
    // rows: [annotator, side, i, j, cls, letters, type, status, rfam_same, star3d_same, joint, rd, rfam_target_letters, star3d_target_letters]
    const rows = R.map(x => ({ side: x[1], i: x[2], j: x[3], cls: x[4], letters: x[5], type: x[6], rk: x[8] === "yes", sk: x[9] === "yes", joint: x[11] !== "", rd: x[11] === "" ? null : +x[11], tl: x[12] || "" }));
    const s = bpSummary(rows), at = rows.filter(r => r.joint && r.rd > 0);
    $("#anl-bp").innerHTML = `<div class="grid2"><div>${bpBlock(s)}</div><div>${rateBlock(s)}</div></div>
      <h4>Base pairs at a disagreement (${at.length})</h4>${at.length ? `<div class="anl-scroll anl-tall"><table class="anl-nw"><tr><th>In</th><th>Pair</th><th>Class</th><th>Bases</th><th>Type</th><th>Residues matched differently</th><th style="color:${RF}">kept, Rfam</th><th style="color:${ST}">kept, STAR3D</th></tr>${at.map(r => `<tr><td>${r.side}</td><td>${RA.esc(r.i)}–${RA.esc(r.j)}</td><td>${r.cls}</td><td>${r.letters}</td><td>${r.type}</td><td>${r.rd}</td><td>${r.rk ? "✓" : "✗"}</td><td>${r.sk ? "✓" : "✗"}</td></tr>`).join("")}</table></div>` : `<p class="note">None.</p>`}`;
  };
  $("#anl-ann").onchange = drawBp;
  drawBp();
  const first = rows.map(m => idsA.indexOf(m.a)).filter(k => k >= 0).sort((x, y) => x - y)[0];
  if (first != null) $("#anl-strip").scrollLeft = Math.max(0, 34 + first * 14 - 200);
}

/* ---------------- page 3: plain-language explanation of the evaluation ---------------- */
const EVAL = "repo:outputs_realign/r4/evaluation.json";
const n0 = v => (v || 0).toLocaleString("en-US");
function proxSvg() {
  // A9 with its two proposed partners in RNA B (illustrative distances, as in Fig. 1C of the paper)
  const c = (x, y, t, stroke, fill) => `<circle cx="${x}" cy="${y}" r="17" fill="${fill}" stroke="${stroke}" stroke-width="2.5"/><text x="${x}" y="${y + 5}" text-anchor="middle" font-size="14" font-weight="700" fill="#111">${t}</text>`;
  return `<svg viewBox="0 0 400 170" width="400" style="max-width:100%;height:auto" role="img" aria-label="Residue A9 and its two proposed partners">
    <line x1="230" y1="40" x2="180" y2="130" stroke="${RF}" stroke-width="3"/><line x1="230" y1="40" x2="310" y2="130" stroke="${ST}" stroke-width="3"/>
    <text x="196" y="90" text-anchor="end" font-size="13" fill="currentColor">Rfam: 6.5 Å</text>
    <text x="280" y="90" font-size="13" fill="currentColor">STAR3D: 0.7 Å</text>
    ${c(230, 40, "A9", "#00756e", "#d4ece9")}${c(180, 130, "B9", RF, "#f7e8c6")}${c(310, 130, "B10", ST, "#f7e8c6")}
    <text x="8" y="44" font-size="12" fill="currentColor">RNA A</text><text x="8" y="134" font-size="12" fill="currentColor">RNA B</text></svg>`;
}
function verdictTable(v) {
  const row = (label, s, r, note) => `<tr><td>${label}</td><td style="color:${ST};font-weight:600">${s}</td><td style="color:${RF};font-weight:600">${r}</td><td class="note">${note}</td></tr>`;
  return `<table><tr><th>Outcome for a residue</th><th>Supports STAR3D</th><th>Supports Rfam</th><th>Meaning</th></tr>
    ${row("Both criteria agree", n0(v.both_STAR3D), n0(v.both_Rfam), "strongest evidence")}
    ${row("Only spatial proximity decides", n0(v.geometry_only_STAR3D), n0(v.geometry_only_Rfam), "the residue has no deciding base pair")}
    ${row("Only base pairs decide", n0(v.base_pairs_only_STAR3D), n0(v.base_pairs_only_Rfam), "the distances could not be measured")}
    <tr><td>The two criteria disagree</td><td colspan="2" style="font-weight:600">${n0(v.conflict)}</td><td class="note">no verdict</td></tr>
    <tr><td>Neither criterion decides</td><td colspan="2" style="font-weight:600">${n0(v.undecided)}</td><td class="note">no verdict</td></tr></table>`;
}
async function pageEval(el) {
  el.innerHTML = `<div class="crumb"><a href="#/">Overview</a> / Analysis</div><h1>How the evaluation works</h1>
  <div class="purpose"><h5>Purpose</h5><p>Where the Rfam and STAR3D alignments differ, which one do the 3D structures support? This page explains, in plain terms, the two checks we apply where the alignments give a residue two different partners, and how their answers are combined. Every count on this page is read from the analysis output.</p></div>
  <div id="ev-out"><p class="muted">Loading…</p></div>`;
  let E;
  try { E = await fetch(RA.rawUrl(EVAL)).then(r => r.json()); }
  catch (e) { $("#ev-out").innerHTML = `<div class="err">evaluation.json not found. Run scripts/realign/r4c_evaluation.py.</div>`; return; }
  const o = E.by_outcome, R = E.recommended, g = R.geometry, b = R.base_pairs, v = R.verdict, om = E.one_method_described;
  const mg = m => E.geometry_sensitivity["c1|unbiased|" + m].star3d_share_of_decided;
  const both = v.both_STAR3D + v.both_Rfam, dec = both + v.conflict;
  $("#ev-out").innerHTML = `
  <div class="card"><h4>1 · Which residues are evaluated</h4>
    <p>The two alignments treat <b>${n0(E.residues)}</b> residues (in RNA A or RNA B, across all aligned pairs) differently. There are three situations:</p>
    <ul><li><b>Different partners</b> (${n0(o.different)}): both alignments pair the residue with a residue of the other RNA, but not the same one. <b>These residues are judged</b>: there are two real partners to compare.</li>
    <li><b>Aligned by Rfam only</b> (${n0(o.rfam_only)}): Rfam gives the residue a partner; STAR3D leaves it unaligned.</li>
    <li><b>Aligned by STAR3D only</b> (${n0(o.star3d_only)}): STAR3D gives the residue a partner; Rfam leaves it unaligned.</li></ul>
    <p>A residue aligned by one method only has no second partner to compare with, so it is <b>described, not judged</b>: its single partner lies at a median distance of ${om.rfam_only.partner_distance_quartiles_A[1]} Å (Rfam only) and ${om.star3d_only.partner_distance_quartiles_A[1]} Å (STAR3D only). Residues on which both alignments agree are not evaluated: there is nothing to decide.</p></div>
  <div class="card"><h4>2 · Check one: spatial proximity</h4>
    <div class="grid2"><div>
    <p><b>Idea.</b> If two residues truly correspond, they sit in the same place once the two 3D structures are laid on top of each other.</p>
    <p><b>How.</b> We place RNA B onto RNA A using only the correspondences that <i>both</i> alignments agree on, so the overlay favours neither method (STAR3D's own overlay is not used, because it is built from STAR3D's answer). The overlay is fitted on the agreed correspondences near the residue (within 10 residues on either side, if at least five exist), otherwise on all agreed correspondences of the pair. We then measure the distance between C1′ atoms (one atom per nucleotide, where the base joins the sugar) from the residue to each proposed partner.</p>
    <p><b>Answer.</b> The closer partner wins. No margin is used, so no threshold has to be chosen.</p></div>
    <div>${proxSvg()}<p class="note">Example (illustrative): A9's STAR3D partner lies 0.7 Å away and its Rfam partner 6.5 Å away, so this check supports STAR3D.</p></div></div>
    <p><b>Does the missing margin matter?</b> Very little. Requiring the winner to be closer by 0.5, 1.0 or 2.0 Å changes STAR3D's share of the decided residues from ${mg("0.0")}% to ${mg("0.5")}%, ${mg("1.0")}% and ${mg("2.0")}%.</p>
    <p><b>Result</b> (${n0(R.residues)} residues with different partners). Supports STAR3D for <b>${n0(g.STAR3D)}</b> residues and Rfam for <b>${n0(g.Rfam)}</b>${g.tie ? `; ${n0(g.tie)} exact tie` : ""}; not testable for ${n0(g.no_coordinates)} (pairs with fewer than three agreed correspondences, too few to lay the structures on top of each other, and a few residues without a C1′ atom).</p></div>
  <div class="card"><h4>3 · Check two: base-pair conservation</h4>
    <p><b>Idea.</b> Homologous RNAs keep the same base pairs. A good alignment should map a base pair of one RNA onto a base pair of the same kind in the other.</p>
    <p><b>How.</b> For each base pair of the residue (annotated with FR3D, and checked with MC-Annotate), we follow both alignments to the other RNA and ask whether the two matched residues there form a base pair of the same Leontis–Westhof type (same edges and orientation, for example cWW or tHS). If they do, that alignment <i>keeps</i> the base pair.</p>
    <table><tr><th>Base pair in RNA A</th><th>Rfam maps it to</th><th>STAR3D maps it to</th><th>Kept by</th></tr>
      <tr><td>A3–A8, cWW (canonical)</td><td>B3–B8: a cWW pair ✓</td><td>B3–B9: no pair ✗</td><td style="color:${RF};font-weight:600">Rfam</td></tr>
      <tr><td>A2–A9, tHS (noncanonical)</td><td>B2–B9: no pair ✗</td><td>B2–B10: a tHS pair ✓</td><td style="color:${ST};font-weight:600">STAR3D</td></tr></table>
    <p class="note">Example from Fig. 1D of the paper. Canonical = cWW A–U, G–C and G–U; every other base pair is noncanonical.</p>
    <p><b>Answer.</b> The alignment that keeps more of the residue's base pairs wins (FR3D). A tie, or a residue with no base pair, is undecided.</p>
    <p><b>Result</b> (residues with different partners). Supports Rfam for <b>${n0(b.Rfam)}</b> residues and STAR3D for <b>${n0(b.STAR3D)}</b>; ${n0(b.tie)} ties, ${n0(b.kept_by_neither)} residues whose base pairs neither alignment keeps, and ${n0(b.no_base_pair)} residues without a base pair.</p></div>
  <div class="card"><h4>4 · Combining the two checks</h4>
    <p>Each residue with two different partners gets the answers of both checks, which are then put side by side:</p>${verdictTable(v)}
    <p>Where both checks decide, they agree for <b>${pct(both, dec)}</b> of the residues (${n0(both)} of ${n0(dec)}).</p>
    <p class="note">These verdicts say which alignment the 3D structures support at a residue. They point to places worth a closer look; they are not proof that an alignment is wrong.</p></div>
  <div class="card"><h4>Where to look further</h4>
    <p>The precise procedure and all intermediate values are in step 8 (tasks on the evaluation) and in these files: <button class="linkbtn" data-open="${EVAL}">evaluation.json</button> (summary), <button class="linkbtn" data-open="repo:outputs_realign/r4/evaluation_residues.tsv.gz">evaluation_residues.tsv.gz</button> (one row per residue), script <code>scripts/realign/r4c_evaluation.py</code>. The <a href="#/analysis/pair">pair calculator</a> shows the distances for any aligned pair.</p></div>`;
}

window.ANALYSIS = {
  pages: [{ id: "example", num: "8.A", title: "Worked example: counting disagreements" }, { id: "pair", num: "8.B", title: "Pair calculator" },
          { id: "evaluation", num: "8.C", title: "How the evaluation works" }],
  render(name, rest, helpers) {
    RA = helpers;
    const el = document.querySelector("#main");
    if (name === "evaluation") pageEval(el);
    else if (name === "pair") pagePair(el, rest[0] ? decodeURIComponent(rest[0]) : null);
    else { const k = +rest[0], names = Object.keys(TOY.presets); if (k >= 1 && k <= names.length) toyLoad(names[k - 1]); pageExample(el); }
  }
};
})();
