/* IBD Response Atlas: static, client-side viewer of the atlas data layer.
   Every number shown is read from the JSON files in data/<version>/, which code/06_site_data.py
   builds from the versioned data layer. No external requests, no cookies, no analytics. */
'use strict';

const S = { version: null, meta: null, views: null, genes: null, geneIndex: null };
const cache = new Map();
const $ = (sel, root = document) => root.querySelector(sel);
const main = () => document.getElementById('main');

function getJSON(path) {
  if (!cache.has(path)) {
    cache.set(path, fetch(path, { credentials: 'omit' }).then(r => {
      if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
      return r.json();
    }));
  }
  return cache.get(path);
}
const dpath = f => `data/${S.version}/${f}`;
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
function el(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v == null || v === false) continue;
    if (k === 'class') e.className = v;
    else if (k === 'html') e.innerHTML = v;
    else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else e.setAttribute(k, v === true ? '' : v);
  }
  for (const k of kids.flat(Infinity)) if (k != null && k !== false) e.append(k.nodeType ? k : document.createTextNode(k));
  return e;
}
// replaceChildren does not flatten arrays: always fill containers through put()
function put(node, ...kids) { node.replaceChildren(...kids.flat(Infinity).filter(k => k != null && k !== false && k !== '')); }
const svgEl = (tag, attrs = {}) => {
  const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  return e;
};

// ---------------------------------------------------------------- formatting
const fmtOR = e => {
  if (e == null) return '–';
  const v = Math.exp(e);
  return v >= 100 ? '>99' : v < 0.01 ? '<0.01' : v.toFixed(2);
};
const fmtCI = (lo, hi) => (lo == null || hi == null) ? '' : `${fmtOR(lo)}–${fmtOR(hi)}`;
const fmtP = p => {
  if (p == null) return '–';
  for (const t of [0.01, 0.05, 0.1]) if (p < t && Number(p.toPrecision(2)) >= t) return `<${t}`;  // never round onto a threshold
  return p >= 0.001 ? String(Number(p.toPrecision(2))) : p.toExponential(1).replace('e-', 'e−');
};
const fmtN = n => Number(n).toLocaleString('en-US');
const fmtBytes = b => b >= 1e6 ? `${(b / 1e6).toFixed(1)} MB` : b >= 1e3 ? `${(b / 1e3).toFixed(0)} kB` : `${b} B`;
const query = () => {
  const h = location.hash, i = h.indexOf('?');
  return new URLSearchParams(i < 0 ? '' : h.slice(i + 1));
};

// interaction rows: kind 'interaction' (any section, including the secondary healing view) or the pooled interaction
const isInter = v => v.kind === 'interaction' || v.section === 'interaction';
const SECTIONS = [
  ['anti-TNF', 'Anti-TNF (infliximab, golimumab)'],
  ['anti-integrin', 'Anti-integrin (vedolizumab)'],
  ['anti-IL-12/23', 'Anti-IL-12/23 (ustekinumab)'],
  ['placebo', 'Placebo'],
  ['interaction', 'Drug vs placebo: interaction (ratio of odds ratios)'],
  ['crohns', "Crohn's disease, infliximab (not pooled with UC)"],
  ['same_patients', 'Same patients, another platform or end point (never pooled)'],
];
const FLAG_TEXT_POOLED = ['', 'A component cohort fit raised warnings: see its row before reading the pooled estimate.',
  'A component cohort fit did not meet every convergence criterion: see its row before reading the pooled estimate.'];
const FLAG_TEXT = ['', 'The fit or its profile-likelihood interval raised warnings (small arm or near-separation): read the interval with caution.',
  'The penalized fit did not meet every convergence criterion.'];

// UNIFI's public data are a subset of the trial whose response rates do not match it (results/resource/unifi_subset.tsv,
// written by code/11_unifi_subset.py). Rows that rest on its placebo arm carry a dagger; the full note is on the Methods page.
const subsetView = v => (v.trial === 'UNIFI' && (v.drug === 'placebo' || v.comparator === 'placebo'))
  || (v.kind === 'pooled' && S.views.some(x => x.pooled_into === v.view_id && subsetView(x)));
const dagger = v => subsetView(v) ? el('sup', { title: 'Exploratory: rests on the placebo arm of UNIFI, whose public data are a subset of the trial' }, ' †') : '';
const noteLink = text => el('a', { href: '#/about?to=unifi' }, text);
const subsetNote = () => el('p', { class: 'small' }, '† Exploratory. These estimates rest on the placebo arm of UNIFI, whose public data are a subset of the trial with response rates that do not match it. ', noteLink('Read the UNIFI note'), '.');

// ---------------------------------------------------------------- forest table
function scaleFor(rows) {
  const lim = Math.log(20);
  let lo = -Math.log(2), hi = Math.log(2);
  for (const r of rows) if (r) {
    if (r[1] != null) lo = Math.min(lo, Math.max(r[1], -lim));
    if (r[2] != null) hi = Math.max(hi, Math.min(r[2], lim));
  }
  const pad = (hi - lo) * 0.04;
  return { lo: lo - pad, hi: hi + pad };
}
const TICKS = [0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10, 20];
const PW = 240, PH = 20;
const PM = 12;  // horizontal margin inside the plot column, so end labels are not clipped
const xmap = sc => v => PM + (v - sc.lo) / (sc.hi - sc.lo) * (PW - 2 * PM);
function axisSvg(sc) {
  const x = xmap(sc);
  const s = svgEl('svg', { width: PW, height: 22, class: 'axis', role: 'img', 'aria-label': 'Odds ratio axis, log scale' });
  for (const t of TICKS) {
    const lv = Math.log(t);
    if (lv < sc.lo || lv > sc.hi) continue;
    s.append(svgEl('line', { x1: x(lv), x2: x(lv), y1: 16, y2: 21, stroke: 'currentColor', class: 'ref' }));
    const tx = svgEl('text', { x: x(lv), y: 12, 'text-anchor': 'middle' }); tx.textContent = String(t); s.append(tx);
  }
  return s;
}
function rowSvg(r, sc, pooled) {
  const x = xmap(sc);
  const s = svgEl('svg', { width: PW, height: PH, 'aria-hidden': 'true' });
  s.append(svgEl('line', { x1: x(0), x2: x(0), y1: 0, y2: PH, class: 'ref' }));
  if (!r || r[0] == null) return s;
  const cl = v => Math.min(Math.max(v, sc.lo), sc.hi);
  const lo = r[1] == null ? r[0] : r[1], hi = r[2] == null ? r[0] : r[2];
  s.append(svgEl('line', { x1: x(cl(lo)), x2: x(cl(hi)), y1: PH / 2, y2: PH / 2, class: 'ci' }));
  if (lo < sc.lo) s.append(svgEl('path', { d: `M${x(sc.lo) + 5},${PH / 2 - 4} L${x(sc.lo)},${PH / 2} L${x(sc.lo) + 5},${PH / 2 + 4}`, class: 'ci', fill: 'none' }));
  if (hi > sc.hi) s.append(svgEl('path', { d: `M${x(sc.hi) - 5},${PH / 2 - 4} L${x(sc.hi)},${PH / 2} L${x(sc.hi) - 5},${PH / 2 + 4}`, class: 'ci', fill: 'none' }));
  const cx = x(cl(r[0]));
  if (pooled) s.append(svgEl('path', { d: `M${cx - 6},${PH / 2} L${cx},${PH / 2 - 6} L${cx + 6},${PH / 2} L${cx},${PH / 2 + 6} Z`, class: 'pool' }));
  else s.append(svgEl('rect', { x: cx - 4, y: PH / 2 - 4, width: 8, height: 8, class: 'pt' }));
  return s;
}
function forest(rows, opts = {}) {
  const views = S.views;
  const sc = scaleFor(rows);
  const tb = el('tbody');
  for (const [sec, title] of SECTIONS) {
    const idx = views.map((v, i) => [v, i]).filter(([v]) => v.section === sec);
    if (!idx.length) continue;
    tb.append(el('tr', { class: 'sec' }, el('td', { colspan: 7 }, title)));
    for (const [v, i] of idx) {
      const r = rows[i];
      const pooled = v.kind === 'pooled';
      const flag = r ? r[5] : 0;
      const tr = el('tr', { class: [pooled ? 'pooled' : '', flag ? 'flagged' : '', v.role !== 'primary' ? 'dim' : ''].join(' ').trim() || null,
        title: flag ? (pooled ? FLAG_TEXT_POOLED : FLAG_TEXT)[flag] : (v.note || null) });
      const nTxt = v.n ? `${fmtN(v.n)} (${fmtN(v.responders)})` : '';
      tr.append(
        el('td', { class: 'lab' }, isInter(v) ? `${v.label} (ratio of ORs)` : v.label, dagger(v)),
        el('td', { class: 'num' }, nTxt),
        el('td', { class: 'plot' }, rowSvg(r, sc, pooled)),
        el('td', { class: 'num' }, r ? fmtOR(r[0]) : '–'),
        el('td', { class: 'num' }, r ? fmtCI(r[1], r[2]) : ''),
        el('td', { class: 'num' }, r ? fmtP(r[3]) : ''),
        el('td', { class: 'num' }, opts.showQ === false ? '' : (r ? fmtP(r[4]) : '')));
      tb.append(tr);
    }
  }
  const thead = el('thead', {}, el('tr', {},
    el('th', {}, 'Cohort and arm'), el('th', { class: 'num', title: 'Patients (responders)' }, 'n (resp.)'),
    el('th', {}, axisSvg(sc)), el('th', { class: 'num' }, opts.ratio || 'OR'), el('th', { class: 'num' }, '95% CI'),
    el('th', { class: 'num' }, 'p'), el('th', { class: 'num', title: opts.qTitle || '' }, opts.showQ === false ? '' : 'q')));
  return el('div', { class: 'scroll' }, el('table', { class: 'forest' }, thead, tb));
}
function adjToggle(cur, onChange, hasA = true, hasU = true) {
  const mk = (k, txt, ok) => el('button', { type: 'button', 'aria-pressed': String(cur === k), disabled: !ok, onclick: () => onChange(k) }, txt);
  return el('div', { class: 'seg', role: 'group', 'aria-label': 'Adjustment' },
    mk('a', 'Adjusted for inflammation', hasA), mk('u', 'Unadjusted', hasU));
}
function csvDownload(name, header, rows) {
  const q = v => { const s = v == null ? '' : String(v); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  const text = [header.join(','), ...rows.map(r => r.map(q).join(','))].join('\n') + '\n';
  const url = URL.createObjectURL(new Blob([text], { type: 'text/csv' }));
  const a = el('a', { href: url, download: name }); document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}
function rowsCsv(label, rec, adjName) {
  return S.views.map((v, i) => {
    const r = rec[i];
    return [label, adjName, v.view_id, v.label, estimandOf(v), v.n, v.responders, r?.[0], r?.[1], r?.[2],
      r?.[0] == null ? '' : Math.exp(r[0]).toFixed(4), r?.[1] == null ? '' : Math.exp(r[1]).toFixed(4),
      r?.[2] == null ? '' : Math.exp(r[2]).toFixed(4), r?.[3], r?.[4], r?.[5],
      subsetView(v) ? 'exploratory: rests on the placebo arm of UNIFI, a subset of the trial (see Methods)' : ''];
  });
}
const estimandOf = v => isInter(v) ? `${v.kind === 'pooled' ? 'pooled ' : ''}ratio of odds ratios per SD (drug / placebo)`
  : `${v.kind === 'pooled' ? 'pooled ' : ''}odds ratio per SD`;
const CSV_HEAD = ['marker', 'adjust', 'view_id', 'view', 'estimand', 'n', 'responders', 'log_or', 'log_ci_lo', 'log_ci_hi', 'or', 'ci_lo', 'ci_hi', 'p', 'q', 'flag', 'caveat'];

// ---------------------------------------------------------------- gene look-up
function findGene(sym) {
  const u = sym.trim().toUpperCase();
  if (!u) return null;
  const i = S.geneIndex.get(u);
  return i == null ? null : S.genes.genes[i];
}
async function resolveSymbols(tokens) {
  const out = [];
  let aliases = null;
  for (const t of tokens) {
    const g = findGene(t);
    if (g) { out.push({ input: t, symbol: g }); continue; }
    aliases = aliases || await getJSON(dpath('aliases.json'));
    const hit = aliases[t.trim().toUpperCase()];
    if (hit && hit.length === 1) out.push({ input: t, symbol: hit[0], via: 'alias' });
    else if (hit) out.push({ input: t, ambiguous: hit });
    else out.push({ input: t });
  }
  return out;
}
async function geneRecord(sym) {
  const i = S.genes.genes.indexOf(sym);
  const shard = String(Math.floor(i / S.genes.shard_size)).padStart(3, '0');
  return (await getJSON(dpath(`genes/${shard}.json`)))[sym];
}

async function genePage(raw) {
  const m = main();
  const sym = decodeURIComponent(raw);
  let g = findGene(sym);
  if (!g) {
    const [res] = await resolveSymbols([sym]);
    if (res.symbol) { location.replace(`#/gene/${encodeURIComponent(res.symbol)}`); return; }
    put(m, el('h1', {}, sym),
      el('p', {}, res.ambiguous ? `“${sym}” is an alias of several genes: ` : `“${sym}” is not in the atlas's gene universe (genes measured on all three array platforms).`),
      res.ambiguous ? el('ul', { class: 'plain' }, res.ambiguous.map(s => el('li', {}, el('a', { href: `#/gene/${s}` }, s)))) : '');
    return;
  }
  const rec = await geneRecord(g);
  const adj = query().get('adj') === 'u' ? 'u' : 'a';
  const rows = rec[adj];
  const fdrNote = `Benjamini–Hochberg q over the ${fmtN(S.meta.counts.genes)} genes, within this view and adjustment`;
  const body = el('div');
  const draw = () => put(body, forest(rows, { qTitle: fdrNote }));
  draw();
  const std = S.meta.std_sets.map((s, i) => el('tr', {}, el('td', {}, stdSetLabel(s)),
    el('td', { class: 'num' }, rec.r[i] == null ? '–' : rec.r[i].toFixed(2))));
  put(m, 
    el('h1', {}, g, el('span', { class: 'tag' }, 'gene')),
    el('p', { class: 'lede' }, adj === 'a'
      ? 'Odds ratio for response per 1 SD higher week-0 expression, from models that also contain the inflammation score. Interaction rows: how much larger the odds ratio is under the drug than under placebo in the same trial.'
      : 'Odds ratio for response per 1 SD higher week-0 expression, without adjustment. Compare with the adjusted view: much of a gene\'s unadjusted association can be shared with the inflammation score.'),
    el('div', { class: 'toolbar' }, adjToggle(adj, k => location.replace(`#/gene/${g}${k === 'u' ? '?adj=u' : ''}`)),
      el('button', { class: 'btn', type: 'button', onclick: () => csvDownload(`${g}_${adj === 'a' ? 'adjusted' : 'unadjusted'}.csv`, CSV_HEAD, rowsCsv(g, rows, adj === 'a' ? 'infl' : 'none')) }, 'Download rows (CSV)'),
      el('a', { href: `#/list?g=${encodeURIComponent(g)}` }, 'Add to a gene list')),
    body,
    el('p', { class: 'small muted' }, 'Squares: per-cohort Firth logistic regression, profile-likelihood 95% interval. Diamonds: fixed-effect pooled estimate (Wald interval). ',
      'Faded rows reuse patients of another row and are never pooled. ⚠ marks a fit whose interval raised warnings. q: ', fdrNote, '.'),
    subsetNote(),
    el('h2', {}, 'Correlation with the inflammation score'),
    el('p', { class: 'small muted' }, 'Pearson r across week-0 biopsies within each cohort (all arms). A strong correlation means that much of the gene\'s unadjusted association can be shared with the inflammation score.'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, el('th', {}, 'Cohort (series)'), el('th', { class: 'num' }, 'r'))), el('tbody', {}, std))),
    el('p', { class: 'small' }, el('a', { href: `https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(g)}%5Bsym%5D+AND+human%5Borgn%5D`, rel: 'noopener noreferrer' }, `${g} in NCBI Gene`)));
  document.title = `${g} · IBD Response Atlas`;
}
function stdSetLabel(s) {
  const other = { cd_colon: 'LEUVEN_CDc_IFX', cd_ileum: 'LEUVEN_CDi_IFX', replicate: 'LEUVEN_IFX_HuGene' }[s.score_set];
  const v = other ? S.views.find(x => x.view_id === other) : S.views.find(x => x.series === s.series && x.role === 'primary');
  if (!v) return `${s.series} (${s.score_set})`;
  return other ? `${v.label} (${s.series})` : `${v.trial} (${s.series})`;
}

// ---------------------------------------------------------------- gene list
const LIST_PLOTS = 25;
const LIST_VIEWS = ['ACT1_IFX', 'PURSUIT_GLM', 'LEUVEN_IFX', 'POOL_antiTNF', 'GEMINI_VDZ', 'UNIFI_UST', 'POOL_PBO', 'POOL_antiTNFxPBO', 'UNIFI_USTxPBO'];
function divColor(e) {
  const cs = getComputedStyle(document.documentElement);
  const hex = v => { const h = cs.getPropertyValue(v).trim().replace('#', ''); return [0, 2, 4].map(k => parseInt(h.slice(k, k + 2), 16)); };
  const mid = hex('--mid'), end = hex(e < 0 ? '--neg' : '--pos');
  const t = Math.min(Math.abs(e) / 1.2, 1) * 0.8;
  return `rgb(${mid.map((m, k) => Math.round(m + (end[k] - m) * t)).join(',')})`;
}
async function listPage() {
  const m = main();
  const q = query();
  const adj = q.get('adj') === 'u' ? 'u' : 'a';
  const input = (q.get('g') || '').split(',').filter(Boolean);
  const ta = el('textarea', { id: 'genes', 'aria-label': 'Gene symbols', placeholder: 'Paste gene symbols separated by spaces, commas or new lines' });
  ta.value = input.join('\n');
  const go = (a = adj) => {
    const toks = [...new Set(ta.value.split(/[\s,;]+/).map(t => t.trim()).filter(Boolean))].slice(0, 500);
    location.hash = `#/list?g=${encodeURIComponent(toks.join(','))}${a === 'u' ? '&adj=u' : ''}`;
  };
  const out = el('div');
  put(m, el('h1', {}, 'Gene list'),
    el('p', { class: 'lede' }, 'Paste up to 500 symbols (aliases such as IL8 are mapped to current symbols). The table shows each gene\'s odds ratio per SD in the main views; open a gene for its full forest plot. No gene-set statistic is computed from these per-gene results, because genes are correlated.'),
    ta, el('div', { class: 'toolbar' }, el('button', { class: 'btn primary', type: 'button', onclick: () => go() }, 'Show'),
      input.length ? adjToggle(adj, k => go(k)) : ''), out);
  document.title = 'Gene list · IBD Response Atlas';
  if (!input.length) return;
  out.append(el('p', { class: 'loading' }, 'Loading…'));
  const res = await resolveSymbols(input);
  const found = res.filter(r => r.symbol);
  const recs = await Promise.all(found.map(r => geneRecord(r.symbol)));
  const cols = LIST_VIEWS.map(id => [id, S.views.findIndex(v => v.view_id === id)]).filter(([, i]) => i >= 0);
  const tb = el('tbody');
  const csv = [];
  found.forEach((r, k) => {
    const rows = recs[k][adj];
    const tr = el('tr', {}, el('td', { class: 'lab' }, el('a', { href: `#/gene/${r.symbol}${adj === 'u' ? '?adj=u' : ''}` }, r.symbol),
      r.via ? el('span', { class: 'muted small' }, ` (${r.input})`) : ''));
    for (const [, i] of cols) {
      const x = rows[i];
      const td = el('td', { class: 'cell' + (x && x[1] != null && (x[1] > 0 || x[2] < 0) ? ' sig' : '') + (x && x[4] != null && x[4] < 0.05 ? ' q' : ''),
        title: x ? `${S.views[i].label}: OR ${fmtOR(x[0])} (${fmtCI(x[1], x[2])}), p ${fmtP(x[3])}, q ${fmtP(x[4])}` : '' }, x ? fmtOR(x[0]) : '–');
      if (x && x[0] != null) td.style.backgroundColor = divColor(x[0]);
      tr.append(td);
    }
    tb.append(tr);
    csv.push(...rowsCsv(r.symbol, rows, adj === 'a' ? 'infl' : 'none'));
  });
  const thead = el('thead', {}, el('tr', {}, el('th', {}, 'Gene'), cols.map(([, i]) => el('th', { class: 'v', title: estimandOf(S.views[i]) }, S.views[i].label + (isInter(S.views[i]) ? ' (ratio of ORs)' : ''), dagger(S.views[i])))));
  const missing = res.filter(r => !r.symbol);
  put(out, 
    el('div', { class: 'legend' }, el('span', {}, el('span', { class: 'sw', 'data-c': '-1' }), 'OR below 1'), el('span', {}, el('span', { class: 'sw', 'data-c': '1' }), 'OR above 1'),
      el('span', {}, el('b', {}, 'Bold'), ': 95% CI excludes 1'), el('span', {}, '• : q < 0.05 over the gene universe')),
    el('div', { class: 'scroll' }, el('table', { class: 'heat' }, thead, tb)),
    el('div', { class: 'toolbar' }, el('button', { class: 'btn', type: 'button', onclick: () => csvDownload(`gene_list_${adj === 'a' ? 'adjusted' : 'unadjusted'}.csv`, CSV_HEAD, csv) }, 'Download all rows (CSV)'),
      el('span', { class: 'muted small' }, `${found.length} of ${res.length} symbols found`)),
    subsetNote(),
    missing.length ? el('p', { class: 'small' }, 'Not found: ', missing.map((r, k) => [k ? ', ' : '', r.ambiguous ? `${r.input} (alias of ${r.ambiguous.join('/')})` : r.input])) : '',
    el('h2', {}, 'Forest plots by cohort and drug class'),
    el('p', { class: 'small muted' }, `${adj === 'a' ? 'Adjusted for the inflammation score' : 'Unadjusted'}; one plot per gene${found.length > LIST_PLOTS ? `, the first ${LIST_PLOTS} of the list` : ''}. Open a gene for its correlation with inflammation and a CSV of its rows.`),
    found.slice(0, LIST_PLOTS).map((r, k) => el('details', { open: k < 3 }, el('summary', {}, el('b', {}, r.symbol), r.via ? ` (${r.input})` : ''),
      forest(recs[k][adj], { qTitle: `Benjamini–Hochberg q over the ${fmtN(S.meta.counts.genes)} genes, within this view and adjustment` }),
      el('p', { class: 'small' }, el('a', { href: `#/gene/${r.symbol}${adj === 'u' ? '?adj=u' : ''}` }, `Open ${r.symbol}`)))));
  for (const s of out.querySelectorAll('.sw')) s.style.backgroundColor = divColor(Number(s.dataset.c));
}

// ---------------------------------------------------------------- signatures
const FAMILY = { inflammation: 'Inflammation scores', published_baseline: 'Published baseline markers', dictionary_programme: 'Cytokine response programmes', study_marker: 'Study markers' };
async function sigList() {
  const d = await getJSON(dpath('signatures.json'));
  const i0 = S.views.findIndex(v => v.view_id === 'POOL_antiTNF');
  const i1 = S.views.findIndex(v => v.view_id === 'POOL_antiTNFxPBO');
  const i2 = S.views.findIndex(v => v.view_id === 'UNIFI_USTxPBO');
  const blocks = Object.entries(FAMILY).map(([fam, title]) => {
    const rows = d.signatures.filter(s => s.family === fam).map(s => {
      const r = s.a || s.u, lab = s.a ? '' : ' (unadjusted)';
      const c = x => x ? `${fmtOR(x[0])} (${fmtCI(x[1], x[2])})` : '–';
      return el('tr', {}, el('td', { class: 'lab' }, el('a', { href: `#/signature/${s.signature_id}` }, s.label), lab),
        el('td', { class: 'num' }, s.genes_in_universe || ''), el('td', { class: 'num' }, c(r[i0])), el('td', { class: 'num' }, c(r[i1])), el('td', { class: 'num' }, c(r[i2])));
    });
    return [el('h2', {}, title), el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, el('th', {}, 'Signature'), el('th', { class: 'num' }, 'Genes'),
      el('th', { class: 'num' }, 'Anti-TNF pooled OR'), el('th', { class: 'num' }, 'Anti-TNF vs placebo'), el('th', { class: 'num' }, 'Ustekinumab vs placebo', dagger(S.views[i2])))), el('tbody', {}, rows)))];
  });
  put(main(), el('h1', {}, 'Signatures'),
    el('p', { class: 'lede' }, 'The study\'s inflammation score, published baseline markers and cytokine-programme activities, each scored on every week-0 biopsy with the procedure of its source and standardized within cohort. Odds ratios per SD, adjusted for the inflammation score unless marked.'),
    subsetNote(), blocks);
  document.title = 'Signatures · IBD Response Atlas';
}
async function sigPage(id) {
  const d = await getJSON(dpath('signatures.json'));
  const s = d.signatures.find(x => x.signature_id === decodeURIComponent(id));
  if (!s) { put(main(), el('h1', {}, 'Not found'), el('p', {}, `No signature “${id}”.`)); return; }
  let adj = query().get('adj') === 'u' ? 'u' : 'a';
  if (!s[adj]) adj = s.a ? 'a' : 'u';
  const refs = s.sources.split(';').map(k => d.references.find(r => r.key === k)).filter(Boolean);
  put(main(), 
    el('h1', {}, s.label, el('span', { class: 'tag' }, FAMILY[s.family] || s.family)),
    el('dl', { class: 'kv' }, el('dt', {}, 'Identifier'), el('dd', { class: 'mono' }, s.signature_id),
      el('dt', {}, 'Scoring'), el('dd', {}, s.scoring),
      el('dt', {}, 'Genes in universe'), el('dd', {}, s.genes_in_universe || '–'),
      s.note ? [el('dt', {}, 'Note'), el('dd', {}, s.note)] : '',
      el('dt', {}, 'Source'), el('dd', {}, refs.map((r, k) => [k ? '; ' : '', `${r.first_author} ${r.year}, ${r.journal}. `,
        r.doi_registry ? el('a', { href: `https://doi.org/${r.doi_registry}`, rel: 'noopener noreferrer' }, `doi:${r.doi_registry}`) : '',
        r.pmid ? ` PMID ${r.pmid}` : '']))),
    el('div', { class: 'toolbar' }, adjToggle(adj, k => location.replace(`#/signature/${s.signature_id}${k === 'u' ? '?adj=u' : ''}`), !!s.a, !!s.u),
      el('button', { class: 'btn', type: 'button', onclick: () => csvDownload(`${s.signature_id}_${adj === 'a' ? 'adjusted' : 'unadjusted'}.csv`, CSV_HEAD, rowsCsv(s.signature_id, s[adj], adj === 'a' ? 'infl' : 'none')) }, 'Download rows (CSV)')),
    forest(s[adj], { qTitle: 'Benjamini–Hochberg q over the signatures, within view and adjustment' }),
    el('p', { class: 'small muted' }, 'Per SD of the score; same models as for genes. q is computed over the signatures, not the genes.'), subsetNote());
  document.title = `${s.label} · IBD Response Atlas`;
}

// ---------------------------------------------------------------- genome-wide
async function genomePage() {
  const q = query();
  const prim = S.views.filter(v => v.role === 'primary');
  const vid = prim.some(v => v.view_id === q.get('view')) ? q.get('view') : 'POOL_antiTNF';
  const adj = q.get('adj') === 'none' ? 'none' : 'infl';
  const v = S.views.find(x => x.view_id === vid);
  const d = await getJSON(dpath(`genome/${adj}__${vid}.json`));
  const f = S.meta.fdr.find(x => x.view_id === vid && x.adjust === adj);
  const sel = el('select', { 'aria-label': 'View', onchange: e => location.replace(`#/genome?view=${e.target.value}&adj=${adj}`) },
    prim.map(x => el('option', { value: x.view_id, selected: x.view_id === vid }, x.label + (subsetView(x) ? ' †' : ''))));
  const genes = S.genes.genes;
  const order = d.rows.map((r, i) => i).filter(i => d.rows[i][3] != null).sort((a, b) => d.rows[a][3] - d.rows[b][3]);
  const top = order.slice(0, 50).map(i => {
    const r = d.rows[i];
    return el('tr', { class: r[5] ? 'flagged' : null }, el('td', { class: 'lab' }, el('a', { href: `#/gene/${genes[i]}${adj === 'none' ? '?adj=u' : ''}` }, genes[i])),
      el('td', { class: 'num' }, fmtOR(r[0])), el('td', { class: 'num' }, fmtCI(r[1], r[2])), el('td', { class: 'num' }, fmtP(r[3])), el('td', { class: 'num' }, fmtP(r[4])));
  });
  const canvas = el('canvas', { class: 'volcano', role: 'img', 'aria-label': `Volcano plot of ${fmtN(f.genes)} genes` });
  put(main(), el('h1', {}, 'Genome-wide view'),
    el('p', { class: 'lede' }, 'Every gene of the universe in one view. Exploratory: these are many correlated tests; q values are Benjamini–Hochberg over the gene universe.'),
    el('div', { class: 'toolbar' }, sel, adjToggle(adj === 'infl' ? 'a' : 'u', k => location.replace(`#/genome?view=${vid}&adj=${k === 'a' ? 'infl' : 'none'}`))),
    el('div', { class: 'cards' },
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(f.genes)), el('div', { class: 'k' }, 'genes tested')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(f.p05)), el('div', { class: 'k' }, 'nominal p < 0.05')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(f.q05)), el('div', { class: 'k' }, 'q < 0.05')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(f.q10)), el('div', { class: 'k' }, 'q < 0.10')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtP(f.min_q)), el('div', { class: 'k' }, 'smallest q'))),
    el('p', { class: 'small muted' }, `${v.label}${v.n ? `: ${fmtN(v.n)} patients, ${fmtN(v.responders)} responders` : ''}. ${isInter(v) ? 'x axis: log ratio of odds ratios (drug vs placebo).' : 'x axis: log odds ratio per SD.'} Highlighted: q < 0.05.`),
    subsetView(v) ? subsetNote() : '', canvas, el('h2', {}, 'Smallest p values'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, el('th', {}, 'Gene'), el('th', { class: 'num' }, 'OR'), el('th', { class: 'num' }, '95% CI'), el('th', { class: 'num' }, 'p'), el('th', { class: 'num' }, 'q'))), el('tbody', {}, top))));
  drawVolcano(canvas, d.rows, genes, adj, isInter(v));
  document.title = 'Genome-wide · IBD Response Atlas';
}
function drawVolcano(canvas, rows, genes, adj, inter) {
  const dpr = window.devicePixelRatio || 1;
  const W = canvas.clientWidth || 760, H = canvas.clientHeight || 360;
  canvas.width = W * dpr; canvas.height = H * dpr;
  const ctx = canvas.getContext('2d'); ctx.scale(dpr, dpr);
  const cs = getComputedStyle(document.documentElement);
  const col = n => cs.getPropertyValue(n).trim();
  const L = 44, R = 12, T = 10, B = 34, xl = Math.log(8);
  let ymax = 1;
  for (const r of rows) if (r[3] != null && r[3] > 0) ymax = Math.max(ymax, -Math.log10(r[3]));
  ymax = Math.ceil(ymax);
  const X = e => L + (Math.max(-xl, Math.min(xl, e)) + xl) / (2 * xl) * (W - L - R);
  const Y = p => T + (1 - Math.min(-Math.log10(Math.max(p, 1e-300)), ymax) / ymax) * (H - T - B);
  ctx.strokeStyle = col('--border'); ctx.fillStyle = col('--muted'); ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'center';
  for (const t of [0.125, 0.25, 0.5, 1, 2, 4, 8]) { const x = X(Math.log(t)); ctx.beginPath(); ctx.moveTo(x, T); ctx.lineTo(x, H - B); ctx.stroke(); ctx.fillText(String(t), x, H - B + 14); }
  ctx.fillText(`${inter ? 'ratio of odds ratios' : 'odds ratio'} per SD (${adj === 'infl' ? 'adjusted' : 'unadjusted'}), log scale`, (W + L) / 2, H - 4);
  ctx.textAlign = 'right';
  for (let k = 0; k <= ymax; k += Math.max(1, Math.round(ymax / 5))) { const y = Y(10 ** -k); ctx.fillText(String(k), L - 6, y + 4); }
  ctx.save(); ctx.translate(12, (H - B) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.fillText('−log10 p', 0, 0); ctx.restore();
  const pts = [];
  ctx.fillStyle = col('--ref');
  rows.forEach((r, i) => { if (r[0] == null || r[3] == null) return; const x = X(r[0]), y = Y(r[3]); pts.push([x, y, i]); if (!(r[4] < 0.05)) ctx.fillRect(x - 1, y - 1, 2, 2); });
  ctx.fillStyle = col('--pos');
  rows.forEach((r, i) => { if (r[0] == null || !(r[4] < 0.05)) return; ctx.beginPath(); ctx.arc(X(r[0]), Y(r[3]), 2.5, 0, 7); ctx.fill(); });
  let tip = null;
  const near = ev => {
    const b = canvas.getBoundingClientRect(), mx = ev.clientX - b.left, my = ev.clientY - b.top;
    let best = null, bd = 49;
    for (const p of pts) { const dd = (p[0] - mx) ** 2 + (p[1] - my) ** 2; if (dd < bd) { bd = dd; best = p; } }
    return best;
  };
  canvas.addEventListener('mousemove', ev => {
    const p = near(ev);
    if (!p) { tip?.remove(); tip = null; return; }
    tip = tip || document.body.appendChild(el('div', { class: 'tip' }));
    const r = rows[p[2]];
    tip.textContent = `${genes[p[2]]}  OR ${fmtOR(r[0])}  p ${fmtP(r[3])}`;
    tip.style.left = `${ev.clientX + 12}px`; tip.style.top = `${ev.clientY + 12}px`;
  });
  canvas.addEventListener('mouseleave', () => { tip?.remove(); tip = null; });
  canvas.addEventListener('click', ev => { const p = near(ev); if (p) location.hash = `#/gene/${genes[p[2]]}${adj === 'none' ? '?adj=u' : ''}`; });
}

// ---------------------------------------------------------------- cohorts
async function cohortsPage() {
  const c = await getJSON(dpath('cohorts.json'));
  const vrows = S.views.filter(v => v.kind !== 'pooled').map(v => el('tr', { class: v.role !== 'primary' ? 'dim' : null },
    el('td', { class: 'lab' }, v.label, dagger(v)), el('td', {}, v.series), el('td', {}, v.platform), el('td', {}, v.endpoint), el('td', { class: 'small' }, v.label_field),
    el('td', { class: 'num' }, fmtN(v.n)), el('td', { class: 'num' }, fmtN(v.responders)), el('td', {}, v.role.replace(/_/g, ' '))));
  const srows = c.cohorts.map(s => el('tr', {}, el('td', {}, el('a', { href: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${s.series}`, rel: 'noopener noreferrer' }, s.series)),
    el('td', {}, s.platform), el('td', { class: 'num' }, fmtN(s.arrays_in_series)), el('td', {}, s.trial), el('td', {}, s.role), el('td', { class: 'small' }, s.note)));
  put(main(), el('h1', {}, 'Cohorts and labels'),
    el('p', { class: 'lede' }, 'One week-0 biopsy per patient. Every response label is read from the GEO record named in the table; where GEO carries no label, the patient is excluded. Alternative end points are kept as separate views and never merged with the primary label.'),
    el('h2', {}, 'Analysis views'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['View', 'Series', 'Platform', 'End point', 'Label read from', 'n', 'Responders', 'Role'].map(h => el('th', {}, h)))), el('tbody', {}, vrows))),
    subsetNote(),
    el('h2', {}, 'GEO series'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['Series', 'Platform', 'Arrays', 'Trial', 'Role', 'Note'].map(h => el('th', {}, h)))), el('tbody', {}, srows))),
    el('p', { class: 'small' }, 'Per-patient labels, label fields and identity flags: ', el('a', { href: `downloads/${S.version}/samples.tsv` }, 'samples.tsv'), '.'));
  document.title = 'Cohorts · IBD Response Atlas';
}

// ---------------------------------------------------------------- cohort overlap
async function overlapPage() {
  const id = await getJSON(dpath('identity.json'));
  const c = await getJSON(dpath('cohorts.json'));
  const sm = Object.fromEntries(id.summary.map(r => [r.metric, r.value]));
  const tbl = (rows, cols, heads) => el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, (heads || cols).map(h => el('th', {}, h)))),
    el('tbody', {}, rows.map(r => el('tr', {}, cols.map(k => el('td', { class: /^(r_|pearson|median|stab|same_person_r|different)/.test(k) ? 'num' : null }, r[k])))))));
  m_overlap(id, c, sm, tbl);
}
function m_overlap(id, c, sm, tbl) {
  const indep = c.cohorts.filter(s => s.role.startsWith('independent')).length;
  const known = [['GSE12251', 'GSE23597'], ['GSE14580', 'GSE16879']];
  const others = id.expression_route_summary.filter(r => Number(r.arrays_best_r_above_0_995) > 0 && !known.some(([a, b]) => r.series_a === a && r.series_b === b));
  const sameRoutes = sm.expression_pairs_equal_to_hash_pairs === '1';
  const unresolved = id.negative_check_confirmation.filter(r => r.target_disease === 'UC' && Number(r.r_week0) > Number(r.null_best_of_N_p95) && r.post_best_same_target === 'True')
    .map(r => `patient ${r.query_patient} (${r.query_arm}) and ${r.target}: week-0 r ${r.r_week0} against a 95th percentile of ${r.null_best_of_N_p95}, post-treatment array re-matched`);
  const ucTargets = id.negative_check_confirmation.filter(r => r.target_disease === 'UC').map(r => {
    const mm = id.person_panel_matches.find(x => x.best_patient_16879 === r.target);
    return `${r.target} (patient ${r.query_patient}, r ${r.r_week0}${mm ? `; also the best match of infliximab-arm patient ${mm.patient_73661}, r ${mm.r_best}, ${mm.called_shared === 'True' ? 'called' : 'not called'}` : ''})`;
  });
  put(main(), el('h1', {}, 'Cohort overlap'),
    el('p', { class: 'lede' }, `The ${c.cohorts.length} GEO series used here hold ${indep} independent patient cohorts. Two series re-deposit arrays of others, and one arm of a third re-profiles the same patients on another array generation. The atlas never pools a cohort with its copy, and the faded rows of every forest plot mark views that reuse patients.`),
    overlapDiagram(c, sm),
    el('h2', {}, '1. Array level: identical files'),
    el('p', {}, `Every CEL file of the ${fmtN(sm.arrays_hashed)} arrays was decompressed and hashed (MD5). ${sm.hash_identical_pairs_GSE12251_GSE23597} GSE12251 arrays are byte-identical to GSE23597 week-0 arrays under different GSM accessions; ${sm.hash_identical_pairs_GSE14580_GSE16879} GSE14580 arrays are GSE16879 records (${sm.hash_pairs_sharing_gsm_accession} share the GSM accession itself). Both overlaps were first reported by Sakaram et al. 2021 (Diagnostics; PMID 34679598). Automatic de-duplication by GSM accession, as Gemma applies it, catches the second overlap but not the first; Gemma's curators report catching such re-deposits only by manual curation.`),
    el('h2', {}, '2. Profile level: expression correlation'),
    el('p', {}, `After uniform RMA, each array was matched to its best partner in every other series on the same platform. ${sm.expression_pairs_r_above_0_995} pairs exceed r 0.995${sameRoutes ? ', exactly the pairs found by hashing' : ''}; ${others.length ? `other series pairs above it: ${others.map(r => `${r.series_a}–${r.series_b}`).join(', ')}` : 'no other series pair has any array above it'} (the cross-technology version of this check is doppelgangR, Waldron et al. 2016).`),
    tbl(id.expression_route_summary, ['series_a', 'series_b', 'arrays_best_r_above_0_995', 'arrays_of_series_a', 'median_best_r', 'median_second_best_r'],
      ['Series A', 'Series B', 'Best r > 0.995', 'Arrays of A', 'Median best r', 'Median 2nd-best r']),
    el('h2', {}, '3. Person level: a person-stable gene panel across platforms'),
    el('p', {}, `GSE73661 (HuGene 1.0 ST) and GSE16879 (U133 Plus 2.0) cannot be compared array to array. Genes whose week-0 and post-treatment values are strongly correlated across patients, so that they track the person rather than the treatment (stability ≥ 0.7 in both series; ${sm.panel_genes} genes, including sex-chromosome genes), form the panel. A shared patient is called when the match is mutual-best, sex-concordant, and above the 99th percentile of different-person r (${sm.panel_threshold_r}). The panel re-identifies held-out same-person biopsies (split-half: ${sm.panel_split_half_reidentified_GSE16879} in GSE16879, ${sm.panel_split_half_reidentified_GSE73661} in GSE73661).`),
    el('p', {}, `Result: ${sm.panel_called_shared} of ${sm.panel_queries} GSE73661 infliximab patients meet every criterion; all ${sm.panel_best_match_is_uc_among_all_ibd} best matches are UC patients even when Crohn's patients are included, ${sm.panel_post_treatment_rematch} post-treatment arrays re-match the same patient, a panel chosen on other donors returns the same best match for ${sm.panel_disjoint_same_best_match}, and healing labels agree for ${sm.panel_labels_agree} (chance agreement ${sm.panel_label_chance_agreement}; exact one-to-one P ${sm.panel_label_agreement_p_exact_one_to_one}).`),
    tbl(id.person_panel_matches, ['patient_73661', 'best_patient_16879', 'r_best', 'r_second', 'sex_concordant', 'mutual_top', 'above_diff_person_p99', 'called_shared', 'labels_agree', 'same_person_as_week0_match'],
      ['GSE73661 patient', 'GSE16879 match', 'r', '2nd r', 'Sex', 'Mutual', '> threshold', 'Called', 'Labels agree', 'Post re-match']),
    el('h3', {}, 'Panel validation (split half)'),
    tbl(id.person_panel_validation, ['series', 'barcode_genes_from_half_A', 'half_B_pairs', 'top1_reidentified', 'same_person_r_median', 'different_person_r_p99'],
      ['Series', 'Genes (half A)', 'Pairs (half B)', 'Re-identified', 'Same-person r (median)', 'Different-person r (99th pct)']),
    el('h3', {}, 'Negative check: vedolizumab and GEMINI-placebo patients'),
    el('p', {}, `${sm.negative_check_queries_above_threshold} week-0 arrays of these arms exceeded the panel threshold against GSE16879. ${sm.negative_check_target_is_crohns} point to Crohn's patients (GEMINI enrolled UC only), ${sm.negative_check_above_null_p95} exceed the 95th percentile of best-of-N r between different patients (${sm.negative_check_null_best_of_n_p95}). UC targets: ${ucTargets.join('; ') || 'none'}. The study did not call overlap for these arms (post-treatment re-matching was not used as evidence, because a genetic look-alike re-matches too). ${unresolved.length ? `Unresolved: ${unresolved.join('; ')}. A Leuven-GEMINI overlap of this patient can be neither confirmed nor excluded; no view pools the two cohorts.` : ''}`),
    tbl(id.negative_check_confirmation, ['query_patient', 'query_arm', 'target', 'target_disease', 'r_week0', 'null_best_of_N_p95', 'post_best_same_target'],
      ['GSE73661 patient', 'Arm', 'GSE16879 target', 'Target disease', 'Week-0 r', 'Null 95th pct', 'Post re-match']),
    el('h3', {}, 'GSE73661 record audit'),
    el('p', {}, 'Some long-term-study records of GSE73661 disagree with themselves (patient number in the source name vs the characteristics, or week in the title vs the characteristics). Labels are joined on the characteristics field; the study\'s sensitivity analysis S19 drops that arm.'),
    tbl(id.gse73661_record_audit, ['gsm', 'title', 'source_patient', 'ch_study_individual_number', 'title_week', 'char_week', 'patient_mismatch', 'week_mismatch'],
      ['GSM', 'Title', 'Patient (source name)', 'Patient (characteristics)', 'Week (title)', 'Week (characteristics)', 'Patient differs', 'Week differs']),
    el('p', { class: 'small' }, 'All pairs: ', ['array_hash_pairs', 'expression_pairs', 'person_panel_matches', 'person_panel_genes', 'negative_check_vedolizumab_placebo'].map((f, k) =>
      [k ? ', ' : '', el('a', { href: `downloads/${S.version}/identity/${f}.tsv` }, `${f}.tsv`)])));
  document.title = 'Cohort overlap · IBD Response Atlas';
}
function overlapDiagram(c, sm) {
  const series = ['GSE23597', 'GSE12251', 'GSE92415', 'GSE16879', 'GSE14580', 'GSE73661', 'GSE206285'];
  const cohorts = [['ACT1', 0.5], ['PURSUIT', 2], ['Leuven', 3.5], ['GEMINI', 5], ['UNIFI', 6]];
  const edges = [['GSE23597', 'ACT1', ''], ['GSE12251', 'ACT1', `byte-identical (${sm.hash_identical_pairs_GSE12251_GSE23597})`, 1],
    ['GSE92415', 'PURSUIT', ''], ['GSE16879', 'Leuven', ''], ['GSE14580', 'Leuven', `same records (${sm.hash_identical_pairs_GSE14580_GSE16879})`, 1],
    ['GSE73661', 'Leuven', `infliximab arm: same patients (${sm.panel_called_shared} of ${sm.panel_queries})`, 1, -8], ['GSE73661', 'GEMINI', 'vedolizumab arm', 0, 8], ['GSE206285', 'UNIFI', '']];
  const W = 760, rowH = 44, H = series.length * rowH + 16, bw = 190, cw = 130, x0 = 8, x1 = W - cw - 8;
  const sy = s => 8 + series.indexOf(s) * rowH;
  const cy = name => 8 + cohorts.find(k => k[0] === name)[1] * rowH;
  const svg = svgEl('svg', { class: 'diagram', viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Seven GEO series mapped to five independent cohorts' });
  for (const [s, t, lab, dup, off = 0] of edges) {
    const ya = sy(s) + 17 + off, yb = cy(t) + 17;
    svg.append(svgEl('path', { d: `M${x0 + bw},${ya} C${(x0 + bw + x1) / 2},${ya} ${(x0 + bw + x1) / 2},${yb} ${x1},${yb}`, class: 'edge' + (dup ? ' dup' : '') }));
    if (lab) { const t2 = svgEl('text', { x: x0 + bw + 10, y: off > 0 ? ya + 13 : ya - 4, class: 'lbl' }); t2.textContent = lab; svg.append(t2); }
  }
  for (const s of series) {
    const info = c.cohorts.find(k => k.series === s);
    const g = svgEl('g');
    g.append(svgEl('rect', { x: x0, y: sy(s), width: bw, height: 34, rx: 5, class: 'box' + (info.role.startsWith('independent') ? ' indep' : '') }));
    const t = svgEl('text', { x: x0 + 8, y: sy(s) + 15 }); t.textContent = `${s} · ${info.platform}`; g.append(t);
    const t2 = svgEl('text', { x: x0 + 8, y: sy(s) + 29, class: 'lbl' }); t2.textContent = `${fmtN(info.arrays_in_series)} arrays`; g.append(t2);
    svg.append(g);
  }
  for (const [name] of cohorts) {
    svg.append(svgEl('rect', { x: x1, y: cy(name), width: cw, height: 34, rx: 5, class: 'box indep' }));
    const t = svgEl('text', { x: x1 + 10, y: cy(name) + 22 }); t.textContent = name; svg.append(t);
  }
  return svg;
}

// ---------------------------------------------------------------- data, about, home
async function dataPage() {
  const man = await getJSON(dpath('manifest.json'));
  const rows = man.map(f => el('tr', {}, el('td', { class: 'mono' }, el('a', { href: `downloads/${S.version}/${f.file}` }, f.file)),
    el('td', { class: 'num' }, f.rows === '' ? '' : fmtN(f.rows)), el('td', { class: 'num' }, fmtBytes(Number(f.bytes))),
    el('td', { class: 'mono small', title: f.sha256 }, f.sha256.slice(0, 16) + '…')));
  put(main(), el('h1', {}, 'Data'),
    el('p', { class: 'lede' }, `Atlas data layer ${S.version}: tab-separated files with Parquet twins, every column documented in DATA_DICTIONARY.md. The genome-wide patient-level expression matrix is not redistributed (gene summaries are per cohort, arm and response group); per-patient labels, identity flags and derived scores, including the single-gene OSM score, are included, all derived from public GEO records.`),
    el('p', {}, 'Rebuild from the companion study\'s outputs with ', el('code', {}, 'code/build_all.sh'), ' in the atlas repository; ', el('code', {}, 'checks/check_against_paper.txt'),
      ' records that the atlas reproduces the study\'s frozen result tables. Inputs: ', S.meta.pinned_inputs, ' files of the study, pinned by SHA-256; tracked files as at study commit ', el('code', {}, S.meta.study_commit.slice(0, 12)), '.'),
    el('p', {}, 'The files do not mark the rows that rest on the placebo arm of UNIFI, whose public data are a subset of the trial. ', noteLink('Read the UNIFI note'), ' before using them.'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['File', 'Rows', 'Size', 'SHA-256'].map(h => el('th', {}, h)))), el('tbody', {}, rows))));
  document.title = 'Data · IBD Response Atlas';
}
// Citations are filled from config/release.tsv (via meta.json) on release day; until then the
// DOIs show as placeholders.
const doiLink = d => el('a', { href: `https://doi.org/${d}`, rel: 'noopener noreferrer' }, `doi:${d}`);
function atlasCitation() {
  const r = S.meta.release || {};
  return [`Murad AB. IBD Response Atlas, ${S.version}. Zenodo. `, r.zenodo_doi ? doiLink(r.zenodo_doi) : '[atlas DOI, added at release]', '.'];
}
// Companion study, cited by its status (config/release.tsv study_status); same text as code/08_release.py
function studyCitation() {
  const r = S.meta.release || {};
  const head = r.study_status === 'published' && r.study_article_doi ? [`Murad AB. ${r.study_title}. ${r.study_journal}. `, doiLink(r.study_article_doi)]
    : r.study_status === 'preprint' && r.study_preprint_doi ? [`Murad AB. ${r.study_title}. ${r.study_preprint_server}. `, doiLink(r.study_preprint_doi)]
      : [`Murad AB. ${r.study_title || 'Companion study'}. Manuscript submitted`];
  return [...head, '. Analysis code, frozen plans and results: Zenodo. ', r.study_zenodo_doi ? doiLink(r.study_zenodo_doi) : '[study deposit DOI]', '.'];
}
// "What the estimates can show": detectability, reproducibility, inflammation dependence and the
// label-permutation calibration (results/resource/, via resource.json)
function reliability(res, sm) {
  const lab = id => S.views.find(v => v.view_id === id)?.label || id;
  const det = res.detectability.filter(r => r.adjust === 'infl' && r.role === 'primary');
  const pairs = [...new Map(res.reproducibility.map(r => [`${r.view_a}|${r.view_b}`, r])).values()];
  const rho = (a, b, adj) => res.reproducibility.find(r => r.view_a === a && r.view_b === b && r.adjust === adj)?.spearman_r ?? '–';
  const perms = new Set(res.permutation_null.map(r => r.seed)).size;
  const permMax = Math.max(...res.permutation_null.map(r => Number(r.q05)));
  const fdr = (adj, id) => res.fdr_summary.find(r => r.adjust === adj && r.view_id === id);
  const primIds = S.views.filter(v => v.role === 'primary').map(v => v.view_id);
  const adjMax = Math.max(...res.fdr_summary.filter(r => r.adjust === 'infl' && primIds.includes(r.view_id)).map(r => Number(r.q05)));
  const dep = adj => res.inflammation_dependence.find(r => r.view_id === 'UNIFI_UST' && r.adjust === adj)?.spearman_r ?? '–';
  return [
    el('p', {}, `Calibration: under ${perms} permutations of response within cohort and arm, the largest number of genes with q < 0.05 in any primary view was ${permMax}. `,
      `Observed: ${fmtN(fdr('none', 'UNIFI_UST')?.q05 ?? 0)} genes unadjusted for ustekinumab remission, and at most ${adjMax} in any primary view after adjustment. `,
      `Across genes, the unadjusted ustekinumab odds ratios track each gene's correlation with the inflammation score (Spearman ${dep('none')}); after adjustment, ${dep('infl')}.`),
    el('h3', {}, 'Effect per SD a typical gene needs for nominal 80% power (adjusted models)'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['View', 'n', 'Detectable OR (or ratio of ORs)', 'or below'].map(h => el('th', {}, h)))),
      el('tbody', {}, det.map(r => el('tr', {}, el('td', { class: 'lab' }, lab(r.view_id) + (isInter(S.views.find(v => v.view_id === r.view_id) || {}) ? ' (ratio of ORs)' : '')), el('td', { class: 'num' }, fmtN(r.n)),
        el('td', { class: 'num' }, r.detectable_or_80pct), el('td', { class: 'num' }, r.detectable_or_80pct_below_1)))))),
    el('p', { class: 'small muted' }, 'Approximate, for a typical gene: exp(2.8 × median standard error of the gene log odds ratios), nominal Wald power at two-sided alpha 0.05. Whether a given effect is excluded for a given gene is read from that gene\'s own interval.'),
    el('h3', {}, 'Agreement of gene-level estimates between views (Spearman r across genes)'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['Comparison', 'Views', 'Unadjusted', 'Adjusted'].map(h => el('th', {}, h)))),
      el('tbody', {}, pairs.map(r => el('tr', {}, el('td', {}, r.comparison), el('td', { class: 'small' }, `${lab(r.view_a)} / ${lab(r.view_b)}`),
        el('td', { class: 'num' }, rho(r.view_a, r.view_b, 'none')), el('td', { class: 'num' }, rho(r.view_a, r.view_b, 'infl'))))))),
    el('p', { class: 'small muted' }, `Same-patient rows are overlapping-sample comparisons (the platform pair has ${fmtN(S.views.find(v => v.view_id === 'LEUVEN_IFX')?.n)} and ${fmtN(S.views.find(v => v.view_id === 'LEUVEN_IFX_HuGene')?.n)} patients, ${sm.panel_called_shared} confirmed matches, and healing defined differently); independent-cohort rows test replication across cohorts.`),
    el('h3', {}, 'Leave-one-cohort-out, anti-TNF'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['Held-out cohort', 'Pooled from', 'Unadjusted r', 'Adjusted r'].map(h => el('th', {}, h)))),
      el('tbody', {}, [...new Set(res.loco_concordance.map(r => r.held_out))].map(h => {
        const g = adj => res.loco_concordance.find(r => r.held_out === h && r.adjust === adj);
        return el('tr', {}, el('td', { class: 'lab' }, lab(h)), el('td', { class: 'small' }, g('none').pooled_from.split(';').map(lab).join(' + ')),
          el('td', { class: 'num' }, g('none').spearman_r), el('td', { class: 'num' }, g('infl').spearman_r));
      })))),
    el('h3', {}, 'Attenuation by correlation with inflammation (UNIFI, ustekinumab)'),
    el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, ['Genes', 'Median |log OR|, unadjusted', 'adjusted', 'Median 95% CI width, unadjusted', 'adjusted'].map(h => el('th', {}, h)))),
      el('tbody', {}, res.attenuation.filter(r => r.view_id === 'UNIFI_UST').map(r => el('tr', {}, el('td', {}, r.stratum),
        el('td', { class: 'num' }, r.median_abs_log_or_none), el('td', { class: 'num' }, r.median_abs_log_or_infl),
        el('td', { class: 'num' }, r.median_ci_width_none), el('td', { class: 'num' }, r.median_ci_width_infl)))))),
    el('p', { class: 'small muted' }, 'Tertiles of each gene\'s absolute correlation with the inflammation score in UNIFI. Other views: results/resource/attenuation.tsv.')];
}
async function aboutPage() {
  const [res, idj] = await Promise.all([getJSON(dpath('resource.json')), getJSON(dpath('identity.json'))]);
  const sm = Object.fromEntries(idj.summary.map(r => [r.metric, r.value]));
  const sw = S.meta.software.map(s => `${s.component} ${s.version}`).join(', ');
  put(main(), el('h1', {}, 'Methods and caveats'),
    el('h2', {}, 'What each number is'),
    el('ul', { class: 'plain' },
      el('li', {}, 'Data: the companion study\'s uniform RMA reprocessing of seven GEO series from raw CEL files; one week-0 biopsy per patient; genes measured on all three platforms (the gene universe).'),
      el('li', {}, 'Marker scale: each gene is z-scored within its cohort over the week-0 patients of all arms (label-free), so odds ratios are per 1 SD of that cohort\'s distribution.'),
      el('li', {}, 'Model: Firth penalized logistic regression per cohort and arm (R logistf), with profile penalized-likelihood 95% intervals and p values. Adjusted rows add the study\'s inflammation score as a covariate.'),
      el('li', {}, 'Interaction: within a placebo-controlled trial, response ~ T + inflammation + inflammation × T + marker + marker × T; the marker × T term is a ratio of odds ratios. A predictive marker needs this interaction; an association within one arm cannot separate prediction from prognosis.'),
      el('li', {}, 'Pooling: inverse-variance fixed effect of the per-cohort log odds ratios (metafor), only where the study pooled: anti-TNF arms, anti-TNF interactions, placebo arms.'),
      el('li', {}, 'These are the companion study\'s frozen estimator functions, copied unchanged; for the study\'s own markers, the per-cohort estimates, intervals and p values and the pooled primary estimates equal the study\'s tables. Views and q-value families beyond the study\'s are atlas additions.'),
      el('li', {}, 'Multiplicity: q values are Benjamini–Hochberg within each view and adjustment, over the gene universe (or over the signatures).')),
    el('h2', {}, 'Read with care'),
    el('ul', { class: 'plain' },
      el('li', {}, 'Associations are descriptive and exploratory. Nothing here shows that a gene causes or predicts response in a new patient, and nothing is a treatment recommendation.'),
      el('li', {}, 'The study\'s prespecified marker (TNF-program dominance) was not associated with anti-TNF response beyond inflammation; see its signature page.'),
      el('li', {}, 'Arms are small except UNIFI, whose public data are a subset of the trial (', noteLink('note'), '). Placebo arms of ACT1 and PURSUIT have few responders; their intervals are wide, and interaction estimates have low power.'),
      el('li', {}, 'End points differ by trial (clinical response, clinical remission, endoscopic or histologic healing), and so do the timing of the end point and the platform.'),
      el('li', {}, 'Rows marked ⚠ come from fits whose interval raised warnings, mostly in the small Crohn\'s colon view, where the inflammation score nearly separates responders from non-responders. Very wide intervals there mean the same.')),
    el('h2', { id: 'unifi' }, 'UNIFI is a subset of the trial'),
    res.unifi_note.map(n => el('div', { class: 'note' }, el('p', {}, n.text),
      el('p', { class: 'small' }, 'Sources: ', el('a', { href: `https://clinicaltrials.gov/study/${n.registry}?tab=results`, rel: 'noopener noreferrer' }, n.registry), `; ${n.reference}, `, doiLink(n.reference_doi), `. Note added ${n.added}.`))),
    el('h2', {}, 'What the estimates can show'),
    reliability(res, sm),
    el('h2', {}, 'Privacy and hosting'),
    el('p', {}, 'The atlas is a set of static files. It sets no cookies, runs no analytics, and loads nothing from other sites (enforced by its Content-Security-Policy). A colour-theme choice, if made, is kept in this browser only.'),
    el('h2', {}, 'Software'), el('p', { class: 'small' }, sw || '–'),
    el('h2', {}, 'How to cite'),
    el('p', {}, 'The atlas: ', atlasCitation()),
    el('p', {}, 'The companion study: ', studyCitation()),
    S.meta.release?.repository_url ? el('p', {}, 'Source and data layer: ', el('a', { href: S.meta.release.repository_url, rel: 'noopener noreferrer' }, S.meta.release.repository_url)) : '',
    el('p', {}, 'Please also cite the original trials and depositors of each GEO series you use (see Cohorts).'));
  document.title = 'Methods · IBD Response Atlas';
}
async function home() {
  const sig = await getJSON(dpath('signatures.json'));
  const c = S.meta.counts;
  const dt = sig.signatures.find(s => s.signature_id === 'D_TNF');
  const inf = sig.signatures.find(s => s.signature_id === 'infl');
  const vi = id => S.views.findIndex(v => v.view_id === id);
  const i = vi('POOL_antiTNF');
  const r = dt?.a?.[i];
  const arms = S.views.map((v, k) => [v, k]).filter(([v]) => v.role === 'primary' && v.kind === 'within_arm');
  const lower = arms.filter(([, k]) => inf?.u?.[k] && inf.u[k][0] < 0).length;
  const ciEx = arms.filter(([, k]) => inf?.u?.[k] && (inf.u[k][2] < 0 || inf.u[k][1] > 0)).length;
  const orci = x => x ? `${fmtOR(x[0])} (${fmtCI(x[1], x[2])})` : '–';
  put(main(), 
    el('h1', {}, 'IBD Response Atlas'),
    el('p', { class: 'lede' }, 'Is a gene\'s week-0 colon expression associated with response to an antibody therapy in ulcerative colitis beyond mucosal inflammation, and differently from placebo? Look up any gene or signature across the public trial cohorts of anti-TNF, vedolizumab and ustekinumab, uniformly reprocessed and audited for shared patients.'),
    el('div', { class: 'cards' },
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(c.genes)), el('div', { class: 'k' }, 'genes')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(c.signatures)), el('div', { class: 'k' }, 'signatures')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, `${c.independent_cohorts} of ${c.series}`), el('div', { class: 'k' }, 'GEO series are independent cohorts')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(c.patients_primary)), el('div', { class: 'k' }, 'UC patients, week 0')),
      el('div', { class: 'card' }, el('div', { class: 'v' }, fmtN(c.fits)), el('div', { class: 'k' }, 'per-cohort model fits'))),
    el('h2', {}, 'Start with a gene'),
    el('p', {}, ['OSM', 'TREM1', 'IL13RA2', 'CXCL8', 'S100A8', 'ITGB7', 'IL23A'].map((g, k) => [k ? ' · ' : '', el('a', { href: `#/gene/${g}` }, g)]),
      ' — or paste a ', el('a', { href: '#/list' }, 'gene list'), ', browse ', el('a', { href: '#/signatures' }, 'signatures'), ', or rank the ', el('a', { href: '#/genome' }, 'whole genome'), '.'),
    el('div', { class: 'note' }, el('p', {}, el('b', {}, 'Read the inflammation axis first. '),
      `The point estimate for the inflammation score was below 1 in ${lower} of ${arms.length} arms, placebo arms included, and its 95% interval excluded 1 in ${ciEx} (pooled odds ratio per SD: anti-TNF ${orci(inf?.u?.[i])}, placebo ${orci(inf?.u?.[vi('POOL_PBO')])}; `,
      el('a', { href: '#/signature/infl' }, 'details'), '). The placebo estimate draws on UNIFI, whose public data are a subset of the trial, so it is exploratory (', noteLink('note'), '). Genes correlated with inflammation can share this association, so each gene page shows the unadjusted and adjusted estimates and the interaction with placebo.'),
      r ? el('p', {}, 'The companion study\'s prespecified marker, TNF-program dominance, gave a pooled anti-TNF odds ratio of ', el('b', {}, `${fmtOR(r[0])} (${fmtCI(r[1], r[2])})`), ' per SD beyond inflammation: ',
        el('a', { href: '#/signature/D_TNF' }, 'not associated'), '.') : '',
      el('p', { class: 'small' }, 'Companion study: ', studyCitation())),
    el('h2', {}, 'What makes it different'),
    el('ul', { class: 'plain' },
      el('li', {}, 'Placebo arms of three randomized trials (for UNIFI, a subset of its patients: ', noteLink('note'), '), so each gene\'s association can be compared with placebo (a treatment-by-marker interaction), not only within the treated arm.'),
      el('li', {}, 'Every estimate adjusted for a molecular inflammation score, with the unadjusted estimate one click away.'),
      el('li', {}, el('a', { href: '#/overlap' }, 'Cohort-independence flags'), ': byte-identical arrays, duplicated profiles, and the same patients re-profiled on another platform.'),
      el('li', {}, 'Every response label traced to the GEO field it came from (', el('a', { href: '#/cohorts' }, 'Cohorts'), ').')));
  document.title = 'IBD Response Atlas';
}

// ---------------------------------------------------------------- search box
function setupSearch() {
  const form = $('#search'), input = $('#q'), list = $('#suggest');
  let items = [], sel = -1;
  const close = () => { list.hidden = true; sel = -1; input.setAttribute('aria-expanded', 'false'); };
  const show = () => {
    const u = input.value.trim().toUpperCase();
    if (!u || !S.genes) { close(); return; }
    items = [];
    for (const g of S.genes.genes) { if (g.toUpperCase().startsWith(u)) { items.push(g); if (items.length >= 12) break; } }
    put(list, ...items.map((g, i) => el('li', { role: 'option', id: `sg${i}`, 'aria-selected': 'false', onmousedown: e => { e.preventDefault(); input.value = g; go(); } }, g)));
    list.hidden = !items.length; input.setAttribute('aria-expanded', String(!list.hidden));
  };
  const go = () => { const v = input.value.trim(); if (!v) return; close(); location.hash = `#/gene/${encodeURIComponent(v)}`; input.blur(); };
  input.addEventListener('input', show);
  input.addEventListener('blur', () => setTimeout(close, 100));
  input.addEventListener('keydown', e => {
    if (list.hidden) return;
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
      e.preventDefault(); sel = (sel + (e.key === 'ArrowDown' ? 1 : -1) + items.length) % items.length;
      [...list.children].forEach((li, i) => li.setAttribute('aria-selected', String(i === sel)));
      input.setAttribute('aria-activedescendant', `sg${sel}`);
    } else if (e.key === 'Enter' && sel >= 0) { e.preventDefault(); input.value = items[sel]; go(); }
    else if (e.key === 'Escape') close();
  });
  form.addEventListener('submit', e => { e.preventDefault(); go(); });
}
function setupTheme() {
  const root = document.documentElement;
  try { const t = localStorage.getItem('atlas-theme'); if (t === 'light' || t === 'dark') root.dataset.theme = t; } catch (e) { /* storage unavailable */ }
  $('#theme').addEventListener('click', () => {
    const dark = root.dataset.theme ? root.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches;
    root.dataset.theme = dark ? 'light' : 'dark';
    try { localStorage.setItem('atlas-theme', root.dataset.theme); } catch (e) { /* storage unavailable */ }
    route();
  });
}

// ---------------------------------------------------------------- router
const ROUTES = [
  [/^#?\/?$/, home], [/^#\/gene\/([^?]+)/, genePage], [/^#\/list/, listPage], [/^#\/signatures/, sigList],
  [/^#\/signature\/([^?]+)/, sigPage], [/^#\/genome/, genomePage], [/^#\/cohorts/, cohortsPage],
  [/^#\/overlap/, overlapPage], [/^#\/data/, dataPage], [/^#\/about/, aboutPage]];
async function route() {
  const h = location.hash || '#/';
  for (const a of document.querySelectorAll('.nav a')) a.classList.toggle('active', h.startsWith(a.getAttribute('href')));
  const r = ROUTES.find(([re]) => re.test(h));
  try {
    if (!r) { put(main(), el('h1', {}, 'Not found'), el('p', {}, el('a', { href: '#/' }, 'Home'))); return; }
    const m = h.match(r[0]);
    await r[1](...m.slice(1));
    const target = query().get('to') && document.getElementById(query().get('to'));
    if (target) target.scrollIntoView(); else window.scrollTo(0, 0);
  } catch (err) {
    put(main(), el('div', { class: 'error' }, el('p', {}, 'This page could not be loaded: ', String(err.message || err)),
      el('p', { class: 'small' }, 'If you opened index.html directly from disk, serve the folder instead, for example: python -m http.server -d site')));
  }
}
async function init() {
  setupTheme();
  try {
    S.version = (await getJSON('data/VERSION.json')).version;
    [S.meta, S.views, S.genes] = await Promise.all([getJSON(dpath('meta.json')), getJSON(dpath('views.json')), getJSON(dpath('genes.json'))]);
    for (const v of S.views) { v.n = v.n === '' ? null : Number(v.n); v.responders = v.responders === '' ? null : Number(v.responders); }
    S.geneIndex = new Map(S.genes.genes.map((g, i) => [g.toUpperCase(), i]));
    $('#foot-version').textContent = `Atlas ${S.version} · inputs pinned to the companion study at commit ${S.meta.study_commit.slice(0, 12)}`;
  } catch (err) {
    put(main(), el('div', { class: 'error' }, el('p', {}, 'The atlas data could not be loaded: ', String(err.message || err)),
      el('p', { class: 'small' }, 'Serve the site folder over HTTP (for example: python -m http.server -d site) rather than opening the file directly.')));
    return;
  }
  setupSearch();
  window.addEventListener('hashchange', route);
  route();
}
document.addEventListener('DOMContentLoaded', init);
