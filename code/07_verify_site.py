"""Atlas step 7: every number the app can show equals the data layer.

Checks, each against data/<VERSION>/ (the files the atlas publishes):
 1. gene shards: est, ci_lo, ci_hi, p, q and the warning flag of every gene x adjustment x view
 2. genome-wide files: the same values for the primary views
 3. signatures.json: full-precision rows; views.json, cohorts.json, identity.json, manifest.json
 4. meta.json: counts and the per-view FDR tallies recomputed from the data layer
 5. MANIFEST.tsv hashes equal the files on disk; site/downloads/<VERSION> is a byte copy of data/<VERSION>
 6. the app's own text holds no result numbers: every numeric literal in site/app.js and
    site/index.html must be a method constant or display setting listed in ALLOWED below
Output: checks/verify_site.txt; exits non-zero on any failure.
Run: .venv/bin/python -I code/07_verify_site.py
"""
import importlib.util
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
D = ROOT / "data" / VER
S = ROOT / "site" / "data" / VER
log, fails = [], []


def say(msg):
    log.append(msg)
    print(msg)


def check(name, ok, detail=""):
    say(f"{'PASS' if ok else 'FAIL'}  {name}{(': ' + detail) if detail else ''}")
    if not ok:
        fails.append(name)


def J(rel):
    return json.loads((S / rel).read_text())


def same(a, b):
    if a is None or (isinstance(a, float) and math.isnan(a)):
        return b is None or (isinstance(b, float) and math.isnan(b))
    return b is not None and not (isinstance(b, float) and math.isnan(b)) and float(a) == float(b)


views = pd.read_csv(D / "views.tsv", sep="\t", dtype=str, keep_default_na=False)
vids = list(views.view_id)
ga = pd.read_csv(D / "associations_gene.tsv.gz", sep="\t", low_memory=False)
def flags(t):  # same rule as code/06_site_data.py
    f = pd.Series(0, index=t.index)
    f[t.n_warnings.fillna(0) > 0] = 1
    f[t.converged.astype(str) == "False"] = 2
    pooled = t.component_flag.notna()
    f[pooled] = t.component_flag[pooled].astype(int)
    return f


ga["flag"] = flags(ga)

# 1. gene shards
idx = J("genes.json")
genes, size = idx["genes"], idx["shard_size"]
check("gene index = genes of the data layer", sorted(ga.gene.unique()) == genes, f"{len(genes)} genes")
shards = {}
for k in range(0, len(genes), size):
    shards.update(J(f"genes/{k // size:03d}.json"))
check("every gene has a shard record", set(shards) == set(genes))
bad = 0
n = 0
for (g, adj), sub in ga.groupby(["gene", "adjust"], sort=False):
    rows = shards[g]["a" if adj == "infl" else "u"]
    for r in sub.itertuples():
        x = rows[vids.index(r.view_id)]
        n += 1
        if not (same(r.est, x[0]) and same(r.ci_lo, x[1]) and same(r.ci_hi, x[2]) and same(r.p, x[3]) and same(r.q_bh, x[4]) and r.flag == x[5]):
            bad += 1
check("gene rows equal the data layer (est, CI, p, q, flag)", bad == 0, f"{n} rows, {bad} differ")
std = pd.read_csv(D / "gene_standardization.tsv.gz", sep="\t", low_memory=False)
meta = J("meta.json")
order = [(s["score_set"], s["series"]) for s in meta["std_sets"]]
rm = std.set_index(["gene", "score_set", "series"]).r_with_infl
badr = sum(not same(rm[(g, a, b)], shards[g]["r"][i]) for g in genes for i, (a, b) in enumerate(order))
check("correlations with the inflammation score equal the data layer", badr == 0, f"{len(genes) * len(order)} values, {badr} differ")

# 2. genome-wide files
primary = list(views[views.role == "primary"].view_id)
badg = 0
for adj in ("infl", "none"):
    sub = ga[ga.adjust == adj].set_index(["view_id", "gene"])
    for v in primary:
        d = J(f"genome/{adj}__{v}.json")
        x = sub.loc[v].reindex(genes)
        if len(d["rows"]) != len(genes):
            badg += abs(len(d["rows"]) - len(genes)) or 1
        for row, e, lo, hi, p, q, f in zip(d["rows"], x.est, x.ci_lo, x.ci_hi, x.p, x.q_bh, x.flag):
            if not (same(e, row[0]) and same(lo, row[1]) and same(hi, row[2]) and same(p, row[3]) and same(q, row[4]) and f == row[5]):
                badg += 1
check("genome-wide files equal the data layer", badg == 0, f"{2 * len(primary)} files, {badg} values differ")

# 3. signatures and small tables
sa = pd.read_csv(D / "associations_signature.tsv", sep="\t")
sj = J("signatures.json")
bads = 0
for rec in sj["signatures"]:
    for adj, key in (("infl", "a"), ("none", "u")):
        sub = sa[(sa.marker == rec["signature_id"]) & (sa.adjust == adj)]
        if rec[key] is None:
            bads += int(len(sub) > 0)
            continue
        for r in sub.itertuples():
            x = rec[key][vids.index(r.view_id)]
            if not (same(r.est, x[0]) and same(r.ci_lo, x[1]) and same(r.ci_hi, x[2]) and same(r.p, x[3]) and same(r.q_bh, x[4])):
                bads += 1
check("signature rows equal the data layer at full precision", bads == 0, f"{len(sj['signatures'])} signatures")
check("views.json equals views.tsv", J("views.json") == views.to_dict("records"))
rj = J("resource.json")
rfiles = sorted((ROOT / "results" / "resource").glob("*.tsv"))
check("resource.json equals results/resource/*.tsv", len(rj) == len(rfiles) and all(
    rj[p.stem] == pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).to_dict("records") for p in rfiles), f"{len(rfiles)} tables")
# the UNIFI note: rebuilt from the registry counts and the labels, and the same text in the table and the README
un = importlib.util.spec_from_file_location("unifi_subset", ROOT / "code" / "11_unifi_subset.py")
um = importlib.util.module_from_spec(un)
un.loader.exec_module(um)
ut, udep = um.subset_table()
utext = um.note(ut, udep)
check("UNIFI note: table, site and README equal a fresh computation",
      ut.astype(str).to_dict("records") == rj["unifi_subset"] and [r["text"] for r in rj["unifi_note"]] == [utext]
      and um.readme_block(utext) in (ROOT / "README.md").read_text())
sflag = flags(sa)
bad_sig_flag = 0
for rec in sj["signatures"]:
    for adj, key in (("infl", "a"), ("none", "u")):
        if rec[key] is None:
            continue
        sub = sa[(sa.marker == rec["signature_id"]) & (sa.adjust == adj)]
        for i, r in sub.iterrows():
            bad_sig_flag += int(rec[key][vids.index(r.view_id)][5] != sflag[i])
check("signature flags (pooled rows: worst component) equal the data layer", bad_sig_flag == 0)
check("cohorts.json equals cohorts.tsv", J("cohorts.json")["cohorts"] == pd.read_csv(D / "cohorts.tsv", sep="\t", dtype=str, keep_default_na=False).to_dict("records"))
ij = J("identity.json")
okid = all(ij[p.stem] == pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).to_dict("records") for p in (D / "identity").glob("*.tsv"))
check("identity.json equals identity/*.tsv", okid and len(ij) == len(list((D / "identity").glob("*.tsv"))))

# 4. meta counts and FDR tallies
samples = pd.read_csv(D / "samples.tsv", sep="\t", dtype=str, keep_default_na=False)
c = meta["counts"]
check("meta counts", c["genes"] == len(genes) and c["signatures"] == len(sj["signatures"]) and c["views"] == len(vids)
      and c["patients_primary"] == int((samples.include_primary == "True").sum()), json.dumps(c))
badf = 0
for f in meta["fdr"]:
    x = ga[(ga.adjust == f["adjust"]) & (ga.view_id == f["view_id"])]
    if not (f["genes"] == int(x.p.notna().sum()) and f["q05"] == int((x.q_bh < 0.05).sum()) and f["q10"] == int((x.q_bh < 0.10).sum())
            and f["p05"] == int((x.p < 0.05).sum())):
        badf += 1
check("FDR tallies recomputed", badf == 0, f"{len(meta['fdr'])} views x adjustments")

# 5. manifest and downloads copy
man = pd.read_csv(D / "MANIFEST.tsv", sep="\t", dtype=str, keep_default_na=False)
badm = sum(hashlib.sha256((D / r.file).read_bytes()).hexdigest() != r.sha256 for r in man.itertuples())
check("MANIFEST.tsv hashes match the files", badm == 0, f"{len(man)} files")
check("manifest.json equals MANIFEST.tsv", J("manifest.json") == man.to_dict("records"))
dl = ROOT / "site" / "downloads" / VER
if dl.exists():
    files = [p for p in D.rglob("*") if p.is_file()]
    badd = sum(not (dl / p.relative_to(D)).exists() or (dl / p.relative_to(D)).read_bytes() != p.read_bytes() for p in files)
    check("site/downloads is a byte copy of the data layer", badd == 0, f"{len(files)} files")
else:
    say("SKIP  site/downloads not built (the Pages workflow copies data/ at deploy time)")

# 6. no result numbers in the app's own text
ALLOWED = {
    "0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "12", "14", "16", "17", "18", "20", "21", "22", "24", "29", "32", "34", "36", "42", "44", "46", "49",
    "50", "64", "92", "100", "120", "130", "150", "190", "240", "300", "320", "360", "500", "640", "700", "760", "860", "999", "1000", "1120", "2000",
    "0.01", "0.04", "0.05", "0.1", "0.125", "0.25", "0.5", "0.55", "0.7", "0.8", "0.92", "0.995", "1.2", "1.25", "1.4", "1.5", "2.5",
    "1e3", "1e6", "1e-12", "1e-300", "2000", "99", "16px", "404",
    "0.001", "0.10", "2.8", "3.5", "13", "15", "25", "600",  # display thresholds, layout, the power multiplier
    "1.0", "2.0", "23",                           # names: HuGene 1.0 ST, U133 Plus 2.0, anti-IL-12/23
    "2016", "2021", "34679598",                   # citations in the overlap text (Waldron 2016; Sakaram 2021, PMID)
}  # everything else in the app's text is read from the JSON files
txt = (ROOT / "site" / "app.js").read_text() + (ROOT / "site" / "index.html").read_text() + (ROOT / "site" / "style.css").read_text()
nums = set(re.findall(r"(?<![\w#.\-])(\d+(?:\.\d+)?(?:e-?\d+)?)(?![\w%])", txt))
unknown = sorted(nums - ALLOWED, key=lambda s: float(s))
check("no unlisted numeric literal in the app source", not unknown, ", ".join(unknown) if unknown else f"{len(nums)} literals, all method constants or layout")

(ROOT / "checks").mkdir(exist_ok=True)
(ROOT / "checks" / "verify_site.txt").write_text("\n".join(log) + "\n")
if fails:
    sys.exit(f"{len(fails)} checks failed")
