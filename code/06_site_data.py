"""Atlas step 6: the app's JSON files, built only from the data layer (data/<VERSION>/).

site/data/<VERSION>/
  meta.json              version, provenance, counts, FDR counts per view, software versions
  views.json             analysis views (views.tsv)
  genes.json             sorted gene symbols; genes are stored in shards of SHARD in this order
  genes/NNN.json         per gene: "a" (adjusted) and "u" (unadjusted) rows in views.json order,
                         each [est, ci_lo, ci_hi, p, q, flag] on the log scale (flag 1 = the fit or
                         its interval raised warnings, 2 = not converged), "r" = correlation with the
                         inflammation score per standardization set (order in meta.json)
  aliases.json           alias -> symbols (looked up only when a symbol is not found)
  genome/<adj>__<view>.json   every gene's [est, lo, hi, p, q, flag] for one primary view
  signatures.json        catalogue and rows (same format), references
  cohorts.json, identity.json, manifest.json
Rounding: genes as in the data layer (estimates 6 significant digits, p and q 8); signatures at full
precision; correlations with the inflammation score 3 decimals (as in gene_standardization).
Run: .venv/bin/python -I code/06_site_data.py
"""
import json
import math
import shutil
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
D = ROOT / "data" / VER
S = ROOT / "site" / "data" / VER
SHARD = 100


def _na(x):
    return x is None or (isinstance(x, float) and math.isnan(x))


def r4(x):  # log-scale estimates and limits: 6 significant digits, as in the data layer's gene table
    return None if _na(x) else float(f"{float(x):.6g}")


def g3(x):  # p and q: 8 significant digits, as in the data layer's gene table
    return None if _na(x) else float(f"{float(x):.8g}")


def full(x):  # signatures: full precision, as in associations_signature.tsv
    return None if _na(x) else float(x)


def dump(obj, rel):
    p = S / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, separators=(",", ":"), allow_nan=False))
    return p.stat().st_size


def tsv(rel):
    return pd.read_csv(D / rel, sep="\t", dtype=str, keep_default_na=False)


if S.exists():
    shutil.rmtree(S)
views = tsv("views.tsv")
vids = list(views.view_id)
dump(views.to_dict("records"), "views.json")

# ---------------------------------------------------------------- genes
ga = pd.read_csv(D / "associations_gene.tsv.gz", sep="\t", low_memory=False)
def flags(t):
    """1 = the fit or its interval raised warnings, 2 = not converged; pooled rows take the worst
    status of their component fits (component_flag)."""
    f = pd.Series(0, index=t.index)
    f[t.n_warnings.fillna(0) > 0] = 1
    f[t.converged.astype(str) == "False"] = 2
    pooled = t.component_flag.notna()
    f[pooled] = t.component_flag[pooled].astype(int)
    return f


ga["flag"] = flags(ga)
genes = sorted(ga.gene.unique())
std = pd.read_csv(D / "gene_standardization.tsv.gz", sep="\t", low_memory=False)
std_sets = list(dict.fromkeys(zip(std.score_set, std.series)))
rmat = std.pivot_table(index="gene", columns=["score_set", "series"], values="r_with_infl")[std_sets]
vix = {v: i for i, v in enumerate(vids)}


def rows_for(sub, f_est=r4, f_p=g3):
    out = [None] * len(vids)
    for r in sub.itertuples():
        out[vix[r.view_id]] = [f_est(r.est), f_est(r.ci_lo), f_est(r.ci_hi), f_p(r.p), f_p(r.q_bh), int(r.flag)]
    return out


by = {k: g for k, g in ga.groupby(["gene", "adjust"], sort=False)}
total = 0
for si in range(0, len(genes), SHARD):
    shard = {}
    for gname in genes[si:si + SHARD]:
        shard[gname] = {"a": rows_for(by[(gname, "infl")]), "u": rows_for(by[(gname, "none")]),
                        "r": [None if _na(x) else round(float(x), 3) for x in rmat.loc[gname].tolist()]}
    total += dump(shard, f"genes/{si // SHARD:03d}.json")
dump({"shard_size": SHARD, "genes": genes}, "genes.json")
print(f"gene shards: {math.ceil(len(genes) / SHARD)} files, {total / 1e6:.1f} MB")

al = tsv("gene_aliases.tsv")
dump({a: list(g.symbol) for a, g in al.groupby("alias")}, "aliases.json")

# genome-wide files for the primary views
gtotal = 0
fdr = []
primary = views[views.role == "primary"].view_id.tolist()
for adj in ("infl", "none"):
    sub = ga[ga.adjust == adj].set_index(["view_id", "gene"])
    for v in vids:
        x = sub.loc[v].reindex(genes)
        fdr.append(dict(adjust=adj, view_id=v, genes=int(x.p.notna().sum()), q05=int((x.q_bh < 0.05).sum()),
                        q10=int((x.q_bh < 0.10).sum()), p05=int((x.p < 0.05).sum()),
                        min_q=g3(x.q_bh.min()), warnings=int((x.flag > 0).sum())))
        if v in primary:
            gtotal += dump({"view_id": v, "adjust": adj,
                            "rows": [[r4(e), r4(lo), r4(hi), g3(p), g3(q), int(f)] for e, lo, hi, p, q, f in
                                     zip(x.est, x.ci_lo, x.ci_hi, x.p, x.q_bh, x.flag)]}, f"genome/{adj}__{v}.json")
print(f"genome files: {2 * len(primary)}, {gtotal / 1e6:.1f} MB")

# ---------------------------------------------------------------- signatures
sig = tsv("signatures.tsv")
sa = pd.read_csv(D / "associations_signature.tsv", sep="\t")
sa["flag"] = flags(sa)
recs = []
for r in sig.to_dict("records"):
    sub = sa[sa.marker == r["signature_id"]]
    r["a"] = rows_for(sub[sub.adjust == "infl"], full, full) if (sub.adjust == "infl").any() else None
    r["u"] = rows_for(sub[sub.adjust == "none"], full, full) if (sub.adjust == "none").any() else None
    recs.append(r)
refs = tsv("references.tsv")
dump({"signatures": recs, "references": refs.to_dict("records")}, "signatures.json")

# ---------------------------------------------------------------- cohorts, identity, manifest
dump({"cohorts": tsv("cohorts.tsv").to_dict("records")}, "cohorts.json")
ident = {p.stem: tsv(f"identity/{p.name}").to_dict("records") for p in sorted((D / "identity").glob("*.tsv"))}
dump(ident, "identity.json")
dump(tsv("MANIFEST.tsv").to_dict("records"), "manifest.json")
# resource analyses (code/10_resource_analyses.py, code/10b_permutation_null.R), shown on the Methods page
R = ROOT / "results" / "resource"
dump({p.stem: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).to_dict("records")
      for p in sorted(R.glob("*.tsv"))}, "resource.json")

# ---------------------------------------------------------------- meta
samples = tsv("samples.tsv")
prov = pd.concat([pd.read_csv(p, sep="\t", dtype=str).assign(script=p.name.split(".")[0])
                  for p in sorted((D / "provenance").glob("*.inputs.tsv"))])
study = Path(__import__("os").environ.get("STUDY_DIR", Path.home() / "claude-projects" / "ibd-biologic-response"))
commit = dict(pd.read_csv(ROOT / "config" / "study_pin.tsv", sep="\t", dtype=str).values)["study_commit"]
head = subprocess.run(["git", "-C", str(study), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
soft = tsv("provenance/software.tsv") if (D / "provenance" / "software.tsv").exists() else pd.DataFrame()
meta = {
    "version": VER,
    "study_commit": commit,
    "pinned_inputs": int(len(pd.read_csv(ROOT / "config" / "inputs_sha256.tsv", sep="\t"))),
    "study_tags": ["freeze-1", "freeze-2"],
    "counts": {"genes": len(genes), "signatures": len(sig), "views": len(vids),
               "series": int(len(tsv("cohorts.tsv"))),
               "independent_cohorts": int(tsv("cohorts.tsv").role.str.startswith("independent").sum()),
               "patients_primary": int((samples.include_primary == "True").sum()),
               "patients_crohns": int(samples.disease.isin(["CDc", "CDi"]).sum()),
               "patients_reprofiled": int(((samples.series == "GSE73661") & (samples.arm_class == "anti-TNF")).sum()),
               "fits": int(len(ga[ga.view_id.isin(views[views.kind != "pooled"].view_id)]) + int(len(sa[sa.view_id.isin(views[views.kind != "pooled"].view_id)])))},
    "fdr": fdr,
    "std_sets": [{"score_set": a, "series": b} for a, b in std_sets],
    "software": soft.to_dict("records"),
    "inputs": len(prov),
    "release": {k: (v if isinstance(v, str) else "") for k, v in
                pd.read_csv(ROOT / "config" / "release.tsv", sep="\t", dtype=str, keep_default_na=False)[["key", "value"]].values},
}
dump(meta, "meta.json")
(S.parent / "VERSION.json").write_text(json.dumps({"version": VER}))
print("site data written to", S)
