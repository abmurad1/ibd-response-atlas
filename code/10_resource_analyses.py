"""Atlas step 10: what the gene-level results can show, from the data layer only (no new fits).

results/resource/
  detectability.tsv            per view and adjustment: median standard error of the gene
                               log-odds ratios and the odds ratio per SD detectable with 80% power
                               at two-sided alpha 0.05 (approximate: exp(2.80 x median SE))
  reproducibility.tsv          pairs of views: Spearman correlation of the gene log-odds ratios,
                               and sign agreement among genes nominally associated (p < 0.05) in
                               the first view; same patients on two platforms, same patients with
                               two end points, independent anti-TNF cohorts, drug classes, drug vs
                               placebo
  inflammation_dependence.tsv  per within-arm view: Spearman correlation between a gene's log-odds
                               ratio and its correlation with the inflammation score in that cohort
  attenuation.tsv              median |log OR| and interval width, unadjusted vs adjusted, by tertile of
                               the gene's |correlation| with the inflammation score
  loco_concordance.tsv         anti-TNF cohorts: pool of two vs the held-out third
  pooled_component_flags.tsv   pooled rows with a warned or non-converged component fit
  fdr_summary.tsv              per view and adjustment: genes with p < 0.05 and q < 0.05, and the
                               genomic-control inflation factor lambda (median chi-square / 0.4549)
Run: .venv/bin/python -I code/10_resource_analyses.py
"""
import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
D = ROOT / "data" / VER
OUT = ROOT / "results" / "resource"
OUT.mkdir(parents=True, exist_ok=True)
Z80 = 1.959964 + 0.841621  # two-sided alpha 0.05, power 0.80
CHI2_MEDIAN_1DF = 0.454936


def spearman(a, b):
    ok = a.notna() & b.notna()
    return float(a[ok].rank().corr(b[ok].rank())), int(ok.sum())


def chi2_from_p(p):
    from math import erfc  # noqa: F401  (documented: two-sided p -> 1-df chi-square via the normal quantile)
    z = np.abs(_norm_isf(np.asarray(p, dtype=float) / 2))
    return z ** 2


def _norm_isf(q):
    # inverse survival function of the standard normal (Acklam's rational approximation, |error| < 1.2e-9
    # after one Newton step), avoiding a SciPy dependency
    q = np.clip(q, 1e-300, 1 - 1e-16)
    p = 1 - q
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00]
    x = np.empty_like(p)
    lo, hi = p < 0.02425, p > 1 - 0.02425
    mid = ~(lo | hi)
    t = np.sqrt(-2 * np.log(p[lo]))
    x[lo] = (((((c[0] * t + c[1]) * t + c[2]) * t + c[3]) * t + c[4]) * t + c[5]) / ((((d[0] * t + d[1]) * t + d[2]) * t + d[3]) * t + 1)
    r = p[mid] - 0.5
    s = r * r
    x[mid] = (((((a[0] * s + a[1]) * s + a[2]) * s + a[3]) * s + a[4]) * s + a[5]) * r / (((((b[0] * s + b[1]) * s + b[2]) * s + b[3]) * s + b[4]) * s + 1)
    t = np.sqrt(-2 * np.log(1 - p[hi]))
    x[hi] = -(((((c[0] * t + c[1]) * t + c[2]) * t + c[3]) * t + c[4]) * t + c[5]) / ((((d[0] * t + d[1]) * t + d[2]) * t + d[3]) * t + 1)
    erfc_v = np.vectorize(math.erfc)
    e = 0.5 * erfc_v(-x / math.sqrt(2)) - p  # Newton refinement on the normal CDF
    x = x - e * math.sqrt(2 * math.pi) * np.exp(x * x / 2)
    return x


views = pd.read_csv(D / "views.tsv", sep="\t", dtype=str, keep_default_na=False)
ga = pd.read_csv(D / "associations_gene.tsv.gz", sep="\t", low_memory=False)
est = ga.pivot_table(index="gene", columns=["adjust", "view_id"], values="est")
pv = ga.pivot_table(index="gene", columns=["adjust", "view_id"], values="p")
se = ga.pivot_table(index="gene", columns=["adjust", "view_id"], values="se")

# ---------------------------------------------------------------- detectability
rows = []
for adj in ("infl", "none"):
    for v in views.itertuples():
        s = se[(adj, v.view_id)].dropna()
        m = float(s.median())
        rows.append(dict(adjust=adj, view_id=v.view_id, kind=v.kind, role=v.role, n=v.n, responders=v.responders, genes=len(s),
                         median_se=round(m, 4), se_q25=round(float(s.quantile(0.25)), 4), se_q75=round(float(s.quantile(0.75)), 4),
                         detectable_or_80pct=round(math.exp(Z80 * m), 2), detectable_or_80pct_below_1=round(math.exp(-Z80 * m), 2)))
pd.DataFrame(rows).to_csv(OUT / "detectability.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- reproducibility
pairs = [
    ("same patients, other platform", "LEUVEN_IFX", "LEUVEN_IFX_HuGene"),
    ("same patients, other end point", "ACT1_IFX", "ACT1_IFX_heal"),
    ("same patients, other end point", "UNIFI_UST", "UNIFI_UST_heal"),
    ("same patients, other end point", "UNIFI_PBO", "UNIFI_PBO_heal"),
    ("same patients, other end point", "UNIFI_USTxPBO", "UNIFI_USTxPBO_heal"),
    ("independent anti-TNF cohorts", "ACT1_IFX", "PURSUIT_GLM"),
    ("independent anti-TNF cohorts", "ACT1_IFX", "LEUVEN_IFX"),
    ("independent anti-TNF cohorts", "PURSUIT_GLM", "LEUVEN_IFX"),
    ("different drug classes", "POOL_antiTNF", "UNIFI_UST"),
    ("different drug classes", "POOL_antiTNF", "GEMINI_VDZ"),
    ("different drug classes", "UNIFI_UST", "GEMINI_VDZ"),
    ("drug vs placebo arm", "POOL_antiTNF", "POOL_PBO"),
    ("drug vs placebo arm", "UNIFI_UST", "UNIFI_PBO"),
]
rows = []
for adj in ("none", "infl"):
    for kind, a, b in pairs:
        r, n = spearman(est[(adj, a)], est[(adj, b)])
        sig = pv[(adj, a)] < 0.05
        both = sig & est[(adj, b)].notna()
        agree = float((np.sign(est.loc[both, (adj, a)]) == np.sign(est.loc[both, (adj, b)])).mean()) if both.any() else float("nan")
        rows.append(dict(adjust=adj, comparison=kind, view_a=a, view_b=b, genes=n, spearman_r=round(r, 3),
                         genes_p05_in_a=int(sig.sum()), sign_agreement_in_b=round(agree, 3)))
pd.DataFrame(rows).to_csv(OUT / "reproducibility.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- inflammation dependence
std = pd.read_csv(D / "gene_standardization.tsv.gz", sep="\t", low_memory=False)
rinfl = std.pivot_table(index="gene", columns=["score_set", "series"], values="r_with_infl")
setof = {"CD": None, "REP": ("replicate", "GSE73661")}
rows = []
for v in views[views.kind == "within_arm"].itertuples():
    if v.source_test == "CD":
        key = ("cd_colon" if "CDc" in v.view_id else "cd_ileum", "GSE16879")
    elif v.source_test == "REP":
        key = ("replicate", "GSE73661")
    else:
        key = ("primary", v.series.split()[0])
    for adj in ("none", "infl"):
        r, n = spearman(est[(adj, v.view_id)], rinfl[key])
        rows.append(dict(view_id=v.view_id, adjust=adj, standardization_set=f"{key[0]} {key[1]}", genes=n, spearman_r=round(r, 3)))
pd.DataFrame(rows).to_csv(OUT / "inflammation_dependence.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- FDR and inflation
rows = []
for adj in ("none", "infl"):
    for v in views.itertuples():
        sub = ga[(ga.adjust == adj) & (ga.view_id == v.view_id)]
        p = sub.p.dropna().to_numpy()
        lam = float(np.median(chi2_from_p(p)) / CHI2_MEDIAN_1DF)
        rows.append(dict(adjust=adj, view_id=v.view_id, role=v.role, genes=len(p), p05=int((p < 0.05).sum()),
                         q05=int((sub.q_bh < 0.05).sum()), q10=int((sub.q_bh < 0.10).sum()), lambda_gc=round(lam, 3)))
pd.DataFrame(rows).to_csv(OUT / "fdr_summary.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- attenuation vs precision
lo = ga.pivot_table(index="gene", columns=["adjust", "view_id"], values="ci_lo")
hi = ga.pivot_table(index="gene", columns=["adjust", "view_id"], values="ci_hi")
rows = []
for v in views[(views.kind == "within_arm") & (views.role == "primary")].itertuples():
    key = ("primary", v.series.split()[0])
    r = rinfl[key].reindex(est.index).abs()
    tert = pd.qcut(r, 3, labels=["low |r|", "middle |r|", "high |r|"])
    for stratum in ["all genes", "low |r|", "middle |r|", "high |r|"]:
        m = pd.Series(True, index=est.index) if stratum == "all genes" else (tert == stratum)
        row = dict(view_id=v.view_id, stratum=stratum, genes=int(m.sum()))
        for adj in ("none", "infl"):
            row[f"median_abs_log_or_{adj}"] = round(float(est.loc[m, (adj, v.view_id)].abs().median()), 3)
            row[f"median_ci_width_{adj}"] = round(float((hi.loc[m, (adj, v.view_id)] - lo.loc[m, (adj, v.view_id)]).median()), 3)
        rows.append(row)
pd.DataFrame(rows).to_csv(OUT / "attenuation.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- leave-one-cohort-out replication (anti-TNF)
rows = []
cohorts = ["ACT1_IFX", "PURSUIT_GLM", "LEUVEN_IFX"]
for adj in ("none", "infl"):
    for held in cohorts:
        train = [c for c in cohorts if c != held]
        w = [1 / se[(adj, c)] ** 2 for c in train]
        pooled = sum(wi * est[(adj, c)] for wi, c in zip(w, train)) / sum(w)
        pse = 1 / np.sqrt(sum(w))
        r, n = spearman(pooled, est[(adj, held)])
        zp = (pooled / pse).abs()
        sig = zp > 1.959964
        agree = float((np.sign(pooled[sig]) == np.sign(est.loc[sig, (adj, held)])).mean())
        rows.append(dict(adjust=adj, held_out=held, pooled_from=";".join(train), genes=n, spearman_r=round(r, 3),
                         genes_p05_pooled=int(sig.sum()), sign_agreement_held_out=round(agree, 3)))
pd.DataFrame(rows).to_csv(OUT / "loco_concordance.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- pooled rows with unstable components
pl = ga[ga.k.notna()]
pd.DataFrame([dict(adjust=a, view_id=v, pooled_rows=len(g), component_warning=int((g.component_flag == 1).sum()),
                   component_not_converged=int((g.component_flag == 2).sum()))
              for (a, v), g in pl.groupby(["adjust", "view_id"])]).to_csv(OUT / "pooled_component_flags.tsv", sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- pooled sensitivity without unstable components
comp_of = views[views.pooled_into != ""].groupby("pooled_into").view_id.apply(list).to_dict()
flag = ga.assign(f=np.where(ga.converged.astype(str) == "False", 2, np.where(ga.n_warnings.fillna(0) > 0, 1, 0)))
fl = flag.pivot_table(index="gene", columns=["adjust", "view_id"], values="f")
rows = []
for (a, v), g in ga[ga.component_flag.fillna(0) > 0].groupby(["adjust", "view_id"]):
    comps = comp_of[v]
    for gene in g.gene:
        keep = [c for c in comps if fl.loc[gene, (a, c)] == 0]
        orig = g[g.gene == gene].iloc[0]
        row = dict(adjust=a, view_id=v, gene=gene, components_kept=";".join(keep), est_all=orig.est, p_all=orig.p)
        if keep:
            w = np.array([1 / se.loc[gene, (a, c)] ** 2 for c in keep])
            e = float((w * np.array([est.loc[gene, (a, c)] for c in keep])).sum() / w.sum())
            sd = float(1 / math.sqrt(w.sum()))
            row.update(est_stable=round(e, 6), se_stable=round(sd, 6), p_stable=float(f"{math.erfc(abs(e / sd) / math.sqrt(2)):.6g}"))
        rows.append(row)
ps = pd.DataFrame(rows)
ps.to_csv(OUT / "pooled_excluding_unstable.tsv", sep="\t", index=False, lineterminator="\n")

(OUT / "README.md").write_text("""# Resource analyses (from the data layer only)

Written by `code/10_resource_analyses.py` (detectability, reproducibility, inflammation dependence,
FDR summary) and `code/10b_permutation_null.R` (label-permutation calibration). No new model fits
except the permutation runs, which use the study's frozen estimators on permuted labels.

- `detectability.tsv`: `median_se` of the gene log-odds ratios per view; `detectable_or_80pct` =
  exp(2.80 x median SE), the odds ratio per SD a typical gene would need for 80% power at two-sided
  alpha 0.05 (approximate; Firth standard errors).
- `reproducibility.tsv`: `spearman_r` between the gene log-odds ratios of two views; among genes
  with p < 0.05 in `view_a`, `sign_agreement_in_b` is the share with the same sign in `view_b`
  (0.5 expected by chance).
- `inflammation_dependence.tsv`: Spearman correlation between each gene's log-odds ratio and its
  within-cohort correlation with the inflammation score.
- `fdr_summary.tsv`: genes with p < 0.05, q < 0.05 and q < 0.10; `lambda_gc` = median 1-df
  chi-square of the gene p values / 0.4549 (1 = calibrated under the null; correlated genes and
  real signal move it).
- `permutation_null.tsv`: the same summaries after permuting response within cohort and arm.
- `attenuation.tsv`: median absolute log-odds ratio and median 95% interval width, unadjusted and
  adjusted, for all genes and by tertile of the gene's absolute correlation with the inflammation score.
- `loco_concordance.tsv`: for each anti-TNF cohort held out, the inverse-variance pool of the other two
  versus the held-out cohort (Spearman r; sign agreement among genes with pooled p < 0.05).
- `pooled_component_flags.tsv`: pooled rows whose component fits raised warnings or did not converge.
- `pooled_excluding_unstable.tsv`: for each such pooled row, the inverse-variance pool of the stable
  components only (`est_stable`, `se_stable`, Wald `p_stable`), beside the published pool.
""")
print(pd.read_csv(OUT / "detectability.tsv", sep="\t").query("role == 'primary' and adjust == 'infl'")[["view_id", "n", "median_se", "detectable_or_80pct"]].to_string(index=False))
print(pd.read_csv(OUT / "reproducibility.tsv", sep="\t").to_string(index=False))
print(pd.read_csv(OUT / "inflammation_dependence.tsv", sep="\t").to_string(index=False))
print(pd.read_csv(OUT / "fdr_summary.tsv", sep="\t").query("role == 'primary'").to_string(index=False))
