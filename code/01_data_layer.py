"""Atlas step 1: the sample, cohort, signature and identity tables of the data layer.

Reads the study's outputs (read-only; STUDY_DIR, default ~/claude-projects/ibd-biologic-response)
and writes data/<VERSION>/:
  views.tsv            analysis views (config/views.tsv) with n and responders computed here
  cohorts.tsv          one row per GEO series: platform, arrays, role after the identity audit
  samples.tsv          one row per week-0 array of the study's analysis-set table, with the
                       response label, the GEO field it was read from, alternative labels,
                       analysis-set membership, the views it enters, and identity-audit flags
  sample_scores.tsv    per-patient inflammation, baseline and programme scores (derived; each
                       standardized within its series and set, as in the study)
  signatures.tsv       signature catalogue (no gene weights are redistributed)
  references.tsv       sources of the signatures, from the study's verified reference table
  identity/*.tsv       every matched pair of the three identity routes, the validation of the
                       person-stable gene panel, the negative checks, and a numeric summary
  provenance/01_data_layer.inputs.tsv   SHA-256 of every input file read
Run: .venv/bin/python -I code/01_data_layer.py
"""
import hashlib
import os
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
STUDY = Path(os.environ.get("STUDY_DIR", Path.home() / "claude-projects" / "ibd-biologic-response"))
VER = (ROOT / "config" / "VERSION").read_text().strip()
OUT = ROOT / "data" / VER
S1 = STUDY / "results" / "stage1"
READ = []


def src(rel):
    p = STUDY / rel
    if not p.exists():
        raise SystemExit(f"missing study input: {p}")
    READ.append(rel)
    return p


def tsv(rel, **kw):
    return pd.read_csv(src(rel), sep="\t", dtype=str, keep_default_na=False, **kw)


def write(df, rel):
    p = OUT / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(p, sep="\t", index=False, lineterminator="\n")
    print(f"{rel}: {len(df)} rows")


def grab(text, pattern, cast=float, n=1):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit(f"pattern not found in study summary: {pattern}")
    vals = [cast(m.group(i)) for i in range(1, n + 1)]
    return vals[0] if n == 1 else vals


# ---------------------------------------------------------------- analysis sets and views
sets = tsv("results/stage1/analysis_sets.tsv")
views = pd.read_csv(ROOT / "config" / "views.tsv", sep="\t", dtype=str, keep_default_na=False)
yes = sets.include_primary == "True"
uc = sets.disease == "UC"


def members(v):
    """Rows of the analysis-set table that enter view v, and the label column used."""
    c, t = v.cohort_key, v.source_test
    if t in ("H1", "UST_arm", "H3b"):
        arm = {"H1": "anti-TNF", "UST_arm": "anti-IL-12/23", "H3b": "anti-integrin"}[t]
        return sets[yes & (sets.cohort == c) & (sets.arm_class == arm)], "response"
    if t == "H3c":
        return sets[yes & (sets.cohort == c) & (sets.arm_class == "placebo")], "response"
    if t in ("H2", "H3a"):
        return sets[yes & (sets.cohort == c)], "response"
    if t == "CD":
        dis = {"Leuven-CDc": "CDc", "Leuven-CDi": "CDi"}[c]
        return sets[(sets.series == "GSE16879") & (sets.disease == dis)], "response"
    if t == "REP":
        return sets[(sets.series == "GSE73661") & (sets.arm_class == "anti-TNF")], "response"
    if t.startswith("ALT_"):
        base = sets[yes & (sets.cohort == c) & (sets.alt_response != "")]
        arm = {"ALT_H1": ["anti-TNF"], "ALT_UST_arm": ["anti-IL-12/23"], "ALT_H3c": ["placebo"],
               "ALT_H3a": ["anti-IL-12/23", "placebo"]}[t]
        return base[base.arm_class.isin(arm)], "alt_response"
    return None, None


vrows = []
view_of_sample = {}
for v in views.itertuples():
    m, col = members(v)
    if m is None:  # pooled views: sums over their component views
        vrows.append(dict(view_id=v.view_id, n="", responders="", non_responders=""))
        continue
    y = m[col].astype(float)
    if y.isna().any():
        raise SystemExit(f"missing label in view {v.view_id}")
    vrows.append(dict(view_id=v.view_id, n=len(m), responders=int(y.sum()), non_responders=int((1 - y).sum())))
    for g in m.gsm:
        view_of_sample.setdefault(g, []).append(v.view_id)
vn = pd.DataFrame(vrows)
views_out = views.merge(vn, on="view_id")
# pooled views: n and responders summed over their components
for v in views_out.itertuples():
    if v.kind == "pooled":
        comp = views_out[views_out.pooled_into == v.view_id]
        views_out.loc[views_out.view_id == v.view_id, ["n", "responders", "non_responders"]] = [
            int(comp.n.astype(int).sum()), int(comp.responders.astype(int).sum()), int(comp.non_responders.astype(int).sum())]
        views_out.loc[views_out.view_id == v.view_id, "note"] = (
            v.note + f" Components: {', '.join(comp.view_id)}.").strip()
write(views_out, "views.tsv")

# ---------------------------------------------------------------- identity audit
md5 = tsv("results/stage1/cel_md5.tsv")
dup = tsv("results/stage1/identity_duplicates.tsv")
cross = tsv("results/stage1/barcode_cross.tsv")
disj = tsv("results/stage1/barcode_disjoint.tsv")
valid = tsv("results/stage1/barcode_validation.tsv")
bgenes = tsv("results/stage1/barcode_genes.tsv")
post = tsv("results/stage1/barcode_post.tsv")
ifxall = tsv("results/stage1/barcode_ifx_all.tsv")
vdz = tsv("results/stage1/barcode_vdz.tsv")
vdzc = tsv("results/stage1/barcode_vdz_confirm.tsv")
audit = tsv("results/stage1/gse73661_record_audit.tsv")
id_txt = src("results/stage1/identity_summary.txt").read_text()
bc_txt = src("results/stage1/barcode_summary.txt").read_text()
ck_txt = src("results/stage1/barcode_checks_summary.txt").read_text()

hash_pairs = dup[dup.route == "md5"].rename(columns={"value": "identical"})
hash_pairs = hash_pairs.assign(same_gsm_accession=(hash_pairs.gsm_a == hash_pairs.gsm_b))
for side in ("a", "b"):
    hash_pairs = hash_pairs.merge(md5[["gsm", "gse", "md5_decompressed"]].rename(
        columns={"gsm": f"gsm_{side}", "gse": f"gse_{side}", "md5_decompressed": f"md5_{side}"}),
        on=[f"gsm_{side}", f"gse_{side}"], how="left")
if (hash_pairs.md5_a != hash_pairs.md5_b).any():
    raise SystemExit("hash pairs whose hashes differ")
write(hash_pairs[["gse_a", "gsm_a", "gse_b", "gsm_b", "same_gsm_accession", "md5_a"]].rename(
    columns={"md5_a": "md5_decompressed_cel"}), "identity/array_hash_pairs.tsv")
expr_pairs = dup[dup.route == "expression_r"].rename(columns={"value": "pearson_r"})
write(expr_pairs[["gse_a", "gsm_a", "gse_b", "gsm_b", "pearson_r"]], "identity/expression_pairs.tsv")

# per series-pair summary of the expression route
er = []
for line in id_txt.splitlines():
    m = re.match(r"(GSE\d+) vs (GSE\d+): (\d+) genes; arrays of GSE\d+ with best r > 0\.995: (\d+) of (\d+); "
                 r"median best r ([0-9.]+); median second-best r ([0-9.]+)", line)
    if m:
        er.append(dict(series_a=m[1], series_b=m[2], genes=int(m[3]), arrays_best_r_above_0_995=int(m[4]),
                       arrays_of_series_a=int(m[5]), median_best_r=float(m[6]), median_second_best_r=float(m[7])))
if len(er) != 7:
    raise SystemExit(f"expected 7 series-pair lines in identity_summary.txt, found {len(er)}")
write(pd.DataFrame(er), "identity/expression_route_summary.tsv")

pp = cross.merge(post[["patient_73661", "post_best_16879", "r_post", "same_person_as_week0_match"]],
                 on="patient_73661", how="left").merge(
    ifxall[["patient_73661", "best_any_ibd", "disease", "same_as_uc_only_match"]].rename(
        columns={"best_any_ibd": "best_match_all_ibd", "disease": "best_match_all_ibd_disease"}),
    on="patient_73661", how="left").merge(
    disj[["gsm_73661", "best_patient_16879", "r_best", "called_shared", "same_as_original"]].rename(
        columns={"best_patient_16879": "disjoint_panel_best", "r_best": "disjoint_panel_r",
                 "called_shared": "disjoint_panel_called", "same_as_original": "disjoint_panel_same_best"}),
    on="gsm_73661", how="left")
write(pp, "identity/person_panel_matches.tsv")
write(valid, "identity/person_panel_validation.tsv")
write(bgenes.rename(columns={"s16": "stability_GSE16879", "s73": "stability_GSE73661", "min": "stability_min"}),
      "identity/person_panel_genes.tsv")
write(vdz, "identity/negative_check_vedolizumab_placebo.tsv")
write(vdzc, "identity/negative_check_confirmation.tsv")
write(audit, "identity/gse73661_record_audit.tsv")

thr = grab(bc_txt, r"different-person r, 99th percentile \(max of the two series\): ([0-9.]+)")
chance, p_chance = grab(bc_txt, r"chance agreement for unrelated pairs ([0-9.]+); P\(>= \d+ of \d+ by chance\) = ([0-9.e-]+)", n=2)
p_perm = grab(ck_txt, r"permutations\); exact P\(>= 22\) = ([0-9.e-]+)")
cb = lambda s: int((s == "True").sum())
summary = [
    ("arrays_hashed", len(md5), "cel_md5.tsv rows (decompressed CEL content, all arrays of the 7 series)"),
    ("hash_identical_pairs_GSE12251_GSE23597", int(((hash_pairs.gse_a == "GSE12251") & (hash_pairs.gse_b == "GSE23597")).sum()), "identity_duplicates.tsv, route md5"),
    ("hash_identical_pairs_GSE14580_GSE16879", int(((hash_pairs.gse_a == "GSE14580") & (hash_pairs.gse_b == "GSE16879")).sum()), "identity_duplicates.tsv, route md5"),
    ("hash_pairs_sharing_gsm_accession", int(hash_pairs.same_gsm_accession.sum()), "identity_duplicates.tsv, route md5"),
    ("expression_pairs_r_above_0_995", len(expr_pairs), "identity_duplicates.tsv, route expression_r"),
    ("expression_pairs_equal_to_hash_pairs", int(set(zip(expr_pairs.gsm_a, expr_pairs.gsm_b)) == set(zip(hash_pairs.gsm_a, hash_pairs.gsm_b))), "1 = the two routes found the same pairs"),
    ("panel_genes", len(bgenes), "barcode_genes.tsv rows (stability >= 0.7 in both series)"),
    ("panel_threshold_r", thr, "barcode_summary.txt: different-person r, 99th percentile (max of the two series)"),
    ("panel_queries", len(cross), "barcode_cross.tsv rows (GSE73661 infliximab week-0 arrays)"),
    ("panel_called_shared", cb(cross.called_shared), "mutual best, sex-concordant and r above the threshold"),
    ("panel_mutual_best", cb(cross.mutual_top), "barcode_cross.tsv"),
    ("panel_labels_agree", cb(cross.labels_agree), "barcode_cross.tsv (healing labels in both series)"),
    ("panel_label_chance_agreement", chance, "barcode_summary.txt"),
    ("panel_label_agreement_p_binomial", p_chance, "barcode_summary.txt"),
    ("panel_label_agreement_p_exact_one_to_one", p_perm, "barcode_checks_summary.txt"),
    ("panel_post_treatment_rematch", cb(post.same_person_as_week0_match), "barcode_post.tsv"),
    ("panel_best_match_is_uc_among_all_ibd", int((ifxall.disease == "UC").sum()), "barcode_ifx_all.tsv"),
    ("panel_disjoint_called_shared", cb(disj.called_shared), "barcode_disjoint.tsv (panel chosen on other donors)"),
    ("panel_disjoint_same_best_match", cb(disj.same_as_original), "barcode_disjoint.tsv"),
    ("negative_check_queries_above_threshold", len(vdzc), "barcode_vdz_confirm.tsv rows"),
    ("negative_check_null_best_of_n_p95", float(vdzc.null_best_of_N_p95.astype(float).max()), "barcode_vdz_confirm.tsv"),
    ("negative_check_target_is_crohns", int((vdzc.target_disease == "CD").sum()), "barcode_vdz_confirm.tsv (GEMINI enrolled UC only)"),
    ("negative_check_above_null_p95", int((vdzc.r_week0.astype(float) > vdzc.null_best_of_N_p95.astype(float)).sum()), "barcode_vdz_confirm.tsv"),
    ("negative_check_post_array_rematch", cb(vdzc.post_best_same_target), "barcode_vdz_confirm.tsv (not used to call overlap: a look-alike re-matches too)"),
]
for _, r in valid.iterrows():
    summary.append((f"panel_split_half_reidentified_{r.series}", f"{r.top1_reidentified} of {r.half_B_pairs}", "barcode_validation.tsv"))
write(pd.DataFrame(summary, columns=["metric", "value", "source"]), "identity/summary.tsv")

# ---------------------------------------------------------------- samples
s = sets.copy()
s["alt_label_source"] = ""
s.loc[(s.cohort == "ACT1") & (s.alt_endpoint != ""), "alt_label_source"] = "GSE12251: ch_wk8rsphm (joined on patient)"
s.loc[(s.cohort == "UNIFI") & (s.alt_endpoint != ""), "alt_label_source"] = "GSE206285: ch_mucosal_healing_at_week_8"
plat = pd.concat([tsv(f"results/stage1/samples_{g}.tsv")[["gsm", "platform"]].assign(series=g)
                  for g in ["GSE16879", "GSE23597", "GSE73661", "GSE92415", "GSE206285", "GSE12251", "GSE14580"]])
s = s.merge(plat[["gsm", "series", "platform"]], on=["gsm", "series"], how="left")
s = s.merge(md5[["gsm", "gse", "md5_decompressed"]].rename(columns={"gse": "series", "md5_decompressed": "cel_md5_decompressed"}),
            on=["gsm", "series"], how="left")
part = {}
for r in hash_pairs.itertuples():
    part.setdefault((r.gse_b, r.gsm_b), []).append(f"{r.gse_a}:{r.gsm_a}")
    part.setdefault((r.gse_a, r.gsm_a), []).append(f"{r.gse_b}:{r.gsm_b}")
s["byte_identical_to"] = [";".join(part.get((a, b), [])) for a, b in zip(s.series, s.gsm)]
epart = {}
for r in expr_pairs.itertuples():
    epart.setdefault((r.gse_b, r.gsm_b), []).append(f"{r.gse_a}:{r.gsm_a} (r {float(r.pearson_r):.4f})")
s["expression_duplicate_of"] = [";".join(epart.get((a, b), [])) for a, b in zip(s.series, s.gsm)]
pm = cross.set_index("gsm_73661")
for col, srcc in [("panel_best_match", "best_patient_16879"), ("panel_r_best", "r_best"), ("panel_r_second", "r_second"),
                  ("panel_sex_concordant", "sex_concordant"), ("panel_mutual_best", "mutual_top"),
                  ("panel_above_threshold", "above_diff_person_p99"), ("panel_called_same_patient", "called_shared")]:
    s[col] = s.gsm.map(pm[srcc]).fillna("")
s.loc[s.panel_best_match != "", "panel_best_match"] = "GSE16879 " + s.loc[s.panel_best_match != "", "panel_best_match"]
s["atlas_views"] = s.gsm.map(lambda g: ";".join(view_of_sample.get(g, [])))
# same_patient_as: the study's analysis-set table lists the best panel match of all 23 re-profiled
# patients; the atlas keeps it only where every identity criterion is met (the 2 others stay visible as
# panel_best_match with panel_called_same_patient False). Codex review, 7 Dec 2026.
s.loc[s.panel_called_same_patient != "True", "same_patient_as"] = ""

# the GEO record each label was read from (the study's rules in code/04_analysis_sets.py, re-derived
# and checked against the study's labels): GSE73661 labels come from the R/NR in the source name of the
# patient's first post-baseline biopsy in the same arm; the ACT1 alternative label from the first
# GSE12251 record of the patient; every other label from the week-0 record itself.
s73 = tsv("results/stage1/samples_GSE73661.tsv")
s73["lab"] = s73.source_name.str.extract(r"\((R|NR)\)")[0]
first_post = {"IFX": ["W4_W6"], "vdz_vdz4w": ["W6"], "vdz_vdz8w": ["W6"], "vdz_plac": ["W6"], "vdz4w": ["W12"], "plac_plac": ["W6"]}
label_src, chk = [], []
for r in s.itertuples():
    if r.series != "GSE73661":
        label_src.append(r.gsm)
        continue
    post = s73[(s73.ch_study_individual_number == r.patient) & (s73.ch_induction_therapy_maintenance_therapy == r.dose)
               & (s73["ch_week_(w)"].isin(first_post[r.dose])) & s73.lab.notna()]
    if len(post) == 1:
        label_src.append(post.gsm.iloc[0])
        chk.append((r.response, "1.0" if post.lab.iloc[0] == "R" else "0.0"))
    else:
        label_src.append("")
        chk.append((r.response, ""))
if any(a != b for a, b in chk):
    raise SystemExit("re-derived GSE73661 labels differ from the study's")
s["label_source_gsm"] = label_src
g12 = tsv("results/stage1/samples_GSE12251.tsv")
g12["patient"] = g12.title.str.extract(r"^(P\d+)/")[0]
first12 = g12.groupby("patient").first()
yn12 = {"Yes": "1.0", "No": "0.0"}
s["alt_label_source_gsm"] = ""
m = (s.cohort == "ACT1") & (s.alt_endpoint != "")
for i in s.index[m]:
    rec = first12.loc[s.at[i, "patient"]]
    if yn12.get(rec.ch_wk8rsphm) != s.at[i, "alt_response"]:
        raise SystemExit("re-derived ACT1 alternative label differs from the study's")
    s.at[i, "alt_label_source_gsm"] = rec.gsm
mu = (s.cohort == "UNIFI") & (s.alt_response != "")
s.loc[mu, "alt_label_source_gsm"] = s.loc[mu, "gsm"]
rp = (s.series == "GSE73661") & (s.arm_class == "anti-TNF")
s.loc[rp, "exclusion_reason"] = ("GSE73661 infliximab arm: the Leuven UC patients re-profiled on HuGene 1.0 ST (21 confirmed, "
                                 "2 candidate person-panel matches); replicate view only")
cols = ["gsm", "series", "platform", "cohort", "patient", "disease", "drug", "dose", "arm_class", "endpoint", "response",
        "label_source", "label_source_gsm", "alt_endpoint", "alt_response", "alt_label_source", "alt_label_source_gsm",
        "severity_covariate", "include_primary",
        "exclusion_reason", "atlas_views", "same_patient_as", "cel_md5_decompressed", "byte_identical_to",
        "expression_duplicate_of", "panel_best_match", "panel_r_best", "panel_r_second", "panel_sex_concordant",
        "panel_mutual_best", "panel_above_threshold", "panel_called_same_patient"]
if s.platform.isna().any() or s.cel_md5_decompressed.isna().any():
    raise SystemExit("sample without platform or hash")
write(s[cols].sort_values(["series", "cohort", "arm_class", "gsm"]), "samples.tsv")

# ---------------------------------------------------------------- cohorts (GEO series)
arrays = md5.groupby("gse").size()
role = {
    "GSE23597": ("ACT1", "independent cohort", "Infliximab and placebo arms; week-0 biopsies analysed."),
    "GSE92415": ("PURSUIT", "independent cohort", "Golimumab and placebo arms; week-0 biopsies analysed."),
    "GSE16879": ("Leuven (open label)", "independent cohort", "Infliximab; UC in the primary set, Crohn's disease as sensitivity views."),
    "GSE73661": ("GEMINI I and long-term study; Leuven re-profiling", "independent cohort (vedolizumab arm) + re-profiled patients (infliximab arm)",
                 "Vedolizumab arm analysed; the 23 infliximab patients best-match 23 of GSE16879's 24 UC patients on the person-stable gene panel (21 confirmed, 2 candidates below threshold), re-profiled on HuGene 1.0 ST; GEMINI placebo (3) has no response label in GEO."),
    "GSE206285": ("UNIFI", "independent cohort", "Ustekinumab and placebo arms; week-0 biopsies analysed."),
    "GSE12251": ("ACT1 (subset)", "not independent: subset of GSE23597", "All 23 arrays are byte-identical to GSE23597 week-0 arrays under different GSM accessions (first reported by Sakaram et al. 2021); its healing label is used as an alternative end point for ACT1."),
    "GSE14580": ("Leuven (subset)", "not independent: subset of GSE16879", "Its 30 GSM records are GSE16879 records (same accessions, byte-identical files; first reported by Sakaram et al. 2021)."),
}
crow = []
for g, (trial, rl, note) in role.items():
    sub = s[s.series == g]
    crow.append(dict(series=g, platform=plat[plat.series == g].platform.iloc[0], arrays_in_series=int(arrays.get(g, 0)),
                     trial=trial, role=rl, week0_arrays_in_atlas=len(sub), primary_patients=int((sub.include_primary == "True").sum()),
                     views=";".join(sorted({v for x in sub.atlas_views for v in x.split(";") if v},
                                           key=lambda x: views.set_index("view_id").order.astype(int)[x])),
                     note=note))
write(pd.DataFrame(crow), "cohorts.tsv")

# ---------------------------------------------------------------- sample scores
sig = pd.read_csv(ROOT / "config" / "signatures.tsv", sep="\t", dtype=str, keep_default_na=False)
frames = []
for name in ["primary", "cd_colon", "cd_ileum", "replicate"]:
    f = tsv(f"data/derived/features_{name}.tsv")
    b = tsv(f"data/derived/baselines_{name}.tsv").drop(columns=["series"])
    m = f.merge(b, on="gsm", how="left")
    missing = [c for c in sig.signature_id if c not in m.columns]
    if missing:
        raise SystemExit(f"signatures missing from {name}: {missing}")
    frames.append(m[["gsm", "series"] + list(sig.signature_id)].assign(score_set=name))
sc = pd.concat(frames)
if sc.gsm.duplicated().any():
    raise SystemExit("a GSM appears in two score sets")
write(sc[["gsm", "series", "score_set"] + list(sig.signature_id)], "sample_scores.tsv")

# ---------------------------------------------------------------- signatures and references
U = set(src("results/stage3/universe.txt").read_text().split())
ng = []
for r in sig.itertuples():
    n = ""
    if r.gene_list_in_study.startswith("config/"):
        genes = set()
        for f in r.gene_list_in_study.split(";"):
            gl = pd.read_csv(src(f), sep="\t", dtype=str)
            if r.signature_id == "GIMATS":  # the score uses the high set only (code/07b_baselines.R)
                gl = gl[gl.set == "high"]
            genes |= set(gl.gene.dropna())
        n = len(genes & U)
    elif r.signature_id == "OSM_expr":
        n = 1
    elif "cytosig" in r.signature_id:
        n = 4809  # genes of the CytoSig signature matrix in the universe (results/stage3/signature_manifest.tsv)
    ng.append(n)
man = tsv("results/stage3/signature_manifest.tsv")
if not (man[man.set == "cytosig"].genes == "4809").all():
    raise SystemExit("CytoSig gene count changed in the study manifest")
sig_out = sig.assign(genes_in_universe=ng)
write(sig_out, "signatures.tsv")
refs = tsv("manuscript/references_verified.tsv")
keys = sorted({k for x in sig.sources for k in x.split(";")})
missing = [k for k in keys if k not in set(refs.key)]
if missing:
    raise SystemExit(f"signature sources not in the study's verified references: {missing}")
r = refs[refs.key.isin(keys)][["key", "pmid", "doi_given", "doi_registry", "status", "source", "first_author", "year", "title", "journal"]]
if (r.status != "PASS").any():
    raise SystemExit("an unverified reference")
write(r, "references.tsv")

# ---------------------------------------------------------------- provenance
rows = []
for rel in sorted(set(READ)):
    h = hashlib.sha256((STUDY / rel).read_bytes()).hexdigest()
    rows.append(dict(input=rel, sha256=h))
write(pd.DataFrame(rows), "provenance/01_data_layer.inputs.tsv")
