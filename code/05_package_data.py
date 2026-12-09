"""Atlas step 5: Parquet copies, the data dictionary and the manifest of data/<VERSION>/.

- every TSV (and TSV.gz) of the data layer gets a typed Parquet copy under parquet/ (zstd)
- data_dictionary.tsv documents every column of every file; the script stops if a column is
  undocumented or a documented column is missing, so the dictionary cannot drift from the files
- DATA_DICTIONARY.md is rendered from data_dictionary.tsv
- MANIFEST.tsv lists every file with its size, rows and SHA-256
Run: .venv/bin/python -I code/05_package_data.py
"""
import hashlib
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
D = ROOT / "data" / VER

VIEW = "view_id: an analysis view of views.tsv"
G = {
 "views.tsv": [
  ("view_id", "Identifier of the analysis view (a cohort arm, an interaction, or a pooled estimate)"),
  ("order", "Display order"), ("kind", "within_arm (odds ratio within one arm), interaction (ratio of odds ratios, drug vs placebo), or pooled (fixed-effect pool of the rows named in pooled_into: an odds ratio, or for POOL_antiTNFxPBO a ratio of odds ratios)"),
  ("section", "Display group: anti-TNF, anti-integrin, anti-IL-12/23, placebo, interaction, crohns, same_patients"),
  ("source_test", "The study's test the view reproduces (H1, H2, H3a, H3b, H3c, UST_arm; CD = S6, REP = S7, ALT_* = S5 alternative end points)"),
  ("cohort_key", "Cohort label in the study's analysis-set table"), ("label", "Display label"), ("trial", "Trial or cohort"),
  ("series", "GEO series of the arrays"), ("platform", "GEO platform (GPL570 HG-U133 Plus 2.0; GPL13158 HT HG-U133+ PM; GPL6244 HuGene 1.0 ST)"),
  ("disease", "UC or Crohn's disease site"), ("drug", "Drug of the arm(s)"), ("comparator", "Comparator arm of an interaction view"),
  ("endpoint", "Response end point"), ("label_field", "Where the response label was read: GEO series and characteristics field (or source name)"),
  ("role", "primary, crohns_sensitivity, replicate (same patients on another platform), alternative_endpoint (same patients, another end point)"),
  ("pooled_into", "Pooled view this row enters, if any"), ("note", "Caveats"),
  ("n", "Patients in the view (sum over components for pooled views)"), ("responders", "Patients with response = 1"), ("non_responders", "Patients with response = 0")],
 "cohorts.tsv": [
  ("series", "GEO series"), ("platform", "GEO platform"), ("arrays_in_series", "Arrays (CEL files) in the series"), ("trial", "Trial or cohort"),
  ("role", "Role after the identity audit"), ("week0_arrays_in_atlas", "Week-0 arrays of this series in samples.tsv"),
  ("primary_patients", "Patients of this series in the study's primary analysis set"), ("views", "Views the series' patients enter"), ("note", "Identity findings and exclusions")],
 "samples.tsv": [
  ("gsm", "GEO sample accession of the week-0 array"), ("series", "GEO series"), ("platform", "GEO platform"),
  ("cohort", "Cohort label of the study"), ("patient", "Patient identifier as deposited (title, subject or study individual number)"),
  ("disease", "UC, CDc (Crohn's colitis) or CDi (Crohn's ileitis)"), ("drug", "Drug"), ("dose", "Dose or arm code as deposited"),
  ("arm_class", "anti-TNF, anti-integrin, anti-IL-12/23 or placebo"), ("endpoint", "Primary end point of the cohort"),
  ("response", "1 = responder at the end point, 0 = non-responder; blank = no label"),
  ("label_source", "GEO field the response label was read from"),
  ("label_source_gsm", "GEO record the label was read from (for GSE73661, the patient's first post-baseline biopsy in the same arm; otherwise the week-0 record itself)"),
  ("alt_endpoint", "Alternative end point, if deposited"),
  ("alt_response", "Label at the alternative end point"), ("alt_label_source", "GEO field of the alternative label"),
  ("alt_label_source_gsm", "GEO record of the alternative label (for ACT1, the patient's first GSE12251 record)"),
  ("severity_covariate", "Clinical severity recorded in GEO (total Mayo score, baseline Mayo endoscopic subscore, prior anti-TNF)"),
  ("include_primary", "True if the patient is in the study's primary analysis set"), ("exclusion_reason", "Why a patient is outside the primary set"),
  ("atlas_views", "Views the patient enters (semicolon-separated)"), ("same_patient_as", "Patient of another series called the same person by the person-stable gene panel (all three criteria met); best matches that fail a criterion are in panel_best_match only"),
  ("cel_md5_decompressed", "MD5 of the decompressed CEL file content"), ("byte_identical_to", "Arrays of other series with identical decompressed CEL content (series:GSM)"),
  ("expression_duplicate_of", "Arrays of other series with Pearson r > 0.995 over the uniformly reprocessed profile"),
  ("panel_best_match", "Best-matching GSE16879 patient by the person-stable gene panel (GSE73661 infliximab arm only)"),
  ("panel_r_best", "Pearson r with the best match over the panel genes"), ("panel_r_second", "Pearson r with the second-best match"),
  ("panel_sex_concordant", "Sex-chromosome genes agree"), ("panel_mutual_best", "Each is the other's best match"),
  ("panel_above_threshold", "r above the 99th percentile of different-person r within series"),
  ("panel_called_same_patient", "All three criteria met")],
 "sample_scores.tsv": [("gsm", "GEO sample accession"), ("series", "GEO series"),
  ("score_set", "Standardization set: primary, cd_colon, cd_ileum or replicate (scores are standardized within the set's patients of each series)")],
 "signatures.tsv": [
  ("signature_id", "Identifier (the column name in sample_scores.tsv and the marker in associations_signature.tsv)"), ("label", "Display label"),
  ("family", "inflammation, published_baseline, dictionary_programme or study_marker"), ("sources", "Keys of references.tsv"),
  ("scoring", "How the score is computed (the study's code/07_features.py and code/07b_baselines.R)"),
  ("gene_list_in_study", "Frozen gene list in the study repository (not redistributed here)"),
  ("adjust_modes", "Adjustments computed: infl (inflammation score) and/or none"), ("note", "Notes"),
  ("genes_in_universe", "Genes of the signature in the 17,168-gene universe")],
 "references.tsv": [
  ("key", "Reference key"), ("pmid", "PubMed ID"), ("doi_given", "DOI as cited"), ("doi_registry", "DOI from the registry"),
  ("status", "PASS = verified against PubMed or Crossref by the study"), ("source", "Verification source"), ("first_author", "First author"),
  ("year", "Year"), ("title", "Title"), ("journal", "Journal")],
 "gene_summaries.tsv.gz": [
  ("gene", "HGNC symbol"), ("view_id", VIEW + " (within-arm views only)"), ("group", "responders or non_responders"),
  ("n", "Patients in the group"), ("mean_log2", "Mean of log2 RMA expression"), ("sd_log2", "Standard deviation of log2 RMA expression")],
 "gene_standardization.tsv.gz": [
  ("gene", "HGNC symbol"), ("score_set", "Standardization set"), ("series", "GEO series"), ("n", "Patients"),
  ("mean_log2", "Mean log2 RMA expression over the set's patients (the per-SD scale's centre)"),
  ("sd_log2", "Standard deviation over the set's patients: one unit of the per-SD odds ratios"),
  ("r_with_infl", "Pearson correlation of the gene with the inflammation score in the set")],
 "associations_gene.tsv.gz": [
  ("gene", "HGNC symbol"), ("adjust", "infl = model adjusted for the inflammation score; none = unadjusted"), ("view_id", VIEW),
  ("n", "Patients in the fit"), ("events", "Responders in the fit"),
  ("est", "log odds ratio per SD of the gene (within_arm), log ratio of odds ratios (interaction), or pooled log odds ratio (pooled)"),
  ("se", "Standard error (Wald, from the penalized fit; pooled: inverse-variance)"),
  ("ci_lo", "Lower 95% limit on the log scale (profile penalized likelihood per cohort; Wald for pooled rows)"), ("ci_hi", "Upper 95% limit on the log scale"),
  ("p", "Two-sided p (penalized likelihood-ratio per cohort; Wald for pooled rows); 8 significant digits"),
  ("q_bh", "Benjamini-Hochberg q over the 17,168 genes within the same adjustment and view"),
  ("vif", "Variance inflation factor of the marker term in the model"), ("I2", "Heterogeneity I2 (pooled rows, percent)"), ("k", "Cohorts pooled"),
  ("component_flag", "Pooled rows: worst status of the component cohort fits (2 = a component did not converge, 1 = a component raised warnings, 0 = none)"),
  ("n_complete", "Complete cases used"), ("iter", "logistf iterations (fit/profile)"), ("converged", "All logistf convergence criteria met"),
  ("n_warnings", "Warnings raised by the fit or its profile-likelihood interval; > 0 marks an interval to read with caution")],
 "associations_signature.tsv": [
  ("marker", "signature_id of signatures.tsv"), ("adjust", "infl or none"), ("view_id", VIEW), ("n", "Patients"), ("events", "Responders"),
  ("est", "log odds ratio per SD of the score (as for genes)"), ("se", "Standard error"), ("ci_lo", "Lower 95% limit (log scale)"), ("ci_hi", "Upper 95% limit (log scale)"),
  ("p", "Two-sided p"), ("vif", "Variance inflation factor"), ("n_complete", "Complete cases"), ("iter", "logistf iterations"),
  ("converged", "Convergence"), ("n_warnings", "Warnings"), ("I2", "Heterogeneity I2 (pooled rows)"), ("k", "Cohorts pooled"),
  ("q_bh", "Benjamini-Hochberg q over the signatures within adjustment and view (41 adjusted, since the inflammation score itself is not adjusted for; 42 unadjusted); an atlas family, so it differs from the study's q values (154-test secondary family)"),
  ("component_flag", "Pooled rows: worst status of the component cohort fits (2, 1, 0 as for genes)")],
 "gene_aliases.tsv": [("alias", "Alias or previous symbol, upper case"), ("symbol", "Universe symbol it maps to"),
  ("source", "Mapping source (Bioconductor org.Hs.eg.db, from NCBI Gene)")],
 "identity/array_hash_pairs.tsv": [("gse_a", "Series A"), ("gsm_a", "Array in A"), ("gse_b", "Series B"), ("gsm_b", "Array in B"),
  ("same_gsm_accession", "True when both series list the same GSM record"), ("md5_decompressed_cel", "Shared MD5 of the decompressed CEL content")],
 "identity/expression_pairs.tsv": [("gse_a", "Series A"), ("gsm_a", "Array in A"), ("gse_b", "Series B"), ("gsm_b", "Best-matching array in B"),
  ("pearson_r", "Pearson r over the uniformly reprocessed gene profile (pairs above 0.995)")],
 "identity/expression_route_summary.tsv": [("series_a", "Series A"), ("series_b", "Series B (same platform)"), ("genes", "Genes compared"),
  ("arrays_best_r_above_0_995", "Arrays of A whose best match in B has r > 0.995"), ("arrays_of_series_a", "Arrays of A"),
  ("median_best_r", "Median best-match r"), ("median_second_best_r", "Median second-best r")],
 "identity/person_panel_matches.tsv": [
  ("gsm_73661", "GSE73661 infliximab week-0 array"), ("patient_73661", "GSE73661 study individual number"), ("label_73661", "Healing label in GSE73661"),
  ("best_gsm_16879", "Best-matching GSE16879 UC week-0 array"), ("best_patient_16879", "Its patient"), ("label_16879", "Healing label in GSE16879"),
  ("r_best", "Pearson r over the 33 panel genes"), ("r_second", "Second-best r"), ("sex_concordant", "Sex-chromosome genes agree"),
  ("mutual_top", "Mutual best match"), ("above_diff_person_p99", "r above the different-person 99th percentile (0.673)"),
  ("called_shared", "All three criteria met"), ("labels_agree", "Healing labels agree"),
  ("post_best_16879", "Best GSE16879 match of the patient's post-treatment array"), ("r_post", "Its r"),
  ("same_person_as_week0_match", "Post-treatment array re-matches the same patient"),
  ("best_match_all_ibd", "Best match among all 121 GSE16879 IBD arrays"), ("best_match_all_ibd_disease", "Its disease"),
  ("same_as_uc_only_match", "Same patient as the UC-only search"),
  ("disjoint_panel_best", "Best match with a panel chosen on other donors"), ("disjoint_panel_r", "Its r"),
  ("disjoint_panel_called", "Called with the disjoint panel"), ("disjoint_panel_same_best", "Same best match as the original panel")],
 "identity/person_panel_validation.tsv": [("series", "Series"), ("barcode_genes_from_half_A", "Panel genes selected on half A of the patients"),
  ("half_B_pairs", "Same-person week-0/post pairs in half B"), ("top1_reidentified", "Pairs re-identified as top-1 match"),
  ("same_person_r_median", "Median same-person r"), ("same_person_r_min", "Minimum same-person r"), ("different_person_r_p99", "99th percentile of different-person r")],
 "identity/person_panel_genes.tsv": [("gene", "Panel gene"), ("stability_GSE16879", "Week-0 vs post-treatment correlation across patients in GSE16879"),
  ("stability_GSE73661", "The same in GSE73661"), ("stability_min", "Smaller of the two")],
 "identity/negative_check_vedolizumab_placebo.tsv": [("query_gsm", "GSE73661 vedolizumab or placebo week-0 array"), ("query_patient", "Study individual number"),
  ("query_arm", "Arm code"), ("target_set", "Arrays searched"), ("best_target", "Best-matching array"), ("r_best", "Its r"), ("above_threshold", "r above 0.673")],
 "identity/negative_check_confirmation.tsv": [("query_patient", "Flagged GSE73661 patient"), ("query_arm", "Arm code"), ("target", "Best-matching GSE16879 patient"),
  ("target_disease", "Disease of the target (GEMINI enrolled UC only)"), ("r_week0", "Week-0 r"),
  ("null_best_of_N_p95", "95th percentile of best-of-N r between different GSE16879 patients"), ("post_arrays", "Post-treatment arrays of the query"),
  ("post_best_same_target", "All post-treatment arrays best-match the same target"), ("r_post_max", "Highest post-treatment r")],
 "identity/gse73661_record_audit.tsv": [("gsm", "GSE73661 record"), ("title", "Record title"), ("source_patient", "Patient number in the source name"),
  ("ch_study_individual_number", "Patient number in the characteristics"), ("title_week", "Week in the title"), ("char_week", "Week in the characteristics"),
  ("ch_induction_therapy_maintenance_therapy", "Arm code"), ("ch_mayo_endoscopic_subscore", "Mayo endoscopic subscore"),
  ("patient_mismatch", "Source-name and characteristics patient numbers differ"), ("week_mismatch", "Title and characteristics weeks differ"),
  ("week_unparsed", "Week could not be parsed")],
 "identity/summary.tsv": [("metric", "Identity-audit quantity"), ("value", "Value"), ("source", "Study file it was read or counted from")],
}
sw = pd.read_csv(D / "provenance" / "software.tsv", sep="\t", dtype=str)
import numpy, pyarrow  # noqa: E401
py = {"python-pandas": pd.__version__, "python-numpy": numpy.__version__, "python-pyarrow": pyarrow.__version__}
sw = pd.concat([sw[~sw.component.isin(py)], pd.DataFrame({"component": list(py), "version": list(py.values())})])
sw.to_csv(D / "provenance" / "software.tsv", sep="\t", index=False, lineterminator="\n")
G["provenance/software.tsv"] = [("component", "Software"), ("version", "Version used for this build")]
for prov in sorted((D / "provenance").glob("*.inputs.tsv")):
    G[f"provenance/{prov.name}"] = [("input", "Study file read (path relative to the study repository)"), ("sha256", "SHA-256 of the file when read")]
sig = pd.read_csv(D / "signatures.tsv", sep="\t", dtype=str)
for r in sig.itertuples():
    G["sample_scores.tsv"].append((r.signature_id, f"{r.label}: standardized score (see signatures.tsv)"))

# ---------------------------------------------------------------- check and convert
rows, man = [], []
(D / "parquet").mkdir(exist_ok=True)
files = sorted([p for p in D.rglob("*.tsv*") if "parquet" not in p.parts and p.name not in ("data_dictionary.tsv", "MANIFEST.tsv")])
for p in files:
    rel = str(p.relative_to(D))
    if rel not in G:
        raise SystemExit(f"undocumented file: {rel}")
    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    doc = [c for c, _ in G[rel]]
    if list(df.columns) != doc:
        raise SystemExit(f"{rel}: columns differ from the dictionary\n file: {list(df.columns)}\n  doc: {doc}")
    typed = pd.read_csv(p, sep="\t", low_memory=False)
    for c, desc in G[rel]:
        t = typed[c].dtype
        kind = "integer" if pd.api.types.is_integer_dtype(t) else "number" if pd.api.types.is_float_dtype(t) else \
            "boolean" if pd.api.types.is_bool_dtype(t) else "string"
        rows.append(dict(file=rel, column=c, type=kind, description=desc))
    out = D / "parquet" / (rel.replace("/", "__").replace(".tsv.gz", ".parquet").replace(".tsv", ".parquet"))
    table = pa.Table.from_pandas(typed, preserve_index=False)
    floats = [f.name for f in table.schema if pa.types.is_floating(f.type)]
    pq.write_table(table, out, compression="zstd", compression_level=9, use_byte_stream_split=floats or False)
dd = pd.DataFrame(rows)
dd.to_csv(D / "data_dictionary.tsv", sep="\t", index=False, lineterminator="\n")
md = [f"# Data dictionary, IBD biologic-response atlas {VER}", "",
      "Generated by `code/05_package_data.py` from `data_dictionary.tsv`; every column of every file is listed.",
      "Each TSV has a Parquet twin in `parquet/` (a `/` in a path becomes `__`).", ""]
for f, sub in dd.groupby("file", sort=False):
    md += [f"## `{f}`", "", "| column | type | description |", "|---|---|---|"]
    md += [f"| `{r.column}` | {r.type} | {r.description.replace('|', '/')} |" for r in sub.itertuples()]
    md.append("")
(D / "DATA_DICTIONARY.md").write_text("\n".join(md))
for p in sorted(D.rglob("*")):
    if p.is_file() and p.name != "MANIFEST.tsv":
        b = p.read_bytes()
        nrow = ""
        if p.suffix in (".tsv", ".gz"):
            nrow = len(pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False))
        elif p.suffix == ".parquet":
            nrow = pq.read_metadata(p).num_rows
        man.append(dict(file=str(p.relative_to(D)), bytes=len(b), rows=nrow, sha256=hashlib.sha256(b).hexdigest()))
pd.DataFrame(man).to_csv(D / "MANIFEST.tsv", sep="\t", index=False, lineterminator="\n")
print(f"{len(files)} tables documented ({len(dd)} columns); {len(man)} files in MANIFEST.tsv")
