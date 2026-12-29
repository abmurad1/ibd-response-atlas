# Resource analyses (from the data layer only)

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
- `unifi_subset.tsv`: week-8 remission and mucosal healing in UNIFI, as posted for the trial (NCT02407236) and as
  deposited in GSE206285 (`code/11_unifi_subset.py`). `unifi_note.tsv`: the note the site and the README show about it.
