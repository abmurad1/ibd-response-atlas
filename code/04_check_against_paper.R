# Atlas step 4: do the atlas numbers equal the paper's? Compares the atlas association tables with
# the study's frozen result tables (results/stage4: tests_per_cohort.tsv, tests_pooled.tsv,
# published_markers.tsv, fit_audit.tsv) and checks that the vendored estimators are the study's.
#   signature-level rows (full precision): |difference| <= 1e-9
#   gene-level rows (published at 6 significant digits; p at 4): relative difference <= 1e-5
#     (estimates) or 5e-4 (p values)
# Output: checks/check_against_paper.tsv (every comparison), checks/check_against_paper.txt (summary)
# Run: Rscript code/04_check_against_paper.R   (exits non-zero if any comparison fails)
local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE); source(file.path(dirname(sub("--file=", "", a)), "lib_atlas.R")) })
chk_dir <- file.path(atlas_root, "checks"); dir.create(chk_dir, showWarnings = FALSE)
log <- character(0); say <- function(...) { m <- paste0(...); log <<- c(log, m); cat(m, "\n") }

# ---------- 1. vendored code is the study's code ----------
h <- function(f) strsplit(system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE), " ")[[1]][1]
lib_same <- h(file.path(atlas_root, "code", "vendor", "lib_estimators.R")) == h(study_file("code", "lib_estimators.R"))
fun_of <- function(file, name) {
  ex <- parse(file, keep.source = FALSE)
  for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name))) return(deparse(e[[3]]))
  stop(name, " not found in ", file)
}
fa_same <- identical(fun_of(file.path(atlas_root, "code", "vendor", "firth_audit.R"), "firth_audit"),
                     fun_of(study_file("code", "08d_fit_audit.R"), "firth_audit"))
lib_vs_inference <- all(vapply(c("find_term", "firth", "ml", "pool", "per_cohort", "run_tests"), function(f)
  identical(fun_of(file.path(atlas_root, "code", "vendor", "lib_estimators.R"), f), fun_of(study_file("code", "08_inference.R"), f)), TRUE))
say("vendored lib_estimators.R byte-identical to the study's: ", lib_same)
say("vendored firth_audit() identical to the study's 08d_fit_audit.R: ", fa_same)
say("lib_estimators.R functions identical to the frozen code/08_inference.R: ", lib_vs_inference)

# ---------- 2. atlas tables ----------
sa <- fread(file.path(out_dir, "associations_signature.tsv"))
ga <- fread(file.path(out_dir, "associations_gene.tsv.gz"))
vw <- fread(file.path(out_dir, "views.tsv"))
per_map <- data.table(test = c("H1", "H1", "H1", "H2", "H2", "H3a", "H3b", "H3c", "H3c", "H3c", "UST_arm"),
                      cohort = c("ACT1", "PURSUIT", "Leuven-IFX-2009", "ACT1", "PURSUIT", "UNIFI", "GEMINI-VDZ", "ACT1", "PURSUIT", "UNIFI", "UNIFI"),
                      view_id = c("ACT1_IFX", "PURSUIT_GLM", "LEUVEN_IFX", "ACT1_IFXxPBO", "PURSUIT_GLMxPBO", "UNIFI_USTxPBO", "GEMINI_VDZ",
                                  "ACT1_PBO", "PURSUIT_PBO", "UNIFI_PBO", "UNIFI_UST"))
pool_map <- data.table(test = c("H1", "H2", "H3c"), view_id = c("POOL_antiTNF", "POOL_antiTNFxPBO", "POOL_PBO"))
tpc <- fread(study_file("results", "stage4", "tests_per_cohort.tsv"))
tpo <- fread(study_file("results", "stage4", "tests_pooled.tsv"))
pm <- fread(study_file("results", "stage4", "published_markers.tsv"))

cmp <- list()
compare <- function(paper, atlas, fields, label, tol, rel = FALSE) {
  x <- merge(paper, atlas, by = "view_id", suffixes = c(".paper", ".atlas"))
  if (nrow(x) != nrow(paper)) stop("unmatched rows for ", label, ": ", nrow(paper), " paper vs ", nrow(x), " matched")
  for (f in fields) {
    a <- x[[paste0(f, ".atlas")]]; p <- x[[paste0(f, ".paper")]]
    d <- abs(a - p); lim <- if (rel) tol * pmax(1, abs(p)) else rep(tol, length(p))
    if (f == "p" && rel) lim <- 5e-4 * pmax(abs(p), 1e-12) + 1e-12
    cmp[[length(cmp) + 1]] <<- data.table(comparison = label, view_id = x$view_id, field = f, paper = p, atlas = a,
                                          abs_diff = d, pass = (is.na(a) & is.na(p)) | (!is.na(d) & d <= lim))
  }
}
per_fields <- c("n", "events", "est", "se", "ci_lo", "ci_hi", "p", "vif")
pool_fields <- c("est", "se", "ci_lo", "ci_hi", "p", "I2", "k")
pooled_cols <- function(d) d[, .(view_id, est = pooled_est, se = pooled_se, ci_lo = pooled_lo, ci_hi = pooled_hi, p = pooled_p, I2, k)]

# primary marker and S1-S4: the same models with another marker
for (pair in list(c("primary", "D_TNF"), c("S1_marginal", "D_TNF_marginal"), c("S2_epi_TA", "D_TNF_epi_TA"),
                  c("S3_epi_colonocyte", "D_TNF_epi_colonocyte"), c("S4_conditional_TNF", "mlm_cytosig_TNFA"))) {
  pp <- merge(tpc[analysis == pair[1]], per_map, by = c("test", "cohort"))
  compare(pp[, c("view_id", per_fields), with = FALSE], sa[marker == pair[2] & adjust == "infl"], per_fields, paste(pair[1], "per cohort"), 1e-9)
  po <- merge(tpo[analysis == pair[1]], pool_map, by = "test")
  compare(pooled_cols(po), sa[marker == pair[2] & adjust == "infl"], pool_fields, paste(pair[1], "pooled"), 1e-9)
}
# S5 alternative end points (H1 ACT1 healing; H3a UNIFI mucosal healing), S6 Crohn's, S7 re-profiling
s5 <- tpc[analysis == "S5_alt_endpoints" & ((test == "H1" & cohort == "ACT1") | (test == "H3a" & cohort == "UNIFI"))]
s5[, view_id := fifelse(test == "H1", "ACT1_IFX_heal", "UNIFI_USTxPBO_heal")]
compare(s5[, c("view_id", per_fields), with = FALSE], sa[marker == "D_TNF" & adjust == "infl"], per_fields, "S5 alternative end points", 1e-9)
s6 <- tpc[analysis == "S6_plus_CD" & test == "H1" & cohort %in% c("Leuven-CDc", "Leuven-CDi")]
s6[, view_id := fifelse(cohort == "Leuven-CDc", "LEUVEN_CDc_IFX", "LEUVEN_CDi_IFX")]
compare(s6[, c("view_id", per_fields), with = FALSE], sa[marker == "D_TNF" & adjust == "infl"], per_fields, "S6 Crohn's disease", 1e-9)
s7 <- tpc[analysis == "S7_replicate" & test == "H1" & cohort == "Leuven-replicate-GeneST"][, view_id := "LEUVEN_IFX_HuGene"]
compare(s7[, c("view_id", per_fields), with = FALSE], sa[marker == "D_TNF" & adjust == "infl"], per_fields, "S7 HuGene re-profiling", 1e-9)

# published markers (secondary family): infl unadjusted, every other marker adjusted for infl
for (an in unique(pm$analysis)) {
  m <- sub("^marker_", "", an); mode <- if (m == "infl") "none" else "infl"
  pp <- merge(pm[analysis == an & cohort != "pooled"], per_map, by = c("test", "cohort"))
  compare(pp[, c("view_id", per_fields), with = FALSE], sa[marker == m & adjust == mode], per_fields, paste(an, "per cohort"), 1e-9)
  po <- merge(pm[analysis == an & cohort == "pooled"], pool_map, by = "test")
  compare(pooled_cols(po), sa[marker == m & adjust == mode], pool_fields, paste(an, "pooled"), 1e-9)
}
# gene OSM (published rounding) against the paper's single-gene marker OSM_expr
pp <- merge(pm[analysis == "marker_OSM_expr" & cohort != "pooled"], per_map, by = c("test", "cohort"))
compare(pp[, c("view_id", per_fields), with = FALSE], ga[gene == "OSM" & adjust == "infl"], per_fields, "gene OSM vs marker_OSM_expr, per cohort", 1e-5, rel = TRUE)
po <- merge(pm[analysis == "marker_OSM_expr" & cohort == "pooled"], pool_map, by = "test")
compare(pooled_cols(po), ga[gene == "OSM" & adjust == "infl"], pool_fields, "gene OSM vs marker_OSM_expr, pooled", 1e-5, rel = TRUE)

# atlas-internal: the gene OSM equals the signature OSM_expr (the study's single-gene marker) in EVERY
# view and adjustment, Crohn's, re-profiled and alternative-end-point views included (added 7 Dec 2026)
for (m in c("infl", "none")) {
  gs <- ga[gene == "OSM" & adjust == m, .(view_id, n, events, est, se, ci_lo, ci_hi, p)]
  ss <- sa[marker == "OSM_expr" & adjust == m, .(view_id, n, events, est, se, ci_lo, ci_hi, p)]
  compare(ss, gs, c("n", "events", "est", "se", "ci_lo", "ci_hi", "p"), paste0("gene OSM vs signature OSM_expr, all views (", m, ")"), 1e-5, rel = TRUE)
}
# fit audit: iterations and convergence of the primary per-cohort fits equal the study's audit
fa <- fread(study_file("results", "stage4", "fit_audit.tsv"))[analysis == "primary"]
fa <- merge(fa, per_map, by = c("test", "cohort"))
x <- merge(fa[, .(view_id, iter_paper = iter, conv_paper = converged)], sa[marker == "D_TNF" & adjust == "infl", .(view_id, iter, converged)], by = "view_id")
cmp[[length(cmp) + 1]] <- data.table(comparison = "fit audit, primary", view_id = x$view_id, field = "iter/converged",
                                     paper = NA_real_, atlas = NA_real_, abs_diff = NA_real_,
                                     pass = x$iter_paper == x$iter & x$conv_paper == x$converged)
# view sizes: every marker's n and events equal views.tsv
nv <- unique(sa[!is.na(n), .(view_id, n, events)])
x <- merge(nv, vw[, .(view_id, n_v = n, events_v = responders)], by = "view_id")
cmp[[length(cmp) + 1]] <- data.table(comparison = "view sizes (all signatures)", view_id = x$view_id, field = "n/events",
                                     paper = NA_real_, atlas = NA_real_, abs_diff = NA_real_,
                                     pass = x$n == x$n_v & x$events == x$events_v & !duplicated(x$view_id) & nrow(nv) == uniqueN(nv$view_id))
ng <- unique(ga[!is.na(n), .(view_id, n, events)])
cmp[[length(cmp) + 1]] <- data.table(comparison = "view sizes (all genes)", view_id = "all", field = "n/events",
                                     paper = NA_real_, atlas = NA_real_, abs_diff = NA_real_,
                                     pass = nrow(ng) == uniqueN(ng$view_id) && all(merge(ng, vw, by = "view_id")[, n.x == n.y & events == responders]))
res <- rbindlist(cmp)
fwrite(res, file.path(chk_dir, "check_against_paper.tsv"), sep = "\t")
say("comparisons: ", nrow(res), " | failed: ", sum(!res$pass))
say("by comparison:")
s <- res[, .(checks = .N, failed = sum(!pass), max_abs_diff = suppressWarnings(max(abs_diff, na.rm = TRUE))), by = comparison]
for (i in seq_len(nrow(s))) say(sprintf("  %-55s %4d checks, %d failed, max |diff| %s", s$comparison[i], s$checks[i], s$failed[i],
                                        if (is.finite(s$max_abs_diff[i])) format(signif(s$max_abs_diff[i], 2)) else "-"))
# a handful of headline numbers, as the paper prints them
or <- function(e, l, u) sprintf("%.2f (%.2f-%.2f)", exp(e), exp(l), exp(u))
hd <- sa[marker == "D_TNF" & adjust == "infl" & view_id %in% c("POOL_antiTNF", "POOL_antiTNFxPBO", "UNIFI_USTxPBO", "GEMINI_VDZ", "POOL_PBO")]
say("headline numbers (atlas; the paper prints H1 1.20 (0.79-1.82), H2 0.95 (0.43-2.13), H3a 1.11 (0.58-2.04), H3b 0.82 (0.36-1.80), H3c 0.93 (0.61-1.41)):")
for (i in seq_len(nrow(hd))) say(sprintf("  D_TNF %-18s %s", hd$view_id[i], or(hd$est[i], hd$ci_lo[i], hd$ci_hi[i])))
writeLines(log, file.path(chk_dir, "check_against_paper.txt"))
sw <- data.table(component = c("R", "logistf", "metafor", "data.table", "AnnotationDbi", "org.Hs.eg.db"),
                 version = c(paste(R.version$major, R.version$minor, sep = "."), vapply(c("logistf", "metafor", "data.table", "AnnotationDbi", "org.Hs.eg.db"),
                                                                              function(x) as.character(packageVersion(x)), "")))
fwrite(sw, file.path(out_dir, "provenance", "software.tsv"), sep = "\t")
write_provenance("04_check_against_paper")
if (!lib_same || !fa_same || !lib_vs_inference || any(!res$pass)) quit(status = 1)
