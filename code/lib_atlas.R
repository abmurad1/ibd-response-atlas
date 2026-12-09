# Shared helpers for the atlas R scripts: paths, the study's data assembly, gene z-scores.
# The data assembly (read_feats, assemble) and the z-score rule are copied from the study's
# code/08_inference.R and code/07b_baselines.R (commit a0798b4) so that a gene enters the frozen
# models exactly as the study's single-gene marker OSM_expr did.
suppressPackageStartupMessages({ library(data.table); library(logistf); library(metafor) })

atlas_root <- local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) normalizePath(file.path(dirname(sub("--file=", "", a)), "..")) else getwd() })
study_root <- Sys.getenv("STUDY_DIR", path.expand("~/claude-projects/ibd-biologic-response"))
VER <- trimws(readLines(file.path(atlas_root, "config", "VERSION")))
out_dir <- file.path(atlas_root, "data", VER)
dir.create(file.path(out_dir, "provenance"), recursive = TRUE, showWarnings = FALSE)
source(file.path(atlas_root, "code", "vendor", "lib_estimators.R"))
source(file.path(atlas_root, "code", "vendor", "firth_audit.R"))

inputs_read <- character(0)
study_file <- function(...) {
  p <- file.path(study_root, ...)
  if (!file.exists(p)) stop("missing study input: ", p)
  inputs_read <<- unique(c(inputs_read, file.path(...)))
  p
}
write_provenance <- function(script) {
  h <- vapply(inputs_read, function(f) {
    out <- system2("shasum", c("-a", "256", shQuote(file.path(study_root, f))), stdout = TRUE)
    strsplit(out, " ")[[1]][1]
  }, "")
  fwrite(data.table(input = inputs_read, sha256 = h), file.path(out_dir, "provenance", paste0(script, ".inputs.tsv")), sep = "\t")
}

# ---------- the study's data assembly (code/08_inference.R) ----------
sets <- fread(study_file("results", "stage1", "analysis_sets.tsv"))
read_feats <- function(name) {
  f <- fread(study_file("data", "derived", paste0("features_", name, ".tsv")))
  b <- file.path(study_root, "data", "derived", paste0("baselines_", name, ".tsv"))
  if (file.exists(b)) { study_file("data", "derived", paste0("baselines_", name, ".tsv")); f <- merge(f, fread(b)[, !"series"], by = "gsm", all.x = TRUE) }
  f
}
assemble <- function(name, sel) {
  f <- read_feats(name)
  d <- merge(sets[sel], f, by = "gsm")
  d[, T := as.integer(arm_class != "placebo")]
  d
}
load_study_data <- function() {
  prim <- assemble("primary", sets$include_primary)
  prim[, infl := infl]
  cdc <- assemble("cd_colon", sets$series == "GSE16879" & sets$disease == "CDc"); cdc[, cohort := "Leuven-CDc"]
  cdi <- assemble("cd_ileum", sets$series == "GSE16879" & sets$disease == "CDi"); cdi[, cohort := "Leuven-CDi"]
  cd <- rbind(cdc, cdi, fill = TRUE)
  rep <- assemble("replicate", sets$series == "GSE73661" & sets$arm_class == "anti-TNF")
  rep[, cohort := "Leuven-replicate-GeneST"]
  prim[, series := series.x]; cd[, series := series.x]; rep[, series := series.x]
  # alternative end points, as the study's S5
  alt <- copy(prim)
  alt[cohort == "ACT1" & arm_class == "anti-TNF", response := alt_response]
  alt[cohort == "UNIFI", response := alt_response]
  alt <- alt[!is.na(response)]
  # ACT1 placebo patients keep the clinical-response label in `alt`; no atlas view reads them.
  list(prim = prim, cd = cd, rep = rep, alt = alt)
}

# ---------- gene z-scores (code/07b_baselines.R: z over the set's patients of each series) ----------
universe <- function() readLines(study_file("results", "stage3", "universe.txt"))
std <- function(v) (v - mean(v)) / sd(v)
expr_cache <- new.env()
expr_matrix <- function(series, U) {
  if (is.null(expr_cache[[series]])) {
    x <- fread(study_file("data", "expr", paste0(series, "_gene.tsv.gz")))
    x <- x[gene %in% U]
    m <- as.matrix(x[, -1]); rownames(m) <- x$gene
    expr_cache[[series]] <- m
  }
  expr_cache[[series]]
}
# patients x genes matrix of standardized expression, rows aligned to d$gsm. One standardization set
# per series AND cohort label: in the primary set each series is one cohort, but the Crohn's set holds
# two tissues of GSE16879 (Leuven-CDc, Leuven-CDi) that the study standardizes separately
# (code/07b_baselines.R fsets cd_colon and cd_ileum). Grouping by series alone pooled the two tissues
# (fixed 7 Dec 2026 after the Codex review).
gene_z <- function(d, U) {
  Z <- matrix(NA_real_, nrow(d), length(U), dimnames = list(d$gsm, U))
  for (grp in unique(paste(d$series, d$cohort, sep = "|"))) {
    s <- strsplit(grp, "|", fixed = TRUE)[[1]][1]
    ids <- d[paste(series, cohort, sep = "|") == grp, gsm]
    m <- expr_matrix(s, U)[, ids, drop = FALSE]
    z <- (m - rowMeans(m)) / apply(m, 1, sd); z[is.na(z)] <- 0
    z <- (z - rowMeans(z)) / apply(z, 1, sd)  # the study applies std() to each score again
    Z[ids, ] <- t(z[U, ids, drop = FALSE])
  }
  Z
}

views <- fread(file.path(atlas_root, "config", "views.tsv"))
