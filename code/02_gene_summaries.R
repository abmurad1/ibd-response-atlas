# Atlas step 2: per-cohort week-0 gene summaries (no patient-level expression is written).
#   gene_summaries.tsv.gz       gene x within-arm view x response group: n, mean and SD of the
#                               log2 RMA expression (the study's uniformly reprocessed matrices)
#   gene_standardization.tsv.gz gene x standardization set: n, mean and SD used for the per-SD
#                               scale, and the Pearson correlation with the inflammation score
# Run: Rscript code/02_gene_summaries.R
local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE); source(file.path(dirname(sub("--file=", "", a)), "lib_atlas.R")) })

D <- load_study_data()
U <- universe()
cat("universe:", length(U), "genes\n")

members <- function(v) {
  t <- v$source_test; k <- v$cohort_key
  switch(t,
    H1 = D$prim[cohort == k & arm_class == "anti-TNF"],
    UST_arm = D$prim[cohort == k & arm_class == "anti-IL-12/23"],
    H3b = D$prim[cohort == k & arm_class == "anti-integrin"],
    H3c = D$prim[cohort == k & arm_class == "placebo"],
    CD = D$cd[cohort == k],
    REP = D$rep,
    ALT_H1 = D$alt[cohort == "ACT1" & arm_class == "anti-TNF"],
    ALT_UST_arm = D$alt[cohort == "UNIFI" & arm_class == "anti-IL-12/23"],
    ALT_H3c = D$alt[cohort == "UNIFI" & arm_class == "placebo"],
    NULL)
}

rows <- list()
for (i in seq_len(nrow(views))) {
  v <- views[i]
  if (v$kind != "within_arm") next
  d <- members(v)
  if (is.null(d) || !nrow(d)) stop("no members for view ", v$view_id)
  s <- unique(d$series); if (length(s) != 1) stop("view spans series: ", v$view_id)
  m <- expr_matrix(s, U)[U, d$gsm, drop = FALSE]
  for (g in c(1, 0)) {
    ids <- d[response == g, gsm]
    x <- m[, ids, drop = FALSE]
    mu <- rowMeans(x); sdv <- sqrt(rowSums((x - mu)^2) / (ncol(x) - 1))
    rows[[length(rows) + 1]] <- data.table(gene = U, view_id = v$view_id, group = if (g == 1) "responders" else "non_responders",
                                           n = length(ids), mean_log2 = round(mu, 4), sd_log2 = round(sdv, 4))
  }
}
gs <- rbindlist(rows)
fwrite(gs, file.path(out_dir, "gene_summaries.tsv.gz"), sep = "\t", compress = "gzip")
cat("gene_summaries:", nrow(gs), "rows,", uniqueN(gs$view_id), "views\n")

# standardization reference and correlation with the inflammation score
sets_std <- list(primary = D$prim, cd_colon = D$cd[cohort == "Leuven-CDc"], cd_ileum = D$cd[cohort == "Leuven-CDi"], replicate = D$rep)
rows <- list(); constant <- character(0)
for (nm in names(sets_std)) {
  d <- sets_std[[nm]]
  for (s in unique(d$series)) {
    dd <- d[series == s]
    m <- expr_matrix(s, U)[U, dd$gsm, drop = FALSE]
    mu <- rowMeans(m); sdv <- sqrt(rowSums((m - mu)^2) / (ncol(m) - 1))
    constant <- union(constant, U[!is.finite(sdv) | sdv == 0])
    r <- as.vector(cor(t(m), dd$infl))
    rows[[length(rows) + 1]] <- data.table(gene = U, score_set = nm, series = s, n = nrow(dd),
                                           mean_log2 = round(mu, 4), sd_log2 = round(sdv, 4), r_with_infl = round(r, 3))
  }
}
st <- rbindlist(rows)
if (length(constant)) stop("genes with zero variance in a standardization set: ", paste(head(constant, 20), collapse = ", "))
fwrite(st, file.path(out_dir, "gene_standardization.tsv.gz"), sep = "\t", compress = "gzip")
cat("gene_standardization:", nrow(st), "rows; sets:", paste(unique(paste(st$score_set, st$series)), collapse = ", "), "\n")
write_provenance("02_gene_summaries")
