# Atlas step 10b: label-permutation calibration of the gene-level results.
# Response is permuted within cohort x arm (arm sizes and responder counts kept; every association
# with expression and with the inflammation score destroyed), then every gene is refitted with the
# study's frozen run_tests() and firth() (code/vendor/lib_estimators.R), adjusted and unadjusted,
# for the primary views (H1, H2, H3a, H3b, H3c, UST_arm and the three pooled estimates).
# Per permutation, view and adjustment: genes with p < 0.05, with BH q < 0.05 and q < 0.10, and the
# genomic-control lambda (median 1-df chi-square / 0.4549), to compare with results/resource/fdr_summary.tsv.
# Output: results/resource/permutation_null.tsv (per-gene permuted results stay in work/, not published)
# Run: Rscript code/10b_permutation_null.R   (ATLAS_CORES default 10; ATLAS_PERM_SEEDS default: five seeds, 20261207-20261211)
local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE); source(file.path(dirname(sub("--file=", "", a)), "lib_atlas.R")) })
suppressPackageStartupMessages(library(parallel))
D <- load_study_data()
U <- universe()
cores <- as.integer(Sys.getenv("ATLAS_CORES", "10"))
seeds <- as.integer(strsplit(Sys.getenv("ATLAS_PERM_SEEDS", "20261207,20261208,20261209,20261210,20261211"), ",")[[1]])
Zp <- gene_z(D$prim, U)
stopifnot(identical(rownames(Zp), D$prim$gsm))
key <- views[, .(source_test, cohort_key, view_id)]
vmap <- function(test, cohort) key[source_test == test & cohort_key == cohort, view_id]
P0 <- D$prim[, .(gsm, cohort, arm_class, response, T, infl)]
work <- file.path(atlas_root, "work", VER, "permutation"); dir.create(work, recursive = TRUE, showWarnings = FALSE)
lam <- function(p) { p <- p[!is.na(p)]; median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
summ <- list()
for (sd in seeds) {
  f <- file.path(work, sprintf("perm_%d.tsv.gz", sd))
  if (!file.exists(f)) {
    set.seed(sd)
    P <- copy(P0)
    P[, response := if (.N > 1) sample(response) else response, by = .(cohort, arm_class)]
    stopifnot(identical(P[, sum(response), by = .(cohort, arm_class)], P0[, sum(response), by = .(cohort, arm_class)]))
    chunks <- split(seq_along(U), ceiling(seq_along(U) / 100))
    t0 <- Sys.time()
    res <- mclapply(chunks, function(idx) rbindlist(lapply(idx, function(j) {
      P[, MK := Zp[, j]]
      rbindlist(lapply(c("infl", "none"), function(m) {
        r <- run_tests(P, "MK", "perm", adjust = if (m == "none") NULL else m)
        per <- r$per[, .(view_id = mapply(vmap, test, cohort), est, p)]
        pooled <- r$pooled[, .(view_id = c(H1 = "POOL_antiTNF", H2 = "POOL_antiTNFxPBO", H3c = "POOL_PBO")[test], est = pooled_est, p = pooled_p)]
        cbind(gene = U[j], adjust = m, rbind(per, pooled))
      }))
    })), mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(res, function(x) inherits(x, "try-error"), TRUE)
    if (any(bad)) stop("permutation chunks failed: ", paste(unlist(res[bad]), collapse = " | "))
    fwrite(rbindlist(res), f, sep = "\t", compress = "gzip")
    cat("seed", sd, ":", length(U), "genes in", format(round(Sys.time() - t0, 1)), "\n")
  }
  x <- fread(f)
  x[, q := p.adjust(p, "BH"), by = .(adjust, view_id)]
  summ[[length(summ) + 1]] <- x[, .(seed = sd, genes = sum(!is.na(p)), p05 = sum(p < 0.05, na.rm = TRUE), q05 = sum(q < 0.05, na.rm = TRUE),
                                    q10 = sum(q < 0.10, na.rm = TRUE), lambda_gc = round(lam(p), 3)), by = .(adjust, view_id)]
}
out <- rbindlist(summ)
fwrite(out, file.path(atlas_root, "results", "resource", "permutation_null.tsv"), sep = "\t")
print(out)
write_provenance("10b_permutation_null")
