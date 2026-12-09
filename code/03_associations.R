# Atlas step 3: association of every gene of the 17,168-gene universe and every signature with
# response, per cohort and arm, by the study's frozen estimators (code/vendor/lib_estimators.R,
# a byte-identical copy of the study's code/lib_estimators.R at tag freeze-1 lineage, commit a0798b4).
#
# For each marker M (a gene's within-series z-score, or a signature score) and each adjustment
# (adjust = "infl": the inflammation score; adjust = "none"):
#   run_tests(prim, M, adjust)  -> the study's H1 (anti-TNF arms), H2 (anti-TNF x placebo), H3a
#                                  (ustekinumab x placebo), H3b (vedolizumab), H3c (placebo arms),
#                                  UST_arm, and the fixed-effect pooled H1, H2 and H3c
#   per_cohort(...) with run_tests' own formulas -> Crohn's disease (study S6), the HuGene
#                                  re-profiling of the Leuven patients (S7), and the alternative
#                                  end points (S5: ACT1 healing; UNIFI mucosal healing)
# Every per-cohort fit is run by firth() (the numbers) and by the study's firth_audit() (iterations,
# convergence, warnings); the two estimates must agree to 1e-10 or the run stops.
# Outputs: data/<VER>/associations_gene.tsv.gz (BH q-values over the gene universe within each
#          adjustment x view), data/<VER>/associations_signature.tsv (full precision)
# Run: Rscript code/03_associations.R          (ATLAS_CORES, default 10; ATLAS_GENES=n for a test run)
local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE); source(file.path(dirname(sub("--file=", "", a)), "lib_atlas.R")) })
suppressPackageStartupMessages(library(parallel))

D <- load_study_data()
U <- universe()
n_test <- as.integer(Sys.getenv("ATLAS_GENES", "0"))
if (n_test > 0) U <- U[unique(c(which(U == "OSM"), round(seq(1, length(U), length.out = n_test))))]
cores <- as.integer(Sys.getenv("ATLAS_CORES", "10"))
work <- file.path(atlas_root, "work", VER, if (n_test > 0) paste0("test", n_test) else "full")
dir.create(work, recursive = TRUE, showWarnings = FALSE)

fit_both <- function(d, form, term) {
  a <- firth(d, form, term)
  b <- firth_audit(d, form, term)
  if (abs(a$est - b$est) > 1e-10 || abs(a$ci_lo - b$ci_lo) > 1e-10 || abs(a$ci_hi - b$ci_hi) > 1e-10)
    stop("firth and firth_audit disagree: ", form)
  cbind(a, b[, .(n_complete, iter, converged, n_warnings)])
}

key <- views[, .(source_test, cohort_key, view_id)]
vmap <- function(test, cohort) {
  v <- key[source_test == test & cohort_key == cohort, view_id]
  if (length(v) != 1) stop("no view for ", test, " / ", cohort)
  v
}
# pooled rows inherit the worst status of their component fits: 2 = a component did not converge,
# 1 = a component's fit or interval raised warnings, 0 = none (Codex review, 7 Dec 2026)
comp_views <- views[kind != "pooled" & pooled_into != "", .(view_id, pooled_into)]
add_component_flag <- function(tab, idcol) {
  tab <- copy(tab)[, .row := .I]
  x <- merge(tab[view_id %in% comp_views$view_id, c(idcol, "adjust", "view_id", "converged", "n_warnings"), with = FALSE],
             comp_views, by = "view_id")
  x[, f := fifelse(!as.logical(converged), 2L, fifelse(n_warnings > 0, 1L, 0L))]
  cf <- x[, .(component_flag = max(f)), by = c(idcol, "adjust", "pooled_into")]
  setnames(cf, "pooled_into", "view_id")
  out <- merge(tab, cf, by = c(idcol, "adjust", "view_id"), all.x = TRUE)
  setorder(out, .row)
  out[, .row := NULL][]
}
P <- D$prim[, .(gsm, cohort, arm_class, response, T, infl)]
A <- D$alt[, .(gsm, cohort, arm_class, response, T, infl)]
C <- D$cd[, .(gsm, cohort, arm_class, response, T, infl)]
R <- D$rep[, .(gsm, cohort, arm_class, response, T, infl)]
idxA <- match(A$gsm, P$gsm)

marker_rows <- function(x_prim, x_cd, x_rep, adjust) {
  P[, MK := x_prim]
  r <- run_tests(P, "MK", "atlas", fit = fit_both, adjust = adjust)
  per <- r$per[, view_id := mapply(vmap, test, cohort)]
  pooled <- r$pooled[, .(view_id = c(H1 = "POOL_antiTNF", H2 = "POOL_antiTNFxPBO", H3c = "POOL_PBO")[test],
                         est = pooled_est, se = pooled_se, ci_lo = pooled_lo, ci_hi = pooled_hi, p = pooled_p, I2, k)]
  adjs <- if (is.null(adjust)) "" else paste0(adjust, " + ")
  adjT <- if (is.null(adjust)) "" else paste0(adjust, " + ", adjust, ":T + ")
  f_arm <- paste0("response ~ ", adjs, "M")             # run_tests' H1 / H3b / H3c / UST_arm formula
  f_int <- paste0("response ~ T + ", adjT, "M + M:T")   # run_tests' H2 / H3a formula
  A[, M := x_prim[idxA]]; C[, M := x_cd]; R[, M := x_rep]
  extra <- rbind(
    cbind(per_cohort(C, c("Leuven-CDc", "Leuven-CDi"), "anti-TNF", f_arm, "M", fit_both), view_id = c("LEUVEN_CDc_IFX", "LEUVEN_CDi_IFX")),
    cbind(per_cohort(R, "Leuven-replicate-GeneST", "anti-TNF", f_arm, "M", fit_both), view_id = "LEUVEN_IFX_HuGene"),
    cbind(per_cohort(A, "ACT1", "anti-TNF", f_arm, "M", fit_both), view_id = "ACT1_IFX_heal"),
    cbind(per_cohort(A, "UNIFI", "anti-IL-12/23", f_arm, "M", fit_both), view_id = "UNIFI_UST_heal"),
    cbind(per_cohort(A, "UNIFI", "placebo", f_arm, "M", fit_both), view_id = "UNIFI_PBO_heal"),
    cbind(per_cohort(A, "UNIFI", c("anti-IL-12/23", "placebo"), f_int, "M:T", fit_both), view_id = "UNIFI_USTxPBO_heal"))
  cols <- c("view_id", "n", "events", "est", "se", "ci_lo", "ci_hi", "p", "vif", "n_complete", "iter", "converged", "n_warnings")
  rbind(per[, ..cols], extra[, ..cols], pooled, fill = TRUE)
}

safe_marker <- function(name, x_prim, x_cd, x_rep, modes) {
  rbindlist(lapply(modes, function(m) {
    adj <- if (m == "none") NULL else m
    out <- tryCatch(marker_rows(x_prim, x_cd, x_rep, adj),
                    error = function(e) data.table(view_id = NA_character_, error = conditionMessage(e)))
    cbind(marker = name, adjust = m, out)
  }), fill = TRUE)
}

# ---------------------------------------------------------------- signatures (full precision)
sig <- fread(file.path(atlas_root, "config", "signatures.tsv"))
t0 <- Sys.time()
sres <- rbindlist(lapply(seq_len(nrow(sig)), function(i) {
  s <- sig$signature_id[i]
  safe_marker(s, D$prim[[s]], D$cd[[s]], D$rep[[s]], strsplit(sig$adjust_modes[i], ";")[[1]])
}), fill = TRUE)
if ("error" %in% names(sres) && any(!is.na(sres$error))) { print(sres[!is.na(error)]); stop("signature fits failed") }
sres[, q_bh := p.adjust(p, "BH"), by = .(adjust, view_id)]
sres <- add_component_flag(sres, "marker")
setcolorder(sres, c("marker", "adjust", "view_id"))
if (n_test == 0) fwrite(sres, file.path(out_dir, "associations_signature.tsv"), sep = "\t")
cat("signatures:", nrow(sres), "rows in", format(round(Sys.time() - t0, 1)), "\n")

# ---------------------------------------------------------------- genes
Zp <- gene_z(D$prim, U); Zc <- gene_z(D$cd, U); Zr <- gene_z(D$rep, U)
stopifnot(identical(rownames(Zp), D$prim$gsm), identical(rownames(Zc), D$cd$gsm), identical(rownames(Zr), D$rep$gsm))
if (any(!is.finite(Zp)) || any(!is.finite(Zc)) || any(!is.finite(Zr))) stop("non-finite gene z-scores")
chunks <- split(seq_along(U), ceiling(seq_along(U) / 100))
t0 <- Sys.time()
done <- mclapply(seq_along(chunks), function(ci) {
  f <- file.path(work, sprintf("chunk_%04d.tsv.gz", ci))
  if (file.exists(f)) return(f)
  res <- rbindlist(lapply(chunks[[ci]], function(j)
    safe_marker(U[j], Zp[, j], Zc[, j], Zr[, j], c("infl", "none"))), fill = TRUE)
  tmp <- paste0(f, ".part")
  fwrite(res, tmp, sep = "\t", compress = "gzip")
  file.rename(tmp, f)
  f
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(done, function(x) inherits(x, "try-error") || is.null(x), TRUE)
if (any(bad)) stop(sum(bad), " chunks failed: ", paste(unlist(done[bad]), collapse = " | "))
cat("genes:", length(U), "in", format(round(Sys.time() - t0, 1)), "\n")
g <- rbindlist(lapply(unlist(done), fread), fill = TRUE)
if ("error" %in% names(g) && any(!is.na(g$error))) { print(head(g[!is.na(error)])); stop("gene fits failed: ", g[!is.na(error), uniqueN(marker)], " genes") }
g[, q_bh := p.adjust(p, "BH"), by = .(adjust, view_id)]
setnames(g, "marker", "gene")
g <- add_component_flag(g, "gene")
# fixed-width rounding for the published table (the signature table keeps full precision)
for (cc in c("est", "se", "ci_lo", "ci_hi", "vif", "I2")) if (cc %in% names(g)) g[, (cc) := signif(get(cc), 6)]
for (cc in c("p", "q_bh")) g[, (cc) := signif(get(cc), 8)]  # 8 digits: no value rounds onto 0.05 before counting
if ("error" %in% names(g)) g[, error := NULL]
cols <- c("gene", "adjust", "view_id", "n", "events", "est", "se", "ci_lo", "ci_hi", "p", "q_bh", "vif", "I2", "k",
          "component_flag", "n_complete", "iter", "converged", "n_warnings")
setcolorder(g, cols)
fn <- if (n_test > 0) file.path(work, "associations_gene.tsv.gz") else file.path(out_dir, "associations_gene.tsv.gz")
fwrite(g, fn, sep = "\t", compress = "gzip")
cat("wrote", fn, nrow(g), "rows\n")
cat("non-converged fits:", g[converged == FALSE, .N], "| fits with warnings:", g[n_warnings > 0, .N], "\n")
cat("R", R.version.string, "| logistf", as.character(packageVersion("logistf")), "| metafor", as.character(packageVersion("metafor")),
    "| data.table", as.character(packageVersion("data.table")), "\n")
if (n_test == 0) write_provenance("03_associations")
