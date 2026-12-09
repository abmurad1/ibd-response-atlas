# Verbatim copy of the estimator functions of code/08_inference.R (frozen at freeze-1), so that
# post-freeze sensitivity scripts use exactly the same models. Do not edit; edit nothing here
# without re-checking that it still matches 08_inference.R.
# ---------- estimators ----------
# R names an interaction after the order in which its variables first appear in the formula
# ("T:M" or "M:T"); match terms as unordered sets of components.
find_term <- function(nms, term) {
  key <- function(x) vapply(strsplit(x, ":", fixed = TRUE), function(v) paste(sort(v), collapse = ":"), "")
  k <- which(key(nms) == key(term))
  if (length(k) != 1) stop("term not found: ", term, " in ", paste(nms, collapse = ", "))
  k
}
firth <- function(d, form, term) {
  f <- suppressWarnings(logistf(as.formula(form), data = d, pl = TRUE))
  ci <- suppressWarnings(confint(f))
  k <- find_term(names(coef(f)), term)
  vif <- NA_real_
  X <- model.matrix(as.formula(form), d)[, -1, drop = FALSE]
  if (ncol(X) >= 2) {
    j <- find_term(colnames(X), term)
    r2 <- summary(lm(X[, j] ~ X[, -j, drop = FALSE]))$r.squared
    vif <- 1 / (1 - r2)
  }
  data.table(term = term, n = nrow(d), events = sum(d$response), est = unname(coef(f)[k]),
             se = sqrt(diag(vcov(f)))[k], ci_lo = ci[k, 1], ci_hi = ci[k, 2],
             p = unname(f$prob[k]), vif = vif)
}
ml <- function(d, form, term) {
  f <- suppressWarnings(glm(as.formula(form), data = d, family = binomial))
  s <- summary(f)$coefficients
  k <- find_term(rownames(s), term)
  data.table(term = term, n = nrow(d), events = sum(d$response), est = s[k, 1], se = s[k, 2],
             ci_lo = s[k, 1] - 1.96 * s[k, 2], ci_hi = s[k, 1] + 1.96 * s[k, 2], p = s[k, 4], vif = NA_real_)
}
pool <- function(tab, method = "FE") {
  if (nrow(tab) < 2) return(data.table(pooled_est = tab$est, pooled_se = tab$se, pooled_lo = tab$ci_lo, pooled_hi = tab$ci_hi, pooled_p = tab$p, I2 = NA_real_, k = nrow(tab)))
  m <- if (method == "FE") rma(yi = tab$est, sei = tab$se, method = "FE") else rma(yi = tab$est, sei = tab$se, method = "REML", test = "knha")
  data.table(pooled_est = m$b[1], pooled_se = m$se, pooled_lo = m$ci.lb, pooled_hi = m$ci.ub, pooled_p = m$pval, I2 = m$I2, k = nrow(tab))
}
per_cohort <- function(d, cohorts, arm, form, term, fit = firth) {
  rbindlist(lapply(cohorts, function(co) {
    x <- d[cohort == co & arm_class %in% arm]
    cbind(cohort = co, fit(x, form, term))
  }))
}
or_fmt <- function(e, lo, hi) sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi))

# ---------- confirmatory ----------
run_tests <- function(d, marker, label, fit = firth, h1_cohorts = c("ACT1", "PURSUIT", "Leuven-IFX-2009"),
                      h1_method = "FE", adjust = "infl", h3c_method = "FE") {
  d <- copy(d); d[, M := get(marker)]
  adj <- if (is.null(adjust)) "" else paste0(adjust, " + ")
  adjT <- if (is.null(adjust)) "" else paste0(adjust, " + ", adjust, ":T + ")
  h1 <- per_cohort(d, h1_cohorts, "anti-TNF", paste0("response ~ ", adj, "M"), "M", fit)
  h2 <- per_cohort(d, c("ACT1", "PURSUIT"), c("anti-TNF", "placebo"), paste0("response ~ T + ", adjT, "M + M:T"), "M:T", fit)
  h3a <- per_cohort(d, "UNIFI", c("anti-IL-12/23", "placebo"), paste0("response ~ T + ", adjT, "M + M:T"), "M:T", fit)
  h3b <- per_cohort(d, "GEMINI-VDZ", "anti-integrin", paste0("response ~ ", adj, "M"), "M", fit)
  h3c <- per_cohort(d, c("ACT1", "PURSUIT", "UNIFI"), "placebo", paste0("response ~ ", adj, "M"), "M", fit)
  h3u <- per_cohort(d, "UNIFI", "anti-IL-12/23", paste0("response ~ ", adj, "M"), "M", fit)
  tabs <- list(H1 = h1, H2 = h2, H3a = h3a, H3b = h3b, H3c = h3c, UST_arm = h3u)
  per <- rbindlist(lapply(names(tabs), function(k) cbind(analysis = label, test = k, tabs[[k]])))
  pooled <- rbindlist(lapply(c("H1", "H2", "H3c"), function(k) cbind(analysis = label, test = k,
                       pool(tabs[[k]], if (k == "H1") h1_method else if (k == "H3c") h3c_method else "FE"))))
  list(per = per, pooled = pooled)
}

