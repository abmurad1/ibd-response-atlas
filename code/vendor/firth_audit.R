# Verbatim copy of firth_audit() from the study's code/08d_fit_audit.R (lines 19-34; study commit
# a0798b4, file SHA-256 bc6dd43af869fd284bef57eb1f9ac695e28bfa0f40a9548ea530330eaa54cd3a). It refits
# the frozen Firth model with the same formula and records iterations, convergence and warnings.
# Its estimates equal firth() of lib_estimators.R (asserted for every fit in code/03_associations.R).
# Do not edit: code/00_check_vendor.R compares this function with the study's file.

firth_audit <- function(d, form, term) {
  w <- character(0)
  keep <- function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") }
  fit <- withCallingHandlers(logistf(as.formula(form), data = d, pl = TRUE), warning = keep)
  ci <- withCallingHandlers(confint(fit), warning = keep)
  k <- find_term(names(coef(fit)), term)
  mf <- model.frame(as.formula(form), d)
  data.table(term = term, n = nrow(d), n_complete = nrow(mf), events = sum(d$response),
             est = unname(coef(fit)[k]), se = sqrt(diag(vcov(fit)))[k], ci_lo = ci[k, 1], ci_hi = ci[k, 2],
             p = unname(fit$prob[k]), iter = paste(fit$iter, collapse = "/"),
             maxit = fit$control$maxit, conv_loglik = fit$conv[1], conv_score = fit$conv[2], conv_beta = fit$conv[3],
             converged = all(fit$iter < fit$control$maxit) && fit$conv[1] <= fit$control$lconv &&
               fit$conv[2] <= fit$control$gconv && fit$conv[3] <= fit$control$xconv,
             n_warnings = length(w),
             warnings = paste(unique(w), collapse = " | "))
}
