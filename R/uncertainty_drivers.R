.rss <- function(X, u) sum(stats::lm.fit(X, u)$residuals^2)

# Precompute QR decompositions of the full design and of each leave-one-term-out
# (reduced) design, plus the reduced-model fitted values and residuals that the
# Freedman-Lane permutation needs.
.fl_setup <- function(X, u, assign) {
  terms <- sort(unique(assign[assign > 0]))
  qr_full <- qr(X)
  red <- lapply(terms, function(t) {
    q <- qr(X[, assign != t, drop = FALSE])
    r <- qr.resid(q, u)
    list(qr = q, resid = r, fitted = u - r)
  })
  list(terms = terms, qr_full = qr_full, red = red)
}

# Partial R^2 of one term for response `ystar`: relative drop in residual sum
# of squares when the term is added to the reduced model.
.partial_r2_one <- function(qr_full, qr_red, ystar) {
  rr <- sum(qr.resid(qr_red, ystar)^2)
  if (rr <= 0) return(0)
  (rr - sum(qr.resid(qr_full, ystar)^2)) / rr
}

# Observed partial R^2 for every term.
.partial_r2 <- function(setup, u) {
  vapply(seq_along(setup$terms), function(i)
    .partial_r2_one(setup$qr_full, setup$red[[i]]$qr, u), numeric(1))
}

# Freedman-Lane permutation null: for each term, keep the reduced-model fit
# (the effect of all *other* covariates) and permute only the reduced-model
# residuals. This tests each covariate conditionally on the others, unlike
# permuting the response outright, which tests the global null and can flag a
# covariate that is merely correlated with a real driver.
.partial_r2_perm <- function(setup, n_perm) {
  nt <- length(setup$terms)
  out <- matrix(NA_real_, nt, n_perm)
  for (i in seq_len(nt)) {
    r <- setup$red[[i]]
    for (b in seq_len(n_perm)) {
      ystar <- r$fitted + sample(r$resid)
      out[i, b] <- .partial_r2_one(setup$qr_full, r$qr, ystar)
    }
  }
  out
}

#' Which covariates explain prediction uncertainty?
#'
#' Fits a joint linear model of (log) uncertainty on covariates and reports
#' the partial R^2 of each covariate with a permutation p-value and BH FDR.
#' Permutation p-values use the Freedman-Lane procedure, so each covariate is
#' tested conditionally on all the others (correlated covariates do not
#' inherit each other's significance). Optionally removes the dependence of
#' uncertainty on the predicted value first, since uncertainty is often
#' mechanically tied to how extreme a prediction is.
#'
#' @param unc An `unc_scores` object.
#' @param covariates Data frame of covariates, rownames = sample IDs.
#' @param adjust_for `"prediction"` residualizes on a spline of the mean
#'   OOB prediction; `"none"` skips this.
#' @param log_transform Model log(uncertainty) (recommended; positive, skewed).
#' @param n_perm Number of permutations per covariate. The smallest attainable
#'   p-value is `1 / (n_perm + 1)`.
#' @param seed Optional seed.
#' @return An object of class `unc_drivers`.
#' @export
uncertainty_drivers <- function(unc, covariates,
                                adjust_for = c("prediction", "none"),
                                log_transform = TRUE, n_perm = 500,
                                seed = NULL) {
  adjust_for <- match.arg(adjust_for)
  if (!is.null(seed)) set.seed(seed)
  d <- unc$scores
  common <- intersect(rownames(d), rownames(covariates))
  if (length(common) < 20) stop("Fewer than 20 samples overlap with covariates.")
  d <- d[common, , drop = FALSE]
  cov <- as.data.frame(covariates[common, , drop = FALSE])
  ok <- stats::complete.cases(cbind(d[, c("uncertainty", "pred_mean")], cov)) &
    d$uncertainty > 0
  d <- d[ok, , drop = FALSE]; cov <- cov[ok, , drop = FALSE]
  if (ncol(cov) == 0) stop("No covariates supplied.")

  u <- if (log_transform) log(d$uncertainty) else d$uncertainty
  if (adjust_for == "prediction")
    u <- stats::residuals(stats::lm(u ~ splines::ns(d$pred_mean, df = 3)))

  # scale numerics so partial R2 / coefficients are comparable
  for (nm in names(cov)) if (is.numeric(cov[[nm]])) cov[[nm]] <- as.numeric(scale(cov[[nm]]))
  mm <- stats::model.matrix(~ ., data = cov)
  assign <- attr(mm, "assign")
  labs <- colnames(cov)[sort(unique(assign[assign > 0]))]

  setup <- .fl_setup(mm, u, assign)
  obs <- .partial_r2(setup, u)
  perm <- .partial_r2_perm(setup, n_perm)
  p <- (1 + rowSums(perm >= obs)) / (1 + n_perm)

  rho <- vapply(labs, function(v) {
    if (is.numeric(cov[[v]])) suppressWarnings(stats::cor(cov[[v]], u, method = "spearman")) else NA_real_
  }, numeric(1))

  tab <- data.frame(covariate = labs, partial_r2 = obs, spearman_rho = rho,
                    p_perm = p, fdr = stats::p.adjust(p, "BH"),
                    row.names = NULL)
  tab <- tab[order(-tab$partial_r2), ]
  full_r2 <- 1 - .rss(mm, u) / sum((u - mean(u))^2)

  structure(list(table = tab, model_r2 = full_r2, n = length(u),
                 adjust_for = adjust_for, metric = unc$metric),
            class = "unc_drivers")
}

#' @export
print.unc_drivers <- function(x, ...) {
  cat("<unc_drivers> n =", x$n, "| metric =", x$metric,
      "| adjusted for:", x$adjust_for, "\n")
  cat(sprintf("Joint model R^2 = %.3f\n\n", x$model_r2))
  print(utils::head(x$table, 10), row.names = FALSE, digits = 3)
  invisible(x)
}

#' @export
summary.unc_drivers <- function(object, fdr = 0.05, ...) {
  sig <- object$table[object$table$fdr <= fdr, ]
  cat(nrow(sig), "covariate(s) significant at FDR <=", fdr, "\n")
  print(sig, row.names = FALSE, digits = 3)
  invisible(sig)
}

#' @export
plot.unc_drivers <- function(x, fdr = 0.05, top = 15, ...) {
  t <- utils::head(x$table, top)
  t <- t[nrow(t):1, ]
  op <- graphics::par(mar = c(4, 10, 2, 1)); on.exit(graphics::par(op))
  graphics::barplot(t$partial_r2, names.arg = t$covariate, horiz = TRUE,
                    las = 1, col = ifelse(t$fdr <= fdr, "#c0392b", "grey70"),
                    xlab = "Partial R^2 (red = FDR significant)",
                    main = "Drivers of prediction uncertainty", ...)
  invisible(x)
}
