set.seed(1)
n <- 80; p <- 100
expr <- matrix(rnorm(p * n), p, n, dimnames = list(paste0("g", 1:p), paste0("s", 1:n)))
y <- as.numeric(expr[1, ] * 2 + expr[2, ] + rnorm(n, sd = 0.5))

test_that("bootstrap returns OOB matrix with NAs for in-bag samples", {
  fit <- boot_uncertainty(expr, y, B = 20, seed = 1)
  expect_s3_class(fit, "boot_unc")
  expect_equal(dim(fit$oob), c(n, 20))
  expect_true(any(is.na(fit$oob)))
})

test_that("uncertainty scores and validation run", {
  fit <- boot_uncertainty(expr, y, B = 40, seed = 1)
  for (m in c("sd", "ci_width", "iqr")) {
    unc <- uncertainty_score(fit, metric = m, min_oob = 5)
    expect_true(all(unc$scores$uncertainty >= 0, na.rm = TRUE))
  }
  v <- validate_uncertainty(unc)
  expect_true(is.numeric(v$spearman_rho))
})

test_that("drivers recovers a planted covariate", {
  n <- 200
  purity <- runif(n); noise_cov <- rnorm(n)
  ids <- paste0("s", 1:n)
  df <- data.frame(sample = ids, pred_mean = rnorm(n),
                   uncertainty = exp(-2 * purity + rnorm(n, sd = 0.3)),
                   y = rnorm(n), abs_error = runif(n), n_oob = 50,
                   row.names = ids)
  unc <- uncertR:::.new_unc_scores(df, "sd")
  cov <- data.frame(purity = purity, noise = noise_cov, row.names = ids)
  drv <- uncertainty_drivers(unc, cov, n_perm = 200, seed = 1)
  expect_equal(drv$table$covariate[1], "purity")
  expect_lt(drv$table$fdr[1], 0.05)
})

test_that("clr rows sum to ~0", {
  f <- matrix(c(.2, .3, .5, .1, .1, .8), 2, byrow = TRUE)
  expect_equal(rowSums(clr_transform(f)), c(0, 0), tolerance = 1e-8)
})

# ---- v0.1.4 regression tests ------------------------------------------------

test_that("per_boot mode runs", {
  set.seed(2)
  e <- matrix(rnorm(30 * 40), 30, 40,
              dimnames = list(paste0("g", 1:30), paste0("s", 1:40)))
  yy <- as.numeric(e[1, ] + rnorm(40, sd = 0.5))
  fit <- boot_uncertainty(e, yy, B = 8, lambda_mode = "per_boot",
                          nfolds = 3, seed = 1)
  expect_s3_class(fit, "boot_unc")
  expect_equal(dim(fit$oob), c(40, 8))
})

test_that("bootstrap copies of a sample stay in the same CV fold", {
  set.seed(3)
  idx <- sample.int(50, 50, replace = TRUE)
  fid <- uncertR:::.group_foldid(idx, 5)
  expect_length(fid, 50)
  folds_per_sample <- tapply(fid, idx, function(f) length(unique(f)))
  expect_true(all(folds_per_sample == 1))
  expect_true(all(fid %in% 1:5))
})

test_that("boot_uncertainty validates its inputs", {
  bad <- expr
  bad[1, 1] <- NA
  expect_error(boot_uncertainty(bad, y, B = 5), "NA")
  bad <- expr
  bad[2, 2] <- Inf
  expect_error(boot_uncertainty(bad, y, B = 5), "Inf")
  dup <- expr
  colnames(dup)[2] <- colnames(dup)[1]
  expect_error(boot_uncertainty(dup, y, B = 5), "duplicated")
  expect_error(boot_uncertainty(expr, y[-1], B = 5), "ncol")
  expect_error(boot_uncertainty(expr, as.character(y), B = 5), "numeric")
  expect_error(boot_uncertainty(expr, y, B = 5, nfolds = 2), "nfolds")
  expect_error(boot_uncertainty(expr, y, B = 0), "`B`")
})

test_that("SummarizedExperiment input works", {
  skip_if_not_installed("SummarizedExperiment")
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(expr = expr))
  fit <- boot_uncertainty(se, y, B = 5, seed = 1)
  expect_equal(dim(fit$oob), c(n, 5))
})

test_that("print, summary and plot methods run", {
  fit <- boot_uncertainty(expr, y, B = 30, seed = 1)
  expect_output(print(fit), "boot_unc")
  expect_output(summary(fit), "OOB predictions")
  unc <- uncertainty_score(fit, metric = "sd", min_oob = 3)
  expect_output(print(unc), "unc_scores")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_silent(plot(unc))
})

test_that("drivers tests covariates conditionally (Freedman-Lane)", {
  # `b` is strongly correlated with the true driver `a` but has no effect of
  # its own. Permuting the response outright would flag `b` almost as strongly
  # as `a`; Freedman-Lane should not.
  set.seed(11)
  n <- 300
  a <- rnorm(n)
  b <- a + rnorm(n, sd = 0.4)
  ids <- paste0("s", 1:n)
  df <- data.frame(sample = ids, pred_mean = rnorm(n),
                   uncertainty = exp(-0.8 * a + rnorm(n, sd = 0.5)),
                   y = rnorm(n), abs_error = runif(n), n_oob = 50,
                   row.names = ids)
  unc <- uncertR:::.new_unc_scores(df, "sd")
  cov <- data.frame(a = a, b = b, row.names = ids)
  drv <- uncertainty_drivers(unc, cov, adjust_for = "none",
                             n_perm = 499, seed = 1)
  tab <- drv$table
  expect_equal(tab$covariate[1], "a")
  expect_lt(tab$p_perm[tab$covariate == "a"], 0.01)
  expect_gt(tab$p_perm[tab$covariate == "b"], 0.01)
})

test_that("drivers handles a factor covariate and a single covariate", {
  set.seed(5)
  n <- 120
  ids <- paste0("s", 1:n)
  grp <- factor(sample(c("x", "y", "z"), n, replace = TRUE))
  df <- data.frame(sample = ids, pred_mean = rnorm(n),
                   uncertainty = exp(0.8 * (grp == "x") + rnorm(n, sd = 0.3)),
                   y = rnorm(n), abs_error = runif(n), n_oob = 50,
                   row.names = ids)
  unc <- uncertR:::.new_unc_scores(df, "sd")
  drv <- uncertainty_drivers(unc, data.frame(grp = grp, row.names = ids),
                             n_perm = 99, seed = 1)
  expect_equal(nrow(drv$table), 1)
  expect_equal(drv$table$covariate, "grp")
  expect_lt(drv$table$p_perm, 0.05)
  expect_true(is.na(drv$table$spearman_rho))
})

test_that("collapse_rare_levels and tumor_covariates behave", {
  x <- c(rep("A", 20), rep("B", 20), rep("rare1", 3), rep("rare2", 2))
  out <- collapse_rare_levels(x, min_n = 10)
  expect_s3_class(out, "factor")
  expect_setequal(levels(out), c("A", "B", "Other"))
  tc <- tumor_covariates(expr[, 1:5] + 10, technical = TRUE)
  expect_equal(nrow(tc), 5)
  expect_true(all(c("log_lib_size", "n_detected") %in% names(tc)))
})
