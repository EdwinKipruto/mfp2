fixed_powers_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  x <- runif(n, 0.5, 5)
  z <- rnorm(n)
  w <- c(rep(0, n / 4), runif(3 * n / 4, 0.5, 5))
  y <- 1 + 2 * log(x) + 0.5 * x + 0.3 * z + 0.4 * (w > 0) + rnorm(n)
  data.frame(y = y, x = x, z = z, w = w, yb = rbinom(n, 1, plogis(y - 3)))
}

test_that("fixed FP2 matches lm on the fixed basis in both interfaces", {
  d <- fixed_powers_data()
  f <- mfp2(y ~ fp(x, powers = c(1, 0), fixed_powers = TRUE) + z,
            data = d, verbose = FALSE)
  ref <- lm(y ~ log(x) + x + z, data = d)
  expect_equal(unname(fitted(f)), unname(fitted(ref)), tolerance = 1e-8)
  expect_equal(unname(f$fp_powers$x), c(0, 1))
  expect_true(f$fp_terms["x", "fixed_powers"])
  expect_false(f$fp_terms["z", "fixed_powers"])
  expect_equal(f$fp_terms["x", "df_final"], 2)
  expect_equal(f$fp_terms["x", "df_initial"], 2)

  f2 <- mfp2(as.matrix(d[c("x", "z")]), d$y, powers = list(x = c(0, 1)),
             fixed_powers_vars = "x", df = c(x = 4, z = 1), verbose = FALSE)
  expect_equal(unname(fitted(f2)), unname(fitted(f)), tolerance = 1e-8)
})

test_that("repeated fixed powers give FP2(0, 0)", {
  d <- fixed_powers_data()
  f <- mfp2(y ~ fp(x, powers = c(0, 0), fixed_powers = TRUE) + z,
            data = d, verbose = FALSE)
  ref <- lm(y ~ log(x) + I(log(x)^2) + z, data = d)
  expect_equal(unname(fitted(f)), unname(fitted(ref)), tolerance = 1e-8)
  expect_equal(unname(f$fp_powers$x), c(0, 0))
})

test_that("inclusion test and AIC use m df for a fixed term", {
  d <- fixed_powers_data()
  d$x2 <- runif(nrow(d), 0.5, 5)
  null <- glm(yb ~ z, family = binomial, data = d)
  full <- glm(yb ~ log(x2) + x2 + z, family = binomial, data = d)
  stat <- 2 * as.numeric(logLik(full) - logLik(null))
  p_hand <- pchisq(stat, 2, lower.tail = FALSE)
  # x2 is noise: at select = p_hand + eps it is kept, at p_hand - eps dropped.
  keep_it <- mfp2(yb ~ fp(x2, powers = c(0, 1), fixed_powers = TRUE,
                          select = p_hand + 1e-6) + fp(z, df = 1),
                  data = d, family = "binomial", keep = "z", verbose = FALSE)
  drop_it <- mfp2(yb ~ fp(x2, powers = c(0, 1), fixed_powers = TRUE,
                          select = p_hand - 1e-6) + fp(z, df = 1),
                  data = d, family = "binomial", keep = "z", verbose = FALSE)
  expect_true(keep_it$fp_terms["x2", "selected"])
  expect_false(drop_it$fp_terms["x2", "selected"])

  aic_in <- (AIC(null) - AIC(full)) > 0
  f_aic <- mfp2(yb ~ fp(x2, powers = c(0, 1), fixed_powers = TRUE) + fp(z, df = 1),
                data = d, family = "binomial", criterion = "aic",
                keep = "z", verbose = FALSE)
  expect_identical(f_aic$fp_terms["x2", "selected"], aic_in)

  f_keep <- mfp2(yb ~ fp(x2, powers = c(0, 1), fixed_powers = TRUE,
                         select = 1e-12) + fp(z, df = 1),
                 data = d, family = "binomial", keep = c("x2", "z"), verbose = FALSE)
  expect_true(f_keep$fp_terms["x2", "selected"])
})

test_that("fixed powers work with catzero and spike", {
  d <- fixed_powers_data()
  f <- mfp2(y ~ fp(w, powers = c(0, 1), fixed_powers = TRUE, catzero = TRUE) + z,
            data = d, verbose = FALSE)
  lw <- ifelse(d$w > 0, log(d$w), 0)
  ref <- lm(y ~ lw + w + I(w == 0) + z, data = d)
  expect_equal(unname(fitted(f)), unname(fitted(ref)), tolerance = 1e-6)
  expect_equal(f$fp_terms["w", "df_final"], 3)

  for (crit in c("pvalue", "aic", "bic")) {
    fs <- mfp2(y ~ fp(w, powers = c(0, 1), fixed_powers = TRUE, spike = TRUE) + z,
               data = d, criterion = crit, verbose = FALSE)
    expect_true(fs$fp_terms["w", "selected"])
    if (!is.na(fs$fp_terms["w", "power1"])) {
      expect_equal(unname(fs$fp_powers$w), c(0, 1))
    }
  }
})

test_that("fixed powers reject invalid combinations", {
  d <- fixed_powers_data()
  expect_error(fp(d$x, fixed_powers = TRUE), "powers")
  expect_error(fp(d$x, powers = c(0, 1), fixed_powers = TRUE, acd = TRUE))
  expect_warning(fp(d$x, powers = c(0, 1), fixed_powers = TRUE, df = 2), "df")
  X <- as.matrix(d[c("x", "z")])
  expect_error(mfp2(X, d$y, fixed_powers_vars = "x", verbose = FALSE), "powers")
  expect_error(mfp2(X, d$y, powers = list(x = c(0, 1)), fixed_powers_vars = "x",
                    acd_vars = "x", verbose = FALSE))
  expect_error(mfpi(y ~ fp(x, powers = c(0, 1), fixed_powers = TRUE) + z + g,
                    data = transform(d, g = rbinom(nrow(d), 1, 0.5)),
                    group_var = "g", interaction_vars = "x", verbose = FALSE),
               "only for adjustment variables")
})

test_that("matrix interface keeps repeated fixed powers", {
  d <- fixed_powers_data()
  f <- mfp2(as.matrix(d[c("x", "z")]), d$y, powers = list(x = c(0, 0)),
            fixed_powers_vars = "x", keep = "z", verbose = FALSE)
  ref <- lm(y ~ log(x) + I(log(x)^2) + z, data = d)
  expect_equal(unname(fitted(f)), unname(fitted(ref)), tolerance = 1e-8)
})

test_that("mfpi holds fixed-power adjustment variables at their function", {
  d <- fixed_powers_data()
  d$g <- rbinom(nrow(d), 1, 0.5)
  for (flex in c("flex1", "flex2", "flex3", "flex4")) {
    f <- mfpi(y ~ fp(x, powers = c(0, 1), fixed_powers = TRUE) + z + g,
              data = d, group_var = "g", interaction_vars = "z", flex = flex,
              verbose = FALSE)
    am <- f$adjustment_model
    expect_equal(unname(am$fp_powers$x), c(0, 1))
    expect_true(am$fp_terms["x", "fixed_powers"])
    expect_equal(am$fp_terms["x", "df_final"], 2)
  }
  X <- as.matrix(d[c("x", "z", "g")])
  f2 <- mfpi(X, d$y, group_var = "g", interaction_vars = "z",
             powers = list(x = c(0, 1)), fixed_powers_vars = "x", verbose = FALSE)
  expect_equal(unname(f2$adjustment_model$fp_powers$x), c(0, 1))
  expect_error(mfpi(X, d$y, group_var = "g", interaction_vars = "z",
                    fixed_powers_vars = "x", verbose = FALSE), "powers")
})

test_that("results are unchanged when fixed powers are not used", {
  d <- fixed_powers_data()
  f <- mfp2(y ~ fp(x) + fp(z), data = d, verbose = FALSE)
  expect_false(any(f$fp_terms$fixed_powers))
  expect_false(isTRUE(attr(f$fp_powers$x, "mfp2_fixed")))
})

test_that("print, summary, predict and plot handle fixed terms", {
  d <- fixed_powers_data()
  f <- mfp2(y ~ fp(x, powers = c(0, 1), fixed_powers = TRUE) + z,
            data = d, verbose = FALSE)
  expect_match(paste(capture.output(print(f)), collapse = "\n"), "FP\\(0, 1\\) fixed")
  expect_match(paste(capture.output(print(summary(f))), collapse = "\n"),
               "FP\\(0, 1\\) fixed")
  nd <- d[1:5, ]
  expect_equal(unname(predict(f, newdata = nd)),
               unname(predict(lm(y ~ log(x) + x + z, data = d), newdata = nd)),
               tolerance = 1e-8)
  expect_s3_class(suppressWarnings(fracplot(f, terms = "x"))[[1]], "ggplot")
})

test_that("verbose header shows the coefficient df of fixed terms", {
  d <- fixed_powers_data()
  msgs <- character(0)
  withCallingHandlers(
    utils::capture.output(
      fit <- mfp2(y ~ fp(x, powers = 0, fixed_powers = TRUE) +
                    fp(w, powers = c(0, 1), fixed_powers = TRUE, spike = TRUE) +
                    fp(z), data = d, verbose = TRUE)
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  header <- msgs[grepl("Initial degrees of freedom", msgs)]
  df_line <- strsplit(trimws(sub(".*\ndf", "", header)), "[[:space:]]+")[[1]]
  vars <- strsplit(trimws(sub("\n.*", "", sub(".*freedom:\n", "", header))),
                   "[[:space:]]+")[[1]]
  shown <- stats::setNames(as.numeric(df_line), vars)
  expect_equal(shown[["x"]], 1)
  expect_equal(shown[["w"]], 3)
  expect_equal(shown[["z"]], 4)
  expect_equal(fit$fp_terms["x", "df_initial"], 1)
})
