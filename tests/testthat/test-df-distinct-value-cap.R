# One distinct-value cap for FP df, whatever the source of df:
# 2-3 distinct values -> df 1; 4-5 -> at most df 2; 6+ unchanged.
# Only a df set for that predictor warns when lowered.

cap_data <- function(n = 200L) {
  set.seed(101)
  d <- data.frame(
    x5 = sample(1:5, n, replace = TRUE),
    x3 = sample(1:3, n, replace = TRUE),
    z = runif(n, 1, 10),
    s = c(rep(0, 60L), sample(1:5, n - 60L, replace = TRUE))
  )
  d$y <- log(d$x5) + d$x3 + log(d$z) + rnorm(n)
  d
}

initial_df <- function(fit) {
  stats::setNames(fit$fp_terms[, "df_initial"], rownames(fit$fp_terms))
}

capture_warnings <- function(expr) {
  messages <- character(0L)
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = messages)
}

test_that("fp() with its default df is capped silently", {
  d <- cap_data()
  res <- capture_warnings(
    mfp2(y ~ fp(x5) + fp(x3) + fp(z), data = d, verbose = FALSE)
  )
  df <- initial_df(res$value)
  expect_equal(unname(df[c("x5", "x3", "z")]), c(2, 1, 4))
  expect_false(any(grepl("df you set was lowered", res$warnings)))
})

test_that("fp(x, df = ) typed by the user is capped with a warning", {
  d <- cap_data()
  res <- capture_warnings(
    mfp2(y ~ fp(x5, df = 4) + fp(x3, df = 4) + fp(z, df = 4),
         data = d, verbose = FALSE)
  )
  df <- initial_df(res$value)
  expect_equal(unname(df[c("x5", "x3", "z")]), c(2, 1, 4))
  lowered <- grep("df you set was lowered", res$warnings, value = TRUE)
  expect_length(lowered, 1L)
  expect_match(lowered, "x5: df 4 -> 2")
  expect_match(lowered, "x3: df 4 -> 1")
  expect_false(grepl("z:", lowered))
})

test_that("plain formula terms and a global matrix df are capped silently", {
  d <- cap_data()
  res <- capture_warnings(mfp2(y ~ x5 + z, data = d, verbose = FALSE))
  expect_equal(unname(initial_df(res$value)["x5"]), 2)
  expect_false(any(grepl("df you set was lowered", res$warnings)))

  x <- as.matrix(d[c("x5", "x3", "z")])
  res <- capture_warnings(mfp2(x, d$y, df = 4, verbose = FALSE))
  expect_equal(unname(initial_df(res$value)[c("x5", "x3", "z")]), c(2, 1, 4))
  expect_false(any(grepl("df you set was lowered", res$warnings)))
})

test_that("named matrix df entries are capped; only named ones warn", {
  d <- cap_data()
  x <- as.matrix(d[c("x5", "x3", "z")])
  res <- capture_warnings(mfp2(x, d$y, df = c(x5 = 4), verbose = FALSE))
  expect_equal(unname(initial_df(res$value)[c("x5", "x3", "z")]), c(2, 1, 4))
  lowered <- grep("df you set was lowered", res$warnings, value = TRUE)
  expect_length(lowered, 1L)
  expect_match(lowered, "x5: df 4 -> 2")
  expect_false(grepl("x3:", lowered))
})

test_that("the cap also applies when splines are used in the matrix interface", {
  d <- cap_data()
  x <- as.matrix(d[c("x5", "x3", "z")])
  res <- capture_warnings(
    mfp2(x, d$y, df = c(x5 = 4, x3 = 4),
         splines = list(z = rcs_spec(df = 3)), verbose = FALSE)
  )
  expect_equal(unname(initial_df(res$value)[c("x5", "x3")]), c(2, 1))
  lowered <- grep("df you set was lowered", res$warnings, value = TRUE)
  expect_length(lowered, 1L)
  expect_match(lowered, "x3: df 4 -> 1")
})

test_that("spike-at-zero predictors are capped on their positive values", {
  d <- cap_data()
  x <- as.matrix(d[c("s", "z")])
  res <- capture_warnings(
    mfp2(x, d$y, spike_vars = "s", df = c(s = 4), verbose = FALSE)
  )
  # df 2 for the positive part plus 1 for the zero indicator.
  expect_equal(unname(initial_df(res$value)["s"]), 3)
  lowered <- grep("df you set was lowered", res$warnings, value = TRUE)
  expect_length(lowered, 1L)
  expect_match(lowered, "s: df 4 -> 2 \\(5 distinct positive values\\)")
})

test_that("force_max_fp keeps the most complex form allowed after the cap", {
  d <- cap_data()
  res <- capture_warnings(
    mfp2(y ~ fp(x5, force_max_fp = TRUE) + fp(z), data = d, verbose = FALSE)
  )
  fit <- res$value
  expect_equal(unname(initial_df(fit)["x5"]), 2)
  expect_true(fit$fp_terms["x5", "selected"])
  expect_length(stats::na.omit(fit$fp_powers[["x5"]]), 1L)
})

test_that("splines with fewer than five distinct values fall back to linear", {
  d <- cap_data()
  res <- capture_warnings(
    mfp2(y ~ rcs(x3) + bs(x5, df = 6) + fp(z), data = d, verbose = FALSE)
  )
  expect_true(any(grepl("rcs\\(x3\\) has only 3 distinct values", res$warnings)))
  expect_equal(unname(initial_df(res$value)["x3"]), 1)
  expect_silent(predict(res$value, newdata = d[1:3, ]))

  x <- as.matrix(d[c("x3", "z")])
  res <- capture_warnings(
    mfp2(x, d$y, splines = c(x3 = "bspline"), verbose = FALSE)
  )
  expect_true(any(grepl("bs\\(x3\\) has only 3 distinct values", res$warnings)))
  expect_equal(unname(initial_df(res$value)["x3"]), 1)
})

test_that("catzero splines count only positive values for the fallback", {
  d <- cap_data()
  res <- capture_warnings(
    mfp2(y ~ rcs(s, catzero = TRUE) + fp(z), data = d, verbose = FALSE)
  )
  expect_false(any(grepl("has only", res$warnings)))

  d$s4 <- ifelse(d$s == 5, 4, d$s)
  res <- capture_warnings(
    mfp2(y ~ rcs(s4, catzero = TRUE) + fp(z), data = d, verbose = FALSE)
  )
  expect_true(any(grepl("rcs\\(s4\\) has only 4 distinct positive values",
                        res$warnings)))
  # Linear positive part plus the zero indicator.
  expect_equal(unname(initial_df(res$value)["s4"]), 2)
})

test_that("supplied spline knots are not replaced by the linear fallback", {
  d <- cap_data()
  x <- as.matrix(d[c("x3", "z")])
  expect_error(
    suppressWarnings(mfp2(
      x, d$y,
      splines = list(x3 = bs_spec(knots = c(1.5, 2, 2.5),
                                  boundary_knots = c(1, 3))),
      verbose = FALSE
    ))
  )
})
