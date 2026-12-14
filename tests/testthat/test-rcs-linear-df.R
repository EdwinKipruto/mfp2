# rcs(df = 1) is the linear term without knots, as fp(x, df = 1).

test_that("rcs(df = 1) matches fp(x, df = 1) and tests inclusion only", {
  fit <- mfp2(lpsa ~ rcs(age, df = 1, select = 1) + fp(cavol), data = prostate,
              verbose = FALSE)
  reference <- mfp2(lpsa ~ fp(age, df = 1, select = 1) + fp(cavol),
                    data = prostate, verbose = FALSE)
  expect_equal(fit$spline_selected_df[["age"]], 1L)
  expect_null(fit$spline_specs$age$knots)
  expect_equal(unname(fitted(fit)), unname(fitted(reference)))
  expect_equal(unname(predict(fit, newdata = prostate[1:5, ])),
               unname(predict(reference, newdata = prostate[1:5, ])))
  # Only the inclusion test is run.
  printed <- utils::capture.output(suppressMessages(
    mfp2(lpsa ~ rcs(age, df = 1, select = 1) + fp(cavol), data = prostate,
         verbose = TRUE)
  ))
  expect_true("Variable: age" %in% printed)
  expect_false(any(grepl("rcs\\(df=", printed)))
  expect_true(any(grepl("^null +3 ", printed)))
  removed <- mfp2(lpsa ~ rcs(age, df = 1, select = 1e-8) + fp(cavol),
                  data = prostate, verbose = FALSE)
  expect_true(is.na(removed$spline_selected_df[["age"]]))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_equal(plot(fit, terms = "age", partial_only = TRUE,
                      show_knots = TRUE)$labels$title, "age: linear")
  }
  expect_no_error(utils::capture.output(print(fit), summary(fit)))
})

test_that("rcs(df = 1) works with spike, catzero and force_max", {
  for (crit in c("pvalue", "aic", "bic")) {
    fit <- mfp2(lpsa ~ rcs(pgg45, df = 1, spike = TRUE, select = 1),
                data = prostate, criterion = crit, verbose = FALSE)
    expect_true(fit$spline_selected_df[["pgg45"]] %in% c(0L, 1L))
    forced <- mfp2(lpsa ~ rcs(pgg45, df = 1, catzero = TRUE, force_max = TRUE),
                   data = prostate, criterion = crit, verbose = FALSE)
    expect_equal(forced$spline_selected_df[["pgg45"]], 1L)
    expect_length(forced$term_to_columns$pgg45, 2L)
    eta <- predict(forced, newdata = data.frame(pgg45 = c(0, 0)))
    expect_equal(eta[[1L]], eta[[2L]])
  }
})

test_that("rcs_spec(df = 1) works in the matrix interface", {
  x <- as.matrix(prostate[c("age", "cavol")])
  fit <- mfp2(x, prostate$lpsa, splines = list(age = rcs_spec(df = 1)),
              select = c(age = 1), verbose = FALSE)
  formula_fit <- mfp2(lpsa ~ rcs(age, df = 1, select = 1) + fp(cavol),
                      data = prostate, verbose = FALSE)
  expect_equal(fit$spline_selected_df[["age"]], 1L)
  expect_equal(unname(fitted(fit)), unname(fitted(formula_fit)))
})

test_that("df = 1 stays invalid for B-splines, and rcs(df = 1) takes no knots", {
  x <- prostate$age
  expect_error(rcs(x, df = 1, knots = c(50, 60)), "takes no `knots`")
  expect_error(rcs(x, df = 0), "at least 1")
  bs_error <- tryCatch(bs(x, df = 1), error = conditionMessage)
  expect_match(bs_error, "at least 4")
  expect_false(grepl("rcs", bs_error))
  xm <- as.matrix(prostate[c("age", "cavol")])
  spec_error <- tryCatch(
    mfp2(xm, prostate$lpsa, splines = list(age = bs_spec(df = 1)),
         verbose = FALSE),
    error = conditionMessage
  )
  expect_match(spec_error, "`df` in bs_spec\\(\\) for `age` must be a whole number of at least 4")
  expect_false(grepl("rcs", spec_error))
  expect_error(mfp2(xm, prostate$lpsa,
                    splines = list(age = rcs_spec(df = 1, knots = c(50, 60))),
                    verbose = FALSE), "takes no `knots`")
})
