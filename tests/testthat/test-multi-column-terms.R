test_that("multi-column formula terms other than factors and splines are rejected", {
  expect_error(mfp2(lpsa ~ poly(age, 3) + cavol, data = prostate,
                    verbose = FALSE), "creates several columns")
  # Bases from the splines package are rejected in any form, pointing to
  # mfp2's own bs().
  for (form in list(
    lpsa ~ splines::bs(age, df = 4) + cavol,
    lpsa ~ splines::ns(age, df = 3) + cavol,
    lpsa ~ splines::bs(age, degree = 1) + cavol
  )) {
    expect_error(mfp2(form, data = prostate, verbose = FALSE),
                 "cannot be used in an `mfp2\\(\\)` formula")
  }
  # All offending terms are named together.
  expect_error(
    mfp2(lpsa ~ poly(age, 2) + poly(cavol, 2), data = prostate,
         verbose = FALSE),
    "`poly\\(age, 2\\)`, `poly\\(cavol, 2\\)` create several columns"
  )
  # A matrix-valued data column is rejected in the same way.
  dat <- prostate
  dat$m <- cbind(dat$age, dat$weight)
  expect_error(mfp2(lpsa ~ m + cavol, data = dat, verbose = FALSE),
               "creates several columns")
})

test_that("factors, mfp2 splines and matrix responses remain supported", {
  dat <- prostate
  dat$grade <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))
  fit <- mfp2(lpsa ~ rcs(age, df = 3) + bs(cavol, df = 5) + grade + fp(weight),
              data = dat, verbose = FALSE)
  expect_s3_class(fit, "mfp2")
  # Single-column expressions are unaffected.
  expect_s3_class(mfp2(lpsa ~ log(cavol) + I(age^2), data = prostate,
                       verbose = FALSE), "mfp2")
  # Matrix responses (Surv, cbind) are not predictor terms.
  data(gbsg, package = "mfp2")
  expect_s3_class(mfp2(survival::Surv(rectime, censrec) ~ fp(age) + grade,
                       data = gbsg, family = "cox", verbose = FALSE), "mfp2")
  bin <- data.frame(s = rbinom(60, 10, 0.4), x = seq_len(60) / 6)
  expect_s3_class(mfp2(cbind(s, 10 - s) ~ fp(x), data = bin,
                       family = "binomial", verbose = FALSE), "mfp2")
})
