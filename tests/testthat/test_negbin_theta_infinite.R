# fastglm >= 0.1.5 returns theta = Inf (the Poisson limit) when the data show
# no overdispersion. mfp2 must accept that fit rather than stop.

skip_if_no_fastglm_nb_poisson_limit <- function() {
  skip_if_not_installed("fastglm", minimum_version = "0.1.5")
}

make_poisson_like_data <- function() {
  # Reproducer from the fastglm maintainer.
  set.seed(123)
  x <- stats::rnorm(500)
  y <- stats::rpois(500, exp(0.5 + 0.3 * x))
  data.frame(y = y, x = x)
}

test_that("fastglm_nb() returns theta = Inf on Poisson-like data", {
  skip_if_no_fastglm_nb_poisson_limit()
  dat <- make_poisson_like_data()

  expect_warning(
    fit <- fastglm::fastglm_nb(x = cbind(1, dat$x), y = dat$y, method = 0L),
    "theta_infinite"
  )
  expect_identical(fit$theta, Inf)
  expect_equal(
    fit$twologlik,
    2 * as.numeric(stats::logLik(stats::glm(y ~ x, family = poisson,
                                            data = dat))),
    tolerance = 1e-6
  )
})

test_that("a candidate fit at the Poisson limit is accepted silently", {
  skip_if_no_fastglm_nb_poisson_limit()
  dat <- make_poisson_like_data()
  pois <- stats::glm(y ~ x, family = poisson, data = dat)

  expect_silent(
    res <- fit_model(
      x = cbind(x = dat$x),
      y = dat$y,
      family = "negbin",
      family_string = "negbin",
      fitter = "fastglm",
      weights = rep(1, nrow(dat)),
      offset = rep(0, nrow(dat)),
      control = stats::glm.control(),
      fast = TRUE
    )
  )
  # theta counts once: regression rank + 1.
  expect_equal(res$df, 3)
  expect_equal(res$logl, as.numeric(stats::logLik(pois)), tolerance = 1e-6)
  expect_equal(unname(res$coefficients), unname(stats::coef(pois)),
               tolerance = 1e-6)
})

test_that("mfp2() completes at the Poisson limit and reports it once", {
  skip_if_no_fastglm_nb_poisson_limit()
  dat <- make_poisson_like_data()
  dat$x <- dat$x + 3 # positive, so FP powers are tested

  messages <- character()
  fit <- withCallingHandlers(
    expect_no_warning(
      mfp2(y ~ fp(x), data = dat, family = "negbin", verbose = FALSE)
    ),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  expect_identical(fit$theta, Inf)
  expect_identical(sum(grepl("theta estimate is infinite", messages)), 1L)
  expect_true(all(is.finite(stats::predict(fit, newdata = dat[1:5, ],
                                           type = "response"))))
  printed <- c(
    utils::capture.output(print(fit)),
    utils::capture.output(print(summary(fit)))
  )
  expect_true(any(grepl("Theta: Inf", printed, fixed = TRUE)))
})
