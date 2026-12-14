# Regressions for saved spline specifications, contrast references, and the
# public metadata describing the selected zero-indicator component.

test_that("formula spline prediction does not replay external tuning objects", {
  dat <- data.frame(x = seq(0, 4, length.out = 180))
  dat$z <- 2 + sin(7 * dat$x)
  dat$group <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))
  dat$y <- sin(2 * dat$x) + 0.4 * dat$z + as.integer(dat$group) +
    0.04 * cos(seq_len(nrow(dat)))
  cases <- list(
    list(term = "rcs(x, df = size, knots = locations, center = do_center, select = 1, alpha = 1)",
         size = 3L, locations = c(0.1, 1, 2.5, 3.9)),
    list(term = paste0("mfp2::bs(x, df = size, knots = locations, ",
                       "Boundary.knots = boundaries, center = do_center, select = 1, alpha = 1)"),
         size = 5L, locations = c(1, 2.5))
  )
  for (case in cases) {
    parameters <- new.env(parent = environment())
    parameters$size <- case$size
    parameters$locations <- case$locations
    parameters$boundaries <- c(0, 4)
    parameters$do_center <- TRUE
    form <- as.formula(paste("y ~", case$term, "+ fp(z, df = 1) + group"),
                       env = parameters)
    fit <- mfp2(form, data = dat, select = 1, alpha = 1, verbose = FALSE)
    nd <- dat[c(8, 41, 96), c("x", "z", "group")]
    expected <- predict(fit, nd, se.fit = TRUE)
    expected_term <- predict(fit, nd["x"], type = "terms", terms = "x",
                              terms_seq = "data")
    # Invalid new settings must also be ignored: only the fitted spec matters.
    parameters$locations <- rev(case$locations)
    parameters$size <- -1
    expect_equal(predict(fit, nd, se.fit = TRUE), expected, tolerance = 1e-10)
    rm(list = c("size", "locations", "boundaries", "do_center"), envir = parameters)
    expect_equal(predict(fit, nd, se.fit = TRUE), expected, tolerance = 1e-10)
    expect_equal(predict(fit, nd["x"], type = "terms", terms = "x",
                         terms_seq = "data"), expected_term, tolerance = 1e-10)
    restored <- unserialize(serialize(fit, NULL))
    expect_equal(predict(restored, nd, se.fit = TRUE), expected, tolerance = 1e-10)
    expect_equal(as.numeric(predict(fit, nd[1, , drop = FALSE])),
                 as.numeric(expected$fit)[1], tolerance = 1e-10)
  }
})

test_that("saved spline reconstruction supports non-syntactic source names", {
  dat <- data.frame(y = sin(seq(0, 6, length.out = 150)) +
                      0.03 * cos(seq_len(150)))
  dat[["my x"]] <- seq(0, 3, length.out = nrow(dat))
  locations <- c(0.1, 0.8, 2, 2.9)
  fit <- mfp2(y ~ rcs(`my x`, knots = locations, select = 1, alpha = 1), data = dat,
              select = 1, alpha = 1, verbose = FALSE)
  nd <- dat[c(10, 70), "my x", drop = FALSE]
  expected <- predict(fit, nd)
  rm(locations)
  expect_equal(predict(fit, nd), expected, tolerance = 1e-10)
})

test_that("prediction honors resolved zero handling instead of the original request", {
  dat <- data.frame(x = seq(1, 4, length.out = 160))
  dat$y <- sin(dat$x) + 0.03 * cos(seq_len(nrow(dat)))
  for (kind in c("rcs", "bs")) {
    plain <- mfp2(as.formula(paste0("y ~ ", kind, "(x, select = 1, alpha = 1)")), data = dat,
                  select = 1, alpha = 1, verbose = FALSE)
    for (option in c("spike", "catzero")) {
      form <- as.formula(paste0("y ~ ", kind, "(x, ", option, " = TRUE, select = 1, alpha = 1)"))
      fit <- suppressWarnings(mfp2(form, data = dat, select = 1, alpha = 1,
                                    verbose = FALSE))
      expect_false(fit$spline_specs$x$indicator)
      nd <- data.frame(x = c(-0.5, 0, 2))
      # bs() also warns that x = -0.5 and 0 lie outside its boundary knots.
      expect_equal(suppressWarnings(predict(fit, nd)),
                   suppressWarnings(predict(plain, nd)), tolerance = 1e-8)
    }
  }
})

test_that("resolved spline zero handling still rejects negative prediction values", {
  dat <- data.frame(x = c(rep(0, 40), seq(0.1, 3, length.out = 160)))
  dat$y <- 3 * (dat$x == 0) + sin(dat$x) + 0.03 * cos(seq_len(nrow(dat)))
  for (form in list(y ~ rcs(x, catzero = TRUE, select = 1, alpha = 1), y ~ bs(x, spike = TRUE, select = 1, alpha = 1))) {
    fit <- mfp2(form, data = dat, select = 1, alpha = 1, verbose = FALSE)
    expect_error(predict(fit, data.frame(x = -0.5)), "nonnegative")
    expect_error(predict(fit, type = "contrasts", terms = "x",
                         ref = list(x = -0.5)), "nonnegative|finite numeric")
    expect_error(predict(fit, data.frame(x = NA_real_)), "missing|NA")
  }
})

test_that("spline default contrasts use observations rather than the evaluation grid", {
  dat <- data.frame(x = exp(seq(log(0.1), log(4), length.out = 160)))
  dat$y <- log1p(dat$x) + 0.03 * cos(seq_len(nrow(dat)))
  fields <- c("value", "se", "lower", "upper")
  for (kind in c("rcs", "bs")) for (interface in c("formula", "matrix")) {
    fit <- if (interface == "formula") {
      mfp2(as.formula(paste0("y ~ ", kind, "(x, select = 1, alpha = 1)")), data = dat,
            select = 1, alpha = 1, verbose = FALSE)
    } else {
      mfp2(as.matrix(dat["x"]), dat$y,
            splines = setNames(list(if (kind == "rcs") rcs_spec() else bs_spec()), "x"),
            select = 1, alpha = 1, verbose = FALSE)
    }
    for (nd in list(NULL, dat[c(1, 3, 5, 40, 100, 160), "x", drop = FALSE])) {
      reference <- if (is.null(nd)) mean(dat$x) else mean(nd$x)
      observed <- predict(fit, nd, type = "contrasts", terms = "x",
                            terms_seq = "data")$x
      for (nseq in c(1, 7, 31)) {
        grid <- predict(fit, nd, type = "contrasts", terms = "x", nseq = nseq)$x
        explicit <- predict(fit, nd, type = "contrasts", terms = "x", nseq = nseq,
                              ref = list(x = reference))$x
        expect_equal(grid[, fields], explicit[, fields], tolerance = 1e-9)
        expect_equal(unname(unlist(grid[1, fields])),
                     unname(unlist(observed[1, fields])), tolerance = 1e-9)
      }
    }
  }
})

test_that("zero-handled spline contrast references do not depend on nseq", {
  dat <- data.frame(x = c(rep(0, 40), seq(0.1, 3, length.out = 160)))
  dat$y <- 2 * (dat$x == 0) + sin(dat$x) + 0.03 * cos(seq_len(nrow(dat)))
  fields <- c("value", "se", "lower", "upper")
  for (kind in c("rcs", "bs")) for (interface in c("formula", "matrix")) {
    fit <- if (interface == "formula") {
      mfp2(as.formula(paste0("y ~ ", kind, "(x, catzero = TRUE, select = 1, alpha = 1)")), data = dat,
            select = 1, alpha = 1, verbose = FALSE)
    } else {
      mfp2(as.matrix(dat["x"]), dat$y, catzero_vars = "x",
            splines = setNames(list(if (kind == "rcs") rcs_spec() else bs_spec()), "x"),
            select = 1, alpha = 1, verbose = FALSE)
    }
    observed <- predict(fit, type = "contrasts", terms = "x", terms_seq = "data")$x
    for (nseq in c(1, 5, 100)) {
      grid <- predict(fit, type = "contrasts", terms = "x", nseq = nseq)$x
      explicit <- predict(fit, type = "contrasts", terms = "x", nseq = nseq,
                            ref = list(x = mean(dat$x)))$x
      expect_equal(grid$variable[1], 0)
      # The zero point, nseq positive values and, when nseq > 1, the reference.
      expect_equal(nrow(grid), nseq + 1L + (nseq > 1))
      expect_equal(grid[, fields], explicit[, fields], tolerance = 1e-9)
      expect_equal(unname(unlist(grid[1, fields])),
                   unname(unlist(observed[1, fields])), tolerance = 1e-9)
    }
  }
})

test_that("multinomial spline contrasts use the same observed reference", {
  skip_if_not_installed("nnet")
  set.seed(1202)
  dat <- data.frame(x = exp(seq(log(0.1), log(3), length.out = 300)))
  dat$y <- factor(sample(c("a", "b", "c"), nrow(dat), replace = TRUE))
  for (form in list(y ~ rcs(x, df = 3, select = 1, alpha = 1), y ~ bs(x, df = 4, select = 1, alpha = 1))) {
    fit <- mfp2(form, data = dat, family = multinomial_family(),
                select = 1, alpha = 1, verbose = FALSE)
    grid <- predict(fit, type = "contrasts", terms = "x", nseq = 17)$x
    explicit <- predict(fit, type = "contrasts", terms = "x", nseq = 17,
                          ref = list(x = mean(dat$x)))$x
    expect_equal(grid, explicit, tolerance = 1e-8)
  }
})

test_that("spline zero metadata matches all selected spike component states", {
  dat <- data.frame(x = c(rep(0, 40), seq(0.1, 3, length.out = 160)))
  noise <- 0.05 * rep(c(-1, 1), length.out = nrow(dat))
  responses <- list(both = 4 * (dat$x == 0) + 2 * dat$x + noise,
                    continuous = 2 * dat$x + noise,
                    indicator = 4 * (dat$x == 0) + noise,
                    excluded = noise)
  nd <- data.frame(x = c(0, 0.5, 2))
  for (kind in c("rcs", "bs")) for (interface in c("formula", "matrix")) {
    for (state in names(responses)) {
      dat$y <- responses[[state]]
      fit <- if (interface == "formula") {
        mfp2(as.formula(paste0("y ~ ", kind, "(x, spike = TRUE)")), data = dat,
              criterion = "bic", verbose = FALSE)
      } else {
        mfp2(as.matrix(dat["x"]), dat$y, spike_vars = "x",
              splines = setNames(list(if (kind == "rcs") rcs_spec() else bs_spec()), "x"),
              criterion = "bic", verbose = FALSE)
      }
      indicator <- state %in% c("both", "indicator")
      selected <- state != "excluded"
      expected_df <- switch(state, both = 1L, continuous = 1L,
                             indicator = 0L, excluded = NA_integer_)
      expect_identical(fit$spline_selected_df[["x"]], expected_df, info = state)
      expect_identical(fit$catzero[["x"]], indicator, info = state)
      expect_identical(fit$fp_terms["x", "catzero"], indicator, info = state)
      expect_identical(fit$fp_terms["x", "selected"], selected, info = state)
      expect_true(fit$spike[["x"]])
      expect_true(fit$fp_terms["x", "spike"])
      expect_true(fit$spline_specs$x$indicator)
      zero_column <- tail(fit$formula_term_to_columns$x, 1L)
      expect_identical(selected && zero_column %in% fit$term_to_columns$x, indicator)
      reference <- switch(state,
        both = lm(y ~ x + I(x == 0), data = dat),
        continuous = lm(y ~ x, data = dat),
        indicator = lm(y ~ I(x == 0), data = dat),
        excluded = lm(y ~ 1, data = dat)
      )
      expect_equal(as.numeric(predict(fit, nd)), as.numeric(predict(reference, nd)),
                   tolerance = 1e-7, info = state)
      if (state == "continuous") {
        # A matrix spline reduced to x must not acquire an FP indicator merely
        # because its public spike flag now correctly reports eligibility.
        expect_length(fit$term_to_columns$x, 1L)
      }
    }
  }
})

test_that("catzero spline columns are zero at exact zeros, as for FP", {
  dat <- data.frame(x = c(rep(0, 40), seq(0.1, 3, length.out = 160)))
  dat$y <- 3 * (dat$x == 0) + sin(dat$x) + 0.03 * cos(seq_len(nrow(dat)))
  for (form in list(y ~ rcs(x, knots = c(-2, -0.5, 0.5, 2), catzero = TRUE, select = 1, alpha = 1),
                    y ~ bs(x, knots = c(0.5, 2), Boundary.knots = c(-2, 4),
                            catzero = TRUE, select = 1, alpha = 1))) {
    fit <- mfp2(form, data = dat, select = 1, alpha = 1, verbose = FALSE)
    expect_true(fit$catzero[["x"]])
    expect_true(fit$fp_terms["x", "catzero"])
    basis <- mfp2:::spline_basis_from_spec(dat$x, fit$spline_specs$x)
    # Knots or boundaries below zero do not make the spline part nonzero at
    # x = 0: the zero group is described by the indicator alone.
    expect_true(all(basis[dat$x == 0, -ncol(basis)] == 0))
    reference <- lm(dat$y ~ basis)
    expect_equal(as.numeric(predict(fit, dat["x"])), as.numeric(fitted(reference)),
                 tolerance = 1e-7)
  }
})
