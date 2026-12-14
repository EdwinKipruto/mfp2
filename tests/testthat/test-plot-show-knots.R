knot_layers <- function(p) {
  layers <- Filter(function(l) inherits(l$geom, "GeomVline"), p$layers)
  lapply(layers, function(l) list(
    position = sort(l$data$position),
    linetype = l$aes_params$linetype,
    colour = l$aes_params$colour
  ))
}

make_spline_fit <- function() {
  set.seed(21)
  d <- data.frame(a = runif(200, 20, 80), b = runif(200, 1, 10),
                  w = rnorm(200), g = factor(sample(c("u", "v"), 200, TRUE)))
  d$y <- sin(d$a / 8) + cos(d$b) + 0.5 * d$w + rnorm(200, sd = 0.2)
  list(data = d,
       fit = mfp2(y ~ rcs(a, df = 4, select = 1, alpha = 1) + bs(b, df = 6, select = 1, alpha = 1) + fp(w, df = 1) + g,
                  data = d, select = 1, alpha = 1, verbose = FALSE))
}

test_that("get_knots() returns the selected knots on the original scale", {
  skip_if_not_installed("ggplot2")
  obj <- make_spline_fit()
  fit <- obj$fit
  rcs_df <- fit$spline_selected_df[["a"]]
  bs_df <- fit$spline_selected_df[["b"]]
  expect_gte(rcs_df, 2L)
  expect_gte(bs_df, 4L)

  ka <- mfp2:::get_knots(fit, "a")
  expect_equal(ka$position,
               mfp2:::rcs_knot_sets(fit$spline_specs$a$knots)[[rcs_df - 1L]])
  expect_equal(nrow(ka), rcs_df + 1L)
  expect_equal(ka$kind[c(1L, nrow(ka))], c("boundary", "boundary"))
  expect_true(all(ka$type == "rcs"))
  expect_true(all(ka$position >= min(obj$data$a) & ka$position <= max(obj$data$a)))

  kb <- mfp2:::get_knots(fit, "b")
  expect_equal(kb$position[kb$kind == "boundary"], range(obj$data$b))
  expect_equal(kb$position[kb$kind == "interior"],
               mfp2:::bspline_knot_sets(fit$spline_specs$b$knots)[[bs_df - 3L]])

  expect_null(mfp2:::get_knots(fit, "w"))
  expect_null(mfp2:::get_knots(fit, "g"))
  expect_null(mfp2:::get_knots(fit, "not_a_variable"))
})

test_that("plot(show_knots = TRUE) draws rcs() knots, including the outer ones", {
  skip_if_not_installed("ggplot2")
  fit <- make_spline_fit()$fit
  ka <- mfp2:::get_knots(fit, "a")
  p <- plot(fit, terms = "a", show_knots = TRUE)
  layers <- knot_layers(p)
  expect_length(layers, 1L)
  expect_equal(layers[[1L]]$position, ka$position)
  expect_equal(layers[[1L]]$linetype, "dashed")
  # Knot lines sit beneath the points and the fitted curve.
  expect_true(inherits(p$layers[[1L]]$geom, "GeomVline"))
  expect_length(knot_layers(plot(fit, terms = "a")), 0L)
  expect_length(knot_layers(plot(fit, terms = "a", show_knots = FALSE)), 0L)
})

test_that("plot(show_knots = TRUE) separates bs() interior and boundary knots", {
  skip_if_not_installed("ggplot2")
  fit <- make_spline_fit()$fit
  kb <- mfp2:::get_knots(fit, "b")
  layers <- knot_layers(plot(fit, terms = "b", show_knots = TRUE,
                             partial_only = TRUE))
  expect_length(layers, 2L)
  linetypes <- vapply(layers, `[[`, character(1L), "linetype")
  dashed <- layers[[which(linetypes == "dashed")]]
  dotted <- layers[[which(linetypes == "dotted")]]
  expect_equal(dashed$position, kb$position[kb$kind == "interior"])
  expect_equal(dotted$position, kb$position[kb$kind == "boundary"])
  expect_false(identical(dashed$colour, dotted$colour))
})

test_that("show_knots silently ignores FP, linear, factor and linear-selected spline terms", {
  skip_if_not_installed("ggplot2")
  fit <- make_spline_fit()$fit
  expect_no_warning(plots <- plot(fit, terms = c("w", "g"), show_knots = TRUE))
  for (p in plots) expect_length(knot_layers(p), 0L)

  set.seed(22)
  d <- data.frame(x = runif(150, 0, 10))
  d$y <- 0.4 * d$x + rnorm(150, sd = 0.1)
  linear_fit <- mfp2(y ~ rcs(x, df = 4, select = 1, alpha = 0.01), data = d, select = 1, alpha = 0.01,
                     keep = "x", verbose = FALSE)
  expect_equal(linear_fit$spline_selected_df[["x"]], 1L)
  expect_null(mfp2:::get_knots(linear_fit, "x"))
  expect_no_warning(p <- plot(linear_fit, show_knots = TRUE))
  expect_length(knot_layers(p), 0L)
})

test_that("show_knots must be a single logical value", {
  skip_if_not_installed("ggplot2")
  fit <- make_spline_fit()$fit
  expect_error(plot(fit, terms = "a", show_knots = NA), "show_knots")
  expect_error(plot(fit, terms = "a", show_knots = c(TRUE, FALSE)), "show_knots")
})
