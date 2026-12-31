formula_offset_factor_fit <- function() {
  set.seed(2026)
  d <- data.frame(g = rep(1:3, each = 35), o = rnorm(105))
  d$y <- c(0, 1, -0.5)[d$g] + d$o + rnorm(nrow(d), sd = 0.2)
  fit <- mfp2(y ~ factor(g) + offset(o), data = d, keep = "g", verbose = FALSE)
  list(fit = fit, new = d[c(1L, 36L, 71L), c("g", "o")])
}

test_that("term predictions do not require the formula offset variable", {
  s <- formula_offset_factor_fit()
  with_offset <- predict(s$fit, newdata = s$new, type = "terms", terms = "g",
                         terms_seq = "data")
  without_offset <- predict(s$fit, newdata = s$new["g"], type = "terms",
                            terms = "g", terms_seq = "data")
  expect_equal(without_offset, with_offset)
})

test_that("whole-model prediction from raw factor values adds the formula offset once", {
  s <- formula_offset_factor_fit()
  with_offset <- predict(s$fit, newdata = s$new)
  zero_offset <- predict(s$fit, newdata = s$new, newoffset = rep(0, 3))
  expect_equal(unname(with_offset - zero_offset), s$new$o)
})

test_that("explicit newoffset works when the formula offset variable is absent", {
  s <- formula_offset_factor_fit()
  expected <- predict(s$fit, newdata = s$new)
  explicit <- predict(s$fit, newdata = s$new["g"], newoffset = s$new$o)
  expect_equal(explicit, expected)
  expect_error(predict(s$fit, newdata = s$new["g"]), "o")
})

test_that("removing a formula offset keeps the other stored terms intact", {
  d <- data.frame(g = factor(c("a", "b", "c")), o = 1:3, x = c(1, 2, 4))
  terms_object <- stats::delete.response(stats::terms(stats::model.frame(
    ~ offset(o) + g + poly(x, 2), data = d
  )))
  dropped <- mfp2:::drop_formula_terms_offset(terms_object)
  expect_null(attr(dropped, "offset"))
  expect_identical(attr(dropped, "term.labels"), attr(terms_object, "term.labels"))
  expect_false("o" %in% all.vars(dropped))
  predvars <- vapply(as.list(attr(dropped, "predvars"))[-1L],
                     function(e) paste(deparse(e), collapse = ""), "")
  expect_length(predvars, 2L)
  expect_identical(predvars[[1L]], "g")
  expect_match(predvars[[2L]], "^poly\\(x, 2, coefs = ")
  expect_identical(rownames(attr(dropped, "factors")), c("g", "poly(x, 2)"))
})
