multinomial_offset_data <- function() {
  set.seed(2026)
  d <- data.frame(
    group = factor(rep(LETTERS[1:4], each = 60)),
    x = runif(240, 1, 5)
  )
  off <- cbind(
    B = rnorm(240, 0, 0.3),
    C = rnorm(240, 0, 0.5),
    D = rnorm(240, 0, 0.8)
  )
  list(data = d, offset = off, use = d$group != "D")
}

fit_multinomial_offset <- function(...) {
  mfp2(..., family = "multinomial", df = 1, keep = "x", verbose = FALSE)
}

test_that("subset keeps named reference-logit offset columns with their categories", {
  s <- multinomial_offset_data()
  fit_subset <- fit_multinomial_offset(
    group ~ x, data = s$data, subset = group != "D", offset = s$offset
  )
  fit_explicit <- fit_multinomial_offset(
    group ~ x, data = droplevels(s$data[s$use, , drop = FALSE]),
    offset = s$offset[s$use, c("B", "C"), drop = FALSE]
  )
  expect_equal(unname(fitted(fit_subset)), unname(fitted(fit_explicit)))
  expect_equal(coef(fit_subset), coef(fit_explicit))
})

test_that("subset keeps named class offset columns with their categories", {
  s <- multinomial_offset_data()
  class_offset <- cbind(A = 0.1, s$offset)
  fit_subset <- fit_multinomial_offset(
    group ~ x, data = s$data, subset = group != "D", offset = class_offset
  )
  fit_explicit <- fit_multinomial_offset(
    group ~ x, data = droplevels(s$data[s$use, , drop = FALSE]),
    offset = class_offset[s$use, c("A", "B", "C"), drop = FALSE]
  )
  expect_equal(unname(fitted(fit_subset)), unname(fitted(fit_explicit)))
})

test_that("subset that removes the reference category reads reference-logit names", {
  s <- multinomial_offset_data()
  keep <- s$data$group != "A"
  fit_subset <- fit_multinomial_offset(
    group ~ x, data = s$data, subset = group != "A", offset = s$offset
  )
  # Offsets relative to A are class offsets with A fixed at zero.
  fit_explicit <- fit_multinomial_offset(
    group ~ x, data = droplevels(s$data[keep, , drop = FALSE]),
    offset = s$offset[keep, c("B", "C", "D"), drop = FALSE]
  )
  expect_equal(unname(fitted(fit_subset)), unname(fitted(fit_explicit)))
})

test_that("subset that removes a category rejects an unnamed offset matrix", {
  s <- multinomial_offset_data()
  expect_error(
    fit_multinomial_offset(
      group ~ x, data = s$data, subset = group != "D",
      offset = unname(s$offset)
    ),
    "must have column names"
  )
})

test_that("multinomial offsets with wrong or partial column names are rejected", {
  s <- multinomial_offset_data()
  d3 <- droplevels(s$data[s$use, , drop = FALSE])
  off3 <- s$offset[s$use, , drop = FALSE]
  # Width C, with the reference name but not every category name.
  wrong <- off3
  colnames(wrong) <- c("A", "X", "C")
  expect_error(
    fit_multinomial_offset(group ~ x, data = d3, offset = wrong),
    "column names must match the response categories"
  )
  # Width C - 1, but one name is not a response category.
  partial <- off3[, c("B", "C")]
  colnames(partial) <- c("B", "X")
  expect_error(
    fit_multinomial_offset(group ~ x, data = d3, offset = partial),
    "column names must match the response categories"
  )
})

test_that("a named offset with the width of a class matrix is still read by name", {
  s <- multinomial_offset_data()
  d3 <- droplevels(s$data[s$use, , drop = FALSE])
  # Columns B, C, D have the width of an A, B, C class matrix. They are read
  # as reference-logit offsets for B and C, and the extra D column is ignored.
  fit_wide <- fit_multinomial_offset(
    group ~ x, data = d3, offset = s$offset[s$use, , drop = FALSE]
  )
  fit_exact <- fit_multinomial_offset(
    group ~ x, data = d3, offset = s$offset[s$use, c("B", "C"), drop = FALSE]
  )
  expect_equal(unname(fitted(fit_wide)), unname(fitted(fit_exact)))
})

test_that("named multinomial offsets are matched by name in any column order", {
  s <- multinomial_offset_data()
  d3 <- droplevels(s$data[s$use, , drop = FALSE])
  off2 <- s$offset[s$use, c("B", "C"), drop = FALSE]
  fit_ordered <- fit_multinomial_offset(group ~ x, data = d3, offset = off2)
  fit_reversed <- fit_multinomial_offset(
    group ~ x, data = d3, offset = off2[, c("C", "B"), drop = FALSE]
  )
  expect_equal(unname(fitted(fit_reversed)), unname(fitted(fit_ordered)))
})

test_that("prediction matches newoffset columns by name and rejects wrong names", {
  s <- multinomial_offset_data()
  d3 <- droplevels(s$data[s$use, , drop = FALSE])
  off2 <- s$offset[s$use, c("B", "C"), drop = FALSE]
  fit <- fit_multinomial_offset(group ~ x, data = d3, offset = off2)
  new <- d3[c(1, 61, 121), "x", drop = FALSE]
  newoff <- cbind(B = c(0.2, -0.1, 0.3), C = c(-0.4, 0.5, 0.1))

  ordered <- predict(fit, newdata = new, newoffset = newoff, type = "response")
  reversed <- predict(fit, newdata = new, newoffset = newoff[, c("C", "B")],
                      type = "response")
  with_extra <- predict(fit, newdata = new,
                        newoffset = cbind(newoff, D = 9), type = "response")
  expect_equal(reversed, ordered)
  expect_equal(with_extra, ordered)

  wrong <- cbind(B = newoff[, "B"], C = newoff[, "C"], D = 0)
  colnames(wrong) <- c("B", "C", "D")
  expect_error(
    predict(fit, newdata = new, newoffset = wrong[, c("C", "D")],
            type = "response"),
    "column names must match the response categories"
  )
})
