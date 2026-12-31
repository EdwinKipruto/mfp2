#' Select a restricted cubic spline term
#'
#' Runs `select_spline_step()` with candidates linear and RCS with
#' `2, ..., max_df` columns. The basis in `x` was built with nested knot sets
#' (`rcs_knot_sets()`), so each candidate is a column prefix.
#' @param args Arguments prepared by `find_best_fp_step()`.
#' @param max_df Maximum number of spline columns.
#' @return The result of `select_spline_step()`: selected spline df, spike
#'   decision, candidate metrics, and adjustment-cache metadata.
#' @keywords internal
#' @noRd
select_rcs_step <- function(args, max_df) {
  select_spline_step(args, max_df, seq_len(max_df))
}
