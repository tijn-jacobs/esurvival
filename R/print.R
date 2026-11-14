#' Print method for `esurvdiff` objects
#'
#' @param x An object of class `"esurvdiff"`.
#' @param digits The number of significant digits.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#' @importFrom stats setNames
#' @export
print.esurvdiff <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Two-sample test martingale for survival data\n")
  cat("Call: ", paste(deparse(x$call), collapse = "\n      "), "\n\n", sep = "")

  events_per_group <- setNames(
    as.integer(c(sum(x$events$d1), sum(x$events$d2))), names(x$n))
  group_width <- max(20L, max(nchar(names(x$n))) + 2L)

  cat("Groups:\n")
  cat(sprintf(paste0("  %-", group_width, "s %5s %8s\n"),
              "", "N", "Observed"))
  for (lev in names(x$n)) {
    cat(sprintf(paste0("  %-", group_width, "s %5d %8d\n"),
                lev, x$n[[lev]], events_per_group[[lev]]))
  }
  cat("Total events: ", sum(events_per_group),
      " at ", nrow(x$events), " distinct times\n", sep = "")
  cat("Weight:       ", x$weight_label, "\n\n", sep = "")

  cat(sprintf("Running supremum     sup_t E(t) = %s   at t = %s\n",
              format(x$e_supremum, digits = digits),
              format(x$e_supremum_time, digits = digits)))
  cat(sprintf("Terminal e-value     E(infinity) = %s\n",
              format(x$e_final, digits = digits)))

  cat(sprintf("p-value              1/sup_t E(t) = %s\n",
              format(x$p_value, digits = digits)))

  if (!x$admissible) {
    cat("\nWarning: the weight left [-Y1, Y2] at some event. The factors there were ",
        "set to machine epsilon,\nso the process is not a test martingale and ",
        "the p-value is not valid.\n", sep = "")
  }

  invisible(x)
}
