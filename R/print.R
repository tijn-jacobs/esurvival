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

  if (is.null(x$cause)) {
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
  } else {
    .print_causes(x)
  }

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


# Null hypothesis, events per group and cause, and weights of a fit with
# competing risks.
.print_causes <- function(x) {
  cs <- x$cause
  cat("Null hypothesis: equal cause-specific hazards for ",
      paste(cs, collapse = ", "),
      if (length(cs) > 1L && length(cs) == length(x$causes)) " (all causes)",
      "\n\n", sep = "")

  # Events per group (rows) and tested cause (columns).
  obs <- vapply(cs, function(k) {
    ev <- x$events[x$events$cause == k, , drop = FALSE]
    as.integer(c(sum(ev$d1), sum(ev$d2)))
  }, integer(2))
  obs <- matrix(obs, nrow = 2L)
  group_width <- max(20L, max(nchar(names(x$n))) + 2L)
  col_width   <- pmax(8L, nchar(cs))
  cells <- function(v) {
    paste(mapply(function(a, w) formatC(a, width = w), v, col_width), collapse = " ")
  }

  cat("Groups:\n")
  cat(sprintf(paste0("  %-", group_width, "s %5s %s\n"), "", "N", cells(cs)))
  for (j in 1:2) {
    cat(sprintf(paste0("  %-", group_width, "s %5d %s\n"),
                names(x$n)[j], x$n[[j]], cells(obs[j, ])))
  }
  cat("Total events: ", sum(obs), " at ", length(unique(x$events$t)),
      " distinct times\n", sep = "")
  if (!is.null(x$competing) && nrow(x$competing) > 0L) {
    n_other <- table(x$competing$cause)
    cat("Not tested:   ", paste0(names(n_other), " (", n_other, " events)", collapse = ", "),
        "\n", sep = "")
  }
  labels <- x$per_cause$weight_label
  if (length(cs) == 1L) {
    cat("Weight:       ", labels, "\n\n", sep = "")
  } else {
    cat("Weights:\n")
    cat(sprintf(paste0("  %-", max(nchar(cs)), "s  %s\n"), cs, labels), sep = "")
    cat("\n")
  }
}
