#' Vitamin D trial with death from cancer and from other causes
#'
#' Synthetic data modelled on the VITAL trial, a randomised, placebo-controlled
#' trial of daily vitamin D and marine omega-3 fatty acids in 25,871 adults in
#' the United States (Manson et al., 2019). The data match the trial in size,
#' follow-up and number of deaths, but contain no data of trial participants.
#' In the synthetic data, vitamin D lowers the hazard of death from cancer only
#' after a few years.
#'
#' Death from cancer and death from another cause are competing risks. To
#' test the hazard of death from cancer, censor the deaths from other causes,
#' `Surv(time, status == 1)`, or give the status as a factor and choose the
#' cause with `cause` in [esurvdiff()]. Both give the same test. With the
#' factor status, `esurvdiff()` can also test both causes together.
#'
#' @format A data frame with 25,871 rows and 3 columns:
#' \describe{
#'   \item{`time`}{Time from randomisation to death or the end of follow-up,
#'     in years.}
#'   \item{`status`}{Event indicator: `0` alive at the end of follow-up, `1`
#'     death from cancer, `2` death from another cause.}
#'   \item{`arm`}{Treatment arm, a factor with levels `"placebo"` and
#'     `"vitamin D"`.}
#' }
#'
#' @references
#' Manson, J. E., Cook, N. R., Lee, I.-M., Christen, W., Bassuk, S. S.,
#'   Mora, S., et al. (2019). Vitamin D supplements and prevention of cancer
#'   and cardiovascular disease. *The New England Journal of Medicine*
#'   380:33-44. <https://doi.org/10.1056/NEJMoa1809944>
#'
#' @examples
#' table(vitamineD$arm, vitamineD$status)
#'
#' fit <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitamineD,
#'                  weight = weight_delayed(t0 = c(2, 3, 4)))
#' fit
#'
#' # Cumulative hazards of death from cancer
#' plot(fit, type = "na")
#'
#' # The same test, with the status as a factor
#' vd <- vitamineD
#' vd$event <- factor(vd$status, 0:2, c("censored", "cancer", "other"))
#' esurvdiff(Surv(time, event) ~ arm, data = vd, cause = "cancer",
#'           weight = weight_delayed(t0 = c(2, 3, 4)))
#'
#' @seealso `demo("vitamineD", package = "esurvival")` for the data analysis of
#'   De Roos and Jacobs (2026) on these data.
"vitamineD"
