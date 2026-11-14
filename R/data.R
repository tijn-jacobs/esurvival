#' Vitamin D trial with death from cancer and from other causes
#'
#' Synthetic data modelled on the VITAL trial, a randomised, placebo-controlled
#' trial of daily vitamin D and marine omega-3 fatty acids in 25,871 adults in
#' the United States (Caldeira et al., 2023). The data match the trial in size,
#' follow-up and number of deaths, but contain no data of trial participants.
#' In the synthetic data, vitamin D lowers the hazard of death from cancer only
#' after a few years.
#'
#' To analyse death from cancer, censor the deaths from other causes:
#' `Surv(time, status == 1)`.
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
#' Caldeira, D., Nogueira-Garcia, B., Abreu, A., et al. (2023). Fish intake
#'   and risk of cardiovascular events: an analysis of the VITAL cohort.
#'   *European Journal of Clinical Nutrition* 77:400-404.
#'   <https://doi.org/10.1038/s41430-022-01244-w>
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
"vitamineD"
