# Re-exports from the survival package.
#
# safesurvival's user-facing API takes Surv() objects on the LHS of its
# formulas, matching the survival package convention. We re-export Surv
# so that `library(safesurvival)` alone is enough to construct one --
# users do not need to also load `library(survival)`.
#
# Pattern: roxygen2 sees `package::name` as the only object in the block
# and bundles it (and any other re-exports) into a single reexports.Rd
# with no \usage section, so R CMD check does not demand documentation
# for arguments owned by the upstream package.

#' @importFrom survival Surv
#' @export
survival::Surv
