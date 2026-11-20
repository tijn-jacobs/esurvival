# Compare the current working tree of esurvival against an earlier commit.
#
# Run from the repository root, e.g. in RStudio:
#     source("dev/compare-implementations.R")
#
# Both versions are installed into temporary libraries (your own library is
# not touched) and each runs the same set of fits in a fresh R process, as
# two versions of one package cannot be loaded in the same session. For each
# fit the script reports the largest relative difference of every numeric
# output, the run time of both versions and the speed-up.
#
# Requirements: git on the PATH, the callr package (installed with testthat)
# and a compiler toolchain (the same one used to build the package).

# ---- Settings ---------------------------------------------------------------

# The reference version: the commit before the speed-ups. Change it to
# compare against another commit, branch or tag.
ref <- "64a472b"

# Outputs that differ by more than this relative tolerance are flagged. The
# prequential estimate is now solved exactly instead of to the 1.2e-4
# tolerance of Brent's method, so differences of order 1e-5 are expected
# there; every other weight should agree to about 1e-12.
tol <- 1e-3

# ---- Install both versions ----------------------------------------------------

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION", "Package")[1, 1] == "esurvival")
if (!requireNamespace("callr", quietly = TRUE)) stop("Please install the callr package.")

work <- file.path(tempdir(), "esurvival-compare")
unlink(work, recursive = TRUE)
dir.create(work)
r_bin <- file.path(R.home("bin"), "R")

install_from <- function(src, lib) {
  dir.create(lib, showWarnings = FALSE)
  out <- system2(r_bin, c("CMD", "INSTALL", "--no-docs", "--no-multiarch",
                          "-l", shQuote(lib), shQuote(src)),
                 stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0) {
    cat(out, sep = "\n")
    stop("Installing ", src, " failed.")
  }
}

message("Installing the reference version (", ref, ") ...")
old_src <- file.path(work, "old-src")
dir.create(old_src)
tarball <- file.path(work, "old.tar")
if (system2("git", c("archive", "--format=tar", "-o", shQuote(tarball), ref)) != 0) {
  stop("`git archive ", ref, "` failed; is `ref` a valid commit?")
}
utils::untar(tarball, exdir = old_src)
old_lib <- file.path(work, "lib-old")
install_from(old_src, old_lib)

message("Installing the current working tree ...")
new_src <- file.path(work, "new-src")
dir.create(new_src)
# Copy the tracked files as they are now (with uncommitted changes), but not
# compiled objects in src/.
files <- system2("git", c("ls-files"), stdout = TRUE)
files <- files[file.exists(files) & !grepl("\\.(o|so|dll)$", files)]
for (f in files) {
  dir.create(file.path(new_src, dirname(f)), recursive = TRUE, showWarnings = FALSE)
  file.copy(f, file.path(new_src, f))
}
new_lib <- file.path(work, "lib-new")
install_from(new_src, new_lib)

# ---- The fits -----------------------------------------------------------------
#
# This function runs in a separate R process with one of the two versions
# first on the library path. It returns, per scenario, the numeric columns of
# fit$events, the admissibility flag and the run time.

run_scenarios <- function() {
  suppressPackageStartupMessages({
    library(esurvival)
    library(survival)
  })

  sim <- function(n, ties = FALSE, seed = 1) {
    set.seed(seed)
    g <- rep(1:2, each = n / 2)
    t <- rexp(n, ifelse(g == 1, 1, 0.7))
    if (ties) t <- ceiling(t * 20) / 20
    cens <- runif(n, 0, 3)
    data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
               arm = factor(g, labels = c("A", "B")))
  }
  data <- list(
    small      = sim(200, seed = 1),
    small_ties = sim(200, ties = TRUE, seed = 2),
    medium     = sim(2000, seed = 3),
    ties       = sim(2000, ties = TRUE, seed = 4),
    large      = sim(20000, seed = 5),
    vitamineD  = esurvival::vitamineD
  )

  # A copy of hr_waning that is not identical() to it, so that it takes the
  # general R path; compared below with the built-in C++ path.
  my_waning <- function(t, t1, t2, theta) hr_waning(t, t1, t2, theta)
  waning_grid <- expand.grid(t1 = seq(0, 2, 0.25), t2 = seq(0, 2, 0.25),
                             theta = c(0.5, 0.7, 0.9))
  waning_grid <- waning_grid[waning_grid$t1 <= waning_grid$t2 & waning_grid$t2 > 0, ]

  logrank_fun <- function(state) state$Y1 * state$Y2 / (state$Y1 + state$Y2)

  weights <- list(
    logrank            = weight_logrank(),
    av_logrank_0.7     = weight_av_logrank(theta = 0.7),
    prequential        = weight_av_logrank(),
    prequential_onset  = weight_av_logrank(t0 = 0.5),
    prequential_onesided = weight_av_logrank(theta_range = c(0, 1)),
    tvp                = weight_tvp(L = 3),
    tvp_many_h         = weight_tvp(h = c(0.1, 0.2, 0.5, 1, 2, 5, 10, Inf)),
    tvp_onset          = weight_tvp(L = 3, t0 = 0.5),
    oracle_ph          = weight_oracle(hr_ph, list(theta = prior_lognormal(0, 1, n = 9))),
    oracle_delayed     = weight_oracle(hr_delayed, list(t0 = c(0.25, 0.5, 1),
                                                        theta = c(0.5, 0.7, 0.9))),
    oracle_crossing    = weight_oracle(hr_crossing, list(t_star = c(0.5, 1, 1.5),
                                                         gamma = c(-0.5, 0.5))),
    oracle_waning      = weight_oracle(hr_waning, waning_grid),
    oracle_waning_Rpath = weight_oracle(my_waning, waning_grid),
    oracle_loglinear   = weight_oracle(hr_loglinear, list(beta0 = c(-0.5, 0),
                                                          beta1 = c(-0.2, 0, 0.2))),
    oracle_piecewise   = weight_oracle(hr_piecewise(2), list(cut1 = c(0.5, 1),
                                                             theta1 = c(0.6, 1),
                                                             theta2 = c(0.6, 1))),
    mixture            = weight_mixture("logrank", weight_tvp(L = 3)),
    user_vectorised    = weight_function(logrank_fun, vectorised = TRUE),
    user_loop          = weight_function(logrank_fun)
  )

  # The R-loop user weight is slow by design; keep it to the small data.
  skip <- function(w, d) w == "user_loop" && !d %in% c("small", "small_ties")

  out <- list()
  for (d in names(data)) {
    for (w in names(weights)) {
      if (skip(w, d)) next
      time <- system.time(
        fit <- esurvdiff(Surv(time, status) ~ arm, data = data[[d]], weight = weights[[w]])
      )[["elapsed"]]
      ev <- fit$events
      out[[paste(d, w, sep = " | ")]] <- list(
        data = d, weight = w, time = time, admissible = fit$admissible,
        events = ev[vapply(ev, is.numeric, logical(1))],
        e_final = fit$e_final, p_value = fit$p_value
      )
    }
  }
  out
}

run_with <- function(lib) {
  callr::r(run_scenarios, libpath = c(lib, .libPaths()), show = FALSE)
}

message("Running the fits with the reference version ...")
old <- run_with(old_lib)
message("Running the fits with the current version ...")
new <- run_with(new_lib)

# ---- Compare --------------------------------------------------------------------

# Largest relative difference over all numeric outputs of one fit. Values
# near zero are compared on the absolute scale (the denominator is at least
# one), and matching NA / Inf entries count as equal.
max_rel_diff <- function(a, b) {
  a <- unlist(a, use.names = FALSE)
  b <- unlist(b, use.names = FALSE)
  if (length(a) != length(b)) return(Inf)
  same <- (is.na(a) & is.na(b)) | (is.infinite(a) & is.infinite(b) & a == b)
  if (any(xor(is.na(a), is.na(b)))) return(Inf)
  ok <- !same
  if (!any(ok)) return(0)
  max(abs(a[ok] - b[ok]) / pmax(1, abs(a[ok]), abs(b[ok])))
}

# E-values and p-values are compared on the log scale: E(t) is a product over
# all events, so tiny per-event differences (e.g. in the prequential estimate)
# add up in E itself but stay tiny in log E, the scale that matters for the
# test (log E of 212 against 212.001 is no difference in evidence).
outputs <- function(x) {
  ev <- x$events
  ev$e_value <- log(ev$e_value)
  c(ev, log_e_final = log(x$e_final), log_p_value = log(x$p_value))
}

keys <- names(old)
res <- data.frame(
  data       = vapply(old[keys], `[[`, "", "data"),
  weight     = vapply(old[keys], `[[`, "", "weight"),
  max_rel_diff = vapply(keys, function(k) max_rel_diff(outputs(old[[k]]), outputs(new[[k]])),
                        numeric(1)),
  admissible_same = vapply(keys, function(k) identical(old[[k]]$admissible,
                                                      new[[k]]$admissible), logical(1)),
  time_old   = vapply(old[keys], `[[`, 0, "time"),
  time_new   = vapply(new[keys], `[[`, 0, "time"),
  row.names  = NULL
)
res$speedup <- ifelse(res$time_new > 0, res$time_old / res$time_new, NA)
res$ok      <- res$max_rel_diff <= tol & res$admissible_same

# Within the new version: the built-in C++ hazard ratio against the same
# hazard ratio through the R path.
internal <- vapply(unique(res$data), function(d) {
  max_rel_diff(new[[paste(d, "oracle_waning", sep = " | ")]]$events,
               new[[paste(d, "oracle_waning_Rpath", sep = " | ")]]$events)
}, numeric(1))

show <- data.frame(
  data     = res$data,
  weight   = res$weight,
  rel_diff = formatC(res$max_rel_diff, format = "e", digits = 1),
  old_s    = sprintf("%.3f", res$time_old),
  new_s    = sprintf("%.3f", res$time_new),
  speedup  = ifelse(res$time_old < 0.05, "-", sprintf("%.1fx", res$speedup)),
  ok       = ifelse(res$ok, "ok", "DIFF")
)
cat("\nCurrent working tree against", ref, "(relative tolerance", tol, ")\n",
    "rel_diff: largest relative difference over all outputs of the fit\n",
    "speedup: shown for fits that took at least 0.05 s with the old version\n\n")
print(show, row.names = FALSE, right = FALSE)

cat("\nBuilt-in hr_waning (C++) against the same hazard ratio through R, current version:\n")
print(formatC(internal, format = "e", digits = 1), quote = FALSE)

if (all(res$ok) && all(internal <= tol)) {
  cat("\nAll", nrow(res), "fits agree within the tolerance.\n")
} else {
  cat("\nDIFFERENCES ABOVE THE TOLERANCE:\n")
  print(res[!res$ok, c("data", "weight", "max_rel_diff", "admissible_same")], row.names = FALSE)
}
invisible(res)
