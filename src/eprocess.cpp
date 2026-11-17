// Doleans-Dade e-process recursion for two-sample survival data.
//
// Mirrors the R reference implementation in .compute_eprocess_R()
// (R/esurvdiff.R). Built-in weights are dispatched inline by an integer
// kind so the whole loop stays inside C++; user-supplied R-function
// weights are handled on the R side via the callback path.
//
// Convention: group 1 = first factor level, group 2 = second.
// At each event the one-event factor is
//     1 + W / Y1    if the failing subject is in group 1
//     1 - W / Y2    if the failing subject is in group 2
// with admissibility -Y1 <= W <= Y2 keeping every factor non-negative.
//
// Ties: the d1 + d2 events at one time are processed in a uniformly random
// order with the risk set reduced after each event, and the product of the
// one-event factors is averaged over all orders. The average is computed
// exactly by a backward recursion over the lattice of partial counts.
//
// Hazard-ratio convention: theta = alpha_2 / alpha_1, the hazard of group 2
// over group 1, as in the paper. The oracle weight at theta is
//     W = (1 - theta) Y1 Y2 / (Y1 + theta Y2),
// the Doleans-Dade form of the Cox partial-likelihood ratio at theta against
// theta = 1. A fixed theta (kind 1) gives the AV log-rank weight; the plug-in
// kinds 3 and 4 estimate theta from the past and hold it fixed within a tie
// block.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {

// Value 2 belonged to the retired adaptive weight; the numbers are kept stable.
enum WeightKind {
    WkLogrank              = 0,
    WkAvLogrank            = 1,
    WkAvLogrankPrequential = 3,
    WkTimeVaryingPrequential         = 4
};

// Log-rank weight, or the oracle weight at hazard ratio theta.
inline double weight_value(bool logrank, double y1, double y2, double theta) {
    if (logrank) return y1 * y2 / (y1 + y2);
    return (1.0 - theta) * y1 * y2 / (y1 + theta * y2);
}

// Hazard ratio restricted to [lo, hi], e.g. hi = 1 for a one-sided test
// against a lower hazard in group 2.
inline double clip_theta(double theta, double lo, double hi) {
    return std::min(std::max(theta, lo), hi);
}

// -------- Averaged factor of one block of tied events ---------------------
//
// U(k1, k2) is the average, over a uniformly random order of the tied
// events still to be processed when k1 group-1 and k2 group-2 events are
// done, of the product of the remaining one-event factors. The next label
// is group 1 with probability (d1 - k1) / (d - k1 - k2). Risk sets at a
// lattice point are those of the tie-broken sequence. Returns U(0, 0); W0
// receives the weight at the block start.

inline double block_factor(int Y1, int Y2, int d1, int d2,
                           bool logrank, double theta,
                           double& W0, bool& admissible) {
    const int d  = d1 + d2;
    const int n2 = d2 + 1;
    const double eps = std::numeric_limits<double>::epsilon();

    std::vector<double> U(static_cast<size_t>(d1 + 1) * n2, 1.0);

    W0 = 0.0;
    for (int k1 = d1; k1 >= 0; --k1) {
        for (int k2 = d2; k2 >= 0; --k2) {
            if (k1 == d1 && k2 == d2) continue;
            const int y1 = Y1 - k1;
            const int y2 = Y2 - k2;
            if (y1 == 0 || y2 == 0) continue;   // one arm exhausted: remaining factors are 1

            const double W = weight_value(logrank, y1, y2, theta);

            double tot = 0.0;
            if (k1 < d1) {
                double f = 1.0 + W / static_cast<double>(y1);
                if (f <= 0.0) {
                    admissible = false;
                    f = eps;
                }
                tot += (d1 - k1) * f * U[static_cast<size_t>(k1 + 1) * n2 + k2];
            }
            if (k2 < d2) {
                double f = 1.0 - W / static_cast<double>(y2);
                if (f <= 0.0) {
                    admissible = false;
                    f = eps;
                }
                tot += (d2 - k2) * f * U[static_cast<size_t>(k1) * n2 + (k2 + 1)];
            }
            U[static_cast<size_t>(k1) * n2 + k2] = tot / (d - k1 - k2);
            if (k1 == 0 && k2 == 0) W0 = W;
        }
    }
    return U[0];
}

// -------- Prequential AV-logrank: smoothed-MLE helpers ---------------------
//
// theta = alpha_2 / alpha_1 throughout, which is also the convention of
// ter Schure et al. (2024).
//
// Cox partial log-likelihood at hazard ratio theta, summed over the
// distinct event times k_start, ..., k - 1 (k_start > 0 for an estimate
// from the events after an onset). With d1[i], d2[i] events at risk sets
// Y1[i], Y2[i] and p(theta; g, Y1, Y2) = theta^g / (Y1 + theta * Y2),
// tied events enter through the Breslow form
//     sum_i [d2_i * log(theta) - (d1_i + d2_i) * log(Y1_i + theta * Y2_i)],
// which is the exact partial likelihood when there are no ties.

inline double partial_loglik_preq(double theta, int k_start, int k,
                                  const IntegerVector& d1,
                                  const IntegerVector& d2,
                                  const IntegerVector& Y1,
                                  const IntegerVector& Y2) {
    double s = 0.0;
    const double lt = std::log(theta);
    for (int i = k_start; i < k; ++i) {
        s += d2[i] * lt
           - (d1[i] + d2[i]) * std::log(static_cast<double>(Y1[i]) + theta * Y2[i]);
    }
    return s;
}

// Smoothing-prior log-factor from eq. (3.7) of ter Schure et al. (2024).
// yA0, yB0 are the initial risk-set sizes: the risk sets at the first event
// time, or at the first event time after the onset.
inline double log_smoothing_prior_preq(double theta, int yA0, int yB0) {
    return std::log(theta)
         - std::log(static_cast<double>(yA0) + 1.0 + theta * (yB0 + 1.0))
         - std::log(static_cast<double>(yA0) + theta * (yB0 + 1.0));
}

// Brent's method for minimising a 1D function on [ax, bx].
//
// Algorithm reference: R. P. Brent (1973), Algorithms for Minimization
// Without Derivatives, Chapter 5. The algorithm itself is in the public
// domain; this is a clean reimplementation following the textbook
// description and not a port of any existing GPL-licensed code.
//
// Maintains three candidate points x (best), w (second best), v (third)
// inside the bracket [a, b]. At each step it tries a parabolic
// interpolation through (v, w, x) and accepts the proposed step only if
// it stays comfortably inside the bracket and is no larger than half
// the step taken two iterations ago; otherwise it falls back to a
// golden-section step. Convergence is super-linear near a smooth
// concave optimum (~6-10 iterations) and never worse than golden
// section in the worst case.
inline double brent_min(double ax, double bx,
                        double (*f)(double, void*),
                        void* info, double tol) {
    const double C = 0.5 * (3.0 - std::sqrt(5.0));   // ~ 0.381966
    const double sqrt_eps =
        std::sqrt(std::numeric_limits<double>::epsilon());

    double a = ax, b = bx;
    double x = a + C * (b - a);
    double w = x, v = x;
    double fx = f(x, info), fw = fx, fv = fx;
    double d = 0.0, e = 0.0;  // current step, step two iterations ago

    const int max_iter = 100;
    for (int iter = 0; iter < max_iter; ++iter) {
        const double xm   = 0.5 * (a + b);
        const double tol1 = tol * std::abs(x) + sqrt_eps;
        const double tol2 = 2.0 * tol1;

        // Brent's bracket-shrink convergence test.
        if (std::abs(x - xm) <= tol2 - 0.5 * (b - a)) {
            return x;
        }

        if (std::abs(e) > tol1) {
            // Try a parabola through (v, fv), (w, fw), (x, fx). The
            // step from x is d = p / q after the sign normalisation
            // that makes q > 0.
            double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            else         q = -q;

            const double etemp = e;
            e = d;

            // Acceptance: step must be smaller than half the
            // step-two-back and must keep u inside (a, b).
            if (std::abs(p) >= std::abs(0.5 * q * etemp) ||
                p <= q * (a - x) ||
                p >= q * (b - x)) {
                e = (x >= xm) ? (a - x) : (b - x);
                d = C * e;
            } else {
                d = p / q;
                const double u_proposed = x + d;
                if (u_proposed - a < tol2 || b - u_proposed < tol2) {
                    d = (xm - x >= 0.0) ? tol1 : -tol1;
                }
            }
        } else {
            // No useful history: golden section.
            e = (x >= xm) ? (a - x) : (b - x);
            d = C * e;
        }

        // Ensure |step| >= tol1 so we don't stall against the tolerance.
        const double u = (std::abs(d) >= tol1)
            ? (x + d)
            : (d > 0.0 ? x + tol1 : x - tol1);
        const double fu = f(u, info);

        // Update bracket and {x, w, v} according to fu vs fx.
        if (fu <= fx) {
            if (u >= x) a = x; else b = x;
            v = w;  fv = fw;
            w = x;  fw = fx;
            x = u;  fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) {
                v = w;  fv = fw;
                w = u;  fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u;  fv = fu;
            }
        }
    }

    // Fall-through (smooth concave objectives never reach here at
    // tol = 1.22e-4 -- guards against pathological inputs).
    return x;
}

// Packed pointer-bundle handed to brent_min's objective callback.
struct MlePrequentialData {
    int k_start;
    int k;
    IntegerVector const* d1;
    IntegerVector const* d2;
    IntegerVector const* Y1;
    IntegerVector const* Y2;
    int yA0;
    int yB0;
};

// Brent minimises, so we return the *negated* log-likelihood.
inline double neg_mle_objective_preq(double log_theta, void* info) {
    MlePrequentialData const* d =
        static_cast<MlePrequentialData const*>(info);
    const double theta = std::exp(log_theta);
    return -(log_smoothing_prior_preq(theta, d->yA0, d->yB0)
           + partial_loglik_preq(theta, d->k_start, d->k,
                                 *(d->d1), *(d->d2), *(d->Y1), *(d->Y2)));
}

// Maximise (smoothing prior + partial log-likelihood) over log(theta)
// on [-6, 6] using our own Brent's method. The default tolerance
// matches R's optimize() default, .Machine$double.eps^0.25 ~= 1.22e-4.
inline double smoothed_mle_log_theta(int k_start, int k,
                                     IntegerVector const& d1,
                                     IntegerVector const& d2,
                                     IntegerVector const& Y1,
                                     IntegerVector const& Y2,
                                     int yA0, int yB0,
                                     double tol = 1.22e-4) {
    MlePrequentialData data{k_start, k, &d1, &d2, &Y1, &Y2, yA0, yB0};
    return brent_min(-6.0, 6.0,
                     &neg_mle_objective_preq, &data, tol);
}

// -------- Time-varying prequential (TVP) estimator --------------------
//
// For each window width h[j] the state holds the running discounted sums
// S1[j], S2[j] and the log e-process of that component. Before each
// distinct event time the sums are discounted by exp(-(t_k - t_{k-1}) / h)
// (a factor 1 for h = Inf), and the component estimate is
//     theta_j = (a + S2[j]) / (a + S1[j]),
// the hazard ratio alpha_2 / alpha_1 with shrinkage constant a. After the
// block the sums receive the terms of the 2 x 2 table at that time, d2 (Y1 - d1) / Y and d1 (Y2 - d2) / Y, which reduce to p0 and
// 1 - p0 for a single event. The reported e-process is the average of the
// component e-processes (the mixture with uniform weights over the grid),
// whose block factor is the evidence-weighted average of the component
// factors; W is the evidence-weighted average of the component weights.

struct TvpState {
    std::vector<double> h;
    double a;
    std::vector<double> S1, S2, log_e;

    TvpState(const NumericVector& h_in, double a_in)
        : h(h_in.begin(), h_in.end()), a(a_in),
          S1(h_in.size(), 0.0), S2(h_in.size(), 0.0), log_e(h_in.size(), 0.0) {}

    void discount(double dt) {
        for (size_t j = 0; j < h.size(); ++j) {
            const double f = std::exp(-dt / h[j]);
            S1[j] *= f;
            S2[j] *= f;
        }
    }

    // Posterior (evidence) weights of the components at the block start.
    void weights(std::vector<double>& w) const {
        const double m = *std::max_element(log_e.begin(), log_e.end());
        double tot = 0.0;
        for (size_t j = 0; j < h.size(); ++j) {
            w[j] = std::exp(log_e[j] - m);
            tot += w[j];
        }
        for (size_t j = 0; j < h.size(); ++j) w[j] /= tot;
    }

    double theta(size_t j) const { return (a + S2[j]) / (a + S1[j]); }

    void update(int Y1, int Y2, int d1, int d2) {
        const double Y = static_cast<double>(Y1 + Y2);
        for (size_t j = 0; j < h.size(); ++j) {
            S2[j] += d2 * (Y1 - d1) / Y;
            S1[j] += d1 * (Y2 - d2) / Y;
        }
    }
};

// -------- Oracle weights: mixture over components with known theta(t) ------
//
// theta is a K x C column-major matrix: theta[k + K * b] is the hazard ratio
// of component b at the k-th distinct event time. Component b is the oracle
// e-process at these hazard ratios and w[b] its prior weight. The function
// writes log sum_b w[b] E_b(t_k) to log_e and the evidence-weighted mean of
// the component weights at the start of each time to W_mix. R combines
// chunks of components from these two quantities. If comp_log_e is given,
// it receives the K x C matrix of the component paths log E_b(t_k).

void oracle_mixture(int K, int C,
                    const int* Y1, const int* Y2, const int* d1, const int* d2,
                    const double* theta, const double* w,
                    double* log_e, double* W_mix, bool& admissible,
                    double* comp_log_e = nullptr) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    std::vector<double> lw(C), f(C), Wb(C), lc(C, 0.0);
    for (int b = 0; b < C; ++b) lw[b] = std::log(w[b]);

    for (int k = 0; k < K; ++k) {
        double m = neg_inf;
        for (int b = 0; b < C; ++b) m = std::max(m, lw[b]);

        double num = 0.0, den = 0.0;
        for (int b = 0; b < C; ++b) {
            f[b] = block_factor(Y1[k], Y2[k], d1[k], d2[k], false,
                                theta[static_cast<size_t>(K) * b + k], Wb[b], admissible);
            if (m > neg_inf) {
                const double p = std::exp(lw[b] - m);
                num += p * Wb[b];
                den += p;
            }
        }
        W_mix[k] = den > 0.0 ? num / den : 0.0;

        double m2 = neg_inf;
        for (int b = 0; b < C; ++b) {
            lw[b] += std::log(f[b]);
            m2 = std::max(m2, lw[b]);
            if (comp_log_e != nullptr) {
                lc[b] += std::log(f[b]);
                comp_log_e[static_cast<size_t>(K) * b + k] = lc[b];
            }
        }
        double s = 0.0;
        if (m2 > neg_inf) {
            for (int b = 0; b < C; ++b) s += std::exp(lw[b] - m2);
        }
        log_e[k] = m2 > neg_inf ? m2 + std::log(s) : neg_inf;
    }
}

} // namespace

// [[Rcpp::export]]
List oracle_mixture_cpp(IntegerVector Y1,
                        IntegerVector Y2,
                        IntegerVector d1,
                        IntegerVector d2,
                        NumericMatrix theta,
                        NumericVector w,
                        bool keep = false) {
    const int K = Y1.size();
    const int C = theta.ncol();
    if (Y2.size() != K || d1.size() != K || d2.size() != K || theta.nrow() != K) {
        stop("oracle_mixture_cpp: Y1, Y2, d1, d2 and the rows of theta must have the same length.");
    }
    if (w.size() != C) stop("oracle_mixture_cpp: `w` needs one weight per column of `theta`.");
    for (int b = 0; b < C; ++b) {
        if (!(w[b] >= 0.0)) stop("oracle_mixture_cpp: the weights must be nonnegative.");
    }
    for (R_xlen_t i = 0; i < theta.size(); ++i) {
        if (!(theta[i] > 0.0) || !std::isfinite(theta[i])) {
            stop("oracle_mixture_cpp: every hazard ratio must be positive and finite.");
        }
    }

    NumericVector log_e(K), W_mix(K);
    NumericMatrix comp(keep ? K : 0, keep ? C : 0);
    bool admissible = true;
    oracle_mixture(K, C, Y1.begin(), Y2.begin(), d1.begin(), d2.begin(),
                   theta.begin(), w.begin(), log_e.begin(), W_mix.begin(), admissible,
                   keep ? comp.begin() : nullptr);

    return List::create(
        _["log_e"]      = log_e,
        _["W"]          = W_mix,
        _["admissible"] = admissible,
        _["components"] = comp
    );
}

// [[Rcpp::export]]
List compute_eprocess_cpp(NumericVector t,
                          IntegerVector Y1,
                          IntegerVector Y2,
                          IntegerVector d1,
                          IntegerVector d2,
                          int weight_kind,
                          List params) {
    const int K = t.size();
    if (Y1.size() != K || Y2.size() != K || d1.size() != K || d2.size() != K) {
        stop("compute_eprocess_cpp: t, Y1, Y2, d1, d2 must have the same length.");
    }

    NumericVector W_out(K);
    NumericVector factor_out(K);
    NumericVector eval_out(K);
    NumericVector log_e_out(K);
    NumericVector theta_hat_out(K, NA_REAL);

    if (weight_kind != WkLogrank && weight_kind != WkAvLogrank &&
        weight_kind != WkAvLogrankPrequential && weight_kind != WkTimeVaryingPrequential) {
        stop("compute_eprocess_cpp: unknown weight kind.");
    }
    const bool is_logrank = (weight_kind == WkLogrank);
    const bool is_preq    = (weight_kind == WkAvLogrankPrequential);
    const bool is_tvp     = (weight_kind == WkTimeVaryingPrequential);

    const double theta = params.containsElementNamed("theta") ?
                         as<double>(params["theta"]) : 1.0;
    if (weight_kind == WkAvLogrank && !(theta > 0.0)) {
        stop("compute_eprocess_cpp: `theta` must be positive.");
    }

    // Onset and range of the hazard ratio (kinds 1, 3 and 4). Before the
    // onset t0 the weight is zero; the plug-in estimates use only the events
    // from t0 on, and the hazard ratio is clipped to [theta_lo, theta_hi].
    const double t0 = params.containsElementNamed("t0") ?
                      as<double>(params["t0"]) : R_NegInf;
    const double theta_lo = params.containsElementNamed("theta_lo") ?
                            as<double>(params["theta_lo"]) : 0.0;
    const double theta_hi = params.containsElementNamed("theta_hi") ?
                            as<double>(params["theta_hi"]) : R_PosInf;
    if (!(theta_lo >= 0.0) || !(theta_hi > 0.0) || !(theta_lo <= theta_hi)) {
        stop("compute_eprocess_cpp: need 0 <= theta_lo <= theta_hi with theta_hi > 0.");
    }
    int k_start = 0;
    while (k_start < K && t[k_start] < t0) ++k_start;

    // Initial risk-set sizes for the prequential smoothing prior: the risk
    // sets at the first event time from the onset on, which equal the
    // trial-level initial risk sets when there is no onset and no censoring
    // before the first event.
    int yA0 = 0, yB0 = 0;
    if (is_preq && k_start < K) {
        yA0 = Y1[k_start];
        yB0 = Y2[k_start];
    }

    // Window widths and shrinkage constant of the TVP weight.
    NumericVector h_tvp = is_tvp && params.containsElementNamed("h") ?
                          as<NumericVector>(params["h"]) : NumericVector(1, R_PosInf);
    const double a_tvp = params.containsElementNamed("a") ?
                         as<double>(params["a"]) : 0.5;
    if (is_tvp) {
        if (h_tvp.size() == 0) stop("compute_eprocess_cpp: `h` must have length at least one.");
        for (int j = 0; j < h_tvp.size(); ++j) {
            if (!(h_tvp[j] > 0.0)) stop("compute_eprocess_cpp: every window width `h` must be positive.");
        }
        if (!(a_tvp > 0.0)) stop("compute_eprocess_cpp: the shrinkage constant `a` must be positive.");
    }
    // Optional known shape of the TVP weight: the hazard ratio at
    // the k-th time is theta_hat^omega[k], and the events at the k-th time
    // update the estimate when mask[k] > 0. Without a shape, omega and mask
    // are one from the onset on and zero before it. With a shape, theta_hat
    // estimates the full effect theta*, e.g. before a waning effect sets in.
    const bool has_shape = is_tvp && params.containsElementNamed("omega");
    NumericVector omega = has_shape ? as<NumericVector>(params["omega"]) : NumericVector(0);
    NumericVector mask  = has_shape && params.containsElementNamed("mask") ?
                          as<NumericVector>(params["mask"]) : NumericVector(0);
    if (has_shape && (omega.size() != K || mask.size() != K)) {
        stop("compute_eprocess_cpp: `omega` and `mask` need one value per event time.");
    }

    TvpState tvp(h_tvp, a_tvp);
    const size_t J = tvp.h.size();
    std::vector<double> w_mix(J), f_comp(J), W_comp(J);

    double log_running = 0.0;
    bool admissible = true;

    for (int k = 0; k < K; ++k) {
        const int y1 = Y1[k];
        const int y2 = Y2[k];
        const int n1 = d1[k];
        const int n2 = d2[k];

        double Wk = 0.0;
        double f  = 1.0;
        const bool active = (k >= k_start);   // at or after the onset

        if (is_tvp) {
            if (k > 0) tvp.discount(t[k] - t[k - 1]);
            tvp.weights(w_mix);
            f  = 0.0;
            for (size_t j = 0; j < J; ++j) {
                const double om = has_shape ? omega[k] : (active ? 1.0 : 0.0);
                double th = 1.0;
                if (om == 1.0) {
                    th = clip_theta(tvp.theta(j), theta_lo, theta_hi);
                } else if (om != 0.0) {
                    th = std::pow(clip_theta(tvp.theta(j), theta_lo, theta_hi), om);
                }
                f_comp[j] = block_factor(y1, y2, n1, n2, false, th,
                                         W_comp[j], admissible);
                f  += w_mix[j] * f_comp[j];
                Wk += w_mix[j] * W_comp[j];
                tvp.log_e[j] += std::log(f_comp[j]);
            }
            // Hazard ratio alpha_2 / alpha_1 implied by the mixture weight;
            // equals theta_j for one width.
            if (y1 > 0 && y2 > 0) {
                theta_hat_out[k] = (y1 * (y2 - Wk)) / (y2 * (y1 + Wk));
            }
            if (has_shape ? mask[k] > 0.0 : active) tvp.update(y1, y2, n1, n2);
        } else {
            // For prequential the MLE is a function of past event times only,
            // so we fit it at every time -- including times where one arm is
            // exhausted and the factor is trivially 1 -- and hold it fixed
            // within the tie block.
            double theta_k = theta;
            if (is_preq) {
                theta_k = active
                    ? clip_theta(std::exp(smoothed_mle_log_theta(k_start, k, d1, d2, Y1, Y2,
                                                                 yA0, yB0)),
                                 theta_lo, theta_hi)
                    : 1.0;
                theta_hat_out[k] = theta_k;
            } else if (weight_kind == WkAvLogrank) {
                theta_k = active ? clip_theta(theta, theta_lo, theta_hi) : 1.0;
            }
            f = block_factor(y1, y2, n1, n2, is_logrank, theta_k, Wk, admissible);
        }
        log_running += std::log(f);

        W_out[k]      = Wk;
        factor_out[k] = f;
        eval_out[k]   = std::exp(log_running);
        log_e_out[k]  = log_running;
    }

    return List::create(
        _["W"]          = W_out,
        _["factor"]     = factor_out,
        _["e_value"]    = eval_out,
        _["log_e"]      = log_e_out,
        _["admissible"] = admissible,
        _["theta_hat"]  = theta_hat_out
    );
}


// -------- Given weights at every lattice point -------------------------------
//
// For user weights evaluated in advance (weight_function(vectorised = TRUE)):
// W_nodes holds, for each distinct event time k, the weights at the lattice
// points (k1, k2), 0 <= k1 <= d1, 0 <= k2 <= d2, at the position
// offset_k + k1 * (d2 + 1) + k2, with offset_k = sum_{j < k} (d1_j + 1)(d2_j + 1).
// Points that are not used (the terminal point, an exhausted group) are
// ignored. The recursion is the one of block_factor().

// [[Rcpp::export]]
List node_eprocess_cpp(IntegerVector Y1,
                       IntegerVector Y2,
                       IntegerVector d1,
                       IntegerVector d2,
                       NumericVector W_nodes) {
    const int K = Y1.size();
    if (Y2.size() != K || d1.size() != K || d2.size() != K) {
        stop("node_eprocess_cpp: Y1, Y2, d1, d2 must have the same length.");
    }
    const double eps = std::numeric_limits<double>::epsilon();
    NumericVector W_out(K), factor_out(K), log_e_out(K);
    bool admissible = true;
    double log_running = 0.0;
    R_xlen_t offset = 0;

    for (int k = 0; k < K; ++k) {
        const int D1 = d1[k], D2 = d2[k], d = D1 + D2, n2 = D2 + 1;
        if (offset + static_cast<R_xlen_t>(D1 + 1) * n2 > W_nodes.size()) {
            stop("node_eprocess_cpp: `W_nodes` is too short.");
        }
        std::vector<double> U(static_cast<size_t>(D1 + 1) * n2, 1.0);
        double W0 = 0.0;
        for (int k1 = D1; k1 >= 0; --k1) {
            for (int k2 = D2; k2 >= 0; --k2) {
                if (k1 == D1 && k2 == D2) continue;
                const int y1 = Y1[k] - k1;
                const int y2 = Y2[k] - k2;
                if (y1 == 0 || y2 == 0) continue;
                const double W = W_nodes[offset + static_cast<R_xlen_t>(k1) * n2 + k2];
                double tot = 0.0;
                if (k1 < D1) {
                    double f = 1.0 + W / static_cast<double>(y1);
                    if (f <= 0.0) { admissible = false; f = eps; }
                    tot += (D1 - k1) * f * U[static_cast<size_t>(k1 + 1) * n2 + k2];
                }
                if (k2 < D2) {
                    double f = 1.0 - W / static_cast<double>(y2);
                    if (f <= 0.0) { admissible = false; f = eps; }
                    tot += (D2 - k2) * f * U[static_cast<size_t>(k1) * n2 + (k2 + 1)];
                }
                U[static_cast<size_t>(k1) * n2 + k2] = tot / (d - k1 - k2);
                if (k1 == 0 && k2 == 0) W0 = W;
            }
        }
        offset += static_cast<R_xlen_t>(D1 + 1) * n2;
        log_running += std::log(U[0]);
        W_out[k]      = W0;
        factor_out[k] = U[0];
        log_e_out[k]  = log_running;
    }

    return List::create(
        _["W"]          = W_out,
        _["factor"]     = factor_out,
        _["log_e"]      = log_e_out,
        _["admissible"] = admissible
    );
}
