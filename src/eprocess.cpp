// Doleans-Dade e-process recursion for two-sample survival data.
//
// Mirrors the R reference implementation in .compute_eprocess_R()
// (R/esurvdiff.R). Built-in weights are dispatched inline by an integer
// kind so the whole loop stays inside C++. User-supplied R-function
// weights run in the R loop, or, when vectorised, are evaluated once in R
// and passed to node_eprocess_cpp().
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

// Value 2 belonged to the retired adaptive weight and is rejected.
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
//
// weight_at(k1, k2, y1, y2) gives the weight at the lattice point (k1, k2)
// with risk sets y1 = Y1 - k1 and y2 = Y2 - k2.

template <class WeightAt>
inline double block_factor_at(int Y1, int Y2, int d1, int d2,
                              WeightAt weight_at,
                              double& W0, bool& admissible) {
    const int d  = d1 + d2;
    const int n2 = d2 + 1;
    const double eps = std::numeric_limits<double>::epsilon();

    // Single event, the common case: the lattice is the one point (0, 0) and
    // U(0, 0) is the one-event factor. Same arithmetic as the general loop.
    if (d == 1) {
        W0 = 0.0;
        if (Y1 == 0 || Y2 == 0) return 1.0;
        const double W = weight_at(0, 0, Y1, Y2);
        W0 = W;
        double f = (d1 == 1) ? 1.0 + W / static_cast<double>(Y1)
                             : 1.0 - W / static_cast<double>(Y2);
        if (f <= 0.0) {
            admissible = false;
            f = eps;
        }
        return f;
    }

    // Scratch lattice, reused across calls to avoid an allocation per block.
    static thread_local std::vector<double> U;
    U.assign(static_cast<size_t>(d1 + 1) * n2, 1.0);

    W0 = 0.0;
    for (int k1 = d1; k1 >= 0; --k1) {
        for (int k2 = d2; k2 >= 0; --k2) {
            if (k1 == d1 && k2 == d2) continue;
            const int y1 = Y1 - k1;
            const int y2 = Y2 - k2;
            if (y1 == 0 || y2 == 0) continue;   // one arm exhausted: remaining factors are 1

            const double W = weight_at(k1, k2, y1, y2);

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

// The block factor for the log-rank weight or the oracle weight at theta.
inline double block_factor(int Y1, int Y2, int d1, int d2,
                           bool logrank, double theta,
                           double& W0, bool& admissible) {
    return block_factor_at(Y1, Y2, d1, d2,
                           [=](int, int, int y1, int y2) {
                               return weight_value(logrank, y1, y2, theta);
                           },
                           W0, admissible);
}

// -------- Prequential AV-logrank: smoothed MLE ----------------------------
//
// theta = alpha_2 / alpha_1 throughout, which is also the convention of
// ter Schure et al. (2024).
//
// The plug-in maximises over u = log(theta) in [-6, 6]
//     g(u) = log prior(theta) + partial log-likelihood(theta),
// with the Cox partial log-likelihood summed over the distinct event times
// k_start, ..., k - 1 (k_start > 0 for an estimate from the events after an
// onset). Tied events enter through the Breslow form
//     sum_i [d2_i * u - (d1_i + d2_i) * log(Y1_i + theta * Y2_i)],
// which is the exact partial likelihood when there are no ties. The
// smoothing prior is eq. (3.7) of ter Schure et al. (2024),
//     u - log(yA0 + 1 + theta (yB0 + 1)) - log(yA0 + theta (yB0 + 1)),
// with yA0, yB0 the risk sets at the first event time from the onset on.
//
// Every log term has the form -n log(A + theta B), whose derivatives in u
// are -n p and -n p (1 - p) with p = theta B / (A + theta B). So g is
// strictly concave in u (the prior term with A = yA0 + 1 > 0 has
// 0 < p < 1), and the maximiser is found by Newton's method, safeguarded by
// bisection on a bracket of the sign of g'. Each evaluation needs no log.
// Warm-started at the estimate of the previous event time, it typically
// converges in two or three evaluations.

// g'(u) and g''(u); the past events are k_start, ..., k - 1, and sum_d2 is
// the number of group-2 events among them.
inline void preq_derivs(double u, int k_start, int k,
                        const int* d1, const int* d2,
                        const int* Y1, const int* Y2,
                        int yA0, int yB0, double sum_d2,
                        double& g1, double& g2) {
    const double theta = std::exp(u);
    const double b0 = theta * (yB0 + 1.0);
    const double q1 = b0 / (yA0 + 1.0 + b0);
    const double q2 = b0 / (yA0 + b0);
    double s1 = 0.0, s2 = 0.0;
    for (int i = k_start; i < k; ++i) {
        const double tb = theta * Y2[i];
        const double p  = tb / (Y1[i] + tb);
        const double n  = d1[i] + d2[i];
        s1 += n * p;
        s2 += n * p * (1.0 - p);
    }
    g1 = 1.0 + sum_d2 - q1 - q2 - s1;
    g2 = -(q1 * (1.0 - q1) + q2 * (1.0 - q2) + s2);
}

// Maximiser of g over [-6, 6], started at u0.
inline double smoothed_mle_log_theta(int k_start, int k,
                                     const int* d1, const int* d2,
                                     const int* Y1, const int* Y2,
                                     int yA0, int yB0, double sum_d2,
                                     double u0) {
    const double lo_bound = -6.0, hi_bound = 6.0;
    const double tol = 1e-10;
    double lo = lo_bound, hi = hi_bound;
    double u = std::min(std::max(u0, lo_bound), hi_bound);

    for (int iter = 0; iter < 200; ++iter) {
        double g1, g2;
        preq_derivs(u, k_start, k, d1, d2, Y1, Y2, yA0, yB0, sum_d2, g1, g2);
        if (g1 == 0.0) return u;
        // Concavity: the maximiser lies above u when g'(u) > 0.
        if (g1 > 0.0) {
            if (u >= hi_bound) return hi_bound;
            lo = u;
        } else {
            if (u <= lo_bound) return lo_bound;
            hi = u;
        }
        double u_new = (g2 < 0.0) ? u - g1 / g2 : 0.5 * (lo + hi);
        if (!(u_new > lo && u_new < hi)) {
            // Outside the bracket: try the domain boundary once if the step
            // points past it, otherwise bisect.
            if (u_new >= hi && hi == hi_bound && u != hi_bound)      u_new = hi_bound;
            else if (u_new <= lo && lo == lo_bound && u != lo_bound) u_new = lo_bound;
            else                                                     u_new = 0.5 * (lo + hi);
        }
        if (std::abs(u_new - u) < tol || hi - lo < tol) return u_new;
        u = u_new;
    }
    return u;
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
// theta_at(k, b) is the hazard ratio of component b at the k-th distinct
// event time. Component b is the oracle e-process at these hazard ratios and
// w[b] its prior weight. The function writes log sum_b w[b] E_b(t_k) to
// log_e and the evidence-weighted mean of the component weights at the start
// of each time to W_mix. R combines chunks of components from these two
// quantities. If comp_log_e is given, it receives the K x C matrix of the
// component paths log E_b(t_k). Returns false, and stops, at the first hazard
// ratio that is not positive and finite.

template <class ThetaAt>
bool oracle_mixture(int K, int C,
                    const int* Y1, const int* Y2, const int* d1, const int* d2,
                    ThetaAt theta_at, const double* w,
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
            const double th = theta_at(k, b);
            if (!(th > 0.0) || !std::isfinite(th)) return false;
            f[b] = block_factor(Y1[k], Y2[k], d1[k], d2[k], false, th, Wb[b], admissible);
            if (m > neg_inf) {
                const double p = std::exp(lw[b] - m);
                num += p * Wb[b];
                den += p;
            }
        }
        W_mix[k] = den > 0.0 ? num / den : 0.0;

        double m2 = neg_inf;
        for (int b = 0; b < C; ++b) {
            const double lf = std::log(f[b]);
            lw[b] += lf;
            m2 = std::max(m2, lw[b]);
            if (comp_log_e != nullptr) {
                lc[b] += lf;
                comp_log_e[static_cast<size_t>(K) * b + k] = lc[b];
            }
        }
        double s = 0.0;
        if (m2 > neg_inf) {
            for (int b = 0; b < C; ++b) s += std::exp(lw[b] - m2);
        }
        log_e[k] = m2 > neg_inf ? m2 + std::log(s) : neg_inf;
    }
    return true;
}

// R's `^` operator (R_POW in arithmetic.c), so that the built-in hazard
// ratios below agree with their R definitions to the last bit.
inline double r_pow(double x, double y) {
    return y == 2.0 ? x * x : R_pow(x, y);
}

// Built-in hazard-ratio families of R/hazard_ratios.R, evaluated on the fly
// instead of through a K x C matrix built in R. The codes match
// .builtin_hr() in R/weight_oracle.R; P is the C x (number of parameters)
// matrix of parameter values, columns in the order of the R arguments.
enum HrFamily {
    HrPh        = 1,   // hr_ph(t, theta)
    HrDelayed   = 2,   // hr_delayed(t, t0, theta)
    HrCrossing  = 3,   // hr_crossing(t, t_star, gamma)
    HrWaning    = 4,   // hr_waning(t, t1, t2, theta)
    HrLoglinear = 5    // hr_loglinear(t, beta0, beta1)
};

struct BuiltinHr {
    int family;
    const double* t;
    const double* P;
    int C;

    double p(int b, int j) const { return P[static_cast<size_t>(C) * j + b]; }

    double operator()(int k, int b) const {
        const double tk = t[k];
        switch (family) {
        case HrPh:
            return p(b, 0) + 0.0 * tk;
        case HrDelayed: {
            const double ind = (tk >= p(b, 0)) ? 1.0 : 0.0;
            return 1.0 + ind * (p(b, 1) - 1.0);
        }
        case HrCrossing:
            return r_pow(p(b, 0) / tk, p(b, 1));
        case HrWaning: {
            const double t1 = p(b, 0), t2 = p(b, 1), theta = p(b, 2);
            double om;
            if (t2 > t1) {
                om = std::min(1.0, std::max(0.0, (t2 - tk) / (t2 - t1)));
            } else {
                om = (tk < t1) ? 1.0 : 0.0;
            }
            if (om == 1.0) return theta;   // pow(x, 1) == x
            return r_pow(theta, om);
        }
        case HrLoglinear:
            return std::exp(p(b, 0) + p(b, 1) * tk);
        }
        return std::numeric_limits<double>::quiet_NaN();
    }
};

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

    NumericVector log_e(K), W_mix(K);
    NumericMatrix comp(keep ? K : 0, keep ? C : 0);
    bool admissible = true;
    const double* th = theta.begin();
    const bool ok = oracle_mixture(
        K, C, Y1.begin(), Y2.begin(), d1.begin(), d2.begin(),
        [=](int k, int b) { return th[static_cast<size_t>(K) * b + k]; },
        w.begin(), log_e.begin(), W_mix.begin(), admissible,
        keep ? comp.begin() : nullptr);
    if (!ok) stop("oracle_mixture_cpp: every hazard ratio must be positive and finite.");

    return List::create(
        _["log_e"]      = log_e,
        _["W"]          = W_mix,
        _["admissible"] = admissible,
        _["components"] = comp
    );
}

// The same for a built-in hazard-ratio family (see HrFamily), with the
// parameters of the C components as the rows of P. `ok` is FALSE when some
// hazard ratio is not positive and finite; R then reports the error.
// [[Rcpp::export]]
List oracle_mixture_builtin_cpp(IntegerVector Y1,
                                IntegerVector Y2,
                                IntegerVector d1,
                                IntegerVector d2,
                                NumericVector t,
                                int family,
                                NumericMatrix P,
                                NumericVector w,
                                bool keep = false) {
    const int K = Y1.size();
    const int C = P.nrow();
    if (Y2.size() != K || d1.size() != K || d2.size() != K || t.size() != K) {
        stop("oracle_mixture_builtin_cpp: Y1, Y2, d1, d2 and t must have the same length.");
    }
    if (w.size() != C) stop("oracle_mixture_builtin_cpp: `w` needs one weight per row of `P`.");
    for (int b = 0; b < C; ++b) {
        if (!(w[b] >= 0.0)) stop("oracle_mixture_builtin_cpp: the weights must be nonnegative.");
    }
    static const int n_par[] = {0, 1, 2, 2, 3, 2};
    if (family < HrPh || family > HrLoglinear) {
        stop("oracle_mixture_builtin_cpp: unknown hazard-ratio family.");
    }
    if (P.ncol() != n_par[family]) {
        stop("oracle_mixture_builtin_cpp: `P` has the wrong number of parameters.");
    }

    NumericVector log_e(K), W_mix(K);
    NumericMatrix comp(keep ? K : 0, keep ? C : 0);
    bool admissible = true;
    const bool ok = oracle_mixture(
        K, C, Y1.begin(), Y2.begin(), d1.begin(), d2.begin(),
        BuiltinHr{family, t.begin(), P.begin(), C},
        w.begin(), log_e.begin(), W_mix.begin(), admissible,
        keep ? comp.begin() : nullptr);

    return List::create(
        _["log_e"]      = log_e,
        _["W"]          = W_mix,
        _["admissible"] = admissible,
        _["components"] = comp,
        _["ok"]         = ok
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

    // Prequential state: the previous log-estimate (Newton warm start) and
    // the number of group-2 events from the onset up to the current time.
    double preq_u = 0.0;
    double preq_sum_d2 = 0.0;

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
                if (active) {
                    preq_u = smoothed_mle_log_theta(k_start, k, d1.begin(), d2.begin(),
                                                    Y1.begin(), Y2.begin(),
                                                    yA0, yB0, preq_sum_d2, preq_u);
                    preq_sum_d2 += n2;   // events at time k enter from time k + 1 on
                    theta_k = clip_theta(std::exp(preq_u), theta_lo, theta_hi);
                } else {
                    theta_k = 1.0;
                }
                theta_hat_out[k] = theta_k;
            } else if (weight_kind == WkAvLogrank) {
                theta_k = active ? clip_theta(theta, theta_lo, theta_hi) : 1.0;
            }
            f = block_factor(y1, y2, n1, n2, is_logrank, theta_k, Wk, admissible);
        }
        log_running += std::log(f);

        W_out[k]      = Wk;
        factor_out[k] = f;
        log_e_out[k]  = log_running;
    }

    return List::create(
        _["W"]          = W_out,
        _["factor"]     = factor_out,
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
// ignored. The recursion is block_factor_at().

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
    NumericVector W_out(K), factor_out(K), log_e_out(K);
    bool admissible = true;
    double log_running = 0.0;
    R_xlen_t offset = 0;

    for (int k = 0; k < K; ++k) {
        const int D1 = d1[k], D2 = d2[k], n2 = D2 + 1;
        if (offset + static_cast<R_xlen_t>(D1 + 1) * n2 > W_nodes.size()) {
            stop("node_eprocess_cpp: `W_nodes` is too short.");
        }
        double W0 = 0.0;
        const double f = block_factor_at(
            Y1[k], Y2[k], D1, D2,
            [&](int k1, int k2, int, int) {
                return W_nodes[offset + static_cast<R_xlen_t>(k1) * n2 + k2];
            },
            W0, admissible);
        offset += static_cast<R_xlen_t>(D1 + 1) * n2;
        log_running += std::log(f);
        W_out[k]      = W0;
        factor_out[k] = f;
        log_e_out[k]  = log_running;
    }

    return List::create(
        _["W"]          = W_out,
        _["factor"]     = factor_out,
        _["log_e"]      = log_e_out,
        _["admissible"] = admissible
    );
}
