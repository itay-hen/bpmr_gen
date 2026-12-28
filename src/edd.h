// edd.h -- log|f[E_0,...,E_L]| for f(x) = exp(-beta x), the exponential divided difference
// used as the UPMR kernel. The sign of f[E_0..E_L] is (-1)^L.
//
// Method: with y_i = beta*(max_j E_j - E_i) >= 0,
//   f[E_0..E_L] = (-beta)^L exp(-beta max E) * g[y_0..y_L],  g(y) = exp(y),
// and g[y_0..y_L] = [exp(A)]_{0L} for the Opitz matrix A = diag(y) + N (N = superdiagonal of ones).
// We use the balanced matrix A_s = diag(y) + s N, for which [exp(A_s)]_{0L} = s^L [exp(A)]_{0L},
// and sum the Taylor series of exp(A_s) e_L. All matrix entries are nonnegative, so every term is
// nonnegative (no cancellation), and repeated nodes need no special treatment.
//
// Numerics (ported from upmr-qmc/general/opitz.hpp):
//  * the iterate and the accumulated sum are kept on separate logarithmic scales. The earlier
//    version rescaled the sum together with the iterate, so a temporarily decaying iterate pushed
//    the sum to overflow and the run aborted once beta*(max E - min E) exceeded about 300-400;
//  * the series is stopped once k > max(L, max y + s) + 2 and the iterate is negligible against the
//    sum (beyond that point the iterate norm decreases monotonically); the earlier version waited
//    until k > 2(max y + s + 1), about twice as many terms;
//  * the balancing parameter is at least L/e, which keeps long walks (L >~ 550) accurate;
//  * no allocation per call (thread-local scratch).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct OpitzScratch { std::vector<double> a, v, t; };

static double log_dd(const double* E, int n1, double c, OpitzScratch& W) {
    const int L = n1 - 1;
    if (L == 0) return -c * E[0];
    double emin = E[0], emax = E[0];
    for (int i = 1; i <= L; i++) { emin = std::min(emin, E[i]); emax = std::max(emax, E[i]); }
    // Confluent limit: exp(-c E) c^L / L! in absolute value.
    if (emin == emax) return L * std::log(c) - c * emax - std::lgamma(L + 1.0);
    W.a.resize(L + 1); W.v.assign(L + 1, 0.0); W.t.assign(L + 1, 0.0);
    double* a = W.a.data(); double* v = W.v.data(); double* t = W.t.data();
    const double amax = c * (emax - emin);
    for (int i = 0; i <= L; i++) a[i] = c * (emax - E[i]);
    // s >= L/e keeps the entries of the Taylor iterate within ~e^(L/s) of each other; with only
    // s = max(1, amax) they spread like 2^k and underflow silently for L >~ 550 (book ch. 9, the
    // theta ~ (q+1)/e scaling of the squaring algorithm)
    const double s = std::max({1.0, amax, L / 2.718281828459045});
    const double kmin = std::max((double)L, amax + s) + 2;
    v[L] = 1.0;
    double lv = 0.0;                 // iterate = v * exp(lv)
    double Sv = 0.0, Sl = 0.0;       // sum     = Sv * exp(Sl)
    double fvs = 1.0;                // exp(lv - Sl), valid while |lv - Sl| <= 600
    auto setf = [&]() { double d = lv - Sl; fvs = d > 600 ? HUGE_VAL : (d < -700 ? 0.0 : std::exp(d)); };
    for (int k = 1;; k++) {
        const double ik = 1.0 / k; double mx = 0;
        // After k bidiagonal products the first L-k entries are still zero.
        for (int i = std::max(0, L-k); i < L; i++) { double x = (a[i] * v[i] + s * v[i + 1]) * ik; t[i] = x; mx = std::max(mx, x); }
        t[L] = a[L] * v[L] * ik; mx = std::max(mx, t[L]);
        std::swap(v, t);
        if (k >= L && v[0] > 0) {
            if (Sv == 0 || lv - Sl > 600) { Sv = (Sv == 0 ? 0.0 : Sv * std::exp(Sl - lv)) + v[0]; Sl = lv; fvs = 1.0; }
            else Sv += v[0] * fvs;
            if (Sv > 1e150) { Sl += std::log(Sv); Sv = 1.0; setf(); }
        }
        if (k > kmin && Sv > 0 && mx * fvs < 1e-18 * Sv) break;
        if (mx == 0) { if (k >= L) break; fprintf(stderr, "log_edd: iterate vanished (q=%d)\n", L); exit(2); }
        if (mx > 1e150 || mx < 1e-150) {
            const double r = 1.0 / mx; for (int i = 0; i <= L; i++) v[i] *= r;
            lv += std::log(mx); if (Sv > 0) setf();
        }
        if (k > 4000000) { fprintf(stderr, "log_edd: no convergence (q=%d)\n", L); exit(2); }
    }
    const double res = L * std::log(c) - c * emax + std::log(Sv) + Sl - L * std::log(s);
    if (!(Sv > 0) || !std::isfinite(res)) { fprintf(stderr, "log_edd: non-finite result (q=%d)\n", L); exit(2); }
    return res;
}

static double log_edd(const std::vector<double>& E, double beta) {
    static thread_local OpitzScratch W;
    return log_dd(E.data(), (int)E.size(), beta, W);
}

// Node-weighted sums of the "omega" weights of diagonal estimators (book ch. 13, eq:qmc-diagonal):
//   out[o] = sum_k lam[o][k] * w_k,   w_k = -f[E_0..E_L, E_k] / (c f[E_0..E_L]),   sum_k w_k = 1,
// for nobs node-value vectors lam[o][0..L] (row-major, nobs x (L+1)). Since f[E, E_k] = d f[E]/dE_k,
// the sum is a directional derivative of log f along lam (book ch. 6, sec:weighted-jets). Writing
// lam = lam_min + mu with mu >= 0 and a_i = c (max E - E_i) as in log_dd,
//   out = lam_min + (D_mu g[a]) / g[a],
// and D_mu of the balanced Taylor series is the series of dv_k = (A_s dv_{k-1} + diag(mu) v_{k-1}) / k,
// again with nonnegative terms only. Cost: (1 + nobs) series passes, against L + 1 full divided
// differences for the explicit sum over k. Returns log|f[E]| as log_dd does.
struct DirScratch { std::vector<double> a, v, t, dv, dt, mu, dS, lmin; };

static double log_dd_dirs(const double* E, int n1, double c, const double* lam, int nobs, double* out, DirScratch& W) {
    const int L = n1 - 1;
    if (L == 0) { for (int o = 0; o < nobs; o++) out[o] = lam[o]; return -c * E[0]; }
    const int n = L + 1;
    double emin = E[0], emax = E[0];
    for (int i = 1; i <= L; i++) { emin = std::min(emin, E[i]); emax = std::max(emax, E[i]); }
    W.a.resize(n); W.v.assign(n, 0.0); W.t.resize(n);
    W.dv.assign((size_t)nobs * n, 0.0); W.dt.resize((size_t)nobs * n); W.mu.resize((size_t)nobs * n);
    W.dS.assign(nobs, 0.0); W.lmin.resize(nobs);
    double* a = W.a.data(); double* v = W.v.data(); double* t = W.t.data();
    double* dv = W.dv.data(); double* dt = W.dt.data(); double* mu = W.mu.data(); double* dS = W.dS.data();
    const double amax = c * (emax - emin);
    for (int i = 0; i <= L; i++) a[i] = c * (emax - E[i]);
    for (int o = 0; o < nobs; o++) {
        const double* l = lam + (size_t)o * n; double m = l[0];
        for (int i = 1; i <= L; i++) m = std::min(m, l[i]);
        W.lmin[o] = m; for (int i = 0; i <= L; i++) mu[(size_t)o * n + i] = l[i] - m;
    }
    const double s = std::max({1.0, amax, L / 2.718281828459045});
    const double kmin = std::max((double)L, amax + s) + 2;
    v[L] = 1.0;
    double lv = 0.0, Sv = 0.0, Sl = 0.0, fvs = 1.0;      // as in log_dd; dv and dS share the scales of v and Sv
    auto setf = [&]() { double d = lv - Sl; fvs = d > 600 ? HUGE_VAL : (d < -700 ? 0.0 : std::exp(d)); };
    for (int k = 1;; k++) {
        const double ik = 1.0 / k; double mx = 0, dmx = 0;
        for (int o = 0; o < nobs; o++) {
            const double* dvo = dv + (size_t)o * n; const double* muo = mu + (size_t)o * n; double* dto = dt + (size_t)o * n;
            for (int i = 0; i < L; i++) { double x = (a[i] * dvo[i] + s * dvo[i + 1] + muo[i] * v[i]) * ik; dto[i] = x; dmx = std::max(dmx, x); }
            dto[L] = (a[L] * dvo[L] + muo[L] * v[L]) * ik; dmx = std::max(dmx, dto[L]);
        }
        for (int i = 0; i < L; i++) { double x = (a[i] * v[i] + s * v[i + 1]) * ik; t[i] = x; mx = std::max(mx, x); }
        t[L] = a[L] * v[L] * ik; mx = std::max(mx, t[L]);
        std::swap(v, t); std::swap(dv, dt);
        // accumulate from k = L on (v[0] > 0 there); later value terms may vanish while derivative
        // terms do not (all nodes equal), so keep adding once the scale is set
        if (k >= L && (v[0] > 0 || Sv > 0)) {
            if (Sv == 0 || lv - Sl > 600) {
                const double r = Sv == 0 ? 0.0 : std::exp(Sl - lv);
                Sv = Sv * r + v[0]; for (int o = 0; o < nobs; o++) dS[o] = dS[o] * r + dv[(size_t)o * n];
                Sl = lv; fvs = 1.0;
            } else { Sv += v[0] * fvs; for (int o = 0; o < nobs; o++) dS[o] += dv[(size_t)o * n] * fvs; }
            if (Sv > 1e150) { const double r = 1.0 / Sv; for (int o = 0; o < nobs; o++) dS[o] *= r; Sl += std::log(Sv); Sv = 1.0; setf(); }
        }
        if (k > kmin && Sv > 0 && mx * fvs < 1e-18 * Sv) {
            bool done = true;   // the derivative tail is at most ~ k max(mu) times the value tail; check it directly
            for (int o = 0; o < nobs && done; o++) if (dmx * fvs >= 1e-18 * std::max(dS[o], 1e-300 * Sv)) done = false;
            if (done) break;
        }
        if (mx == 0 && dmx == 0) { if (k >= L) break; fprintf(stderr, "log_dd_dirs: iterate vanished (q=%d)\n", L); exit(2); }
        const double big = std::max(mx, dmx), sc = mx > 0 ? mx : dmx;
        if (big > 1e150 || sc < 1e-150) {
            const double r = 1.0 / sc;   // v stays of order one; dv/v is bounded by ~k max(mu)
            for (int i = 0; i <= L; i++) v[i] *= r;
            for (size_t i = 0; i < (size_t)nobs * n; i++) dv[i] *= r;
            lv += std::log(sc); if (Sv > 0) setf();
        }
        if (k > 4000000) { fprintf(stderr, "log_dd_dirs: no convergence (q=%d)\n", L); exit(2); }
    }
    for (int o = 0; o < nobs; o++) out[o] = W.lmin[o] + dS[o] / Sv;
    const double res = L * std::log(c) - c * emax + std::log(Sv) + Sl - L * std::log(s);
    if (!(Sv > 0) || !std::isfinite(res)) { fprintf(stderr, "log_dd_dirs: non-finite result (q=%d)\n", L); exit(2); }
    return res;
}

// ---------------------------------------------------------------------------------------------
// DDState: exponential divided differences kept as a Taylor state that is updated by adding and
// removing nodes (book ch. 9, sec:aexp-update, Prop. aexp-update and its listing). Ported from
// upmr-qmc/general/ddstate.hpp (only the parts the sampler uses).
//
// For nodes x_0..x_q >= sigma (here x = -beta E), the state is
//     w_m = q! h_m(x_0 - sigma, ..., x_q - sigma) / (m + q)!,   m = 0..M,
// with h_m the complete homogeneous symmetric polynomial, so that
//     e[x_0..x_q] = e^sigma / q! * sum_m w_m,    and   log|f[E]| = q log(beta) + log e[x]
// for f(E) = exp(-beta E).
// Adding a node y = x - sigma:   w'_m = ((q+1) w_m + y w'_{m-1}) / (m + q + 1)  (nonnegative terms: stable)
// Removing a node:               w''_m = ((m + Q) w_m - y w_{m-1}) / Q, Q = order before removal (unstable)
// Each update costs O(M), independent of q. Truncation at M >= e s + 40, s = max x - sigma, has
// relative error far below double precision (book Lemma aexp-terms). A running first-order error
// bound e_m is carried with every w_m; callers rebuild from the node list when sum e > tol * sum w
// (removals are what grow it). Range: sum w <= e^s, so the state is usable for s <= SMAX; callers
// fall back to log_dd beyond that.
struct DDState {
    static constexpr double U = 1.1102230246251565e-16, SMAX = 600.0;
    std::vector<double> w, e;     // state and error bound, m = 0..M
    int ord = -1, M = 0;          // order q (number of nodes - 1), truncation
    double sig = 0, xmax_ok = 0;  // lower bound of the nodes; largest node the truncation M covers
    bool valid = false;

    static std::vector<double>& inv() { static std::vector<double> t(1, 0.0); return t; }
    static void need_inv(int n) { auto& t = inv(); while ((int)t.size() <= n) t.push_back(1.0 / t.size()); }

    // empty state with lower bound sg covering nodes up to xhi (pad leaves room for nodes added later)
    void reset(double sg, double xhi, double pad) {
        sig = sg; double s = std::max(0.0, xhi - sg) + pad;
        M = (int)std::ceil(std::exp(1.0) * s + 40.0); xmax_ok = sg + (M - 40.0) / std::exp(1.0);
        w.assign(M + 1, 0.0); e.assign(M + 1, 0.0); w[0] = 1.0; ord = -1; valid = true;
    }
    bool covers(double x) const { return valid && x >= sig && x <= xmax_ok; }
    void add(double x) {
        const double y = x - sig; ord++; const int q = ord;
        double* W = w.data(); double* Er = e.data();
        if (q == 0) { W[0] = 1; Er[0] = 0; for (int m = 1; m <= M; m++) { W[m] = y * W[m - 1] / m; Er[m] = y * Er[m - 1] / m + 2 * U * W[m]; } return; }
        need_inv(M + q + 1); const double* iv = inv().data();
        double pw = W[0], pe = Er[0];
        for (int m = 1; m <= M; m++) {
            pw = (q * W[m] + y * pw) * iv[m + q];
            pe = (q * Er[m] + y * pe) * iv[m + q] + 3 * U * pw;
            W[m] = pw; Er[m] = pe;
        }
    }
    // add without error tracking (builds: additions only, which are stable); call seal() afterwards
    void add_fast(double x) {
        const double y = x - sig; ord++; const int q = ord; double* W = w.data();
        if (q == 0) { W[0] = 1; for (int m = 1; m <= M; m++) W[m] = y * W[m - 1] / m; return; }
        need_inv(M + q + 1); const double* iv = inv().data(); double pw = W[0];
        for (int m = 1; m <= M; m++) { pw = (q * W[m] + y * pw) * iv[m + q]; W[m] = pw; }
    }
    // error bound after a build by additions: each addition adds at most three roundings to every
    // entry and does not amplify earlier relative errors (nonnegative terms)
    void seal() { const double r = (3.0 * ord + 2.0) * U; for (int m = 0; m <= M; m++) e[m] = r * w[m]; }
    void remove(double x) {
        const double y = x - sig; const int Q = ord; ord--;
        if (Q == 0) { reset(sig, xmax_ok, 0.0); return; }
        double* W = w.data(); double* Er = e.data(); const double iQ = 1.0 / Q;
        for (int m = M; m >= 1; m--) {
            const double a = (m + Q) * W[m], b = y * W[m - 1];
            W[m] = (a - b) * iQ;
            Er[m] = ((m + Q) * Er[m] + y * Er[m - 1] + 3 * U * (a + b)) * iQ;
            if (W[m] < 0) W[m] = 0;                          // rounding below the error bound
        }
    }
    double sum() const { double s = 0; for (int m = 0; m <= M; m++) s += w[m]; return s; }
    double err() const { double s = 0; for (int m = 0; m <= M; m++) s += e[m]; return s; }
    bool accurate(double tol) const { return valid && err() <= tol * sum(); }
    double log_value() const { return sig - std::lgamma(ord + 1.0) + std::log(sum()); }   // log e[x_0..x_q]
    // build from energies E (nodes x = -beta E), with room below and above for later updates
    // (padding as in upmr: 0.05 spread + 1 below the smallest node, 0.15 spread + 4 above the largest)
    bool build(const double* E, int n, double beta) {
        double lo = 0, hi = 0;
        for (int i = 0; i < n; i++) { double x = -beta * E[i]; if (!i || x < lo) lo = x; if (!i || x > hi) hi = x; }
        const double sp = hi - lo;
        if (sp + 0.2 * sp + 5 > SMAX) { valid = false; return false; }
        reset(lo - 0.05 * sp - 1, hi, 0.15 * sp + 4);
        for (int i = 0; i < n; i++) add_fast(-beta * E[i]);
        seal(); return true;
    }
    void copy_from(const DDState& o) { w.assign(o.w.begin(), o.w.end()); e.assign(o.e.begin(), o.e.end()); ord = o.ord; M = o.M; sig = o.sig; xmax_ok = o.xmax_ok; valid = o.valid; }
};
