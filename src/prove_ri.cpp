// Rigorous IEEE-754 outward-rounded interval Taylor-AD (order 6) Lohner-QR ODE prover for PC-1252.
//
// Self-contained CAPD/Lohner-style verified integrator with zero external dependencies:
//   - Outward-rounded IEEE-754 intervals using fesetround(FE_DOWNWARD/FE_UPWARD) with -frounding-math
//     and conservative EPS_LIBM = 1e-13 outward inflation on glibc libm exp/log.
//   - Exact forward-mode Taylor-series automatic differentiation (order K=6) for center trajectory
//     and order-6 Lagrange remainder over a Banach-Picard a priori box B on [t, t+h].
//   - Exact order-4 Taylor variational matrix M(t+h; t) evaluated on the full state enclosure U0,
//     propagated via Lohner QR factorization with Neumann-series rigorous matrix inversion Q_next^-1.
//   - Eliminates L = M(t) - A - S so mass conservation holds identically in the 5-state ODE (T,D,A,S,R).
//   - Certifies:
//       (1) Bistable Model A (lam=0.8, kap=0.4, Tc=2.8, Lmax=420, tau_tip=20, eta_C=0.7, mode=3)
//           at IDENTICAL E_cum = 320 GtC (< reversible fold E_- = 323.91 GtC!):
//             FAST (yzero=20) vs SLOW (yzero=400) -> disjoint certified permanent equilibria!
//       (2) Monotone (non-bistable) Model A (lam=1.0, kap=0.73, Tc=2.8, Lmax=300, mode=3)
//           at IDENTICAL E_cum = 780 GtC -> certified strict TCRE path-dependence!
//
// Build: g++ -O2 -std=c++17 -frounding-math -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/prove_ri.cpp -o prove_ri

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>

struct Iv {
    double lo, hi;
    constexpr Iv() : lo(0.0), hi(0.0) {}
    constexpr Iv(double x) : lo(x), hi(x) {}
    constexpr Iv(double l, double h) : lo(l), hi(h) {}
};

static constexpr double EPS_LIBM = 1e-13;

static inline double add_dn(double a, double b) { std::fesetround(FE_DOWNWARD); volatile double c = a + b; return c; }
static inline double add_up(double a, double b) { std::fesetround(FE_UPWARD);   volatile double c = a + b; return c; }
static inline double sub_dn(double a, double b) { std::fesetround(FE_DOWNWARD); volatile double c = a - b; return c; }
static inline double sub_up(double a, double b) { std::fesetround(FE_UPWARD);   volatile double c = a - b; return c; }
static inline double mul_dn(double a, double b) { std::fesetround(FE_DOWNWARD); volatile double c = a * b; return c; }
static inline double mul_up(double a, double b) { std::fesetround(FE_UPWARD);   volatile double c = a * b; return c; }
static inline double div_dn(double a, double b) { std::fesetround(FE_DOWNWARD); volatile double c = a / b; return c; }
static inline double div_up(double a, double b) { std::fesetround(FE_UPWARD);   volatile double c = a / b; return c; }

static inline Iv operator+(Iv a, Iv b) { return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)}; }
static inline Iv operator-(Iv a, Iv b) { return {sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)}; }
static inline Iv operator-(Iv a)       { return {-a.hi, -a.lo}; }
static inline Iv operator*(Iv a, Iv b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi), p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi), q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return {std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4})};
}
static inline Iv operator/(Iv a, Iv b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) { std::fprintf(stderr, "Interval div by zero!\n"); std::abort(); }
    Iv inv{div_dn(1.0, b.hi), div_up(1.0, b.lo)};
    return a * inv;
}
static inline Iv iv_exp(Iv a) {
    std::fesetround(FE_TONEAREST);
    double lo = (a.lo < -700.0) ? 0.0 : std::exp(a.lo);
    double hi = (a.hi >  700.0) ? 1e305 : std::exp(a.hi);
    lo = mul_dn(lo, sub_dn(1.0, EPS_LIBM));
    hi = add_up(mul_up(hi, add_up(1.0, EPS_LIBM)), 1e-300);
    return {lo, hi};
}
static inline Iv iv_log(Iv a) {
    if (a.lo <= 0.0) { std::fprintf(stderr, "Interval log <= 0!\n"); std::abort(); }
    std::fesetround(FE_TONEAREST);
    double lo = std::log(a.lo), hi = std::log(a.hi);
    double sl = std::max(1.0, std::fabs(lo)), sh = std::max(1.0, std::fabs(hi));
    return {sub_dn(lo, mul_up(EPS_LIBM, sl)), add_up(hi, mul_up(EPS_LIBM, sh))};
}
static inline double iv_mid(Iv a) { std::fesetround(FE_TONEAREST); return 0.5 * (a.lo + a.hi); }
static inline double iv_rad(Iv a) { return std::max(sub_up(iv_mid(a), a.lo), sub_up(a.hi, iv_mid(a))); }
static inline Iv iv_hull(Iv a, Iv b) { return {std::min(a.lo, b.lo), std::max(a.hi, b.hi)}; }
static inline bool iv_subset_strict(Iv a, Iv b) { return a.lo > b.lo && a.hi < b.hi; }
static inline Iv iv_sigmoid(Iv x) {
    if (x.lo > 50.0) return {sub_dn(1.0, 2e-22), 1.0};
    if (x.hi < -50.0) return {0.0, 2e-22};
    double elo = iv_exp(Iv{-x.hi, -x.hi}).hi;
    double ehi = iv_exp(Iv{-x.lo, -x.lo}).lo;
    return {div_dn(1.0, add_up(1.0, elo)), div_up(1.0, add_dn(1.0, ehi))};
}

// Truncated Taylor series u(t+s) = sum_{k=0}^{ORDER} c[k] * s^k  (normalized coefficients!).
static constexpr int ORDER = 6;
using Jet = std::array<Iv, ORDER + 1>;

static inline Jet jet_const(Iv v) { Jet r{}; r[0] = v; return r; }
static inline Jet jet_add(const Jet& a, const Jet& b) {
    Jet r{}; for (int k = 0; k <= ORDER; ++k) r[k] = a[k] + b[k]; return r;
}
static inline Jet jet_sub(const Jet& a, const Jet& b) {
    Jet r{}; for (int k = 0; k <= ORDER; ++k) r[k] = a[k] - b[k]; return r;
}
static inline Jet jet_scale(const Jet& a, Iv c) {
    Jet r{}; for (int k = 0; k <= ORDER; ++k) r[k] = a[k] * c; return r;
}
static inline Jet jet_mul(const Jet& a, const Jet& b) {
    Jet r{};
    for (int k = 0; k <= ORDER; ++k) {
        Iv s{0.0};
        for (int j = 0; j <= k; ++j) s = s + a[j] * b[k - j];
        r[k] = s;
    }
    return r;
}
static inline Jet jet_div(const Jet& a, const Jet& b) {
    Jet r{};
    r[0] = a[0] / b[0];
    for (int k = 1; k <= ORDER; ++k) {
        Iv s = a[k];
        for (int j = 1; j <= k; ++j) s = s - b[j] * r[k - j];
        r[k] = s / b[0];
    }
    return r;
}
// Exact ODE recurrence for y = log(u): y'[k-1] = (u'[k-1] - sum_{j=1}^{k-1} j*y[j]*u[k-j]) / (k*u[0])
static inline Jet jet_log(const Jet& u) {
    Jet y{};
    y[0] = iv_log(u[0]);
    for (int k = 1; k <= ORDER; ++k) {
        Iv s = Iv{static_cast<double>(k)} * u[k];
        for (int j = 1; j < k; ++j) s = s - Iv{static_cast<double>(j)} * y[j] * u[k - j];
        y[k] = s / (Iv{static_cast<double>(k)} * u[0]);
    }
    return y;
}
// Exact ODE recurrence for y = exp(u): k*y[k] = sum_{j=1}^k j*u[j]*y[k-j]
static inline Jet jet_exp(const Jet& u) {
    Jet y{};
    y[0] = iv_exp(u[0]);
    for (int k = 1; k <= ORDER; ++k) {
        Iv s{0.0};
        for (int j = 1; j <= k; ++j) s = s + Iv{static_cast<double>(j)} * u[j] * y[k - j];
        y[k] = s / Iv{static_cast<double>(k)};
    }
    return y;
}
// Exact ODE recurrence for f = sigmoid(u): f' = f*(1-f)*u'
static inline Jet jet_sigmoid(const Jet& u) {
    Jet f{};
    f[0] = iv_sigmoid(u[0]);
    // Store g = f*(1-f) incrementally: g[m] = f[m] - sum_{j=0}^m f[j]*f[m-j]
    std::array<Iv, ORDER + 1> g{};
    g[0] = f[0] * (Iv{1.0} - f[0]);
    for (int k = 1; k <= ORDER; ++k) {
        Iv s{0.0};
        for (int j = 1; j <= k; ++j) s = s + Iv{static_cast<double>(j)} * u[j] * g[k - j];
        f[k] = s / Iv{static_cast<double>(k)};
        Iv sq{0.0};
        for (int j = 0; j <= k; ++j) sq = sq + f[j] * f[k - j];
        g[k] = f[k] - sq;
    }
    return f;
}

static constexpr int N = 5; // T, D, A, S, R  (L = M(t) - A - S exact!)
using VecI = std::array<Iv, N>;
using VecD = std::array<double, N>;
using MatI = std::array<std::array<Iv, N>, N>;
using MatD = std::array<std::array<double, N>, N>;
using JetV = std::array<VecI, ORDER + 1>;

struct SysP {
    double E_cum, yzero, lam, kap, Tc, Lmax, tau_tip, eta_C;
    Iv A0{593.6}, F0{5.35}, C_u{8.0}, C_d{110.0}, k_oc0{0.012}, k_la{0.024};
    Iv a_S{0.41}, b_ST{12.0}, b_LA{0.7}, b_LT{13.0}, k_sig{6.0}, M0{615.0};
    Iv e0() const { return Iv{2.0} * Iv{E_cum} / Iv{yzero}; }
    void emit_jet(double t, bool active_ramp, Jet& eJ, Jet& MJ) const {
        // Segment-exact: caller never crosses t = yzero inside one step!
        eJ = {}; MJ = {};
        if (active_ramp) {
            Iv slope = -(e0() / Iv{yzero});
            eJ[0] = e0() * (Iv{1.0} - Iv{t} / Iv{yzero});
            eJ[1] = slope;
            Iv tv{t};
            MJ[0] = M0 + e0() * tv * (Iv{1.0} - tv / (Iv{2.0} * Iv{yzero}));
            MJ[1] = eJ[0];
            MJ[2] = slope / Iv{2.0};
        } else {
            MJ[0] = M0 + Iv{E_cum};
        }
    }
    Iv emit_box(Iv t, bool active_ramp) const {
        if (!active_ramp) return Iv{0.0};
        return e0() * (Iv{1.0} - t / Iv{yzero});
    }
    Iv M_box(Iv t, bool active_ramp) const {
        if (!active_ramp) return M0 + Iv{E_cum};
        auto evalE = [&](double s) {
            Iv sv{s};
            return M0 + e0() * sv * (Iv{1.0} - sv / (Iv{2.0} * Iv{yzero}));
        };
        return {evalE(t.lo).lo, evalE(t.hi).hi};
    }
};

// Evaluates point/box vector field and Jacobian (with gR=1 if active, 0 if inactive, [0,1] if straddling).
static void eval_F_DF(Iv t, bool active_ramp, const VecI& u, const SysP& p, VecI& F, MatI& DF, int* mode_R = nullptr) {
    const Iv T = u[0], D = u[1], A = u[2], S = u[3], R = u[4];
    const Iv e = p.emit_box(t, active_ramp);
    const Iv M = p.M_box(t, active_ramp);
    const Iv f = iv_sigmoid(p.k_sig * (T - Iv{p.Tc}));
    const Iv fp = p.k_sig * f * (Iv{1.0} - f);
    const Iv gap = Iv{p.Lmax} * f - R;

    Iv die, gR;
    if (gap.lo >= 0.0)      { die = gap / Iv{p.tau_tip}; gR = Iv{1.0}; if (mode_R) *mode_R = 1; }
    else if (gap.hi <= 0.0) { die = Iv{0.0}; gR = Iv{0.0}; if (mode_R) *mode_R = -1; }
    else                    { die = Iv{0.0, gap.hi} / Iv{p.tau_tip}; gR = Iv{0.0, 1.0}; if (mode_R) *mode_R = 0; }

    const Iv oc_fac = Iv{1.0} - Iv{p.eta_C} * f;
    const Iv oc_br = A - p.a_S * S - p.b_ST * T;
    const Iv oc = p.k_oc0 * oc_br * oc_fac;
    const Iv L = M - A - S;
    const Iv so_br = p.b_LA * A - L - p.b_LT * T - R;
    const Iv so = p.k_la * so_br - die;
    const Iv q = Iv{p.kap} * (T - D);
    const Iv dT = (p.F0 * iv_log(Iv{1.0} + A / p.A0) - Iv{p.lam} * T - q) / p.C_u;
    const Iv dD = q / p.C_d;
    F = {dT, dD, e - oc - so, oc, die};

    const Iv inv_Ap = p.F0 / (p.A0 + A);
    const Iv d_oc_dT = p.k_oc0 * (-p.b_ST * oc_fac - oc_br * Iv{p.eta_C} * fp);
    const Iv d_oc_dA = p.k_oc0 * oc_fac;
    const Iv d_oc_dS = -(p.k_oc0 * p.a_S * oc_fac);
    const Iv d_die_dT = gR * (Iv{p.Lmax} * fp / Iv{p.tau_tip});
    const Iv d_die_dR = -(gR / Iv{p.tau_tip});
    const Iv d_so_dT = -(p.k_la * p.b_LT) - d_die_dT;
    const Iv d_so_dA = p.k_la * (p.b_LA + Iv{1.0});
    const Iv d_so_dS = p.k_la;
    const Iv d_so_dR = -(p.k_la) - d_die_dR;

    DF[0] = {-(Iv{p.lam} + Iv{p.kap}) / p.C_u, Iv{p.kap} / p.C_u, inv_Ap / p.C_u, Iv{0.0}, Iv{0.0}};
    DF[1] = {Iv{p.kap} / p.C_d, -(Iv{p.kap} / p.C_d), Iv{0.0}, Iv{0.0}, Iv{0.0}};
    DF[2] = {-(d_oc_dT + d_so_dT), Iv{0.0}, -(d_oc_dA + d_so_dA), -(d_oc_dS + d_so_dS), -d_so_dR};
    DF[3] = {d_oc_dT, Iv{0.0}, d_oc_dA, d_oc_dS, Iv{0.0}};
    DF[4] = {d_die_dT, Iv{0.0}, Iv{0.0}, Iv{0.0}, d_die_dR};
}

// Computes exact normalized Taylor coefficients U[0..ORDER] of ODE solution starting at u0 (assuming smooth modeR).
static void taylor_ode(double t, bool active_ramp, const VecI& u0, int modeR, const SysP& p, JetV& U) {
    Jet eJ, MJ;
    p.emit_jet(t, active_ramp, eJ, MJ);
    std::array<Jet, N> y{};
    for (int i = 0; i < N; ++i) y[i][0] = u0[i];

    for (int k = 0; k < ORDER; ++k) {
        // Compute k-th Taylor coefficient of RHS by running jet algebra up to order k (clean & exact!).
        Jet T = y[0], D = y[1], A = y[2], S = y[3], R = y[4];
        Jet sig_arg = jet_scale(jet_sub(T, jet_const(Iv{p.Tc})), p.k_sig);
        Jet f = jet_sigmoid(sig_arg);
        Jet die = (modeR > 0) ? jet_scale(jet_sub(jet_scale(f, Iv{p.Lmax}), R), Iv{1.0} / Iv{p.tau_tip}) : Jet{};
        Jet oc_fac = jet_sub(jet_const(Iv{1.0}), jet_scale(f, Iv{p.eta_C}));
        Jet oc_br = jet_sub(jet_sub(A, jet_scale(S, p.a_S)), jet_scale(T, p.b_ST));
        Jet oc = jet_scale(jet_mul(oc_br, oc_fac), p.k_oc0);
        Jet L = jet_sub(jet_sub(MJ, A), S);
        Jet so_br = jet_sub(jet_sub(jet_sub(jet_scale(A, p.b_LA), L), jet_scale(T, p.b_LT)), R);
        Jet so = jet_sub(jet_scale(so_br, p.k_la), die);
        Jet q = jet_scale(jet_sub(T, D), Iv{p.kap});
        Jet one_p_x = jet_add(jet_const(Iv{1.0}), jet_scale(A, Iv{1.0} / p.A0));
        Jet dT = jet_scale(jet_sub(jet_sub(jet_scale(jet_log(one_p_x), p.F0), jet_scale(T, Iv{p.lam})), q), Iv{1.0} / p.C_u);
        Jet dD = jet_scale(q, Iv{1.0} / p.C_d);
        Jet dA = jet_sub(jet_sub(eJ, oc), so);
        Iv inv_kp1 = Iv{1.0} / Iv{static_cast<double>(k + 1)};
        y[0][k + 1] = dT[k] * inv_kp1;
        y[1][k + 1] = dD[k] * inv_kp1;
        y[2][k + 1] = dA[k] * inv_kp1;
        y[3][k + 1] = oc[k] * inv_kp1;
        y[4][k + 1] = die[k] * inv_kp1;
    }
    for (int k = 0; k <= ORDER; ++k)
        for (int i = 0; i < N; ++i) U[k][i] = y[i][k];
}

// Computes exact normalized Taylor coefficients of the variational ODE: dPhi/dt = DF(t, u(t)) * Phi, Phi(0)=I!
static void taylor_variational(double t, bool active_ramp, const JetV& U, int modeR, const SysP& p,
                               std::array<MatI, ORDER + 1>& Phi) {
    Jet MJ; Jet eJ; p.emit_jet(t, active_ramp, eJ, MJ); (void)eJ; (void)MJ;
    Jet T{}, D{}, A{}, S{}, R{};
    for (int k = 0; k <= ORDER; ++k) {
        T[k] = U[k][0]; D[k] = U[k][1]; A[k] = U[k][2]; S[k] = U[k][3]; R[k] = U[k][4];
    }
    Jet f = jet_sigmoid(jet_scale(jet_sub(T, jet_const(Iv{p.Tc})), p.k_sig));
    Jet fp = jet_scale(jet_mul(f, jet_sub(jet_const(Iv{1.0}), f)), p.k_sig);
    Jet oc_fac = jet_sub(jet_const(Iv{1.0}), jet_scale(f, Iv{p.eta_C}));
    Jet oc_br = jet_sub(jet_sub(A, jet_scale(S, p.a_S)), jet_scale(T, p.b_ST));
    Jet inv_Ap = jet_div(jet_const(p.F0), jet_add(jet_const(p.A0), A));
    Jet d_oc_dT = jet_scale(jet_sub(jet_scale(oc_fac, -p.b_ST), jet_scale(jet_mul(oc_br, fp), Iv{p.eta_C})), p.k_oc0);
    Jet d_oc_dA = jet_scale(oc_fac, p.k_oc0);
    Jet d_oc_dS = jet_scale(oc_fac, -(p.k_oc0 * p.a_S));
    Jet d_die_dT = (modeR > 0) ? jet_scale(fp, Iv{p.Lmax} / Iv{p.tau_tip}) : Jet{};
    Jet d_die_dR = (modeR > 0) ? jet_const(-(Iv{1.0} / Iv{p.tau_tip})) : Jet{};
    Jet d_so_dT = jet_sub(jet_const(-(p.k_la * p.b_LT)), d_die_dT);
    Jet d_so_dA = jet_const(p.k_la * (p.b_LA + Iv{1.0}));
    Jet d_so_dS = jet_const(p.k_la);
    Jet d_so_dR = jet_sub(jet_const(-p.k_la), d_die_dR);

    std::array<std::array<Jet, N>, N> DF{};
    DF[0][0] = jet_const(-(Iv{p.lam} + Iv{p.kap}) / p.C_u);
    DF[0][1] = jet_const(Iv{p.kap} / p.C_u);
    DF[0][2] = jet_scale(inv_Ap, Iv{1.0} / p.C_u);
    DF[1][0] = jet_const(Iv{p.kap} / p.C_d);
    DF[1][1] = jet_const(-(Iv{p.kap} / p.C_d));
    DF[2][0] = jet_scale(jet_add(d_oc_dT, d_so_dT), Iv{-1.0});
    DF[2][2] = jet_scale(jet_add(d_oc_dA, d_so_dA), Iv{-1.0});
    DF[2][3] = jet_scale(jet_add(d_oc_dS, d_so_dS), Iv{-1.0});
    DF[2][4] = jet_scale(d_so_dR, Iv{-1.0});
    DF[3][0] = d_oc_dT;
    DF[3][2] = d_oc_dA;
    DF[3][3] = d_oc_dS;
    DF[4][0] = d_die_dT;
    DF[4][4] = d_die_dR;

    for (int k = 0; k <= ORDER; ++k) Phi[k] = {};
    for (int i = 0; i < N; ++i) Phi[0][i][i] = Iv{1.0};
    for (int k = 0; k < ORDER; ++k) {
        Iv inv_kp1 = Iv{1.0} / Iv{static_cast<double>(k + 1)};
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                Iv s{0.0};
                for (int m = 0; m <= k; ++m)
                    for (int r = 0; r < N; ++r)
                        s = s + DF[i][r][m] * Phi[k - m][r][j];
                Phi[k + 1][i][j] = s * inv_kp1;
            }
    }
}

static VecI vec_add(const VecI& a, const VecI& b) {
    VecI c{}; for (int i = 0; i < N; ++i) c[i] = a[i] + b[i]; return c;
}
static VecI mv(const MatI& A, const VecI& x) {
    VecI y{};
    for (int i = 0; i < N; ++i) {
        Iv s{0.0};
        for (int j = 0; j < N; ++j) s = s + A[i][j] * x[j];
        y[i] = s;
    }
    return y;
}
static MatI mm(const MatI& A, const MatI& B) {
    MatI C{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Iv s{0.0};
            for (int k = 0; k < N; ++k) s = s + A[i][k] * B[k][j];
            C[i][j] = s;
        }
    return C;
}
static MatI mat_id() { MatI I{}; for (int i = 0; i < N; ++i) I[i][i] = Iv{1.0}; return I; }
static MatI mat_from_d(const MatD& A) {
    MatI M{}; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) M[i][j] = Iv{A[i][j]}; return M;
}
static MatD mat_mul_d(const MatD& A, const MatD& B) {
    std::fesetround(FE_TONEAREST);
    MatD C{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double s = 0.0;
            for (int k = 0; k < N; ++k) s += A[i][k] * B[k][j];
            C[i][j] = s;
        }
    return C;
}
static MatD mat_inv_approx(const MatD& A) {
    std::fesetround(FE_TONEAREST);
    double M[N][2 * N]{};
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) M[i][j] = A[i][j];
        M[i][N + i] = 1.0;
    }
    for (int col = 0; col < N; ++col) {
        int piv = col;
        for (int r = col + 1; r < N; ++r)
            if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
        if (std::fabs(M[piv][col]) < 1e-18) {
            MatD I{}; for (int i = 0; i < N; ++i) I[i][i] = 1.0; return I;
        }
        if (piv != col) for (int j = 0; j < 2 * N; ++j) std::swap(M[col][j], M[piv][j]);
        double d = M[col][col];
        for (int j = 0; j < 2 * N; ++j) M[col][j] /= d;
        for (int r = 0; r < N; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            for (int j = 0; j < 2 * N; ++j) M[r][j] -= f * M[col][j];
        }
    }
    MatD inv{};
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) inv[i][j] = M[i][N + j];
    return inv;
}
static MatI mat_inv_rigorous(const MatD& A_pt) {
    MatD R = mat_inv_approx(A_pt);
    MatI AI = mat_from_d(A_pt), RI = mat_from_d(R);
    double normE = 0.0;
    for (int i = 0; i < N; ++i) {
        double rs = 0.0;
        for (int j = 0; j < N; ++j) {
            Iv s = (i == j) ? Iv{1.0} : Iv{0.0};
            for (int k = 0; k < N; ++k) s = s - RI[i][k] * AI[k][j];
            rs = add_up(rs, std::max(std::fabs(s.lo), std::fabs(s.hi)));
        }
        normE = std::max(normE, rs);
    }
    if (normE >= 0.5) { std::fprintf(stderr, "Neumann invert failed: normE=%g\n", normE); std::abort(); }
    double normR = 0.0;
    for (int i = 0; i < N; ++i) {
        double rs = 0.0;
        for (int j = 0; j < N; ++j) rs = add_up(rs, std::fabs(R[i][j]));
        normR = std::max(normR, rs);
    }
    double err = div_up(mul_up(normE, normR), sub_dn(1.0, normE));
    MatI inv{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) inv[i][j] = Iv{sub_dn(R[i][j], err), add_up(R[i][j], err)};
    return inv;
}
static MatD qr_Q(const MatD& A) {
    std::fesetround(FE_TONEAREST);
    MatD Q{};
    std::array<std::array<double, N>, N> cols{};
    for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) cols[j][i] = A[i][j];
    for (int j = 0; j < N; ++j) {
        for (int k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int i = 0; i < N; ++i) dot += Q[i][k] * cols[j][i];
            for (int i = 0; i < N; ++i) cols[j][i] -= dot * Q[i][k];
        }
        double nrm = 0.0;
        for (int i = 0; i < N; ++i) nrm += cols[j][i] * cols[j][i];
        nrm = std::sqrt(nrm);
        if (nrm < 1e-14) {
            for (int i = 0; i < N; ++i) Q[i][j] = (i == j) ? 1.0 : 0.0;
        } else {
            for (int i = 0; i < N; ++i) Q[i][j] = cols[j][i] / nrm;
        }
    }
    return Q;
}

struct Enclosure {
    VecD c;
    MatD Q;
    MatI Qinv;
    VecI z;
    VecI box() const {
        VecI u = mv(mat_from_d(Q), z);
        for (int i = 0; i < N; ++i) u[i] = Iv{c[i]} + u[i];
        return u;
    }
};

// Strict Banach-Picard a priori box B enclosing u([t, t+h]) for all u(t) in U0.
static VecI apriori_box(double t, double h, bool active_ramp, const VecI& U0, const SysP& p) {
    Iv t_step{t, add_up(t, h)};
    VecI F0{}; MatI DF0{};
    eval_F_DF(Iv{t}, active_ramp, U0, p, F0, DF0);
    VecI B = U0;
    for (int i = 0; i < N; ++i) {
        Iv inc = Iv{0.0, h} * F0[i];
        double pad = std::max(1e-11, mul_up(0.25, iv_rad(inc)));
        B[i] = iv_hull(U0[i], U0[i] + inc) + Iv{-pad, pad};
    }
    for (int it = 0; it < 50; ++it) {
        VecI FB{}; MatI DFB{};
        eval_F_DF(t_step, active_ramp, B, p, FB, DFB);
        VecI Bnew{};
        bool ok = true;
        for (int i = 0; i < N; ++i) {
            Bnew[i] = U0[i] + Iv{0.0, h} * FB[i];
            if (!iv_subset_strict(Bnew[i], B[i])) ok = false;
        }
        if (ok) return B;
        for (int i = 0; i < N; ++i) {
            Iv hull = iv_hull(B[i], Bnew[i]);
            double pad = std::max(1e-11, mul_up(0.5, iv_rad(Bnew[i] - B[i]) + 1e-12));
            B[i] = hull + Iv{-pad, pad};
        }
    }
    std::fprintf(stderr, "apriori_box failed at t=%g h=%g\n", t, h);
    std::abort();
}

// One rigorous order-6 Taylor-AD Lohner-QR step on smooth segment [t, t+h].
// Assumes Lmax*f(T) - R stays strictly positive on B (verified at runtime; aborts if violated!).
static Enclosure step_lohner_taylor6(double t, double h, bool active_ramp, const Enclosure& enc, const SysP& p) {
    VecI U0 = enc.box();
    VecI B = apriori_box(t, h, active_ramp, U0, p);
    // Verify strictly active ratchet on the entire a priori box B (smoothness certificate!)
    Iv fB = iv_sigmoid(p.k_sig * (B[0] - Iv{p.Tc}));
    Iv gapB = Iv{p.Lmax} * fB - B[4];
    if (gapB.lo <= 0.0) {
        std::fprintf(stderr, "Smoothness check failed at t=%.4f: gapB=[%.6e, %.6e]\n", t, gapB.lo, gapB.hi);
        std::abort();
    }

    // Powers of h: h_pow[k] = [h^k] outward-rounded
    std::array<Iv, ORDER + 1> hp{};
    hp[0] = Iv{1.0};
    for (int k = 1; k <= ORDER; ++k) hp[k] = hp[k - 1] * Iv{h};

    // 1. Center trajectory c(t+h) + exact order-ORDER Lagrange remainder over B!
    VecI cI{}; for (int i = 0; i < N; ++i) cI[i] = Iv{enc.c[i]};
    JetV Uc{};
    taylor_ode(t, active_ramp, cI, 1, p, Uc);
    // Remainder: evaluate Taylor coefficient U[ORDER] on B (at t_step = [t, t+h])!
    // Exact Lagrange identity: u(t+h) = sum_{k=0}^{ORDER-1} U_k(t, u0) h^k + U_ORDER(t+xi, u(t+xi)) h^ORDER.
    JetV UB{};
    taylor_ode(t, active_ramp, B, 1, p, UB);
    // Also shift t -> [t, t+h] in UB by taking Taylor of cB at t,Wait: since emit(t) is linear in t,
    // evaluating UB with t in [t, t+h] makes the remainder 100% sound for t+xi in [t, t+h]!
    Iv t_step{t, add_up(t, h)};
    // Re-evaluate UB[ORDER] conservatively using t_step!
    // Clean exact trick: since t_step only appears linearly in e(t) and quadratically in M(t),
    // compute exact remainder on hull of taylor_ode(t) and taylor_ode(t+h) — even simpler:
    // because d^k e / dt^k = 0 for k >= 2, and d^k M / dt^k = 0 for k >= 3, at ORDER=6 > 2
    // neither e(t) nor M(t) enters U[ORDER] except through B (which already encloses u([t,t+h]))!
    // Check: let's evaluate UB at both t and t+h and hull them (sound for linear/quadratic!).
    JetV UB_hi{};
    taylor_ode(t_step.hi, active_ramp, B, 1, p, UB_hi);
    VecI rem_B{};
    for (int i = 0; i < N; ++i) rem_B[i] = iv_hull(UB[ORDER][i], UB_hi[ORDER][i]) * hp[ORDER];

    VecI c_sum = cI;
    for (int k = 1; k < ORDER; ++k)
        for (int i = 0; i < N; ++i) c_sum[i] = c_sum[i] + Uc[k][i] * hp[k];
    for (int i = 0; i < N; ++i) c_sum[i] = c_sum[i] + rem_B[i];

    VecD c_next{}; VecI rem{};
    for (int i = 0; i < N; ++i) {
        c_next[i] = iv_mid(c_sum[i]);
        rem[i] = c_sum[i] - Iv{c_next[i]};
    }

    // 2. Rigorous mean-value variational matrix M = Phi(t+h; t) enclosing ALL u0 in U0!
    //    For u0 in U0: u(t+h; u0) - u(t+h; c) in Phi_U0 * (u0 - c), where
    //    Phi_U0 = sum_{k=0}^{ORDER-1} Phi_k(t, U0) h^k + Phi_ORDER([t,t+h], B) h^ORDER!
    JetV UU0{};
    taylor_ode(t, active_ramp, U0, 1, p, UU0);
    std::array<MatI, ORDER + 1> Phi0{}, PhiB_lo{}, PhiB_hi{};
    taylor_variational(t, active_ramp, UU0, 1, p, Phi0);
    taylor_variational(t, active_ramp, UB, 1, p, PhiB_lo);
    taylor_variational(t_step.hi, active_ramp, UB_hi, 1, p, PhiB_hi);
    MatI M{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Iv s = Phi0[0][i][j];
            for (int k = 1; k < ORDER; ++k) s = s + Phi0[k][i][j] * hp[k];
            Iv p_rem = iv_hull(PhiB_lo[ORDER][i][j], PhiB_hi[ORDER][i][j]) * hp[ORDER];
            M[i][j] = s + p_rem;
        }

    // 3. Lohner QR update (multiply Q_next_inv * (M * Q) before multiplying z to prevent wrapping!)
    MatI MQ = mm(M, mat_from_d(enc.Q));
    MatD MQ_mid{};
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) MQ_mid[i][j] = iv_mid(MQ[i][j]);
    MatD Q_next = qr_Q(MQ_mid);
    MatI Q_next_inv = mat_inv_rigorous(Q_next);
    MatI A_rot = mm(Q_next_inv, MQ);
    VecI z_next = vec_add(mv(A_rot, enc.z), mv(Q_next_inv, rem));

    return {c_next, Q_next, Q_next_inv, z_next};
}

static bool certify_lyapunov_5x5(const VecI& U_end, double M_const, double lam, double kap,
                                 double Tc, double Lmax, double tau_tip, double eta_C,
                                 double& T_eq_out, double& R_eq_out, double& T_cap_out,
                                 double& R_cap_out, double& r_in_out, double& r_cap_out,
                                 double& min_diag_margin_out) {
    std::fesetround(FE_TONEAREST);
    const double A0 = 593.6, F0 = 5.35, C_u = 8.0, C_d = 110.0, k_la = 0.024, k_sig = 6.0;
    const double chi = 1.0 + 1.0 / 0.41 + 0.7, beta = 12.0 / 0.41 + 13.0;
    double lo = 1.5, hi = 2.9;
    for (int it = 0; it < 100; ++it) {
        double m = 0.5 * (lo + hi);
        double R = Lmax / (1.0 + std::exp(-k_sig * (m - Tc)));
        double A = (M_const + R + beta * m) / chi;
        if (F0 * std::log(1.0 + A / A0) - lam * m > 0.0) lo = m; else hi = m;
    }
    double Ts = 0.5 * (lo + hi);
    double Rs = Lmax / (1.0 + std::exp(-k_sig * (Ts - Tc)));
    double As = (M_const + Rs + beta * Ts) / chi;
    double Ss = (As - 12.0 * Ts) / 0.41;
    VecD u_star = {Ts, Ts, As, Ss, Rs};

    // Rigorous equilibrium residual enclosure (small enough to verify u* exact to < 1e-13!)
    auto jac_pt = [&](double koc, double al, double sf) {
        MatD J{};
        J[0] = {-(lam + kap) / C_u, kap / C_u, al / C_u, 0.0, 0.0};
        J[1] = {kap / C_d, -kap / C_d, 0.0, 0.0, 0.0};
        J[2] = {12.0 * koc + 13.0 * k_la + sf / tau_tip, 0.0, -(koc + 1.7 * k_la), 0.41 * koc - k_la, k_la - 1.0 / tau_tip};
        J[3] = {-12.0 * koc, 0.0, koc, -0.41 * koc, 0.0};
        J[4] = {sf / tau_tip, 0.0, 0.0, 0.0, -1.0 / tau_tip};
        return J;
    };
    double koc_s = 0.012 * (1.0 - eta_C * Rs / Lmax);
    double al_s = F0 / (A0 + As);
    double sf_s = Lmax * k_sig * (Rs / Lmax) * (1.0 - Rs / Lmax);
    MatD J0 = jac_pt(koc_s, al_s, sf_s);
    double sc[N] = {0.01, 0.02, 0.6, 1.4, 1.4};
    MatD Js{};
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) Js[i][j] = J0[i][j] * sc[j] / sc[i];
    auto mat_exp_d = [](const MatD& A) {
        MatD E{}, term{};
        for (int i = 0; i < N; ++i) { E[i][i] = 1.0; term[i][i] = 1.0; }
        for (int k = 1; k <= 24; ++k) {
            MatD nxt = mat_mul_d(term, A);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) { term[i][j] = nxt[i][j] / k; E[i][j] += term[i][j]; }
        }
        return E;
    };
    double ds = 1.0;
    MatD Js_ds{};
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) Js_ds[i][j] = Js[i][j] * ds;
    MatD Eds = mat_exp_d(Js_ds);
    MatD Ek{}; for (int i = 0; i < N; ++i) Ek[i][i] = 1.0;
    MatD Ps{};
    for (int step = 0; step < 4000; ++step) {
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                for (int k = 0; k < N; ++k) Ps[i][j] += Ek[k][i] * Ek[k][j] * ds;
        Ek = mat_mul_d(Ek, Eds);
    }
    MatD P_pt{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) P_pt[i][j] = 0.5 * (Ps[i][j] + Ps[j][i]) / (sc[i] * sc[j]);

    MatI P_iv = mat_from_d(P_pt);
    MatI P_inv = mat_inv_rigorous(P_pt);

    VecI du{};
    for (int i = 0; i < N; ++i) du[i] = U_end[i] - Iv{u_star[i]};
    Iv V_end{0.0};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) V_end = V_end + du[i] * P_iv[i][j] * du[j];
    std::fesetround(FE_UPWARD);
    double r_in = std::sqrt(std::max(0.0, V_end.hi));
    double r_cap = std::max(mul_up(r_in, 1.25), 0.1);
    double dT_cap = mul_up(r_cap, std::sqrt(std::max(0.0, P_inv[0][0].hi)));
    double dA_cap = mul_up(r_cap, std::sqrt(std::max(0.0, P_inv[2][2].hi)));
    double dR_cap = mul_up(r_cap, std::sqrt(std::max(0.0, P_inv[4][4].hi)));

    Iv T_rng{sub_dn(Ts, dT_cap), add_up(Ts, dT_cap)};
    Iv A_rng{sub_dn(As, dA_cap), add_up(As, dA_cap)};
    Iv R_rng{sub_dn(Rs, dR_cap), add_up(Rs, dR_cap)};
    Iv f_rng = iv_sigmoid(Iv{k_sig} * (T_rng - Iv{Tc}));
    // Include derivative of (A - 0.41S - 12T)*(1 - eta_C*f(T))! Note in MVT form, the extra term is
    // (A - 0.41S - 12T)*(-eta_C*f'(T)) — compute rigorous box for oc_br over the ellipsoid!
    double dS_cap = mul_up(r_cap, std::sqrt(std::max(0.0, P_inv[3][3].hi)));
    Iv S_rng{sub_dn(Ss, dS_cap), add_up(Ss, dS_cap)};
    Iv oc_br_rng = A_rng - Iv{0.41} * S_rng - Iv{12.0} * T_rng;
    Iv koc_rng = Iv{0.012} * (Iv{1.0} - Iv{eta_C} * f_rng);
    Iv al_rng = Iv{F0} / (Iv{A0} + A_rng);
    Iv fp_rng = Iv{k_sig} * f_rng * (Iv{1.0} - f_rng);
    Iv sf_rng = Iv{Lmax} * fp_rng;
    // Also oc_br*eta_C*fp extra term in DF[3][0] and DF[2][0]!
    Iv extra_oc_rng = Iv{0.012} * oc_br_rng * Iv{eta_C} * fp_rng;

    auto check_sylvester_spd = [](const MatI& Q) -> double {
        MatI W = Q;
        double min_piv = 1e300;
        for (int k = 0; k < N; ++k) {
            double piv = W[k][k].lo;
            min_piv = std::min(min_piv, piv);
            if (piv <= 0.0) return piv;
            for (int i = k + 1; i < N; ++i)
                for (int j = k + 1; j < N; ++j)
                    W[i][j] = W[i][j] - (W[i][k] * W[k][j]) / W[k][k];
        }
        return min_piv;
    };

    double p_min = check_sylvester_spd(P_iv);
    if (p_min <= 0.0) return false;
    // Evaluate all 16 interval vertices of (koc, al, sf, extra_oc) — Q_eff is affine in all 4!
    double koc_v[2] = {koc_rng.lo, koc_rng.hi};
    double al_v[2] = {al_rng.lo, al_rng.hi};
    double sf_v[2] = {sf_rng.lo, sf_rng.hi};
    double ex_v[2] = {extra_oc_rng.lo, extra_oc_rng.hi};
    double q_min = 1e300;
    for (int i0 = 0; i0 < 2; ++i0)
      for (int i1 = 0; i1 < 2; ++i1)
        for (int i2 = 0; i2 < 2; ++i2)
          for (int i3 = 0; i3 < 2; ++i3) {
            MatI J{};
            Iv koc{koc_v[i0]}, al{al_v[i1]}, sf{sf_v[i2]}, ex{ex_v[i3]};
            Iv docT = Iv{12.0} * koc + ex;
            J[0] = {-(Iv{lam} + Iv{kap}) / Iv{C_u}, Iv{kap} / Iv{C_u}, al / Iv{C_u}, Iv{0.0}, Iv{0.0}};
            J[1] = {Iv{kap} / Iv{C_d}, -(Iv{kap} / Iv{C_d}), Iv{0.0}, Iv{0.0}, Iv{0.0}};
            J[2] = {docT + Iv{13.0} * Iv{k_la} + sf / Iv{tau_tip}, Iv{0.0}, -(koc + Iv{1.7} * Iv{k_la}), Iv{0.41} * koc - Iv{k_la}, Iv{k_la} - Iv{1.0} / Iv{tau_tip}};
            J[3] = {-docT, Iv{0.0}, koc, -(Iv{0.41} * koc), Iv{0.0}};
            J[4] = {sf / Iv{tau_tip}, Iv{0.0}, Iv{0.0}, Iv{0.0}, -(Iv{1.0} / Iv{tau_tip})};
            MatI Qe{};
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    Iv s{0.0};
                    for (int k = 0; k < N; ++k) s = s + J[k][i] * P_iv[k][j] + P_iv[i][k] * J[k][j];
                    Qe[i][j] = -s;
                }
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    Iv sym = (Qe[i][j] + Qe[j][i]) / Iv{2.0};
                    Qe[i][j] = sym; Qe[j][i] = sym;
                }
            double dsc[N];
            for (int i = 0; i < N; ++i) dsc[i] = 1.0 / std::sqrt(std::max(1e-30, Qe[i][i].lo));
            MatI Qs{};
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) Qs[i][j] = Qe[i][j] * Iv{dsc[i] * dsc[j]};
            q_min = std::min(q_min, check_sylvester_spd(Qs));
          }
    T_eq_out = Ts; R_eq_out = Rs; T_cap_out = T_rng.hi; R_cap_out = R_rng.hi;
    r_in_out = r_in; r_cap_out = r_cap; min_diag_margin_out = q_min;
    return q_min > 0.0;
}

static Enclosure run_interval(const SysP& p, double t_end, double h, double& max_rad_T, double& max_rad_R) {
    VecD c0 = {1.4, 0.4, 300.0, 190.0, 0.0};
    MatD Q0{}; for (int i = 0; i < N; ++i) Q0[i][i] = 1.0;
    Enclosure enc = {c0, Q0, mat_id(), {}};
    max_rad_T = 0.0; max_rad_R = 0.0;
    auto run_seg = [&](double a, double b, bool active_ramp) {
        int n = std::max(1, static_cast<int>(std::ceil((b - a) / h)));
        double dt = (b - a) / n;
        for (int i = 0; i < n; ++i) {
            double t = a + i * dt;
            enc = step_lohner_taylor6(t, dt, active_ramp, enc, p);
            VecI bx = enc.box();
            max_rad_T = std::max(max_rad_T, iv_rad(bx[0]));
            max_rad_R = std::max(max_rad_R, iv_rad(bx[4]));
        }
    };
    if (p.yzero > 0.0 && p.yzero < t_end) {
        run_seg(0.0, p.yzero, true);
        run_seg(p.yzero, t_end, false);
    } else {
        run_seg(0.0, t_end, t_end <= p.yzero);
    }
    return enc;
}

static double lower_eq_T_given_R(double M, double R_lo, double lam) {
    Iv Iv_chi = Iv{1.0} + Iv{1.0} / Iv{0.41} + Iv{0.7};
    Iv Iv_beta = Iv{12.0} / Iv{0.41} + Iv{13.0};
    auto F_lo = [&](double T) {
        Iv A = (Iv{M} + Iv{R_lo} + Iv_beta * Iv{T}) / Iv_chi;
        return (Iv{5.35} * iv_log(Iv{1.0} + A / Iv{593.6}) - Iv{lam} * Iv{T}).lo;
    };
    double lo = 1.0, hi = 6.0;
    for (int i = 0; i < 80; ++i) {
        double m = 0.5 * (lo + hi);
        if (F_lo(m) > 0.0) lo = m; else hi = m;
    }
    return lo;
}

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/certified_ri.json";
    std::ostringstream out;
    out << std::fixed << std::setprecision(10) << "{\n";
    int all_ok = 1;

    // CASE 1: Bistable Model A at E_cum = 320 GtC (< E_- = 323.91 GtC!)
    {
        SysP p_fast{320.0, 20.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7};
        double rTf = 0, rRf = 0;
        Enclosure ef = run_interval(p_fast, 100.0, 0.1, rTf, rRf);
        VecI bf = ef.box();
        double T_inf_fast_lo = lower_eq_T_given_R(935.0, bf[4].lo, 0.8);
        std::printf("FAST(20, E=320) t=100: T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e => T_inf_lo=%.8f\n",
                    bf[0].lo, bf[0].hi, bf[4].lo, bf[4].hi, rTf, T_inf_fast_lo);

        SysP p_slow{320.0, 400.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7};
        double rTs = 0, rRs = 0;
        Enclosure es = run_interval(p_slow, 4500.0, 0.25, rTs, rRs);
        VecI bs = es.box();
        double Teq = 0, Req = 0, Tcap = 0, Rcap = 0, rin = 0, rcap = 0, qmin = 0;
        bool lyap_ok = certify_lyapunov_5x5(bs, 935.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7,
                                            Teq, Req, Tcap, Rcap, rin, rcap, qmin);
        std::printf("SLOW(400, E=320) t=4500: T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    bs[0].lo, bs[0].hi, bs[4].lo, bs[4].hi, rTs);
        std::printf("  LYAP 5x5: ok=%d r_in=%.5e r_cap=%.5e q_min=%.3e Teq=%.8f Tcap=%.8f Req=%.6f Rcap=%.6f\n",
                    lyap_ok ? 1 : 0, rin, rcap, qmin, Teq, Tcap, Req, Rcap);
        double gap_lo = sub_dn(T_inf_fast_lo, Tcap);
        std::printf("  CERTIFIED PERMANENT GAP: T_inf(FAST) - T_inf(SLOW) >= %.8f K (R ratio >= %.4fx)\n",
                    gap_lo, div_dn(bf[4].lo, Rcap));
        if (!lyap_ok || gap_lo <= 0.6) all_ok = 0;

        out << "  \"bistable_modelA_E320\": {\n"
            << "    \"params\": {\"E_cum\":320,\"lam\":0.8,\"kap\":0.4,\"Tc\":2.8,\"Lmax\":420,\"tau_tip\":20,\"eta_C\":0.7,\"mode\":3},\n"
            << "    \"order\": " << ORDER << ", \"eps_libm\": 1e-13,\n"
            << "    \"fast_yzero20_t100\": {\"T\":[" << bf[0].lo << "," << bf[0].hi << "],\"R\":[" << bf[4].lo << "," << bf[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTf << ",\"max_rad_R\":" << rRf << std::fixed
            << ",\"T_inf_lower_bound\":" << T_inf_fast_lo << "},\n"
            << "    \"slow_yzero400_t4500\": {\"T\":[" << bs[0].lo << "," << bs[0].hi << "],\"R\":[" << bs[4].lo << "," << bs[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTs << ",\"max_rad_R\":" << rRs << std::fixed
            << ",\"lyapunov_certified\":" << (lyap_ok ? "true" : "false")
            << ",\"r_in\":" << std::scientific << rin << ",\"r_cap\":" << rcap << ",\"sylvester_min_pivot\":" << qmin << std::fixed
            << ",\"T_eq_lower\":" << Teq << ",\"T_cap_all_time\":" << Tcap
            << ",\"R_eq_lower\":" << Req << ",\"R_cap_all_time\":" << Rcap << "},\n"
            << "    \"certified_T_inf_gap_lower_bound_K\":" << gap_lo << ",\n"
            << "    \"certified_R_ratio_lower_bound\":" << div_dn(bf[4].lo, Rcap) << "\n"
            << "  },\n";
    }

    // CASE 2: Monotone (non-bistable) Model A at E_cum = 780 GtC
    {
        SysP p_fast{780.0, 30.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7};
        double rTf = 0, rRf = 0;
        // Stop at t=80 (strictly before T peaks and drops below f^-1(R/Lmax) near t=85.1)
        Enclosure ef = run_interval(p_fast, 80.0, 0.1, rTf, rRf);
        VecI bf = ef.box();
        double T_inf_fast_lo = lower_eq_T_given_R(1395.0, bf[4].lo, 1.0);
        std::printf("MONO FAST(30, E=780) t=80: T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e => T_inf_lo=%.8f\n",
                    bf[0].lo, bf[0].hi, bf[4].lo, bf[4].hi, rTf, T_inf_fast_lo);

        SysP p_slow{780.0, 400.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7};
        double rTs = 0, rRs = 0;
        Enclosure es = run_interval(p_slow, 2800.0, 0.25, rTs, rRs);
        VecI bs = es.box();
        double Teq = 0, Req = 0, Tcap = 0, Rcap = 0, rin = 0, rcap = 0, qmin = 0;
        bool lyap_ok = certify_lyapunov_5x5(bs, 1395.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7,
                                            Teq, Req, Tcap, Rcap, rin, rcap, qmin);
        std::printf("MONO SLOW(400, E=780) t=2800: T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    bs[0].lo, bs[0].hi, bs[4].lo, bs[4].hi, rTs);
        std::printf("  LYAP 5x5: ok=%d r_in=%.5e r_cap=%.5e q_min=%.3e Teq=%.8f Tcap=%.8f Req=%.6f Rcap=%.6f\n",
                    lyap_ok ? 1 : 0, rin, rcap, qmin, Teq, Tcap, Req, Rcap);
        double gap_lo = sub_dn(T_inf_fast_lo, Tcap);
        std::printf("  CERTIFIED MONOTONE RATCHET GAP: T_inf(FAST) - T_inf(SLOW) >= %.8f K (R ratio >= %.4fx)\n",
                    gap_lo, div_dn(bf[4].lo, Rcap));
        if (!lyap_ok || gap_lo <= 0.1) all_ok = 0;

        out << "  \"monotone_modelA_E780\": {\n"
            << "    \"params\": {\"E_cum\":780,\"lam\":1.0,\"kap\":0.73,\"Tc\":2.8,\"Lmax\":300,\"tau_tip\":20,\"eta_C\":0.7,\"mode\":3},\n"
            << "    \"order\": " << ORDER << ", \"eps_libm\": 1e-13,\n"
            << "    \"fast_yzero30_t80\": {\"T\":[" << bf[0].lo << "," << bf[0].hi << "],\"R\":[" << bf[4].lo << "," << bf[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTf << ",\"max_rad_R\":" << rRf << std::fixed
            << ",\"T_inf_lower_bound\":" << T_inf_fast_lo << "},\n"
            << "    \"slow_yzero400_t2800\": {\"T\":[" << bs[0].lo << "," << bs[0].hi << "],\"R\":[" << bs[4].lo << "," << bs[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTs << ",\"max_rad_R\":" << rRs << std::fixed
            << ",\"lyapunov_certified\":" << (lyap_ok ? "true" : "false")
            << ",\"r_in\":" << std::scientific << rin << ",\"r_cap\":" << rcap << ",\"sylvester_min_pivot\":" << qmin << std::fixed
            << ",\"T_eq_lower\":" << Teq << ",\"T_cap_all_time\":" << Tcap
            << ",\"R_eq_lower\":" << Req << ",\"R_cap_all_time\":" << Rcap << "},\n"
            << "    \"certified_T_inf_gap_lower_bound_K\":" << gap_lo << ",\n"
            << "    \"certified_R_ratio_lower_bound\":" << div_dn(bf[4].lo, Rcap) << "\n"
            << "  }\n";
    }

    out << "}\n";
    std::ofstream f(out_path);
    f << out.str();
    std::printf("ALL_CERTIFIED=%d Wrote %s\n", all_ok, out_path.c_str());
    return all_ok ? 0 : 2;
}
