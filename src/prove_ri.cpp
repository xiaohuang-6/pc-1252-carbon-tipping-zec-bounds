// Rigorous IEEE-754 outward-rounded interval Taylor-AD (order 6) Lohner-QR ODE prover for PC-1252.
//
// Self-contained CAPD/Lohner-style verified integrator with zero external dependencies:
//   - Outward-rounded IEEE-754 intervals using fesetround(FE_DOWNWARD/FE_UPWARD) with -frounding-math
//     and conservative EPS_LIBM = 1e-13 outward inflation on glibc libm exp/log.
//   - Exact forward-mode Taylor-series automatic differentiation (order K=6) for center trajectory
//     and order-6 Lagrange remainder over a Banach-Picard a priori box B on [t, t+h] (evaluated at
//     interval time t_step = [t, t+h] for full rigor).
//   - Rigorous switch-crossing handling across L_max*f(T) = R via recursive step refinement and
//     a Banach-Picard fixed-point enclosure with g_R in [0, 1], then decoupled frozen-R Lohner-QR.
//   - Rigorous interval equilibrium enclosures u* (slow) and x_eq(R) for all R in R_iv (fast).
//   - Complete asymptotic t -> infinity certificates (ZERO unproven branch/convergence assumptions):
//       * FAST paths: enclosed past the switch into the strictly frozen region L_max*f(T) < R and
//         trapped inside a 4x4 interval Sylvester-certified positively invariant Lyapunov ellipsoid
//         E_4(x_eq(R), r_cap) on which L_max*f(T) < R_lo holds identically (so R(t) == R(t_1) forever
//         and x(t) -> x_eq(R(t_1)) exponentially fast, giving exact T_inf >= T_eq(R_lo)).
//       * SLOW paths: enclosed inside a 5D positively invariant active-release cone K(alpha, rho)
//         around the unique equilibrium u* (with real eigenbasis V = [v_1, Q_perp] verified by
//         rigorous Neumann inversion and 16-vertex interval bounds over cl(K)) on which:
//           (i)  L_max*f(T) - R > 0 strictly everywhere in K (so the frozen branch is NEVER entered),
//           (ii) dz_1/dt >= mu_eff * |z_1| > 0 everywhere in K (cap inward + exponential decay),
//           (iii) d/dt(||z_perp||_P^2 - alpha^2 z_1^2) < 0 on the cone wall (16-vertex Sylvester),
//         proving u(t) -> u* exponentially as t -> infinity with exact T_inf = T* and R_inf = R*.
//   - Eliminates L = M(t) - A - S so mass conservation holds identically in the 5-state ODE (T,D,A,S,R).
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

// Global IEEE-754 rounding mode is held at FE_UPWARD (RNDU) throughout all interval math.
// Exact IEEE-754 duality RNDD(x) = -RNDU(-x) avoids per-op fesetround() calls (~50x faster).
// Any approximate helper temporarily uses RoundNearestGuard to restore FE_UPWARD on exit.
struct RoundNearestGuard {
    RoundNearestGuard() { std::fesetround(FE_TONEAREST); }
    ~RoundNearestGuard() { std::fesetround(FE_UPWARD); }
};

static inline double add_up(double a, double b) { volatile double c = a + b; return c; }
static inline double add_dn(double a, double b) { volatile double c = (-a) + (-b); return -c; }
static inline double sub_up(double a, double b) { volatile double c = a - b; return c; }
static inline double sub_dn(double a, double b) { volatile double c = b - a; return -c; }
static inline double mul_up(double a, double b) { volatile double c = a * b; return c; }
static inline double mul_dn(double a, double b) { volatile double c = (-a) * b; return -c; }
static inline double div_up(double a, double b) { volatile double c = a / b; return c; }
static inline double div_dn(double a, double b) { volatile double c = (-a) / b; return -c; }

static inline Iv operator+(Iv a, Iv b) { return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)}; }
static inline Iv operator-(Iv a, Iv b) { return {sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)}; }
static inline Iv operator-(Iv a)       { return {-a.hi, -a.lo}; }
static inline Iv operator*(Iv a, Iv b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi), p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi), q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return {std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4})};
}
static inline Iv iv_sqr(Iv a) {
    if (a.lo >= 0.0) return {mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi)};
    if (a.hi <= 0.0) return {mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo)};
    double m = std::max(-a.lo, a.hi);
    return {0.0, mul_up(m, m)};
}
static inline Iv operator/(Iv a, Iv b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) { std::fprintf(stderr, "Interval div by zero!\n"); std::abort(); }
    Iv inv{div_dn(1.0, b.hi), div_up(1.0, b.lo)};
    return a * inv;
}
static inline Iv iv_exp(Iv a) {
    double lo, hi;
    {
        RoundNearestGuard g;
        lo = (a.lo < -700.0) ? 0.0 : std::exp(a.lo);
        hi = (a.hi >  700.0) ? 1e305 : std::exp(a.hi);
    }
    lo = mul_dn(lo, sub_dn(1.0, EPS_LIBM));
    hi = add_up(mul_up(hi, add_up(1.0, EPS_LIBM)), 1e-300);
    return {lo, hi};
}
static inline Iv iv_log(Iv a) {
    if (a.lo <= 0.0) { std::fprintf(stderr, "Interval log <= 0!\n"); std::abort(); }
    double lo, hi;
    {
        RoundNearestGuard g;
        lo = std::log(a.lo);
        hi = std::log(a.hi);
    }
    double sl = std::max(1.0, std::fabs(lo)), sh = std::max(1.0, std::fabs(hi));
    return {sub_dn(lo, mul_up(EPS_LIBM, sl)), add_up(hi, mul_up(EPS_LIBM, sh))};
}
static inline double iv_mid(Iv a) { RoundNearestGuard g; return 0.5 * (a.lo + a.hi); }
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
static inline double sqrt_up(double x) {
    if (x <= 0.0) return 0.0;
    volatile double s = std::sqrt(x);
    return s;
}

// Truncated Taylor series u(t+s) = sum_{k=0}^{ORDER} c[k] * s^k (normalized coefficients).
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
static inline Jet jet_sigmoid(const Jet& u) {
    Jet f{};
    f[0] = iv_sigmoid(u[0]);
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

using Vec4I = std::array<Iv, 4>;
using Vec4D = std::array<double, 4>;
using Mat4I = std::array<std::array<Iv, 4>, 4>;
using Mat4D = std::array<std::array<double, 4>, 4>;

struct SysP {
    double E_cum, yzero, lam, kap, Tc, Lmax, tau_tip, eta_C;
    Iv A0{593.6}, F0{5.35}, C_u{8.0}, C_d{110.0}, k_oc0{0.012}, k_la{0.024};
    Iv a_S{0.41}, b_ST{12.0}, b_LA{0.7}, b_LT{13.0}, k_sig{6.0}, M0{615.0};
    Iv e0() const { return Iv{2.0} * Iv{E_cum} / Iv{yzero}; }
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
    void emit_jet_iv(Iv t_iv, bool active_ramp, Jet& eJ, Jet& MJ) const {
        // Sound for any time t in t_iv on a smooth segment (does not cross yzero).
        eJ = {}; MJ = {};
        if (active_ramp) {
            Iv slope = -(e0() / Iv{yzero});
            eJ[0] = emit_box(t_iv, true);
            eJ[1] = slope;
            MJ[0] = M_box(t_iv, true);
            MJ[1] = eJ[0];
            MJ[2] = slope / Iv{2.0};
        } else {
            MJ[0] = M0 + Iv{E_cum};
        }
    }
};

static void eval_F_DF(Iv t, bool active_ramp, const VecI& u, const SysP& p, VecI& F, MatI& DF, int* mode_R = nullptr) {
    const Iv T = u[0], D = u[1], A = u[2], S = u[3], R = u[4];
    const Iv e = p.emit_box(t, active_ramp);
    const Iv M = p.M_box(t, active_ramp);
    const Iv f = iv_sigmoid(p.k_sig * (T - Iv{p.Tc}));
    const Iv fp = p.k_sig * f * (Iv{1.0} - f);
    const Iv gap = Iv{p.Lmax} * f - R;

    Iv die, gR;
    if (gap.lo > 0.0)       { die = gap / Iv{p.tau_tip}; gR = Iv{1.0}; if (mode_R) *mode_R = 1; }
    else if (gap.hi < 0.0)  { die = Iv{0.0}; gR = Iv{0.0}; if (mode_R) *mode_R = -1; }
    else                    { die = Iv{0.0, std::max(0.0, gap.hi)} / Iv{p.tau_tip}; gR = Iv{0.0, 1.0}; if (mode_R) *mode_R = 0; }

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

static void taylor_ode_iv(Iv t_iv, bool active_ramp, const VecI& u0, int modeR, const SysP& p, JetV& U) {
    Jet eJ, MJ;
    p.emit_jet_iv(t_iv, active_ramp, eJ, MJ);
    std::array<Jet, N> y{};
    for (int i = 0; i < N; ++i) y[i][0] = u0[i];

    for (int k = 0; k < ORDER; ++k) {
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
        y[4][k + 1] = (modeR > 0) ? (die[k] * inv_kp1) : Iv{0.0};
    }
    for (int k = 0; k <= ORDER; ++k)
        for (int i = 0; i < N; ++i) U[k][i] = y[i][k];
}

static void taylor_variational(const JetV& U, int modeR, const SysP& p, const MatI& Phi0_init, std::array<MatI, ORDER + 1>& Phi) {
    Jet T{}, A{};
    for (int k = 0; k <= ORDER; ++k) { T[k] = U[k][0]; A[k] = U[k][2]; }
    Jet f = jet_sigmoid(jet_scale(jet_sub(T, jet_const(Iv{p.Tc})), p.k_sig));
    Jet fp = jet_scale(jet_mul(f, jet_sub(jet_const(Iv{1.0}), f)), p.k_sig);
    Jet oc_fac = jet_sub(jet_const(Iv{1.0}), jet_scale(f, Iv{p.eta_C}));
    Jet S{};
    for (int k = 0; k <= ORDER; ++k) S[k] = U[k][3];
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
    Phi[0] = Phi0_init;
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

template <int M>
static std::array<Iv, M> vec_add(const std::array<Iv, M>& a, const std::array<Iv, M>& b) {
    std::array<Iv, M> c{}; for (int i = 0; i < M; ++i) c[i] = a[i] + b[i]; return c;
}
template <int M>
static std::array<Iv, M> mv(const std::array<std::array<Iv, M>, M>& A, const std::array<Iv, M>& x) {
    std::array<Iv, M> y{};
    for (int i = 0; i < M; ++i) {
        Iv s{0.0};
        for (int j = 0; j < M; ++j) s = s + A[i][j] * x[j];
        y[i] = s;
    }
    return y;
}
template <int M>
static std::array<std::array<Iv, M>, M> mm(const std::array<std::array<Iv, M>, M>& A,
                                           const std::array<std::array<Iv, M>, M>& B) {
    std::array<std::array<Iv, M>, M> C{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) {
            Iv s{0.0};
            for (int k = 0; k < M; ++k) s = s + A[i][k] * B[k][j];
            C[i][j] = s;
        }
    return C;
}
template <int M>
static std::array<std::array<Iv, M>, M> mat_id() {
    std::array<std::array<Iv, M>, M> I{};
    for (int i = 0; i < M; ++i) I[i][i] = Iv{1.0};
    return I;
}
template <int M>
static std::array<std::array<Iv, M>, M> mat_from_d(const std::array<std::array<double, M>, M>& A) {
    std::array<std::array<Iv, M>, M> R{};
    for (int i = 0; i < M; ++i) for (int j = 0; j < M; ++j) R[i][j] = Iv{A[i][j]};
    return R;
}
template <int M>
static std::array<std::array<double, M>, M> mat_mul_d(const std::array<std::array<double, M>, M>& A,
                                                      const std::array<std::array<double, M>, M>& B) {
    RoundNearestGuard g;
    std::array<std::array<double, M>, M> C{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) {
            double s = 0.0;
            for (int k = 0; k < M; ++k) s += A[i][k] * B[k][j];
            C[i][j] = s;
        }
    return C;
}
template <int M>
static std::array<std::array<double, M>, M> mat_inv_approx(const std::array<std::array<double, M>, M>& A) {
    RoundNearestGuard g;
    double W[M][2 * M]{};
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) W[i][j] = A[i][j];
        W[i][M + i] = 1.0;
    }
    for (int col = 0; col < M; ++col) {
        int piv = col;
        for (int r = col + 1; r < M; ++r)
            if (std::fabs(W[r][col]) > std::fabs(W[piv][col])) piv = r;
        if (std::fabs(W[piv][col]) < 1e-18) {
            std::fprintf(stderr, "mat_inv_approx singular!\n"); std::abort();
        }
        if (piv != col) for (int j = 0; j < 2 * M; ++j) std::swap(W[col][j], W[piv][j]);
        double d = W[col][col];
        for (int j = 0; j < 2 * M; ++j) W[col][j] /= d;
        for (int r = 0; r < M; ++r) {
            if (r == col) continue;
            double f = W[r][col];
            for (int j = 0; j < 2 * M; ++j) W[r][j] -= f * W[col][j];
        }
    }
    std::array<std::array<double, M>, M> inv{};
    for (int i = 0; i < M; ++i) for (int j = 0; j < M; ++j) inv[i][j] = W[i][M + j];
    return inv;
}
template <int M>
static std::array<std::array<Iv, M>, M> mat_inv_rigorous(const std::array<std::array<double, M>, M>& A_pt) {
    auto R = mat_inv_approx<M>(A_pt);
    auto AI = mat_from_d<M>(A_pt), RI = mat_from_d<M>(R);
    double normE = 0.0;
    for (int i = 0; i < M; ++i) {
        double rs = 0.0;
        for (int j = 0; j < M; ++j) {
            Iv s = (i == j) ? Iv{1.0} : Iv{0.0};
            for (int k = 0; k < M; ++k) s = s - RI[i][k] * AI[k][j];
            rs = add_up(rs, std::max(std::fabs(s.lo), std::fabs(s.hi)));
        }
        normE = std::max(normE, rs);
    }
    if (normE >= 0.5) { std::fprintf(stderr, "Neumann invert failed (M=%d): normE=%g\n", M, normE); std::abort(); }
    double normR = 0.0;
    for (int i = 0; i < M; ++i) {
        double rs = 0.0;
        for (int j = 0; j < M; ++j) rs = add_up(rs, std::fabs(R[i][j]));
        normR = std::max(normR, rs);
    }
    double err = div_up(mul_up(normE, normR), sub_dn(1.0, normE));
    std::array<std::array<Iv, M>, M> inv{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) inv[i][j] = Iv{sub_dn(R[i][j], err), add_up(R[i][j], err)};
    return inv;
}
template <int M>
static std::array<double, M> solve_linear_d(std::array<std::array<double, M>, M> A, std::array<double, M> b) {
    RoundNearestGuard g;
    for (int col = 0; col < M; ++col) {
        int piv = col;
        for (int r = col + 1; r < M; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) < 1e-30) { std::fprintf(stderr, "solve_linear_d singular!\n"); std::abort(); }
        if (piv != col) { std::swap(A[col], A[piv]); std::swap(b[col], b[piv]); }
        double d = A[col][col];
        for (int j = col; j < M; ++j) A[col][j] /= d;
        b[col] /= d;
        for (int r = 0; r < M; ++r) {
            if (r == col) continue;
            double f = A[r][col];
            for (int j = col; j < M; ++j) A[r][j] -= f * A[col][j];
            b[r] -= f * b[col];
        }
    }
    return b;
}
template <int M>
static std::array<std::array<double, M>, M> lyap_solve_approx(const std::array<std::array<double, M>, M>& J,
                                                              const std::array<double, M>& sc,
                                                              double ds = 1.0, int steps = 4000) {
    RoundNearestGuard g;
    std::array<std::array<double, M>, M> Js{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) Js[i][j] = J[i][j] * sc[j] / sc[i];
    std::array<std::array<double, M>, M> Jds{};
    for (int i = 0; i < M; ++i) for (int j = 0; j < M; ++j) Jds[i][j] = Js[i][j] * ds;
    std::array<std::array<double, M>, M> Eds{}, term{};
    for (int i = 0; i < M; ++i) { Eds[i][i] = 1.0; term[i][i] = 1.0; }
    for (int k = 1; k <= 28; ++k) {
        auto nxt = mat_mul_d<M>(term, Jds);
        for (int i = 0; i < M; ++i)
            for (int j = 0; j < M; ++j) { term[i][j] = nxt[i][j] / k; Eds[i][j] += term[i][j]; }
    }
    std::array<std::array<double, M>, M> Ek{}, Ps{};
    for (int i = 0; i < M; ++i) Ek[i][i] = 1.0;
    for (int step = 0; step < steps; ++step) {
        for (int i = 0; i < M; ++i)
            for (int j = 0; j < M; ++j)
                for (int k = 0; k < M; ++k) Ps[i][j] += Ek[k][i] * Ek[k][j] * ds;
        Ek = mat_mul_d<M>(Ek, Eds);
    }
    std::array<std::array<double, M>, M> P{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) P[i][j] = 0.5 * (Ps[i][j] + Ps[j][i]) / (sc[i] * sc[j]);
    return P;
}
template <int M>
static double check_sylvester_spd(const std::array<std::array<Iv, M>, M>& Q_in) {
    // Certifies EVERY real symmetric matrix inside Q_in is strictly SPD via symmetric interval Schur complement.
    auto W = Q_in;
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j) {
            Iv sym = (W[i][j] + W[j][i]) / Iv{2.0};
            W[i][j] = sym; W[j][i] = sym;
        }
    double min_piv = 1e300;
    for (int k = 0; k < M; ++k) {
        double piv = W[k][k].lo;
        min_piv = std::min(min_piv, piv);
        if (piv <= 0.0) return piv;
        for (int i = k + 1; i < M; ++i) {
            W[i][i] = W[i][i] - iv_sqr(W[i][k]) / W[k][k];
            for (int j = i + 1; j < M; ++j) {
                Iv upd = W[i][j] - (W[i][k] * W[j][k]) / W[k][k];
                W[i][j] = upd; W[j][i] = upd;
            }
        }
    }
    return min_piv;
}
template <int M>
static double check_sylvester_spd_diag_scaled(const std::array<std::array<Iv, M>, M>& Q_in) {
    auto Qe = Q_in;
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j) {
            Iv sym = (Qe[i][j] + Qe[j][i]) / Iv{2.0};
            Qe[i][j] = sym; Qe[j][i] = sym;
        }
    double dsc[M];
    for (int i = 0; i < M; ++i) {
        if (Qe[i][i].lo <= 0.0) return Qe[i][i].lo;
        dsc[i] = 1.0 / std::sqrt(Qe[i][i].lo);
    }
    std::array<std::array<Iv, M>, M> Qs{};
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) Qs[i][j] = Qe[i][j] * Iv{dsc[i] * dsc[j]};
    return check_sylvester_spd<M>(Qs);
}
template <int M>
static double quad_form_upper(const std::array<Iv, M>& w, const std::array<std::array<Iv, M>, M>& S) {
    // Upper bound on w^T S w for symmetric interval matrix S (using iv_sqr on diagonal terms).
    Iv acc{0.0};
    for (int i = 0; i < M; ++i) {
        acc = acc + iv_sqr(w[i]) * S[i][i];
        for (int j = i + 1; j < M; ++j)
            acc = acc + Iv{2.0} * w[i] * S[i][j] * w[j];
    }
    return acc.hi;
}
template <int M>
static double norm_upper(const std::array<Iv, M>& w, const std::array<std::array<Iv, M>, M>& S) {
    return sqrt_up(std::max(0.0, quad_form_upper<M>(w, S)));
}

static MatD qr_Q(const MatD& A, bool decouple_R = false) {
    RoundNearestGuard g;
    MatD Q{};
    int lim = decouple_R ? (N - 1) : N;
    std::array<std::array<double, N>, N> cols{};
    for (int j = 0; j < lim; ++j) for (int i = 0; i < lim; ++i) cols[j][i] = A[i][j];
    for (int j = 0; j < lim; ++j) {
        for (int k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int i = 0; i < lim; ++i) dot += Q[i][k] * cols[j][i];
            for (int i = 0; i < lim; ++i) cols[j][i] -= dot * Q[i][k];
        }
        double nrm = 0.0;
        for (int i = 0; i < lim; ++i) nrm += cols[j][i] * cols[j][i];
        nrm = std::sqrt(nrm);
        if (nrm < 1e-14) {
            for (int i = 0; i < lim; ++i) Q[i][j] = (i == j) ? 1.0 : 0.0;
        } else {
            for (int i = 0; i < lim; ++i) Q[i][j] = cols[j][i] / nrm;
        }
    }
    if (decouple_R) Q[N - 1][N - 1] = 1.0;
    return Q;
}

struct Enclosure {
    VecD c;
    MatD Q;
    MatI Qinv;
    VecI z;
    VecI box() const {
        VecI u = mv<N>(mat_from_d<N>(Q), z);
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
    for (int it = 0; it < 60; ++it) {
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

static Enclosure enc_from_box(const VecI& U) {
    VecD c{}; VecI z{};
    MatD I{}; for (int i = 0; i < N; ++i) { c[i] = iv_mid(U[i]); z[i] = U[i] - Iv{c[i]}; I[i][i] = 1.0; }
    return {c, I, mat_id<N>(), z};
}

// One rigorous step on [t, t+h]: smooth order-6 Taylor-AD Lohner-QR when strictly active or strictly frozen,
// recursive refinement + Banach-Picard enclosure (g_R in [0,1]) if straddling L_max*f(T) = R.
static void step_rigorous(double t, double h, bool active_ramp, Enclosure& enc, const SysP& p,
                          int& mode_seen_switch, double& sw_t_lo, double& sw_t_hi, int depth = 0) {
    VecI U0 = enc.box();
    VecI B = apriori_box(t, h, active_ramp, U0, p);
    Iv fB = iv_sigmoid(p.k_sig * (B[0] - Iv{p.Tc}));
    Iv gapB = Iv{p.Lmax} * fB - B[4];

    int modeR = 0;
    if (gapB.lo > 0.0) modeR = 1;
    else if (gapB.hi < 0.0) modeR = -1;

    if (modeR == 0) {
        if (depth < 6 && h > 0.0025) {
            double h1 = 0.5 * h;
            double tm = add_dn(t, h1);
            double t_end_s = add_up(t, h);
            double h2 = sub_up(t_end_s, tm);
            if (tm == add_up(t, h1) && add_dn(tm, h2) == t_end_s && tm > t && h2 > 0.0) {
                step_rigorous(t, h1, active_ramp, enc, p, mode_seen_switch, sw_t_lo, sw_t_hi, depth + 1);
                step_rigorous(tm, h2, active_ramp, enc, p, mode_seen_switch, sw_t_lo, sw_t_hi, depth + 1);
                return;
            }
        }
        // Sound Banach-Picard fixed-point step across the Lipschitz kink L_max*f(T) = R (g_R in [0,1]).
        Iv t_step{t, add_up(t, h)};
        VecI FB{}; MatI DFB{};
        eval_F_DF(t_step, active_ramp, B, p, FB, DFB);
        VecI Un{};
        for (int i = 0; i < N; ++i) Un[i] = U0[i] + Iv{h} * FB[i];
        if (Un[4].lo < U0[4].lo) Un[4].lo = U0[4].lo; // dR/dt >= 0 identically
        if (!mode_seen_switch) { mode_seen_switch = 1; sw_t_lo = t; sw_t_hi = add_up(t, h); }
        else { sw_t_hi = std::max(sw_t_hi, add_up(t, h)); }
        enc = enc_from_box(Un);
        return;
    }

    Iv t_step{t, add_up(t, h)};
    std::array<Iv, ORDER + 1> hp{};
    hp[0] = Iv{1.0};
    for (int k = 1; k <= ORDER; ++k) hp[k] = hp[k - 1] * Iv{h};

    VecI cI{}; for (int i = 0; i < N; ++i) cI[i] = Iv{enc.c[i]};
    JetV Uc{}, UB{};
    taylor_ode_iv(Iv{t}, active_ramp, cI, modeR, p, Uc);
    taylor_ode_iv(t_step, active_ramp, B, modeR, p, UB);

    VecI c_sum = cI;
    for (int k = 1; k < ORDER; ++k)
        for (int i = 0; i < N; ++i) c_sum[i] = c_sum[i] + Uc[k][i] * hp[k];
    for (int i = 0; i < N; ++i) c_sum[i] = c_sum[i] + UB[ORDER][i] * hp[ORDER];

    VecD c_next{}; VecI rem{};
    for (int i = 0; i < N; ++i) {
        c_next[i] = iv_mid(c_sum[i]);
        rem[i] = c_sum[i] - Iv{c_next[i]};
    }

    JetV UU0{};
    taylor_ode_iv(Iv{t}, active_ramp, U0, modeR, p, UU0);
    // Rigorous a priori enclosure PhiB0 for Phi([t, t+h]; t) via Banach-Picard fixed point: I + [0,h]*DF(B)*PhiB0 subset int(PhiB0).
    VecI FB_dummy{}; MatI DFB{};
    eval_F_DF(t_step, active_ramp, B, p, FB_dummy, DFB);
    MatI Id = mat_id<N>();
    MatI PhiB0 = Id;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Iv inc = Iv{0.0, h} * DFB[i][j];
            double pad = std::max(1e-9, mul_up(0.5, iv_rad(inc)));
            PhiB0[i][j] = iv_hull(Id[i][j], Id[i][j] + inc) + Iv{-pad, pad};
        }
    bool phi_ok = false;
    for (int it = 0; it < 40; ++it) {
        MatI prod = mm<N>(DFB, PhiB0);
        MatI Pnew{};
        bool ok = true;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                Pnew[i][j] = Id[i][j] + Iv{0.0, h} * prod[i][j];
                if (!iv_subset_strict(Pnew[i][j], PhiB0[i][j])) ok = false;
            }
        if (ok) { phi_ok = true; break; }
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                Iv hull = iv_hull(PhiB0[i][j], Pnew[i][j]);
                double pad = std::max(1e-9, mul_up(0.5, iv_rad(Pnew[i][j] - PhiB0[i][j]) + 1e-10));
                PhiB0[i][j] = hull + Iv{-pad, pad};
            }
    }
    if (!phi_ok) { std::fprintf(stderr, "PhiB0 apriori failed at t=%g h=%g\n", t, h); std::abort(); }
    std::array<MatI, ORDER + 1> Phi0{}, PhiB{};
    taylor_variational(UU0, modeR, p, Id, Phi0);
    taylor_variational(UB, modeR, p, PhiB0, PhiB);
    MatI M{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Iv s = Phi0[0][i][j];
            for (int k = 1; k < ORDER; ++k) s = s + Phi0[k][i][j] * hp[k];
            M[i][j] = s + PhiB[ORDER][i][j] * hp[ORDER];
        }

    MatI MQ = mm<N>(M, mat_from_d<N>(enc.Q));
    MatD MQ_mid{};
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) MQ_mid[i][j] = iv_mid(MQ[i][j]);
    bool decouple_R = (modeR < 0);
    MatD Q_next = qr_Q(MQ_mid, decouple_R);
    MatI Q_next_inv = mat_inv_rigorous<N>(Q_next);
    MatI A_rot = mm<N>(Q_next_inv, MQ);
    VecI z_next = vec_add<N>(mv<N>(A_rot, enc.z), mv<N>(Q_next_inv, rem));
    if (modeR < 0) {
        // R is identically constant on the frozen branch: eliminate any Q-rotation roundoff in R.
        c_next[4] = enc.c[4];
        z_next[4] = enc.z[4];
    }
    enc = {c_next, Q_next, Q_next_inv, z_next};
}

// Rigorous interval enclosure of the unique equilibrium T_eq(R) for fixed R (strictly decreasing radiative balance h(T; R)).
static Iv enclose_T_eq_given_R(double M, Iv R_iv, double lam, Iv& A_iv, Iv& S_iv) {
    Iv chi = Iv{1.0} + Iv{1.0} / Iv{0.41} + Iv{0.7};
    Iv beta = Iv{12.0} / Iv{0.41} + Iv{13.0};
    auto h_fn = [&](double T, double R) {
        Iv A = (Iv{M} + Iv{R} + beta * Iv{T}) / chi;
        return Iv{5.35} * iv_log(Iv{1.0} + A / Iv{593.6}) - Iv{lam} * Iv{T};
    };
    auto bracket_pt = [&](double R) {
        double lo = 1.0, hi = 6.0;
        if (!(h_fn(lo, R).lo > 0.0 && h_fn(hi, R).hi < 0.0)) {
            std::fprintf(stderr, "enclose_T_eq_given_R bracket failed!\n"); std::abort();
        }
        for (int it = 0; it < 90; ++it) {
            double m = 0.5 * (lo + hi);
            Iv hm = h_fn(m, R);
            if (hm.lo > 0.0) lo = m;
            else if (hm.hi < 0.0) hi = m;
            else break;
        }
        return Iv{lo, hi};
    };
    Iv T_lo = bracket_pt(R_iv.lo);
    Iv T_hi = bracket_pt(R_iv.hi);
    Iv T_iv{T_lo.lo, T_hi.hi};
    A_iv = (Iv{M} + R_iv + beta * T_iv) / chi;
    // Verify h'(T; R) < 0 on the entire box [T_iv, R_iv] so uniqueness on [T_lo, T_hi] is certified.
    Iv dh = Iv{5.35} * (beta / chi) / (Iv{593.6} + A_iv) - Iv{lam};
    if (dh.hi >= 0.0) { std::fprintf(stderr, "enclose_T_eq_given_R non-monotone!\n"); std::abort(); }
    S_iv = (A_iv - Iv{12.0} * T_iv) / Iv{0.41};
    return T_iv;
}

// Rigorous interval enclosure of the active-branch equilibrium u* = (T*, T*, A*, S*, R*).
static VecI enclose_eq_star(double M, double lam, double Tc, double Lmax) {
    Iv chi = Iv{1.0} + Iv{1.0} / Iv{0.41} + Iv{0.7};
    Iv beta = Iv{12.0} / Iv{0.41} + Iv{13.0};
    auto h_fn = [&](double T) {
        Iv R = Iv{Lmax} * iv_sigmoid(Iv{6.0} * (Iv{T} - Iv{Tc}));
        Iv A = (Iv{M} + R + beta * Iv{T}) / chi;
        return Iv{5.35} * iv_log(Iv{1.0} + A / Iv{593.6}) - Iv{lam} * Iv{T};
    };
    double lo = 1.5, hi = 2.9;
    if (!(h_fn(lo).lo > 0.0 && h_fn(hi).hi < 0.0)) {
        std::fprintf(stderr, "enclose_eq_star bracket failed!\n"); std::abort();
    }
    for (int it = 0; it < 90; ++it) {
        double m = 0.5 * (lo + hi);
        Iv hm = h_fn(m);
        if (hm.lo > 0.0) lo = m;
        else if (hm.hi < 0.0) hi = m;
        else break;
    }
    Iv T_iv{lo, hi};
    Iv f_iv = iv_sigmoid(Iv{6.0} * (T_iv - Iv{Tc}));
    Iv fp_iv = Iv{6.0} * f_iv * (Iv{1.0} - f_iv);
    Iv R_iv = Iv{Lmax} * f_iv;
    Iv A_iv = (Iv{M} + R_iv + beta * T_iv) / chi;
    Iv S_iv = (A_iv - Iv{12.0} * T_iv) / Iv{0.41};
    // Verify h'(T) < 0 across T_iv (uniqueness inside bracket).
    Iv dh = Iv{5.35} * ((Iv{Lmax} * fp_iv + beta) / chi) / (Iv{593.6} + A_iv) - Iv{lam};
    if (dh.hi >= 0.0) { std::fprintf(stderr, "enclose_eq_star dh >= 0 on bracket!\n"); std::abort(); }
    return {T_iv, T_iv, A_iv, S_iv, R_iv};
}

// Rigorous 4x4 frozen-R Lyapunov certificate for FAST paths:
// Proves that for EVERY (x(t_1), R(t_1)) in U_end, x(t_1) lies inside E_4(x_eq(R(t_1)), r_cap)
// where L_max*f(T) < R_lo strictly (so R(t) == R(t_1) forever) and -(J_frz^T P_4 + P_4 J_frz) > 0
// on all 8 interval vertices (so x(t) -> x_eq(R(t_1)) exponentially as t -> infinity).
static bool certify_fast_frozen_4x4(const VecI& U_end, double M_const, double lam, double kap,
                                    double Tc, double Lmax, double eta_C,
                                    Iv& T_eq_iv_out, double& r_in_out, double& r_cap_out,
                                    double& T_max_ell_out, double& max_gap_ell_out, double& q_min_out) {
    const double A0 = 593.6, F0 = 5.35, C_u = 8.0, C_d = 110.0, k_la = 0.024, k_sig = 6.0;
    Iv R_iv = U_end[4];
    Iv A_eq_iv, S_eq_iv;
    Iv T_eq_iv = enclose_T_eq_given_R(M_const, R_iv, lam, A_eq_iv, S_eq_iv);
    Vec4I x_eq_iv = {T_eq_iv, T_eq_iv, A_eq_iv, S_eq_iv};
    T_eq_iv_out = T_eq_iv;

    Mat4D J0{};
    {
        RoundNearestGuard g;
        double Ts = iv_mid(T_eq_iv), As = iv_mid(A_eq_iv);
        double fs = 1.0 / (1.0 + std::exp(-k_sig * (Ts - Tc)));
        double koc_s = 0.012 * (1.0 - eta_C * fs);
        double al_s = F0 / (A0 + As);
        J0[0] = {-(lam + kap) / C_u, kap / C_u, al_s / C_u, 0.0};
        J0[1] = {kap / C_d, -kap / C_d, 0.0, 0.0};
        J0[2] = {12.0 * koc_s + 13.0 * k_la, 0.0, -(koc_s + 1.7 * k_la), 0.41 * koc_s - k_la};
        J0[3] = {-12.0 * koc_s, 0.0, koc_s, -0.41 * koc_s};
    }

    std::array<double, 4> sc4 = {0.01, 0.02, 0.6, 1.4};
    Mat4D P4_pt = lyap_solve_approx<4>(J0, sc4, 1.0, 4000);
    Mat4I P4_iv = mat_from_d<4>(P4_pt);
    if (check_sylvester_spd<4>(P4_iv) <= 0.0) return false;
    Mat4I P4_inv = mat_inv_rigorous<4>(P4_pt);

    Vec4I dx_end{};
    for (int i = 0; i < 4; ++i) dx_end[i] = U_end[i] - x_eq_iv[i];
    double r_in = norm_upper<4>(dx_end, P4_iv);
    double r_cap = std::max(mul_up(r_in, 1.25), 0.05);

    Vec4I B4{};
    for (int i = 0; i < 4; ++i) {
        double d_i = mul_up(r_cap, sqrt_up(std::max(0.0, P4_inv[i][i].hi)));
        B4[i] = x_eq_iv[i] + Iv{-d_i, d_i};
    }

    // Condition (a): Strictly frozen on ALL of E_4(x_eq(R), r_cap) for ALL R in R_iv!
    Iv f_rng = iv_sigmoid(Iv{k_sig} * (B4[0] - Iv{Tc}));
    Iv gap_rng = Iv{Lmax} * f_rng - R_iv;
    T_max_ell_out = B4[0].hi;
    max_gap_ell_out = gap_rng.hi;
    r_in_out = r_in;
    r_cap_out = r_cap;
    if (gap_rng.hi >= 0.0) return false;

    // Condition (b): 8-vertex interval Sylvester certification of -(J_frz^T P4 + P4 J_frz) > 0 on B4!
    Iv oc_br_rng = B4[2] - Iv{0.41} * B4[3] - Iv{12.0} * B4[0];
    Iv koc_rng = Iv{0.012} * (Iv{1.0} - Iv{eta_C} * f_rng);
    Iv al_rng = Iv{F0} / (Iv{A0} + B4[2]);
    Iv fp_rng = Iv{k_sig} * f_rng * (Iv{1.0} - f_rng);
    Iv ex_rng = Iv{0.012} * oc_br_rng * Iv{eta_C} * fp_rng;

    double koc_v[2] = {koc_rng.lo, koc_rng.hi};
    double al_v[2] = {al_rng.lo, al_rng.hi};
    double ex_v[2] = {ex_rng.lo, ex_rng.hi};
    double q_min = 1e300;
    for (int i0 = 0; i0 < 2; ++i0)
      for (int i1 = 0; i1 < 2; ++i1)
        for (int i2 = 0; i2 < 2; ++i2) {
            Iv koc{koc_v[i0]}, al{al_v[i1]}, ex{ex_v[i2]};
            Iv docT = Iv{12.0} * koc + ex;
            Mat4I J{};
            J[0] = {-(Iv{lam} + Iv{kap}) / Iv{C_u}, Iv{kap} / Iv{C_u}, al / Iv{C_u}, Iv{0.0}};
            J[1] = {Iv{kap} / Iv{C_d}, -(Iv{kap} / Iv{C_d}), Iv{0.0}, Iv{0.0}};
            J[2] = {docT + Iv{13.0} * Iv{k_la}, Iv{0.0}, -(koc + Iv{1.7} * Iv{k_la}), Iv{0.41} * koc - Iv{k_la}};
            J[3] = {-docT, Iv{0.0}, koc, -(Iv{0.41} * koc)};
            Mat4I Q{};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    Iv s{0.0};
                    for (int k = 0; k < 4; ++k) s = s + J[k][i] * P4_iv[k][j] + P4_iv[i][k] * J[k][j];
                    Q[i][j] = -s;
                }
            q_min = std::min(q_min, check_sylvester_spd_diag_scaled<4>(Q));
        }
    q_min_out = q_min;
    return q_min > 0.0;
}

static VecD shifted_inv_iter(const MatD& A, double mu_shift, bool transpose = false) {
    RoundNearestGuard g;
    MatD M{};
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) M[i][j] = (transpose ? A[j][i] : A[i][j]) - ((i == j) ? mu_shift : 0.0);
    VecD x = {0.01, 0.02, 0.3, 0.7, 1.0};
    for (int it = 0; it < 20; ++it) {
        VecD y = solve_linear_d<N>(M, x);
        double nrm = 0.0;
        for (int i = 0; i < N; ++i) nrm += y[i] * y[i];
        nrm = std::sqrt(nrm);
        for (int i = 0; i < N; ++i) x[i] = y[i] / nrm;
    }
    return x;
}

// Rigorous 5D positively invariant active-release cone certificate for SLOW paths:
//   K(alpha, rho) = { u = u* + V z : -rho <= z_1 < 0, ||z_perp||_{P_perp} <= alpha * |z_1| }.
// Certifies strictly inside K:
//   (1) u(t_s) in K (strictly inside cap and cone wall),
//   (2) L_max*f(T) - R > 0 strictly on ALL of K (frozen branch NEVER entered for t >= t_s!),
//   (3) dz_1/dt >= mu_eff * |z_1| > 0 on ALL of K (cap inward + exponential decay z_1(t) -> 0),
//   (4) d/dt(||z_perp||_P^2 - alpha^2 z_1^2) < 0 on the cone wall (16-vertex interval Sylvester),
// proving lim_{t->inf} u(t) = u* exponentially with exact T_inf = T* and R_inf = R*!
static bool certify_slow_active_cone(const Enclosure& enc_end, double M_const, double lam, double kap,
                                     double Tc, double Lmax, double tau_tip, double eta_C,
                                     double mu_guess, double gamma0, double gamma_perp,
                                     double alpha, double rho,
                                     VecI& u_star_out, double& z1_lo_out, double& z1_hi_out,
                                     double& entry_ratio_out, double& g_margin_out,
                                     double& mu_eff_out, double& wall_margin_out,
                                     double& q_wall_min_out, double& T_cap_out, double& R_cap_out) {
    const double A0 = 593.6, F0 = 5.35, C_u = 8.0, C_d = 110.0, k_la = 0.024, k_sig = 6.0;
    VecI u_star = enclose_eq_star(M_const, lam, Tc, Lmax);
    u_star_out = u_star;

    MatD J0{};
    {
        RoundNearestGuard g;
        double As = iv_mid(u_star[2]), Rs = iv_mid(u_star[4]);
        double fs = Rs / Lmax;
        double fp_s = k_sig * fs * (1.0 - fs);
        double sf_s = Lmax * fp_s;
        double koc_s = 0.012 * (1.0 - eta_C * fs);
        double al_s = F0 / (A0 + As);
        J0[0] = {-(lam + kap) / C_u, kap / C_u, al_s / C_u, 0.0, 0.0};
        J0[1] = {kap / C_d, -kap / C_d, 0.0, 0.0, 0.0};
        J0[2] = {12.0 * koc_s + 13.0 * k_la + sf_s / tau_tip, 0.0, -(koc_s + 1.7 * k_la), 0.41 * koc_s - k_la, k_la - 1.0 / tau_tip};
        J0[3] = {-12.0 * koc_s, 0.0, koc_s, -0.41 * koc_s, 0.0};
        J0[4] = {sf_s / tau_tip, 0.0, 0.0, 0.0, -1.0 / tau_tip};
    }

    // Approximate real modal decomposition V = [v1, Q_perp] with Q_perp spanning w1^perp (block-diagonalizes J0!).
    VecD v1 = shifted_inv_iter(J0, mu_guess, false);
    if (std::fabs(v1[4]) < 1e-6) return false;
    for (int i = 0; i < N; ++i) v1[i] /= v1[4]; // orient v1[4] = +1 so z1 < 0 <=> R < R* (active side!)
    VecD w1 = shifted_inv_iter(J0, mu_guess, true);
    double wn = 0.0;
    for (int i = 0; i < N; ++i) wn += w1[i] * w1[i];
    wn = std::sqrt(wn);
    for (int i = 0; i < N; ++i) w1[i] /= wn;

    // Build 4 orthonormal columns in w1^perp via Gram-Schmidt on standard basis vectors (pick 4 with largest projection).
    std::array<VecD, 4> qp{};
    int ncol = 0;
    for (int axis = 0; axis < N && ncol < 4; ++axis) {
        VecD c{}; c[axis] = 1.0;
        double dw = 0.0;
        for (int i = 0; i < N; ++i) dw += w1[i] * c[i];
        for (int i = 0; i < N; ++i) c[i] -= dw * w1[i];
        for (int k = 0; k < ncol; ++k) {
            double dk = 0.0;
            for (int i = 0; i < N; ++i) dk += qp[k][i] * c[i];
            for (int i = 0; i < N; ++i) c[i] -= dk * qp[k][i];
        }
        double nrm = 0.0;
        for (int i = 0; i < N; ++i) nrm += c[i] * c[i];
        nrm = std::sqrt(nrm);
        if (nrm > 0.25) {
            for (int i = 0; i < N; ++i) qp[ncol][i] = c[i] / nrm;
            ++ncol;
        }
    }
    if (ncol != 4) return false;
    MatD V{};
    for (int i = 0; i < N; ++i) {
        V[i][0] = v1[i];
        for (int j = 0; j < 4; ++j) V[i][j + 1] = qp[j][i];
    }

    // Approximate B0 = V^-1 * J0 * V and solve Lyapunov for shifted B_perp + gamma0 * I.
    MatD Vinv_d = mat_inv_approx<N>(V);
    MatD B0 = mat_mul_d<N>(Vinv_d, mat_mul_d<N>(J0, V));
    Mat4D Jsh{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) Jsh[i][j] = B0[i + 1][j + 1] + ((i == j) ? gamma0 : 0.0);
    std::array<double, 4> sc4 = {1.0, 1.0, 1.0, 1.0};
    Mat4D Pp_pt = lyap_solve_approx<4>(Jsh, sc4, 1.0, 4000);
    Mat4I Pp_iv = mat_from_d<4>(Pp_pt);
    if (check_sylvester_spd<4>(Pp_iv) <= 0.0) return false;
    Mat4I Pp_inv = mat_inv_rigorous<4>(Pp_pt);

    // Rigorous V and V^-1 enclosures.
    MatI V_iv = mat_from_d<N>(V);
    MatI Vinv_iv = mat_inv_rigorous<N>(V);

    // (1) Verify entry condition using Lohner representation (V^-1 * Q) * z to avoid box wrapping!
    VecI dc_end{};
    for (int i = 0; i < N; ++i) dc_end[i] = Iv{enc_end.c[i]} - u_star[i];
    MatI VinvQ = mm<N>(Vinv_iv, mat_from_d<N>(enc_end.Q));
    VecI z_end = vec_add<N>(mv<N>(Vinv_iv, dc_end), mv<N>(VinvQ, enc_end.z));
    Vec4I zp_end = {z_end[1], z_end[2], z_end[3], z_end[4]};
    double zp_end_nrm = norm_upper<4>(zp_end, Pp_iv);
    z1_lo_out = z_end[0].lo;
    z1_hi_out = z_end[0].hi;
    if (z_end[0].lo < -rho || z_end[0].hi >= 0.0) return false;
    double abs_z1_min = -z_end[0].hi;
    entry_ratio_out = div_up(zp_end_nrm, abs_z1_min);
    if (zp_end_nrm >= mul_dn(alpha, abs_z1_min)) return false;

    // Enclose closure of K(alpha, rho) by box B_K in u-coordinates.
    VecI B_K{};
    for (int i = 0; i < N; ++i) {
        Vec4I row_p = {V_iv[i][1], V_iv[i][2], V_iv[i][3], V_iv[i][4]};
        double rad_p = mul_up(mul_up(alpha, rho), norm_upper<4>(row_p, Pp_inv));
        double d_lo = std::min(0.0, mul_dn(-rho, V[i][0]));
        double d_hi = std::max(0.0, mul_up(-rho, V[i][0]));
        B_K[i] = u_star[i] + Iv{sub_dn(d_lo, rad_p), add_up(d_hi, rad_p)};
    }
    T_cap_out = B_K[0].hi;
    R_cap_out = B_K[4].hi;

    // (2) Verify strict active condition g(u) = L_max*f(T) - R > 0 everywhere in K(alpha, rho) via MVT!
    Iv f_rng = iv_sigmoid(Iv{k_sig} * (B_K[0] - Iv{Tc}));
    Iv fp_rng = Iv{k_sig} * f_rng * (Iv{1.0} - f_rng);
    Iv sf_rng = Iv{Lmax} * fp_rng;
    double sf_ends[2] = {sf_rng.lo, sf_rng.hi};
    Iv g1_rng = sf_rng * V_iv[0][0] - V_iv[4][0];
    double max_gp_nrm = 0.0;
    for (int e = 0; e < 2; ++e) {
        Vec4I gp{};
        for (int j = 0; j < 4; ++j) gp[j] = Iv{sf_ends[e]} * V_iv[0][j + 1] - V_iv[4][j + 1];
        max_gp_nrm = std::max(max_gp_nrm, norm_upper<4>(gp, Pp_inv));
    }
    double g_margin = sub_dn(-g1_rng.hi, mul_up(alpha, max_gp_nrm));
    g_margin_out = g_margin;
    if (g_margin <= 0.0) return false;

    // (3) & (4) Evaluate B = V^-1 * DF_act * V at ALL 16 affine vertices of (koc, al, sf, extra_oc) over B_K!
    Iv oc_br_rng = B_K[2] - Iv{0.41} * B_K[3] - Iv{12.0} * B_K[0];
    Iv koc_rng = Iv{0.012} * (Iv{1.0} - Iv{eta_C} * f_rng);
    Iv al_rng = Iv{F0} / (Iv{A0} + B_K[2]);
    Iv ex_rng = Iv{0.012} * oc_br_rng * Iv{eta_C} * fp_rng;

    double koc_v[2] = {koc_rng.lo, koc_rng.hi};
    double al_v[2] = {al_rng.lo, al_rng.hi};
    double sf_v[2] = {sf_rng.lo, sf_rng.hi};
    double ex_v[2] = {ex_rng.lo, ex_rng.hi};

    double max_b11_hi = -1e300;
    double min_b11_lo = 1e300;
    double max_b1p_nrm = 0.0;
    double max_bp1_nrm = 0.0;
    double q_wall_min = 1e300;

    for (int i0 = 0; i0 < 2; ++i0)
      for (int i1 = 0; i1 < 2; ++i1)
        for (int i2 = 0; i2 < 2; ++i2)
          for (int i3 = 0; i3 < 2; ++i3) {
              Iv koc{koc_v[i0]}, al{al_v[i1]}, sf{sf_v[i2]}, ex{ex_v[i3]};
              Iv docT = Iv{12.0} * koc + ex;
              MatI J{};
              J[0] = {-(Iv{lam} + Iv{kap}) / Iv{C_u}, Iv{kap} / Iv{C_u}, al / Iv{C_u}, Iv{0.0}, Iv{0.0}};
              J[1] = {Iv{kap} / Iv{C_d}, -(Iv{kap} / Iv{C_d}), Iv{0.0}, Iv{0.0}, Iv{0.0}};
              J[2] = {docT + Iv{13.0} * Iv{k_la} + sf / Iv{tau_tip}, Iv{0.0}, -(koc + Iv{1.7} * Iv{k_la}), Iv{0.41} * koc - Iv{k_la}, Iv{k_la} - Iv{1.0} / Iv{tau_tip}};
              J[3] = {-docT, Iv{0.0}, koc, -(Iv{0.41} * koc), Iv{0.0}};
              J[4] = {sf / Iv{tau_tip}, Iv{0.0}, Iv{0.0}, Iv{0.0}, -(Iv{1.0} / Iv{tau_tip})};
              MatI B = mm<N>(Vinv_iv, mm<N>(J, V_iv));
              max_b11_hi = std::max(max_b11_hi, B[0][0].hi);
              min_b11_lo = std::min(min_b11_lo, B[0][0].lo);
              Vec4I b1p = {B[0][1], B[0][2], B[0][3], B[0][4]};
              Vec4I bp1 = {B[1][0], B[2][0], B[3][0], B[4][0]};
              max_b1p_nrm = std::max(max_b1p_nrm, norm_upper<4>(b1p, Pp_inv));
              max_bp1_nrm = std::max(max_bp1_nrm, norm_upper<4>(bp1, Pp_iv));
              Mat4I Qw{};
              for (int i = 0; i < 4; ++i)
                  for (int j = 0; j < 4; ++j) {
                      Iv s{0.0};
                      for (int k = 0; k < 4; ++k)
                          s = s + B[k + 1][i + 1] * Pp_iv[k][j] + Pp_iv[i][k] * B[k + 1][j + 1];
                      Qw[i][j] = -s - Iv{2.0} * Iv{gamma_perp} * Pp_iv[i][j];
                  }
              q_wall_min = std::min(q_wall_min, check_sylvester_spd_diag_scaled<4>(Qw));
          }

    double mu_eff = sub_dn(-max_b11_hi, mul_up(alpha, max_b1p_nrm));
    double wall_margin = sub_dn(sub_dn(gamma_perp, -min_b11_lo),
                                add_up(div_up(max_bp1_nrm, alpha), mul_up(alpha, max_b1p_nrm)));
    mu_eff_out = mu_eff;
    wall_margin_out = wall_margin;
    q_wall_min_out = q_wall_min;
    return (mu_eff > 0.0) && (q_wall_min > 0.0) && (wall_margin > 0.0);
}

static Enclosure run_interval(const SysP& p, double t_end, double h_early, double t_split, double h_late,
                              double& max_rad_T, double& max_rad_R,
                              int& saw_switch, double& sw_t_lo, double& sw_t_hi) {
    VecD c0 = {1.4, 0.4, 300.0, 190.0, 0.0};
    MatD Q0{}; for (int i = 0; i < N; ++i) Q0[i][i] = 1.0;
    Enclosure enc = {c0, Q0, mat_id<N>(), {}};
    max_rad_T = 0.0; max_rad_R = 0.0;
    saw_switch = 0; sw_t_lo = 0.0; sw_t_hi = 0.0;

    auto run_seg = [&](double a, double b, bool active_ramp, double h) {
        if (b <= a) return;
        int n = std::max(1, static_cast<int>(std::ceil((b - a) / h)));
        double dt = (b - a) / n;
        for (int i = 0; i < n; ++i) {
            double t = a + i * dt;
            step_rigorous(t, dt, active_ramp, enc, p, saw_switch, sw_t_lo, sw_t_hi);
            VecI bx = enc.box();
            max_rad_T = std::max(max_rad_T, iv_rad(bx[0]));
            max_rad_R = std::max(max_rad_R, iv_rad(bx[4]));
        }
    };
    run_seg(0.0, std::min(p.yzero, t_end), true, h_early);
    if (t_end > p.yzero) {
        double mid = std::min(t_split, t_end);
        run_seg(p.yzero, mid, false, h_early);
        if (t_end > mid) run_seg(mid, t_end, false, h_late);
    }
    return enc;
}

int main(int argc, char** argv) {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        std::fprintf(stderr, "Failed to set FE_UPWARD!\n"); return 1;
    }
    // Sanity self-test of IEEE-754 RNDU/RNDD duality.
    if (!(add_dn(1.0, 1e-17) == 1.0 && add_up(1.0, 1e-17) > 1.0 &&
          sub_dn(1.0, 1e-17) < 1.0 && sub_up(1.0, 1e-17) == 1.0 &&
          mul_dn(1.0 + 1e-15, 1.0 + 1e-15) < mul_up(1.0 + 1e-15, 1.0 + 1e-15) &&
          div_dn(1.0, 3.0) < div_up(1.0, 3.0))) {
        std::fprintf(stderr, "FE_UPWARD duality self-test failed!\n"); return 1;
    }
    const std::string out_path = (argc > 1) ? argv[1] : "data/certified_ri.json";
    std::ostringstream out;
    out << std::fixed << std::setprecision(15) << "{\n";
    int all_ok = 1;

    // CASE 1: Bistable Model A at E_cum = 320 GtC (< E_- = 323.91 GtC!)
    {
        SysP p_fast{320.0, 20.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7};
        double rTf = 0, rRf = 0, swf0 = 0, swf1 = 0; int swf = 0;
        Enclosure ef = run_interval(p_fast, 1500.0, 0.0625, 160.0, 0.5, rTf, rRf, swf, swf0, swf1);
        VecI bf = ef.box();
        Iv Tf_eq_iv{}; double fr_in = 0, fr_cap = 0, fTmax = 0, fgap_max = 0, fqmin = 0;
        bool fast_ok = certify_fast_frozen_4x4(bf, 935.0, 0.8, 0.4, 2.8, 420.0, 0.7,
                                               Tf_eq_iv, fr_in, fr_cap, fTmax, fgap_max, fqmin);
        std::printf("FAST(20, E=320) t=1500: sw=[%.4f, %.4f] T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    swf0, swf1, bf[0].lo, bf[0].hi, bf[4].lo, bf[4].hi, rTf);
        std::printf("  FROZEN 4x4 LYAP: ok=%d r_in=%.4f r_cap=%.4f T_max_ell=%.6f max_gap_ell=%.4f q_min=%.4f T_inf=[%.8f, %.8f]\n",
                    fast_ok ? 1 : 0, fr_in, fr_cap, fTmax, fgap_max, fqmin, Tf_eq_iv.lo, Tf_eq_iv.hi);

        SysP p_slow{320.0, 400.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7};
        double rTs = 0, rRs = 0, sws0 = 0, sws1 = 0; int sws = 0;
        Enclosure es = run_interval(p_slow, 5600.0, 0.25, 400.0, 0.25, rTs, rRs, sws, sws0, sws1);
        VecI bs = es.box();
        VecI u_star{};
        double z1lo = 0, z1hi = 0, eratio = 0, gm = 0, mueff = 0, wm = 0, qwmin = 0, sTcap = 0, sRcap = 0;
        bool slow_ok = certify_slow_active_cone(es, 935.0, 0.8, 0.4, 2.8, 420.0, 20.0, 0.7,
                                                -0.001955, 0.010, 0.009, 0.015, 0.004,
                                                u_star, z1lo, z1hi, eratio, gm, mueff, wm, qwmin, sTcap, sRcap);
        std::printf("SLOW(400, E=320) t=5600: sw=%d T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    sws, bs[0].lo, bs[0].hi, bs[4].lo, bs[4].hi, rTs);
        std::printf("  ACTIVE CONE 5D: ok=%d z1=[%.6f, %.6f] ratio=%.5f g_margin=%.5f mu_eff=%.6f wall_margin=%.6f q_wall=%.4f T*=[%.8f, %.8f] R*=[%.6f, %.6f]\n",
                    slow_ok ? 1 : 0, z1lo, z1hi, eratio, gm, mueff, wm, qwmin, u_star[0].lo, u_star[0].hi, u_star[4].lo, u_star[4].hi);
        double gap_lo = sub_dn(Tf_eq_iv.lo, u_star[0].hi);
        double r_ratio_lo = div_dn(bf[4].lo, u_star[4].hi);
        std::printf("  CERTIFIED PERMANENT GAP (t -> inf): T_inf(FAST) - T_inf(SLOW) >= %.8f K (R_inf ratio >= %.4fx)\n",
                    gap_lo, r_ratio_lo);
        if (!fast_ok || !slow_ok || sws != 0 || gap_lo <= 0.70) all_ok = 0;

        out << "  \"bistable_modelA_E320\": {\n"
            << "    \"params\": {\"E_cum\":320,\"lam\":0.8,\"kap\":0.4,\"Tc\":2.8,\"Lmax\":420,\"tau_tip\":20,\"eta_C\":0.7,\"mode\":3},\n"
            << "    \"order\": " << ORDER << ", \"eps_libm\": 1e-13,\n"
            << "    \"fast_yzero20_t1500\": {\"switch_t\":[" << swf0 << "," << swf1 << "]"
            << ",\"T\":[" << bf[0].lo << "," << bf[0].hi << "],\"R\":[" << bf[4].lo << "," << bf[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTf << ",\"max_rad_R\":" << rRf << std::fixed
            << ",\"frozen_lyapunov_certified\":" << (fast_ok ? "true" : "false")
            << ",\"r_in\":" << fr_in << ",\"r_cap\":" << fr_cap
            << ",\"T_max_ellipsoid\":" << fTmax << ",\"max_gap_ellipsoid\":" << fgap_max
            << ",\"sylvester_min_pivot\":" << fqmin
            << ",\"T_inf_interval\":[" << Tf_eq_iv.lo << "," << Tf_eq_iv.hi << "]"
            << ",\"T_inf_lower_bound\":" << Tf_eq_iv.lo << "},\n"
            << "    \"slow_yzero400_t5600\": {\"saw_switch\":" << (sws ? "true" : "false")
            << ",\"T\":[" << bs[0].lo << "," << bs[0].hi << "],\"R\":[" << bs[4].lo << "," << bs[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTs << ",\"max_rad_R\":" << rRs << std::fixed
            << ",\"active_cone_certified\":" << (slow_ok ? "true" : "false")
            << ",\"alpha\":0.015,\"rho\":0.004,\"gamma0\":0.010,\"gamma_perp\":0.009"
            << ",\"z1_entry\":[" << z1lo << "," << z1hi << "],\"entry_ratio\":" << eratio
            << ",\"g_margin\":" << gm << ",\"mu_eff\":" << mueff << ",\"wall_margin\":" << wm
            << ",\"q_wall_min_pivot\":" << qwmin
            << ",\"T_star_interval\":[" << u_star[0].lo << "," << u_star[0].hi << "]"
            << ",\"R_star_interval\":[" << u_star[4].lo << "," << u_star[4].hi << "]"
            << ",\"T_cap_cone\":" << sTcap << ",\"R_cap_cone\":" << sRcap << "},\n"
            << "    \"certified_T_inf_gap_lower_bound_K\":" << gap_lo << ",\n"
            << "    \"certified_R_ratio_lower_bound\":" << r_ratio_lo << "\n"
            << "  },\n";
    }

    // CASE 2: Monotone (non-bistable) Model A at E_cum = 780 GtC
    {
        SysP p_fast{780.0, 30.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7};
        double rTf = 0, rRf = 0, swf0 = 0, swf1 = 0; int swf = 0;
        Enclosure ef = run_interval(p_fast, 1500.0, 0.0625, 110.0, 0.5, rTf, rRf, swf, swf0, swf1);
        VecI bf = ef.box();
        Iv Tf_eq_iv{}; double fr_in = 0, fr_cap = 0, fTmax = 0, fgap_max = 0, fqmin = 0;
        bool fast_ok = certify_fast_frozen_4x4(bf, 1395.0, 1.0, 0.73, 2.8, 300.0, 0.7,
                                               Tf_eq_iv, fr_in, fr_cap, fTmax, fgap_max, fqmin);
        std::printf("MONO FAST(30, E=780) t=1500: sw=[%.4f, %.4f] T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    swf0, swf1, bf[0].lo, bf[0].hi, bf[4].lo, bf[4].hi, rTf);
        std::printf("  FROZEN 4x4 LYAP: ok=%d r_in=%.4f r_cap=%.4f T_max_ell=%.6f max_gap_ell=%.4f q_min=%.4f T_inf=[%.8f, %.8f]\n",
                    fast_ok ? 1 : 0, fr_in, fr_cap, fTmax, fgap_max, fqmin, Tf_eq_iv.lo, Tf_eq_iv.hi);

        SysP p_slow{780.0, 400.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7};
        double rTs = 0, rRs = 0, sws0 = 0, sws1 = 0; int sws = 0;
        Enclosure es = run_interval(p_slow, 3300.0, 0.25, 400.0, 0.25, rTs, rRs, sws, sws0, sws1);
        VecI bs = es.box();
        VecI u_star{};
        double z1lo = 0, z1hi = 0, eratio = 0, gm = 0, mueff = 0, wm = 0, qwmin = 0, sTcap = 0, sRcap = 0;
        bool slow_ok = certify_slow_active_cone(es, 1395.0, 1.0, 0.73, 2.8, 300.0, 20.0, 0.7,
                                                -0.003688, 0.010, 0.009, 0.015, 0.005,
                                                u_star, z1lo, z1hi, eratio, gm, mueff, wm, qwmin, sTcap, sRcap);
        std::printf("MONO SLOW(400, E=780) t=3300: sw=%d T=[%.8f, %.8f] R=[%.8f, %.8f] max_radT=%.3e\n",
                    sws, bs[0].lo, bs[0].hi, bs[4].lo, bs[4].hi, rTs);
        std::printf("  ACTIVE CONE 5D: ok=%d z1=[%.6f, %.6f] ratio=%.5f g_margin=%.5f mu_eff=%.6f wall_margin=%.6f q_wall=%.4f T*=[%.8f, %.8f] R*=[%.6f, %.6f]\n",
                    slow_ok ? 1 : 0, z1lo, z1hi, eratio, gm, mueff, wm, qwmin, u_star[0].lo, u_star[0].hi, u_star[4].lo, u_star[4].hi);
        double gap_lo = sub_dn(Tf_eq_iv.lo, u_star[0].hi);
        double r_ratio_lo = div_dn(bf[4].lo, u_star[4].hi);
        std::printf("  CERTIFIED MONOTONE RATCHET GAP (t -> inf): T_inf(FAST) - T_inf(SLOW) >= %.8f K (R_inf ratio >= %.4fx)\n",
                    gap_lo, r_ratio_lo);
        if (!fast_ok || !slow_ok || sws != 0 || gap_lo <= 0.14) all_ok = 0;

        out << "  \"monotone_modelA_E780\": {\n"
            << "    \"params\": {\"E_cum\":780,\"lam\":1.0,\"kap\":0.73,\"Tc\":2.8,\"Lmax\":300,\"tau_tip\":20,\"eta_C\":0.7,\"mode\":3},\n"
            << "    \"order\": " << ORDER << ", \"eps_libm\": 1e-13,\n"
            << "    \"fast_yzero30_t1500\": {\"switch_t\":[" << swf0 << "," << swf1 << "]"
            << ",\"T\":[" << bf[0].lo << "," << bf[0].hi << "],\"R\":[" << bf[4].lo << "," << bf[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTf << ",\"max_rad_R\":" << rRf << std::fixed
            << ",\"frozen_lyapunov_certified\":" << (fast_ok ? "true" : "false")
            << ",\"r_in\":" << fr_in << ",\"r_cap\":" << fr_cap
            << ",\"T_max_ellipsoid\":" << fTmax << ",\"max_gap_ellipsoid\":" << fgap_max
            << ",\"sylvester_min_pivot\":" << fqmin
            << ",\"T_inf_interval\":[" << Tf_eq_iv.lo << "," << Tf_eq_iv.hi << "]"
            << ",\"T_inf_lower_bound\":" << Tf_eq_iv.lo << "},\n"
            << "    \"slow_yzero400_t3300\": {\"saw_switch\":" << (sws ? "true" : "false")
            << ",\"T\":[" << bs[0].lo << "," << bs[0].hi << "],\"R\":[" << bs[4].lo << "," << bs[4].hi
            << "],\"max_rad_T\":" << std::scientific << rTs << ",\"max_rad_R\":" << rRs << std::fixed
            << ",\"active_cone_certified\":" << (slow_ok ? "true" : "false")
            << ",\"alpha\":0.015,\"rho\":0.005,\"gamma0\":0.010,\"gamma_perp\":0.009"
            << ",\"z1_entry\":[" << z1lo << "," << z1hi << "],\"entry_ratio\":" << eratio
            << ",\"g_margin\":" << gm << ",\"mu_eff\":" << mueff << ",\"wall_margin\":" << wm
            << ",\"q_wall_min_pivot\":" << qwmin
            << ",\"T_star_interval\":[" << u_star[0].lo << "," << u_star[0].hi << "]"
            << ",\"R_star_interval\":[" << u_star[4].lo << "," << u_star[4].hi << "]"
            << ",\"T_cap_cone\":" << sTcap << ",\"R_cap_cone\":" << sRcap << "},\n"
            << "    \"certified_T_inf_gap_lower_bound_K\":" << gap_lo << ",\n"
            << "    \"certified_R_ratio_lower_bound\":" << r_ratio_lo << "\n"
            << "  }\n";
    }

    out << "}\n";
    std::ofstream f(out_path);
    f << out.str();
    std::printf("ALL_CERTIFIED=%d Wrote %s\n", all_ok, out_path.c_str());
    return all_ok ? 0 : 2;
}
