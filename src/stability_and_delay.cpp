// Stability analysis (5x5 active-release & 4x4 frozen-R Jacobians, exact Routh-Hurwitz
// minors and RHP root counts, Hopf bifurcation brackets, overlapping bistability windows),
// kap=0.4 delayed-tipping runs below/at/above E_+, and kap=0.73 saddle-node ghost scaling
// with exact 5D center-manifold asymptote c_SN = pi / sqrt(a*b).
//
// Build: g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/stability_and_delay.cpp -o stability_and_delay
// Run:   ./stability_and_delay data/stability_and_delay.json

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

static constexpr double A0 = 593.6;
static constexpr double F0 = 5.35;
static constexpr double K_SIG = 6.0;
static constexpr double TAU_TIP = 20.0;
static constexpr double CHI_A = 1.0 + 1.0 / 0.41 + 0.7;
static constexpr double BETA_A = 12.0 / 0.41 + 13.0;
static constexpr double M0_A = 615.0;
static constexpr double C_U_A = 8.0, C_D_A = 110.0;
static constexpr double K_OC_A = 0.012, K_LA_A = 0.024;

static constexpr double S_CAP = 14000.0;
static constexpr double R0_REV = 10.0;
static constexpr double L_FERT = 380.0;
static constexpr double BETA_LT = 45.0;
static constexpr double ALPHA_ST = 0.015;
static constexpr double K_OC_B = 0.012 / 2.358490566;
static constexpr double K_LA_B = 0.025;
static constexpr double C_U_B = 7.3, C_D_B = 106.0, EPS_B = 1.25;

using Vec5 = std::array<double, 5>;
using Mat5 = std::array<std::array<double, 5>, 5>;
using State = std::array<double, 7>;

static inline double sigmoid(double x) {
    if (x >= 500.0) return 1.0;
    if (x <= -500.0) return 0.0;
    return 1.0 / (1.0 + std::exp(-x));
}

static inline double phi_A(double T, double lam, double Lmax, double Tc) {
    return CHI_A * A0 * (std::exp(lam * T / F0) - 1.0) - BETA_A * T - Lmax * sigmoid(K_SIG * (T - Tc));
}
static inline double dphi_A(double T, double lam, double Lmax, double Tc) {
    double f = sigmoid(K_SIG * (T - Tc));
    return CHI_A * A0 * (lam / F0) * std::exp(lam * T / F0) - BETA_A - Lmax * K_SIG * f * (1.0 - f);
}
static inline double phi_B(double T, double lam, double Lmax, double Tc) {
    double x = std::exp(lam * T / F0);
    return A0 * (x - 1.0) + S_CAP * (std::pow(x * std::exp(-ALPHA_ST * T), 1.0 / R0_REV) - 1.0)
           + L_FERT * std::log(x) - BETA_LT * T - Lmax * sigmoid(K_SIG * (T - Tc));
}
static inline double dphi_B(double T, double lam, double Lmax, double Tc) {
    double x = std::exp(lam * T / F0);
    double gs = (lam / F0 - ALPHA_ST) / R0_REV;
    double f = sigmoid(K_SIG * (T - Tc));
    return A0 * (lam / F0) * x + S_CAP * gs * std::exp(gs * T) + L_FERT * (lam / F0)
           - BETA_LT - Lmax * K_SIG * f * (1.0 - f);
}

static Mat5 jac_A(double T, double lam, double kap, double Lmax, double Tc, double eta_C, bool active = true) {
    double f = sigmoid(K_SIG * (T - Tc));
    double fp = K_SIG * f * (1.0 - f);
    double As = A0 * (std::exp(lam * T / F0) - 1.0);
    double koc = K_OC_A * (1.0 - eta_C * f);
    double al = F0 / (A0 + As);
    double gR = active ? 1.0 : 0.0;
    double d_die_dT = gR * Lmax * fp / TAU_TIP;
    double d_die_dR = -gR / TAU_TIP;
    double d_oc_dT = -12.0 * koc;
    double d_oc_dA = koc;
    double d_oc_dS = -0.41 * koc;
    double d_so_dT = -K_LA_A * 13.0 - d_die_dT;
    double d_so_dA = K_LA_A * 1.7;
    double d_so_dS = K_LA_A;
    double d_so_dR = -K_LA_A - d_die_dR;
    Mat5 J{};
    J[0] = {-(lam + kap) / C_U_A, kap / C_U_A, al / C_U_A, 0.0, 0.0};
    J[1] = {kap / C_D_A, -kap / C_D_A, 0.0, 0.0, 0.0};
    J[2] = {-(d_oc_dT + d_so_dT), 0.0, -(d_oc_dA + d_so_dA), -(d_oc_dS + d_so_dS), -d_so_dR};
    J[3] = {d_oc_dT, 0.0, d_oc_dA, d_oc_dS, 0.0};
    J[4] = {d_die_dT, 0.0, 0.0, 0.0, d_die_dR};
    return J;
}

static Mat5 jac_B(double T, double lam, double gam, double Lmax, double Tc, double eta_C, bool active = true) {
    double f = sigmoid(K_SIG * (T - Tc));
    double fp = K_SIG * f * (1.0 - f);
    double x = std::exp(lam * T / F0);
    double As = A0 * (x - 1.0);
    double up = std::pow(x * std::exp(-ALPHA_ST * T), 1.0 / R0_REV);
    double dSeq_dA = S_CAP * (1.0 / R0_REV) * up / (A0 + As);
    double dSeq_dT = S_CAP * (1.0 / R0_REV) * up * (-ALPHA_ST);
    double dLeq_dA = L_FERT / (A0 + As);
    double dLeq_dT = -BETA_LT;
    double koc = K_OC_B * (1.0 - eta_C * f);
    double al = F0 / (A0 + As);
    double gR = active ? 1.0 : 0.0;
    double d_die_dT = gR * Lmax * fp / TAU_TIP;
    double d_die_dR = -gR / TAU_TIP;
    double d_oc_dT = koc * dSeq_dT;
    double d_oc_dA = koc * dSeq_dA;
    double d_oc_dS = -koc;
    double d_so_dT = K_LA_B * dLeq_dT - d_die_dT;
    double d_so_dA = K_LA_B * (dLeq_dA + 1.0);
    double d_so_dS = K_LA_B;
    double d_so_dR = -K_LA_B - d_die_dR;
    Mat5 J{};
    J[0] = {-(lam + EPS_B * gam) / C_U_B, EPS_B * gam / C_U_B, al / C_U_B, 0.0, 0.0};
    J[1] = {gam / C_D_B, -gam / C_D_B, 0.0, 0.0, 0.0};
    J[2] = {-(d_oc_dT + d_so_dT), 0.0, -(d_oc_dA + d_so_dA), -(d_oc_dS + d_so_dS), -d_so_dR};
    J[3] = {d_oc_dT, 0.0, d_oc_dA, d_oc_dS, 0.0};
    J[4] = {d_die_dT, 0.0, 0.0, 0.0, d_die_dR};
    return J;
}

static double det_n(std::vector<std::vector<double>> A) {
    int n = static_cast<int>(A.size());
    double det = 1.0;
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) == 0.0) return 0.0;
        if (piv != col) { std::swap(A[col], A[piv]); det = -det; }
        det *= A[col][col];
        for (int r = col + 1; r < n; ++r) {
            double f = A[r][col] / A[col][col];
            for (int j = col; j < n; ++j) A[r][j] -= f * A[col][j];
        }
    }
    return det;
}

struct RHInfo {
    std::array<double, 5> a;   // mu^5 + a0 mu^4 + ... + a4
    std::array<double, 5> D;   // Hurwitz minors D1..D5
    bool hurwitz;
    int rhp_count;             // exact when all D[k] != 0
};

static RHInfo routh_hurwitz_5(const Mat5& J) {
    // Faddeev-LeVerrier for det(mu*I - J) = mu^5 + c1 mu^4 + ... + c5
    std::array<double, 6> c{};
    c[0] = 1.0;
    Mat5 B{};
    for (int k = 1; k <= 5; ++k) {
        Mat5 JB{};
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) {
                double s = (i == j) ? c[k - 1] : 0.0;
                for (int m = 0; m < 5; ++m) s += J[i][m] * B[m][j];
                JB[i][j] = s;
            }
        B = JB;
        double tr = 0.0;
        for (int i = 0; i < 5; ++i)
            for (int m = 0; m < 5; ++m) tr += J[i][m] * B[m][i];
        c[k] = -tr / k;
    }
    auto ga = [&](int m) { return (m >= 0 && m <= 5) ? c[m] : 0.0; };
    std::vector<std::vector<double>> H(5, std::vector<double>(5, 0.0));
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            H[i][j] = ga(2 * (i + 1) - (j + 1));
    RHInfo info{};
    for (int i = 0; i < 5; ++i) info.a[i] = c[i + 1];
    for (int k = 1; k <= 5; ++k) {
        std::vector<std::vector<double>> sub(k, std::vector<double>(k, 0.0));
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) sub[i][j] = H[i][j];
        info.D[k - 1] = det_n(sub);
    }
    info.hurwitz = true;
    for (int i = 0; i < 5; ++i) if (info.a[i] <= 0.0 || info.D[i] <= 0.0) info.hurwitz = false;
    double seq[6] = {1.0, info.D[0], info.D[1] / info.D[0], info.D[2] / info.D[1],
                     info.D[3] / info.D[2], info.D[4] / info.D[3]};
    int sc = 0;
    for (int i = 0; i < 5; ++i) if (seq[i] * seq[i + 1] < 0.0) sc++;
    info.rhp_count = sc;
    return info;
}

static bool hurwitz_4(const Mat5& J) {
    // 4x4 leading principal submatrix (frozen-R Jacobian on T,D,A,S)
    double c[5] = {1.0, 0, 0, 0, 0};
    double B[4][4]{};
    for (int k = 1; k <= 4; ++k) {
        double JB[4][4]{};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                double s = (i == j) ? c[k - 1] : 0.0;
                for (int m = 0; m < 4; ++m) s += J[i][m] * B[m][j];
                JB[i][j] = s;
            }
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) B[i][j] = JB[i][j];
        double tr = 0.0;
        for (int i = 0; i < 4; ++i) for (int m = 0; m < 4; ++m) tr += J[i][m] * B[m][i];
        c[k] = -tr / k;
    }
    auto ga = [&](int m) { return (m >= 0 && m <= 4) ? c[m] : 0.0; };
    for (int k = 1; k <= 4; ++k) {
        if (c[k] <= 0.0) return false;
        std::vector<std::vector<double>> sub(k, std::vector<double>(k, 0.0));
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) sub[i][j] = ga(2 * (i + 1) - (j + 1));
        if (det_n(sub) <= 0.0) return false;
    }
    return true;
}

template <typename DPhiFn>
static bool find_folds(DPhiFn dphi, double lam, double Lmax, double Tc, double t0, double t1, double& T_hi, double& T_lo) {
    int n = 4000;
    std::vector<double> roots;
    double prev_t = t0, prev_v = dphi(t0, lam, Lmax, Tc);
    for (int i = 1; i <= n; ++i) {
        double t = t0 + (t1 - t0) * i / n;
        double v = dphi(t, lam, Lmax, Tc);
        if (prev_v * v <= 0.0) {
            double a = prev_t, b = t, fa = prev_v;
            for (int it = 0; it < 70; ++it) {
                double m = 0.5 * (a + b), fm = dphi(m, lam, Lmax, Tc);
                if (fa * fm <= 0.0) b = m; else { a = m; fa = fm; }
            }
            roots.push_back(0.5 * (a + b));
        }
        prev_t = t; prev_v = v;
    }
    if (roots.size() < 2) return false;
    T_hi = roots.front();
    T_lo = roots.back();
    return true;
}

struct BranchWindow {
    bool lower_all_stable;
    bool upper_all_stable;
    double E_H_lo, T_H_lo, omega_H_lo;
    double E_H_up, T_H_up, omega_H_up;
    double overlap_GtC;
    int max_rhp_lo, max_rhp_up;
};

template <typename PhiFn, typename JacFn>
static BranchWindow branch_stability_window(PhiFn phi, JacFn jac, double lam, double kap, double Lmax, double Tc, double eta_C,
                                            double T_min, double T_hi, double T_lo, double T_max, double M0) {
    BranchWindow bw{};
    double E_hi = phi(T_hi, lam, Lmax, Tc) - M0;
    double E_lo = phi(T_lo, lam, Lmax, Tc) - M0;
    bw.E_H_lo = E_hi; bw.T_H_lo = -1.0; bw.omega_H_lo = -1.0;
    bw.E_H_up = E_lo; bw.T_H_up = -1.0; bw.omega_H_up = -1.0;
    bw.lower_all_stable = true; bw.upper_all_stable = true;
    bw.max_rhp_lo = 0; bw.max_rhp_up = 0;

    // Lower branch: T in [T_min, T_hi - 1e-5]
    int N = 600;
    double prev_t = T_min;
    RHInfo prev_r = routh_hurwitz_5(jac(prev_t, lam, kap, Lmax, Tc, eta_C, true));
    if (!prev_r.hurwitz) { bw.lower_all_stable = false; bw.max_rhp_lo = std::max(bw.max_rhp_lo, prev_r.rhp_count); }
    for (int i = 1; i <= N; ++i) {
        double t = T_min + (T_hi - 1e-5 - T_min) * i / N;
        RHInfo r = routh_hurwitz_5(jac(t, lam, kap, Lmax, Tc, eta_C, true));
        if (!r.hurwitz) {
            bw.lower_all_stable = false;
            bw.max_rhp_lo = std::max(bw.max_rhp_lo, r.rhp_count);
            if (bw.T_H_lo < 0.0 && prev_r.hurwitz) {
                double a = prev_t, b = t;
                for (int it = 0; it < 70; ++it) {
                    double m = 0.5 * (a + b);
                    if (routh_hurwitz_5(jac(m, lam, kap, Lmax, Tc, eta_C, true)).hurwitz) a = m; else b = m;
                }
                bw.T_H_lo = 0.5 * (a + b);
                bw.E_H_lo = phi(bw.T_H_lo, lam, Lmax, Tc) - M0;
                RHInfo rh = routh_hurwitz_5(jac(bw.T_H_lo, lam, kap, Lmax, Tc, eta_C, true));
                // At Hopf D4=0, pure imaginary frequency omega satisfies D2 * omega^2 = D3 / ... wait:
                // p(i*w) = (a0*w^4 - a2*w^2 + a4) + i*w*(w^4 - a1*w^2 + a3)? Careful: mu^5 + a1 mu^4 + a2 mu^3 + a3 mu^2 + a4 mu + a5:
                // Re: a1*w^4 - a3*w^2 + a5 = 0; Im: w*(w^4 - a2*w^2 + a4) = 0 => w^2 = (a1*a4 - a5) / (a1*a2 - a3) = (a1*a4 - a5) / D2!
                double w2 = (rh.a[0] * rh.a[3] - rh.a[4]) / rh.D[1];
                bw.omega_H_lo = (w2 > 0.0) ? std::sqrt(w2) : 0.0;
            }
        }
        prev_t = t; prev_r = r;
    }

    // Upper branch: T descending from T_max to T_lo + 1e-5
    prev_t = T_max;
    prev_r = routh_hurwitz_5(jac(prev_t, lam, kap, Lmax, Tc, eta_C, true));
    if (!prev_r.hurwitz) { bw.upper_all_stable = false; bw.max_rhp_up = std::max(bw.max_rhp_up, prev_r.rhp_count); }
    for (int i = 1; i <= N; ++i) {
        double t = T_max - (T_max - (T_lo + 1e-5)) * i / N;
        RHInfo r = routh_hurwitz_5(jac(t, lam, kap, Lmax, Tc, eta_C, true));
        if (!r.hurwitz) {
            bw.upper_all_stable = false;
            bw.max_rhp_up = std::max(bw.max_rhp_up, r.rhp_count);
            if (bw.T_H_up < 0.0 && prev_r.hurwitz) {
                double a = prev_t, b = t;
                for (int it = 0; it < 70; ++it) {
                    double m = 0.5 * (a + b);
                    if (routh_hurwitz_5(jac(m, lam, kap, Lmax, Tc, eta_C, true)).hurwitz) a = m; else b = m;
                }
                bw.T_H_up = 0.5 * (a + b);
                bw.E_H_up = phi(bw.T_H_up, lam, Lmax, Tc) - M0;
                RHInfo rh = routh_hurwitz_5(jac(bw.T_H_up, lam, kap, Lmax, Tc, eta_C, true));
                double w2 = (rh.a[0] * rh.a[3] - rh.a[4]) / rh.D[1];
                bw.omega_H_up = (w2 > 0.0) ? std::sqrt(w2) : 0.0;
            }
        }
        prev_t = t; prev_r = r;
    }
    bw.overlap_GtC = bw.E_H_lo - bw.E_H_up;
    return bw;
}

static State rhs_A(double t, const State& y, double E_cum, double yzero, double lam, double kap,
                   double Tc, double Lmax, double eta_C, bool irr) {
    const double T = y[0], D = y[1], A = y[2], S = y[3], L = y[4], R = y[5];
    const double e = (t >= 0.0 && t < yzero) ? (2.0 * E_cum / yzero) * (1.0 - t / yzero) : 0.0;
    const double f = sigmoid(K_SIG * (T - Tc));
    const double die = (irr ? std::max(0.0, Lmax * f - R) : (Lmax * f - R)) / TAU_TIP;
    const double oc = K_OC_A * (A - 0.41 * S - 12.0 * T) * (1.0 - eta_C * f);
    const double so = K_LA_A * (0.7 * A - L - 13.0 * T - R) - die;
    const double q = kap * (T - D);
    return {(F0 * std::log(std::max(1e-12, 1.0 + A / A0)) - lam * T - q) / C_U_A,
            q / C_D_A, e - oc - so, oc, so, die, e};
}

struct SimRes {
    double t_half, T_end, R_end, gap_end, dT_end;
    int pin_flips;
    bool tipped;
};

static SimRes run_A(double E_cum, double yzero, double lam, double kap, double Tc, double Lmax,
                    double eta_C, bool irr, double dt, double tmax) {
    State y = {1.4, 0.4, 300.0, 190.0, 125.0, 0.0, 0.0};
    double t = 0.0, t_half = -1.0;
    int pin_flips = 0;
    bool prev_act = (Lmax * sigmoid(K_SIG * (y[0] - Tc)) > y[5]);
    double knots[3] = {0.0, yzero, tmax};
    for (int seg = 0; seg < 2; ++seg) {
        double a = knots[seg], b = knots[seg + 1];
        int n = std::max(1, static_cast<int>(std::ceil((b - a) / dt)));
        double h = (b - a) / n;
        for (int i = 0; i < n; ++i) {
            double t0 = t, R0 = y[5];
            State k1 = rhs_A(t, y, E_cum, yzero, lam, kap, Tc, Lmax, eta_C, irr), tmp{};
            for (int j = 0; j < 7; ++j) tmp[j] = y[j] + 0.5 * h * k1[j];
            State k2 = rhs_A(t + 0.5 * h, tmp, E_cum, yzero, lam, kap, Tc, Lmax, eta_C, irr);
            for (int j = 0; j < 7; ++j) tmp[j] = y[j] + 0.5 * h * k2[j];
            State k3 = rhs_A(t + 0.5 * h, tmp, E_cum, yzero, lam, kap, Tc, Lmax, eta_C, irr);
            for (int j = 0; j < 7; ++j) tmp[j] = y[j] + h * k3[j];
            State k4 = rhs_A(t + h, tmp, E_cum, yzero, lam, kap, Tc, Lmax, eta_C, irr);
            for (int j = 0; j < 7; ++j) y[j] += (h / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            t = a + (i + 1) * h;
            if (t_half < 0.0 && y[5] >= 0.5 * Lmax && R0 < 0.5 * Lmax)
                t_half = t0 + (t - t0) * (0.5 * Lmax - R0) / std::max(1e-30, y[5] - R0);
            bool act = (Lmax * sigmoid(K_SIG * (y[0] - Tc)) > y[5]);
            if (t > yzero && act != prev_act) pin_flips++;
            prev_act = act;
        }
    }
    double gap = Lmax * sigmoid(K_SIG * (y[0] - Tc)) - y[5];
    State dy = rhs_A(t, y, E_cum, yzero, lam, kap, Tc, Lmax, eta_C, irr);
    return {t_half, y[0], y[5], gap, dy[0], pin_flips, y[5] > 0.5 * Lmax};
}

static Vec5 nullspace_1d(const Mat5& A) {
    // Eliminate rows with partial pivoting on first 4 pivot positions (rank-4 matrix)
    double M[5][5]{};
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) M[i][j] = A[i][j];
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        for (int r = col + 1; r < 5; ++r)
            if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
        if (piv != col) for (int j = 0; j < 5; ++j) std::swap(M[col][j], M[piv][j]);
        for (int r = col + 1; r < 5; ++r) {
            double f = M[r][col] / M[col][col];
            for (int j = col; j < 5; ++j) M[r][j] -= f * M[col][j];
        }
    }
    Vec5 v{};
    v[4] = 1.0;
    for (int i = 3; i >= 0; --i) {
        double s = 0.0;
        for (int j = i + 1; j < 5; ++j) s += M[i][j] * v[j];
        v[i] = -s / M[i][i];
    }
    return v;
}

static double center_manifold_c_sn(double T_hi, double lam, double kap, double Lmax, double Tc, double eta_C) {
    Mat5 J = jac_A(T_hi, lam, kap, Lmax, Tc, eta_C, true);
    Mat5 JT{};
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) JT[i][j] = J[j][i];
    Vec5 v = nullspace_1d(J);
    Vec5 l = nullspace_1d(JT);
    double s0 = v[0];
    for (int i = 0; i < 5; ++i) v[i] /= s0;
    double lv = 0.0;
    for (int i = 0; i < 5; ++i) lv += l[i] * v[i];
    for (int i = 0; i < 5; ++i) l[i] /= lv;

    double f_th = sigmoid(K_SIG * (T_hi - Tc));
    double As = A0 * (std::exp(lam * T_hi / F0) - 1.0);
    double Ss = (As - 12.0 * T_hi) / 0.41;
    double Rs = Lmax * f_th;
    double Mh = phi_A(T_hi, lam, Lmax, Tc);
    auto F5 = [&](const Vec5& u, double M) -> Vec5 {
        double T = u[0], D = u[1], A = u[2], S = u[3], R = u[4];
        double f = sigmoid(K_SIG * (T - Tc));
        double die = (Lmax * f - R) / TAU_TIP;
        double oc = K_OC_A * (A - 0.41 * S - 12.0 * T) * (1.0 - eta_C * f);
        double L = M - A - S;
        double so = K_LA_A * (0.7 * A - L - 13.0 * T - R) - die;
        double q = kap * (T - D);
        return {(F0 * std::log(1.0 + A / A0) - lam * T - q) / C_U_A, q / C_D_A, -oc - so, oc, die};
    };
    Vec5 uf = {T_hi, T_hi, As, Ss, Rs};
    Vec5 up{}, um{};
    double h = 1e-5;
    for (int i = 0; i < 5; ++i) { up[i] = uf[i] + h * v[i]; um[i] = uf[i] - h * v[i]; }
    Vec5 f0 = F5(uf, Mh), fp = F5(up, Mh), fm = F5(um, Mh);
    Vec5 dM_p = F5(uf, Mh + 1e-4), dM_m = F5(uf, Mh - 1e-4);
    double a = 0.0, b = 0.0;
    for (int i = 0; i < 5; ++i) {
        a += 0.5 * l[i] * (fp[i] - 2.0 * f0[i] + fm[i]) / (h * h);
        b += l[i] * (dM_p[i] - dM_m[i]) / (2e-4);
    }
    return 3.14159265358979323846 / std::sqrt(a * b);
}

static std::string fn(double x, int p = 6) {
    std::ostringstream s;
    s << std::fixed << std::setprecision(p) << x;
    return s.str();
}

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/stability_and_delay.json";
    std::ostringstream out;
    out << "{\n";

    // 1. Model A cusp stability table (just inside equilibrium cusp, lam = lam_cusp_lo - 0.005)
    {
        struct Row { const char* name; double Lmax, Tc, lam_t, t0, t1; };
        const Row rows[] = {
            {"L300_Tc1.8", 300.0, 1.8, 0.808, 1.4, 2.2},
            {"L420_Tc1.8", 420.0, 1.8, 1.027, 1.4, 2.2},
            {"L420_Tc2.5", 420.0, 2.5, 0.936, 2.1, 2.9},
            {"L420_Tc2.8", 420.0, 2.8, 0.903, 2.4, 3.2},
            {"L420_Tc3.0", 420.0, 3.0, 0.882, 2.6, 3.4},
        };
        out << "  \"modelA_cusp_stability\": [\n";
        bool first = true;
        for (const auto& r : rows) {
            double Th = 0, Tl = 0;
            find_folds(dphi_A, r.lam_t, r.Lmax, r.Tc, r.t0, r.t1, Th, Tl);
            for (double kap : {0.4, 0.73, 1.3}) {
                for (double eC : {0.0, 0.7}) {
                    auto bw = branch_stability_window(phi_A, jac_A, r.lam_t, kap, r.Lmax, r.Tc, eC,
                                                      r.Tc - 1.2, Th, Tl, r.Tc + 1.2, M0_A);
                    if (!first) out << ",\n";
                    first = false;
                    out << "    {\"name\":\"" << r.name << "\",\"Lmax\":" << fn(r.Lmax, 0)
                        << ",\"Tc\":" << fn(r.Tc, 1) << ",\"lam_test\":" << fn(r.lam_t, 3)
                        << ",\"kap\":" << fn(kap, 2) << ",\"eta_C\":" << fn(eC, 1)
                        << ",\"lower_all_stable\":" << (bw.lower_all_stable ? "true" : "false")
                        << ",\"upper_all_stable\":" << (bw.upper_all_stable ? "true" : "false")
                        << ",\"both_full_fold_stable\":" << ((bw.lower_all_stable && bw.upper_all_stable) ? "true" : "false")
                        << ",\"overlap_GtC\":" << fn(bw.overlap_GtC, 4) << "}";
                }
            }
        }
        out << "\n  ],\n";
    }

    // 2. Model A (Lmax=420, Tc=2.8) detailed window vs lam (kap=0.4, eta_C=0.7) and vs kap (lam=0.8)
    double Th_08 = 0, Tl_08 = 0;
    find_folds(dphi_A, 0.8, 420.0, 2.8, 2.2, 3.4, Th_08, Tl_08);
    double E_hi_08 = phi_A(Th_08, 0.8, 420.0, 2.8) - M0_A;
    double E_lo_08 = phi_A(Tl_08, 0.8, 420.0, 2.8) - M0_A;
    {
        // Find exact lam where overlap vanishes for kap=0.4, eta_C=0.7
        auto ov_lam = [&](double lam) {
            double Th = 0, Tl = 0;
            find_folds(dphi_A, lam, 420.0, 2.8, 2.0, 3.6, Th, Tl);
            return branch_stability_window(phi_A, jac_A, lam, 0.4, 420.0, 2.8, 0.7, 1.8, Th, Tl, 3.6, M0_A).overlap_GtC;
        };
        double la = 0.815, lb = 0.822;
        for (int it = 0; it < 45; ++it) { double m = 0.5 * (la + lb); if (ov_lam(m) > 0.0) la = m; else lb = m; }
        double lam_ov0 = 0.5 * (la + lb);

        // Find exact kap where lower branch stays stable up to fold at lam=0.8, eta_C=0.7
        auto lo_ok = [&](double kap) {
            return branch_stability_window(phi_A, jac_A, 0.8, kap, 420.0, 2.8, 0.7, 2.0, Th_08, Tl_08, 3.5, M0_A).lower_all_stable;
        };
        double ka = 0.70, kb = 0.73;
        for (int it = 0; it < 40; ++it) { double m = 0.5 * (ka + kb); if (lo_ok(m)) kb = m; else ka = m; }
        double kap_lo_min = kb;

        // Find exact kap where both branches stay stable up to fold at lam=0.8, eta_C=0.0
        auto both0_ok = [&](double kap) {
            auto bw = branch_stability_window(phi_A, jac_A, 0.8, kap, 420.0, 2.8, 0.0, 2.0, Th_08, Tl_08, 3.5, M0_A);
            return bw.lower_all_stable && bw.upper_all_stable;
        };
        double k0a = 0.65, k0b = 0.75;
        for (int it = 0; it < 40; ++it) { double m = 0.5 * (k0a + k0b); if (both0_ok(m)) k0b = m; else k0a = m; }
        double kap_both_eC0_min = k0b;

        out << "  \"modelA_L420_Tc28_windows\": {\n"
            << "    \"lam08_E_lo\":" << fn(E_lo_08, 8) << ",\"lam08_E_hi\":" << fn(E_hi_08, 8)
            << ",\"lam08_T_hi_fold\":" << fn(Th_08, 8) << ",\"lam08_T_lo_fold\":" << fn(Tl_08, 8)
            << ",\"lam08_fold_width_GtC\":" << fn(E_hi_08 - E_lo_08, 8)
            << ",\"kap04_eC07_overlap_vanishes_lam\":" << fn(lam_ov0, 6)
            << ",\"lam08_eC07_lower_stable_kap_min\":" << fn(kap_lo_min, 5)
            << ",\"lam08_eC00_both_stable_kap_min\":" << fn(kap_both_eC0_min, 5)
            << ",\"vs_lam_kap04_eC07\":[\n";
        const double lams[] = {0.80, 0.82, 0.84, 0.86, 0.88, 0.90};
        for (size_t i = 0; i < 6; ++i) {
            double lam = lams[i], Th = 0, Tl = 0;
            find_folds(dphi_A, lam, 420.0, 2.8, 2.0, 3.6, Th, Tl);
            double El = phi_A(Tl, lam, 420.0, 2.8) - M0_A, Eh = phi_A(Th, lam, 420.0, 2.8) - M0_A;
            auto bw = branch_stability_window(phi_A, jac_A, lam, 0.4, 420.0, 2.8, 0.7, 1.8, Th, Tl, 3.6, M0_A);
            out << "      {\"lam\":" << fn(lam, 2) << ",\"E_lo\":" << fn(El, 4) << ",\"E_hi\":" << fn(Eh, 4)
                << ",\"E_H_lo\":" << fn(bw.E_H_lo, 5) << ",\"T_H_lo\":" << fn(bw.T_H_lo, 6)
                << ",\"E_H_up\":" << fn(bw.E_H_up, 5) << ",\"T_H_up\":" << fn(bw.T_H_up, 6)
                << ",\"period_H_lo_yr\":" << fn(bw.omega_H_lo > 0 ? 2.0 * 3.14159265358979323846 / bw.omega_H_lo : -1.0, 2)
                << ",\"overlap_GtC\":" << fn(bw.overlap_GtC, 5)
                << ",\"any_both_stable\":" << (bw.overlap_GtC > 0.0 ? "true" : "false") << "}"
                << (i + 1 < 6 ? "," : "") << "\n";
        }
        out << "    ],\"vs_kap_lam08\":[\n";
        const double kaps[] = {0.4, 0.5, 0.6, 0.7, 0.73, 0.8, 1.0, 1.3};
        bool first = true;
        for (double kap : kaps) {
            for (double eC : {0.0, 0.7}) {
                auto bw = branch_stability_window(phi_A, jac_A, 0.8, kap, 420.0, 2.8, eC, 2.0, Th_08, Tl_08, 3.5, M0_A);
                if (!first) out << ",\n";
                first = false;
                out << "      {\"kap\":" << fn(kap, 2) << ",\"eta_C\":" << fn(eC, 1)
                    << ",\"lower_all_stable\":" << (bw.lower_all_stable ? "true" : "false")
                    << ",\"upper_all_stable\":" << (bw.upper_all_stable ? "true" : "false")
                    << ",\"E_H_lo\":" << fn(bw.E_H_lo, 5) << ",\"E_H_up\":" << fn(bw.E_H_up, 5)
                    << ",\"overlap_GtC\":" << fn(bw.overlap_GtC, 5) << "}";
            }
        }
        // Check E=320 (certified RIT unique equilibrium) & fast-path locked equilibrium
        double a = 2.0, b = 2.6;
        for (int it = 0; it < 70; ++it) { double m = 0.5 * (a + b); if (phi_A(m, 0.8, 420.0, 2.8) - M0_A < 320.0) a = m; else b = m; }
        double T320 = 0.5 * (a + b);
        Mat5 J320 = jac_A(T320, 0.8, 0.4, 420.0, 2.8, 0.7, true);
        Mat5 J320_frz = jac_A(T320, 0.8, 0.4, 420.0, 2.8, 0.7, false);
        auto rh320 = routh_hurwitz_5(J320);
        bool frz320 = hurwitz_4(J320_frz);
        out << "\n    ],\"E320_kap04_eC07\":{\"T_eq\":" << fn(T320, 8)
            << ",\"active_5x5_hurwitz\":" << (rh320.hurwitz ? "true" : "false")
            << ",\"frozen_4x4_hurwitz\":" << (frz320 ? "true" : "false") << "}\n  },\n";
    }

    // 3. Model B cusp stability table (gam=0.73, eps=1.25) + lam=1.0 L350 Tc2.5 full fold interval
    {
        struct Row { const char* name; double Lmax, Tc, lam_t, t0, t1; };
        const Row rows[] = {
            {"L200_Tc2.0", 200.0, 2.0, 0.746, 1.6, 2.4},
            {"L350_Tc2.0", 350.0, 2.0, 1.144, 1.6, 2.4},
            {"L420_Tc2.0", 420.0, 2.0, 1.315, 1.6, 2.4},
            {"L350_Tc2.5", 350.0, 2.5, 1.105, 2.1, 2.9},
        };
        out << "  \"modelB_cusp_stability\": [\n";
        bool first = true;
        for (const auto& r : rows) {
            double Th = 0, Tl = 0;
            find_folds(dphi_B, r.lam_t, r.Lmax, r.Tc, r.t0, r.t1, Th, Tl);
            for (double eC : {0.0, 0.5}) {
                auto bw = branch_stability_window(phi_B, jac_B, r.lam_t, 0.73, r.Lmax, r.Tc, eC,
                                                  r.Tc - 1.2, Th, Tl, r.Tc + 1.2, 0.0);
                if (!first) out << ",\n";
                first = false;
                out << "    {\"name\":\"" << r.name << "\",\"Lmax\":" << fn(r.Lmax, 0)
                    << ",\"Tc\":" << fn(r.Tc, 1) << ",\"lam_test\":" << fn(r.lam_t, 3)
                    << ",\"gam\":0.73,\"eps\":1.25,\"eta_C\":" << fn(eC, 1)
                    << ",\"lower_all_stable\":" << (bw.lower_all_stable ? "true" : "false")
                    << ",\"upper_all_stable\":" << (bw.upper_all_stable ? "true" : "false")
                    << ",\"both_full_fold_stable\":" << ((bw.lower_all_stable && bw.upper_all_stable) ? "true" : "false")
                    << ",\"overlap_GtC\":" << fn(bw.overlap_GtC, 4) << "}";
            }
        }
        double ThB = 0, TlB = 0;
        find_folds(dphi_B, 1.0, 350.0, 2.5, 2.0, 3.0, ThB, TlB);
        auto bwB0 = branch_stability_window(phi_B, jac_B, 1.0, 0.73, 350.0, 2.5, 0.0, 1.5, ThB, TlB, 3.3, 0.0);
        auto bwB5 = branch_stability_window(phi_B, jac_B, 1.0, 0.73, 350.0, 2.5, 0.5, 1.5, ThB, TlB, 3.3, 0.0);
        out << "\n  ],\n  \"modelB_lam1_L350_Tc25_stability\": {\"E_lo\":" << fn(phi_B(TlB, 1.0, 350.0, 2.5), 5)
            << ",\"E_hi\":" << fn(phi_B(ThB, 1.0, 350.0, 2.5), 5)
            << ",\"gam\":0.73,\"eps\":1.25"
            << ",\"eC00_both_full_fold_stable\":" << ((bwB0.lower_all_stable && bwB0.upper_all_stable) ? "true" : "false")
            << ",\"eC05_both_full_fold_stable\":" << ((bwB5.lower_all_stable && bwB5.upper_all_stable) ? "true" : "false")
            << "},\n";
    }

    // 4. kap=0.4, eta_C=0.7, lam=0.8, Lmax=420, Tc=2.8, yzero=400: runs BELOW, AT, and ABOVE E_+
    {
        out << "  \"modelA_kap04_delay_at_and_below_Ehi\": {\n"
            << "    \"E_hi\":" << fn(E_hi_08, 8) << ",\"dt\":0.1,\"tmax\":40000,\"irr_runs\":[\n";
        const double Es[] = {340.0, 342.0, 344.0, 345.0, 345.5, 345.8, 345.9, 345.95, 345.97, 345.99,
                             346.0, 346.1, 346.167, 346.2, 346.3, E_hi_08,
                             E_hi_08 + 0.01, E_hi_08 + 0.05, E_hi_08 + 0.1, E_hi_08 + 0.2, E_hi_08 + 0.5, E_hi_08 + 1.0};
        const size_t nE = sizeof(Es) / sizeof(Es[0]);
        for (size_t i = 0; i < nE; ++i) {
            SimRes r = run_A(Es[i], 400.0, 0.8, 0.4, 2.8, 420.0, 0.7, true, 0.1, 40000.0);
            out << "      {\"E_cum\":" << fn(Es[i], 6) << ",\"dE\":" << fn(Es[i] - E_hi_08, 6)
                << ",\"tipped\":" << (r.tipped ? "true" : "false")
                << ",\"t_half\":" << fn(r.t_half, 3)
                << ",\"T_end\":" << fn(r.T_end, 5) << ",\"R_end\":" << fn(r.R_end, 2)
                << ",\"gap_end\":" << fn(r.gap_end, 4) << ",\"pin_flips\":" << r.pin_flips << "}"
                << (i + 1 < nE ? "," : "") << "\n";
        }
        out << "    ],\"rev_runs\":[\n";
        const double Erev[] = {340.0, 341.0, 342.0, 344.0, 345.0, 346.0, E_hi_08};
        for (size_t i = 0; i < 7; ++i) {
            SimRes r = run_A(Erev[i], 400.0, 0.8, 0.4, 2.8, 420.0, 0.7, false, 0.2, 20000.0);
            out << "      {\"E_cum\":" << fn(Erev[i], 6) << ",\"dE\":" << fn(Erev[i] - E_hi_08, 6)
                << ",\"tipped\":" << (r.tipped ? "true" : "false")
                << ",\"t_half\":" << fn(r.t_half, 3)
                << ",\"T_end\":" << fn(r.T_end, 5) << ",\"R_end\":" << fn(r.R_end, 2) << "}"
                << (i + 1 < 7 ? "," : "") << "\n";
        }
        out << "    ]}\n  ,\n";
    }

    // 5. kap=0.73, eta_C=0.7, lam=0.8, Lmax=420, Tc=2.8: GENUINE saddle-node ghost scaling!
    {
        double c_sn = center_manifold_c_sn(Th_08, 0.8, 0.73, 420.0, 2.8, 0.7);
        out << "  \"modelA_kap073_ghost_delay\": {\n"
            << "    \"E_hi\":" << fn(E_hi_08, 8) << ",\"kap\":0.73,\"eta_C\":0.7,\"dt\":0.2,\"tmax\":65000"
            << ",\"c_SN_center_manifold\":" << fn(c_sn, 3) << ",\"irr_y400\":[\n";
        const double dEs[] = {-0.5, -0.1, -0.01, -0.001, 0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0};
        const size_t nD = sizeof(dEs) / sizeof(dEs[0]);
        for (size_t i = 0; i < nD; ++i) {
            double dE = dEs[i];
            SimRes r = run_A(E_hi_08 + dE, 400.0, 0.8, 0.73, 2.8, 420.0, 0.7, true, 0.2, 65000.0);
            double delay = (r.t_half > 0.0) ? r.t_half - 400.0 : -1.0;
            double scaled = (dE > 0.0 && delay > 0.0) ? delay * std::sqrt(dE) : -1.0;
            out << "      {\"dE\":" << fn(dE, 4) << ",\"E_cum\":" << fn(E_hi_08 + dE, 6)
                << ",\"tipped\":" << (r.tipped ? "true" : "false")
                << ",\"t_half\":" << fn(r.t_half, 3) << ",\"delay_after_netzero\":" << fn(delay, 3)
                << ",\"delay_times_sqrt_dE\":" << fn(scaled, 3)
                << ",\"T_end\":" << fn(r.T_end, 5) << ",\"R_end\":" << fn(r.R_end, 2) << "}"
                << (i + 1 < nD ? "," : "") << "\n";
        }
        out << "    ],\"irr_y800\":[\n";
        const double dEs2[] = {-0.01, 0.0, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0};
        for (size_t i = 0; i < 8; ++i) {
            double dE = dEs2[i];
            SimRes r = run_A(E_hi_08 + dE, 800.0, 0.8, 0.73, 2.8, 420.0, 0.7, true, 0.2, 65000.0);
            double delay = (r.t_half > 0.0) ? r.t_half - 800.0 : -1.0;
            double scaled = (dE > 0.0 && delay > 0.0) ? delay * std::sqrt(dE) : -1.0;
            out << "      {\"dE\":" << fn(dE, 4) << ",\"tipped\":" << (r.tipped ? "true" : "false")
                << ",\"t_half\":" << fn(r.t_half, 3) << ",\"delay_after_netzero\":" << fn(delay, 3)
                << ",\"delay_times_sqrt_dE\":" << fn(scaled, 3) << ",\"R_end\":" << fn(r.R_end, 2) << "}"
                << (i + 1 < 8 ? "," : "") << "\n";
        }
        out << "    ],\"rev_y400\":[\n";
        const double dEs3[] = {0.0, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0};
        for (size_t i = 0; i < 7; ++i) {
            double dE = dEs3[i];
            SimRes r = run_A(E_hi_08 + dE, 400.0, 0.8, 0.73, 2.8, 420.0, 0.7, false, 0.2, 65000.0);
            double delay = (r.t_half > 0.0) ? r.t_half - 400.0 : -1.0;
            out << "      {\"dE\":" << fn(dE, 4) << ",\"tipped\":" << (r.tipped ? "true" : "false")
                << ",\"t_half\":" << fn(r.t_half, 3) << ",\"delay_after_netzero\":" << fn(delay, 3)
                << ",\"R_end\":" << fn(r.R_end, 2) << "}"
                << (i + 1 < 7 ? "," : "") << "\n";
        }
        out << "    ],\"dt_check_dE001\":";
        SimRes r01 = run_A(E_hi_08 + 0.01, 400.0, 0.8, 0.73, 2.8, 420.0, 0.7, true, 0.1, 25000.0);
        out << "{\"dt\":0.1,\"t_half\":" << fn(r01.t_half, 3) << ",\"R_end\":" << fn(r01.R_end, 2) << "}\n  }\n}\n";
    }

    std::ofstream f(out_path);
    f << out.str();
    std::printf("Wrote %s (%zu bytes)\n", out_path.c_str(), out.str().size());
    return 0;
}
