// Comprehensive PC-1252 numerical suite (Model A repaired & Model B Joos/Geoffroy/Armstrong McKay).
// Uses segment-split RK4 (exact O(dt^4) across emissions ramp kink t = yzero) and OpenMP (<= 8 threads).
//
// Build: g++ -O3 -std=c++17 -fopenmp -fno-fast-math -ffp-contract=off -Wall -Wextra src/pc1252_suite.cpp -o pc1252_suite
// Run:   OMP_NUM_THREADS=8 ./pc1252_suite data/suite_results.json

#include <omp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <random>
#include <sstream>
#include <string>
#include <vector>

struct Params {
    bool modelB = false;
    bool irr = true;
    int mode = 0;
    // Emissions profile: 0 = linear ramp to zero over yzero; 1 = overshoot (linear up/down + CDR)
    int e_profile = 0;
    double E_cum = 330.0;
    double yzero = 60.0;
    double E_gross = 0.0;   // profile 1: positive emissions over [0, t_pos]
    double t_pos = 0.0;
    double t_cdr = 0.0;     // profile 1: constant CDR over [t_pos, t_pos + t_cdr] removing E_gross - E_cum
    double lam = 1.0;
    double kap = 0.73;
    double eps = 1.25;
    double C_u = 8.0;
    double C_d = 110.0;
    double Tc = 2.8;
    double k_sig = 6.0;
    double Lmax = 300.0;
    double tau_tip = 20.0;
    double eta_C = 0.7;
    double eta_H = 0.0;
    double A0 = 593.6;
    double F0 = 5.35;
    double S_cap = 14000.0;
    double R0 = 10.0;
    double L_fert = 380.0;
    double beta_LT = 45.0;
    double alpha_ST = 0.015;
    double k_oc_B = 0.012 / 2.358490566;
    double k_la_B = 0.025;
};

using State = std::array<double, 7>; // T, D, A, S, L, R, E

static inline double sigmoid(double x) {
    if (x >= 500.0) return 1.0;
    if (x <= -500.0) return 0.0;
    return 1.0 / (1.0 + std::exp(-x));
}

static inline double emit_rate(double t, const Params& p) {
    if (p.e_profile == 0) {
        if (t < 0.0 || t >= p.yzero) return 0.0;
        return (2.0 * p.E_cum / p.yzero) * (1.0 - t / p.yzero);
    } else if (p.e_profile == 2) {
        return 0.0; // pulse test: E_cum injected at t=0
    } else {
        if (t >= 0.0 && t < p.t_pos) {
            return (2.0 * p.E_gross / p.t_pos) * (1.0 - t / p.t_pos);
        }
        if (t >= p.t_pos && t < p.t_pos + p.t_cdr) {
            return -(p.E_gross - p.E_cum) / p.t_cdr;
        }
        return 0.0;
    }
}

static State rhs(double t, const State& y, const Params& p) {
    const double T = y[0], D = y[1], A = y[2], S = y[3], L = y[4], R = y[5];
    const double e = emit_rate(t, p);
    const double f = sigmoid(p.k_sig * (T - p.Tc));
    const double die = (p.mode & 1) ? std::max(0.0, p.Lmax * f - R) / p.tau_tip : 0.0;
    const double oc_fac = (p.mode & 2) ? (1.0 - p.eta_C * f) : 1.0;
    const double kap_eff = (p.mode & 2) ? p.kap * (1.0 - p.eta_H * f) : p.kap;
    const double x = std::max(1e-12, 1.0 + A / p.A0);
    const double R_shift = p.irr ? R : 0.0;
    const double q = kap_eff * (T - D);
    if (!p.modelB) {
        const double oc = 0.012 * (A - 0.41 * S - 12.0 * T) * oc_fac;
        const double so = 0.024 * (0.7 * A - L - 13.0 * T - R_shift) - die;
        return {(p.F0 * std::log(x) - p.lam * T - q) / p.C_u, q / p.C_d, e - oc - so, oc, so, die, e};
    } else {
        const double Seq = p.S_cap * (std::pow(x * std::exp(-p.alpha_ST * T), 1.0 / p.R0) - 1.0);
        const double Leq = p.L_fert * std::log(x) - p.beta_LT * T - R_shift;
        const double oc = p.k_oc_B * (Seq - S) * oc_fac;
        const double so = p.k_la_B * (Leq - L) - die;
        return {(p.F0 * std::log(x) - p.lam * T - p.eps * q) / p.C_u, q / p.C_d, e - oc - so, oc, so, die, e};
    }
}

static State rk4_step(double t, const State& y, double dt, const Params& p) {
    State k1 = rhs(t, y, p);
    State tmp{};
    for (int j = 0; j < 7; ++j) tmp[j] = y[j] + 0.5 * dt * k1[j];
    State k2 = rhs(t + 0.5 * dt, tmp, p);
    for (int j = 0; j < 7; ++j) tmp[j] = y[j] + 0.5 * dt * k2[j];
    State k3 = rhs(t + 0.5 * dt, tmp, p);
    for (int j = 0; j < 7; ++j) tmp[j] = y[j] + dt * k3[j];
    State k4 = rhs(t + dt, tmp, p);
    State out{};
    for (int j = 0; j < 7; ++j) out[j] = y[j] + (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
    return out;
}

struct SimOut {
    double T_peak = 0, t_peak = 0, T_tz = 0, T_50 = 0, T_100 = 0, T_150 = 0, T_200 = 0;
    double T_end = 0, D_end = 0, A_end = 0, S_end = 0, L_end = 0, R_end = 0;
    double E_err = 0, max_mass_err = 0, t_half = -1.0;
};

static SimOut integrate(const Params& p, double dt = 0.05, double tmax = 4000.0) {
    State y = p.modelB ? State{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
                       : State{1.4, 0.4, 300.0, 190.0, 125.0, 0.0, 0.0};
    double M0 = p.modelB ? 0.0 : 615.0;
    if (p.e_profile == 2) { y[2] += p.E_cum; y[6] += p.E_cum; }

    std::vector<double> knots;
    knots.push_back(0.0);
    if (p.e_profile == 0 && p.yzero > 0.0) knots.push_back(p.yzero);
    if (p.e_profile == 1) {
        if (p.t_pos > 0.0) knots.push_back(p.t_pos);
        if (p.t_cdr > 0.0) knots.push_back(p.t_pos + p.t_cdr);
    }
    knots.push_back(tmax);
    const double t_zero = (p.e_profile == 0) ? p.yzero : (p.e_profile == 1 ? p.t_pos + p.t_cdr : 0.0);

    SimOut o;
    o.T_peak = y[0];
    double t = 0.0;
    bool got_tz = false, got50 = false, got100 = false, got150 = false, got200 = false;
    auto check_t = [&](double t0, double T0, double R0_prev, double t1, double T1, double R1) {
        if (T1 > o.T_peak) { o.T_peak = T1; o.t_peak = t1; }
        if (!got_tz && t1 >= t_zero - 1e-12) { o.T_tz = T1; got_tz = true; }
        if (!got50 && t0 <= t_zero + 50.0 && t1 >= t_zero + 50.0) {
            o.T_50 = T0 + (T1 - T0) * (t_zero + 50.0 - t0) / (t1 - t0); got50 = true;
        }
        if (!got100 && t0 <= t_zero + 100.0 && t1 >= t_zero + 100.0) {
            o.T_100 = T0 + (T1 - T0) * (t_zero + 100.0 - t0) / (t1 - t0); got100 = true;
        }
        if (!got150 && t0 <= t_zero + 150.0 && t1 >= t_zero + 150.0) {
            o.T_150 = T0 + (T1 - T0) * (t_zero + 150.0 - t0) / (t1 - t0); got150 = true;
        }
        if (!got200 && t0 <= t_zero + 200.0 && t1 >= t_zero + 200.0) {
            o.T_200 = T0 + (T1 - T0) * (t_zero + 200.0 - t0) / (t1 - t0); got200 = true;
        }
        if (o.t_half < 0.0 && p.Lmax > 0.0 && R1 >= 0.5 * p.Lmax && R0_prev < 0.5 * p.Lmax) {
            o.t_half = t0 + (t1 - t0) * (0.5 * p.Lmax - R0_prev) / std::max(1e-30, R1 - R0_prev);
        }
    };
    if (t_zero == 0.0) { o.T_tz = y[0]; got_tz = true; }

    for (size_t seg = 0; seg + 1 < knots.size(); ++seg) {
        const double a = knots[seg], b = knots[seg + 1];
        if (b <= a) continue;
        const int n = std::max(1, static_cast<int>(std::ceil((b - a) / dt)));
        const double h = (b - a) / n;
        for (int i = 0; i < n; ++i) {
            const double t0 = t, T0 = y[0], R0_p = y[5];
            y = rk4_step(t, y, h, p);
            t = a + (i + 1) * h;
            check_t(t0, T0, R0_p, t, y[0], y[5]);
            o.max_mass_err = std::max(o.max_mass_err, std::fabs(y[2] + y[3] + y[4] - M0 - y[6]));
        }
    }
    o.T_end = y[0]; o.D_end = y[1]; o.A_end = y[2]; o.S_end = y[3]; o.L_end = y[4]; o.R_end = y[5];
    o.E_err = std::fabs(y[6] - p.E_cum);
    return o;
}

static std::vector<std::array<double, 4>> pulse_trace(double E_pulse, bool coupled, double dt = 0.05) {
    Params p;
    p.modelB = true; p.mode = 0; p.e_profile = 2; p.E_cum = E_pulse; p.lam = 1.24; p.kap = 0.73;
    if (!coupled) { p.alpha_ST = 0.0; p.beta_LT = 0.0; }
    State y = {0.0, 0.0, E_pulse, 0.0, 0.0, 0.0, E_pulse};
    const std::vector<double> ts = {10, 50, 100, 500, 1000};
    std::vector<std::array<double, 4>> res;
    double t = 0.0;
    for (double target : ts) {
        const int n = std::max(1, static_cast<int>(std::ceil((target - t) / dt)));
        const double h = (target - t) / n;
        for (int i = 0; i < n; ++i) {
            y = rk4_step(t, y, h, p);
            t = target - (n - 1 - i) * h;
        }
        t = target;
        res.push_back({target, y[2] / E_pulse, y[3] / E_pulse, y[4] / E_pulse});
    }
    return res;
}

static SimOut euler_orig(const Params& p, double dt = 0.1, double tmax = 4000.0) {
    double T = 1.4, D = 0.4, A = 300.0, S = 190.0, L = 125.0, R = 0.0, E = 0.0;
    const int n = static_cast<int>(std::round(tmax / dt));
    SimOut o; o.T_peak = T;
    for (int i = 0; i < n; ++i) {
        double t = i * dt;
        double e = std::max(0.0, (2.0 * p.E_cum / p.yzero) * (1.0 - t / p.yzero));
        double f = sigmoid(p.k_sig * (T - p.Tc));
        double die = (p.mode & 1) ? std::max(0.0, p.Lmax * f - R) / p.tau_tip : 0.0;
        double oc = 0.012 * (A - 0.41 * S - 12.0 * T) * (1.0 - ((p.mode & 2) ? p.eta_C * f : 0.0));
        double so = 0.024 * (0.7 * A - L - 13.0 * T - (p.irr ? R : 0.0)) - die;
        double q = p.kap * (T - D);
        R += dt * die; A += dt * (e - oc - so); S += dt * oc; L += dt * so; E += dt * e;
        T += dt * (p.F0 * std::log(1.0 + A / p.A0) - p.lam * T - q) / p.C_u;
        D += dt * q / p.C_d;
        if (T > o.T_peak) o.T_peak = T;
    }
    o.T_end = T; o.A_end = A; o.R_end = R; o.E_err = std::fabs(E - p.E_cum);
    return o;
}

static double eq_T_A(double M_eff, double lam) {
    const double chi = 1.0 + 1.0 / 0.41 + 0.7;
    const double beta = 12.0 / 0.41 + 13.0;
    double lo = 0.0, hi = 12.0;
    for (int i = 0; i < 100; ++i) {
        double m = 0.5 * (lo + hi);
        double A = (M_eff + beta * m) / chi;
        if (5.35 * std::log(1.0 + A / 593.6) - lam * m > 0.0) lo = m;
        else hi = m;
    }
    return 0.5 * (lo + hi);
}

static double qtile(std::vector<double> v, double q) {
    std::sort(v.begin(), v.end());
    double idx = q * (v.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(idx));
    size_t hi = static_cast<size_t>(std::ceil(idx));
    return v[lo] * (1.0 - (idx - lo)) + v[hi] * (idx - lo);
}

static std::string fnum(double x, int prec = 8) {
    std::ostringstream s;
    s << std::fixed << std::setprecision(prec) << x;
    return s.str();
}

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/suite_results.json";
    std::ostringstream out;
    out << "{\n";

    // 1. dt Convergence Table (Model A mode=3 irr=true E=320 yzero=20 lam=0.8 kap=0.4 Tc=2.8 Lmax=420)
    //    plus original Euler O(dt) check.
    {
        Params p; p.E_cum = 320.0; p.yzero = 20.0; p.lam = 0.8; p.kap = 0.4; p.Tc = 2.8; p.Lmax = 420.0; p.mode = 3;
        const std::vector<double> dts = {0.2, 0.1, 0.05, 0.025, 0.0125};
        SimOut ref = integrate(p, 0.00625, 1000.0);
        out << "  \"convergence\": [\n";
        for (size_t i = 0; i < dts.size(); ++i) {
            SimOut r = integrate(p, dts[i], 1000.0);
            SimOut eu = euler_orig(p, dts[i], 1000.0);
            out << "    {\"dt\":" << fnum(dts[i], 4)
                << ",\"rk4_T_peak\":" << fnum(r.T_peak, 12)
                << ",\"rk4_T_end\":" << fnum(r.T_end, 12)
                << ",\"rk4_R_end\":" << fnum(r.R_end, 10)
                << ",\"rk4_err_T_end\":" << std::scientific << std::setprecision(3) << std::fabs(r.T_end - ref.T_end)
                << ",\"rk4_err_T_peak\":" << std::fabs(r.T_peak - ref.T_peak)
                << ",\"rk4_E_err\":" << r.E_err
                << ",\"rk4_mass_err\":" << r.max_mass_err
                << ",\"euler_err_T_end\":" << std::fabs(eu.T_end - ref.T_end)
                << ",\"euler_E_err\":" << eu.E_err << std::fixed
                << "}" << (i + 1 < dts.size() ? "," : "") << "\n";
        }
        out << "  ],\n";
    }

    // 2. Model A: Buggy (irr=false) vs Repaired (irr=true) across modes 0..3 & super-additivity
    {
        const std::vector<double> E_list = {165, 330, 495, 660, 900};
        const std::vector<double> yz_list = {30, 60, 90, 120, 200};
        out << "  \"modelA_bug_vs_fixed\": [\n";
        bool first = true;
        for (double E : E_list) {
            for (double yz : yz_list) {
                SimOut fix[4], bug[4];
                for (int m = 0; m < 4; ++m) {
                    Params pf; pf.E_cum = E; pf.yzero = yz; pf.lam = 1.0; pf.kap = 0.6; pf.Tc = 2.2; pf.Lmax = 300.0; pf.mode = m; pf.irr = true;
                    fix[m] = integrate(pf, 0.05, 4000.0);
                    Params pb = pf; pb.irr = false;
                    bug[m] = integrate(pb, 0.05, 4000.0);
                }
                double dTp1 = fix[1].T_peak - fix[0].T_peak;
                double dTp2 = fix[2].T_peak - fix[0].T_peak;
                double dTp3 = fix[3].T_peak - fix[0].T_peak;
                double z100_0 = fix[0].T_100 - fix[0].T_tz;
                double z100_1 = fix[1].T_100 - fix[1].T_tz;
                double z100_2 = fix[2].T_100 - fix[2].T_tz;
                double z100_3 = fix[3].T_100 - fix[3].T_tz;
                if (!first) out << ",\n";
                first = false;
                out << "    {\"E_cum\":" << fnum(E, 0) << ",\"yzero\":" << fnum(yz, 0)
                    << ",\"fix_T_peak\":[" << fnum(fix[0].T_peak,5) << "," << fnum(fix[1].T_peak,5) << "," << fnum(fix[2].T_peak,5) << "," << fnum(fix[3].T_peak,5) << "]"
                    << ",\"fix_T_end\":[" << fnum(fix[0].T_end,5) << "," << fnum(fix[1].T_end,5) << "," << fnum(fix[2].T_end,5) << "," << fnum(fix[3].T_end,5) << "]"
                    << ",\"fix_ZEC100\":[" << fnum(z100_0,5) << "," << fnum(z100_1,5) << "," << fnum(z100_2,5) << "," << fnum(z100_3,5) << "]"
                    << ",\"fix_R_end\":[" << fnum(fix[1].R_end,2) << "," << fnum(fix[3].R_end,2) << "]"
                    << ",\"bug_T_end\":[" << fnum(bug[1].T_end,5) << "," << fnum(bug[3].T_end,5) << "]"
                    << ",\"bug_T_peak\":[" << fnum(bug[1].T_peak,5) << "," << fnum(bug[3].T_peak,5) << "]"
                    << ",\"superadd_T_peak\":" << fnum(dTp3 - dTp1 - dTp2, 5)
                    << ",\"superadd_ZEC100\":" << fnum((z100_3 - z100_0) - (z100_1 - z100_0) - (z100_2 - z100_0), 5)
                    << "}";
            }
        }
        out << "\n  ],\n";
    }

    // 3. Opposite-Sign Kinetic-Weakening Sweep (mode=2, Lmax=0, pure eta_C vs eta_H)
    {
        const std::vector<double> lams = {0.8, 1.0, 1.24, 1.6, 2.0};
        const std::vector<double> etaCs = {0.0, 0.3, 0.5, 0.7, 0.9};
        const std::vector<double> etaHs = {0.0, 0.25, 0.5, 0.75};
        out << "  \"kinetic_weakening\": [\n";
        bool first = true;
        for (double lam : lams) {
            for (double eC : etaCs) {
                for (double eH : etaHs) {
                    Params p; p.E_cum = 660.0; p.yzero = 30.0; p.lam = lam; p.kap = 0.73; p.Tc = 1.8; p.Lmax = 0.0;
                    p.mode = 2; p.eta_C = eC; p.eta_H = eH;
                    SimOut r = integrate(p, 0.1, 4000.0);
                    if (!first) out << ",\n";
                    first = false;
                    out << "    {\"lam\":" << fnum(lam,2) << ",\"eta_C\":" << fnum(eC,2) << ",\"eta_H\":" << fnum(eH,2)
                        << ",\"T_tz\":" << fnum(r.T_tz,5)
                        << ",\"ZEC50\":" << fnum(r.T_50 - r.T_tz,5)
                        << ",\"ZEC100\":" << fnum(r.T_100 - r.T_tz,5)
                        << ",\"ZEC200\":" << fnum(r.T_200 - r.T_tz,5)
                        << ",\"T_end\":" << fnum(r.T_end,5) << "}";
                }
            }
        }
        out << "\n  ],\n";
    }

    // 4. Bistable Rate-Induced Tipping Phase Boundary t_z*(E_cum)
    //    Model A: lam=0.8, kap=0.4, Tc=2.8, Lmax=420, mode=3, irr=true (E_lo=323.91, E_hi=346.37)
    {
        std::vector<double> Es;
        for (int e = 260; e <= 346; e += 2) Es.push_back(static_cast<double>(e));
        std::vector<std::string> rows(Es.size());
        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < Es.size(); ++i) {
            double E = Es[i];
            auto test = [&](double yz) {
                Params p; p.E_cum = E; p.yzero = yz; p.lam = 0.8; p.kap = 0.4; p.Tc = 2.8; p.Lmax = 420.0; p.mode = 3;
                return integrate(p, 0.1, 6000.0);
            };
            SimOut fast = test(10.0), slow = test(400.0);
            double tz_star = -1.0;
            if (fast.R_end > 250.0 && slow.R_end < 150.0) {
                double lo = 10.0, hi = 400.0;
                for (int it = 0; it < 20; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (test(mid).R_end > 250.0) lo = mid; else hi = mid;
                }
                tz_star = 0.5 * (lo + hi);
            }
            std::ostringstream s;
            s << "    {\"E_cum\":" << fnum(E,1)
              << ",\"fast10_T_end\":" << fnum(fast.T_end,5) << ",\"fast10_R\":" << fnum(fast.R_end,2)
              << ",\"slow400_T_end\":" << fnum(slow.T_end,5) << ",\"slow400_R\":" << fnum(slow.R_end,2)
              << ",\"dT_jump\":" << fnum(fast.T_end - slow.T_end,5)
              << ",\"tz_star\":" << fnum(tz_star,3) << "}";
            rows[i] = s.str();
        }
        out << "  \"modelA_bistable_rit\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) out << rows[i] << (i + 1 < rows.size() ? "," : "") << "\n";
        out << "  ],\n";
    }

    // 5. Monotone (non-bistable) Ratchet Rate-Dependence (lam=1.0, kap=0.73, Tc=2.8, Lmax=300, mode=3)
    {
        const std::vector<double> Es = {600, 660, 720, 750, 780, 810, 840, 900};
        const std::vector<double> yzs = {20, 30, 60, 100, 200, 400};
        out << "  \"modelA_monotone_ratchet\": [\n";
        bool first = true;
        for (double E : Es) {
            for (double yz : yzs) {
                Params p; p.E_cum = E; p.yzero = yz; p.lam = 1.0; p.kap = 0.73; p.Tc = 2.8; p.Lmax = 300.0; p.mode = 3;
                SimOut r = integrate(p, 0.1, 4000.0);
                if (!first) out << ",\n";
                first = false;
                out << "    {\"E_cum\":" << fnum(E,0) << ",\"yzero\":" << fnum(yz,0)
                    << ",\"T_peak\":" << fnum(r.T_peak,5) << ",\"T_end\":" << fnum(r.T_end,5)
                    << ",\"R_end\":" << fnum(r.R_end,2) << ",\"ZEC100\":" << fnum(r.T_100 - r.T_tz,5) << "}";
            }
        }
        out << "\n  ],\n";
    }

    // 6. Overshoot + CDR Boundary (net E_net = 300 GtC, Model A lam=0.8 kap=0.4 Tc=2.8 Lmax=420 mode=3)
    {
        const std::vector<double> E_gross_list = {320, 350, 380, 420, 460, 500};
        const std::vector<double> t_cdr_list = {20, 50, 100, 150, 200, 300};
        out << "  \"modelA_overshoot_cdr\": [\n";
        bool first = true;
        for (double Eg : E_gross_list) {
            for (double tcdr : t_cdr_list) {
                Params p; p.e_profile = 1; p.E_cum = 300.0; p.E_gross = Eg; p.t_pos = 60.0; p.t_cdr = tcdr;
                p.lam = 0.8; p.kap = 0.4; p.Tc = 2.8; p.Lmax = 420.0; p.mode = 3;
                SimOut r = integrate(p, 0.1, 5000.0);
                if (!first) out << ",\n";
                first = false;
                out << "    {\"E_gross\":" << fnum(Eg,0) << ",\"t_pos\":60,\"t_cdr\":" << fnum(tcdr,0)
                    << ",\"E_net\":300,\"T_peak\":" << fnum(r.T_peak,5) << ",\"T_end\":" << fnum(r.T_end,5)
                    << ",\"R_end\":" << fnum(r.R_end,2) << ",\"tipped\":" << (r.R_end > 250.0 ? "true" : "false") << "}";
            }
        }
        out << "\n  ],\n";
    }

    // 7. Delayed Tipping Near E_+ = 346.3674 (yzero=400, lam=0.8, kap=0.4, Tc=2.8, Lmax=420, eta_C=0.7, mode=3)
    //    NOTE: At kap=0.4, eta_C=0.7 the lower equilibrium loses stability via Hopf at E_H = 340.78 GtC < E_+,
    //    so this is NOT a saddle-node ghost delay; see src/stability_and_delay.cpp for runs below/at E_+ and for
    //    true Delta E^{-1/2} saddle-node ghost scaling at kap=0.73 where the lower branch stays stable up to E_+.
    {
        // Compute exact E_+ numerically to 1e-10
        const double chi = 1.0 + 1.0 / 0.41 + 0.7;
        const double beta = 12.0 / 0.41 + 13.0;
        auto Mrev = [&](double T) {
            return chi * 593.6 * (std::exp(0.8 * T / 5.35) - 1.0) - beta * T - 420.0 * sigmoid(6.0 * (T - 2.8));
        };
        auto dMrev = [&](double T) {
            double f = sigmoid(6.0 * (T - 2.8));
            return chi * 593.6 * (0.8 / 5.35) * std::exp(0.8 * T / 5.35) - beta - 420.0 * 6.0 * f * (1.0 - f);
        };
        double lo = 2.4, hi = 2.8;
        for (int i = 0; i < 80; ++i) {
            double m = 0.5 * (lo + hi);
            if (dMrev(m) > 0.0) lo = m; else hi = m;
        }
        const double E_hi = Mrev(0.5 * (lo + hi)) - 615.0;
        const std::vector<double> dEs = {0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0};
        std::vector<std::string> rows(dEs.size());
        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < dEs.size(); ++i) {
            Params p; p.E_cum = E_hi + dEs[i]; p.yzero = 400.0; p.lam = 0.8; p.kap = 0.4; p.Tc = 2.8; p.Lmax = 420.0; p.mode = 3;
            SimOut r = integrate(p, 0.2, 12000.0);
            std::ostringstream s;
            s << "    {\"dE\":" << fnum(dEs[i],3) << ",\"E_cum\":" << fnum(p.E_cum,6)
              << ",\"t_half\":" << fnum(r.t_half,3)
              << ",\"delay_after_netzero\":" << fnum(r.t_half > 0 ? r.t_half - 400.0 : -1.0, 3)
              << ",\"T_peak\":" << fnum(r.T_peak,5) << ",\"R_end\":" << fnum(r.R_end,2) << "}";
            rows[i] = s.str();
        }
        out << "  \"modelA_ghost_delay\": {\"E_hi_exact\":" << fnum(E_hi, 8) << ",\"points\":[\n";
        for (size_t i = 0; i < rows.size(); ++i) out << rows[i] << (i + 1 < rows.size() ? "," : "") << "\n";
        out << "  ]},\n";
    }

    // 8. Model B Pulse-IRF Validation vs Joos et al. (2013)
    {
        out << "  \"modelB_pulse_irf\": [\n";
        bool first = true;
        for (double Ep : {100.0, 1000.0, 5000.0}) {
            for (bool cpl : {false, true}) {
                auto tr = pulse_trace(Ep, cpl, 0.1);
                if (!first) out << ",\n";
                first = false;
                out << "    {\"E_pulse\":" << fnum(Ep,0) << ",\"coupled_T\":" << (cpl ? "true" : "false") << ",\"trace\":[";
                for (size_t j = 0; j < tr.size(); ++j) {
                    out << (j ? "," : "") << "{\"t\":" << fnum(tr[j][0],0)
                        << ",\"AF\":" << fnum(tr[j][1],4)
                        << ",\"SF\":" << fnum(tr[j][2],4)
                        << ",\"LF\":" << fnum(tr[j][3],4) << "}";
                }
                out << "]}";
            }
        }
        out << "\n  ],\n";
    }

    // 9. Model B ZEC vs Warming Level (E_cum = 250..3500 GtC, yzero = 50, 100, 200, mode = 0..3)
    {
        const std::vector<double> Es = {250, 500, 750, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 3500};
        const std::vector<double> yzs = {50, 100, 200};
        out << "  \"modelB_zec_curve\": [\n";
        bool first = true;
        for (double yz : yzs) {
            for (double E : Es) {
                SimOut res[4];
                for (int m = 0; m < 4; ++m) {
                    Params p; p.modelB = true; p.C_u = 7.3; p.C_d = 106.0; p.eps = 1.25;
                    p.lam = 1.24; p.kap = 0.73; p.Tc = 2.0; p.Lmax = 200.0; p.eta_C = 0.5; p.eta_H = 0.0;
                    p.E_cum = E; p.yzero = yz; p.mode = m;
                    res[m] = integrate(p, 0.1, 3000.0);
                }
                if (!first) out << ",\n";
                first = false;
                out << "    {\"yzero\":" << fnum(yz,0) << ",\"E_cum\":" << fnum(E,0)
                    << ",\"T_tz\":[" << fnum(res[0].T_tz,4) << "," << fnum(res[1].T_tz,4) << "," << fnum(res[2].T_tz,4) << "," << fnum(res[3].T_tz,4) << "]"
                    << ",\"ZEC50\":[" << fnum(res[0].T_50-res[0].T_tz,4) << "," << fnum(res[1].T_50-res[1].T_tz,4) << "," << fnum(res[2].T_50-res[2].T_tz,4) << "," << fnum(res[3].T_50-res[3].T_tz,4) << "]"
                    << ",\"ZEC150\":[" << fnum(res[0].T_150-res[0].T_tz,4) << "," << fnum(res[1].T_150-res[1].T_tz,4) << "," << fnum(res[2].T_150-res[2].T_tz,4) << "," << fnum(res[3].T_150-res[3].T_tz,4) << "]"
                    << ",\"T_end\":[" << fnum(res[0].T_end,4) << "," << fnum(res[1].T_end,4) << "," << fnum(res[2].T_end,4) << "," << fnum(res[3].T_end,4) << "]"
                    << ",\"R_m3\":" << fnum(res[3].R_end,2)
                    << ",\"AF_m0\":" << fnum(res[0].A_end / E, 4) << "}";
            }
        }
        out << "\n  ],\n";
    }

    // 10. Model B Bistable Rate-Induced Tipping Check (lam=1.0, gam=0.73, eps=1.25, Tc=2.5, Lmax=350, mode=3)
    {
        // Note: ECS = 3.708 / 1.0 = 3.71 K (inside IPCC AR6 likely range 2.5-4.0 K!)
        // Find exact fold E_lo, E_hi for Model B!
        auto PhiB = [](double T) {
            double x = std::exp(1.0 * T / 5.35);
            return 593.6 * (x - 1.0) + 14000.0 * (std::pow(x * std::exp(-0.015 * T), 0.1) - 1.0)
                   + 380.0 * std::log(x) - 45.0 * T - 350.0 * sigmoid(6.0 * (T - 2.5));
        };
        double E_lo = 1e9, E_hi = -1e9, T_max_f = 0.0, T_min_f = 0.0;
        double prev = PhiB(1.5), prev_d = 1.0;
        for (int i = 1; i <= 2500; ++i) {
            double T = 1.5 + 0.001 * i;
            double v = PhiB(T);
            double d = v - prev;
            if (prev_d > 0.0 && d <= 0.0) { E_hi = prev; T_max_f = T - 0.001; }
            if (prev_d <= 0.0 && d > 0.0) { E_lo = prev; T_min_f = T - 0.001; }
            prev = v; prev_d = d;
        }
        out << "  \"modelB_bistable_rit\": {\"lam\":1.0,\"Tc\":2.5,\"Lmax\":350,\"E_lo\":" << fnum(E_lo,4)
            << ",\"E_hi\":" << fnum(E_hi,4) << ",\"T_hi_fold\":" << fnum(T_max_f,4) << ",\"T_lo_fold\":" << fnum(T_min_f,4) << ",\"scan\":[\n";
        std::vector<double> Es;
        for (double E = std::floor(E_lo - 60.0); E <= std::ceil(E_hi + 20.0); E += 10.0) Es.push_back(E);
        bool first = true;
        for (double E : Es) {
            Params pf; pf.modelB = true; pf.C_u = 7.3; pf.C_d = 106.0; pf.eps = 1.25;
            pf.lam = 1.0; pf.kap = 0.73; pf.Tc = 2.5; pf.Lmax = 350.0; pf.eta_C = 0.5; pf.mode = 3;
            pf.E_cum = E; pf.yzero = 20.0;
            Params ps = pf; ps.yzero = 400.0;
            SimOut rf = integrate(pf, 0.1, 6000.0), rs = integrate(ps, 0.1, 6000.0);
            if (!first) out << ",\n";
            first = false;
            out << "    {\"E_cum\":" << fnum(E,1)
                << ",\"fast20_T_end\":" << fnum(rf.T_end,5) << ",\"fast20_R\":" << fnum(rf.R_end,2)
                << ",\"slow400_T_end\":" << fnum(rs.T_end,5) << ",\"slow400_R\":" << fnum(rs.R_end,2)
                << ",\"dT_jump\":" << fnum(rf.T_end - rs.T_end,5) << "}";
        }
        out << "\n  ]},\n";
    }

    // 11. Model B Ensemble (N=1024 deterministic mt19937_64 across IPCC AR6 / Geoffroy 2013 / Armstrong McKay 2022)
    {
        const int N = 1024;
        const std::vector<double> Es = {500, 1000, 1500, 2000, 2500};
        const std::vector<double> yzs = {40, 80, 120, 200};
        out << "  \"modelB_ensemble\": [\n";
        bool first = true;
        for (double yz : yzs) {
            for (double E : Es) {
                std::vector<double> z50_m0(N), z50_m3(N), z150_m0(N), z150_m3(N), dTp_m3(N), dTend_m3(N);
                std::vector<int> tipped_m3(N);
                #pragma omp parallel for schedule(static)
                for (int i = 0; i < N; ++i) {
                    std::mt19937_64 rng(1252000000ULL + static_cast<uint64_t>(i) * 10007ULL);
                    auto u = [&]() { return std::generate_canonical<double, 53>(rng); };
                    // ECS uniform in [2.0, 4.5] K -> lam = 3.708 / ECS; gamma [0.5, 1.0]; eps [1.0, 1.6]
                    double ecs = 2.0 + 2.5 * u();
                    double lam = 3.708 / ecs;
                    double gam = 0.5 + 0.5 * u();
                    double eps = 1.0 + 0.6 * u();
                    double Tc = 1.5 + 2.5 * u();
                    double Lmax = 100.0 + 300.0 * u();
                    double etaC = 0.2 + 0.5 * u();
                    double etaH = 0.0 + 0.4 * u();
                    Params p0; p0.modelB = true; p0.C_u = 7.3; p0.C_d = 106.0; p0.eps = eps;
                    p0.lam = lam; p0.kap = gam; p0.Tc = Tc; p0.Lmax = Lmax; p0.eta_C = etaC; p0.eta_H = etaH;
                    p0.E_cum = E; p0.yzero = yz; p0.mode = 0;
                    Params p3 = p0; p3.mode = 3;
                    SimOut r0 = integrate(p0, 0.25, 2500.0);
                    SimOut r3 = integrate(p3, 0.25, 2500.0);
                    z50_m0[i] = r0.T_50 - r0.T_tz;
                    z50_m3[i] = r3.T_50 - r3.T_tz;
                    z150_m0[i] = r0.T_150 - r0.T_tz;
                    z150_m3[i] = r3.T_150 - r3.T_tz;
                    dTp_m3[i] = r3.T_peak - r0.T_peak;
                    dTend_m3[i] = r3.T_end - r0.T_end;
                    tipped_m3[i] = (r3.T_peak > Tc) ? 1 : 0;
                }
                int ntip = 0; for (int x : tipped_m3) ntip += x;
                if (!first) out << ",\n";
                first = false;
                out << "    {\"yzero\":" << fnum(yz,0) << ",\"E_cum\":" << fnum(E,0) << ",\"N\":" << N
                    << ",\"tipped_frac_m3\":" << fnum(double(ntip) / N, 4)
                    << ",\"ZEC50_m0_q05_q50_q95\":[" << fnum(qtile(z50_m0,0.05),4) << "," << fnum(qtile(z50_m0,0.5),4) << "," << fnum(qtile(z50_m0,0.95),4) << "]"
                    << ",\"ZEC50_m3_q05_q50_q95\":[" << fnum(qtile(z50_m3,0.05),4) << "," << fnum(qtile(z50_m3,0.5),4) << "," << fnum(qtile(z50_m3,0.95),4) << "]"
                    << ",\"ZEC150_m0_q05_q50_q95\":[" << fnum(qtile(z150_m0,0.05),4) << "," << fnum(qtile(z150_m0,0.5),4) << "," << fnum(qtile(z150_m0,0.95),4) << "]"
                    << ",\"ZEC150_m3_q05_q50_q95\":[" << fnum(qtile(z150_m3,0.05),4) << "," << fnum(qtile(z150_m3,0.5),4) << "," << fnum(qtile(z150_m3,0.95),4) << "]"
                    << ",\"dT_peak_m3_q50_q95\":[" << fnum(qtile(dTp_m3,0.5),4) << "," << fnum(qtile(dTp_m3,0.95),4) << "]"
                    << ",\"dT_end_m3_q50_q95\":[" << fnum(qtile(dTend_m3,0.5),4) << "," << fnum(qtile(dTend_m3,0.95),4) << "]}";
            }
        }
        out << "\n  ],\n";
    }

    // 12. Reference analytic check values
    out << "  \"meta\": {\"eq_T_A_M935_lam08\":" << fnum(eq_T_A(935.0, 0.8), 10) << "}\n}\n";

    std::ofstream f(out_path);
    f << out.str();
    std::printf("Wrote %s (%zu bytes)\n", out_path.c_str(), out.str().size());
    return 0;
}
