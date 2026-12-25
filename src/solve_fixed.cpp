// Repaired PC-1252 coupled carbon-climate box ODE solver (Model A & Model B).
// Fixes documented defects in the archived prototype solve.cpp:
//   1. Irreversible vegetation/permafrost capacity loss: L_eq = 0.7*A - 13*T - R
//      (archived solve.cpp omitted -R, allowing 100% self-refill into the same land pool).
//   2. Classical 4th-order Runge-Kutta (RK4) replacing O(dt) forward Euler.
//   3. Exact piecewise-linear emissions integral (eliminating the +0.55 GtC left-Riemann bias).
//   4. Optional coupled ocean heat-uptake weakening kappa*(1 - eta_H*f(T)).
//   5. Optional Model B: Joos et al. (2013)-anchored nonlinear Revelle-Suess carbonate buffer,
//      logarithmic CO2-fertilization saturation, and Geoffroy et al. (2013) Part II two-layer EBM.
//   6. Carbon conservation tracked to ~1e-12 GtC via cumulative emissions state E(t).
//
// Build: g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -Wall -Wextra src/solve_fixed.cpp -o solve_fixed
// Usage: ./solve_fixed <model: A|B> <mode: 0..3> <E_cum_GtC> <years_to_zero> <lambda> <kappa_or_gamma> <Tc> <Lmax> [dt=0.05] [tmax=4000] [eta_C] [eta_H] [irr=1]

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

struct Params {
    bool modelB = false;
    bool irreversible = true;
    int mode = 0;
    double E_cum = 330.0;
    double yzero = 60.0;
    double lam = 1.0;
    double kap = 0.73;
    double eps = 1.25;      // Model B Geoffroy et al. (2013) Part II efficacy
    double C_u = 8.0;       // Model A: 8.0; Model B: 7.3 W yr m^-2 K^-1
    double C_d = 110.0;     // Model A: 110.0; Model B: 106.0 W yr m^-2 K^-1
    double Tc = 2.8;
    double k_sig = 6.0;
    double Lmax = 300.0;
    double tau_tip = 20.0;
    double eta_C = 0.7;     // Model A: 0.7; Model B: 0.5
    double eta_H = 0.0;
    // Model B carbonate & land parameters (Joos et al. 2013 100 GtC 1000-yr partition)
    double A0 = 593.6;      // 280 ppm * 2.12 GtC/ppm
    double F0 = 5.35;       // Myhre et al. (1998)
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
    if (t < 0.0 || t >= p.yzero) return 0.0;
    return (2.0 * p.E_cum / p.yzero) * (1.0 - t / p.yzero);
}

static State rhs(double t, const State& y, const Params& p) {
    const double T = y[0], D = y[1], A = y[2], S = y[3], L = y[4], R = y[5];
    const double e = emit_rate(t, p);
    const double f = sigmoid(p.k_sig * (T - p.Tc));
    const double die = (p.mode & 1) ? std::max(0.0, p.Lmax * f - R) / p.tau_tip : 0.0;
    const double oc_fac = (p.mode & 2) ? (1.0 - p.eta_C * f) : 1.0;
    const double kap_eff = (p.mode & 2) ? p.kap * (1.0 - p.eta_H * f) : p.kap;
    const double x = std::max(1e-12, 1.0 + A / p.A0);
    const double R_shift = p.irreversible ? R : 0.0;

    double oc = 0.0, so = 0.0, dT = 0.0, dD = 0.0;
    const double q = kap_eff * (T - D);
    if (!p.modelB) {
        oc = 0.012 * (A - 0.41 * S - 12.0 * T) * oc_fac;
        so = 0.024 * (0.7 * A - L - 13.0 * T - R_shift) - die;
        dT = (p.F0 * std::log(x) - p.lam * T - q) / p.C_u;
        dD = q / p.C_d;
    } else {
        const double Seq = p.S_cap * (std::pow(x * std::exp(-p.alpha_ST * T), 1.0 / p.R0) - 1.0);
        const double Leq = p.L_fert * std::log(x) - p.beta_LT * T - R_shift;
        oc = p.k_oc_B * (Seq - S) * oc_fac;
        so = p.k_la_B * (Leq - L) - die;
        dT = (p.F0 * std::log(x) - p.lam * T - p.eps * q) / p.C_u;
        dD = q / p.C_d;
    }
    return {dT, dD, e - oc - so, oc, so, die, e};
}

static State rk4_step(double t, const State& y, double dt, const Params& p) {
    State k1 = rhs(t, y, p);
    State y2{}, y3{}, y4{};
    for (int j = 0; j < 7; ++j) y2[j] = y[j] + 0.5 * dt * k1[j];
    State k2 = rhs(t + 0.5 * dt, y2, p);
    for (int j = 0; j < 7; ++j) y3[j] = y[j] + 0.5 * dt * k2[j];
    State k3 = rhs(t + 0.5 * dt, y3, p);
    for (int j = 0; j < 7; ++j) y4[j] = y[j] + dt * k3[j];
    State k4 = rhs(t + dt, y4, p);
    State out{};
    for (int j = 0; j < 7; ++j) out[j] = y[j] + (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
    return out;
}

int main(int argc, char** argv) {
    if (argc < 9) {
        std::fprintf(stderr, "Usage: %s <A|B> <mode> <E_cum> <yzero> <lam> <kap> <Tc> <Lmax> [dt] [tmax] [eta_C] [eta_H] [irr]\n", argv[0]);
        return 1;
    }
    Params p;
    p.modelB = (std::strcmp(argv[1], "B") == 0);
    p.mode = std::atoi(argv[2]);
    p.E_cum = std::atof(argv[3]);
    p.yzero = std::atof(argv[4]);
    p.lam = std::atof(argv[5]);
    p.kap = std::atof(argv[6]);
    p.Tc = std::atof(argv[7]);
    p.Lmax = std::atof(argv[8]);
    if (p.modelB) {
        p.C_u = 7.3;
        p.C_d = 106.0;
        p.eta_C = 0.5;
    }
    double dt = (argc > 9) ? std::atof(argv[9]) : 0.05;
    double tmax = (argc > 10) ? std::atof(argv[10]) : 4000.0;
    if (argc > 11) p.eta_C = std::atof(argv[11]);
    if (argc > 12) p.eta_H = std::atof(argv[12]);
    if (argc > 13) p.irreversible = (std::atoi(argv[13]) != 0);

    // Integrate in two segments around the kink t = yzero for exact O(dt^4) convergence.
    State y = p.modelB ? State{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
                       : State{1.4, 0.4, 300.0, 190.0, 125.0, 0.0, 0.0};
    const double M0 = p.modelB ? 0.0 : 615.0;
    const int n1 = std::max(1, static_cast<int>(std::ceil(p.yzero / dt)));
    const double h1 = p.yzero / n1;
    const int n2 = std::max(1, static_cast<int>(std::ceil((tmax - p.yzero) / dt)));
    const double h2 = (tmax - p.yzero) / n2;

    double Tpeak = y[0], tpeak = 0.0, max_mass_err = 0.0;
    double t = 0.0;
    for (int i = 0; i < n1; ++i) {
        y = rk4_step(t, y, h1, p);
        t = (i + 1) * h1;
        if (y[0] > Tpeak) { Tpeak = y[0]; tpeak = t; }
        max_mass_err = std::max(max_mass_err, std::fabs(y[2] + y[3] + y[4] - M0 - y[6]));
    }
    const double T_z = y[0];
    double T_50 = y[0], T_100 = y[0], T_150 = y[0];
    for (int i = 0; i < n2; ++i) {
        const double t_prev = t;
        const double T_prev = y[0];
        y = rk4_step(t, y, h2, p);
        t = p.yzero + (i + 1) * h2;
        if (y[0] > Tpeak) { Tpeak = y[0]; tpeak = t; }
        if (t_prev <= p.yzero + 50.0 && t >= p.yzero + 50.0)
            T_50 = T_prev + (y[0] - T_prev) * (p.yzero + 50.0 - t_prev) / (t - t_prev);
        if (t_prev <= p.yzero + 100.0 && t >= p.yzero + 100.0)
            T_100 = T_prev + (y[0] - T_prev) * (p.yzero + 100.0 - t_prev) / (t - t_prev);
        if (t_prev <= p.yzero + 150.0 && t >= p.yzero + 150.0)
            T_150 = T_prev + (y[0] - T_prev) * (p.yzero + 150.0 - t_prev) / (t - t_prev);
        max_mass_err = std::max(max_mass_err, std::fabs(y[2] + y[3] + y[4] - M0 - y[6]));
    }
    const double E_err = std::fabs(y[6] - p.E_cum);
    std::printf(
        "{\"model\":\"%s\",\"mode\":%d,\"irr\":%s,\"E_cum\":%.10g,\"yzero\":%.10g,"
        "\"lam\":%.10g,\"kap\":%.10g,\"Tc\":%.10g,\"Lmax\":%.10g,\"eta_C\":%.10g,\"eta_H\":%.10g,"
        "\"dt\":%.10g,\"tmax\":%.10g,\"T_peak\":%.12f,\"t_peak\":%.6f,\"T_tz\":%.12f,"
        "\"ZEC50\":%.12f,\"ZEC100\":%.12f,\"ZEC150\":%.12f,\"T_end\":%.12f,\"D_end\":%.12f,"
        "\"A_end\":%.12f,\"S_end\":%.12f,\"L_end\":%.12f,\"R_end\":%.12f,"
        "\"E_end\":%.12f,\"E_err\":%.3e,\"max_mass_err\":%.3e}\n",
        p.modelB ? "B" : "A", p.mode, p.irreversible ? "true" : "false",
        p.E_cum, p.yzero, p.lam, p.kap, p.Tc, p.Lmax, p.eta_C, p.eta_H,
        dt, tmax, Tpeak, tpeak, T_z,
        T_50 - T_z, T_100 - T_z, T_150 - T_z, y[0], y[1],
        y[2], y[3], y[4], y[5], y[6], E_err, max_mass_err);
    return 0;
}
