# PC-1252 — Equilibrium Cusp–Fold Manifold, Linear Stability Windows, Ratchet Hysteresis, Certified Rate-Induced Tipping, and Nonlinear ZEC Sign Reversal in Coupled Carbon–Climate Box ODEs

Partial result toward Physics Commons problem **PC-1252** (`PC-001252`: *Carbon-cycle tipping and warming as CO₂ emissions decline*).

> **Honest scope statement.** All proved bounds, interval enclosures, and ensembles apply to two explicitly specified mass-conserving coupled carbon–climate box ODEs: **Model A** (the repaired `PC-1252` `climate()` ODE) and **Model B** (a Joos-2013 / Geoffroy-2013-Part-II / Revelle–Suess calibrated reduced-complexity ODE). No claim is made of an empirical safety threshold for the real Earth system or for full 3D Earth system models.

## Key Results

1. **Exact equilibrium parametrization, equilibrium cusp–fold manifold, linear stability windows, and fold-width CDR debt (`verify.py`, `src/stability_and_delay.cpp`, 60-digit outward-rounded `Decimal` intervals + Routh–Hurwitz).**
   - Reduces *both* Model A and Model B to exact 1D equilibrium maps $M = \Phi(T)$ (independent of $\kappa, \eta_C, \eta_H, \tau_{\mathrm{tip}}, C_u, C_d$). Certifies **multiple-equilibrium cusp thresholds** $\lambda_{\mathrm{cusp,eq}}$ inside `PC-1252`'s parameter box (Model A $L_{\max}=420, T_c=2.8$: $\lambda_{\mathrm{cusp,eq}} \in (0.908, 0.913)\,\mathrm{W\,m^{-2}\,K^{-1}}$, $\mathrm{ECS}_{\mathrm{crit,eq}} \in (4.06, 4.08)\,\mathrm{K}$) and inside IPCC AR6 sensitivity for Model B ($L_{\max}=350, T_c=2.0$: $\lambda_{\mathrm{cusp,eq}} \in (1.149, 1.155)\,\mathrm{W\,m^{-2}\,K^{-1}}$, $\mathrm{ECS}_{\mathrm{crit,eq}} \approx 3.22\,\mathrm{K}$).
   - **Linear stability (`5×5` active-release Jacobian, 60-digit Routh–Hurwitz):** $\Phi'(T) = 0$ alone certifies multiplicity of equilibria, *not* stability of both outer branches. Certified full-fold-interval bistability holds for **all 5 Model A cusp rows at $\kappa = 1.3, \eta_C = 0$ (`mode=1`, $\tau_{\mathrm{tip}}=20$)**, for **all 4 Model B cusp rows at $\gamma = 0.73, \varepsilon = 1.25, \eta_C = 0$**, for **3/4 Model B cusp rows at $\gamma = 0.73, \varepsilon = 1.25, \eta_C = 0.5$** (including $L_{\max}=350, T_c=2.0$ and $L_{\max}=350, T_c=2.5$; exception: $L_{\max}=420, T_c=2.0$), and for Model B ($\lambda=1.0, \gamma=0.73, \varepsilon=1.25, L_{\max}=350, T_c=2.5, \eta_C \in \{0, 0.5\}$) across the entire fold interval $(852.85, 864.72)\,\mathrm{GtC}$. By contrast, in Model A ($L_{\max}=420, T_c=2.8, \kappa=0.4, \eta_C=0.7, \tau_{\mathrm{tip}}=20$), active-release Hopf bifurcations shrink the overlapping bistable window at $\lambda=0.8$ to $E \in (333.11, 340.78)\,\mathrm{GtC}$ (`width = 7.68 GtC`) and eliminate overlap entirely for $\lambda \ge 0.8193$ (including $\lambda=0.82, 0.84, 0.86, 0.88, 0.90$).
   - At Model A ($\lambda=0.8, L_{\max}=420, T_c=2.8$; folds independent of $\kappa, \eta_C$), certifies the **equilibrium folds** $(E_-, E_+) = (323.91, 346.37)\,\mathrm{GtC}$ (`distance between equilibrium folds = 22.46 GtC`, coinciding with the full two-branch linear-stability window at $\eta_C=0, \kappa \ge 0.691$, not at $\kappa=0.4, \eta_C=0.7$) and shows the irreversible ratchet requires `340.60 GtC` of CDR to recover $T_{\mathrm{back}} = T_{\mathrm{lo}}(M_-)$ from $T_{\mathrm{up}}(M_+)$ — **`15.16×` the equilibrium fold width**.
2. **Certified fixed-budget rate-induced & monotone ratchet tipping (`src/prove_ri.cpp`, order-6 Taylor-AD Lohner–QR + rigorous `t → ∞` asymptotic proofs).**
   - Proves rigorously with outward-rounded IEEE-754 intervals (`FE_UPWARD` duality, switch-crossing Banach–Picard enclosure, `4×4` frozen-$R$ Lyapunov ellipsoid for the fast paths, and `5D` positively invariant active-release cone around the interval-enclosed unique equilibrium for the slow paths) that at **identical cumulative emissions `E_cum = 320 GtC`** (strictly *below* the lower equilibrium fold $E_- = 323.91\,\mathrm{GtC}$, where the unique equilibrium $T^* = 2.439\,\mathrm{K}$ is strictly Hurwitz in both the `5×5` active-release and `4×4` frozen-$R$ Jacobians!), a fast ramp (`yzero = 20 yr`) crosses into the frozen branch in `t ∈ [135.6875, 135.6895] yr`, stays frozen forever (`R(t) ≡ R(1500) ∈ [410.0766876, 410.0766877] GtC`, ellipsoid `max_gap = -12.01 GtC < 0`, 8-vertex Sylvester `q_min = 0.9578 > 0`), and converges exponentially to `T_∞ ∈ [3.1500691905, 3.1500691906] K`, whereas a slow ramp (`yzero = 400 yr`) remains strictly on the active branch for all `t ≥ 0` (`saw_switch = false` on `[0, 5600] yr`, then trapped inside the `5D` active cone with `g_margin = +0.01317 > 0`, `mu_eff = +0.001955 > 0`, `wall_margin = +0.003051 > 0`, 16-vertex Sylvester `q_wall = 0.6747 > 0`) and converges exponentially to `(T*, R*)` — certifying a **`≥ 0.711058 K` permanent warming gap** and **`≥ 9.4930×` carbon release ratio** as $t \to \infty$.
   - Uses the same complete `t → ∞` proof in a **monotone (non-bistable)** regime (`λ=1.0, κ=0.73, L_max=300, η_C=0.7, E_cum=780 GtC`), certifying **`ΔT_∞ ≥ 0.148184 K`** and **`R_∞` ratio `≥ 1.9852×`**, and maps the full `t_z^*(E_cum)` boundary (down to `E_RI,min ≈ 260–270 GtC`) and the overshoot+CDR boundary.
3. **Hopf + ratchet-pinning delayed tipping at $\kappa = 0.4$ vs. genuine saddle-node ghost scaling at $\kappa = 0.73$ (`src/stability_and_delay.cpp`, `data/stability_and_delay.json`).**
   - **Corrected claim:** At Model A ($\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`, `yzero=400 yr`), the millennial delay near $E_+ = 346.367\,\mathrm{GtC}$ is **not** a saddle-node ghost passage and $E_+$ is **not** the forward tipping threshold: tipping already occurs below $E_+$ starting between `345.90` (ratchet-pinned, `R_end = 118.26 GtC`) and `345.95 GtC` (`t_half = 5,960.3 yr`), including `346.0` (`6,572.9 yr`) and `346.167` (`4,963.8 yr`), and at $E_+$ itself `t_half = 5,161.4 yr` is finite. The mechanism is loss of lower-branch stability at the active-release Hopf bifurcation ($E_{H,\mathrm{lo}} = 340.781\,\mathrm{GtC}$, period `391.8 yr`) interacting with intermittent ratchet pinning on the stable frozen-$R$ face and the `400-yr` ramp.
   - **Genuine saddle-node ghost ($\kappa = 0.73$):** Keeping $\lambda=0.8, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`, the lower branch remains strictly Hurwitz all the way to $E_+ = 346.367\,\mathrm{GtC}$ (valid for all $\kappa \ge 0.7193$). No trajectory tips for $\Delta E \le 0$ through `65,000 yr` (`R_end ≤ 115.48 GtC`), while for $\Delta E > 0$ the post-net-zero delay grows monotonically (`54,923.3 yr` at `+0.001 GtC`, `25,227.9 yr` at `+0.005 GtC`, `18,193.6 yr` at `+0.01 GtC`) with `delay * sqrt(dE) → 1,736.8 yr·GtC^(1/2)`, converging to the exact 5D center-manifold asymptote $c_{\mathrm{SN}} = \pi/\sqrt{ab} = 1,699.3\,\mathrm{yr\,GtC^{1/2}}$.
4. **Opposite-sign kinetic-weakening shifts (numerical) & nonlinear ZEC sign reversal (`src/pc1252_suite.cpp`, `data/suite_results.json.gz`).**
   - Numerically, for the listed short-ramp Model A settings (`mode=2, λ=0.8, κ=0.73, T_c=1.8, L_max=0, E_cum=660 GtC, t_z=30 yr`, leaving `(A_eq, T_eq)` invariant), raising ocean carbon-sink rate weakening (`η_C > 0`) increases `ZEC_50/100/200` (e.g., `ZEC_200`: `-0.325 → +0.454 K` at `η_C=0.9`), whereas ocean heat-uptake weakening (`η_H > 0`) decreases `ZEC_50/100/200` (`-0.325 → -1.301 K` at `η_H=0.75`). This `η_C` sign does **not** hold in general: longer ramps raise `T(t_z)` closer to `T_eq` and reverse the shift (e.g., `t_z=200 yr` lowers `ZEC_200` from `+0.119` to `+0.111 K` when `η_C` rises from `0` to `0.7`; `κ=0.4, E_cum=1200 GtC, t_z=300 yr` lowers `ZEC_200` from `+0.031` to `-0.141 K`).
   - Super-additive interaction between irreversible land release and ocean-sink weakening reaches `+0.235 K` on `T_peak` and `+0.338 K` on `ZEC_100`.
   - Model B matches Joos et al. (2013) `100 GtC` `1000 yr` partitioning (`AF=0.254, SF=0.587, LF=0.159`), reproduces ZECMIP-like negative `ZEC_50` below `2 °C`, and flips `ZEC_150` from `-0.117 K` (`E=500 GtC`) to `+0.068 K` (`E=1000 GtC`) to `+0.532 K` (`E=3500 GtC`) with `mode 3` tipping (qualitatively echoing Gibbs et al. 2026).
5. **Forensic audit of the archived `PC-1252` `solve.cpp` and all 4 shards (`4,096` replicas, `data/archive_audit.json`).**
   - Reproduces replica 0 of each shard to `5.2e-7`, documents the exact `+0.55 GtC` left-Riemann excess emission, the self-refilling land-pool cancellation (`dT_end(mode 1 - mode 0) ≤ 0.0073 K` across all 4,096 replicas), `dt=0.1` Euler vs RK4 errors, `t=800` non-equilibration (`mode 2` sea residual up to `33.97 GtC`), and `90.0%–99.5%` sub-threshold replicas.

## Quick Verification

```sh
PYTHONDONTWRITEBYTECODE=1 ./verify.sh
```

Requires only Python 3 standard library (`decimal`, `gzip`, `hashlib`, `json`, `math`, `os`, `sys`).

Rebuilding C++17 binaries (optional, tested with GCC 14):

```sh
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/solve_fixed.cpp -o solve_fixed
g++ -O3 -std=c++17 -fopenmp -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/pc1252_suite.cpp -o pc1252_suite
g++ -O2 -std=c++17 -frounding-math -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/prove_ri.cpp -o prove_ri
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror src/stability_and_delay.cpp -o stability_and_delay
```

## Layout

- `SOLUTION.md` — full derivations, certified bounds, linear stability & Hopf tables, corrected delay/ghost analysis, audit, and verified references.
- `verify.py`, `verify.sh` — pure-stdlib `8/8` verification suite with 60-digit outward-rounded `Decimal` intervals and Routh–Hurwitz stability certificates.
- `verify_output.txt` — deterministic replay output.
- `src/solve_fixed.cpp` — repaired standalone Model A / Model B segment-split RK4 solver.
- `src/pc1252_suite.cpp` — full numerical suite (convergence, bug-vs-fixed, kinetic weakening, RIT boundary, overshoot+CDR, `κ=0.4` delayed tipping, Model B pulse IRF, ZEC curve, and `N=1024` ensemble).
- `src/prove_ri.cpp` — order-6 Taylor-AD Lohner–QR outward-rounded interval ODE prover with switch-crossing Banach–Picard enclosure, `4×4` frozen-$R$ Lyapunov ellipsoid (fast paths), and `5D` positively invariant active-release cone (slow paths).
- `src/stability_and_delay.cpp` — `5×5` active-release / `4×4` frozen-$R$ Routh–Hurwitz stability analyzer, Hopf bifurcation finder, `κ=0.4` runs below/at/above $E_+$, and `κ=0.73` saddle-node ghost scaling + 5D center-manifold constant $c_{\mathrm{SN}}$.
- `data/archive_audit.json` — SHA-256 provenance and forensic summary of all 4 archived `PC-1252` shards (`4,096` replicas).
- `data/suite_results.json.gz` — deterministic `gzip -9 -n` output of `pc1252_suite`.
- `data/certified_ri.json` — interval-certified rate-induced & monotone ratchet separation proofs.
- `data/stability_and_delay.json` — linear stability tables, Hopf windows, `κ=0.4` sub-/super-fold runs, and `κ=0.73` ghost-scaling dataset.
