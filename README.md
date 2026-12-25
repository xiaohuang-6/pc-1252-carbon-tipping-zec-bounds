# PC-1252 — Cusp–Fold Manifold, Irreversible Ratchet Hysteresis, Certified Rate-Induced Tipping, and Nonlinear ZEC Sign Reversal in Coupled Carbon–Climate Box ODEs

Partial result toward Physics Commons problem **PC-1252** (`PC-001252`: *Carbon-cycle tipping and warming as CO₂ emissions decline*).

> **Honest scope statement.** All theorems, interval enclosures, and ensembles apply to two explicitly specified mass-conserving coupled carbon–climate box ODEs: **Model A** (the repaired `PC-1252` `climate()` ODE) and **Model B** (a Joos-2013 / Geoffroy-2013-Part-II / Revelle–Suess calibrated reduced-complexity ODE). No claim is made of an empirical safety threshold for the real Earth system or for full 3D Earth system models.

## Key Results

1. **Exact equilibrium parametrization, cusp–fold manifold, and CDR hysteresis debt (`verify.py`, 60-digit outward-rounded `Decimal` intervals).**
   - Reduces *both* Model A and Model B to exact 1D equilibrium maps $M = \Phi(T)$, certifying cusp feedbacks $\lambda_{\mathrm{cusp}}$ strictly inside `PC-1252`'s own parameter box (`L_max = 420, T_c = 2.8`: $\lambda_{\mathrm{cusp}} \in (0.908, 0.913)\,\mathrm{W\,m^{-2}\,K^{-1}}$) and inside IPCC AR6 best-estimate sensitivity for Model B (`L_max = 350, T_c = 2.0`: $\lambda_{\mathrm{cusp}} \in (1.149, 1.155)\,\mathrm{W\,m^{-2}\,K^{-1}}$, $\mathrm{ECS} \approx 3.22\,\mathrm{K}$).
   - At Model A ($\lambda=0.8, L_{\max}=420, T_c=2.8$), certifies reversible fold budgets $(E_-, E_+) = (323.91, 346.37)\,\mathrm{GtC}$ (`width = 22.46 GtC`) and proves the irreversible ratchet requires **`> 15.1×` more carbon dioxide removal (CDR)** to recover the lower-branch temperature $T_{\mathrm{back}}$ than the reversible fold width.
2. **Certified fixed-budget rate-induced & monotone ratchet tipping (`src/prove_ri.cpp`, order-6 Taylor-AD Lohner–QR interval enclosures + `5×5` Sylvester-certified Lyapunov ellipsoid).**
   - Proves rigorously with outward-rounded IEEE-754 intervals that at **identical cumulative emissions `E_cum = 320 GtC`** (strictly *below* the reversible fold minimum $E_- = 323.91\,\mathrm{GtC}$!), a fast ramp (`yzero = 20 yr`) locks in `R(100) > 404.4 GtC` and permanent warming `T_∞ > 3.139 K`, whereas a slow ramp (`yzero = 400 yr`) remains trapped in the lower basin with a **`≥ 0.68 K` certified permanent warming gap** and **`≥ 9×` carbon release ratio**.
   - Also certifies strict TCRE path-dependence in a **monotone (non-bistable)** regime (`λ=1.0, L_max=300, E_cum=780 GtC`), maps the full `t_z^*(E_cum)` boundary (down to `E_RI,min ≈ 260–270 GtC`), the overshoot+CDR boundary, and millennial delayed tipping (`> 5,200 yr` post-net-zero near `E_+`).
3. **Opposite-sign kinetic-weakening theorem & nonlinear ZEC sign reversal (`src/pc1252_suite.cpp`, `data/suite_results.json.gz`).**
   - Shows that pure ocean carbon-sink rate weakening (`η_C > 0`, leaving `(A_eq, T_eq)` invariant) strictly *increases* `ZEC_50/100/200` (e.g. `ZEC_200`: `-0.325 → +0.454 K` at `λ=0.8, η_C=0.9`), whereas ocean heat-uptake weakening (`η_H > 0`) strictly *decreases* `ZEC_50/100/200` (`-0.325 → -1.301 K` at `η_H=0.75`).
   - Super-additive interaction between irreversible land release and ocean-sink weakening reaches `+0.235 K` on `T_peak` and `+0.338 K` on `ZEC_100`.
   - Model B matches Joos et al. (2013) `100 GtC` `1000 yr` partitioning (`AF=0.254, SF=0.587, LF=0.159`), reproduces ZECMIP-like negative `ZEC_50` below `2 °C`, and flips `ZEC_150` from `-0.117 K` (`E=500 GtC`) to `+0.068 K` (`E=1000 GtC`) to `+0.532 K` (`E=3500 GtC`) with `mode 3` tipping (echoing Gibbs et al. 2026 qualitatively).
4. **Forensic audit of the archived `PC-1252` `solve.cpp` and all 4 shards (`4,096` replicas, `data/archive_audit.json`).**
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
```

## Layout

- `SOLUTION.md` — full derivations, certified bounds, numerical tables, audit, and verified references.
- `verify.py`, `verify.sh` — pure-stdlib verification suite with 60-digit outward-rounded `Decimal` intervals.
- `verify_output.txt` — deterministic replay output.
- `src/solve_fixed.cpp` — repaired standalone Model A / Model B segment-split RK4 solver.
- `src/pc1252_suite.cpp` — full numerical suite (convergence, bug-vs-fixed, kinetic weakening, RIT boundary, overshoot+CDR, ghost delay, Model B pulse IRF, ZEC curve, and `N=1024` ensemble).
- `src/prove_ri.cpp` — order-6 Taylor-AD Lohner–QR outward-rounded interval ODE prover + `5×5` Sylvester Lyapunov certificate.
- `data/archive_audit.json` — SHA-256 provenance and forensic summary of all 4 archived `PC-1252` shards (`4,096` replicas).
- `data/suite_results.json.gz` — deterministic `gzip -9 -n` output of `pc1252_suite`.
- `data/certified_ri.json` — interval-certified rate-induced & monotone ratchet separation proofs.
