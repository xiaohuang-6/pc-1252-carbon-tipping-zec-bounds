# PC-1252: Exact Cusp–Fold Manifold, Irreversible Ratchet Hysteresis, Certified Rate-Induced Tipping, and Nonlinear ZEC Sign Reversal

## 0. Scope, Attribution, and Honest Limitations

This is a **partial result** toward **PC-1252** (`PC-001252`: *Carbon-cycle tipping and warming as CO₂ emissions decline*). It addresses the open question of how vegetation/permafrost carbon release and abrupt ocean-circulation weakening alter atmospheric CO₂ and post-zero surface-temperature trajectories along pathways with weaker mitigation, within **two explicitly specified mass-conserving coupled carbon–climate box ODEs**:

- **Model A (repaired `PC-1252` `climate()` ODE):** preserves exact structure and parameter box of the archived prototype ($\lambda \in [0.8, 2.0]\,\mathrm{W\,m^{-2}\,K^{-1}}$, $\kappa \in [0.4, 1.3]\,\mathrm{W\,m^{-2}\,K^{-1}}$, $T_c \in [1.8, 4.6]\,\mathrm{K}$, $L_{\max} \in [70, 420]\,\mathrm{GtC}$, $\tau_{\mathrm{tip}}=20\,\mathrm{yr}$, $\eta_C=0.7$, $t_z \in \{30,60,90,120\}\,\mathrm{yr}$ extended to $10\text{–}400\,\mathrm{yr}$), while fixing the self-refilling land-pool cancellation defect, the $+0.55\,\mathrm{GtC}$ discrete quadrature bias, and forward-Euler truncation error.
- **Model B (literature-calibrated nonlinear model):** replaces linear buffer capacities with Revelle–Suess carbonate buffering ($S_{\mathrm{cap}}=14000\,\mathrm{GtC}$, $R_0=10$), logarithmic CO₂-fertilization saturation ($L_{\mathrm{fert}}=380\,\mathrm{GtC}$, $\beta_{LT}=45\,\mathrm{GtC\,K^{-1}}$), effective ocean solubility sensitivity ($\alpha_{ST}=0.015\,\mathrm{K^{-1}}$), and the Geoffroy et al. (2013) Part II two-layer energy-balance model ($C_u=7.3$, $C_d=106\,\mathrm{W\,yr\,m^{-2}\,K^{-1}}$, $\varepsilon=1.25$).

**What is *not* claimed:** These are reduced-complexity box ODEs, not 3D coupled Earth system models (ESMs). No empirical safety threshold, observational likelihood, or posterior tipping probability for the real Earth system is claimed.

---

## 1. Governing Equations & Mass Conservation

Both models track $(T, D, A, S, L, R, E)$: surface temperature anomaly $T$ ($\mathrm{K}$), deep-ocean anomaly $D$ ($\mathrm{K}$), excess atmospheric/ocean/land carbon anomalies $A, S, L$ ($\mathrm{GtC}$ relative to preindustrial for Model B and to the prototype baseline $M_0 = 615\,\mathrm{GtC}$ for Model A; note $L < 0$ is physically valid as a net loss relative to the $\sim 2000\,\mathrm{GtC}$ preindustrial land/permafrost stock), ratcheted cumulative tipping release $R \ge 0$ ($\mathrm{GtC}$), and cumulative anthropogenic emissions $E$ ($\mathrm{GtC}$).

For a linear mitigation ramp ending at $t_z$ with exact cumulative emissions $E_{\mathrm{cum}}$,
$$e(t) = \frac{2 E_{\mathrm{cum}}}{t_z}\left(1 - \frac{t}{t_z}\right)\mathbf{1}_{[0,t_z)}(t), \qquad \int_0^\infty e(t)\,dt = E_{\mathrm{cum}}.$$
With $f(T) = (1 + e^{-k(T - T_c)})^{-1}$ ($k = 6\,\mathrm{K^{-1}}$) and ablation mode $m \in \{0,1,2,3\}$:
$$\dot R = \mathbf{1}_{m\&1}\,\frac{\max(0, L_{\max} f(T) - R)}{\tau_{\mathrm{tip}}},$$
$$\dot S = F_{\mathrm{oc}}(T, A, S)\bigl(1 - \mathbf{1}_{m\&2}\,\eta_C f(T)\bigr), \qquad \dot L = F_{\mathrm{la}}(T, A, L, R) - \dot R,$$
$$\dot A = e(t) - \dot S - \dot L, \qquad \dot E = e(t),$$
$$C_u \dot T = F_0 \ln\!\left(1 + \frac{A}{A_0}\right) - \lambda T - \varepsilon\,\kappa\bigl(1 - \mathbf{1}_{m\&2}\,\eta_H f(T)\bigr)(T - D), \qquad C_d \dot D = \kappa\bigl(1 - \mathbf{1}_{m\&2}\,\eta_H f(T)\bigr)(T - D).$$
Here $A_0 = 280 \times 2.12 = 593.6\,\mathrm{GtC}$ and $F_0 = 5.35\,\mathrm{W\,m^{-2}}$. Since $\dot A + \dot S + \dot L = e(t) = \dot E$, total excess carbon $M(t) := A + S + L = M_0 + E(t)$ is conserved identically.

- **Model A:** $F_{\mathrm{oc}} = 0.012(A - 0.41 S - 12 T)$, $F_{\mathrm{la}} = 0.024(0.7 A - L - 13 T - R)$ (the archived `solve.cpp` omitted $-R$), $C_u = 8$, $C_d = 110$, $\varepsilon = 1$, $M_0 = 615$, initial state $(T, D, A, S, L, R) = (1.4, 0.4, 300, 190, 125, 0)$.
- **Model B:** $F_{\mathrm{oc}} = k_{\mathrm{oc},B}(S_{\mathrm{eq}}(A, T) - S)$ with $S_{\mathrm{eq}} = S_{\mathrm{cap}}[(1 + A/A_0)^{1/R_0} e^{-\alpha_{ST} T / R_0} - 1]$, $k_{\mathrm{oc},B} = 0.012/2.358490566\,\mathrm{yr}^{-1}$; $F_{\mathrm{la}} = 0.025(L_{\mathrm{fert}} \ln(1 + A/A_0) - \beta_{LT} T - R - L)$; $M_0 = 0$, initial state $(0,0,0,0,0,0)$.

---

## 2. Theorem 1 & 2: Exact Equilibrium Parametrization, Cusp–Fold Manifold, and CDR Hysteresis Debt

### 2.1 Exact 1D Equilibrium Map $M = \Phi(T)$
At any post-zero equilibrium ($e = 0$, $\dot T = \dot D = \dot S = \dot L = \dot R = 0$), radiative balance gives $1 + A_{\mathrm{eq}}(T)/A_0 = e^{\lambda T / F_0}$ and $D_{\mathrm{eq}} = T$. Substituting $S_{\mathrm{eq}}(A_{\mathrm{eq}}, T)$ and $L_{\mathrm{eq}}(A_{\mathrm{eq}}, T, R)$ into $M = A + S + L$ yields the exact closed-form curve $M = \Phi(T)$:

- **Model A** ($\chi = 1 + 1/0.41 + 0.7$, $\beta_C = 12/0.41 + 13$):
  $$\Phi_A(T) = \chi A_0\bigl(e^{\lambda T / F_0} - 1\bigr) - \beta_C T - L_{\max} f(T).$$
- **Model B:**
  $$\Phi_B(T) = A_0(x - 1) + S_{\mathrm{cap}}\bigl(x^{1/R_0} e^{-\alpha_{ST}T/R_0} - 1\bigr) + L_{\mathrm{fert}}\ln x - \beta_{LT} T - L_{\max} f(T), \qquad x = e^{\lambda T / F_0}.$$

Notice that the ocean-weakening factors $(1 - \eta_C f(T))$ and $(1 - \eta_H f(T))$ cancel identically from every equilibrium equation for $\eta_C, \eta_H < 1$. Equilibrium uniqueness holds globally if and only if $\Phi'(T) > 0$ for all $T$; a saddle-node (fold) bifurcation occurs when $\Phi'(T) = 0$, producing bistability on $(M_-, M_+)$ between the local minimum $M_- = \Phi(T_{\mathrm{lo}})$ and local maximum $M_+ = \Phi(T_{\mathrm{hi}})$.

### 2.2 60-Digit Outward-Rounded Interval-Certified Cusp Feedbacks (`verify.py`)
Using pure-stdlib 60-digit `Decimal` outward-rounded intervals (`ROUND_FLOOR` / `ROUND_CEILING`, exact Taylor series for $\exp$ and $\ln$ with rigorous geometric tails, covering $[T_c - 0.4, T_c + 0.4]$ with 200 closed subintervals):

| Model | $L_{\max}$ (GtC) | $T_c$ (K) | Certified $\lambda_{\mathrm{cusp}}$ interval ($\mathrm{W\,m^{-2}\,K^{-1}}$) | Implied $\mathrm{ECS}_{\mathrm{crit}} = F_0 \ln 2 / \lambda_{\mathrm{cusp}}$ (K) |
|---|---:|---:|---|---|
| A | 300 | 1.8 | $(0.813, 0.818)$ | $(4.53, 4.56)$ |
| A | 420 | 1.8 | $(1.032, 1.038)$ | $(3.57, 3.59)$ |
| A | 420 | 2.5 | $(0.941, 0.946)$ | $(3.92, 3.94)$ |
| A | 420 | 2.8 | $(0.908, 0.913)$ | $(4.06, 4.08)$ |
| A | 420 | 3.0 | $(0.887, 0.892)$ | $(4.16, 4.18)$ |
| B | 200 | 2.0 | $(0.751, 0.756)$ | $(4.91, 4.94)$ |
| B | 350 | 2.0 | $(1.149, 1.155)$ | $(3.21, 3.23)$ |
| B | 420 | 2.0 | $(1.320, 1.326)$ | $(2.80, 2.81)$ |
| B | 350 | 2.5 | $(1.110, 1.116)$ | $(3.32, 3.34)$ |

Thus bistability lies strictly **inside `PC-1252`'s own parameter box** ($\lambda \in [0.8, 2.0]$, $L_{\max} \in [70, 420]$, $T_c \in [1.8, 4.6]$) and, for combined tipping stocks of $350\text{–}420\,\mathrm{GtC}$ in Model B, right at the canonical $\mathrm{ECS} \approx 2.8\text{–}3.2\,\mathrm{K}$ range.

### 2.3 Irreversible Ratchet vs. Reversible Fold CDR Hysteresis Debt
At Model A ($\lambda = 0.8$, $L_{\max} = 420\,\mathrm{GtC}$, $T_c = 2.8\,\mathrm{K}$, $M_0 = 615\,\mathrm{GtC}$), 60-digit interval root-bracketing of $\Phi_A'(T) = 0$ certifies:
- Upper fold (forward tipping): $E_+ = M_+ - M_0 \in (346.367, 346.368)\,\mathrm{GtC}$.
- Lower fold (reversible recovery): $E_- = M_- - M_0 \in (323.907, 323.908)\,\mathrm{GtC}$.
- Reversible fold width: $\Delta M_{\mathrm{rev}} = M_+ - M_- \approx 22.46\,\mathrm{GtC}$.
- At $M_+$, the upper equilibrium satisfies $T_{\mathrm{up}}(M_+) \approx 3.116\,\mathrm{K}$, locking in $R_{\mathrm{peak}} = L_{\max} f(T_{\mathrm{up}}) \approx 365.18\,\mathrm{GtC}$. Under net-negative emissions (CDR), a reversible system recovers to $T_{\mathrm{back}} = T_{\mathrm{lo}}(M_-) \approx 2.455\,\mathrm{K}$ after removing $\Delta M_{\mathrm{rev}} = 22.46\,\mathrm{GtC}$; under the **irreversible ratchet**, $R = R_{\mathrm{peak}}$ remains fixed and returning to $T_{\mathrm{back}}$ requires $M \le M_{\mathrm{back,rat}} = \chi A_0 (e^{\lambda T_{\mathrm{back}}/F_0} - 1) - \beta_C T_{\mathrm{back}} - R_{\mathrm{peak}} \approx 620.76\,\mathrm{GtC}$, a total CDR debt of **`340.60 GtC` (`15.16×` the reversible fold width!)**.

For Model B at $\lambda = 1.0$, $L_{\max} = 350\,\mathrm{GtC}$, $T_c = 2.5\,\mathrm{K}$, the certified fold interval is $(E_-, E_+) = (852.85, 864.72)\,\mathrm{GtC}$ (width $11.87\,\mathrm{GtC}$), with an equilibrium jump of $+0.516\,\mathrm{K}$ across $E \in [862, 872]\,\mathrm{GtC}$. Notably, at $\gamma = 0.73, \varepsilon = 1.25$ starting from preindustrial equilibrium, ocean heat-uptake efficacy $\varepsilon > 1$ damps the fast transient enough to suppress overshoot below $E_+$ (`|dT_jump| ≤ 0.006 K`).

---

## 3. Theorem 3: Certified Fixed-Budget Rate-Induced & Monotone Ratchet Tipping

Because $\dot R \ge 0$ identically, $R(t)$ is monotonically non-decreasing: any transient overshoot above the eventual lower-branch equilibrium temperature permanently ratchets $R$ upward and shifts the post-zero equilibrium $T_{\infty}(t_z)$.

### 3.1 Rigorous Computer-Assisted Proof (`src/prove_ri.cpp`)
`src/prove_ri.cpp` implements an order-6 forward-mode Taylor automatic-differentiation (AD) Lohner–QR interval-arithmetic integrator (`-O2 -frounding-math -fno-fast-math -ffp-contract=off`, `FE_DOWNWARD`/`FE_UPWARD`, plus conservative `EPS_LIBM = 1e-13` outward inflation on `exp`/`log` — $>400\times$ glibc's `< 1 ulp` bound) on the exact mass-conserving 5-state ODE $(T, D, A, S, R)$ with $L = M(t) - A - S$, coupled to a `5×5` interval Sylvester-certified quadratic Lyapunov ellipsoid on all $16$ affine vertices of $(k_{\mathrm{oc}}, \alpha_{\mathrm{rad}}, s_f, \text{extra\_oc})$:

| Case (Model A, `mode=3`, $\tau_{\mathrm{tip}}=20$, $\eta_C=0.7$) | Fast path lower bound | Slow path Lyapunov upper bound (`16`-vertex Sylvester) | Certified permanent gap |
|---|---|---|---|
| **Bistable below fold** ($E_{\mathrm{cum}}=320 < E_-=323.91\,\mathrm{GtC}$; $\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420$) | $t_z=20, t=100$: $R \in [404.449601, 404.449601]\,\mathrm{GtC}$, $\max\mathrm{rad}\,T = 6.13\times 10^{-9}\,\mathrm{K} \Rightarrow T_\infty \ge 3.139758\,\mathrm{K}$ | $t_z=400, t=4500$: $\max\mathrm{rad}\,T = 2.98\times 10^{-9}\,\mathrm{K}$, $r_{\mathrm{in}}=0.4576 < r_{\mathrm{cap}}=0.5720$, $q_{\min}=0.9622>0 \Rightarrow T(t)\le 2.441232\,\mathrm{K},\, R(t)\le 43.3893\,\mathrm{GtC}$ | **$\Delta T_\infty \ge 0.698526\,\mathrm{K}$**, **$R$ ratio $\ge 9.3214\times$** |
| **Monotone non-bistable** ($E_{\mathrm{cum}}=780\,\mathrm{GtC}$; $\lambda=1.0, \kappa=0.73, T_c=2.8, L_{\max}=300$) | $t_z=30, t=80$: $R \in [217.504288, 217.504291]\,\mathrm{GtC}$, $\max\mathrm{rad}\,T = 5.21\times 10^{-9}\,\mathrm{K} \Rightarrow T_\infty \ge 2.855964\,\mathrm{K}$ | $t_z=400, t=2800$: $\max\mathrm{rad}\,T = 4.92\times 10^{-9}\,\mathrm{K}$, $r_{\mathrm{in}}=0.2454 < r_{\mathrm{cap}}=0.3067$, $q_{\min}=0.8045>0 \Rightarrow T(t)\le 2.709676\,\mathrm{K},\, R(t)\le 109.9483\,\mathrm{GtC}$ | **$\Delta T_\infty \ge 0.146288\,\mathrm{K}$**, **$R$ ratio $\ge 1.9782\times$** |

*(Caveat explicitly noted: the `5×5` Lyapunov certificate guarantees exponential convergence to $u^*$ for all trajectories staying on the active branch $L_{\max} f(T) \ge R$; if any perturbed trajectory ever touched the frozen-$R$ face $R = L_{\max} f(T)$ at $R_0 \le R_{\mathrm{cap}}$, $\dot R = 0$ holds $R$ constant and the carbon–climate subsystem has a unique equilibrium $T_{\mathrm{eq}}(R_0) \le T_{\mathrm{eq}}(R_{\mathrm{cap}}) < T_{\mathrm{cap}}$.)*

### 3.2 Full `t_z^*(E_cum)` Phase Boundary, Overshoot+CDR, and Millennial Delayed Tipping (`data/suite_results.json.gz`)
- **Bistable rate-induced tipping boundary** (Model A, $\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420$, `mode=3`):
  - Minimum budget for `fast10` tipping lies between $260$ and $270\,\mathrm{GtC}$ — **`54–64 GtC` (`17%–20%`) below the reversible fold minimum $E_- = 323.91\,\mathrm{GtC}$** and **`76–86 GtC` below $E_+ = 346.37\,\mathrm{GtC}$**.
  - Selected critical ramp durations $t_z^*(E_{\mathrm{cum}})$: `270 GtC → 18.62 yr` (`ΔT = +0.729 K`), `280 → 27.75 yr` (`+0.746 K`, `R = 399.3 vs 21.1 GtC`), `300 → 43.74 yr` (`+0.739 K`), `320 → 59.46 yr` (`+0.713 K`), `340 → 77.24 yr` (`+0.651 K`), `346 → 164.48 yr` (`+0.589 K`).
- **Overshoot + CDR boundary** ($E_{\mathrm{net}} = 300\,\mathrm{GtC}$, $t_{\mathrm{pos}} = 60\,\mathrm{yr}$): at $E_{\mathrm{gross}} = 320\,\mathrm{GtC}$, all $t_{\mathrm{CDR}} \in [20, 300]\,\mathrm{yr}$ avoid tipping ($R_{\mathrm{end}} = 148\text{–}198\,\mathrm{GtC}$, $T_{\mathrm{end}} = 2.61\text{–}2.71\,\mathrm{K}$); by $E_{\mathrm{gross}} = 350\,\mathrm{GtC}$, even rapid $t_{\mathrm{CDR}} = 20\,\mathrm{yr}$ tips ($R_{\mathrm{end}} = 396.3\,\mathrm{GtC}$, $T_{\mathrm{end}} = 3.088\,\mathrm{K}$).
- **Millennial ghost delay** ($y_{\mathrm{zero}} = 400\,\mathrm{yr}$, $E_{\mathrm{cum}} = E_+ + \Delta E$): crossing `R = 210 GtC` occurs at `t_half = 5,205.9 yr` ($\Delta E = 0.01$), `5,629.2 yr` ($\Delta E = 0.05$, `5,229.2 yr` post-net-zero), `4,664.8 yr` ($\Delta E = 0.1$), `4,609.5 yr` ($\Delta E = 0.2$), `3,942.2 yr` ($\Delta E = 0.5$), `3,299.2 yr` ($\Delta E = 1.0$), `2,251.9 yr` ($\Delta E = 4.0$), and `1,103.9 yr` ($\Delta E = 32.0\,\mathrm{GtC}$). This curve is **non-monotonic below $\Delta E \approx 0.2\,\mathrm{GtC}$** (confirmed identically at `dt=0.2` and `dt=0.1`, where `dE=0.01` tips `423 yr` earlier than `dE=0.05`!) and decays more smoothly than autonomous $\Delta E^{-1/2}$ scaling for $\Delta E \ge 0.5\,\mathrm{GtC}$ (~`340–640 yr` per doubling), reflecting the non-autonomous ramp and slow oscillatory deep-ocean/carbon coupling ($C_d = 110$).
- **Monotone (non-bistable) ratchet** (Model A, $\lambda=1.0, \kappa=0.73, T_c=2.8, L_{\max}=300$, $E_{\mathrm{cum}} = 780\,\mathrm{GtC}$): `yzero=20` gives $R=235.0\,\mathrm{GtC}, T_{\mathrm{end}}=2.879\,\mathrm{K}, \mathrm{ZEC}_{100}=+0.037\,\mathrm{K}$; `yzero=30` gives $R=218.1\,\mathrm{GtC}, T_{\mathrm{end}}=2.857\,\mathrm{K}$; `yzero=100, 200, 400` all give $R=109.8\,\mathrm{GtC}, T_{\mathrm{end}}=2.709\,\mathrm{K}$.

---

## 4. Opposite-Sign Ocean-Weakening Effect, Super-Additivity, and Nonlinear Model B ZEC

### 4.1 Opposite-Sign Kinetic Weakening (Model A, `mode=2`, $L_{\max}=0$, $E_{\mathrm{cum}}=660\,\mathrm{GtC}$, $t_z=30\,\mathrm{yr}$)
Even with **zero carbon tipping** and nearly identical equilibrium temperature ($T_{\mathrm{end}} = 3.02\text{–}3.05\,\mathrm{K}$ at $\lambda = 0.8$; $1.895\,\mathrm{K}$ at $\lambda = 1.24$), weakening ocean carbon uptake ($\eta_C$) and ocean heat uptake ($\eta_H$) shift ZEC in **opposite directions**:

| $\lambda$ | $\eta_C$ | $\eta_H$ | $T(t_z)$ (K) | $\mathrm{ZEC}_{50}$ (K) | $\mathrm{ZEC}_{100}$ (K) | $\mathrm{ZEC}_{200}$ (K) | $T_{\mathrm{end}}$ (K) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.80 | 0.0 | 0.00 | 2.970 | -0.382 | -0.409 | -0.325 | 3.020 |
| 0.80 | 0.7 | 0.00 | 3.152 | -0.112 | -0.048 | +0.081 | 3.020 |
| 0.80 | 0.9 | 0.00 | 3.209 | **+0.015** | **+0.172** | **+0.454** | 3.049 |
| 0.80 | 0.0 | 0.50 | 3.611 | -0.663 | -0.857 | -0.925 | 3.020 |
| 0.80 | 0.0 | 0.75 | 4.103 | -0.796 | **-1.112** | **-1.301** | 3.018 |
| 1.24 | 0.0 | 0.00 | 2.286 | -0.387 | -0.455 | -0.466 | 1.895 |
| 1.24 | 0.9 | 0.00 | 2.446 | -0.102 | -0.058 | +0.038 | 1.895 |
| 1.24 | 0.0 | 0.75 | 2.885 | -0.719 | -1.037 | -1.130 | 1.895 |

Physically, $\eta_C > 0$ delays post-zero CO₂ drawdown (sustaining elevated forcing while deep-ocean heat uptake decays), whereas $\eta_H > 0$ raises $T(t_z)$ closer to (or above) $T_{\mathrm{eq}}$ *during* the ramp, leaving negative unrealized warming after net zero.

### 4.2 Super-Additive Interaction (`mode 3` vs `mode 1 + mode 2`)
Across the Model A grid ($E_{\mathrm{cum}} \in \{165..900\}$, $t_z \in \{30..200\}$, $\lambda=1.0, \kappa=0.6, T_c=2.2, L_{\max}=300$), the combined mode exceeds the sum of individual effects by up to **`+0.235 K` on $T_{\mathrm{peak}}$** and **`+0.338 K` on $\mathrm{ZEC}_{100}$**. At $E_{\mathrm{cum}}=660, t_z=60$: `mode 0` gives $T_{\mathrm{end}}=2.379\,\mathrm{K}, \mathrm{ZEC}_{100}=-0.319\,\mathrm{K}$; buggy `mode 1` returns to $2.379\,\mathrm{K}$ despite losing $265\,\mathrm{GtC}$; repaired `mode 1` stays at $2.794\,\mathrm{K}$ ($+0.415\,\mathrm{K}$ permanent); repaired `mode 3` hits $T_{\mathrm{peak}}=3.228\,\mathrm{K}$ (super-additive $+0.077\,\mathrm{K}$), $\mathrm{ZEC}_{100}=-0.097\,\mathrm{K}$ (super-additive $+0.112\,\mathrm{K}$), $T_{\mathrm{end}}=2.804\,\mathrm{K}$.

### 4.3 Model B: Joos (2013) Validation, ZEC Sign Reversal, and $N=1024$ Ensemble
- **Pulse IRF (100 GtC, uncoupled, $t = 1000\,\mathrm{yr}$):** $\mathrm{AF}=0.2537$, $\mathrm{SF}=0.5872$, $\mathrm{LF}=0.1591$ (Joos et al. 2013: $0.25 \pm 0.09$, $0.59 \pm 0.12$, $0.16 \pm 0.14$).
- **ZEC vs warming level ($t_z = 100\,\mathrm{yr}$, $\lambda=1.24, \gamma=0.73, \varepsilon=1.25, T_c=2.0\,\mathrm{K}, L_{\max}=200\,\mathrm{GtC}, \eta_C=0.5$):**

| $E_{\mathrm{cum}}$ (GtC) | $T(t_z)$ `m0`/`m3` (K) | $\mathrm{ZEC}_{50}$ `m0`/`m3` (K) | $\mathrm{ZEC}_{150}$ `m0`/`m3` (K) | $R_{\mathrm{m3}}$ (GtC) | $\mathrm{AF}_{\mathrm{m0}}$ |
|---:|---|---|---|---:|---:|
| 500 | 1.057 / 1.059 | -0.088 / -0.089 | -0.117 / -0.117 | 0.7 | 0.307 |
| 1000 | 1.941 / 2.203 | -0.109 / +0.054 | -0.143 / **+0.068** | 167.2 | 0.329 |
| 1500 | 2.682 / 3.140 | -0.092 / +0.053 | -0.109 / +0.122 | 199.9 | 0.351 |
| 2500 | 3.857 / 4.301 | -0.012 / +0.142 | **+0.048** / +0.329 | 200.0 | 0.392 |
| 3500 | 4.755 / 5.157 | +0.078 / +0.227 | +0.239 / **+0.532** | 200.0 | 0.431 |

Even without tipping (`m0`), Revelle–Suess buffering and land saturation shift $\mathrm{ZEC}_{150}$ from $-0.143\,\mathrm{K}$ to $+0.239\,\mathrm{K}$; adding a single $200\,\mathrm{GtC}$ permafrost-scale stock (`m3`) lowers the $\mathrm{ZEC}_{150}=0$ crossing to $\sim 2.0\,\mathrm{K}$ and raises $\mathrm{ZEC}_{150}$ to $+0.532\,\mathrm{K}$ at $3500\,\mathrm{GtC}$ — qualitatively mirroring MacDougall et al. (2020) ZECMIP ($\mathrm{ZEC}_{50} = -0.07 \pm 0.19\,\mathrm{K}$) below $2\,^\circ\mathrm{C}$ and Gibbs et al. (2026) UKESM1.2 ($+0.4$ to $+0.6\,^\circ\mathrm{C}$ above $2\,^\circ\mathrm{C}$).
- **Ensemble ($N=1024$, $t_z=80\,\mathrm{yr}$, $\mathrm{ECS}\in[2.0, 4.5]\,\mathrm{K}$, $\gamma\in[0.5, 1.0]$, $\varepsilon\in[1.0, 1.6]$, $T_c\in[1.5, 4.0]\,\mathrm{K}$, $L_{\max}\in[100, 400]\,\mathrm{GtC}$, $\eta_C\in[0.2, 0.7]$, $\eta_H\in[0.0, 0.4]$):** median $\mathrm{ZEC}_{150}$ (`m3`) rises from $-0.130\,\mathrm{K}$ (`q05–q95`: $[-0.250, +0.019]$) at $500\,\mathrm{GtC}$ ($3.4\%$ tipped) to $-0.030\,\mathrm{K}$ ($[-0.361, +0.671]$) at $1500\,\mathrm{GtC}$ ($69.6\%$ tipped) to **`+0.211 K` ($[-0.261, +0.950]$)** at $2500\,\mathrm{GtC}$ ($94.5\%$ tipped).

---

## 5. Forensic Audit of Archived `PC-1252` (`solve.cpp` + 4 Shards, `4,096` Replicas)

Source provenance (`data/archive_audit.json`): `solve.cpp` (`6,373 B`, SHA-256 `1f11d2209e99e9c015407e8d56ea84a0d8c587a582d12235e26563a666be0be0`), `problem.json` (`0d68f61375f28f07acc052b2b04c8d3b7abcd6ab905cf1bdab0e1bc88ef35017`), shards `results_0..3.json` (`1,024` replicas each, reproduced at replica 0 to `5.01e-7 – 5.17e-7`).

Seven concrete defects identified:
1. **Self-refilling land-pool cancellation (`mode & 1`):** `soil = 0.024*(0.7*atm - land - 13*T) - die` omits `-released`, so the land pool re-absorbs 100% of released carbon on timescale $41.7\,\mathrm{yr}$. Across all `4,096` archived replicas, `max |T_end(m1) - T_end(m0)| ≤ 0.00729 K` (95th pct `≤ 0.00116 K`) despite `dT_peak_max = +0.427 K` and `dC_peak_max = +54.8 ppm`.
2. **Zero-equilibrium ocean weakening (`mode & 2`):** multiplying `ocean` by $(1 - 0.7 f(T)) \ge 0.3$ never alters steady-state capacity, only slowing relaxation from $83$ to $278\,\mathrm{yr}$.
3. **Phantom `+0.55 GtC` left-Riemann emission bias:** `em += dt * e(t)` with $e(0) = 11\,\mathrm{GtC\,yr^{-1}}, dt = 0.1$ injects exactly $\tfrac{1}{2} \cdot 0.1 \cdot 11 = 0.55\,\mathrm{GtC}$ above $E_{\mathrm{cum}} = 5.5 t_z$ in every single replica (for `E=320, yzero=20` with $e(0)=32$, error is `1.60 GtC`).
4. **Forward-Euler $O(dt)$ truncation:** `sample16` `max |T_end(Euler) - T_end(RK4)|` up to `0.00141 K` (`C_end` up to `0.082 ppm`); on the sharper `E=320, yzero=20` test, Euler error is `4.45e-3 K` at `dt=0.1` vs segment-split RK4 error `1.15e-9 K` (`1.21e-11 K` at `dt=0.0125`, mass error `≤ 6.3e-12 GtC`, emissions error `≤ 2.8e-13 GtC`).
5. **Non-equilibration at `t=800 yr`:** `mode 2` ocean residual reaches `33.97 GtC` (`shard 3`), leaving up to `0.218 K` of transient lag masquerading as `T_end`.
6. **Sub-threshold parameter sampling:** $99.51\%$, $97.95\%$, $95.80\%$, and $90.04\%$ of archived replicas in shards 0–3 never cross $T_c$ in `mode 0`.
7. **Unphysical linear buffering & decoupled heat uptake:** constant $\alpha_S = 0.41$ and $\beta_L = 0.7$ ignore Revelle–Suess saturation and $\mathrm{CO}_2$-fertilization saturation, and $\kappa$ ignores circulation-linked heat-uptake changes and efficacy $\varepsilon$.

---

## 6. Verified References

Every DOI below was verified directly via Crossref API in this session:

1. MacDougall, A. H. et al. (2020). Is there warming in the pipeline? A multi-model analysis of the Zero Emissions Commitment from CO₂. *Biogeosciences* 17, 2987–3016. `https://doi.org/10.5194/bg-17-2987-2020`
2. Joos, F. et al. (2013). Carbon dioxide and climate impulse response functions for the computation of greenhouse gas metrics: a multi-model analysis. *Atmos. Chem. Phys.* 13, 2793–2825. `https://doi.org/10.5194/acp-13-2793-2013`
3. Armstrong McKay, D. I. et al. (2022). Exceeding 1.5°C global warming could trigger multiple climate tipping points. *Science* 377, eabn7950. `https://doi.org/10.1126/science.abn7950`
4. Matthews, H. D. et al. (2008). Stabilizing climate requires near-zero emissions. *Geophys. Res. Lett.* 35, 2007GL032388. `https://doi.org/10.1029/2007GL032388`
5. Geoffroy, O. et al. (2013). Transient climate response in a two-layer energy-balance model. Part I & Part II. *J. Climate* 26, 1841–1857 & 1859–1876. `https://doi.org/10.1175/JCLI-D-12-00195.1` · `https://doi.org/10.1175/JCLI-D-12-00196.1`
6. Palazzo Corner, S. et al. (2023). The Zero Emissions Commitment and climate stabilization. *Frontiers in Science* 1, 1170744. `https://doi.org/10.3389/fsci.2023.1170744`
7. Sherwood, S. C. et al. (2024). Opinion: Can uncertainty in climate sensitivity be narrowed further? *Atmos. Chem. Phys.* 24, 2679–2686. `https://doi.org/10.5194/acp-24-2679-2024`
8. Kaufhold, C. et al. (2025). Interplay between climate and carbon cycle feedbacks could substantially enhance future warming. *Environ. Res. Lett.* 20, 044027. `https://doi.org/10.1088/1748-9326/adb6be`
9. Munday, G. et al. (2025). Risks of unavoidable impacts on forests at 1.5 °C with and without overshoot. *Nat. Clim. Change* 15, 650–655. `https://doi.org/10.1038/s41558-025-02327-9`
10. Jones, C. et al. (2026). The TIPMIP Earth system model experiment protocol: phase 1. *Geosci. Model Dev.* 19, 6941–6966. `https://doi.org/10.5194/gmd-19-6941-2026`
11. Gibbs, L. et al. (2026). Zero emissions commitment depends on warming level. *Nat. Clim. Change* 16, 1419–1424. `https://doi.org/10.1038/s41558-026-02776-w`
12. Ritchie, P. D. L. et al. (2026). The implications of overshooting 1.5 °C on Earth system tipping elements—a review. *Environ. Res. Lett.* 21, 043001. `https://doi.org/10.1088/1748-9326/ae3cad`
