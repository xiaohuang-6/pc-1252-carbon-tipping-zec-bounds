# PC-1252: Equilibrium Cusp–Fold Manifold, Linear Stability Windows, Ratchet Hysteresis, Certified Rate-Induced Tipping, and Nonlinear ZEC Sign Reversal

## 0. Scope, Attribution, and Honest Limitations

This is a **partial result** toward **PC-1252** (`PC-001252`: *Carbon-cycle tipping and warming as CO₂ emissions decline*). It addresses the open question of how vegetation/permafrost carbon release and abrupt ocean-circulation weakening alter atmospheric CO₂ and post-zero surface-temperature trajectories along pathways with weaker mitigation, within **two explicitly specified mass-conserving coupled carbon–climate box ODEs**:

- **Model A (repaired `PC-1252` `climate()` ODE):** preserves exact structure and parameter box of the archived prototype ($\lambda \in [0.8, 2.0]\,\mathrm{W\,m^{-2}\,K^{-1}}$, $\kappa \in [0.4, 1.3]\,\mathrm{W\,m^{-2}\,K^{-1}}$, $T_c \in [1.8, 4.6]\,\mathrm{K}$, $L_{\max} \in [70, 420]\,\mathrm{GtC}$, $\tau_{\mathrm{tip}}=20\,\mathrm{yr}$, $\eta_C=0.7$, $t_z \in \{30,60,90,120\}\,\mathrm{yr}$ extended to $10\text{–}800\,\mathrm{yr}$), while fixing the self-refilling land-pool cancellation defect, the $+0.55\,\mathrm{GtC}$ discrete quadrature bias, and forward-Euler truncation error.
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
- **Model B:** $F_{\mathrm{oc}} = k_{\mathrm{oc},B}(S_{\mathrm{eq}}(A, T) - S)$ with $S_{\mathrm{eq}} = S_{\mathrm{cap}}[(1 + A/A_0)^{1/R_0} e^{-\alpha_{ST} T / R_0} - 1]$, $k_{\mathrm{oc},B} = 0.012/2.358490566\,\mathrm{yr}^{-1}$; $F_{\mathrm{la}} = 0.025(L_{\mathrm{fert}} \ln(1 + A/A_0) - \beta_{LT} T - R - L)$; $C_u = 7.3$, $C_d = 106$, $\varepsilon = 1.25$, $M_0 = 0$, initial state $(0,0,0,0,0,0)$.

---

## 2. Equilibrium Parametrization, Linear Stability Analysis, and Fold-Width CDR Debt

### 2.1 Exact 1D Equilibrium Map $M = \Phi(T)$ (Multiplicity Only)
At any post-zero equilibrium ($e = 0$, $\dot T = \dot D = \dot S = \dot L = \dot R = 0$), radiative balance gives $1 + A_{\mathrm{eq}}(T)/A_0 = e^{\lambda T / F_0}$ and $D_{\mathrm{eq}} = T$. Substituting $S_{\mathrm{eq}}(A_{\mathrm{eq}}, T)$ and $L_{\mathrm{eq}}(A_{\mathrm{eq}}, T, R)$ into $M = A + S + L$ yields the exact closed-form equilibrium curve $M = \Phi(T)$:

- **Model A** ($\chi = 1 + 1/0.41 + 0.7$, $\beta_C = 12/0.41 + 13$):
  $$\Phi_A(T) = \chi A_0\bigl(e^{\lambda T / F_0} - 1\bigr) - \beta_C T - L_{\max} f(T).$$
- **Model B:**
  $$\Phi_B(T) = A_0(x - 1) + S_{\mathrm{cap}}\bigl(x^{1/R_0} e^{-\alpha_{ST}T/R_0} - 1\bigr) + L_{\mathrm{fert}}\ln x - \beta_{LT} T - L_{\max} f(T), \qquad x = e^{\lambda T / F_0}.$$

All kinetic parameters — $\kappa$ (or $\gamma$), $\varepsilon$, $\eta_C$, $\eta_H$, $\tau_{\mathrm{tip}}$, $C_u$, $C_d$, $k_{\mathrm{oc}}$, and $k_{\mathrm{la}}$ — cancel identically from $\Phi(T)$ (for $\eta_C, \eta_H < 1$). Consequently, **$\Phi'(T) = 0$ certifies only the threshold for *multiple equilibria* (equilibrium folds $M_-, M_+$ and equilibrium cusp $\lambda_{\mathrm{cusp,eq}}$), not that the two outer equilibria are linearly stable.** Linear stability depends crucially on $\kappa$, $\eta_C$, and $\tau_{\mathrm{tip}}$, and is analyzed separately in Section 2.3.

### 2.2 Equilibrium-Cusp Thresholds for Multiple Equilibria (`verify.py`, 60-Digit Intervals)
Using pure-stdlib 60-digit `Decimal` outward-rounded intervals (`ROUND_FLOOR` / `ROUND_CEILING`, exact Taylor series for $\exp$ and $\ln$ with rigorous geometric tails, covering $[T_c - 0.4, T_c + 0.4]$ with 200 closed subintervals), the table below reports **multiple-equilibrium cusp thresholds** $\lambda_{\mathrm{cusp,eq}}$ (independent of $\kappa, \eta_C, \eta_H, \tau_{\mathrm{tip}}$) together with the specific $(\kappa/\gamma, \varepsilon, \eta_C)$ combinations where **60-digit Routh–Hurwitz certifies both outer equilibria strictly stable near the folds** (tested at $\lambda_{\mathrm{test}} = \lambda_{\mathrm{cusp,eq,lo}} - 0.005$ with $\tau_{\mathrm{tip}}=20\,\mathrm{yr}, \eta_H=0$):

| Model | $L_{\max}$ (GtC) | $T_c$ (K) | Equilibrium cusp $\lambda_{\mathrm{cusp,eq}}$ ($\mathrm{W\,m^{-2}\,K^{-1}}$) | Implied $\mathrm{ECS}_{\mathrm{crit,eq}} = F_0 \ln 2 / \lambda_{\mathrm{cusp,eq}}$ (K) | Certified bistable (active `5×5` Hurwitz on both outer branches)? |
|---|---:|---:|---|---|---|
| A | 300 | 1.8 | $(0.813, 0.818)$ | $(4.53, 4.56)$ | **Yes** at $\kappa \in \{0.73, 1.3\}, \eta_C=0$; **No** at $\kappa=0.4, \eta_C \in \{0, 0.7\}$ or $\eta_C=0.7$ ($\kappa \le 1.3$) |
| A | 420 | 1.8 | $(1.032, 1.038)$ | $(3.57, 3.59)$ | **Yes** at $\kappa=1.3, \eta_C=0$; **No** at $\kappa \in \{0.4, 0.73\}$ or $\eta_C=0.7$ ($\kappa \le 1.3$) |
| A | 420 | 2.5 | $(0.941, 0.946)$ | $(3.92, 3.94)$ | **Yes** at $\kappa=1.3, \eta_C=0$; **No** at $\kappa \in \{0.4, 0.73\}$ or $\eta_C=0.7$ ($\kappa \le 1.3$) |
| A | 420 | 2.8 | $(0.908, 0.913)$ | $(4.06, 4.08)$ | **Yes** at $\kappa=1.3, \eta_C=0$; **No** at $\kappa \in \{0.4, 0.73\}$ or $\eta_C=0.7$ ($\kappa \le 1.3$) |
| A | 420 | 3.0 | $(0.887, 0.892)$ | $(4.16, 4.18)$ | **Yes** at $\kappa=1.3, \eta_C=0$; **No** at $\kappa \in \{0.4, 0.73\}$ or $\eta_C=0.7$ ($\kappa \le 1.3$) |
| B | 200 | 2.0 | $(0.751, 0.756)$ | $(4.91, 4.94)$ | **Yes** at $\gamma=0.73, \varepsilon=1.25, \eta_C \in \{0, 0.5\}$ |
| B | 350 | 2.0 | $(1.149, 1.155)$ | $(3.21, 3.23)$ | **Yes** at $\gamma=0.73, \varepsilon=1.25, \eta_C \in \{0, 0.5\}$ |
| B | 420 | 2.0 | $(1.320, 1.326)$ | $(2.80, 2.81)$ | **Yes** at $\gamma=0.73, \varepsilon=1.25, \eta_C=0$; **No** at $\eta_C=0.5$ (`overlap = -1.14 GtC`) |
| B | 350 | 2.5 | $(1.110, 1.116)$ | $(3.32, 3.34)$ | **Yes** at $\gamma=0.73, \varepsilon=1.25, \eta_C \in \{0, 0.5\}$ |

*(Model A uses $C_u=8, C_d=110, \varepsilon=1, \tau_{\mathrm{tip}}=20\,\mathrm{yr}, \eta_H=0$; Model B uses $C_u=7.3, C_d=106, \gamma=0.73, \varepsilon=1.25, \tau_{\mathrm{tip}}=20\,\mathrm{yr}, \eta_H=0$.)*

Thus **multiple equilibria** lie strictly inside `PC-1252`'s parameter box ($\lambda \in [0.8, 2.0]$, $L_{\max} \in [70, 420]$, $T_c \in [1.8, 4.6]$), and **certified bistability** holds throughout that box at sufficiently strong deep-ocean heat uptake and weak/absent ocean carbon-sink slowing — notably across all 4 Model B rows at $\eta_C=0$ and 3/4 Model B rows at $\eta_C=0.5$ (including $L_{\max}=350, T_c=2.0$, $\lambda_{\mathrm{cusp,eq}} \in (1.149, 1.155)$, $\mathrm{ECS}_{\mathrm{crit,eq}} \approx 3.22\,\mathrm{K}$).

### 2.3 Linear Stability Analysis (`5×5` Active-Release & `4×4` Frozen-$R$ Jacobians)
Eliminating $L = M - A - S$ yields the reduced 5-state ODE $(T, D, A, S, R)$ at fixed post-zero carbon budget $M$. Because the irreversible ratchet $\dot R = \max(0, L_{\max} f(T) - R)/\tau_{\mathrm{tip}}$ is piecewise-smooth with equilibria lying on the switching surface $R^* = L_{\max} f(T^*)$, there are two relevant linearizations (both verified against central finite differences to $< 8\times 10^{-8}$):

1. **Active-release `5×5` Jacobian** ($g_R = 1$, exact smooth linearization for the reversible system $\dot R = (L_{\max} f(T) - R)/\tau_{\mathrm{tip}}$ and for active perturbations $L_{\max} f(T) > R$):
   At equilibrium, $F_{\mathrm{oc}} = 0$ cancels the $\eta_C f'(T)$ derivative from $\partial_T \dot S$, leaving $k_{\mathrm{oc}}^* = k_{\mathrm{oc},0}(1 - \eta_C f(T^*))$ (slower relaxation near $T_c$!) coupled to the fast positive land-release term $L_{\max} f'(T^*)/\tau_{\mathrm{tip}}$. Applying the **60-digit outward-rounded Routh–Hurwitz criterion** ($\Delta_1, \dots, \Delta_5 > 0$, $a_1, \dots, a_5 > 0$ for $\det(\mu I - J) = \mu^5 + \sum_{k=1}^5 a_k \mu^{5-k}$) certifies both stability ($\mathrm{Re}(\mu_i) < 0$ for all $i$) and Hopf/instability crossings ($\Delta_4$ changing sign with exact RHP root count from the Routh sequence).
2. **Frozen-$R$ `4×4` Jacobian** ($g_R = 0$, $\dot R = 0$, valid on the half-space $L_{\max} f(T) < R$): removes $L_{\max} f'(T^*)/\tau_{\mathrm{tip}}$ entirely. In Model A ($\lambda=0.8, L_{\max}=420, T_c=2.8, \kappa=0.4, \eta_C=0.7$), this `4×4` Jacobian remains strictly Hurwitz ($\max \mathrm{Re}(\mu) = -2.329\times 10^{-3}\,\mathrm{yr}^{-1}$) across the entire budget range examined ($E \in [320, 346.4]\,\mathrm{GtC}$).

**Model A ($L_{\max}=420\,\mathrm{GtC}, T_c=2.8\,\mathrm{K}, \kappa=0.4, \eta_C=0.7, \tau_{\mathrm{tip}}=20\,\mathrm{yr}, \eta_H=0$) vs. $\lambda$ (`data/stability_and_delay.json`):**

| $\lambda$ ($\mathrm{W\,m^{-2}\,K^{-1}}$) | Fold $E_-$ (GtC) | Fold $E_+$ (GtC) | Lower Hopf $E_{H,\mathrm{lo}}$ ($T_{H,\mathrm{lo}}$) | Upper Hopf $E_{H,\mathrm{up}}$ ($T_{H,\mathrm{up}}$) | Overlap $E_{H,\mathrm{lo}} - E_{H,\mathrm{up}}$ (GtC) | Both outer eq. stable? |
|---:|---:|---:|---|---|---:|---|
| 0.80 | 323.907 | 346.367 | 340.781 (`2.5474 K`, $P=391.8\,\mathrm{yr}$) | 333.106 (`3.0538 K`) | **+7.676** | Yes (subset only) |
| 0.82 | 365.933 | 382.653 | 376.081 (`2.5539 K`) | 376.355 (`3.0468 K`) | -0.274 | **No** |
| 0.84 | 408.078 | 419.616 | 411.912 (`2.5604 K`) | 419.873 (`3.0397 K`) | -7.961 | **No** |
| 0.86 | 450.300 | 457.307 | 448.288 (`2.5671 K`) | 463.655 (`3.0325 K`) | -15.367 | **No** |
| 0.88 | 492.528 | 495.804 | 485.223 (`2.5738 K`) | 507.694 (`3.0253 K`) | -22.470 | **No** |
| 0.90 | 534.622 | 535.256 | 522.735 (`2.5807 K`) | 551.981 (`3.0179 K`) | -29.246 | **No** |

- Overlapping active-release bistability vanishes at **$\lambda \approx 0.8193\,\mathrm{W\,m^{-2}\,K^{-1}}$** ($\mathrm{ECS} \approx 4.53\,\mathrm{K}$), well below the equilibrium cusp $\lambda_{\mathrm{cusp,eq}} \in (0.908, 0.913)$. At $\lambda=0.80, \kappa=0.4, \eta_C=0.7$, the lower Hopf eigenvalues at $T_{H,\mathrm{lo}} = 2.547383\,\mathrm{K}$ are $\pm 0.016036 i, -0.238934, -0.018743, -0.001547\,\mathrm{yr}^{-1}$; moving toward $E_+$, this pair splits into positive real eigenvalues ($+0.0162\,\mathrm{yr}^{-1}$ just below $E_+$).
- At **$\lambda=0.80, L_{\max}=420, T_c=2.8, E_{\mathrm{cum}}=320\,\mathrm{GtC}, \kappa=0.4, \eta_C=0.7$** (the certified RIT case in Section 3.1), the unique equilibrium $T^* = 2.439011\,\mathrm{K}$ is strictly Hurwitz in **both** the `5×5` active-release Jacobian ($\max\mathrm{Re}(\mu) = -1.955\times 10^{-3}\,\mathrm{yr}^{-1}$) and the `4×4` frozen-$R$ Jacobian ($\max\mathrm{Re}(\mu) = -2.329\times 10^{-3}\,\mathrm{yr}^{-1}$).

**Model A ($\lambda=0.80, L_{\max}=420\,\mathrm{GtC}, T_c=2.8\,\mathrm{K}, \tau_{\mathrm{tip}}=20\,\mathrm{yr}, \eta_H=0$) vs. $\kappa$ and $\eta_C$:**

| $\kappa$ | $\eta_C$ | Lower branch stable up to $E_+$? | Upper branch stable down to $E_-$? | $E_{H,\mathrm{lo}}$ (GtC) | $E_{H,\mathrm{up}}$ (GtC) | Overlap (GtC) |
|---:|---:|---|---|---:|---:|---:|
| 0.40 | 0.0 | No | No | 341.556 | 329.087 | 12.469 |
| 0.40 | 0.7 | No | No | 340.781 | 333.106 | 7.676 |
| 0.60 | 0.0 | No | No | 345.775 | 324.577 | 21.199 |
| 0.60 | 0.7 | No | No | 345.304 | 327.524 | 17.780 |
| 0.70 | 0.0 | **Yes** | **Yes** | 346.367 | 323.907 | **22.460** |
| 0.70 | 0.7 | No | No | 346.317 | 326.610 | 19.706 |
| 0.73 | 0.0 | **Yes** | **Yes** | 346.367 | 323.907 | **22.460** |
| 0.73 | 0.7 | **Yes** | No | 346.367 | 326.506 | 19.861 |
| 1.30 | 0.0 | **Yes** | **Yes** | 346.367 | 323.907 | **22.460** |
| 1.30 | 0.7 | **Yes** | No | 346.367 | 326.568 | 19.800 |

Exact thresholds at $\lambda=0.80, L_{\max}=420, T_c=2.8$: for $\eta_C=0.7$, the lower branch stays linearly stable up to $E_+$ for **$\kappa \ge 0.71933$**; for $\eta_C=0.0$, *both* outer branches stay linearly stable across the entire fold interval for **$\kappa \ge 0.69126$**.

### 2.4 Irreversible Ratchet CDR Debt vs. Distance Between Equilibrium Folds
At Model A ($\lambda = 0.8$, $L_{\max} = 420\,\mathrm{GtC}$, $T_c = 2.8\,\mathrm{K}$, $M_0 = 615\,\mathrm{GtC}$; folds independent of $\kappa, \eta_C, \eta_H, \tau_{\mathrm{tip}}$), 60-digit interval root-bracketing of $\Phi_A'(T) = 0$ certifies:
- Upper equilibrium fold: $E_+ = M_+ - M_0 \in (346.367, 346.368)\,\mathrm{GtC}$ ($T_{\mathrm{hi,fold}} \approx 2.6387\,\mathrm{K}$).
- Lower equilibrium fold: $E_- = M_- - M_0 \in (323.907, 323.908)\,\mathrm{GtC}$ ($T_{\mathrm{lo,fold}} \approx 2.9420\,\mathrm{K}$).
- **Distance between equilibrium folds:** $\Delta M_{\mathrm{fold}} = M_+ - M_- \approx 22.460\,\mathrm{GtC}$.
- At $M_+$, the upper equilibrium satisfies $T_{\mathrm{up}}(M_+) \approx 3.116\,\mathrm{K}$, locking in $R_{\mathrm{peak}} = L_{\max} f(T_{\mathrm{up}}) \approx 365.18\,\mathrm{GtC}$. Returning to $T_{\mathrm{back}} = T_{\mathrm{lo}}(M_-) \approx 2.455\,\mathrm{K}$ under the **irreversible ratchet** ($R = R_{\mathrm{peak}}$ fixed) requires $M \le M_{\mathrm{back,rat}} = \chi A_0 (e^{\lambda T_{\mathrm{back}}/F_0} - 1) - \beta_C T_{\mathrm{back}} - R_{\mathrm{peak}} \approx 620.76\,\mathrm{GtC}$, a total CDR debt of **`340.60 GtC` (`15.16×` the distance between equilibrium folds)**.
- **Important distinction:** $\Delta M_{\mathrm{fold}} = 22.460\,\mathrm{GtC}$ equals the full two-branch linear-stability hysteresis width when both outer branches stay stable up to the folds (e.g., $\eta_C = 0, \kappa \ge 0.69126$ in Model A). At $\kappa = 0.4, \eta_C = 0.7$, the reversible switching points do *not* coincide with $(E_-, E_+)$: the active-release stable-branch overlap shrinks to $7.676\,\mathrm{GtC}$ (and in a `400-yr` ramp at $\eta_C=0.7, \kappa=0.4$, reversible forward tipping already occurs between $342$ and $344\,\mathrm{GtC}$; Section 3.2).

For **Model B** at $\lambda = 1.0, \gamma = 0.73, \varepsilon = 1.25, L_{\max} = 350\,\mathrm{GtC}, T_c = 2.5\,\mathrm{K}, \tau_{\mathrm{tip}} = 20\,\mathrm{yr}, \eta_H = 0$, the certified equilibrium fold interval is $(E_-, E_+) = (852.850, 864.724)\,\mathrm{GtC}$ (width $11.873\,\mathrm{GtC}$), and **60-digit Routh–Hurwitz certifies both outer equilibria strictly stable up to both folds for both $\eta_C = 0$ and $\eta_C = 0.5$** (`max Re(μ) ≤ -3.15e-6` and `-4.52e-6`). Notably, starting from preindustrial equilibrium at $\gamma = 0.73, \varepsilon = 1.25$, ocean heat-uptake efficacy $\varepsilon > 1$ damps the fast transient enough to suppress overshoot below $E_+$ (`|dT_jump| ≤ 0.006 K`).

---

## 3. Certified Rate-Induced Tipping, Hopf+Ratchet Delayed Tipping, and Saddle-Node Ghost Scaling

Because $\dot R \ge 0$ identically, $R(t)$ is monotonically non-decreasing: any transient overshoot above the eventual lower-branch equilibrium temperature permanently ratchets $R$ upward and shifts the post-zero equilibrium $T_{\infty}(t_z)$.

### 3.1 Rigorous Computer-Assisted Proof (`src/prove_ri.cpp`)
`src/prove_ri.cpp` implements an order-6 forward-mode Taylor automatic-differentiation (AD) Lohner–QR interval-arithmetic integrator (`-O2 -frounding-math -fno-fast-math -ffp-contract=off`, IEEE-754 `FE_UPWARD` with exact `RNDD(x) = -RNDU(-x)` duality, conservative `EPS_LIBM = 1e-13` outward inflation on `exp`/`log` — $>400\times$ glibc's `< 1 ulp` bound, interval time `t_step = [t, t+h]` in the Taylor remainder, Banach–Picard `PhiB0` variational remainder, and exact binary64 dyadic time grids) on the mass-conserving 5-state ODE $(T, D, A, S, R)$ with $L = M(t) - A - S$. Unlike finite-time enclosures alone, both asymptotic limits $t \to \infty$ are proved rigorously:

- **Fast paths (rigorous switch crossing + `4×4` frozen-$R$ Lyapunov ellipsoid):** recursive dyadic bisection and a Banach–Picard fixed-point step ($g_R \in [0, 1]$) enclose the crossing of $L_{\max} f(T) = R$, followed by decoupled frozen-$R$ order-6 Lohner–QR to $t_1 = 1500\,\mathrm{yr}$. At $t_1$, the entire state box lies inside a `4×4` positively invariant Lyapunov ellipsoid $E_4(x_{\mathrm{eq}}(R), r_{\mathrm{cap}})$ (certified for every $R \in R_{\mathrm{iv}}$ by 8-vertex interval Sylvester positivity of $-(J_{\mathrm{frz}}^T P_4 + P_4 J_{\mathrm{frz}})$), and **every** point of $\bigcup_{R \in R_{\mathrm{iv}}} E_4(x_{\mathrm{eq}}(R), r_{\mathrm{cap}})$ satisfies $L_{\max} f(T) - R < 0$ strictly (`max_gap ≤ -12.01 GtC` and `-35.80 GtC`). Hence $R(t) \equiv R(t_1) \in R_{\mathrm{iv}}$ for all $t \ge t_1$ and $x(t) \to x_{\mathrm{eq}}(R(t_1))$ exponentially, giving exact $T_\infty = T_{\mathrm{eq}}(R(t_1))$.
- **Slow paths (strictly active `5D` positively invariant cone $\mathcal{K}(\alpha, \rho)$):** integrated with `saw_switch = false` (strictly active $L_{\max} f(T) - R > 0$ on every a priori box) up to $t_s$, the Lohner state $(c + Q z)$ is mapped via rigorous Neumann-inverted modal coordinates $z = V^{-1}(u - u^*)$ around the interval-enclosed unique equilibrium $u^*$. The code verifies inside $\mathcal{K}(\alpha, \rho) = \{-\rho \le z_1 < 0,\; \|z_\perp\|_{P_\perp} \le \alpha |z_1|\}$ (all 16 affine vertices of $(k_{\mathrm{oc}}, \alpha_{\mathrm{rad}}, s_f, \text{extra\_oc})$ over the enclosing box $B_{\mathcal{K}}$): (i) strict entry inside $\mathcal{K}$, (ii) `g_margin > 0` (so $L_{\max} f(T) - R > 0$ strictly on all of $\mathcal{K}$ — the frozen branch is **never** entered for any $t \ge t_s$), (iii) `mu_eff > 0` ($\dot z_1 \ge \mu_{\mathrm{eff}} |z_1| > 0$, cap inward and exponential decay $|z_1(t)| \to 0$), and (iv) cone-wall inwardness (`q_wall_min_pivot > 0` and `wall_margin > 0`). Hence $u(t) \to u^*$ exponentially as $t \to \infty$, giving exact $T_\infty = T^*$ and $R_\infty = R^*$.

| Case (Model A, `mode=3`, $\tau_{\mathrm{tip}}=20$, $\eta_C=0.7$, $\eta_H=0$) | Fast path (`t → ∞` frozen `4×4` ellipsoid) | Slow path (`t → ∞` active `5D` cone) | Certified permanent gap ($t \to \infty$) |
|---|---|---|---|
| **Below lower fold** ($E_{\mathrm{cum}}=320 < E_-=323.91\,\mathrm{GtC}$; $\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420$; unique eq. Hurwitz in `5×5` & `4×4`) | Switch $t\in[135.6875, 135.6895]\,\mathrm{yr}$; $t_1=1500$: $R\in[410.07668764, 410.07668770]\,\mathrm{GtC}$, $\max\mathrm{rad}\,T=3.66\times 10^{-7}\,\mathrm{K}$, $r_{\mathrm{in}}=20.665<r_{\mathrm{cap}}=25.831$, $T_{\max,\mathrm{ell}}=3.2831\,\mathrm{K}$, $\max\text{gap}=-12.01\,\mathrm{GtC}<0$, $q_{\min}=0.9578>0 \Rightarrow T_\infty\in[3.1500691905, 3.1500691906]\,\mathrm{K}$ | `saw_switch=false` on $[0, 5600]$; $\max\mathrm{rad}\,T=3.14\times 10^{-9}\,\mathrm{K}$; $\mathcal{K}(0.015, 0.004)$: $z_1\in[-0.002982, -0.002981]$, ratio `0.00255 < 0.015`, `g_margin=+0.01317`, `mu_eff=+0.001955`, `wall_margin=+0.003051`, `q_wall=0.6747` $\Rightarrow T^*\in[2.4390113889, 2.4390113891]\,\mathrm{K},\, R^*\in[43.19776694, 43.19776698]\,\mathrm{GtC}$ | **$\Delta T_\infty \ge 0.711058\,\mathrm{K}$**, **$R_\infty$ ratio $\ge 9.4930\times$** |
| **Monotone non-bistable** ($E_{\mathrm{cum}}=780\,\mathrm{GtC}$; $\lambda=1.0, \kappa=0.73, T_c=2.8, L_{\max}=300$) | Switch $t\in[85.1973, 85.1992]\,\mathrm{yr}$; $t_1=1500$: $R\in[218.05931377, 218.05931429]\,\mathrm{GtC}$, $\max\mathrm{rad}\,T=1.16\times 10^{-6}\,\mathrm{K}$, $r_{\mathrm{in}}=2.153<r_{\mathrm{cap}}=2.691$, $T_{\max,\mathrm{ell}}=2.8728\,\mathrm{K}$, $\max\text{gap}=-35.80\,\mathrm{GtC}<0$, $q_{\min}=0.9906>0 \Rightarrow T_\infty\in[2.8567129544, 2.8567129552]\,\mathrm{K}$ | `saw_switch=false` on $[0, 3300]$; $\max\mathrm{rad}\,T=4.93\times 10^{-9}\,\mathrm{K}$; $\mathcal{K}(0.015, 0.005)$: $z_1\in[-0.003135, -0.003133]$, ratio `0.01184 < 0.015`, `g_margin=+0.03535`, `mu_eff=+0.003688`, `wall_margin=+0.002456`, `q_wall=0.4772` $\Rightarrow T^*\in[2.7085293897, 2.7085293897]\,\mathrm{K},\, R^*\in[109.84121145, 109.84121145]\,\mathrm{GtC}$ | **$\Delta T_\infty \ge 0.148184\,\mathrm{K}$**, **$R_\infty$ ratio $\ge 1.9852\times$** |

All equilibrium intervals, `max_gap_ellipsoid < 0`, active-cone entry/invariance flags, gap lower bounds, and independent RK4 interior point checks are re-verified in pure-stdlib 60-digit `Decimal` arithmetic in `verify.py` Check `[5/8]`.

### 3.2 `t_z^*(E_cum)` Boundary, Overshoot+CDR, Corrected $\kappa=0.4$ Delay, and True $\kappa=0.73$ Saddle-Node Ghost

- **Rate-induced tipping boundary** (Model A, $\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`):
  - Minimum budget for `fast10` tipping lies between $260$ and $270\,\mathrm{GtC}$ — `54–64 GtC` (`17%–20%`) below the lower equilibrium fold $E_- = 323.91\,\mathrm{GtC}$ and `76–86 GtC` below $E_+ = 346.37\,\mathrm{GtC}$.
  - Selected critical ramp durations $t_z^*(E_{\mathrm{cum}})$: `270 GtC → 18.62 yr` (`ΔT = +0.729 K`), `280 → 27.75 yr` (`+0.746 K`, `R = 399.3 vs 21.1 GtC`), `300 → 43.74 yr` (`+0.739 K`), `320 → 59.46 yr` (`+0.713 K`), `340 → 77.24 yr` (`+0.651 K`), `346 → 164.48 yr` (`+0.589 K`).
- **Overshoot + CDR boundary** ($E_{\mathrm{net}} = 300\,\mathrm{GtC}$, $t_{\mathrm{pos}} = 60\,\mathrm{yr}$, $\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`): at $E_{\mathrm{gross}} = 320\,\mathrm{GtC}$, all $t_{\mathrm{CDR}} \in [20, 300]\,\mathrm{yr}$ avoid tipping ($R_{\mathrm{end}} = 148\text{–}198\,\mathrm{GtC}$, $T_{\mathrm{end}} = 2.61\text{–}2.71\,\mathrm{K}$); by $E_{\mathrm{gross}} = 350\,\mathrm{GtC}$, even rapid $t_{\mathrm{CDR}} = 20\,\mathrm{yr}$ tips ($R_{\mathrm{end}} = 396.3\,\mathrm{GtC}$, $T_{\mathrm{end}} = 3.088\,\mathrm{K}$).
- **Correction — $\kappa = 0.4$ delayed tipping below and at $E_+$ is *not* a saddle-node ghost (`data/stability_and_delay.json`):**
  For Model A ($\lambda=0.8, \kappa=0.4, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`, `yzero=400 yr`, `dt=0.1, tmax=40,000 yr`), we **withdraw** the earlier "saddle-ghost" label: $E_+ = 346.367425\,\mathrm{GtC}$ is **not** the forward tipping threshold at $\kappa = 0.4$. Tipping already occurs strictly below $E_+$ and crosses `R = 210 GtC` in finite time at $E_+$ itself:

| $E_{\mathrm{cum}}$ (GtC) | $\Delta E = E_{\mathrm{cum}} - E_+$ | `irr=true` tipped? | `t_half` (yr) | $T_{\mathrm{end}}$ (K) | $R_{\mathrm{end}}$ (GtC) | $L_{\max} f(T_{\mathrm{end}}) - R_{\mathrm{end}}$ (GtC) | Switch flips ($t>400$) | `irr=false` `t_half` (yr) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 342.000 | -4.367 | No | — | 2.55787 | 79.62 | +0.0000 | 30 | — (limit cycle $T\in[2.527, 2.619]$) |
| 344.000 | -2.367 | No | — | 2.57899 | 88.12 | -0.0000 | 19 | **8,332.1** (tipped) |
| 345.000 | -1.367 | No | — | 2.59333 | 94.27 | -0.0091 | 3 | 6,404.9 (tipped) |
| 345.900 | -0.467 | **No** | — | 2.64299 | 118.26 | **-0.4560** | 3 | — |
| 345.950 | -0.417 | **Yes** | 5,960.3 | 3.19126 | 406.70 | -23.3476 | 3 | — |
| 346.000 | -0.367 | **Yes** | 6,572.9 | 3.19124 | 406.64 | -23.2896 | 3 | 5,314.0 (tipped) |
| 346.167 | -0.200 | **Yes** | 4,963.8 | 3.19208 | 406.93 | -23.4183 | 1 | — |
| 346.367425 ($E_+$) | 0.000 | **Yes** | **5,161.4** | 3.19258 | 407.01 | -23.3937 | 3 | 4,989.9 (tipped) |
| 346.377425 | +0.010 | Yes | 5,205.9 | 3.19260 | 407.01 | -23.3901 | 3 | — |
| 346.417425 | +0.050 | Yes | 5,629.2 | 3.19264 | 406.99 | -23.3613 | 3 | — |
| 346.467425 | +0.100 | Yes | 4,664.8 | 3.19250 | 406.86 | -23.2639 | 1 | — |

  **Mechanism:** The lower equilibrium loses stability in the active-release `5×5` Jacobian via a Hopf bifurcation at $E_{H,\mathrm{lo}} = 340.781\,\mathrm{GtC}$ (`5.586 GtC` below $E_+$, period `391.8 yr`). In the smooth reversible system (`irr=false`), this spawns a limit cycle (`E=342`) and causes escape by `E=344`. With the irreversible ratchet (`irr=true`), downward swings enter the frozen-$R$ domain ($\dot R = 0$, where the `4×4` Jacobian is strictly Hurwitz, $\max\mathrm{Re}(\mu) = -2.33\times 10^{-3}\,\mathrm{yr}^{-1}$), pinning the trajectory at a frozen-$R$ equilibrium slightly above the active branch through `E = 345.90 GtC` (`gap = -0.456 GtC`). Between `345.90` and `345.95 GtC` the transient ramp and unstable oscillation escape past the pinning threshold, and the non-monotonic `t_half` jumps (`4,665–6,573 yr`) track whether the trajectory undergoes an extra pinning excursion (`pin_flips = 3` vs `1`).

- **Genuine saddle-node ghost scaling at $\kappa = 0.73$ (`data/stability_and_delay.json`):**
  Moving to $\kappa = 0.73$ (same $\lambda=0.8, T_c=2.8, L_{\max}=420, \eta_C=0.7$, `mode=3`, `dt=0.2, tmax=65,000 yr`), 60-digit Routh–Hurwitz confirms the lower branch stays **strictly Hurwitz all the way up to the fold $E_+ = 346.367425\,\mathrm{GtC}$** (true for all $\kappa \ge 0.71933$). Now $E_+$ *is* the forward tipping threshold and the delay exhibits exact $\Delta E^{-1/2}$ saddle-node ghost divergence matching the 5D center-manifold normal-form asymptote $c_{\mathrm{SN}} = \pi/\sqrt{ab} = 1,699.3\,\mathrm{yr\,GtC^{1/2}}$:

| $\Delta E = E_{\mathrm{cum}} - E_+$ (GtC) | `irr`, $t_z=400$ tipped? | `t_half` (yr) | Delay $t_{\mathrm{half}}-t_z$ (yr) | $(\mathrm{delay})\sqrt{\Delta E}$ ($\mathrm{yr\,GtC^{1/2}}$) | `irr`, $t_z=800$: $(\mathrm{delay})\sqrt{\Delta E}$ | `rev`, $t_z=400$: `t_half` (yr) |
|---:|---|---:|---:|---:|---:|---:|
| -0.500 to 0.000 | **No** ($R_{\mathrm{end}} \le 115.48$) | — | — | — | — (`dE=-0.01, 0`) | — (`dE=0`) |
| +0.001 | Yes | 55,323.3 | **54,923.3** | **1,736.8** | — | — |
| +0.005 | Yes | 25,627.9 | 25,227.9 | 1,783.9 | 1,761.0 | 25,627.9 |
| +0.010 | Yes | 18,593.6* | 18,193.6 | 1,819.4 | 1,787.0 | 18,593.6 |
| +0.020 | Yes | 13,619.4 | 13,219.4 | 1,869.5 | — | — |
| +0.050 | Yes | 9,199.3 | 8,799.3 | 1,967.6 | 1,895.2 | 9,199.3 |
| +0.100 | Yes | 6,958.7 | 6,558.7 | 2,074.0 | 1,971.6 | 6,958.7 |
| +0.500 | Yes | 3,877.7 | 3,477.7 | 2,459.1 | 2,230.1 | 3,877.7 |
| +1.000 | Yes | 3,084.3 | 2,684.3 | 2,684.3 | 2,360.4 | 3,084.3 |
| +4.000 | Yes | 1,985.2 | 1,585.2 | 3,170.4 | — | — |
| +32.000 | Yes | 953.5 | 553.5 | 3,130.8 | — | — |

  *(`dt=0.1` check at `dE=+0.01`: `t_half = 18,593.591 yr`, matching `dt=0.2` to `0.000 yr`! Because $R$ climbs monotonically through the ghost channel without pinning, `rev` matches `irr` to `0.000 yr` on `t_half`, and doubling $t_z$ from `400` to `800 yr` shifts `t_half` by only `+76 yr` while converging to the same $c_{\mathrm{SN}} = 1,699.3\,\mathrm{yr\,GtC^{1/2}}$.)*

- **Monotone (non-bistable) ratchet** (Model A, $\lambda=1.0, \kappa=0.73, T_c=2.8, L_{\max}=300, \eta_C=0.7$, $E_{\mathrm{cum}} = 780\,\mathrm{GtC}$): `yzero=20` gives $R=235.0\,\mathrm{GtC}, T_{\mathrm{end}}=2.879\,\mathrm{K}, \mathrm{ZEC}_{100}=+0.037\,\mathrm{K}$; `yzero=30` gives $R=218.1\,\mathrm{GtC}, T_{\mathrm{end}}=2.857\,\mathrm{K}$; `yzero=100, 200, 400` all give $R=109.8\,\mathrm{GtC}, T_{\mathrm{end}}=2.709\,\mathrm{K}$.

---

## 4. Opposite-Sign Ocean-Weakening Effect, Super-Additivity, and Nonlinear Model B ZEC

### 4.1 Opposite-Sign Kinetic Weakening (Model A, `mode=2`, $\kappa=0.73, L_{\max}=0, T_c=1.8, E_{\mathrm{cum}}=660\,\mathrm{GtC}, t_z=30\,\mathrm{yr}$)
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

Physically, for short ramps $\eta_C > 0$ delays post-zero CO₂ drawdown (sustaining elevated forcing while deep-ocean heat uptake decays), whereas $\eta_H > 0$ raises $T(t_z)$ closer to (or above) $T_{\mathrm{eq}}$ *during* the ramp, leaving negative unrealized warming after net zero. **Scope note (numerical, not a universal theorem):** for sufficiently long ramps, $\eta_C > 0$ also raises $T(t_z)$ closer to $T_{\mathrm{eq}}$, reversing the sign of the $\mathrm{ZEC}_{200}$ shift. Verified counterexamples in Model A (`mode=2`, $T_c=1.8$, $L_{\max}=0$, $\lambda=0.8$, verified in `verify.py` Check `[4/8]`):
- $\kappa=0.73, E_{\mathrm{cum}}=660\,\mathrm{GtC}, t_z=200\,\mathrm{yr}$: raising $\eta_C$ from `0` to `0.7` raises $T(t_z)$ from `2.6627` to `3.1712 K` and **lowers** $\mathrm{ZEC}_{200}$ from `+0.1190` to `+0.1108 K`.
- $\kappa=0.40, E_{\mathrm{cum}}=1200\,\mathrm{GtC}, t_z=300\,\mathrm{yr}$: raising $\eta_C$ from `0` to `0.7` raises $T(t_z)$ from `3.6048` to `4.3991 K` and **lowers** $\mathrm{ZEC}_{200}$ from `+0.0306` to `-0.1412 K`.

### 4.2 Super-Additive Interaction (`mode 3` vs `mode 1 + mode 2`)
Across the Model A grid ($E_{\mathrm{cum}} \in \{165..900\}$, $t_z \in \{30..200\}$, $\lambda=1.0, \kappa=0.6, T_c=2.2, L_{\max}=300, \eta_C=0.7, \eta_H=0$), the combined mode exceeds the sum of individual effects by up to **`+0.235 K` on $T_{\mathrm{peak}}$** and **`+0.338 K` on $\mathrm{ZEC}_{100}$**. At $E_{\mathrm{cum}}=660, t_z=60$: `mode 0` gives $T_{\mathrm{end}}=2.379\,\mathrm{K}, \mathrm{ZEC}_{100}=-0.319\,\mathrm{K}$; buggy `mode 1` returns to $2.379\,\mathrm{K}$ despite losing $265\,\mathrm{GtC}$; repaired `mode 1` stays at $2.794\,\mathrm{K}$ ($+0.415\,\mathrm{K}$ permanent); repaired `mode 3` hits $T_{\mathrm{peak}}=3.228\,\mathrm{K}$ (super-additive $+0.077\,\mathrm{K}$), $\mathrm{ZEC}_{100}=-0.097\,\mathrm{K}$ (super-additive $+0.112\,\mathrm{K}$), $T_{\mathrm{end}}=2.804\,\mathrm{K}$.

### 4.3 Model B: Joos (2013) Validation, ZEC Sign Reversal, and $N=1024$ Ensemble
- **Pulse IRF (100 GtC, uncoupled, $t = 1000\,\mathrm{yr}$):** $\mathrm{AF}=0.2537$, $\mathrm{SF}=0.5872$, $\mathrm{LF}=0.1591$ (Joos et al. 2013: $0.25 \pm 0.09$, $0.59 \pm 0.12$, $0.16 \pm 0.14$).
- **ZEC vs warming level ($t_z = 100\,\mathrm{yr}$, $\lambda=1.24, \gamma=0.73, \varepsilon=1.25, T_c=2.0\,\mathrm{K}, L_{\max}=200\,\mathrm{GtC}, \eta_C=0.5, \eta_H=0$):**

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

Every DOI below was verified directly via Crossref API in the initial submission:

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
