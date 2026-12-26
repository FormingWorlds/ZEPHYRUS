# Giant impacts

A giant collision removes part of the target planet's atmosphere in a single event: a shock launched by the impact accelerates atmosphere past the escape velocity, locally near the impact site and globally through ground motion. This is the second mass-loss channel of ZEPHYRUS, physically and numerically separate from the continuous escape of the [dispatcher](regimes.md): it is applied per collision rather than per time step, and its rate question ("what fraction is lost in this event") replaces the continuous channel's ("how fast is mass leaving"). A regime label, `impact`, is reserved for it, and the caller invokes the channel directly rather than through the dispatcher.

ZEPHYRUS provides two scaling laws for the eroded fraction through `zephyrus.collision.impact_loss(law, ...)`. The first argument, `law`, is `'kegerreis2020'` (thin atmospheres) or `'roche2026'` (envelopes of 1% to 20% of the planet mass). All other arguments are passed by keyword. Each is a single number in SI units, not an array. The function returns an `ImpactLossResult` dataclass with `law`, `fraction`, `flags`, and `diagnostics`. Each law is also callable directly, as `mass_loss` and `mass_loss_roche2026`, which return the fraction alone. The [collision API reference](../Reference/api/collision.md) lists every argument.

## The Kegerreis et al. (2020) law

`zephyrus.collision.mass_loss` implements the scaling law of Kegerreis et al. (2020)[^cite-kegerreis2020], their Eq. (1):

$$X \;=\; \min\!\left\{0.64 \left[ \left(\frac{v_\mathrm{c}}{v_\mathrm{esc}}\right)^2 \left(\frac{M_\mathrm{i}}{M_\mathrm{tot}}\right)^{1/2} \left(\frac{\rho_\mathrm{i}}{\rho_\mathrm{t}}\right)^{1/2} f_M(b) \right]^{0.65},\; 1\right\} \tag{1}$$

where $X$ is the fraction of the target's atmosphere removed (capped at 1 for total erosion), subscript $\mathrm{i}$ denotes the impactor and $\mathrm{t}$ the target, $v_\mathrm{c}$ is the speed at first contact, $M_\mathrm{tot} = M_\mathrm{i} + M_\mathrm{t}$ is the total mass, $\rho_\mathrm{i}$ and $\rho_\mathrm{t}$ are the bulk densities of the atmosphere-free bodies, and $b \equiv \sin\beta$ is the dimensionless impact parameter for impact angle $\beta$ (0 head-on, 1 fully grazing). The prefactor and exponent are least-squares fits to the paper's suite of 259 smoothed-particle-hydrodynamics simulations, each fitted with an uncertainty of 0.01. The mutual escape speed of the pair at contact is

$$v_\mathrm{esc} \;=\; \sqrt{\frac{2\,G\,(M_\mathrm{t} + M_\mathrm{i})}{R_\mathrm{t} + R_\mathrm{i}}} \tag{2}$$

where $G$ is the gravitational constant, and $R_\mathrm{t}$ and $R_\mathrm{i}$ are the body radii at the base of any atmosphere. $f_M(b)$ is the fractional interacting mass of the pair (their Eq. B1), built from density-weighted spherical caps of common height $d = (R_\mathrm{t} + R_\mathrm{i})(1 - b)$:

$$f_M \;=\; \frac{\rho_\mathrm{t}\, V^\mathrm{cap}_\mathrm{t} + \rho_\mathrm{i}\, V^\mathrm{cap}_\mathrm{i}}{\rho_\mathrm{t}\, V_\mathrm{t} + \rho_\mathrm{i}\, V_\mathrm{i}}, \qquad V^\mathrm{cap}_\mathrm{t,i} = \frac{\pi}{3}\, d^2 \left(3 R_\mathrm{t,i} - d\right) \tag{3}$$

where $V_\mathrm{t,i}$ are the full body volumes. At equal bulk densities $f_M$ reduces to the fractional interacting volume of their Eq. B2. The common-height caps are a linearised bookkeeping: outside the fitted geometry, for a much denser and much smaller impactor near head-on, the raw $f_M$ can leave $[0, 1]$ and vary non-monotonically with $b$, so ZEPHYRUS clamps $f_M$ to $[0, 1]$. Within the fitted domain the clamp never engages.

All inputs are in SI units: the speed in m s$^{-1}$, the masses in kg, the densities in kg m$^{-3}$, and the radii in m. Masses, radii, and densities must be positive and finite. $b$ must lie in $[0, 1]$, and $v_\mathrm{c}$ must be at least 0 and below the speed of light. Any other value raises `ValueError`.

Three input conventions follow the paper, and the caller must honour them. The speed $v_\mathrm{c}$ is the speed at first contact, not the relative speed at infinity. The masses and radii exclude any atmosphere, with radii taken at the base of the atmosphere. The densities are bulk values of the atmosphere-free bodies.

### Fitted domain and accuracy

The law is constrained by simulations spanning target masses of roughly 0.3 to 3 Earth masses, impactor masses down to about 0.05 Earth masses, bulk densities from about half to double Earth's, contact speeds of 1 to 3 $v_\mathrm{esc}$, all impact angles, and thin atmospheres of order 1% of the planet mass. The median fractional deviation of the simulated losses from the law is 9%. For slow, head-on impacts, the authors estimate a relative uncertainty of about 20% in the simulated losses because the outcomes are chaotic. The loss depends only mildly on the atmosphere mass in this thin-atmosphere regime, with a factor of 10 less atmosphere increasing the eroded fraction by roughly 10%. Substantially thicker atmospheres, which can cushion the impactor, fall outside the law's domain. The function evaluates the law for any physically valid inputs and does not warn when masses, densities, or speeds leave the fitted ranges. Staying inside them is the caller's responsibility, and the [limitations page](limitations.md) lists what the channel leaves out (impactor-side atmosphere, volatile delivery, and mantle stripping among them).

## The Roche et al. (2026) law

Roche et al. (2026)[^cite-roche2026] generalise atmospheric erosion scaling to account explicitly for envelope mass fraction $f_\mathrm{atm} \equiv M_\mathrm{atm} / M_\mathrm{t}^\mathrm{tot}$, the share of the atmosphere in the total target mass.

In this law the argument `M_t` is the refractory target mass $M_\mathrm{t}^\mathrm{r}$: core plus mantle, without the atmosphere. The code computes the total mass $M_\mathrm{t}^\mathrm{tot} = M_\mathrm{t}^\mathrm{r} / (1 - f_\mathrm{atm})$ itself, so do not pass the total mass. `f_atm` must lie in $[0, 1)$.

The scaling law splits atmospheric loss into near-field erosion ($X_\mathrm{NF}$, loss near the impact site) and far-field erosion ($X_\mathrm{FF}$, loss through ground motion):

$$X_\mathrm{atm} \;=\; X_\mathrm{NF} + X_\mathrm{FF} \tag{4}$$

where $X_\mathrm{atm}$ is clamped to $[0, 1]$. The fraction of the atmosphere located in the near-field region, $f_\mathrm{NF}$, is parameterised by a generalised logistic function:

$$f_\mathrm{NF} \;=\; \frac{\zeta_4}{\left(1 + \zeta_6 \exp\!\left(\zeta_3 \left(\frac{R_\mathrm{i}^\mathrm{r}}{R_\mathrm{t}^\mathrm{r}} - \zeta_2\right)\right)\right)^{\zeta_1}} + \zeta_5 \tag{5}$$

clamped to $[0, 1]$, and the far-field envelope fraction is $f_\mathrm{FF} = 1 - f_\mathrm{NF}$. Here $R_\mathrm{t}^\mathrm{r}$ and $R_\mathrm{i}^\mathrm{r}$ are the refractory (atmosphere-free) core-plus-mantle radii.

Near-field loss $X_\mathrm{NF}$ starts from the expression

$$\tilde{X}_\mathrm{NF} \;=\; f_\mathrm{NF} \left(\xi_1 - \xi_2\, (b + \xi_3)^2\right) \tag{6}$$

whose coefficients $\xi_i$ depend on the speed ratio $v_\mathrm{c} / v_\mathrm{esc}$ through Eq. (8). The code then limits it to a range:

$$X_\mathrm{NF} \;=\; \min\!\left\{\max\!\left[\tilde{X}_\mathrm{NF}(v_\mathrm{c}),\; \tilde{X}_\mathrm{NF}(v_\mathrm{esc}),\; 0\right],\; f_\mathrm{NF}\right\}$$

The near-field loss therefore never falls below its value at $v_\mathrm{c} = v_\mathrm{esc}$ (the velocity floor), and never exceeds the near-field share of the atmosphere.

In Eq. (5), $\zeta_5$ and $\zeta_6$ are fitted constants. The other coefficients are empirical functions of the impact: $\zeta_1$ to $\zeta_4$ of Eq. (5), $\xi_1$ to $\xi_3$ of Eq. (6), and $\psi_1$ to $\psi_4$ of the far-field loss, Eq. (10). They combine power-law, polynomial, and logarithmic dependencies on these quantities:

- the impact parameter $b$ and the envelope mass fraction $f_\mathrm{atm}$,
- the refractory target mass in Earth masses, $M_\mathrm{t}^\mathrm{r} / M_\oplus$,
- the speed ratio $v_\mathrm{c} / v_\mathrm{esc}$, with the mutual escape speed of Eq. (11),
- the refractory impactor mass fraction $\gamma \equiv M_\mathrm{i}^\mathrm{r} / (M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{r})$.

$$\zeta_i \;=\; q_{i1} + q_{i2}\, b + q_{i3}\, b^{q_{i4}} + q_{i5}\, f_\mathrm{atm} + q_{i6}\, f_\mathrm{atm}^2 + q_{i7}\left(\frac{M_\mathrm{t}^\mathrm{r}}{M_\oplus}\right)^{q_{i8}} \tag{7}$$

$$\xi_i \;=\; k_{i1} + k_{i2}\, \gamma + k_{i3}\, (\gamma + 0.05)^2 + k_{i4} \left(\frac{v_\mathrm{c}}{v_\mathrm{esc}}\right)^{k_{i5}} + k_{i6} \left(\frac{M_\mathrm{t}^\mathrm{r}}{M_\oplus} + 1.0\right) + k_{i7} \log_{10}(f_\mathrm{atm}) \tag{8}$$

$$\psi_i \;=\; s_{i1} + s_{i2}\, (\gamma + 0.05)^{s_{i3}} + s_{i4} \left(\frac{M_\mathrm{t}^\mathrm{r}}{M_\oplus} + 0.05\right)^{s_{i5}} + s_{i6} \log_{10}(f_\mathrm{atm}) \tag{9}$$

The far-field loss $X_\mathrm{FF}$ accounts for ground motion and scales with the modified specific impact energy $Q'_\mathrm{R}$:

$$X_\mathrm{FF} \;=\; f_\mathrm{FF} \operatorname{clip}\!\left(\psi_1 \exp\!\left(-\psi_2\, Q'_\mathrm{R} \left(1 + \frac{M_\mathrm{i}^\mathrm{r}}{M_\mathrm{t}^\mathrm{r}}\right) (1 - b)^{\psi_4}\right) + \psi_3, 0, 1\right) \tag{10}$$

with $Q'_\mathrm{R}$ expressed in $\mathrm{MJ\,kg^{-1}}$. Part of the far-field loss does not depend on impact energy whenever $\psi_1 + \psi_3 > 0$, driven by the $s_{16} \log_{10}(f_\mathrm{atm})$ term of $\psi_1$. At zero impact energy the empirical fit yields $X_\mathrm{FF} = f_\mathrm{FF}\operatorname{clip}(\psi_1 + \psi_3, 0, 1)$, which is strictly positive when $\psi_1 + \psi_3 > 0$. Within the fitted parameter box, $\psi_1 + \psi_3 > 0$ occurs above threshold values of $\gamma$ that depend on target mass:

| $f_\mathrm{atm}$ | $M_\mathrm{t}^\mathrm{r} = 0.35\,M_\oplus$ | $M_\mathrm{t}^\mathrm{r} = 1.0\,M_\oplus$ | $M_\mathrm{t}^\mathrm{r} = 2.0\,M_\oplus$ | $M_\mathrm{t}^\mathrm{r} = 5.0\,M_\oplus$ |
|---|---|---|---|---|
| 0.01 | $\gamma \ge 0.227$ | $\gamma \ge 0.375$ | $\gamma \ge 0.466$ | never |
| 0.03 | $\gamma \ge 0.340$ | $\gamma \ge 0.472$ | never | never |
| 0.05 | $\gamma \ge 0.386$ | never | never | never |
| 0.10 | $\gamma \ge 0.447$ | never | never | never |
| 0.20 | never | never | never | never |

Below $f_\mathrm{atm} = 0.01$ this positive zero-energy region expands. ZEPHYRUS evaluates the authors' fit and reports the zero-energy far-field loss in `diagnostics['X_FF_zero_energy']`. It raises the `'X_FF_zero_energy'` flag wherever this loss is positive, which can happen inside the fitted range. Two of the authors' reference impacts show this: one with $\gamma = 0.5$ at $f_\mathrm{atm} = 0.01$ on a $1\,M_\oplus$ target, and one with $\gamma = 0.4$ at $f_\mathrm{atm} = 0.05$ on a $0.35\,M_\oplus$ target.

For the authors' own Moon-forming impact scenarios (Table D1 of Roche et al. 2026), the law gives the loss fractions $X_\mathrm{atm}$ below. The refractory radius of a body of mass $M$ is taken as $(M / M_\oplus)^{1/4}\,R_\oplus$, with $R_\oplus$ the Earth radius (`zephyrus.planets_parameters.Re`).

| Scenario | $f_\mathrm{atm} = 10^{-4}$ | $f_\mathrm{atm} = 10^{-5}$ | $f_\mathrm{atm} = 10^{-6}$ |
|---|---|---|---|
| CA01 | 0.208 | 0.252 | 0.296 |
| R12 | 0.310 | 0.360 | 0.407 |
| LS18b | 0.363 | 0.411 | 0.458 |
| C12 | 0.466 | 0.516 | 0.565 |
| CS12 | 0.467 | 0.554 | 0.639 |
| LS18a | 0.613 | 0.688 | 0.764 |

Roche et al. (2026, Sect. 4.3) give estimates for an atmosphere of 100 bar or less. They expect a loss of about 20% to 30% for the canonical impact (CA01). For the most energetic synestia-forming scenario (LS18a, Lock et al. 2018[^cite-lock2018]) they expect about 70% to 80%. The law reaches 0.70 for LS18a between $f_\mathrm{atm} = 10^{-5}$ and $10^{-6}$. For CA01 at $f_\mathrm{atm} = 10^{-4}$, the zero-energy far-field part is 0.057 of 0.208 (27.5% of the loss, 75% of the far-field part).

Over the 790 simulated impacts of the fit (see [coefficient origin](#coefficient-origin)), the simulated and predicted loss fractions differ by 0.0396 on average and by 0.2224 at most, in absolute value.

The equations here follow the authors' code for Fig. 3. The printed equations of Roche et al. (2026) differ in two places. Their Eq. (6), which is Eq. (5) here, has $\zeta_3 R - \zeta_2$ in the exponent, with $R = R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r}$. Their Eq. (10) has $M_\mathrm{t}^\mathrm{tot}$ in the mass ratio, where Eq. (10) here has $M_\mathrm{t}^\mathrm{r}$. Only the code imposes the $X_\mathrm{NF}$ floor at $v_\mathrm{c} = v_\mathrm{esc}$. The [precision of the coefficients](#coefficient-origin) also affects the predicted loss.

### Impact energy and escape speed definitions

The mutual escape speed at contact uses the total target mass and refractory impactor mass with refractory radii:

$$v_\mathrm{esc} \;=\; \sqrt{\frac{2\,G\,(M_\mathrm{t}^\mathrm{tot} + M_\mathrm{i}^\mathrm{r})}{R_\mathrm{t}^\mathrm{r} + R_\mathrm{i}^\mathrm{r}}} \tag{11}$$

The modified specific impact energy $Q'_\mathrm{R}$ follows the interacting-mass formulation of Leinhardt & Stewart (2012)[^cite-leinhardt2012] and Roche et al. (2025)[^cite-roche2025], Eqns. 13 to 18:

$$Q'_\mathrm{R} \;=\; \frac{\mu_\alpha}{\mu}\, Q_\mathrm{R}, \qquad Q_\mathrm{R} \;=\; \frac{\mu\, v_\mathrm{c}^2}{2\,(M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{tot})}$$

where $\mu \equiv M_\mathrm{i}^\mathrm{r} M_\mathrm{t}^\mathrm{tot} / (M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{tot})$ and $\mu_\alpha \equiv \alpha M_\mathrm{i}^\mathrm{r} M_\mathrm{t}^\mathrm{tot} / (\alpha M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{tot})$. Here $\alpha$ is the interacting mass fraction of the impactor:

$$\alpha \;=\; \frac{3 R_\mathrm{i}^\mathrm{r} l^2 - l^3}{4\,(R_\mathrm{i}^\mathrm{r})^3}$$

with $l \equiv R_\mathrm{t}^\mathrm{r} + R_\mathrm{i}^\mathrm{r} - (R_\mathrm{t}^\mathrm{r} + R_\mathrm{i}^\mathrm{r}) b$ if $(R_\mathrm{t}^\mathrm{r} + R_\mathrm{i}^\mathrm{r}) b + R_\mathrm{i}^\mathrm{r} > R_\mathrm{t}^\mathrm{r}$, and $\alpha = 1$ when the impactor is completely intercepted.

With masses in kg and $v_\mathrm{c}$ in m s$^{-1}$, these expressions give $Q'_\mathrm{R}$ in J kg$^{-1}$. Eq. (10) takes it in MJ kg$^{-1}$, so divide by $10^6$. `zephyrus.collision.specific_impact_energy` does this and returns MJ kg$^{-1}$.

### Symbols and units

| Symbol | Quantity | Units | Notes |
|---|---|---|---|
| $M_\mathrm{t}^\mathrm{tot}$ | Total target mass | kg | Includes envelope mass |
| $M_\mathrm{t}^\mathrm{r}, M_\mathrm{i}^\mathrm{r}$ | Refractory target and impactor masses | kg | Core plus mantle mass, excluding atmosphere |
| $M_\oplus$ | Earth mass constant | kg | $5.9722 \times 10^{24}$ kg (`zephyrus.planets_parameters.Me`) |
| $R_\mathrm{t}^\mathrm{r}, R_\mathrm{i}^\mathrm{r}$ | Refractory radii | m | Radius at base of atmosphere (mantle contact surface, distinct from the inner core-mantle boundary) |
| $v_\mathrm{c}$ | Contact velocity | $\mathrm{m\,s^{-1}}$ | Speed at moment of first surface mantle contact |
| $v_\mathrm{esc}$ | Mutual escape speed | $\mathrm{m\,s^{-1}}$ | Calculated from total target mass and refractory impactor mass |
| $b$ | Dimensionless impact parameter | - | $\sin\beta \in [0, 1]$ |
| $\gamma$ | Impactor mass fraction | - | $M_\mathrm{i}^\mathrm{r} / (M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{r})$ |
| $f_\mathrm{atm}$ | Target atmosphere mass fraction | - | $M_\mathrm{atm} / M_\mathrm{t}^\mathrm{tot}$ |
| $Q'_\mathrm{R}$ | Modified specific impact energy | $\mathrm{MJ\,kg^{-1}}$ | Interacting impact energy per unit total mass |
| $X_\mathrm{atm}$ | Atmospheric loss fraction | - | Fractional loss bounded in $[0, 1]$ |

### Coefficient origin

The scaling coefficients comprise 61 stored values (Roche et al. 2026, Appendix C):

- The 23 near-field mass coefficients ($q_{ij}$, $\zeta_5$, $\zeta_6$) are fitted to a separate suite of initialised SPH planets without impacts (radius ratios 0.1 to 1.0 in steps of 0.1 plus 0.001, $M_\mathrm{t}^\mathrm{r} \in [0.01, 5.0]\,M_\oplus$, $f_\mathrm{atm} \in [0.01, 0.2]$). The exponents $q_{14} = q_{34} = 2$ are fixed. The impact dataset reaches a radius ratio of 1.015.
- Roche et al. (2026) fit the 38 loss coefficients ($k_{ij}$, $s_{ij}$) to the 790 rows of `scaling_law.csv`, their table of simulated impacts. The near-field terms share a velocity exponent ($k_{15} = k_{25} = k_{35}$). The smallest radius ratio $R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r}$ in this fit is about 0.498. The 0.001 lower bound of the radius-ratio range comes from the separate $f_\mathrm{NF}$ suite above.

The rows of `scaling_law.csv` fall into two groups. The nominal mass or fraction is the value specified for the simulation, and the realised value can differ slightly.

- **Nominal refractory target mass $1\,M_\oplus$:** 296 of the 300 new simulations of Roche et al. (2026), 96 at nominal $f_\mathrm{atm} = 0.01$, 100 at 0.1, and 100 at 0.2.
- **Nominal $f_\mathrm{atm} = 0.05$:** 494 rows, of which 56 repeat another row exactly, leaving 438 distinct rows. Roche et al. (2025)[^cite-roche2025] report 479 simulations at this fraction. The reason for the difference is unknown. Away from $1\,M_\oplus$, the impact data cover only this fraction.

Tables C1 to C3 of Roche et al. (2026)[^cite-roche2026] give rounded coefficients, typically to four significant figures. The terms involving $q_{41}$ and $\zeta_5$, $s_{11}$ and $s_{14}$, and $s_{31}$ and $s_{32}$ nearly cancel in pairs. As a result, using the printed values for the 12 [reference impacts](../Validation/collision.md) changes $X_\mathrm{atm}$ by up to 0.35. ZEPHYRUS uses all 61 values at the precision of the [published dataset](https://doi.org/10.5281/zenodo.23192423). The fixed entries are $q_{14} = q_{34} = 2$, $q_{37} = q_{48} = 1$ and the zeros listed in the tables.

### Calibrated domain and inputs outside it

The simulation suite constrains the law over the following parameter space:

- Target refractory mass: $M_\mathrm{t}^\mathrm{r} \in [0.35, 5.0]\,M_\oplus$
- Atmosphere mass fraction: $f_\mathrm{atm} \in [0.01, 0.2]$
- Impactor mass fraction: $\gamma \in [0.1, 0.5]$
- Impact parameter: $b \in [0.0, 0.9]$
- Radius ratio: $R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r} \in [0.001, 1.015]$ (from the 0.001 lower bound of the initialised suite to the 1.015 maximum of the impact data)
- Contact velocity: $v_\mathrm{c} \in [1.0, 3.0]\,v_\mathrm{esc}$

Planetary evolution and accretion runs can cross these empirical boundaries. `impact_loss(law='roche2026', ...)` and `mass_loss_roche2026` handle inputs outside the calibrated domain in the same way (points 2 to 4). Only `impact_loss` reports flags (point 1). With `law='kegerreis2020'`, `impact_loss` always returns `flags=()`.

1. Diagnostic range flags. The loss fraction is computed for inputs outside the calibrated range too. `ImpactLossResult.flags` then names each parameter that lies outside its range by more than 1% of the bound: `'f_atm'`, `'M_t_earth'`, `'gamma'`, `'b'`, `'R_ratio'`, or `'v_ratio'` ($v_\mathrm{c} / v_\mathrm{esc}$, at the upper bound only). A value that point 2 clamps is always flagged, without the 1% tolerance, for example any $\gamma > 0.5$. An airless target ($f_\mathrm{atm} = 0$) returns no flags. Two more flags record physical regimes:
    - `'v_sub_escape'`: the contact speed is below 0.99 mutual escape speed ($v_\mathrm{c} < 0.99\,v_\mathrm{esc}$). The velocity floor of the near-field loss then applies.
    - `'X_FF_zero_energy'`: the zero-energy far-field loss exceeds zero. This can occur inside the fitted range.
2. Stability clamping. The bounds match the parameter range where Roche et al. (2026, Sect. 4.1) verified numerical stability ($f_\mathrm{atm} \in [10^{-6}, 0.4]$, $M_\mathrm{t}^\mathrm{r} \in [10^{-3}, 10]\,M_\oplus$, $\gamma \in [10^{-3}, 0.5]$). Clamped parameter values enter only the empirical fit arguments ($\boldsymbol{\zeta}, \boldsymbol{\xi}, \boldsymbol{\psi}$). Physical quantities ($v_\mathrm{esc}$, $v_\mathrm{c} / v_\mathrm{esc}$, $Q'_\mathrm{R}$) and the far-field mass ratio use the physical input masses and radii. `diagnostics['gamma']` reports the raw impactor mass fraction. Applied bounds are recorded in `diagnostics['clamped']`.
3. Zero atmosphere. When $f_\mathrm{atm} = 0.0$, the function returns $X = 0.0$ immediately.
4. Grazing collisions. The scaling law is calibrated for impact parameters $b \in [0.0, 0.9]$, and with the 1% tolerance the `'b'` flag appears above $b = 0.909$. At $b = 1$ the code sets the factor $(1 - b)^{\psi_4}$ of Eq. (10) to 0, whatever the sign of $\psi_4$. The exponential is then 1, and $X_\mathrm{FF}$ takes its zero-energy value $f_\mathrm{FF}\operatorname{clip}(\psi_1 + \psi_3, 0, 1)$. Take a benchmark case with $M_\mathrm{t}^\mathrm{r} = 1.0\,M_\oplus$, $\gamma = 0.3$, $v_\mathrm{c} / v_\mathrm{esc} = 1.5$, and $R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r} = (\gamma / (1 - \gamma))^{1/3}$. At $f_\mathrm{atm} = 0.01$ and $b = 1$, $X_\mathrm{FF}$ is 0 and the loss fraction $X_\mathrm{atm} = X_\mathrm{NF} + X_\mathrm{FF}$ is 0.0315. At $f_\mathrm{atm} = 10^{-4}$, $X_\mathrm{FF}$ is 0.080.

**Thin atmospheres.** In PROTEUS the atmosphere fraction is typically $10^{-5}$ to $10^{-3}$, 1 to 3 decades below the calibrated 0.01, so `'f_atm'` is flagged. A grid of 400 impacts shows how the law behaves there. It takes the following values from the fitted box, with radii from equal bulk density:

- $M_\mathrm{t}^\mathrm{r} \in \{0.35, 1, 2, 5\}\,M_\oplus$ and $\gamma \in \{0.1, 0.2, 0.3, 0.4, 0.5\}$,
- $b \in \{0, 0.2, 0.4, 0.6, 0.8\}$ and $v_\mathrm{c} / v_\mathrm{esc} \in \{1, 1.5, 2, 3\}$.

The near-field loss $X_\mathrm{NF}$ reaches its maximum $f_\mathrm{NF}$ in 172 of the 400 impacts at $f_\mathrm{atm} = 10^{-2}$, in 300 at $10^{-3}$, and in all 400 at $10^{-4}$. The total loss $X_\mathrm{atm}$ keeps rising through the far-field term. For CA01 it is 0.056 at $10^{-2}$ and 0.131 at $10^{-3}$, and it reaches 0.296 at $10^{-6}$ (see the table of scenarios above).

### Physical caveats

The Roche et al. (2026, Sect. 4.1) scaling law does not account for pre-impact planetary rotation, surface liquid water oceans, thermal evolution, or a core mass fraction other than about 0.3 (Sect. 2.1). All simulations assume H2-He envelopes governed by the Hubbard & MacFarlane (1980)[^cite-hubbard1980] equation of state.

Physical effects operate in both directions:

- **Miscibility (overestimate):** Magma-envelope miscibility at high pressures without a sharp boundary can cause the scaling law to overestimate the loss of massive envelopes on young planets (Roche et al. 2026, Sect. 4.1).
- **Post-impact thermal loss (underestimate):** The law covers the immediate shock- and vapour-plume-driven loss only. It neglects later thermally driven loss (an outflow driven by heat from the post-impact interior, Biersteker & Schlichting 2021[^cite-biersteker2021]), so for primordial H2-He envelopes the total loss can be higher (Roche et al. 2026, Sect. 4.1), while that later loss becomes negligible for envelopes of higher mean molecular weight.
- **Atmospheric composition (upper limit):** Heavier atmospheres ($\mathrm{CO}, \mathrm{CO}_2$) are less susceptible to shock-driven removal, so shock-driven loss is an upper limit for a given atmosphere mass (Roche et al. 2026, Sect. 4.3). For PROTEUS atmospheres of higher mean molecular weight ($\mathrm{H}_2\mathrm{O}, \mathrm{CO}_2, \mathrm{O}_2$), the H2-He loss fractions likewise serve as upper limits.

## Partition across species

The returned fraction applies to the target's atmosphere as a whole. The caller splits the lost mass over species in proportion to the atmospheric composition (no fractionation).

[^cite-kegerreis2020]: J. A. Kegerreis, V. R. Eke, D. C. Catling, R. J. Massey, L. F. A. Teodoro, K. J. Zahnle, *[Atmospheric Erosion by Giant Impacts onto Terrestrial Planets: A Scaling Law for any Speed, Angle, Mass, and Density](https://doi.org/10.3847/2041-8213/abb5fb)*, The Astrophysical Journal Letters, 901, L31, 2020. [SciX](https://scixplorer.org/abs/2020ApJ...901L..31K/abstract).

[^cite-roche2026]: M. J. Roche, S. J. Lock, P. J. Carter, Z. M. Leinhardt, *[Giant Impacts Preferentially Remove Low-mass Atmospheres: A Generalised Scaling Law for Impact-driven Atmospheric Loss](https://doi.org/10.3847/2041-8213/aeb26a)*, The Astrophysical Journal Letters, 1011, L52, 2026. [SciX](https://scixplorer.org/abs/2026ApJ..1011L..52R/abstract). Dataset: [Zenodo](https://doi.org/10.5281/zenodo.23192423).

[^cite-roche2025]: M. J. Roche, S. J. Lock, J. Dou, P. J. Carter, J. A. Kegerreis, Z. M. Leinhardt, *[Atmospheric Loss during Giant Impacts: Mechanisms and Scaling of Near- and Far-field Loss](https://doi.org/10.3847/PSJ/add929)*, The Planetary Science Journal, 6, 149, 2025. [SciX](https://scixplorer.org/abs/2025PSJ.....6..149R/abstract).

[^cite-leinhardt2012]: Z. M. Leinhardt, S. T. Stewart, *[Collisions between Gravity-dominated Bodies. I. Outcome Regimes and Scaling Laws](https://doi.org/10.1088/0004-637X/745/1/79)*, The Astrophysical Journal, 745, 79, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...745...79L/abstract).

[^cite-hubbard1980]: W. B. Hubbard, J. J. MacFarlane, *[Structure and evolution of Uranus and Neptune](https://doi.org/10.1029/JB085iB01p00225)*, Journal of Geophysical Research: Solid Earth, 85, 225-234, 1980. [SciX](https://scixplorer.org/abs/1980JGR....85..225H/abstract).
[^cite-lock2018]: S. J. Lock, S. T. Stewart, M. I. Petaev, Z. Leinhardt, M. T. Mace, S. B. Jacobsen, M. Ćuk, *[The Origin of the Moon Within a Terrestrial Synestia](https://doi.org/10.1002/2017JE005333)*, Journal of Geophysical Research: Planets, 123, 910-951, 2018. [SciX](https://scixplorer.org/abs/2018JGRE..123..910L/abstract).
[^cite-biersteker2021]: J. B. Biersteker, H. E. Schlichting, *[Losing oceans: The effects of composition on the thermal component of impact-driven atmospheric loss](https://doi.org/10.1093/mnras/staa3614)*, Monthly Notices of the Royal Astronomical Society, 501, 587-595, 2021. [SciX](https://scixplorer.org/abs/2021MNRAS.501..587B/abstract).
