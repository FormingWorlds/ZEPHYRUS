# Validation: `src/zephyrus/collision.py`

This page tracks the tests in `tests/test_collision.py` that anchor `zephyrus.collision` against published scaling laws for the loss of atmosphere in giant impacts. The first table lists the `@pytest.mark.reference_pinned` tests. The [giant impacts page](../Explanations/impacts.md) gives the equations, and [its table](../Explanations/impacts.md#symbols-and-units) lists all symbols. The most frequent ones are:

- $X$ or $X_\mathrm{atm}$: the fraction of the target atmosphere that is lost, from 0 to 1.
- $M_\mathrm{t}$, $M_\mathrm{i}$, $R_\mathrm{t}$, $R_\mathrm{i}$: masses (kg) and radii (m) of target and impactor, always without the atmosphere. The Roche et al. (2026) law writes them with a superscript r (refractory), as in $M_\mathrm{t}^\mathrm{r}$.
- $f_\mathrm{atm}$: the mass of the target atmosphere divided by the total target mass $M_\mathrm{t}^\mathrm{tot} = M_\mathrm{t}^\mathrm{r} / (1 - f_\mathrm{atm})$.
- $\gamma = M_\mathrm{i}^\mathrm{r} / (M_\mathrm{i}^\mathrm{r} + M_\mathrm{t}^\mathrm{r})$: the impactor mass fraction.
- $v_\mathrm{c}$, $v_\mathrm{esc}$: the speed at first contact and the mutual escape speed, in $\mathrm{m\,s^{-1}}$.
- $b$: the impact parameter, from 0 (head-on) to 1 (grazing).

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_collision.py::test_scaling_law_pins_the_kegerreis_closed_form` | Kegerreis et al. (2020)[^cite-kegerreis2020], Eq. (1) (erosion scaling law, closed form) | Pins the loss fraction for two identical Earth-like bodies head-on at 1.0 and 1.5 mutual escape speeds to `rel = 1e-4`. For these bodies the law reduces to `X = 0.64 * ((v_c / v_esc)^2 / sqrt(2))^0.65`. A third call at the literal speed $1.11857 \times 10^{4}\ \mathrm{m\,s^{-1}}$ pins the gravitational constant, to `rel = 1e-3`. |
| `tests/test_collision.py::test_scaling_law_reproduces_kegerreis_table2_simulations` | Kegerreis et al. (2020), Tables 1 and 2 (SPH simulation suite) | Pins the law against three simulated loss fractions from the paper's first suite (`b = 0.7`, `v_c = 3 v_esc`, impactor:target mass ratio `10^-0.5`) with a test tolerance of 20%. |
| `tests/test_collision.py::test_roche2026_oracle_reproduction` | Roche et al. (2026)[^cite-roche2026], Eqs. (4) to (11), Tables C1 to C3, [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423) | Calls the internal fit function `_roche2026_fit` with the inputs that the authors publish for 12 impacts (`scaling_law.csv`), among them $v_\mathrm{c}/v_\mathrm{esc}$ and $Q'_\mathrm{R}$. $f_\mathrm{NF}$ and $X_\mathrm{NF}$ agree to $10^{-12}$ absolute on all rows. $X_\mathrm{FF}$ and $X_\mathrm{atm}$ (column `X_atm_calc`) agree to $10^{-10}$ on the eight rows with $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ ($f_\mathrm{atm} \in [0.01, 0.2]$), and to $2 \times 10^{-4}$ on the four rows with $M_\mathrm{t}^\mathrm{r} \in [0.35, 4.98]\,M_\oplus$. |
| `tests/test_collision.py::test_roche2026_oracle_set_a_impact_loss` | Roche et al. (2026), [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423) | Pins 8 reference rows on $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ targets ($f_\mathrm{atm} \in [0.01, 0.2]$) evaluated through public `impact_loss` against published `X_atm_calc` within $2 \times 10^{-4}$ tolerance. |
| `tests/test_collision.py::test_roche2026_oracle_set_b_impact_loss` | Roche et al. (2026), [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423) | Pins 4 reference rows on $M_\mathrm{t}^\mathrm{r} \in [0.35, 4.98]\,M_\oplus$ targets evaluated through public `impact_loss` against published `X_atm_calc` within $2 \times 10^{-4}$ tolerance. |
| `tests/test_collision.py::test_roche2026_specific_impact_energy_calculation` | Roche et al. (2025)[^cite-roche2025], Eqs. (13) to (18); Leinhardt & Stewart (2012)[^cite-leinhardt2012] | Pins the modified specific impact energy $Q'_\mathrm{R}$ computed from SI masses, radii, contact velocity, and impact parameter against the eight reference rows on $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ targets to rel tolerance 1e-12 (matches to $7 \times 10^{-16}$). |
| `tests/test_collision.py::test_roche2026_mutual_escape_speed_calculation` | Roche et al. (2026), Eq. (1) | Pins the mutual escape speed $v_\mathrm{esc}$ using total target mass and refractory impactor mass ($M_\mathrm{t}^\mathrm{tot} + M_\mathrm{i}^\mathrm{r}$) and refractory radii against contact velocity ratios for the eight reference rows on $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ targets to rel tolerance 1e-3. |

## Self-consistency checks

| Test id | Reference property | Scope |
|---|---|---|
| `tests/test_collision.py::test_roche2026_velocity_floor_property` | Roche et al. (2026), [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423) (authors' code) | On two reference rows, the near-field loss $X_\mathrm{NF}$ at $v_\mathrm{c} / v_\mathrm{esc} = 0.5$ equals $X_\mathrm{NF}$ at $v_\mathrm{c} / v_\mathrm{esc} = 1.0$ to $10^{-12}$. Below the escape speed the near-field loss therefore keeps its value at the escape speed. |
| `tests/test_collision.py::test_roche2026_grazing_continuity_and_value` | Roche et al. (2026), Eq. (10) | At $b = 1$ the geometry factor is set to 0 to avoid $0 \times \infty$, and $X_\mathrm{FF}$ evaluates to the zero-energy value (0 in this benchmark case), giving continuous evaluation ($X \approx 0.031470$) without numerical instability. |
| `tests/test_collision.py::test_roche2026_table_d1_moon_forming_scenarios` | Roche et al. (2026), Table D1 | Regression pin for atmospheric erosion fractions across six Moon-forming scenarios computed by this code for the published scenario parameters. |
| `tests/test_collision.py::test_roche2026_printed_forms_miss_oracle` | Roche et al. (2026), Eqs. (6) and (10), Tables C1 to C3 | ZEPHYRUS follows the [code of the authors](../Explanations/impacts.md#the-roche-et-al-2026-law) where the printed paper differs from it. Three printed forms miss the published values by more than $10^{-2}$. The mass ratio $M_\mathrm{i}^\mathrm{r} / M_\mathrm{t}^\mathrm{tot}$ of Eq. (10), in place of $M_\mathrm{i}^\mathrm{r} / M_\mathrm{t}^\mathrm{r}$, misses on the $f_\mathrm{atm} = 0.2$ row (the test asserts the largest miss). The exponent $\zeta_3 R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r} - \zeta_2$ of Eq. (6), in place of $\zeta_3 (R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r} - \zeta_2)$, misses on all 12 rows. Coefficients rounded to 4 significant digits, as in the tables, also miss on all 12 rows. |

## Re-derivation notes

### The Kegerreis et al. (2020) law

`collision.mass_loss` returns the fractional atmospheric mass loss of the target,

```
X = min(0.64 * [ (v_c/v_esc)^2 * (M_i/M_tot)^(1/2) * (rho_i/rho_t)^(1/2) * f_M(b) ]^0.65, 1)
```

Here `v_c` is the contact speed, `M_tot = M_i + M_t`, and `rho_i` and `rho_t` are the bulk densities in $\mathrm{kg\,m^{-3}}$. The mutual escape speed is `v_esc = sqrt(2 G (M_t + M_i) / (R_t + R_i))`, with `G` the gravitational constant. All inputs are in SI units and exclude any atmosphere.

`f_M` is the fractional interacting mass of the paper's Eq. (B1): the mass of the two spherical caps of common height `d = (R_t + R_i)(1 - b)`, divided by the mass of the two bodies. At equal bulk densities it reduces to the interacting volume `f_V` of Eq. (B2) (`tests/test_collision.py::test_equal_densities_reduce_eqn_b1_to_the_interacting_volume`). For an iron-rich impactor, `tests/test_collision.py::test_interacting_mass_is_density_weighted_per_eqn_b1` pins `X = 0.281711` to `rel = 1e-4`. Eq. (B2) gives 0.276082 for the same bodies, so the test separates the two forms.

The closed-form pin uses identical bodies, so every ratio in the bracket except `M_i/M_tot = 1/2` is 1. This gives `X = 0.64 * 0.5^0.325 = 0.510911` at `v_c = v_esc` and `X = 0.865494` at `v_c = 1.5 v_esc`. Three wrong forms of the law fall far outside the tolerance of `rel = 1e-4`:

- The mass ratio `M_i/M_t` in place of `M_i/M_tot` gives 0.640000 at `v_c = v_esc`.
- The outer exponent 0.5 in place of 0.65 gives 0.807261 at `v_c = 1.5 v_esc`.
- The velocity exponent 1 in place of 2 gives 0.664974 at `v_c = 1.5 v_esc`.

Kegerreis et al. (2020) report the closest fit at $b = 0.7$. The relative tolerance of 20% is more than twice their median fractional deviation of 9%. In all three Table 2 cases tested at $b = 0.7$ and $v_\mathrm{c} = 3 v_\mathrm{esc}$, the law agrees with the simulated loss to within 4%. The three scenarios share one mass ratio across a factor of 5.6 in total mass, so the pinned cluster also exercises the paper's finding that the loss is independent of the system mass at fixed impactor:target ratio.

### The Roche et al. (2026) law

`collision.mass_loss_roche2026` returns the lost fraction of the atmosphere as a number. `collision.impact_loss('roche2026', ...)` evaluates the same law and returns an `ImpactLossResult` with this number in `fraction`, plus `flags` and `diagnostics`. The law is:

```
X_atm = X_NF + X_FF
```

where `X_NF` is the loss near the impact site and `X_FF` is the loss on the rest of the planet, driven by ground motion. The near field holds the fraction $f_\mathrm{NF}$ of the atmosphere, so `X_NF` is at most $f_\mathrm{NF}$ and `X_FF` at most $1 - f_\mathrm{NF}$. The near-field loss has a velocity floor at `v_c/v_esc = 1.0`. The far-field loss depends on the modified specific impact energy $Q'_\mathrm{R}$ (in $\mathrm{MJ\,kg^{-1}}$):

$$X_\mathrm{FF} = (1 - f_\mathrm{NF})\, \operatorname{clip}\!\left(\psi_1 \exp\!\left[-\psi_2\, Q'_\mathrm{R} \left(1 + \frac{M_\mathrm{i}^\mathrm{r}}{M_\mathrm{t}^\mathrm{r}}\right) (1 - b)^{\psi_4}\right] + \psi_3,\ 0,\ 1\right)$$

The coefficients $\psi_1$ to $\psi_4$ are fits in $\gamma$, $M_\mathrm{t}^\mathrm{r}$, and $f_\mathrm{atm}$.

Part of the far-field loss does not depend on impact energy when $\psi_1 + \psi_3 > 0$, reported in `diagnostics['X_FF_zero_energy']` and the `'X_FF_zero_energy'` flag; the zero-energy behaviour and Table D1 benchmark values are detailed in the [giant impacts page](../Explanations/impacts.md#the-roche-et-al-2026-law).

The 12 reference oracle rows are drawn from the authors' published dataset ([Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423), `scaling_law.csv`, column `X_atm_calc`): eight reference impacts onto $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ targets with $f_\mathrm{atm} \in [0.01, 0.2]$ and four reference impacts onto planets with $M_\mathrm{t}^\mathrm{r} \in [0.35, 4.98]\,M_\oplus$. Evaluated through `impact_loss`, all 12 rows match the published benchmark within $2 \times 10^{-4}$ tolerance. The residuals arise from $v_\mathrm{c}/v_\mathrm{esc}$ (the published contact velocity has two decimal digits) and from the nominal $\gamma$ of the four rows, whereas the modified specific impact energy $Q'_\mathrm{R}$ matches the dataset value to $7 \times 10^{-16}$ relative.

`impact_loss` adds the name of an input to `flags` when the input lies more than 1% outside its fitted range (`ROCHE2026_FITTED_RANGE`, `_ROCHE2026_RANGE_RTOL = 0.01`). Two cases differ from this rule:

- Any $\gamma$ above 0.5 is flagged, without the 1% margin, because the fit is evaluated at $\gamma = 0.5$ there.
- A speed below 0.99 mutual escape speeds sets the flag `'v_sub_escape'`, not `'v_ratio'`. A speed more than 1% above 3 mutual escape speeds sets `'v_ratio'`.

The mutual escape speed in this law uses the total mass of the target and the refractory mass of the impactor:

$$v_\mathrm{esc} = \sqrt{\frac{2\,G\,(M_\mathrm{t}^\mathrm{tot} + M_\mathrm{i}^\mathrm{r})}{R_\mathrm{t}^\mathrm{r} + R_\mathrm{i}^\mathrm{r}}}$$

With the refractory target mass $M_\mathrm{t}^\mathrm{r}$ in place of $M_\mathrm{t}^\mathrm{tot}$, the result misses the $10^{-3}$ relative tolerance on all eight rows with $M_\mathrm{t}^\mathrm{r} \approx 1\,M_\oplus$ ($f_\mathrm{atm} \in [0.01, 0.2]$).

The grazing test uses $M_\mathrm{t}^\mathrm{r} = 1\,M_\oplus$, $\gamma = 0.3$, $R_\mathrm{i}^\mathrm{r} / R_\mathrm{t}^\mathrm{r} = (\gamma / (1 - \gamma))^{1/3}$, $f_\mathrm{atm} = 0.01$, and $v_\mathrm{c}/v_\mathrm{esc} = 1.5$. There $X_\mathrm{atm}$ goes continuously to 0.031470 as $b \to 1$.

The point $b = 1$ needs care because $\psi_4$ can be negative. Over the range in which the code evaluates the fit ($f_\mathrm{atm} \in [10^{-6}, 0.4]$, $M_\mathrm{t}^\mathrm{r} \in [10^{-3}, 10]\,M_\oplus$, $\gamma \in [10^{-3}, 0.5]$), $\psi_4$ spans $-0.53$ to $1.32$. For $\psi_4 < 0$ the factor $(1 - b)^{\psi_4}$ diverges at $b = 1$, while $Q'_\mathrm{R}$ is 0 there. The product goes to 0, but the computer evaluates $0 \times \infty$ as not a number. The code therefore sets the factor to 0 at $b = 1$. $X_\mathrm{FF}$ then has its value for zero impact energy, which is 0 in this test case and 0.080 at $f_\mathrm{atm} = 10^{-4}$.

## Anchor type

Published benchmarks (SPH simulation suites and fitted scaling laws from the primary literature), plus closed-form analytical limits and continuity anchors.

[^cite-kegerreis2020]: J. A. Kegerreis, V. R. Eke, D. C. Catling, R. J. Massey, L. F. A. Teodoro, K. J. Zahnle, *[Atmospheric Erosion by Giant Impacts onto Terrestrial Planets: A Scaling Law for any Speed, Angle, Mass, and Density](https://doi.org/10.3847/2041-8213/abb5fb)*, The Astrophysical Journal Letters, 901, L31, 2020. [SciX](https://scixplorer.org/abs/2020ApJ...901L..31K/abstract).
[^cite-roche2026]: M. J. Roche, S. J. Lock, P. J. Carter, Z. M. Leinhardt, *[Giant Impacts Preferentially Remove Low-mass Atmospheres: A Generalised Scaling Law for Impact-driven Atmospheric Loss](https://doi.org/10.3847/2041-8213/aeb26a)*, The Astrophysical Journal Letters, 1011, L52, 2026. [SciX](https://scixplorer.org/abs/2026ApJ..1011L..52R/abstract). Dataset: [Zenodo](https://doi.org/10.5281/zenodo.23192423).
[^cite-roche2025]: M. J. Roche, S. J. Lock, J. Dou, P. J. Carter, J. A. Kegerreis, Z. M. Leinhardt, *[Atmospheric Loss during Giant Impacts: Mechanisms and Scaling of Near- and Far-field Loss](https://doi.org/10.3847/PSJ/add929)*, The Planetary Science Journal, 6, 149, 2025. [SciX](https://scixplorer.org/abs/2025PSJ.....6..149R/abstract).
[^cite-leinhardt2012]: Z. M. Leinhardt, S. T. Stewart, *[Collisions between Gravity-dominated Bodies. I. Outcome Regimes and Scaling Laws](https://doi.org/10.1088/0004-637X/745/1/79)*, The Astrophysical Journal, 745, 79, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...745...79L/abstract).
