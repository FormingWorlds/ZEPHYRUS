# Validation: `src/zephyrus/hydrostatic.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the hydrostatic branch of `zephyrus.hydrostatic`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_hydrostatic.py::test_volkov_flat_factor_against_published_correction` | Volkov et al. (2011b)[^cite-volkov2011b], Eq. (9) and their printed $c(\lambda)$ table | The test codes Eq. (9) itself: the ratio of the escape flux of a drifting Maxwellian to the Jeans flux. This ratio is 1 at zero bulk speed. Its linear coefficient $c(\lambda)$ matches the printed table to $6 \times 10^{-4}$ relative, for Jeans parameters $\lambda$ from 1 to 106. The module's `volkov_flat_factor` falls from 1.7 at $\lambda = 6$ to 1.4 at $\lambda \geq 15$, while the Eq. (9) ratio rises with $\lambda$. So the two are different corrections, and applying both would count twice. |
| `tests/test_hydrostatic.py::test_yelle_figure1_mars_hydrogen_flux` | Yelle (2024)[^cite-yelle2024], Figure 1 (fully specified Mars model) | At an exospheric temperature of 300 K, `hydrostatic_rates` gives the diffusion-limited hydrogen flux plateau of $2.4 \times 10^{8}\ \mathrm{cm^{-2}\,s^{-1}}$ to 40% (the paper does not name its H-CO2 diffusion coefficient). The flux at 400 K is within 20% of the 300 K value, and the 200 K flux is above half the 400 K value. At 100 K, where Jeans escape limits the flux, it is below 7% of the 400 K value. |
| `tests/test_hydrostatic.py::test_anchor_temperature_is_the_log_pressure_mean_of_the_top_decades` | Analytical identity: the trapezoidal mean in $\log_{10} P$ | `anchor_temperature` is the temperature from which the upper atmosphere starts. The test column spans eight decades of pressure, with a 1200 K spike at the top level. The mean over the top three decades (241.67 K) and one decade (325 K) holds to $10^{-9}$ relative. Zero decades returns the top level, and a window wider than the column averages the whole column. |
| `tests/test_hydrostatic.py::test_yelle_harmonic_mean_and_area_referral` | Yelle (2024), Eqs. (14) and (15) | On a Mars CO2 column with 1% H and an exospheric temperature of 130 K, `hydrostatic_rates` combines the Jeans and diffusion-limited H fluxes as $\phi_\mathrm{J} \phi_\mathrm{l} / (\phi_\mathrm{J} + \phi_\mathrm{l})$, to $10^{-12}$ relative. The Jeans flux $\phi_\mathrm{J}$ includes the area factor $(r_\mathrm{exo}/r_0)^2$ from the exobase to the anchor radius, to $10^{-9}$ relative. $\phi_\mathrm{l}$ is the diffusion-limited flux. |

## Notes

Physics invariant tests in the same file check two more properties. The neutral escape temperature is where the bulk Jeans parameter is 2, and the plasma value is half of it (Chatterjee & Pierrehumbert 2026[^cite-chatterjee2026], their Eq. (34)). The mapping of species rates onto elements conserves mass.

## Anchor type

Published benchmark (printed coefficient table and a published model figure) plus the analytical rest limit, the anchor-temperature identity, and the flux combination of Yelle.

Date of last comparison against the sources: 2026-11-13.

[^cite-volkov2011b]: A. N. Volkov, O. J. Tucker, J. T. Erwin, R. E. Johnson, *[Kinetic simulations of thermal escape from a single component atmosphere](https://doi.org/10.1063/1.3592253)*, Physics of Fluids, 23, 066601, 2011. [SciX](https://scixplorer.org/abs/2011PhFl...23f6601V/abstract).
[^cite-yelle2024]: R. V. Yelle, *[Diffusion limited escape of hydrogen from Mars](https://doi.org/10.1016/j.icarus.2024.116099)*, Icarus, 416, 116099, 2024. [SciX](https://scixplorer.org/abs/2024Icar..41616099Y/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
