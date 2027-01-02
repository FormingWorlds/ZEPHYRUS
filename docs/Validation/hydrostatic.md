# Validation: `src/zephyrus/hydrostatic.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the hydrostatic branch of `zephyrus.hydrostatic`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_hydrostatic.py::test_volkov_flat_factor_against_published_correction` | Volkov et al. (2011b)[^cite-volkov2011b], Eq. (9) and their printed c(lambda) table | The drifting-Maxwellian flux ratio reduces to unity at zero bulk velocity and reproduces the printed linear coefficient across lambda 1 to 106. The test also demonstrates that this correction and the flat kinetic factor the branch applies have opposite slopes in lambda, so applying both would double-count. |
| `tests/test_hydrostatic.py::test_yelle_figure1_mars_hydrogen_flux` | Yelle (2024)[^cite-yelle2024], Figure 1 (Mars model) | The branch reproduces the hydrogen flux of the model curve at 300 K, $1.82 \times 10^{8}$ cm^-2 s^-1, to 10%, the slow decline from 200 to 400 K to 5%, and the Jeans-limited collapse at 100 K checked as a regime. |
| `tests/test_hydrostatic.py::test_anchor_temperature_is_the_log_pressure_mean_of_the_top_decades` | Analytical identity: the trapezoidal mean in log pressure | The temperature the upper structure starts from, on a column whose top level carries a spike: the three-decade and one-decade means, the top level at zero decades, and the whole column when the window is wider than it. |

## Notes

Yelle (2024) gives an escape flux of $2.4 \times 10^{8}$ cm^-2 s^-1 in the text for 10 ppm of hydrogen. In Figure 1 the model curve is lower, $1.82 \times 10^{8}$ at 300 K, and the value of the text is close to the classical limiting flux, about $2.45 \times 10^{8}$. The test uses the curve, and refers the flux to the surface as the figure does. The code is 5% above it. The paper does not give its H-CO2 coefficient, and the one used here is about 5% larger, judging by the classical limit.

The escape-temperature identities (the lambda = 2 neutral criterion and the plasma value at half of it, after Chatterjee & Pierrehumbert 2026[^cite-chatterjee2026], their Eq. (34)) and the stoichiometric mass conservation of the element mapping are asserted as physics invariants in the same file.

## Anchor type

Published benchmark (printed coefficient table and a published model figure) plus the analytical rest limit and the anchor-temperature identity.

Date of last comparison against the sources: 2027-01-02.

[^cite-volkov2011b]: A. N. Volkov, O. J. Tucker, J. T. Erwin, R. E. Johnson, *[Kinetic simulations of thermal escape from a single component atmosphere](https://doi.org/10.1063/1.3592253)*, Physics of Fluids, 23, 066601, 2011. [SciX](https://scixplorer.org/abs/2011PhFl...23f6601V/abstract).
[^cite-yelle2024]: R. V. Yelle, *[Diffusion limited escape of hydrogen from Mars](https://doi.org/10.1016/j.icarus.2024.116099)*, Icarus, 416, 116099, 2024. [SciX](https://scixplorer.org/abs/2024Icar..41616099Y/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
