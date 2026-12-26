# Validation: `src/zephyrus/diagnostics.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the reporting quantities of `zephyrus.diagnostics`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_diagnostics.py::test_erkaev_critical_temperature_normalization` | Erkaev et al. (2007)[^cite-erkaev2007], Eq. (23) | `erkaev_tc` gives the critical exobase temperature with the tidal correction. With the exobase at the planet radius and the Hill radius at $10^{3}$ planet radii, it recovers the printed Jupiter value of $1.45 \times 10^{5}$ K to 1%. With the exobase at 2 planet radii it gives $7.22825 \times 10^{4}$ K to 0.1%. It returns 0 K when the exobase lies outside the Hill radius, and it scales linearly with planet mass. |
| `tests/test_diagnostics.py::test_johnson_critical_power_absolute_normalization` | Johnson et al. (2013)[^cite-johnson2013], Eq. (10) | `q_net_over_qc` compares the absorbed XUV power $Q_\mathrm{net}$ with the critical power $Q_\mathrm{c}$ that a transonic outflow needs, both in W. The two powers and their ratio equal the closed form to $10^{-12}$ relative. A form without the factor $c_\mathrm{c} = \sqrt{2}$ fails. $Q_\mathrm{c}$ halves when the collision cross section doubles. |

## Notes

Physics-invariant tests in the same file check three more functions:

- `q_net_over_qc`: the scaling of the Johnson et al. (2013) criterion with XUV flux, XUV radius, and collision cross section.
- `guo_triple`: the regime triple of Guo (2024)[^cite-guo2024] on a wide orbit, where the tidal correction vanishes, and for a planet larger than its Hill radius, where the corrected parameter is 0.
- `rate_floor_screen`: the rate floor of one proton mass per Julian year, $5.3 \times 10^{-35}$ kg s$^{-1}$.

`potential_screens` compares $\log_{10}(-\Phi)$ with the two values in the abstract of Salz et al. (2016)[^cite-salz2016]. Here $\Phi = -G M_\mathrm{p} / R_\mathrm{p}$ is the gravitational potential in cgs units (erg g$^{-1}$), which is $10^{4}$ times the value in J kg$^{-1}$. The function returns one of three verdicts:

- `'wind'` below 13.11, where energy-limited escape is valid.
- `'intermediate'` between the two values.
- `'no-wind'` above about 13.6, where the thermosphere is hydrodynamically stable.

The models of Salz et al. are hydrogen-dominated, and the function reports this limit beside the verdict. The test `tests/test_diagnostics.py::test_potential_screens_classify_in_order` checks one planet for each verdict.

## Anchor type

Published benchmark (printed normalisation and closed form).

Date of last comparison against the sources: 2026-08-20.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-johnson2013]: R. E. Johnson, A. N. Volkov, J. T. Erwin, *[Molecular-kinetic Simulations of Escape from the Ex-planet and Exoplanets: Criterion for Transonic Flow](https://doi.org/10.1088/2041-8205/768/1/L4)*, The Astrophysical Journal Letters, 768, L4, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...768L...4J/abstract).
[^cite-guo2024]: J. H. Guo, *[Characterization of the regimes of hydrodynamic escape from low-mass exoplanets](https://doi.org/10.1038/s41550-024-02269-w)*, Nature Astronomy, 8, 920-928, 2024. [SciX](https://scixplorer.org/abs/2024NatAs...8..920G/abstract).
[^cite-salz2016]: M. Salz, P. C. Schneider, S. Czesla, J. H. M. M. Schmitt, *[Energy-limited escape revised. The transition from strong planetary winds to stable thermospheres](https://doi.org/10.1051/0004-6361/201527042)*, Astronomy & Astrophysics, 585, L2, 2016. [SciX](https://scixplorer.org/abs/2016A%26A...585L...2S/abstract).
