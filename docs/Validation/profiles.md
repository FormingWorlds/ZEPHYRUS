# Validation: `src/zephyrus/profiles.py`

`zephyrus.profiles` finds two pressure levels on an atmosphere profile, where the escape models read radius and gas properties. They are the XUV [wind base](../Explanations/regimes/wind.md#the-wind-base) (`wind_base_level`) and the 20 mbar photosphere (`photospheric_level`). This page tracks the `@pytest.mark.reference_pinned` test, which checks the wind-base pressure `lopez_base_pressure` against published values.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_profiles.py::test_lopez_base_pressure_is_the_nanobar_level` | Lopez (2017)[^cite-lopez2017], Section 2 (wind-base prescription); Murray-Clay et al. (2009)[^cite-murrayclay2009], Section 2, p. 25 (the nanobar level of optical depth $\tau = 1$ for 20 eV photons) | `lopez_base_pressure` returns $P_\mathrm{base} = \bar{m} g / \sigma_{\nu_0}$ in Pa, from the mean mass per atom $\bar{m}$ (kg), the gravity $g$ (m s⁻²), and the photoionisation cross section per atom of the composition, $1.89 \times 10^{-22}\ \mathrm{m^2}$ for hydrogen at 20 eV. For the fiducial hot Jupiter ($0.7\,M_\mathrm{Jup}$, $1.4\,R_\mathrm{Jup}$, atomic hydrogen), $P_\mathrm{base}$ lies between $3 \times 10^{-5}$ and $3 \times 10^{-4}$ Pa. It rises linearly with $g$. The test also checks the closed form for atomic hydrogen, and the mass and the cross section per atom for carbon dioxide. |

## Notes

Both papers give only the order of magnitude of the level, about 1 nanobar ($10^{-4}$ Pa). The test therefore pins a band of one decade. It also checks that $P_\mathrm{base}$ is positive and below 0.2 Pa, four decades under the 2000 Pa photosphere.

Other tests in the same file cover the profile functions. $\mu$ and $g$ vary along a profile, so `wind_base_level` finds the Lopez level by repeated evaluation. If that pressure lies outside the profile, it takes the nearest end level and sets the flag `base_clamped`. The tests also cover its `'fixed_pressure'` and `'boreas'` methods and `photospheric_level`.

## Anchor type

Published benchmark (order-of-magnitude level).

Date of last comparison against the sources: 2026-12-26.

[^cite-lopez2017]: E. D. Lopez, *[Born dry in the photoevaporation desert: Kepler's ultra-short-period planets formed water-poor](https://doi.org/10.1093/mnras/stx1558)*, Monthly Notices of the Royal Astronomical Society, 472, 245-253, 2017. [SciX](https://scixplorer.org/abs/2017MNRAS.472..245L/abstract).
[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).
