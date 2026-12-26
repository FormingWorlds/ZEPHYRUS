# Validation: `zephyrus.escape.EL_escape`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the behaviour of `zephyrus.escape` against the published energy-limited mass-loss formulation and its closed-form analytical limit.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_escape.py::test_el_escape_scaling2_matches_erkaev2007_closed_form` | Erkaev et al. (2007)[^cite-erkaev2007], Eq. (21) (energy-limited mass-loss rate, analytical closed form) | Pins the energy-limited (EL) mass-loss rate for the default `scaling=2` radius term (`R^3 = Rp * Rxuv^2`) at the Earth-like reference geometry with no tidal correction. `Rp` is the planet radius and `Rxuv` the radius that absorbs the XUV light. |
| `tests/test_escape.py::test_el_escape_scaling3_matches_lehmer_catling_closed_form` | Lehmer & Catling (2017)[^cite-lehmer2017], Eq. (1) (analytical closed form) | Pins the EL mass-loss rate for the alternative `scaling=3` radius term (`R^3 = Rxuv^3`) at the same reference geometry. |

## Re-derivation note

`escape.EL_escape` returns the energy-limited mass-loss rate `escape_EL` in kg s⁻¹

```
escape_EL = epsilon * pi * R^3 * Fxuv / (G * Mp * K_tide)
```

Here `epsilon` is the dimensionless escape efficiency and `Fxuv` the stellar XUV flux at the planet in W m⁻². `G = 6.6743e-11` m³ kg⁻¹ s⁻² is the gravitational constant, `Mp` the planet mass in kg, and `K_tide` the dimensionless tidal factor. The `scaling` argument selects the radius term `R^3` from `Rp` and `Rxuv`, both in m. `scaling=2` (default) uses `Rp * Rxuv^2` following Erkaev et al. (2007). `scaling=3` uses `Rxuv^3` following Lehmer & Catling (2017). With `tidal_contribution=False`, `K_tide` is 1, so both pinned tests reduce to the radius-scaling closed form.

Both tests use the same inputs: `Mp = 5.9722e24` kg, `Rp = 6.378e6` m, `Rxuv = 1.2 * Rp`, `epsilon = 0.15`, and `Fxuv = 14.67` W m⁻². The pinned rates are `6479585.361332079` kg s⁻¹ for `scaling=2` and `7775502.433598499` kg s⁻¹ for `scaling=3`. The two branches differ by 20%. A choice of `Rp = Rxuv` would make them identical, and a swap of the two formulas would pass. Each test also computes the other formula and asserts a difference above 1% of the pinned value. Both tests pass `scaling` explicitly, so neither tests the default value.

Scale: each test brackets the rate with `1e6 < val < 1e8`, where `val` is the returned rate in kg s⁻¹. Radii in centimetres rather than metres give about `6.5e12` and fail this band. A dropped `pi` or `epsilon` factor stays within the band and is caught by the `rel=1e-9` pin. A sign flip is caught by the assertion `val > 0`, since the rate is never negative for physically valid inputs.

## Anchor type

Analytical limit (closed-form energy-limited rate at a fixed geometry), one per radius-scaling branch. The published formulations of Erkaev et al. (2007) and Lehmer & Catling (2017) supply the exact algebraic form; the tests pin the hand-evaluated rate at the reference geometry to float rounding (`rel=1e-9`) because the source uses the same closed form and constants.

Other tests cover the tidal branch (`tidal_contribution=True`). `EL_escape` computes `K_tide` with `zephyrus.hydrodynamic.k_tide`, which is pinned to Table 1 of Erkaev et al. (2007) (see [Hydrodynamic validation](hydrodynamic.md)). The [dispatcher validation](dispatcher.md) compares the tidal call with `dispatch`. Physics invariant tests in `tests/test_escape.py` check the behaviour of the tidal correction and its `ValueError` at and inside the Roche lobe.

## Cross-references

- [`zephyrus.escape`](../Reference/api/escape.md): the API page with the `EL_escape` docstring. The function is defined in `src/zephyrus/hydrodynamic.py`. Its References section cites:
    - for the default `scaling=2` radius term: Watson et al. (1981)[^cite-watson1981], Lammer et al. (2003)[^cite-lammer2003], Eq. (6), and Erkaev et al. (2007), Eq. (21);
    - for the `scaling=3` term: Lopez et al. (2012)[^cite-lopez2012], Eq. (2), Lopez & Fortney (2013)[^cite-lopez2013], Eq. (1), and Lehmer & Catling (2017), Eq. (1);
    - for the tidal reduction factor: Erkaev et al. (2007), Eq. (17).
- [Energy-limited escape](../Explanations/energy_limited.md): the rate, its two radius scalings, and the tidal correction, with numbered equations. [The ZEPHYRUS model](../Explanations/model.md) links to it.

## Last comparison

Last compared on 2026-08-28 against `src/zephyrus/hydrodynamic.py`.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-lehmer2017]: O. R. Lehmer, D. C. Catling, *[Rocky Worlds Limited to ∼1.8 Earth Radii by Atmospheric Escape during a Star’s Extreme UV Saturation](https://doi.org/10.3847/1538-4357/aa8137)*, The Astrophysical Journal, 845, 130, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...845..130L/abstract).
[^cite-watson1981]: A. J. Watson, T. M. Donahue, J. C. G. Walker, *[The dynamics of a rapidly escaping atmosphere: Applications to the evolution of Earth and Venus](https://doi.org/10.1016/0019-1035(81)90101-9)*, Icarus, 48, 150-166, 1981. [SciX](https://scixplorer.org/abs/1981Icar...48..150W/abstract).
[^cite-lammer2003]: H. Lammer, F. Selsis, I. Ribas, E. F. Guinan, S. J. Bauer, W. W. Weiss, *[Atmospheric Loss of Exoplanets Resulting from Stellar X-Ray and Extreme-Ultraviolet Heating](https://doi.org/10.1086/380815)*, The Astrophysical Journal Letters, 598, L121-L124, 2003. [SciX](https://scixplorer.org/abs/2003ApJ...598L.121L/abstract).
[^cite-lopez2012]: E. D. Lopez, J. J. Fortney, N. Miller, *[How Thermal Evolution and Mass-loss Sculpt Populations of Super-Earths and Sub-Neptunes: Application to the Kepler-11 System and Beyond](https://doi.org/10.1088/0004-637X/761/1/59)*, The Astrophysical Journal, 761, 59, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...761...59L/abstract).
[^cite-lopez2013]: E. D. Lopez, J. J. Fortney, *[The Role of Core Mass in Controlling Evaporation: The Kepler Radius Distribution and the Kepler-36 Density Dichotomy](https://doi.org/10.1088/0004-637X/776/1/2)*, The Astrophysical Journal, 776, 2, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...776....2L/abstract).
