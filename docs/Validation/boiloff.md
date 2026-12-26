# Validation: `src/zephyrus/boiloff.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the boil-off branch of `zephyrus.boiloff`. The [boil-off page](../Explanations/regimes/boiloff.md) derives the equations. Three symbols appear in several rows:

- $R_\mathrm{launch}$ is the radius of the photospheric level where the outflow starts.
- $R_\mathrm{B} = G M_\mathrm{p} / (2 c_\mathrm{s}^2)$ is the Bondi radius, where an isothermal wind with the sound speed $c_\mathrm{s}$ reaches that speed.
- $T_\mathrm{wind} = T_\mathrm{eq} / 2^{1/4}$ is the temperature of the wind, with $T_\mathrm{eq}$ the equilibrium temperature.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_boiloff.py::test_parker_mach_sonic_limit_and_shutoff` | Owen & Wu (2016)[^cite-owenwu2016] (isothermal transonic Parker wind, Lambert-W form) | `parker_mach` gives the Mach number at the launch level as a function of $x = R_\mathrm{launch} / R_\mathrm{B}$. It is 1 at $x = 1$ (the analytical sonic-point limit) and falls monotonically as $x$ decreases. At $x = 0.1$, where Owen & Wu find that boil-off ends, it is lower than at $x = 1$ by more than six orders of magnitude. |
| `tests/test_boiloff.py::test_lambda_equals_two_bondi_radii_over_rp` | Fossati et al. (2017)[^cite-fossati2017] (restricted Jeans parameter); Owen & Wu (2016) | The restricted Jeans parameter is $\Lambda = G M_\mathrm{p} \mu / (k_\mathrm{B} T_\mathrm{eq} r)$, with $\mu$ the mean molecular mass and $r$ the radius where it is evaluated. It equals $2 R_\mathrm{B} / r$ to $10^{-12}$ relative for three mean molecular masses (2.3, 18, and 44 amu), when $R_\mathrm{B}$ is also taken at $T_\mathrm{eq}$. The shutoff of Owen & Wu at $r / R_\mathrm{B} = 0.1$ is therefore $\Lambda = 20$ for every composition. `diagnostics['bolometric']['R_B']` is the Bondi radius at $T_\mathrm{wind}$, which is larger by a factor of $2^{1/4}$. |
| `tests/test_boiloff.py::test_bondi_cap_is_misener_eq10_at_the_wind_temperature` | Misener et al. (2025)[^cite-misener2025], Eq. (10) | The Bondi cap equals their closed form at $T_\mathrm{wind}$ on a hydrostatic launch level, to $10^{-12}$ relative. The same form at $T_\mathrm{eq}$ is larger by a factor of $2^{-3/8} \exp[\Lambda_\mathrm{launch} (2^{1/4} - 1)]$, which is more than 2 in the test. The ratio of the cap to the Parker rate is $\tau_\mathrm{launch} (T_\mathrm{wind} / T_\mathrm{launch}) \exp(1/2 - \mathcal{M}^2 / 2)$, with $\tau_\mathrm{launch}$ the optical depth and $\mathcal{M}$ the Mach number at the launch level. In this test the Bondi cap sets the rate at 20 Pa and the Parker rate sets it at 2000 Pa. The ratio determines which is smaller. |
| `tests/test_boiloff.py::test_luminosity_cap_carries_the_tidal_barrier_reduction` | Erkaev et al. (2007)[^cite-erkaev2007], Eq. (17) and Table 1 | The luminosity cap divides by the escape barrier, which tides lower by the factor $K(\xi)$ with $\xi = R_\mathrm{Hill} / R_\mathrm{p}$. The cap therefore rises by $1 / K$. At $\xi = 3$ this is the 1.92 printed in their Table 1, to 1%. $K = 1$ reproduces the cap without tides. |
| `tests/test_boiloff.py::test_parker_rate_absolute_normalization` | Owen & Wu (2016), Eq. (6) | With the launch level at the Bondi radius the Mach number is 1, and the Parker rate is $4 \pi G M_\mathrm{p} / (\kappa c_\mathrm{s})$ in kg s$^{-1}$ to $10^{-12}$ relative, with $\kappa$ the photospheric opacity. For one Earth mass, 1000 K, and $\kappa = 0.01$ m$^2$ kg$^{-1}$ it is $1.5 \times 10^{-3}$ Earth masses per year. The test requires a value between $10^{-4}$ and $10^{-1}$. |
| `tests/test_boiloff.py::test_printed_activation_band_matches_its_source` | Owen & Wu (2016) for the threshold of 20; literature spread for the band | The band that every result reports for the threshold (`LAMBDA_BAND`) is 15 to 35, and the default of 20 lies inside it. |

## Notes

**Bondi cap.** The cap is Eq. (10) of Misener et al. (2025) at the wind temperature that they recommend. It has a factor $e^2$ that the original, Eq. (10) of Gupta & Schlichting (2020)[^cite-gupta2020] at $T_\mathrm{eq}$, lacks.

**Luminosity cap.** Above the boil-off threshold ($\Lambda \ge 20$ by default) the outflow draws on the heat of the interior, and Eq. (8) of Gupta & Schlichting (2019)[^cite-gupta2019] limits it. The barrier in this cap includes the tidal factor of Erkaev et al. (2007) at $\xi = R_\mathrm{Hill} / R_\mathrm{p}$, with $R_\mathrm{Hill}$ the Hill radius at periapsis. The energy-limited rate divides by the same barrier, so the two rates can be compared.

**Other tests.** Physics-invariant tests in the same file check that the rate never exceeds a cap. They also check that the luminosity cap applies only above the threshold. The timescale comparison of Tang et al. (2024)[^cite-tang2024], Eq. (8), is a diagnostic and never changes a rate.

## Anchor type

Analytical limits (the sonic point and the relation between the restricted Jeans parameter and the Bondi radius), closed forms (the Parker rate and the Bondi cap), and published benchmarks (the shutoff of Owen & Wu, the tidal factor of Erkaev et al., and the threshold band).

Date of last comparison against the sources: 2026-09-28.

[^cite-owenwu2016]: J. E. Owen, Y. Wu, *[Atmospheres of Low-mass Planets: The “Boil-off”](https://doi.org/10.3847/0004-637X/817/2/107)*, The Astrophysical Journal, 817, 107, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...817..107O/abstract).
[^cite-fossati2017]: L. Fossati, N. V. Erkaev, H. Lammer, P. E. Cubillos, P. Odert, I. Juvan, K. G. Kislyakova, M. Lendl, D. Kubyshkina, S. J. Bauer, *[Aeronomical constraints to the minimum mass and maximum radius of hot low-mass planets](https://doi.org/10.1051/0004-6361/201629716)*, Astronomy & Astrophysics, 598, A90, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...598A..90F/abstract).
[^cite-misener2025]: W. Misener, M. Schulik, H. E. Schlichting, J. E. Owen, *[Blowin’ in the Nonisothermal Wind: Core-powered Mass Loss with Hydrodynamic Radiative Transfer](https://doi.org/10.3847/1538-4357/ada777)*, The Astrophysical Journal, 980, 152, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...980..152M/abstract).
[^cite-gupta2020]: A. Gupta, H. E. Schlichting, *[Signatures of the core-powered mass-loss mechanism in the exoplanet population: dependence on stellar properties and observational predictions](https://doi.org/10.1093/mnras/staa315)*, Monthly Notices of the Royal Astronomical Society, 493, 792-806, 2020. [SciX](https://scixplorer.org/abs/2020MNRAS.493..792G/abstract).
[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-gupta2019]: A. Gupta, H. E. Schlichting, *[Sculpting the valley in the radius distribution of small exoplanets as a by-product of planet formation: the core-powered mass-loss mechanism](https://doi.org/10.1093/mnras/stz1230)*, Monthly Notices of the Royal Astronomical Society, 487, 24-33, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.487...24G/abstract).
[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).
