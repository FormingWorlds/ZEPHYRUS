# Validation: `src/zephyrus/thermostat.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the statistical-equilibrium cooling, the ionisation front, and the recombination coefficient of `zephyrus.thermostat`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_thermostat.py::test_hydrogen_system_brackets_the_black_lyalpha_rate` | Black (1981)[^cite-black1981] Lyman-alpha cooling rate as printed by Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (6) | The hydrogen three-level system agrees with the Black rate at order unity, with the ratio declining from about 0.5 at $10^{4}$ K to about 0.3 at $2 \times 10^{4}$ K because the effective collision strengths are frozen at $10^{4}$ K and the three-level system carries no cascades. The bracket catches transcription errors in the constant and in the exp(-118348 K / T) activation. |
| `tests/test_thermostat.py::test_front_of_one_kind_of_absorber_is_the_published_one` | Murray-Clay et al. (2009)[^cite-murrayclay2009], 20 eV front and section; Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], 33.6 eV front for nitrogen | A gas whose atoms all absorb on one front returns that front, with or without helium, to round-off. The two fronts differ by a factor 1.7 in photon energy and 5.3 in cross section, which excludes a swap. |
| `tests/test_thermostat.py::test_recombination_weights_every_element_by_its_mole_fraction` | Badnell (2006)[^cite-badnell2006], Eqs. (1) and (2); Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (7) | Pure nitrogen gives the Badnell fit and pure hydrogen the case B value at $10^4$ K. Mixtures on both sides of half nitrogen give the weighted sum. |

## Notes

Identity with the Black fit is not expected and not asserted: the two treatments differ in their collision-strength temperature dependence and cascade content, and the documented drift is part of the anchor. The detailed-balance (LTE) limit and the coronal linearity of the level populations are asserted as physics invariants in the same file. So is the front of a mixture, which must give the summed ionisation and heating rates of its elements, computed by hand in the test. `tests/test_dispatcher.py` checks that the wind temperature, the Knudsen number, and the rates stay continuous where the hydrogen or nitrogen fraction crosses one half.

## Anchor type

Published benchmark (order-unity consistency with a printed rate, and printed front constants and coefficients).

Date of last comparison against the sources: 2026-08-20 for the cooling, 2026-12-23 for the front constants.

[^cite-black1981]: J. H. Black, *[The physical state of primordial intergalactic clouds](https://doi.org/10.1093/mnras/197.3.553)*, Monthly Notices of the Royal Astronomical Society, 197, 553-563, 1981. [SciX](https://scixplorer.org/abs/1981MNRAS.197..553B/abstract).
[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).
[^cite-badnell2006]: N. R. Badnell, *[Radiative Recombination Data for Modeling Dynamic Finite-Density Plasmas](https://doi.org/10.1086/508465)*, The Astrophysical Journal Supplement Series, 167, 334-342, 2006. [SciX](https://scixplorer.org/abs/2006ApJS..167..334B/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
