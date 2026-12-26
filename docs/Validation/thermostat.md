# Validation: `src/zephyrus/thermostat.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the statistical-equilibrium line cooling, the ionisation front, the recombination coefficient, and the recombination cooling of `zephyrus.thermostat`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_thermostat.py::test_hydrogen_system_brackets_the_black_lyalpha_rate` | Black (1981)[^cite-black1981] Lyman-alpha cooling rate as printed by Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (6) | Compares `three_level_cooling('H', ...)` with the Black rate $7.5 \times 10^{-19}\, n_e n_\mathrm{H} \exp(-118348\ \mathrm{K} / T)$ $\mathrm{erg\,cm^{-3}\,s^{-1}}$, for electron and hydrogen densities $n_e$, $n_\mathrm{H}$ in cm-3. The ratio must lie between 0.15 and 1.5 at $10^{4}$ K and $2 \times 10^{4}$ K, and fall with temperature. It is about 0.47 and 0.33, because the collision strengths are fixed at $10^{4}$ K and the three-level system has no cascades. A wrong prefactor or exponent leaves this bracket. |
| `tests/test_thermostat.py::test_front_and_recombination_sum_over_the_elements` | Murray-Clay et al. (2009)[^cite-murrayclay2009], 20 eV front of hydrogen; Verner et al. (1996)[^cite-verner1996], helium at 33.6 eV; Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], 33.6 eV front of nitrogen, with the 14.53 eV threshold of NIST; Badnell (2006)[^cite-badnell2006] | `front_constants` returns the photon energy, the ionisation energy (both erg), and the cross section $\sigma$ (cm2). H and He have their own values, and every heavier element uses the nitrogen ones. For a mixture, $\sigma$ and the ionisation and heating rates per unit flux match the mole-fraction-weighted sums over the elements to $10^{-5}$ relative. The case B recombination coefficient of a 60% N, 40% O mixture at $10^{4}$ K matches the weighted sum to 1%. Case B nitrogen is the Badnell total less recombination to the ground state. |
| `tests/test_thermostat.py::test_line_cooling_coronal_limit_absolute_normalization` | Nakayama et al. (2022)[^cite-nakayama2022], Eqs. (13) and (14) | At low electron density (1 and 100 cm-3, at 8000 K), almost every collisional excitation of atomic oxygen ends in a photon. `three_level_cooling('O', ...)` then matches the sum of transition energy times excitation rate to 0.1%. Doubling both densities multiplies the cooling by 4. |
| `tests/test_thermostat.py::test_recombination_cooling_coefficient` | Chatterjee & Pierrehumbert (2026), Section 5.2; Murray-Clay et al. (2009), Eq. (7) | Pins the case B coefficient of hydrogen at $10^{4}$ K to $2.7 \times 10^{-13}$ $\mathrm{cm^{3}\,s^{-1}}$. The `recombination` part of `balance_at` equals $n_e n_+ \alpha_\mathrm{B} (3/2) k_\mathrm{B} T$ to $10^{-9}$ relative, with electron density $n_e$ equal to the ion density $n_+$. A factor of 3 in place of 3/2 fails. |

## Notes

Identity with the Black fit is not expected and not asserted: the two treatments differ in how the collision strengths vary with temperature and in the cascades. Physics invariant tests in the same file check two limits of the three-level system. At high electron density, the level populations follow the Boltzmann distribution (local thermodynamic equilibrium). At low electron density, the line cooling is linear in the electron density.

## Anchor type

Published benchmarks (order-unity consistency with a printed rate, and printed front constants and coefficients) and analytical closed forms.

Date of last comparison against the sources: 2026-08-20 for the cooling, 2026-12-23 for the front constants.

[^cite-black1981]: J. H. Black, *[The physical state of primordial intergalactic clouds](https://doi.org/10.1093/mnras/197.3.553)*, Monthly Notices of the Royal Astronomical Society, 197, 553-563, 1981. [SciX](https://scixplorer.org/abs/1981MNRAS.197..553B/abstract).
[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).
[^cite-badnell2006]: N. R. Badnell, *[Radiative Recombination Data for Modeling Dynamic Finite-Density Plasmas](https://doi.org/10.1086/508465)*, The Astrophysical Journal Supplement Series, 167, 334-342, 2006. [SciX](https://scixplorer.org/abs/2006ApJS..167..334B/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
[^cite-verner1996]: D. A. Verner, G. J. Ferland, K. T. Korista, D. G. Yakovlev, *[Atomic Data for Astrophysics. II. New Analytic Fits for Photoionization Cross Sections of Atoms and Ions](https://doi.org/10.1086/177435)*, The Astrophysical Journal, 465, 487, 1996. [SciX](https://scixplorer.org/abs/1996ApJ...465..487V/abstract).
[^cite-nakayama2022]: A. Nakayama, M. Ikoma, N. Terada, *[Survival of Terrestrial N₂-O₂ Atmospheres in Violent XUV Environments through Efficient Atomic Line Radiative Cooling](https://doi.org/10.3847/1538-4357/ac86ca)*, The Astrophysical Journal, 937, 72, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...937...72N/abstract).
