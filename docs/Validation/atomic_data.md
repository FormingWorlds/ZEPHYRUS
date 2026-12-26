# Validation: `src/zephyrus/atomic_data.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the transcribed cooling data of `zephyrus.atomic_data`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_atomic_data.py::test_three_level_transcription_spot_values` | Nakayama et al. (2022)[^cite-nakayama2022], Appendix C Tables 2 to 5 | Three printed Einstein coefficients (the N transauroral and auroral lines, hydrogen Lyman-alpha) are reproduced to $10^{-12}$ relative. The couplings H 2s-2p and C+ 4P-2D do not radiate and have a coefficient of 0. The O+ levels are 4S, 2D, and 2P with the printed statistical weights 4, 10, and 6. The printed O+ row shows the term labels of neutral O beside these weights, so the code corrects the labels. |
| `tests/test_atomic_data.py::test_badnell_fit_magnitude_slope_and_misprint_guard` | Badnell (2006)[^cite-badnell2006], Eqs. (1) and (2) | The radiative recombination coefficient of nitrogen (`badnell_alpha_rr`) is $3.761 \times 10^{-13}$ cm$^3$ s$^{-1}$ at $10^{4}$ K, to 2%, and falls with temperature. The six coefficients of the fit equal the nitrogen row of the table (atomic number $Z = 7$, $N = 6$ electrons on the ion). Two wrong forms fail: a swap of the coefficients $T_0$ and $T_1$, and the version of the fit printed by Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], their Eq. (35), which differs by more than a factor of 2. That paper also transposes two digits of the coefficient $T_2$ ($6.379 \times 10^{4}$ K in place of $6.739 \times 10^{4}$ K). |

## Notes

**Cooling channels.** The CO2 15 micron band (`co2_band_cooling`) follows Johnstone et al. (2018)[^cite-johnstone2018] Eqs. (34) to (38), and the O fine-structure lines (`o_finestructure_cooling`) follow their Eqs. (41) to (43). Physics-invariant tests in the same file check both. The CO2 band has the detailed-balance excitation rate and the correct low-density limit, where every collisional excitation radiates. The O channel is a closed form for local thermodynamic equilibrium (LTE), so it has no such limit. Its test checks that the cooling is positive, rises from 150 to 300 K, and is linear in the density of atomic O.

**Two departures from the printed formulas of Johnstone et al.** Tests pin both in `co2_band_cooling`:

- The temperature in the detailed-balance exponential is the band quantum in kelvin, $h\nu / k_\mathrm{B} = 959.7$ K. The text after Eq. (37) gives 667 instead, which is the wavenumber of the bending mode in cm$^{-1}$. Multiplying it by $hc$ gives the energy of $1.325 \times 10^{-13}$ erg quoted after Eq. (34). The conversion to kelvin needs the second radiation constant $hc/k_\mathrm{B} = 1.4388$ K cm, which the printed formula omits. With 667 the excitation rate is higher by a factor of 2.7 at 300 K and by 3.5% at 8500 K.
- The escape probability of a photon is capped at 0.5, the ceiling of this two-level band outside LTE. The fit for thin columns, $0.4732\,(\sigma N_{\mathrm{CO_2}})^{-0.0069}$, exceeds 0.5 when the dimensionless product $\sigma N_{\mathrm{CO_2}}$ is below $3.4 \times 10^{-4}$, and it diverges as the column vanishes. Here $\sigma = 6.43 \times 10^{-15}$ cm$^2$, and $N_{\mathrm{CO_2}}$ is the overlying CO2 column in cm$^{-2}$ (argument `col_co2`).

**Limits of the CO2 band.** The deexcitation coefficients are measured only over roughly 150 to 500 K. The band cools the gas near the wind base, so it uses the abundances of molecules. It should vanish where CO2 dissociates, and the function does not enforce this.

**Recombination in a run.** The dispatcher uses the case B coefficients of `alpha_case_b`. Nitrogen in `badnell_alpha_rr` is only a cross-check. `tests/test_atomic_data.py::test_case_b_coefficients_and_temperature_scaling` pins the hydrogen value of Murray-Clay et al. (2009)[^cite-murrayclay2009], $2.7 \times 10^{-13}$ cm$^3$ s$^{-1}$ at $10^{4}$ K. It also checks that every element scales as $(T / 10^{4}\ \mathrm{K})^{-0.9}$, which is an approximation for all elements except hydrogen. An element without a value takes the one of O. The [thermostat page](thermostat.md) lists the tests of the ionisation front and of the Lyman-alpha cooling.

## Anchor type

Published benchmark (printed atomic tables and fit coefficients).

Date of last comparison against the sources: 2026-08-20.

[^cite-nakayama2022]: A. Nakayama, M. Ikoma, N. Terada, *[Survival of Terrestrial N₂-O₂ Atmospheres in Violent XUV Environments through Efficient Atomic Line Radiative Cooling](https://doi.org/10.3847/1538-4357/ac86ca)*, The Astrophysical Journal, 937, 72, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...937...72N/abstract).
[^cite-badnell2006]: N. R. Badnell, *[Radiative Recombination Data for Modeling Dynamic Finite-Density Plasmas](https://doi.org/10.1086/508465)*, The Astrophysical Journal Supplement Series, 167, 334-342, 2006. [SciX](https://scixplorer.org/abs/2006ApJS..167..334B/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
[^cite-johnstone2018]: C. P. Johnstone, M. Güdel, H. Lammer, K. G. Kislyakova, *[Upper atmospheres of terrestrial planets: Carbon dioxide cooling and the Earth’s thermospheric evolution](https://doi.org/10.1051/0004-6361/201832776)*, Astronomy & Astrophysics, 617, A107, 2018. [SciX](https://scixplorer.org/abs/2018A%26A...617A.107J/abstract).
[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).
