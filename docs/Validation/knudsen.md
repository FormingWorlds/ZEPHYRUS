# Validation: `src/zephyrus/knudsen.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor `zephyrus.knudsen`. The module gives collision cross sections of neutral species and the sonic-point Knudsen switch (see [The collisionality switch](../Explanations/regimes/collisionality.md)). A cross section comes from the first of three sources that has the species: the collision integrals of Laricchiuta et al. (2009), a hydrogen diffusion coefficient (Zahnle et al. 1990), or a geometric hard sphere.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_knudsen.py::test_viscosities_reproduce_measurements_within_7_percent` | Laricchiuta et al. (2009)[^cite-laricchiuta2009] (phenomenological collision integrals, Eqs. (2) to (4) with their appendix Tables 3 to 5); measured 300 K dynamic viscosities of N2, O2, CO, and CO2 (CRC Handbook values) | The first Chapman-Enskog approximation with the $\Omega^{(2,2)*}$ collision integrals reproduces the four measured viscosities within 7%. This checks Eqs. (2) to (4), Table 4, the $\Omega^{(2,2)*}$ part of Table 3, and those four rows of Table 5 against laboratory data. It does not check the $\Omega^{(1,1)*}$ part, which the cross sections use, or the other nine rows. |
| `tests/test_knudsen.py::test_printed_knudsen_band_matches_its_source` | Johnson et al. (2013)[^cite-johnson2013]; Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026] | Pins the reported threshold band `KN_BAND = (0.1, 3.0)`: near 0.1 for heating in a sharp layer, near 1 for distributed heating, with an upper edge of 3. The default threshold of 1 lies inside it. |
| `tests/test_knudsen.py::test_sonic_scale_height_gamma_dependence` | Chatterjee & Pierrehumbert (2026), Eq. (17) (analytical closed form) | Pins the density scale height at the sonic point, $H = (1 + \gamma) r / (4 + \sqrt{2} \sqrt{5 - 3\gamma})$, with sonic radius $r$ and polytropic index $\gamma$. It is $r/3$ at $\gamma = 1$ and $2r/3$ at $\gamma = 5/3$ (to $10^{-12}$ relative), and $0.4558481560\,r$ at $\gamma = 1.4$ (to $10^{-9}$). Two wrong forms that agree at $\gamma = 1$ are excluded. |

## Notes

`test_laricchiuta_cross_sections_match_transcription_pins` holds the momentum-transfer cross sections of all 13 tabulated pairs to 1%, at values taken from the fit. A change fails the numerical comparison if it moves a checked value outside the tolerance. Smaller changes can pass. The pins check the transcription even where no measurement exists.

`test_hydrogen_route_pins_and_temperature_dependence` holds two hydrogen cross sections to 2% and their $T^{-0.25}$ temperature dependence. The values are $\sigma(\mathrm{H_2}\text{-}\mathrm{H_2}) = 2.07 \times 10^{-19}\,\mathrm{m^2}$ at 300 K and $\sigma(\mathrm{H}\text{-}\mathrm{H}) = 6.4 \times 10^{-20}\,\mathrm{m^2}$ at $10^{4}$ K. Both come from Eq. (30) of Zahnle et al. (1990)[^cite-zahnle1990]. The H2-H2 diffusion coefficient is $b = 4.96 \times 10^{17}\, T^{0.75}\ \mathrm{cm^{-1}\,s^{-1}}$, from Table I of Zahnle & Kasting (1986)[^cite-zahnle1986]. For H-H it is multiplied by 1.91, the mean ratio of the H to H2 columns of that table.

**Assumed radii.** The geometric hard sphere, $\sigma = \pi (2 r_\mathrm{vdW})^2$, takes the van der Waals radius $r_\mathrm{vdW}$ from `BONDI_VDW_RADIUS_A` in `zephyrus.composition`. The table has 14 elements. Thirteen radii are from Bondi (1964)[^cite-bondi1964], and the Fe radius (2.44 Å) is from a second source that the module names. A species that uses this source with listed radii has the provenance `'geometric-vdw'`.

Seven elements of the mass table `ELEMENT_AMU` have no radius: aluminium, phosphorus, chlorine, potassium, calcium, titanium, and vanadium. They use the assumed radius `FALLBACK_VDW_RADIUS_A`, 1.5 Å ($\sigma = 2.83 \times 10^{-19}\,\mathrm{m^2}$ for the atom). A species with such an element has the provenance `'geometric-assumed-radius'`, so an assumed number cannot be read as a published one.

For aluminium and calcium the gap is in the source: Bondi gives no radius for them. They are among the 16 of 44 main-group elements missing from that table, which Mantina et al. (2009)[^cite-mantina2009] later supplied on the same scale. Phosphorus, chlorine, and potassium are main-group elements that Bondi does list, and titanium and vanadium are transition metals. The code table includes none of these seven.

## Anchor type

Published benchmarks (laboratory viscosity measurements and a printed threshold band) and one analytical closed form.

Date of last comparison against the sources: 2026-08-20.

[^cite-bondi1964]: A. Bondi, *[van der Waals Volumes and Radii](https://doi.org/10.1021/j100785a001)*, The Journal of Physical Chemistry, 68, 441-451, 1964. [SciX](https://scixplorer.org/abs/1964JPhCh..68..441B/abstract).

[^cite-mantina2009]: M. Mantina, A. C. Chamberlin, R. Valero, C. J. Cramer, D. G. Truhlar, *[Consistent van der Waals Radii for the Whole Main Group](https://doi.org/10.1021/jp8111556)*, The Journal of Physical Chemistry A, 113, 5806-5812, 2009. [SciX](https://scixplorer.org/abs/2009JPCA..113.5806M/abstract).
[^cite-laricchiuta2009]: A. Laricchiuta, D. Bruno, M. Capitelli, C. Catalfamo, R. Celiberto, G. Colonna, P. Diomede, D. Giordano, C. Gorse, S. Longo, D. Pagano, F. Pirani, *[High temperature Mars atmosphere. Part I: transport cross sections](https://doi.org/10.1140/epjd/e2009-00192-7)*, The European Physical Journal D, 54, 607-612, 2009. [SciX](https://scixplorer.org/abs/2009EPJD...54..607L/abstract).
[^cite-zahnle1986]: K. J. Zahnle, J. F. Kasting, *[Mass fractionation during transonic escape and implications for loss of water from Mars and Venus](https://doi.org/10.1016/0019-1035(86)90051-5)*, Icarus, 68, 462-480, 1986. [SciX](https://scixplorer.org/abs/1986Icar...68..462Z/abstract).
[^cite-zahnle1990]: K. Zahnle, J. F. Kasting, J. B. Pollack, *[Mass fractionation of noble gases in diffusion-limited hydrodynamic hydrogen escape](https://doi.org/10.1016/0019-1035(90)90050-J)*, Icarus, 84, 502-527, 1990. [SciX](https://scixplorer.org/abs/1990Icar...84..502Z/abstract).
[^cite-johnson2013]: R. E. Johnson, A. N. Volkov, J. T. Erwin, *[Molecular-kinetic Simulations of Escape from the Ex-planet and Exoplanets: Criterion for Transonic Flow](https://doi.org/10.1088/2041-8205/768/1/L4)*, The Astrophysical Journal Letters, 768, L4, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...768L...4J/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
