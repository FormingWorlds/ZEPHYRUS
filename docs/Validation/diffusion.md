# Validation: `src/zephyrus/diffusion.py`

This page tracks the `@pytest.mark.reference_pinned` tests that check the binary-diffusion library of `zephyrus.diffusion` against published compilations. The library stores the binary diffusion parameter $b_{ij} = n D_{ij}$, the number density of the gas times the diffusion coefficient of species $i$ in species $j$. Its tables and `bmatrix` use cm$^{-1}$ s$^{-1}$; the helpers `b_pair` and `b_mixture` return m$^{-1}$ s$^{-1}$.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_diffusion.py::test_sn88_unit_reading_matches_zk86_table` | Sasaki & Nakazawa (1988)[^cite-sasaki1988], Table 1; Zahnle & Kasting (1986)[^cite-zahnle1986], Table I | Table 1 of Sasaki & Nakazawa prints $f_{ij} = P D_{ij}$, with $P$ the pressure, and gives no units. The code reads $f_{ij}$ in Pa m$^2$ s$^{-1}$ and converts it with $b_{ij} = f_{ij} / (k_\mathrm{B} T)$. At 1000 K this reproduces the 1986 values for He, Ne, Ar, Kr, and Xe in H2 to 3%. Another unit fails: a reading in atm cm$^2$ s$^{-1}$ misses by a factor of 10, and a mix-up of m$^{-1}$ and cm$^{-1}$ by a factor of 100. |
| `tests/test_diffusion.py::test_zk23_zk86_cross_compilation_agreement` | Zahnle & Kasting (2023)[^cite-zahnle2023], Table 2; Zahnle & Kasting (1986), Table I | At 1000 K the two compilations agree on seven atomic pairs that both print. The four measured pairs (H-He, H-Ar, O-He, O-Ar, from Marrero & Mason 1972[^cite-marrero1972]) agree to 4%. The three pairs that the 2023 table estimates (H-O, H-Ne, O-Ne) agree to 35%. The largest difference among the measured pairs is smaller than the largest among the estimated ones. The shared pairs with N2 and CO2 are not tested. |

## Notes

A pair that no table lists is scaled from measured pairs of the 2023 table with the masses and kinetic diameters of the species (`eq10`, from Zahnle & Kasting (2023) Eq. (10)). `tests/test_diffusion.py::test_eq10_scaling_validates_in_and_out_of_sample` checks this rule at 1000 K in three ways:

- For H-Ne, the rule applied to the measured pairs of the 2023 table reproduces the printed estimate of that table to 15%.
- For Kr-H and Xe-O, the rule reproduces the 1986 table, which is not a source of this library, within 0.3 in natural logarithm. This is the 30% uncertainty that the library gives to scaled pairs.
- For equal kinetic diameters, the rule reduces to the square root of the ratio of the summed inverse masses.

## Anchor type

Cross-check between published compilations. Sasaki & Nakazawa (1988) and Zahnle & Kasting (2023) are each compared with Zahnle & Kasting (1986). The measured values in all three go back to Marrero & Mason (1972), so the check covers transcription and units, not the measurements themselves.

Date of last comparison against the sources: 2026-08-20.

[^cite-sasaki1988]: S. Sasaki, K. Nakazawa, *[Origin of isotopic fractionation of terrestrial Xe: hydrodynamic fractionation during escape of the primordial H₂-He atmosphere](https://doi.org/10.1016/0012-821x(88)90120-3)*, Earth and Planetary Science Letters, 89, 323-334, 1988. [SciX](https://scixplorer.org/abs/1988E%26PSL..89..323S/abstract).
[^cite-zahnle1986]: K. J. Zahnle, J. F. Kasting, *[Mass fractionation during transonic escape and implications for loss of water from Mars and Venus](https://doi.org/10.1016/0019-1035(86)90051-5)*, Icarus, 68, 462-480, 1986. [SciX](https://scixplorer.org/abs/1986Icar...68..462Z/abstract).
[^cite-zahnle2023]: K. J. Zahnle, J. F. Kasting, *[Elemental and isotopic fractionation as fossils of water escape from Venus](https://doi.org/10.1016/j.gca.2023.09.023)*, Geochimica et Cosmochimica Acta, 361, 228-244, 2023. [SciX](https://scixplorer.org/abs/2023GeCoA.361..228Z/abstract).
[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).
