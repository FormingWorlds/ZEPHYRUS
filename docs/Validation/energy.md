# Validation: `src/zephyrus/energy.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the [power limit](../Explanations/regimes/boiloff.md#the-power-limit) of boil-off and of the transfer through L1.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_energy.py::test_the_rate_is_the_smaller_of_gas_flow_and_energy_balance` | Closed form: energy balance of a steady flow with the potential of Erkaev et al. (2007)[^cite-erkaev2007], Eqs. (14) and (17) | A planet that boils off and one that loses gas through L1, over 8 decades of starlight: the rate is the smaller of the gas flow and the closed form, to a relative 1e-6. Where the star pays, a disc of the Hill radius or of the planet radius, a quarter of the flux, a gas that keeps its heat and a gas that leaves at rest each miss by more than 5%. |
| `tests/test_energy.py::test_the_starlight_limit_follows_the_run_of_tang_2024` | Tang et al. (2024)[^cite-tang2024], Figs. 5 and 7 | The limit from the starlight alone follows their run with a starlight limit at 7 gas fractions from 1.3 to 4.7%, to a relative 5%. The disc at an optical depth of 10 and the tide at 0.1 au miss by more than 15%, and the rate without a limit by more than 50%. |

## Notes

Both sides of the closed form take the same outflow temperature and the same lowest level, so this case does not find a wrong one. In the case of Tang et al. the need per kg comes from their run without a limit, so it checks the area of the disc and the starlight, not the heat of the gas. They have no tide, and their Eq. (19) leaves out the speed of the gas, which lowers the code by 2 to 4%. The curves are read from their figures 2 times, and the reads agree within 0.3% (`tests/validation/data/tang2024_fig5_fig7.csv`).

## Anchor type

Closed form plus published model run.

Date of last comparison against the sources: 2026-12-27.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).
