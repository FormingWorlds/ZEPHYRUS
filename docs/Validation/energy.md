# Validation: `src/zephyrus/energy.py`

## What this page checks

This page checks the [power limit](../Explanations/regimes/boiloff.md#the-power-limit) of boil-off and of the transfer through L1, the inner Lagrange point between planet and star. The limit is the largest rate that star and interior can pay for. Validation means that a test runs the code on a case with a known right answer and checks the result within a stated tolerance. If the limit is wrong, a young planet loses its atmosphere at the wrong time. The 2 cases check the limit on a circular orbit, against its closed form and against a published model. Each case says why it exists, what it tests, how we know the right answer and how to read its plot.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_energy.py::test_the_rate_is_the_smaller_of_gas_flow_and_energy_balance` | Energy balance of a steady flow with the potential of Erkaev et al. (2007)[^cite-erkaev2007], Eqs. (14) and (17) | Both rates over 8 decades of starlight, to a relative 1e-6. |
| `tests/test_energy.py::test_the_starlight_limit_follows_the_run_of_tang_2024` | Tang et al. (2024)[^cite-tang2024], Figs. 5 and 7 | The limit from the starlight alone, for 7 gas fractions of a sub-Neptune without a tide, to 5%. |

## The rate is the smaller of the gas flow and the energy balance

**Why this check exists.** A wrong area for the starlight, a wrong sign of the heat of the gas, or a limit that is not applied to one of the 2 rates changes how long a young planet keeps its gas.

**What it tests.** 2 hydrogen planets lose gas, one by boil-off and one through L1. The heat capacity is the same at each level. The test changes only the flux of the star, from 1 to 10$^8$ W m$^{-2}$, and compares the dispatched rate with the smaller of 2 values: the rate of the gas alone and the closed form.

**How we know the right answer.** With a constant heat capacity $c_p$ the heat of the gas is $c_p (T_\mathrm{surf} - T_\mathrm{out})$, with $c_p$ in J kg$^{-1}$ K$^{-1}$ and the temperatures of surface and outflow in K. The energy that 1 kg needs can then be written down by hand. The radius of the starlight disc is the root of a cubic equation, which the test solves with a polynomial solver. The code uses a bracketing search instead.

**Why it matters.** This limit sets the loss rate of each young planet whose gas could flow out faster than star and interior can lift it.

![Mass-loss rate of 2 hydrogen planets against the flux of the star](../assets/validation/power_limit_closed_form.svg#only-light){ width="80%" }
![Mass-loss rate of 2 hydrogen planets against the flux of the star](../assets/validation/power_limit_closed_form_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the flux of the star in W m$^{-2}$, and the y-axis the mass-loss rate in kg s$^{-1}$. Solid lines are the energy balance. Dashed lines are the rate of the gas alone. Points are the dispatcher. At low flux the interior pays, so the solid lines are flat. At higher flux the star pays, and they rise with the flux. A pass means that each point lies on the lower one of its 2 lines, to 1 part in a million.

**Known limit.** Both sides take the same outflow temperature and the same lowest level. A wrong outflow temperature moves both, so this case does not find it. Both planets are on a circular orbit. `tests/test_energy.py` also checks boil-off on eccentric orbits against 4000 circular ones, the L1 transfer against 64, and the limit without the tide of the star.

??? info "Test details"
    - Reference: energy balance of a steady flow, with the potential of Erkaev et al. (2007), Eqs. (14) and (17).
    - Tolerance: relative 1e-6. Where the star pays, 5 wrong rules must miss by more than 5%: a disc of the Hill radius, a disc of the planet radius, a quarter of the flux, a gas that keeps its heat, and a gas that leaves at rest.
    - Test id: `tests/test_energy.py::test_the_rate_is_the_smaller_of_gas_flow_and_energy_balance`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 27 December 2026.

## The starlight limit follows a published run

**Why this check exists.** The closed form uses our own choice for the disc of the starlight. A disc that is too large gives the gas too much power.

**What it tests.** Tang et al. (2024) follow a planet with a thick hydrogen and helium envelope at 100 times the flux of the Earth. We take their 3.6 Earth masses as the mass below the envelope. In one of their runs the starlight alone limits the loss. The test gives the code the same planet at 7 gas fractions, from 1.3 to 4.7%, without interior heat. It compares the limit with the rate of their run at the same gas fraction. The test switches the tide of the star off (`tidal=False`). The paper has no tide, and the last form of its Eq. (19) (p. 12 of the arXiv version) gives 1 kg of gas the need $G M_\mathrm{p} / R$, the climb out of the whole gravity well. Its exact form ends at the sonic point and adds the speed; the paper drops both terms as small.

**How we know the right answer.** The numbers come from Figs. 5 and 7 of the paper. We read the curves 2 times, each time with a separate calibration of the axes, and the reads agree within 0.3%. The energy that 1 kg needs is the ratio of 2 curves of their run without a limit, the power for the loss and the loss rate. By their Eq. (19) it is $G M_\mathrm{p} / R$ at the top $R$ of the convective part. The test gives the gas the heat that lifts it to this $R$. The rate comes from another run, the one with the starlight limit.

**Why it matters.** The case ties the choice of the disc to a model that follows the whole envelope over time.

![Starlight-limited mass-loss rate against the gas fraction](../assets/validation/power_limit_tang2024.svg#only-light){ width="80%" }
![Starlight-limited mass-loss rate against the gas fraction](../assets/validation/power_limit_tang2024_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the mass of gas in percent of the planet mass, and the y-axis the mass-loss rate in kg s$^{-1}$. The solid line is the run of Tang et al. with the starlight limit, and the points are the code. The code divided by the paper gives 0.980, 0.978, 0.988, 0.990, 0.971, 1.035 and 0.990, from the largest to the smallest gas fraction. The dashed line is a larger disc, where the starlight reaches an optical depth of 10. The dotted line is their run without a limit. A pass means that each point lies within 5% of the solid line.

**Known limit.** The energy per kg and the rate come from 2 runs, and the test sets the heat of the gas from the first one. So the case does not test if the code finds the right disc from the temperatures of 1 planet. It checks the starlight part only. Tang et al. also have a limit from the interior and apply the smaller one, while the code adds both powers, which can be [much too high](../Explanations/regimes/boiloff.md#where-the-limit-is-too-high-or-too-low) for such a planet. Eq. (19) leaves out the speed of the gas, which the code counts; this lowers the code by 2 to 4%. With the tide of a star of 1 solar mass at 0.1 au the code gives 16 to 29% more than the paper, because the tide makes the climb shorter. The paper does not say for these 2 figures if the 3.6 Earth masses contain the envelope.

??? info "Test details"
    - Reference: Tang et al. (2024), Figs. 5 and 7, in `tests/validation/data/tang2024_fig5_fig7.csv`.
    - Tolerance: relative 5%. The disc at an optical depth of 10 and the tide at 0.1 au must miss by more than 15%, and the rate without a limit by more than 50%.
    - Test id: `tests/test_energy.py::test_the_starlight_limit_follows_the_run_of_tang_2024`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 27 December 2026.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).
