# Validation: `src/zephyrus/energy.py`

## What this page checks

This page checks the [energy limit](../Explanations/regimes/energy_limit.md) of boil-off and of the transfer through L1, the inner Lagrange point between planet and star. The limit is the largest rate that star and interior can pay for. Validation means that a test runs the code on a case with a known right answer and checks the result within a stated tolerance. If the limit is wrong, a young planet loses its atmosphere at the wrong time. The first 2 cases check the limit on a circular orbit, against its closed form and against a published model. The next 2 check the mean over an eccentric orbit, and the last one checks a planet without the tide of its star. Each case says why it exists, what it tests, how we know the right answer and how to read its plot.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_energy.py::test_the_rate_is_the_smaller_of_gas_flow_and_first_law` | First law of a steady flow with the potential of Erkaev et al. (2007)[^cite-erkaev2007], Eqs. (14) and (17) | Both rates over 8 decades of starlight, to a relative 1e-6. |
| `tests/test_energy.py::test_the_starlight_limit_follows_the_run_of_tang_2024` | Tang et al. (2024)[^cite-tang2024], Figs. 5 and 7 | The limit from the starlight alone, for 7 gas fractions of a sub-Neptune without a tide, to 5%. |
| `tests/test_energy.py::test_eccentric_boiloff_follows_a_direct_sum_over_time` | First law at 3600 equal time steps from Kepler's equation | Boil-off of 2 planets at 8 eccentricities up to 0.6, to a relative 1e-9 or 1e-4. |
| `tests/test_energy.py::test_a_small_eccentricity_changes_the_loss_with_its_square` | Series of the orbit mean for a small eccentricity | Boil-off of cold gas at 6 eccentricities from 0.001 to 0.3. |
| `tests/test_energy.py::test_the_loss_without_a_tide_does_not_change_with_the_distance` | First law with an infinite Hill radius | Boil-off at 12 distances from 0.006 to 1 au under the same light, to a relative 1e-6. |

## The rate is the smaller of the gas flow and the first law

**Why this check exists.** A wrong area for the starlight, a wrong sign of the heat of the gas, or a limit that is not applied to one of the 2 rates changes how long a young planet keeps its gas.

**What it tests.** 2 hydrogen planets lose gas, one by boil-off and one through L1. The heat capacity is the same at each level. The test changes only the flux of the star, from 1 to 10$^8$ W m$^{-2}$, and compares the dispatched rate with the smaller of 2 values: the rate of the gas alone and the closed form.

**How we know the right answer.** With a constant heat capacity $c_p$ the heat of the gas is $c_p (T_\mathrm{surf} - T_\mathrm{out})$, with $c_p$ in J kg$^{-1}$ K$^{-1}$ and the temperatures of surface and outflow in K. The energy that 1 kg needs can then be written down by hand. The radius of the starlight disc is the root of a cubic equation, which the test solves with a polynomial solver. The code uses a bracketing search instead.

**Why it matters.** This limit sets the loss rate of each young planet whose gas could flow out faster than star and interior can lift it.

![Mass-loss rate of 2 hydrogen planets against the flux of the star](../assets/validation/energy_limit_closed_form.svg#only-light){ width="80%" }
![Mass-loss rate of 2 hydrogen planets against the flux of the star](../assets/validation/energy_limit_closed_form_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the flux of the star in W m$^{-2}$, and the y-axis the mass-loss rate in kg s$^{-1}$. Solid lines are the first law. Dashed lines are the rate of the gas alone. Points are the dispatcher. At low flux the interior pays, so the solid lines are flat. At higher flux the star pays, and they rise with the flux. A pass means that each point lies on the lower one of its 2 lines, to 1 part in a million.

**Known limit.** Both sides take the same outflow temperature and the same lowest level. A wrong outflow temperature moves both, so this case does not find it. Both planets are on a circular orbit. [Another case](#the-loss-on-an-eccentric-orbit-is-the-mean-in-time) checks boil-off on eccentric orbits. `tests/test_energy.py` checks the L1 transfer on eccentric orbits against 64 circular orbits, and on columns that cool or warm above the launch level, without a plot.

??? info "Test details"
    - Reference: first law of a steady flow, with the potential of Erkaev et al. (2007), Eqs. (14) and (17).
    - Tolerance: relative 1e-6. Where the star pays, 5 wrong rules must miss by more than 5%: a disc of the Hill radius, a disc of the planet radius, a quarter of the flux, a gas that keeps its heat, and a gas that leaves at rest.
    - Test id: `tests/test_energy.py::test_the_rate_is_the_smaller_of_gas_flow_and_first_law`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 24 December 2026.

## The starlight limit follows a published run

**Why this check exists.** The closed form uses our own choice for the disc of the starlight. A disc that is too large gives the gas too much power.

**What it tests.** Tang et al. (2024) follow a planet with a thick hydrogen and helium envelope at 100 times the flux of the Earth. We take their 3.6 Earth masses as the mass below the envelope. In one of their runs the starlight alone limits the loss. The test gives the code the same planet at 7 gas fractions, from 1.3 to 4.7%, without interior heat. It compares the limit with the rate of their run at the same gas fraction. The test switches the tide of the star off (`tidal=False`). The paper has no tide, and the last form of its Eq. (19) (p. 12 of the arXiv version) gives 1 kg of gas the need $G M_\mathrm{p} / R$, the climb out of the whole gravity well. Its exact form ends at the sonic point and adds the speed; the paper drops both terms as small.

**How we know the right answer.** The numbers come from Figs. 5 and 7 of the paper. We read the curves 2 times, each time with a separate calibration of the axes, and the reads agree within 0.3%. The energy that 1 kg needs is the ratio of 2 curves of their run without a limit, the power for the loss and the loss rate. By their Eq. (19) it is $G M_\mathrm{p} / R$ at the top $R$ of the convective part. The test gives the gas the heat that lifts it to this $R$. The rate comes from another run, the one with the starlight limit.

**Why it matters.** The case ties the choice of the disc to a model that follows the whole envelope over time.

![Starlight-limited mass-loss rate against the gas fraction](../assets/validation/energy_limit_tang2024.svg#only-light){ width="80%" }
![Starlight-limited mass-loss rate against the gas fraction](../assets/validation/energy_limit_tang2024_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the mass of gas in percent of the planet mass, and the y-axis the mass-loss rate in kg s$^{-1}$. The solid line is the run of Tang et al. with the starlight limit, and the points are the code. The code divided by the paper gives 0.980, 0.978, 0.988, 0.990, 0.971, 1.035 and 0.990, from the largest to the smallest gas fraction. The dashed line is a larger disc, where the starlight reaches an optical depth of 10. The dotted line is their run without a limit. A pass means that each point lies within 5% of the solid line.

**Known limit.** The energy per kg and the rate come from 2 runs, and the test sets the heat of the gas from the first one. So the case does not test if the code finds the right disc from the temperatures of 1 planet. It checks the starlight part only. Tang et al. also have a limit from the interior and apply the smaller one, while the code adds both powers, which can be [much too high](../Explanations/regimes/energy_limit.md#what-the-limit-gets-wrong) for such a planet. Eq. (19) leaves out the speed of the gas, which the code counts; this lowers the code by 2 to 4%. With the tide of a star of 1 solar mass at 0.1 au the code gives 16 to 29% more than the paper, because the tide makes the climb shorter. The paper does not say for these 2 figures if the 3.6 Earth masses contain the envelope.

??? info "Test details"
    - Reference: Tang et al. (2024), Figs. 5 and 7, in `tests/validation/data/tang2024_fig5_fig7.csv`.
    - Tolerance: relative 5%. The disc at an optical depth of 10 and the tide at 0.1 au must miss by more than 15%, and the rate without a limit by more than 50%.
    - Test id: `tests/test_energy.py::test_the_starlight_limit_follows_the_run_of_tang_2024`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 24 December 2026.

## The loss on an eccentric orbit is the mean in time

**Why this check exists.** On an eccentric orbit both the starlight and the climb change with the distance to the star. A code that averages them separately, or that gives each phase the same weight, returns a wrong loss for each planet that is not on a circular orbit.

**What it tests.** 2 planets of 0.8 Earth masses and 1 Earth radius boil off. They orbit a star of 0.5 solar masses, and their Hill radius is 5 planet radii at the semi-major axis. The mean starlight is 5 × 10$^4$ W m$^{-2}$, and the interior gives 1000 W m$^{-2}$. The surface of the cool one is at 1500 K, and star and interior limit its loss on the whole orbit. The surface of the hot one is at 2500 K. If its orbit is eccentric enough, the heat of its gas pays for the whole climb near periapsis, the point closest to the star. The test changes the eccentricity from 0 to 0.6 at the same mean light.

**How we know the right answer.** We follow the planet in time. The test divides the orbit into 3600 equal time steps and finds the position at each one from Kepler's equation. The first law then gives the loss at that distance, and the mean of the 3600 values is the reference. The code takes another way: it finds the point of the orbit where the limit starts to act, if there is one, and integrates the limit over the rest.

**Why it matters.** The dispatcher returns 1 rate per call, and a model that evolves a planet multiplies it with a time step of many orbits. This rate must be the mean over the orbit.

![Loss along 1 orbit, and mean loss against the eccentricity](../assets/validation/energy_limit_orbit_mean.svg#only-light){ width="100%" }
![Loss along 1 orbit, and mean loss against the eccentricity](../assets/validation/energy_limit_orbit_mean_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Red is the hot planet, and black (white in dark mode) the cool one. Both y-axes are the mass-loss rate in kg s$^{-1}$. The left panel shows the loss along 1 orbit at an eccentricity of 0.6, with periapsis at both ends; on the flat red parts the gas alone sets the rate. The right panel shows the mean over the orbit against the eccentricity: solid lines are the sum in time, and points are the code. Dashed lines are a wrong rule with 1 limit per orbit, from the mean light and the Hill radius at periapsis. A pass means that each point lies on its solid line.

**Known limit.** The reference takes each time step as a steady flow, as the code does. So this case does not test if the gas can follow the light along the orbit ([what the limit gets wrong](../Explanations/regimes/energy_limit.md#what-the-limit-gets-wrong)).

??? info "Test details"
    - Reference: first law of a steady flow at 3600 equal time steps, with the separation from Kepler's equation.
    - Tolerance: relative 1e-9 if the limit holds on the whole orbit. If it starts to act between 2 time steps, the tolerance is 1e-4, because the sum is then accurate to about 2 parts in 100 000. At an eccentricity of 0.6 the rule with 1 limit per orbit must give over 3 times the loss.
    - Test id: `tests/test_energy.py::test_eccentric_boiloff_follows_a_direct_sum_over_time`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 26 December 2026.

## A small eccentricity changes the loss with its square

**Why this check exists.** An almost circular orbit must lose almost as much gas as a circular one. A code that takes the climb from periapsis but the light from the whole orbit gives too large a change.

**What it tests.** A planet of 0.8 Earth masses boils off, on orbits with an eccentricity $e$ from 0.001 to 0.3 and the same mean light. Its surface is as cold as the outflow, so the gas gives off no heat, and the interior gives none. The test looks at the loss divided by the loss on the circular orbit, minus 1.

**How we know the right answer.** This follows from a series by hand. Without heat of the gas and of the interior, the loss is proportional to the light divided by the energy per kg. Its mean over the orbit has no term with $e$, because a planet that comes closer on one side goes farther away on the other side. The first term is $A_2 e^2$:

$$
A_1 = \frac{3x\,(1 - x^2)}{2D}, \qquad A_2 = A_1 + \frac{A_1^2}{2} - \frac{3x^3}{4D}, \qquad D = 1 - \frac{3x}{2} + \frac{x^3}{2} + \frac{R_\mathrm{p} c_\mathrm{s}^2}{2 G M_\mathrm{p}}
$$

Here $x = 0.2$ is the planet radius $R_\mathrm{p}$ over the Hill radius at the semi-major axis, $c_\mathrm{s}$ the sound speed of the outflow, $M_\mathrm{p}$ the planet mass and $G$ the gravitational constant. $D$ is the energy per kg divided by $G M_\mathrm{p} / R_\mathrm{p}$, and $A_1 e$ is the first term of the wrong rule in the plot. This gives $A_1 = 0.40$ and $A_2 = 0.47$. The series holds at the same mean light. If the star and the semi-major axis stay the same instead, the mean light grows as $1 + e^2/2$, and the first term is $(A_2 + 1/2)\, e^2$.

**Why it matters.** Many close planets have a small eccentricity. Their loss must not depend on it by more than the physics says.

![Change of the loss with the eccentricity](../assets/validation/energy_limit_small_eccentricity.svg#only-light){ width="80%" }
![Change of the loss with the eccentricity](../assets/validation/energy_limit_small_eccentricity_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the eccentricity, and the y-axis the loss over the loss on the circular orbit, minus 1. Both axes are logarithmic, so a square is a line with the slope 2. The solid line is $A_2 e^2$, and the points are the code. The dashed line is the wrong rule with the mean light and the Hill radius at periapsis. It has the slope 1 and starts as $A_1 e$. A pass means that the points lie on the solid line; at 0.3 the next term of the series is visible.

**Known limit.** The gas is cold and the interior gives no heat. The case with heat is the one [above](#the-loss-on-an-eccentric-orbit-is-the-mean-in-time).

??? info "Test details"
    - Reference: series of the mean over a Kepler orbit, with the potential of Erkaev et al. (2007), Eqs. (14) and (17).
    - Tolerance: relative $3 e^2$ plus 1e-6 on the change of the loss, for the next term of the series. Up to $e = 0.03$ the wrong rule must give over 25 times the change.
    - Test id: `tests/test_energy.py::test_a_small_eccentricity_changes_the_loss_with_its_square`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 26 December 2026.

## The loss without a tide does not depend on the distance

**Why this check exists.** With `tidal = False` the pull of the star no longer helps to lift the gas of boil-off. The Hill radius is an effect of this pull. A code that still uses it gives 2 different answers for the same planet under the same light.

**What it tests.** A planet of 0.8 Earth masses gets the same light at 12 distances from a star of 1 solar mass, from 0.006 to 1 au. The test runs it without and with the tide.

**How we know the right answer.** Without the star, the gas climbs out of the whole gravity well. The energy per kg is then $G M_\mathrm{p} / R_\mathrm{p}$ plus the energy of the speed minus the heat of the gas. The disc of the starlight ends where this heat is used up. No distance to the star is in these equations.

**Why it matters.** A user who switches the tide off wants to see its effect. A leftover of the tide in the reference run hides a part of it.

![Mass-loss rate against the distance to the star at the same light](../assets/validation/energy_limit_no_tide.svg#only-light){ width="80%" }
![Mass-loss rate against the distance to the star at the same light](../assets/validation/energy_limit_no_tide_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the distance to the star in au, and the y-axis the mass-loss rate in kg s$^{-1}$. A pass means that all points, the code without a tide, lie on the flat solid line, the first law. The squares are the code with the tide: close to the star the climb is short and the gas alone sets the rate. Far from the star the tide fades, and at 1 au the 2 rates differ by 2%. The dashed line is a wrong rule, where the disc of the starlight ends at the Hill radius. It gives 6 times less at 0.006 au.

**Known limit.** Both sides take the same light at each distance. A real planet gets more light closer to its star. The case covers boil-off only: the rate of the transfer through L1 without the limit always uses the pull of the star, so it still depends on the distance.

??? info "Test details"
    - Reference: first law of a steady flow with an infinite Hill radius.
    - Tolerance: relative 1e-6, also at an eccentricity of 0.5. With the tide the loss must fall with the distance and end within 3% of the line. The wrong disc must give less than 0.17 times the loss at 0.006 au.
    - Test id: `tests/test_energy.py::test_the_loss_without_a_tide_does_not_change_with_the_distance`
    - Command: `pytest -m reference_pinned tests/test_energy.py --validation-plots`
    - Last compared: 26 December 2026.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).
