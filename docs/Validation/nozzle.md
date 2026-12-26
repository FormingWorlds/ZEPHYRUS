# Validation: the transfer through L1

## What this page checks

This page covers the rate at which a planet loses gas to its star through L1, the inner Lagrange point (`zephyrus.nozzle`). Validation means that we run the code on a case with a known answer, such as a published rate or coefficient or an exact numerical potential. For the eccentric orbit the answer is an integral over circular orbits, which uses the rate of the code. If this part were wrong, the mass-loss rate of a planet close to its star would be wrong. The table lists the tests with the `reference_pinned` marker. The eccentric orbit then has a full case with a plot, and the Notes give the limits of the other checks.

## The checks at a glance

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_nozzle.py::test_table2_deep_launch_planets_reproduce_published_rates` | Jackson et al. (2017)[^cite-jackson2017], Table 2 (Kepler-21 b, CoRoT-24 b, WASP-47 e, 55 Cnc e) with their Section 3 input prescriptions | The full closed form (their Eqs. (3), (10), (13), and (14) plus the Eggleton lobe radius) reproduces the four printed rates whose launch level sits below 0.4 Roche lobe radii, to 0.4, 2.1, 3.5, and 5.0%, asserted at 6%. |
| `tests/test_nozzle.py::test_lobe_filling_binaries_land_on_figure5` | Jackson et al. (2017) Figure 5 and Table 1 (Ritter 1988[^cite-ritter1988] Table A1 binaries, 0.8 solar-mass accretor) | The saturated lobe-filling limit lands 4.1 and 8.0% below values read off the printed solid curve at two donor masses, asserted at 30% to cover the figure read. This anchors the prefactor of the boundary value used at and beyond lobe contact. The barrier is switched off by construction there and is not exercised. |
| `tests/test_nozzle.py::test_curvature_equal_mass_value` | Jackson et al. (2017) Eq. (10) with $b_1 = 2 \cdot 3^{2/3}$, and the printed equal-mass value A(1) = 8 | The fit returns the printed equal-mass value without fit error and carries the second-order small-$q$ coefficient $2 \cdot 3^{2/3}$, which the exact root of their Eq. (7) confirms. |
| `tests/test_nozzle.py::test_potential_at_lobe_matches_numerical_l1` | The exact corotating Roche potential, L1 solved numerically on the star-planet axis | The escape barrier built from the Eq. (14) volume-averaged potential at the Eggleton lobe radius agrees with the exact one to 0.17% at a planetary mass ratio and a deep launch level, asserted at 0.5%. |
| `tests/test_nozzle_orbit.py::test_the_mean_over_the_orbit_replaces_a_sum_over_phases` | Integral over circular orbits at all separations | The L1 rate of 11 planets at 8 eccentricities up to 0.8, to 1%. |

## The transfer on an eccentric orbit is the mean in time

**Why this check exists.** On an eccentric orbit the transfer through L1 often opens near periapsis, the point closest to the star, and closes again farther out. A sum over a fixed number of orbital phases counts whole phases at these 2 points. If the open part is short, the sum is wrong by up to tens of percent.

**What it tests.** 11 planets of 0.5 to 9 Earth masses have an atmosphere of hydrogen or steam. They orbit stars of 0.1 to 1.3 solar masses. The test changes the eccentricity from 0.02 to 0.8 and keeps the mean starlight by changing the semi-major axis. 10 planets are cases from a random set where a sum over 64 phases is wrong by over 5%. In the 11th, the limit from star and interior starts to act just before the transfer closes. The rate of the code must lie within 1% of the reference.

**How we know the right answer.** A planet on a circular orbit has the same rate at all times, so no mean is needed. The test takes this rate at about 2000 distances between periapsis and apoapsis. It finds the points where the rate jumps to 0 and integrates over the parts between them, with the time that the planet spends at each distance from Kepler's equation. The rule of the code is another one, with other nodes and far fewer of them.

**Why it matters.** The dispatcher returns 1 rate per call, and a model that evolves a planet multiplies it with a time step of many orbits. An error of 20% in this rate is an error of 20% in the lost gas.

![Error of the L1 rate against the eccentricity](../assets/validation/nozzle_orbit_mean.svg#only-light){ width="80%" }
![Error of the L1 rate against the eccentricity](../assets/validation/nozzle_orbit_mean_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the eccentricity and the y-axis the error of the L1 rate relative to the reference, both logarithmic. Red circles are the code. Squares are a sum over 64 phases with the same formula for the rate. The squares sit a little left of their eccentricity and the circles a little right. Errors below 10$^{-6}$ are drawn at 10$^{-6}$, and a case without gas through L1 has no point. A pass means that all circles lie below the dashed 1% line, while the squares of 10 planets reach above 5%.

**Known limit.** The reference takes the rate at each distance from the code. So this case tests the mean and not the rate itself. The 4 other tests in the table above check the closed form and its parts, without an orbit mean or the energy limit. This case ends at an eccentricity of 0.8. It also does not check the reported limit, `rate_limit_kg_s`. Other tests of the same file check this limit on chosen hard states:

- a narrow peak of the limit at periapsis: `test_a_narrow_peak_of_the_limit_at_periapsis_counts`
- a Hill radius that equals the surface radius at a point of the orbit: `test_a_hill_radius_below_the_surface_bends_the_limit`
- a limit that does not act: `test_an_idle_limit_is_the_loss_at_which_it_starts_to_act`

??? info "Test details"
    - Reference: integral over the eccentric anomaly with 4 Gauss-Legendre nodes in each of 400 intervals, split where the transfer opens or closes.
    - Tolerance: relative 1e-2. The sum over 64 phases must be wrong by over 5% for 10 of the 11 planets.
    - Test id: `tests/test_nozzle_orbit.py::test_the_mean_over_the_orbit_replaces_a_sum_over_phases`
    - Command: `pytest -m reference_pinned tests/test_nozzle_orbit.py --validation-plots`
    - Last compared: 27 December 2026.

## Notes

**What the Table 2 pin covers, and what it does not.** Their Table 2 lists twenty-one objects. Four are pinned, and they are every row whose launch level sits below 0.4 Roche lobe radii. The other seventeen are not reproduced by this implementation, running from a factor 1.04 to 3.9e6 below the published rates, and the shortfall is monotone in launch depth rather than scattered. Two effects account for it, neither of which is a transcription question:

- The photospheric radius convention. Their Appendix converts a measured transit radius to the volume-equivalent radius of the distorted equipotential, and this implementation omits that conversion because its input is a one-dimensional profile radius rather than an observed one. The rate is exponential in the launch radius, with $\mathrm{d}\ln\dot{M}/\mathrm{d}\ln r_\mathrm{ph} = G M_\mathrm{p}/(r_\mathrm{ph} v_\mathrm{th}^2)$ running from 9.7 to 276 across their table, so the shift needed to close each gap is only 2.2 to 5.2% in radius. On the four confirmed near-lobe hot Jupiters that requirement matches the 2.6 to 3.7% the conversion produces, and their published post-conversion residuals of 1.43 to 1.69 are consistent with it.
- Assumed masses. Their six Kepler candidate rows carry $M_\mathrm{p} = 1\,M_\mathrm{Jup}$ by assumption rather than measurement, and need 3.8 to 5.2% in radius, which no radius conversion supplies. PTFO8-8695 is a third case: the paper states they assumed it just fills its lobe, so their density sits at the lobe radius rather than at the planet radius.

Replacing the Eq. (14) potential with the exact numerically solved L1 potential moves five of the twenty-one rows inside a factor of two to seven, so the potential approximation is a minor part of the shortfall and the radius convention is the dominant one.

**Where the potential approximation holds.** The 0.17% barrier agreement above is measured at a launch level of 0.21 lobe radii. Holding that depth, the agreement stays under 0.5% across every mass ratio from $10^{-7}$ to $10^{-2}$. Holding the mass ratio and varying the depth instead, it passes 0.5% near 0.42 lobe radii and reaches 16% at 0.95, which is why the Table 2 pin stops where it does. A quantity worth not quoting: the same comparison expressed against the total potential agrees to $4 \times 10^{-6}$, but the star's constant term is 99.94% of that total and cancels in the barrier, so a tolerance on it constrains the part Eq. (14) actually computes only to about 16% of itself.

**A correction to the primary, recorded where it is used.** Their Section 2.1 prints the small-mass-ratio asymptotic $A \approx 4 + 3 (M_\mathrm{d}/3M_\mathrm{a})^{1/3}$, whose coefficient is $3^{2/3}$. The Eq. (10) fit uses $b_1 = 2 \cdot 3^{2/3}$, twice that. Solving their Eq. (7) at the exact numerical L1 root gives $(A-4)/q^{1/3} \to 4.1602 = 2 \cdot 3^{2/3}$ as $q \to 0$, so the fit is right and the printed in-text asymptotic understates the coefficient by half. The implementation follows the fit.

**A caveat on the Figure 5 anchor.** Its two states are constructed by inverting the Eggleton fit at the printed launch radius, which places them on the saturation boundary by construction: perturbing the separation by 0.1% drops the rate by factors of 71 and 2786. The 30% window is therefore slack on the prefactor (density, sound speed, nozzle area) and tests the barrier not at all. One of the two rows returns `saturated = False`, because the round-trip lands the launch level one unit in the last place inside the lobe. The rate agrees with the boundary value to three parts in $10^{12}$ either way.

**A radius convention the tolerance does not cover.** The pinned rows use the equatorial Jupiter radius, 7.1492e7 m. Switching to the volumetric mean, 6.9911e7 m, moves CoRoT-24 b from 0.979 to 0.631 of the published rate. The convention is stated here rather than absorbed into the tolerance.

## Anchor type

Published benchmark (model rates and printed coefficients), an exact-geometry cross-check, and for the orbit mean an integral over circular orbits of the code.

Date of last comparison against the published sources: 2026-09-02.

[^cite-jackson2017]: B. Jackson, P. Arras, K. Penev, S. Peacock, P. Marchant, *[A New Model of Roche Lobe Overflow for Short-period Gaseous Planets and Binary Stars](https://doi.org/10.3847/1538-4357/835/2/145)*, The Astrophysical Journal, 835, 145, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...835..145J/abstract).
[^cite-ritter1988]: H. Ritter, *Turning on and off mass transfer in cataclysmic binaries*, Astronomy & Astrophysics, 202, 93-100, 1988. [SciX](https://scixplorer.org/abs/1988A%26A...202...93R/abstract).
