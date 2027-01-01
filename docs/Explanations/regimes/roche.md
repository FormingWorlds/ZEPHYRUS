# Roche overflow

A planet close to its star sits inside a Roche lobe, the region where its own gravity holds gas against the star's tidal field. The lobe touches the lobe of the star at the inner Lagrange point L1, the saddle of the combined potential on the line between the two bodies. Gas that reaches L1 can flow to the star through the narrow cross section of the saddle, the L1 nozzle. The label `roche_overflow` has two readings:

- **A transfer rate.** The flow through L1 is the fifth candidate of the dispatcher. When it is admitted and is the largest rate, it is dispatched with the label `roche_overflow`.
- **A rename.** After the rate is chosen, the Roche screen tests whether the flow of the winning branch reaches beyond the Hill radius. If it does, the state is renamed `roche_overflow` and keeps its rate.

`diagnostics['roche']['rate_branch']` says which reading applies. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The transfer through L1

The rate is that of Jackson et al. (2017)[^cite-jackson2017], in the mass-transfer tradition of Ritter (1988)[^cite-ritter1988], rebuilt to hold at planetary mass ratios. In their reading, Roche-lobe overflow and evaporative escape are one unbound hydrodynamic outflow seen at two separations, distinguished by whether the photosphere nearly coincides with the lobe.

**The launch level.** The flow starts at a level with radius $R_\mathrm{launch}$, pressure $P_\mathrm{launch}$, and density $\rho_\mathrm{launch}$. The setting `nozzle_temperature` chooses the level and the temperature of the gas above it:

- `'photospheric'` (default): the photospheric working level, as in the source. Above it the gas follows the temperature and the mean particle mass of the profile, and keeps those of the top level beyond the profile.
- `'wind'`: the wind base, at the pressure $P_\mathrm{base}$, before any move to the Hill radius. The gas has the wind's temperature $T_\mathrm{w}$ and mean mass $\mu_\mathrm{w} m_\mathrm{p}$ from there to L1.

**The geometry.** At an orbital separation $d$, with mass ratio $q = M_\mathrm{p}/M_\star$,

$$v_\mathrm{th} = \sqrt{\frac{k_\mathrm{B} T_\mathrm{L1}}{\mu_\mathrm{L1}}}, \qquad \Omega^2 = \frac{G (M_\mathrm{p} + M_\star)}{d^3}, \qquad A(q) = 4 + \frac{b_1}{b_2 + q^{1/3} + q^{-1/3}} \tag{1}$$

where $v_\mathrm{th}$ is the isothermal sound speed of the gas at L1, with the temperature $T_\mathrm{L1}$ and the mean particle mass $\mu_\mathrm{L1}$ found below, $\Omega$ the orbital frequency, and $A$ the dimensionless curvature of the potential at L1 in the fit of their Eq. (10), with $b_1 = 2 \cdot 3^{2/3}$ and $b_2 = b_1/4 - 2$, accurate to 0.3% for all mass ratios. The lobe is the Eggleton (1983)[^cite-eggleton1983] volume-equivalent radius as printed in their Section 2.1,

$$R_\mathrm{lobe} \;=\; d\, \frac{0.49\, q^{2/3}}{0.6\, q^{2/3} + \ln(1 + q^{1/3})} \tag{2}$$

**The barrier.** The barrier is the difference between two values of their volume-averaged Roche potential, their Eq. (14), written $\Psi$ here (they write $\Phi$):

$$\begin{aligned} \Psi(r) \;=\;& -\left(\frac{G M_\star}{d} + \frac{G M_\star^2}{2 d (M_\mathrm{p} + M_\star)}\right) \\ &- \frac{G M_\mathrm{p}}{r}\Bigg[1 + \frac{M_\mathrm{p} + M_\star}{3 M_\mathrm{p}} \left(\frac{r}{d}\right)^3 \\ &\qquad + \frac{4}{45}\, \frac{(M_\mathrm{p} + M_\star)^2 + 9 M_\star^2 + 3 M_\star (M_\mathrm{p} + M_\star)}{M_\mathrm{p}^2} \left(\frac{r}{d}\right)^6\Bigg] \end{aligned} \tag{3}$$

This is the potential of the equipotential enclosing the volume of a sphere of radius $r$, with $\Psi_\mathrm{L1} = \Psi(R_\mathrm{lobe})$ and $\Psi_\mathrm{launch} = \Psi(R_\mathrm{launch})$.

**The rate.** Hydrostatic balance gives the potential difference the gas climbs between two pressures, whatever the shape of the potential. The pressure at L1, $P_\mathrm{L1}$, is the one where that climb equals the barrier:

$$\Psi_\mathrm{L1} - \Psi_\mathrm{launch} \;=\; \int_{P_\mathrm{L1}}^{P_\mathrm{launch}} \frac{k_\mathrm{B} T}{\mu}\, \frac{\mathrm{d}P}{P}$$

The profile also gives $T_\mathrm{L1}$ and $\mu_\mathrm{L1}$ at that pressure. The gas accelerates from rest to the sound speed on the way, which lowers its density at L1 by the factor $e^{-1/2}$ (their Eqs. (11) to (13)). It crosses the elliptical nozzle that the curvature at L1 admits (their Eqs. (8) and (9)) at the sound speed. The transfer rate is

$$\dot{M}_\mathrm{L1}(d) \;=\; e^{-1/2}\, \frac{P_\mathrm{L1}}{v_\mathrm{th}^2}\, v_\mathrm{th}\; A_\mathrm{noz}, \qquad A_\mathrm{noz} = \frac{2\pi\, v_\mathrm{th}^2}{\Omega^2 \sqrt{A (A - 1)}} \tag{4}$$

with $A_\mathrm{noz}$ the nozzle area. For gas at one temperature, $P_\mathrm{L1} / v_\mathrm{th}^2 = \rho_\mathrm{launch} \exp[-(\Psi_\mathrm{L1} - \Psi_\mathrm{launch}) / v_\mathrm{th}^2]$ and Eq. (4) is Eq. (3) of the source. Koskinen et al. (2022)[^cite-koskinen2022] also take the density and the temperature at the Roche lobe from an atmosphere model in the Roche potential. Because the density at L1 follows the profile, the choice of launch level hardly matters inside the lobe ([measured below](#measured-behaviour)).

 The expansion behind Eq. (3) converges only inside the lobe, so a launch level at or beyond the lobe, $R_\mathrm{launch} \ge R_\mathrm{lobe}$, sets the barrier to zero, and the gas of the launch level crosses L1. That is their lobe-filling case (their Figure 5), flagged `nozzle_saturated`, and a lower bound on the transfer.

### Where the transfer applies

The rate is admitted at a point of the orbit only where two conditions hold.

**The sonic radius reaches L1.** The nozzle is the flow's narrowest point only where the isothermal sonic radius of the gas at L1 reaches L1, so that no spherical transonic wind fits inside the lobe:

$$R_\mathrm{s,L1} = \frac{G M_\mathrm{p}}{2\, v_\mathrm{th}^2} \;\ge\; R_\mathrm{L1}, \qquad R_\mathrm{L1} = d\left(\varepsilon - \frac{\varepsilon^2}{3} - \frac{\varepsilon^3}{9}\right), \qquad \varepsilon = \left(\frac{q}{3}\right)^{1/3} \tag{5}$$

with $R_\mathrm{L1}$ the small-mass-ratio expansion of the distance to L1, which is the Hill radius at leading order. Where the sonic radius sits inside it, the gas becomes supersonic in a spherical wind first, and the wind branches describe it. Jackson et al. draw the same comparison qualitatively in their Figure 9. Turning it into a criterion on the candidate is this module's choice.

**The gas at L1 is a fluid.** Eq. (5) alone holds for almost every cool, bound planet, whose sonic radius is enormous. The rate assumes collisional gas all the way to L1, so the density it implies there, $n_\mathrm{L1} = \dot{M}_\mathrm{L1} / (v_\mathrm{th} A_\mathrm{noz} \mu_\mathrm{L1})$, must make the gas a fluid on the nozzle's own scale. With `nozzle_temperature = 'wind'` the gas is ionised, and the mean mass per heavy particle, $\mu_+ m_\mathrm{p}$, replaces $\mu_\mathrm{L1}$ in this density, as in the [sonic-point density](collisionality.md#the-knudsen-number-at-the-sonic-point):

$$\mathrm{Kn}_\mathrm{L1} \;=\; \frac{1}{\sqrt{2}\, \sigma_\mathrm{C}\, n_\mathrm{L1}\, H_\mathrm{L1}} \;\le\; \mathrm{Kn}_\mathrm{c}, \qquad H_\mathrm{L1} = \sqrt{\frac{A_\mathrm{noz}}{2\pi}} \tag{6}$$

where $\sigma_\mathrm{C}$ is the mixture cross section of the [collisionality switch](collisionality.md) for the composition and the temperature of the gas at L1, $\mathrm{Kn}_\mathrm{c}$ is its threshold (`kn_crit`, without the hysteresis window), and $H_\mathrm{L1}$ is the geometric mean of the nozzle's two widths, since their Eqs. (8) and (9) give the area as $2\pi$ times their product. This is the sonic-point test of the collisionality switch moved to L1, which Jackson et al. do not state. A planet whose gas at L1 is collisionless keeps the label of its own branch.

### Energy

The closed form follows from the gas alone. Like the source, it assumes that the outflow does not change the temperature of the gas, and it does not model the heating that this needs. The [power limit](boiloff.md#the-power-limit) $\dot{M}_\mathrm{max}(d)$ is the largest rate that star and interior can pay for at the separation $d$. At each point of the orbit the dispatcher takes the smaller of this limit and Eq. (4). With `power_limit = False` it does not apply the limit. The density at L1 in Eq. (6) belongs to the smaller rate, so a transfer with little power can end as thin, collisionless gas. A nozzle win carries the flag `power_limited` if the limit lowers the rate on some part of the orbit.

### Boil-off or transfer

Both outflows draw on the same power, so the dispatcher first compares their gas flows, without the limit, and only the larger one competes, at its limited rate. If the limited rates were compared instead, the gas that is cheaper to lift would win, however little of it flows. The 2 limits differ, because the gas at L1 has its own temperature and speed and its own limit at each point of the orbit. The rate can therefore jump where the winner changes: for random hot planets, the limited rate of the transfer there is between 0.1 and 1.4 times the one of boil-off, and mostly the smaller one where the lower atmosphere is adiabatic.

On an eccentric orbit the transfer can be the larger flow near periapsis and boil-off the larger one on the rest of the orbit. If the limit lowers either of them somewhere, the dispatcher therefore makes this choice at each point of the orbit, and the rate is the mean in time of the flows that leave. It finds the points where the larger gas flow changes. Each outflow then has its own integral over its part of the orbit, [the one of boil-off](boiloff.md#the-power) and [the one of the transfer](#how-the-orbit-integral-is-calculated). The branch that carries more mass over the orbit gives the label, and the result carries the warnings of both.

This rate is never larger than the one without the limit, for which the 2 gas flows are compared as means over the orbit and only one of them leaves. The 2 rates can therefore be equal although `power_limited` is raised, for example where the limit acts far from the star only. Where this ceiling acts, the dispatched rate is below the mean in time of the flows that leave. It can never be below half of it, because the part of each outflow is at most its own mean without the limit. In a random sample of 4,233 orbits that both outflows share, the ceiling acts on 76, and it lowers the rate by up to 44%.

The [results reference](../../Reference/results.md) documents `power_lift_W` and `power_lift_full_orbit_W`, the lift power of the competed flow and of the closed form. The [limitations page](../limitations.md) lists the other conventions and omissions of this rate.

### The orbit average

The source treats a circular, synchronously rotating planet and has no eccentric formulation. Each point of the orbit is therefore evaluated with the circular formula at its own separation $d(E) = a (1 - e \cos E)$, $E$ being the eccentric anomaly, and the result is averaged in time, with Kepler's $\mathrm{d}t \propto (1 - e \cos E)\, \mathrm{d}E$, over the arc where the transfer applies:

$$\langle \dot{M}_\mathrm{L1} \rangle \;=\; \frac{1}{\pi} \int_0^\pi (1 - e \cos E)\; \chi(E)\; \min\!\left[\dot{M}_\mathrm{L1}(d),\, \dot{M}_\mathrm{max}(d)\right] \mathrm{d}E \tag{7}$$

Here $\dot{M}_\mathrm{L1}$ is Eq. (4) and $\dot{M}_\mathrm{max}$ the limit of [Energy](#energy). Without a limit the integrand holds Eq. (4) alone. Half an orbit is enough, because both halves have the same separations. The weight $1 - e \cos E$ is proportional to the time that a small step of fixed size in $E$ takes, so a point near apoapsis, where the planet moves slowly, counts for more. $\chi$ is 1 where Eqs. (5) and (6) hold and 0 elsewhere. On a circular orbit the average is the instantaneous rate.

The applicable arc usually surrounds periapsis, because the distance to L1 grows with separation while the sonic radius hardly changes. The flags `nozzle_orbit_averaged` and `nozzle_partial_orbit` mark an eccentric result. The diagnostics also keep the average of Eq. (4) alone, without $\chi$ and without the power limit (`rate_full_orbit_kg_s`), so it stays comparable with the source's published values.

### How the orbit integral is calculated

How does the code average a rate that jumps and bends along the orbit? It splits half an orbit at these places and integrates each part on its own.

**Finding the switches.** The rate jumps to 0 where the transfer closes. It bends where the power limit starts to act or where the planet fills its lobe. The code looks at 33 points of half an orbit, periapsis and apoapsis included, closer together near periapsis ([API reference](../../Reference/api/nozzle.md)). At each point it asks:

- Does the sonic radius reach L1 or lie beyond it (Eq. 5), and is the gas at L1 a fluid (Eq. 6), with the limit and without it?
- Does the limit lower the rate, and does the planet fill its lobe?
- Is the gas flow through L1 larger than the one of boil-off?
- Does the gas need power from outside, is its lift above its heat, and does the Hill radius lie above the surface?
- Is the limit from star and interior, or from the interior alone, below the closed form?

Where an answer differs between 2 neighbouring points, bisection finds the switch. Where the 33 points alone do not give the integral, the code also asks these questions at the nodes of each part (see below), and splits the part where an answer changes.

**Integrating the parts.** Each part between switches gets 12 Gauss-Legendre nodes. If no answer changes, the code applies the trapezoidal rule to all 33 points and to every second point. It does this for the time, the rates with and without the limit, and the powers of the budget. If all pairs agree to 0.3%, the 33 points give the integral. If not, the half orbit is 1 part.

**Narrow peaks.** The power limit goes to infinity where the heat of the gas starts to pay for its lift and speed. The rate can then have a narrow peak at the end of a part. The code compares the polynomial through the 12 nodes with the rate at both ends of the part and at the 33 points inside it. Where they differ too much, it splits the part.

### Where the orbit mean is less accurate

- A transfer around periapsis is found however short it is. An arc away from periapsis can be missed if it lies between 2 neighbouring points and the same condition switches at both of its ends. This can happen where a thin cold layer passes L1 and `kn_crit` is close to the Knudsen number of its gas.
- The temperature is linear between 2 levels of the column, so the rate also bends where the gas at L1 passes a level. The code does not look for these points. A steep step in temperature between 2 levels makes the mean less accurate.
- If the limit acts nowhere, `rate_limit_kg_s` rests on the smallest limit over gas flow of all points that the code has looked at. A temperature that rises and falls with height can have its smallest value between them. The reported limit is then too high, by several percent for a warm layer of 10 K where the heat of the gas pays for almost all of the lift. The rate does not depend on it.

**Where this is checked.** `test_the_mean_over_the_orbit_replaces_a_sum_over_phases` in `tests/test_nozzle_orbit.py` compares the mean of the rate with an integral over circular orbits. It uses the same formula for the rate, so it tests the mean and not the rate itself. It takes 11 planets at 8 eccentricities up to 0.8. The 2 agree within 1% on the 40 of these 88 orbits where gas crosses L1. The test does not check `rate_limit_kg_s`.

## The Roche screen

Every candidate except the transfer through L1 assumes the flow is bound to the planet. After the rate is chosen, the flow radius of the branch that produced it is tested against the periapsis Hill radius of [Eq. (1) of the overview](../regimes.md#tidal-geometry):

$$\xi_\mathrm{flow} \;=\; \frac{R_\mathrm{Hill}}{R_\mathrm{flow}}, \qquad R_\mathrm{flow} = \begin{cases} R_\mathrm{B}, & \text{boil-off rate or residual} \\ \max\left(R_\mathrm{base},\ R_\mathrm{s}\right), & \text{hydrodynamic rate} \\ R_\mathrm{exo}, & \text{hydrostatic rate} \end{cases} \tag{8}$$

with $R_\mathrm{B}$ from [boil-off](boiloff.md), Eq. (2), $R_\mathrm{s}$ from [the hydrodynamic wind](wind.md), Eq. (4), and $R_\mathrm{exo}$ from [hydrostatic escape](hydrostatic.md), Eq. (2). When the transfer through L1 wins, $R_\mathrm{flow}$ keeps the value of the admitted branch with the largest rate among the others. This can be boil-off with a limited rate above the one of the transfer, if boil-off has the smaller gas flow.

A state with $\xi_\mathrm{flow} \le 1$, or with $\xi \le 1$ for the planet itself, is spilling over the gravitational boundary rather than escaping through a bound outflow, and it is renamed `roche_overflow`. `zephyrus.dispatcher.roche_label` implements the screen. The second test decides alone only when the flow radius lies inside the planet. No profile that `isothermal_profile` builds gets there, but the test keeps a planet larger than its own Hill sphere from being reported as bound.

**The rate stands.** The screen renames a state and never changes its rate. The wind base stops at the same radius, and the limits of the wind have no step there. The photosphere and the exobase are not moved. Each is defined by the gas itself, by its optical depth or its collisions, and the formulas for boil-off and Jeans escape hold only there. The radius it tests belongs to the branch that won the rate comparison, so both sides of the screen's boundary hold the same branch. Reporting that branch's own rate keeps the dispatched rate continuous across the boundary, while substituting another branch's formula would make it jump by orders of magnitude at a line the physics puts nowhere in particular. When the screen renames a bound branch, the label means that the flow reaches the lobe, and the rate beside it is the bound-flow estimate, a lower limit on what tides would do.

**Which geometry fired.** Owen & Jackson (2012)[^cite-owen2012] separate two overflow geometries, and the subflag `roche_subflag` says which one applies:

- `dynamical`: the atmosphere itself reaches its Roche lobe, or the planet fills its Hill sphere. The outer extent of the atmosphere, the larger of the profile-top radius and $R_\mathrm{exo}$, is reported as `r_atmosphere` in `diagnostics['roche']` and compared with the periapsis lobe radius of Eq. (2), `r_lobe` in `diagnostics['nozzle']`. This takes precedence whichever candidate carries the rate.
- `no_transonic`: the atmosphere sits inside its lobe, but its sonic surface would have to sit outside it, so no transonic solution exists. Owen & Jackson describe this as a narrow band and suggest a subsonic wind out to the lobe.
- `neither`: the label was won by the transfer rate while neither the atmosphere nor the flow radius reaches out.

The comparison for `dynamical` uses the Roche lobe, the critical surface, which sits about 0.70 of the way out to the Hill radius. The subflag is worth reading before a label is trusted. On the boil-off branch the tested radius is a sonic radius that grows with the Jeans parameter, so a tightly bound heavy atmosphere can push it several Hill radii out while the atmosphere itself sits deep inside, at a rate with no numerical content. `r_atmosphere` and `diagnostics['rate_floor']` separate that case from a real overflow ([troubleshooting](../../How-to/troubleshooting.md)).

**Near misses.** A state with $\xi_\mathrm{flow} < 1.5$ that the screen did not rename raises the flag `near_roche`, because the tidal factor inflates the energy-limited rate steeply there. The flag reports, and never modifies, the rate.

## Measured behaviour

Numbers measured with this code, on the states named:

- An Earth-mass steam atmosphere at 1000 K with no XUV puts $4.6 \times 10^{-28}$ particles per cubic metre at L1, a Knudsen number of $1.4 \times 10^{38}$, and returns `hydrostatic`.
- The fluid condition of Eq. (6) is a criterion boundary. On an 8 Earth-mass, 3 Earth-radius hydrogen and helium envelope at $F_\mathrm{XUV} = 10^{-4}$ W m⁻², at 1000 K, the dispatched rate drops by a factor of 45 where it fails, at 0.0526 au, to the hydrostatic rate. The XUV wind cannot take over there: its sonic-point Knudsen number is 700.
- Under `nozzle_temperature = 'wind'`, the rate holds to 0.5% across a factor of four in launch radius along the wind's isothermal column, and moves by a factor of eleven along the profile's colder one.
- Under the default setting, the rate varies by a factor of 1.13 across three decades of launch level on a profile that warms by 600 K with height, and by 1.14 on an isothermal one, for a 3 Earth-mass, 2.2 Earth-radius envelope at 0.07 au. The rest comes from the tidal terms of Eq. (3) between the levels. With the launch temperature carried to L1, the same sweep on the warming profile gives a factor of 2.4.

[^cite-jackson2017]: B. Jackson, P. Arras, K. Penev, S. Peacock, P. Marchant, *[A New Model of Roche Lobe Overflow for Short-period Gaseous Planets and Binary Stars](https://doi.org/10.3847/1538-4357/835/2/145)*, The Astrophysical Journal, 835, 145, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...835..145J/abstract).

[^cite-koskinen2022]: T. T. Koskinen, P. Lavvas, C. Huang, G. Bergsten, R. B. Fernandes, M. E. Young, *[Mass Loss by Atmospheric Escape from Extremely Close-in Planets](https://doi.org/10.3847/1538-4357/ac4f45)*, The Astrophysical Journal, 929, 52, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...929...52K/abstract).

[^cite-ritter1988]: H. Ritter, *Turning on and off mass transfer in cataclysmic binaries*, Astronomy & Astrophysics, 202, 93-100, 1988. [SciX](https://scixplorer.org/abs/1988A%26A...202...93R/abstract).

[^cite-eggleton1983]: P. P. Eggleton, *[Approximations to the radii of Roche lobes](https://doi.org/10.1086/160960)*, The Astrophysical Journal, 268, 368, 1983. [SciX](https://scixplorer.org/abs/1983ApJ...268..368E/abstract).

[^cite-owen2012]: J. E. Owen, A. P. Jackson, *[Planetary evaporation by UV and X-ray radiation: basic hydrodynamics](https://doi.org/10.1111/j.1365-2966.2012.21481.x)*, Monthly Notices of the Royal Astronomical Society, 425, 2931-2947, 2012. [SciX](https://scixplorer.org/abs/2012MNRAS.425.2931O/abstract).
