# Roche overflow

A planet close to its star sits inside a Roche lobe, the region where its own gravity holds gas against the star's tidal field. The lobe touches the lobe of the star at the inner Lagrange point L1, the saddle of the combined potential on the line between the two bodies. Gas that reaches L1 can flow to the star through the narrow cross section of the saddle, the L1 nozzle. The label `roche_overflow` has two readings:

- **A transfer rate.** The flow through L1 is the fifth candidate of the dispatcher. When it is admitted and is the largest rate, it is dispatched with the label `roche_overflow`.
- **A rename.** After the rate is chosen, the Roche screen tests whether the flow of the winning branch reaches beyond the Hill radius. If it does, the state is renamed `roche_overflow` and keeps its rate.

`diagnostics['roche']['rate_branch']` says which reading applies. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The transfer through L1

The rate is that of Jackson et al. (2017)[^cite-jackson2017], in the mass-transfer tradition of Ritter (1988)[^cite-ritter1988], rebuilt to hold at planetary mass ratios. In their reading, Roche-lobe overflow and evaporative escape are one unbound hydrodynamic outflow seen at two separations, distinguished by whether the photosphere nearly coincides with the lobe.

**The launch level.** The flow starts at a level with radius $R_\mathrm{launch}$, pressure $P_\mathrm{launch}$, and density $\rho_\mathrm{launch}$. The setting `nozzle_temperature` chooses the level and the temperature of the gas above it:

- `'photospheric'` (default): the photospheric working level, as in the source. Above it the gas follows the temperature and the mean particle mass of the profile, and keeps those of the top level beyond the profile.
- `'wind'`: the wind base, at the pressure $P_\mathrm{base}$. The gas has the wind's temperature $T_\mathrm{w}$ and mean mass $\mu_\mathrm{w} m_\mathrm{p}$ from there to L1.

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

The rate is admitted on an orbital phase only where two conditions hold.

**The sonic radius reaches L1.** The nozzle is the flow's narrowest point only where the isothermal sonic radius of the gas at L1 reaches L1, so that no spherical transonic wind fits inside the lobe:

$$R_\mathrm{s,L1} = \frac{G M_\mathrm{p}}{2\, v_\mathrm{th}^2} \;\ge\; R_\mathrm{L1}, \qquad R_\mathrm{L1} = d\left(\varepsilon - \frac{\varepsilon^2}{3} - \frac{\varepsilon^3}{9}\right), \qquad \varepsilon = \left(\frac{q}{3}\right)^{1/3} \tag{5}$$

with $R_\mathrm{L1}$ the small-mass-ratio expansion of the distance to L1, which is the Hill radius at leading order. Where the sonic radius sits inside it, the gas becomes supersonic in a spherical wind first, and the wind branches describe it. Jackson et al. draw the same comparison qualitatively in their Figure 9. Turning it into a criterion on the candidate is this module's choice.

**The gas at L1 is a fluid.** Eq. (5) alone holds for almost every cool, bound planet, whose sonic radius is enormous. The rate assumes collisional gas all the way to L1, so the density it implies there, $n_\mathrm{L1} = \dot{M}_\mathrm{L1} / (v_\mathrm{th} A_\mathrm{noz} \mu_\mathrm{L1})$, must make the gas a fluid on the nozzle's own scale:

$$\mathrm{Kn}_\mathrm{L1} \;=\; \frac{1}{\sqrt{2}\, \sigma_\mathrm{C}\, n_\mathrm{L1}\, H_\mathrm{L1}} \;\le\; \mathrm{Kn}_\mathrm{c}, \qquad H_\mathrm{L1} = \sqrt{\frac{A_\mathrm{noz}}{2\pi}} \tag{6}$$

with these quantities:

- $\sigma_\mathrm{C}$ is the mixture cross section of the [collisionality switch](collisionality.md) at $T_\mathrm{L1}$. Under `'photospheric'` the mixture is the molecules of the profile at L1. Under `'wind'` it is the atomised gas of the wind base, as in the switch itself.
- $\mathrm{Kn}_\mathrm{c}$ is the threshold of the switch (`kn_crit`), without the hysteresis window.
- $H_\mathrm{L1}$ is the geometric mean of the nozzle's two widths, since their Eqs. (8) and (9) give the area as $2\pi$ times their product.

This is the sonic-point test of the collisionality switch moved to L1, which Jackson et al. do not state. If the gas at L1 is collisionless on the whole orbit, the transfer does not compete. Another branch then sets the rate, and only the [Roche screen](#the-roche-screen) can still change its label.

### The orbit average

The source treats a circular, synchronously rotating planet and has no eccentric formulation. Each orbital phase is therefore evaluated with the circular formula at its own separation $d(E) = a (1 - e \cos E)$, $E$ being the eccentric anomaly. The result is averaged in time over the whole orbit, with Kepler's $\mathrm{d}t \propto (1 - e \cos E)\, \mathrm{d}E$. A phase where the transfer does not apply counts with a rate of 0:

$$\langle \dot{M}_\mathrm{L1} \rangle \;=\; \frac{\sum_k (1 - e \cos E_k)\; \chi_k\; \dot{M}_\mathrm{L1}\!\left(d(E_k)\right)}{\sum_k (1 - e \cos E_k)}, \qquad E_k = \frac{2\pi (k + 1/2)}{64} \tag{7}$$

The sums run over 64 orbital phases, numbered $k = 0$ to 63 and spaced evenly in eccentric anomaly at the midpoints $E_k$. On an eccentric orbit the steps cover unequal times. The weight $1 - e \cos E_k$ gives more time to phases near apoapsis, where the planet moves slowly. $\chi_k$ is 1 on the phases that satisfy Eqs. (5) and (6) and 0 elsewhere. On a circular orbit the average is the instantaneous rate. The applicable arc surrounds periapsis, because the distance to L1 grows with separation while the sonic radius hardly changes. Two flags can mark a result that the transfer won: `nozzle_orbit_averaged` on any eccentric orbit, and `nozzle_partial_orbit` if the transfer applies on only a part of the orbit. For comparison with the published rate, `diagnostics['nozzle']['rate_full_orbit_kg_s']` averages the closed form over all phases before the applicability tests and the energy limit.

#### How accurate 64 phases are

64 phases are too few for an orbit that is almost a parabola, because no phase then lies close to periapsis. Compared with the exact mean, the phases catch the part $(1 - z) / (1 + z)$ of the starlight, with $z = \left[ e / (1 + \sqrt{1 - e^2}) \right]^{64}$. Above $e = 0.9966$ they miss over 1%, and the result carries the flag `orbit_undersampled`. At $e = 0.999$ they miss 11%.

**The transfer itself can be off by more than 1% at a smaller eccentricity, and no flag marks this.** The rate changes along the orbit more steeply than the starlight does, and it can start or stop between 2 phases. For random planets, the sum differs from the exact mean as follows:

- Where the transfer is open on the whole orbit, the error is above 1% for more than half of the planets at $e = 0.8$. The largest errors are 7% at $e = 0.8$, 12% at $e = 0.9$ and 17% at $e = 0.95$.
- Where it is open on only a part of the orbit, the error is often a few percent and in rare cases above 20%.

### Energy

The closed form follows from the gas alone. Like the source, it assumes that the outflow does not change the temperature of the gas, and it does not model the heating that this needs. With `bolometric_limit = True` (the default), the solver compares the closed form with the [energy limit](energy_limit.md) at each orbital phase. It takes the smaller rate for $\dot{M}_\mathrm{L1}(d)$. The limit is the largest rate that star and interior can pay for. The density at L1 in Eq. (6) belongs to this smaller rate, so a transfer with little power can end as thin, collisionless gas. A nozzle win carries the flag `energy_limited` if the limit lowers the rate on some part of the orbit.

The diagnostics keep the average of the closed form (`rate_full_orbit_kg_s`) and 2 powers: `power_lift_W` lifts the competed flow over the barrier and accelerates it to the sound speed, and `power_lift_full_orbit_W` does the same for the closed form. Both are computed whether or not the transfer won, so a state where it lost still shows what it would have cost. The [limitations page](../limitations.md) lists the other conventions and omissions of this rate.

## The Roche screen

Every candidate except the transfer through L1 assumes the flow is bound to the planet. After the rate is chosen, the flow radius of the branch that produced it is tested against the periapsis Hill radius of [Eq. (1) of the overview](../regimes.md#tidal-geometry):

$$\xi_\mathrm{flow} \;=\; \frac{R_\mathrm{Hill}}{R_\mathrm{flow}}, \qquad R_\mathrm{flow} = \begin{cases} R_\mathrm{B}, & \text{boil-off rate or residual} \\ \max\left(R_\mathrm{XUV},\ R_\mathrm{s}\right), & \text{hydrodynamic rate} \\ R_\mathrm{exo}, & \text{hydrostatic rate} \end{cases} \tag{8}$$

with $R_\mathrm{B}$ from [boil-off](boiloff.md), Eq. (2), $R_\mathrm{s}$ from [the hydrodynamic wind](wind.md), Eq. (4), and $R_\mathrm{exo}$ from [hydrostatic escape](hydrostatic.md), Eq. (2). When the transfer through L1 wins, $R_\mathrm{flow}$ keeps the value of the branch it beat.

A state with $\xi_\mathrm{flow} \le 1$, or with $\xi \le 1$ for the planet itself, is spilling over the gravitational boundary rather than escaping through a bound outflow, and it is renamed `roche_overflow`. `zephyrus.dispatcher.roche_label` implements the screen. The second test decides alone only when the flow radius lies inside the planet. No profile that `isothermal_profile` builds gets there, but the test keeps a planet larger than its own Hill sphere from being reported as bound.

**The rate stands.** The screen renames a state and never changes its rate. The radius it tests belongs to the branch that won the rate comparison, so both sides of the screen's boundary hold the same branch. Reporting that branch's own rate keeps the dispatched rate continuous across the boundary, while substituting another branch's formula would make it jump by orders of magnitude at a line the physics puts nowhere in particular. When the screen renames a bound branch, the label means that the flow, or the planet itself, reaches the periapsis Hill radius. The rate beside it is the bound-flow estimate. It is a lower limit on the tidal transfer only where the transfer through L1 was not admitted. Where the transfer was admitted and lost, its rate (`rate_kg_s` in `diagnostics['nozzle']`) is the smaller one.

**Which geometry fired.** Owen & Jackson (2012)[^cite-owen2012] separate two overflow geometries, and the subflag `roche_subflag` says which one applies:

- `dynamical`: the atmosphere itself reaches its Roche lobe, or the planet fills its Hill sphere. The outer extent of the atmosphere, the larger of the profile-top radius and $R_\mathrm{exo}$, is reported as `r_atmosphere` in `diagnostics['roche']` and compared with the periapsis lobe radius of Eq. (2), `r_lobe` in `diagnostics['nozzle']`. This takes precedence whichever candidate carries the rate.
- `no_transonic`: the atmosphere sits inside its lobe, but the flow radius reaches or passes the Hill radius ($\xi_\mathrm{flow} \le 1$). Owen & Jackson describe the case of a sonic surface outside the lobe, where no transonic solution exists, as a narrow band and suggest a subsonic wind out to the lobe. The code tests against the Hill radius, so a flow radius between the lobe and the Hill radius does not set this subflag.
- `neither`: the label was won by the transfer rate while the atmosphere sits inside its lobe and the flow radius inside the Hill radius.

The comparison for `dynamical` uses the Roche lobe, the critical surface, which sits about 0.70 of the way out to the Hill radius. The subflag is worth reading before a label is trusted. Under `residual_mode = 'luminosity_capped'` the [residual](boiloff.md#after-boil-off) can win on a tightly bound atmosphere. Its tested radius $R_\mathrm{B}$ grows with the Jeans parameter and can lie several Hill radii out while the atmosphere itself sits deep inside, at a rate with no numerical content. `r_atmosphere` and `diagnostics['rate_floor']` separate that case from a real overflow ([troubleshooting](../../How-to/troubleshooting.md)).

**Near misses.** A state with $\xi_\mathrm{flow} < 1.5$ that is not labelled `roche_overflow` raises the flag `near_roche`, because the tidal factor inflates the energy-limited rate steeply there. The flag reports, and never modifies, the rate.

## Measured behaviour

Numbers measured with this code. The planets have a circular orbit around a star of 1 solar mass. The profiles are isothermal unless stated. The requested range is $10^7$ to $10^{-5}$ Pa. The profile stops before the Jeans parameter falls below 2.2. An envelope is 90% H$_2$ and 10% He.

- A steam (H$_2$O) atmosphere on a planet of 1 Earth mass and 1 Earth radius at 0.0775 au, at 1000 K with no XUV, puts $4.6 \times 10^{-28}$ particles per cubic metre at L1, a Knudsen number of $1.4 \times 10^{38}$, and returns `hydrostatic`.
- The fluid condition of Eq. (6) is a criterion boundary. On an 8 Earth-mass, 3 Earth-radius hydrogen and helium envelope at $F_\mathrm{XUV} = 10^{-4}$ W m⁻², at 1000 K, the dispatched rate drops by a factor of 45 where it fails, at 0.0526 au, to the hydrostatic rate. The sonic-point Knudsen number there is 1.05, so the state sits on a second criterion boundary as well, and a wind just inside the collisionality threshold would have made the drop a factor of 118.
- The launch level matters less than its temperature. Consider the closed-form rate (`rate_full_orbit_kg_s`) of a 3 Earth-mass, 2.2 Earth-radius envelope at 0.07 au, with $T_\mathrm{eq} = 1000$ K and $F_\mathrm{XUV} = 13.4$ W m⁻²:
    - Under `nozzle_temperature = 'wind'` with the wind base at 5 Pa (`base_method = 'fixed_pressure'`), the rate holds to 0.5% when the launch radius moves by a factor of four along the wind's isothermal column. Densities from a column at 1000 K instead move it by a factor of eleven.
    - Under the default `'photospheric'`, `P_photo` from $2 \times 10^4$ to 20 Pa moves the rate by a factor of 1.14 on the isothermal profile, and by 1.13 on an inverted profile, whose temperature rises from 1000 K at the bottom to 1600 K at the top. The rest comes from the tidal terms of Eq. (3) between the levels. With the launch temperature carried to L1, the inverted profile gives a factor of 2.4.

[^cite-jackson2017]: B. Jackson, P. Arras, K. Penev, S. Peacock, P. Marchant, *[A New Model of Roche Lobe Overflow for Short-period Gaseous Planets and Binary Stars](https://doi.org/10.3847/1538-4357/835/2/145)*, The Astrophysical Journal, 835, 145, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...835..145J/abstract).

[^cite-koskinen2022]: T. T. Koskinen, P. Lavvas, C. Huang, G. Bergsten, R. B. Fernandes, M. E. Young, *[Mass Loss by Atmospheric Escape from Extremely Close-in Planets](https://doi.org/10.3847/1538-4357/ac4f45)*, The Astrophysical Journal, 929, 52, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...929...52K/abstract).

[^cite-ritter1988]: H. Ritter, *Turning on and off mass transfer in cataclysmic binaries*, Astronomy & Astrophysics, 202, 93-100, 1988. [SciX](https://scixplorer.org/abs/1988A%26A...202...93R/abstract).

[^cite-eggleton1983]: P. P. Eggleton, *[Approximations to the radii of Roche lobes](https://doi.org/10.1086/160960)*, The Astrophysical Journal, 268, 368, 1983. [SciX](https://scixplorer.org/abs/1983ApJ...268..368E/abstract).

[^cite-owen2012]: J. E. Owen, A. P. Jackson, *[Planetary evaporation by UV and X-ray radiation: basic hydrodynamics](https://doi.org/10.1111/j.1365-2966.2012.21481.x)*, Monthly Notices of the Royal Astronomical Society, 425, 2931-2947, 2012. [SciX](https://scixplorer.org/abs/2012MNRAS.425.2931O/abstract).
