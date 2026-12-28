# Boil-off

A freshly formed or strongly heated planet can hold an atmosphere so distended that its outer layers approach the sonic point of a thermal wind. The gas then flows out on the planet's own thermal energy, with the stellar continuum keeping it near isothermal, before XUV heating matters. The energy that drives this outflow is the star's total (bolometric) irradiation and the planet's own heat, not its XUV flux, so these pages call it the bolometric wind, and its rate the bolometric candidate. This page defines the criterion that recognises such a state, the rate of the bolometric wind and its two caps, what happens to this rate once the criterion no longer holds, and the [power limit](#the-power-limit) that can lower it. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The boil-off criterion

The criterion is the restricted Jeans parameter of Fossati et al. (2017)[^cite-fossati2017],

$$\Lambda \;=\; \frac{G\,M_\mathrm{p}\,\mu_\mathrm{ph}}{k_\mathrm{B}\,T_\mathrm{eq}\,R_\mathrm{ph}} \tag{1}$$

the ratio of a particle's gravitational binding energy to its thermal energy, evaluated at the photospheric working level with the mean molecular mass there. The boil-off candidate competes while $\Lambda < \Lambda_\mathrm{c}$.

The level matters. The threshold below is calibrated at the photosphere. In a coupled run $R_\mathrm{p}$ is the interior radius, which on an inflated envelope sits well below the photosphere, and a parameter built there would end boil-off while the wind is still running.

The mean mass differs from the source. Fossati et al. write their parameter with the atomic hydrogen mass in place of $\mu_\mathrm{ph}$, so their $\Lambda$ and this one differ by the factor $\mu_\mathrm{ph} / m_\mathrm{H}$, and their numbers cannot be compared with these without that conversion. The composition mean mass makes the threshold one number for every composition. For isothermal gas at $T_\mathrm{eq}$, $\Lambda = 2 R_\mathrm{B}' / R_\mathrm{ph}$ identically, where $R_\mathrm{B}' = G M_\mathrm{p} \mu_\mathrm{ph} / (2 k_\mathrm{B} T_\mathrm{eq})$ is the Bondi radius at that temperature. Owen & Wu (2016)[^cite-owenwu2016] find that boil-off ends when the photosphere sits at a tenth of the Bondi radius, which is therefore $\Lambda = 20$ whatever the composition. That threshold $\Lambda_\mathrm{c}$ (`lambda_crit`) is the default, and the literature spread of 15 to 35 is reported as its band. Its calibration on hydrogen-rich envelopes is an assumption, which the [limitations page](../limitations.md) states.

## The bolometric wind

The wind runs at the temperature that Misener et al. (2025)[^cite-misener2025] recommend for the isothermal formulas, cooler than $T_\mathrm{eq}$. That temperature sets the sound speed and the sonic radius:

$$T_\mathrm{B} = \frac{T_\mathrm{eq}}{2^{1/4}}, \qquad c_\mathrm{B} = \sqrt{\frac{k_\mathrm{B} T_\mathrm{B}}{\mu_\mathrm{ph}}}, \qquad R_\mathrm{B} = \frac{G M_\mathrm{p}}{2\,c_\mathrm{B}^2} \tag{2}$$

$R_\mathrm{B}$ is larger than $R_\mathrm{B}'$ by $2^{1/4}$, so in the variable $x = R_\mathrm{ph}/R_\mathrm{B}$ the threshold $\Lambda = 20$ sits at $x = 2^{3/4} / 20 = 0.084$.

The rate is the closed-form transonic Parker wind of Owen & Wu (2016)[^cite-owenwu2016], their Eq. (6), with the Mach number at the launch level in the exact Lambert-function form of their Eq. (7):

$$\dot{M}_\mathrm{P} \;=\; \frac{4\pi\,G\,M_\mathrm{p}\,\mathcal{M}}{\kappa\,c_\mathrm{B}}, \qquad \mathcal{M} = \sqrt{-W_0\!\left(-x^{-4}\,e^{\,3 - 4/x}\right)}, \qquad x = \frac{R_\mathrm{ph}}{R_\mathrm{B}} \tag{3}$$

where $\mathcal{M}$ is the Mach number at the launch level and $W_0$ the principal branch of the Lambert function. The rate is $4\pi R_\mathrm{ph}^2 \rho u$ at a launch level of unit optical depth, where the pressure is $g/\kappa$, which is why it scales as $1/\kappa$. In a coupled run $\kappa$ should be the mean opacity the atmosphere model finds at the photospheric level. The exact form is used rather than their small-$x$ approximation, which absorbs an order-unity prefactor.

At $x = 1$ the launch level is sonic and $\mathcal{M} = 1$. A launch level outside the Bondi radius is clamped to $x = 1$ and flagged `bondi_inflated`. For small $x$ the Mach number, and with it the rate, falls exponentially, which is the physical end of boil-off.

## The Bondi cap

The rate is capped by the supply the Bondi sphere admits, in the form of Misener et al. (2025)[^cite-misener2025], their Eq. (10):

$$\dot{M}_\mathrm{B} \;=\; 4\pi R_\mathrm{B}^2\, c_\mathrm{B}\, \rho_\mathrm{ph}\, \exp\!\left(2 - \frac{2 R_\mathrm{B}}{R_\mathrm{ph}}\right) \tag{4}$$

This is the launch density carried hydrostatically to the sonic point and multiplied by the sonic speed over the sonic sphere, at the same wind temperature as Eq. (3), the temperature Misener et al. recommend for it. The launch level stands in for their radiative-convective boundary.

Gupta & Schlichting (2020)[^cite-gupta2020], their Eq. (10), write the cap without the factor $e^2$ and at $T_\mathrm{eq}$. Their form is larger than Eq. (4) by $e^{-2}\, 2^{-3/8} \exp[\Lambda (2^{1/4} - 1)]$, a factor of 4.6 at $\Lambda = 20$.

Against the Parker rate the cap is

$$\frac{\dot{M}_\mathrm{B}}{\dot{M}_\mathrm{P}} = \tau_\mathrm{ph}\, \frac{T_\mathrm{B}}{T_\mathrm{ph}}\, \exp\!\left(\frac{1}{2} - \frac{\mathcal{M}^2}{2}\right), \qquad \tau_\mathrm{ph} = \frac{\kappa P_\mathrm{ph} R_\mathrm{ph}^2}{G M_\mathrm{p}}$$

with $\tau_\mathrm{ph}$ the plane-parallel optical depth of the launch level to the supplied opacity. The cap therefore binds only on a launch level optically thin to that opacity, below an optical depth of about 0.6 on a level at the wind temperature. `tau_launch` and `binding_cap` in `diagnostics['bolometric']` say which case a state is in.

## After boil-off

Once $\Lambda \ge \Lambda_\mathrm{c}$ the atmosphere has contracted. The dispatcher still computes the bolometric wind, and its rate past the threshold is called the residual. It carries one more cap: the outflow can no longer draw on the envelope's own inflation and is limited by the heat the interior supplies. Dividing the interior luminosity by the work per unit mass needed to lift gas out of the well gives the cap of Gupta & Schlichting (2019)[^cite-gupta2019], the cooling-luminosity term of their Eq. (8):

$$\dot{M}_\mathrm{E} \;=\; \frac{L_\mathrm{int}}{g_\mathrm{p}\,R_\mathrm{p}\,K}, \qquad L_\mathrm{int} = 4\pi R_\mathrm{p}^2 F_\mathrm{int}, \qquad g_\mathrm{p} = \frac{G M_\mathrm{p}}{R_\mathrm{p}^2} \tag{5}$$

with the tidal factor $K$ of [Eq. (2) of the overview](../regimes.md#tidal-geometry). The denominator is the barrier the energy-limited rate divides by, measured from the same radius. A planet close to filling its Roche lobe has a shallower barrier, so the same interior heat lifts more gas, and an admitted residual and the XUV rate it competes with measure one barrier between them.

The candidate is reported in `diagnostics['bolometric']` on every call, and `binding_cap` there names the term that sets it. Whether the residual competes for the rate is the `residual_mode` setting:

- `'off'` (default): it is reported and does not compete.
- `'luminosity_capped'`: it enters the final comparison, and if it is the largest admitted rate it takes the rate and the label `boiloff`, with the flag `bolometric_residual`. Where the [power limit](#the-power-limit) lowers its rate, the result also carries `power_limited`.

`residual_mode` in the same diagnostics group gives the setting, and `competes` says whether the candidate took part in the comparison.

### Why the residual is off by default

Whether a bolometric wind persists after contraction is disputed, and the default takes the side of the rapid shut-off.

- Gupta & Schlichting (2019)[^cite-gupta2019] find that a bolometric wind fed by the cooling interior, core-powered mass loss, persists for gigayears, at the smaller of the Bondi-limited rate and the cooling-luminosity rate of Eq. (5).
- Tang et al. (2024)[^cite-tang2024] find that once boil-off is initialised self-consistently, the same wind removes at most 0.1% of the envelope over gigayears. They attribute the persistent rate to coupling the wind to the core luminosity, to a missing energy-loss term in the wind, and to initial conditions set before boil-off.

Here the dispute matters only in a narrow range past the threshold, where the closed-form rate of Eq. (3) has not yet shut off ([measured below](#measured-behaviour)). The default follows Tang et al. (2024): it reports the residual and does not dispatch it. The boil-off criterion is then a jump in the dispatched rate wherever the bolometric rate is still the larger one at the threshold, and continuous where the XUV wind has already overtaken it. With `residual_mode = 'luminosity_capped'` the residual competes past the threshold. The luminosity cap of Eq. (5) bounds the flow before the power limit does. The bolometric rate is therefore continuous at the threshold only if this cap is at least the smaller of Eq. (3) and the power limit at every point of the orbit. Otherwise the rate falls there, on a circular orbit to the cap. The diagnostics print the candidate rate with either setting. A residual with the larger gas flow keeps the [transfer through L1](roche.md#boil-off-or-transfer) out, so the rate can also be lower than without the residual. On an eccentric orbit this choice is made at each phase if the power limit lowers one of the 2 flows, and otherwise once for the whole orbit.

The termination timescale of Tang et al. (2024) (their Eq. (8)) is computed on the closed-form wind $\min(\dot{M}_\mathrm{P}, \dot{M}_\mathrm{B})$, before the luminosity cap and the power limit, since that cap and their cooling time are set by the same luminosity. It is reported beside the rate and never used as a criterion, so whichever setting is in force, the reader can see how long the wind would survive under their criterion.

## The rate of the gas alone

The gas alone sets the smallest of the caps in force,

$$\dot{M}_\mathrm{bol} \;=\; \begin{cases} \min\left(\dot{M}_\mathrm{P},\ \dot{M}_\mathrm{B}\right), & \Lambda < \Lambda_\mathrm{c} \\ \min\left(\dot{M}_\mathrm{P},\ \dot{M}_\mathrm{B},\ \dot{M}_\mathrm{E}\right), & \Lambda \ge \Lambda_\mathrm{c} \end{cases} \tag{6}$$

The bolometric candidate is this rate or the power limit, whichever is smaller.

## The power limit

How fast can the gas leave before star and interior run out of power to lift it? The rates above assume that the outflow stays warm while it climbs out of the gravity of the planet, and something has to supply the energy for that climb. The dispatcher therefore holds boil-off, an admitted residual and the [transfer through L1](roche.md#the-transfer-through-l1) at the largest rate that star and interior can pay for. On a hot, young planet this is often 10 to 100 times below the rate of the gas alone.

### The energy balance

1 kg of gas starts at rest at the surface and leaves at the Hill radius with the speed of sound. In a steady flow it needs the energy $q$ (J kg$^{-1}$) from outside, as in Eq. (14) of Erkaev et al. (2007)[^cite-erkaev2007] and Eq. (18) of Tang et al. (2024):

$$q \;=\; \frac{G M_\mathrm{p}}{R_\mathrm{p}}\, K \;+\; \frac{c_\mathrm{s}^2}{2} \;-\; \int_{T_\mathrm{out}}^{T_\mathrm{surf}} c_p \, \mathrm{d}T, \qquad \dot{M}_\mathrm{max} \;=\; \frac{\pi R_\mathrm{disc}^2 F_\mathrm{bol} + 4 \pi R_\mathrm{p}^2 F_\mathrm{int}}{q} \tag{7}$$

- **Lift.** $K$ is the [tidal factor](../regimes.md#tidal-geometry): the pull of the star makes the climb shorter. With `tidal = False` the gas climbs to infinity and $K = 1$.
- **Speed.** $c_\mathrm{s}$ is the isothermal sound speed (m s$^{-1}$) at the temperature of the outflow $T_\mathrm{out}$ (K). For boil-off $T_\mathrm{out} = T_\mathrm{eq} / 2^{1/4}$, and for the transfer it is the temperature of the gas at L1.
- **Heat of the gas.** On its way from the surface temperature $T_\mathrm{surf}$ (K) to $T_\mathrm{out}$ the gas gives off heat, with the heat capacity $c_p$ (J kg$^{-1}$ K$^{-1}$). Where the column has a temperature inversion, each temperature counts once, with the $c_p$ at the level where the gas first reaches it. If this heat pays for everything, $q \le 0$ and there is no limit.

### The power

The interior gives its heat flux $F_\mathrm{int}$ (W m$^{-2}$) through the whole surface, as in Eq. (8) of Gupta & Schlichting (2019). The star gives its flux $F_\mathrm{bol}$ (W m$^{-2}$) on a disc of radius $R_\mathrm{disc}$. Below this radius the gas lifts itself with its own heat, and above it the gas needs help. In an envelope that convects, this is the top of the convective part, the disc in Eq. (13) of Tang et al. (2025)[^cite-tang2025]. The photosphere and the Hill radius bound the disc from above, and the planet from below.

On an eccentric orbit both the light and the climb change with the distance to the star. The smaller of gas flow and limit is then taken at each point of the orbit, and the rate is the mean in time. Power left over near the star does not help the gas farther out. `zephyrus.energy.orbit_budget` does this for boil-off, and [an integral of its own](roche.md#how-the-orbit-integral-is-calculated) for the transfer.

### Does the loss need more power than there is?

2 entries of `diagnostics['power']` answer this for the orbit as a whole: `power_needed_W` ($P_\mathrm{need}$) and `power_available_W` ($P_\mathrm{have}$). Both are means in time over the part of the orbit that loses gas:

$$P_\mathrm{need} \;=\; \left\langle \dot{M}\, \max(q, 0) \right\rangle, \qquad P_\mathrm{have} \;=\; \left\langle \pi R_\mathrm{disc}^2 F_\mathrm{bol} + 4 \pi R_\mathrm{p}^2 F_\mathrm{int} \right\rangle \tag{8}$$

$\dot{M}$ is the rate at which the gas leaves at a point of the orbit. Divide them only if $P_\mathrm{have}$ is above 0. On a circular orbit the ratio $P_\mathrm{need} / P_\mathrm{have}$ is then the rate over its limit. A ratio above 1 means that the loss needs more power than there is. With `power_limit` on, the ratio is at most 1. Without light and interior heat $P_\mathrm{have}$ is 0. Gas whose own heat pays for everything can still leave then, with $P_\mathrm{need} = 0$. The mean of the limits themselves would not work: where the heat of the gas starts to pay for everything, $q$ goes through 0 and the limit goes to infinity.

**A ratio below 1 can hide a loss that is too fast on a part of the orbit.** The power at one point of the orbit cannot pay for the loss at another one, but Eq. (8) adds both. With `power_limit = False` no flag shows this. Compare the rate with the limit instead: where the loss is too fast, the `rate_kg_s` of the candidate is above its `rate_limit_kg_s` in `diagnostics['power']`.

### Where the limit is too high or too low

The limit is an estimate and no strict bound. It is too high because:

- **All of the power goes into the loss**, while in reality a part of it radiates to space.
- **Starlight counts for the whole envelope**, while it does not reach the deepest layers of a thick one. Tang et al. (2024) and Tang et al. (2025) add a separate limit, where the interior alone pays for these layers. ZEPHYRUS does not apply it, because it comes from one group and we know of no independent test of it. The limit can be more than 10$^4$ times the rate that the interior alone can pay for: a rate far above `rate_interior_kg_s` in `diagnostics['power']` rests on the starlight.
- **The gas leaves at the speed of sound.** If the Hill radius lies outside the sonic point, the gas is faster there and costs more.
- **The interior does not cool faster.** A coupled model that also radiates $F_\mathrm{int}$ to space counts this heat twice.

It is too low because the starlight above $R_\mathrm{disc}$ and the heat of condensation and of chemical reactions are left out. Without the optional inputs `T_surf` and `Profile.cp` the gas starts at the temperature of the lowest level and has the heat capacity of a diatomic gas, which is also too little heat for hot molecules.

Two more cases need care. Near the periapsis of a strongly eccentric orbit the light can change faster than the gas crosses the Hill radius, while the limit takes each point as a steady flow. Close to the Roche lobe the limit still asks for a lift where the closed form of the transfer has none left.

**Where this is checked.** The [validation page](../../Validation/energy.md) compares the limit with its closed form and with a published run.

## Competition with the XUV wind

While $\Lambda < \Lambda_\mathrm{c}$, the [hydrodynamic wind](wind.md) competes with the bolometric wind and the larger rate is dispatched with its own label. Owen & Schlichting (2024)[^cite-owen2024] give the mass loss to photoevaporation when XUV photons are absorbed inside the Bondi radius and drive the stronger outflow, and to the bolometric wind otherwise. The dispatcher applies the rate comparison and does not test where the photons are absorbed, a simplification the [limitations page](../limitations.md) states. The collisionality switch is not applied while the criterion holds, because a bolometric outflow is penetrated by XUV photons before it turns collisionless (their Eq. (7)).

## Measured behaviour

Numbers measured with this code, on the states named:

- On a 3 Earth-mass hydrogen envelope at 0.1 au under $F_\mathrm{XUV} = 10$ W m⁻², the residual is set by the Parker rate of Eq. (3) almost everywhere past the threshold, since the closed form is still shutting off. It exceeds the XUV rate only while $\Lambda$ stays below about 21 to 23 (lower for a cooler envelope), by up to a factor of about 10 just past the threshold at 1000 to 1500 K, and has fallen to 3% to 7% of it at $\Lambda = 25$.
- At the threshold itself, on a 3 Earth-mass hydrogen and helium envelope at 1000 K and 0.0775 au, the default setting makes the dispatched rate drop by a factor of 5.4 under $F_\mathrm{XUV} = 10$ W m⁻² and 543 under 0.1 W m⁻², where the XUV rate is small (3.0 and 303 with `photon_limit = False`).

[^cite-fossati2017]: L. Fossati, N. V. Erkaev, H. Lammer, P. E. Cubillos, P. Odert, I. Juvan, K. G. Kislyakova, M. Lendl, D. Kubyshkina, S. J. Bauer, *[Aeronomical constraints to the minimum mass and maximum radius of hot low-mass planets](https://doi.org/10.1051/0004-6361/201629716)*, Astronomy & Astrophysics, 598, A90, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...598A..90F/abstract).

[^cite-owenwu2016]: J. E. Owen, Y. Wu, *[Atmospheres of Low-mass Planets: The “Boil-off”](https://doi.org/10.3847/0004-637X/817/2/107)*, The Astrophysical Journal, 817, 107, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...817..107O/abstract).

[^cite-misener2025]: W. Misener, M. Schulik, H. E. Schlichting, J. E. Owen, *[Blowin’ in the Nonisothermal Wind: Core-powered Mass Loss with Hydrodynamic Radiative Transfer](https://doi.org/10.3847/1538-4357/ada777)*, The Astrophysical Journal, 980, 152, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...980..152M/abstract).

[^cite-gupta2019]: A. Gupta, H. E. Schlichting, *[Sculpting the valley in the radius distribution of small exoplanets as a by-product of planet formation: the core-powered mass-loss mechanism](https://doi.org/10.1093/mnras/stz1230)*, Monthly Notices of the Royal Astronomical Society, 487, 24-33, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.487...24G/abstract).

[^cite-gupta2020]: A. Gupta, H. E. Schlichting, *[Signatures of the core-powered mass-loss mechanism in the exoplanet population: dependence on stellar properties and observational predictions](https://doi.org/10.1093/mnras/staa315)*, Monthly Notices of the Royal Astronomical Society, 493, 792-806, 2020. [SciX](https://scixplorer.org/abs/2020MNRAS.493..792G/abstract).

[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).

[^cite-owen2024]: J. E. Owen, H. E. Schlichting, *[Mapping out the parameter space for photoevaporation and core-powered mass-loss](https://doi.org/10.1093/mnras/stad3972)*, Monthly Notices of the Royal Astronomical Society, 528, 1615-1629, 2024. [SciX](https://scixplorer.org/abs/2024MNRAS.528.1615O/abstract).

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).

[^cite-tang2025]: Y. Tang, J. J. Fortney, F. Nimmo, D. Thorngren, K. Ohno, R. Murray-Clay, *[Reassessing Sub-Neptune Structure, Radii, and Thermal Evolution](https://doi.org/10.3847/1538-4357/ade7ff)*, The Astrophysical Journal, 989, 28, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989...28T/abstract).
