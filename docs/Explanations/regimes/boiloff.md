# Boil-off

A freshly formed or strongly heated planet can hold an atmosphere so distended that its outer layers approach the sonic point of a thermal wind. The gas then flows out on the planet's own thermal energy, with the stellar continuum keeping it near isothermal, before XUV heating matters. The energy that drives this outflow is the star's total (bolometric) irradiation and the planet's own heat, not its XUV flux, so these pages call it the bolometric wind, and its rate the bolometric candidate. This page defines the criterion that recognises such a state, the rate of the bolometric wind and its two caps, what happens to this rate once the criterion no longer holds, and the [energy limit](energy_limit.md) that can lower it. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The boil-off criterion

The criterion is the restricted Jeans parameter of Fossati et al. (2017)[^cite-fossati2017],

$$\Lambda \;=\; \frac{G\,M_\mathrm{p}\,\mu_\mathrm{ph}}{k_\mathrm{B}\,T_\mathrm{eq}\,R_\mathrm{ph}} \tag{1}$$

the ratio of a particle's gravitational binding energy to its thermal energy, evaluated at the photospheric working level with the mean molecular mass there. The boil-off candidate competes while $\Lambda < \Lambda_\mathrm{c}$.

The level matters. The threshold below is calibrated at the photosphere. In a coupled run $R_\mathrm{p}$ is the interior radius, which on an inflated envelope sits well below the photosphere, and a parameter built there would end boil-off while the wind is still running.

The mean mass differs from the source. Fossati et al. write their parameter with the mass $m_\mathrm{H}$ of the hydrogen atom in place of $\mu_\mathrm{ph}$. Multiply their values by $\mu_\mathrm{ph} / m_\mathrm{H}$ before you compare them with Eq. (1).

With $\mu_\mathrm{ph}$ the threshold $\Lambda_\mathrm{c}$ is one number for every composition. For isothermal gas at $T_\mathrm{eq}$, $\Lambda = 2 R_\mathrm{B}' / R_\mathrm{ph}$ identically, where $R_\mathrm{B}' = G M_\mathrm{p} \mu_\mathrm{ph} / (2 k_\mathrm{B} T_\mathrm{eq})$ is the Bondi radius at that temperature. Owen & Wu (2016)[^cite-owenwu2016] find that boil-off ends when the photosphere sits at a tenth of the Bondi radius, which is therefore $\Lambda = 20$ whatever the composition. The setting `lambda_crit` holds $\Lambda_\mathrm{c}$ and is 20 by default. The diagnostics report the literature spread of 15 to 35 as its band. The value is calibrated on hydrogen-rich envelopes, and its use for other gases is an assumption ([limitations](../limitations.md)).

## The bolometric wind

The wind runs at the temperature that Misener et al. (2025)[^cite-misener2025] recommend for the isothermal formulas, cooler than $T_\mathrm{eq}$. That temperature sets the sound speed and the sonic radius:

$$T_\mathrm{B} = \frac{T_\mathrm{eq}}{2^{1/4}}, \qquad c_\mathrm{B} = \sqrt{\frac{k_\mathrm{B} T_\mathrm{B}}{\mu_\mathrm{ph}}}, \qquad R_\mathrm{B} = \frac{G M_\mathrm{p}}{2\,c_\mathrm{B}^2} \tag{2}$$

$R_\mathrm{B}$ is larger than $R_\mathrm{B}'$ by $2^{1/4}$, so in the variable $x = R_\mathrm{ph}/R_\mathrm{B}$ the threshold $\Lambda = 20$ sits at $x = 2^{3/4} / 20 = 0.084$.

The rate is the closed-form transonic Parker wind of Owen & Wu (2016)[^cite-owenwu2016], their Eq. (6), with the Mach number at the launch level in the exact Lambert-function form of their Eq. (7):

$$\dot{M}_\mathrm{P} \;=\; \frac{4\pi\,G\,M_\mathrm{p}\,\mathcal{M}}{\kappa\,c_\mathrm{B}}, \qquad \mathcal{M} = \sqrt{-W_0\!\left(-x^{-4}\,e^{\,3 - 4/x}\right)}, \qquad x = \frac{R_\mathrm{ph}}{R_\mathrm{B}} \tag{3}$$

where $\mathcal{M}$ is the Mach number at the launch level and $W_0$ the principal branch of the Lambert function. The code uses this exact form and not the approximation of Owen & Wu for small $x$, which absorbs an order-unity prefactor.

The rate scales as $1/\kappa$, with $\kappa$ the opacity (m² kg⁻¹). It is the mass flux through the launch sphere, $4\pi R_\mathrm{ph}^2\, \rho\, \mathcal{M}\, c_\mathrm{B}$, with $\rho$ the gas density there. Eq. (3) takes the launch level at unit optical depth, where the pressure is the local gravity over the opacity, $G M_\mathrm{p} / (R_\mathrm{ph}^2\, \kappa)$, so a larger $\kappa$ gives a thinner gas. In a coupled run $\kappa$ should be the mean opacity the atmosphere model finds at the photospheric level.

At $x = 1$ the launch level is sonic and $\mathcal{M} = 1$. A launch level outside the Bondi radius is clamped to $x = 1$ and flagged `bondi_inflated`. For small $x$ the Mach number, and with it the rate, falls exponentially, which is the physical end of boil-off.

## The Bondi cap

The rate is capped by the supply the Bondi sphere admits, in the form of Misener et al. (2025)[^cite-misener2025], their Eq. (10):

$$\dot{M}_\mathrm{B} \;=\; 4\pi R_\mathrm{B}^2\, c_\mathrm{B}\, \rho_\mathrm{ph}\, \exp\!\left(2 - \frac{2 R_\mathrm{B}}{R_\mathrm{ph}}\right) \tag{4}$$

This is the launch density carried hydrostatically to the sonic point and multiplied by the sonic speed over the sonic sphere, at the same wind temperature as Eq. (3), the temperature Misener et al. recommend for it. The launch level stands in for their radiative-convective boundary.

Gupta & Schlichting (2020)[^cite-gupta2020], their Eq. (10), write the cap without the factor $e^2$ and at $T_\mathrm{eq}$. Their form is larger than Eq. (4) by $e^{-2}\, 2^{-3/8} \exp[\Lambda (2^{1/4} - 1)]$, a factor of 4.6 at $\Lambda = 20$.

Against the Parker rate the cap is

$$\frac{\dot{M}_\mathrm{B}}{\dot{M}_\mathrm{P}} = \tau_\mathrm{ph}\, \frac{T_\mathrm{B}}{T_\mathrm{ph}}\, \exp\!\left(\frac{1}{2} - \frac{\mathcal{M}^2}{2}\right), \qquad \tau_\mathrm{ph} = \frac{\kappa P_\mathrm{ph} R_\mathrm{ph}^2}{G M_\mathrm{p}}$$

with $\tau_\mathrm{ph}$ the plane-parallel optical depth of the launch level to the supplied opacity. The Bondi cap reduces the Parker rate when the ratio is below 1. The transition depends on optical depth, temperature and Mach number. For $T_\mathrm{ph}=T_\mathrm{B}$ and small $\mathcal{M}$, it occurs near $\tau_\mathrm{ph}=e^{-1/2}\simeq 0.6$. `tau_launch` and `binding_cap` in `diagnostics['bolometric']` say which case a state is in.

## After boil-off

Once $\Lambda \ge \Lambda_\mathrm{c}$ the atmosphere has contracted. The dispatcher still computes the bolometric wind, and its rate past the threshold is called the residual. It carries one more cap: the outflow can no longer draw on the envelope's own inflation and is limited by the heat the interior supplies. Dividing the interior luminosity by the work per unit mass needed to lift gas out of the well gives the cap of Gupta & Schlichting (2019)[^cite-gupta2019], the cooling-luminosity term of their Eq. (8):

$$\dot{M}_\mathrm{E} \;=\; \frac{L_\mathrm{int}}{g_\mathrm{p}\,R_\mathrm{p}\,K}, \qquad L_\mathrm{int} = 4\pi R_\mathrm{p}^2 F_\mathrm{int}, \qquad g_\mathrm{p} = \frac{G M_\mathrm{p}}{R_\mathrm{p}^2} \tag{5}$$

with the tidal factor $K$ of [Eq. (2) of the overview](../regimes.md#tidal-geometry). The denominator is the barrier the energy-limited rate divides by, measured from the same radius. A planet close to filling its Roche lobe has a shallower barrier, so the same interior heat lifts more gas, and an admitted residual and the XUV rate it competes with measure one barrier between them.

The candidate is reported in `diagnostics['bolometric']` on every call, and `binding_cap` there names the term that sets it. Whether the residual competes for the rate is the `residual_mode` setting:

- `'off'` (default): it is reported and does not compete.
- `'luminosity_capped'`: it enters the final comparison, and if it is the largest admitted rate it takes the rate and the label `boiloff`, with the flag `bolometric_residual`. Where $\dot{M}_\mathrm{E}$ sets its rate the result also carries `luminosity_capped`, and where the [energy limit](energy_limit.md) does, `energy_limited`.

`residual_mode` in the same diagnostics group gives the setting, and `competes` says whether the candidate took part in the comparison.

### Why the residual is off by default

Whether a bolometric wind persists after contraction is disputed, and the default takes the side that dispatches less.

- Gupta & Schlichting (2019)[^cite-gupta2019] find that a bolometric wind fed by the cooling interior, core-powered mass loss, persists for gigayears, at the smaller of the Bondi-limited rate and the cooling-luminosity rate of Eq. (5).
- Tang et al. (2024)[^cite-tang2024] find that once boil-off is initialised self-consistently, the same wind removes at most 0.1% of the envelope over gigayears. They attribute the persistent rate to coupling the wind to the core luminosity, to a missing energy-loss term in the wind, and to initial conditions set before boil-off.

Here the dispute matters only in a narrow range past the threshold, where the closed-form rate of Eq. (3) has not yet shut off ([measured below](#measured-behaviour)). Following Tang et al., the default mode reports the residual and excludes it from the rate comparison. The rate drops at the threshold if the bolometric wind exceeds every candidate that remains. A faster L1 transfer can hide the transition.

With `residual_mode = 'luminosity_capped'` the residual competes up to the cap of Eq. (5). If the cap binds, the dispatcher takes the largest of the capped rate and the other admitted rates. The settings differ only where the residual wins.

**When boil-off ends according to Tang et al.** Their Eq. (8) ends boil-off once the time to lose the envelope reaches the time to cool it. `diagnostics['tang_timescale']` reports both times (`t_mdot_s`, `t_cool_s`) and the verdict `terminated` when the total mass in `reservoirs` and the wind rate are positive. Otherwise it holds only `evaluated: False`. The loss time uses the closed-form wind $\min(\dot{M}_\mathrm{P}, \dot{M}_\mathrm{B})$, before the luminosity cap and the energy limit, because that cap and the cooling time follow from the same luminosity. The dispatcher never uses the verdict as a criterion.

## The energy limit

The gas alone sets the smallest of the caps in force,

$$\dot{M}_\mathrm{bol} \;=\; \begin{cases} \min\left(\dot{M}_\mathrm{P},\ \dot{M}_\mathrm{B}\right), & \Lambda < \Lambda_\mathrm{c} \\ \min\left(\dot{M}_\mathrm{P},\ \dot{M}_\mathrm{B},\ \dot{M}_\mathrm{E}\right), & \Lambda \ge \Lambda_\mathrm{c} \end{cases} \tag{6}$$

The bolometric candidate is this rate or the [energy limit](energy_limit.md), whichever is smaller: the gas cannot leave faster than star and interior can lift it. On an [eccentric orbit](energy_limit.md#an-eccentric-orbit) the smaller one is taken at each point of the orbit, and the candidate is the mean in time. On a hot, young planet the limit is often the smaller one, by a factor of 10 to 100. `bolometric_limit = False` leaves it out, and the cap $\dot{M}_\mathrm{E}$ past the threshold stays.

## Competition with the XUV wind

While $\Lambda < \Lambda_\mathrm{c}$, the [hydrodynamic wind](wind.md) competes with the bolometric wind and the larger rate competes with any applicable L1 transfer. The Roche screen can change the final label. Owen & Schlichting (2024)[^cite-owen2024] give the mass loss to photoevaporation when XUV photons are absorbed inside the Bondi radius and drive the stronger outflow, and to the bolometric wind otherwise. The dispatcher applies the rate comparison and does not test where the photons are absorbed, a simplification the [limitations page](../limitations.md) states. The collisionality switch is not applied while the criterion holds, because a bolometric outflow is penetrated by XUV photons before it turns collisionless (their Eq. (7)).

## Measured behaviour

Numbers measured with this code, on isothermal envelopes of 90% H$_2$ and 10% He with a requested pressure range of $10^7$ to $10^{-5}$ Pa. The profile stops early if the next level would have a Jeans parameter below 2.2. The planets have a circular orbit around a star of 1 solar mass, $\kappa = 0.01$ m² kg⁻¹, and default settings unless stated. The interior heat flux is at least 6 W m⁻², so that Eq. (5) does not bind near the threshold, and the energy limit does not bind either.

- On a 3 Earth-mass envelope at 0.1 au under $F_\mathrm{XUV} = 10$ W m⁻², the residual is set by the Parker rate of Eq. (3) almost everywhere past the threshold, since the closed form is still shutting off. It exceeds the XUV rate only while $\Lambda$ stays below about 21 to 23 (lower for a cooler envelope), by up to a factor of about 10 just past the threshold at 1000 to 1500 K, and has fallen to 3% to 7% of it at $\Lambda = 25$.
- At the threshold itself, on a 3 Earth-mass envelope at 1000 K and 0.0775 au, the default setting makes the dispatched rate drop by a factor of 5.4 under $F_\mathrm{XUV} = 10$ W m⁻² and 543 under 0.1 W m⁻², where the XUV rate is small (3.0 and 303 with `photon_limit = False`).

[^cite-fossati2017]: L. Fossati, N. V. Erkaev, H. Lammer, P. E. Cubillos, P. Odert, I. Juvan, K. G. Kislyakova, M. Lendl, D. Kubyshkina, S. J. Bauer, *[Aeronomical constraints to the minimum mass and maximum radius of hot low-mass planets](https://doi.org/10.1051/0004-6361/201629716)*, Astronomy & Astrophysics, 598, A90, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...598A..90F/abstract).

[^cite-owenwu2016]: J. E. Owen, Y. Wu, *[Atmospheres of Low-mass Planets: The “Boil-off”](https://doi.org/10.3847/0004-637X/817/2/107)*, The Astrophysical Journal, 817, 107, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...817..107O/abstract).

[^cite-misener2025]: W. Misener, M. Schulik, H. E. Schlichting, J. E. Owen, *[Blowin’ in the Nonisothermal Wind: Core-powered Mass Loss with Hydrodynamic Radiative Transfer](https://doi.org/10.3847/1538-4357/ada777)*, The Astrophysical Journal, 980, 152, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...980..152M/abstract).

[^cite-gupta2019]: A. Gupta, H. E. Schlichting, *[Sculpting the valley in the radius distribution of small exoplanets as a by-product of planet formation: the core-powered mass-loss mechanism](https://doi.org/10.1093/mnras/stz1230)*, Monthly Notices of the Royal Astronomical Society, 487, 24-33, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.487...24G/abstract).

[^cite-gupta2020]: A. Gupta, H. E. Schlichting, *[Signatures of the core-powered mass-loss mechanism in the exoplanet population: dependence on stellar properties and observational predictions](https://doi.org/10.1093/mnras/staa315)*, Monthly Notices of the Royal Astronomical Society, 493, 792-806, 2020. [SciX](https://scixplorer.org/abs/2020MNRAS.493..792G/abstract).

[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).

[^cite-owen2024]: J. E. Owen, H. E. Schlichting, *[Mapping out the parameter space for photoevaporation and core-powered mass-loss](https://doi.org/10.1093/mnras/stad3972)*, Monthly Notices of the Royal Astronomical Society, 528, 1615-1629, 2024. [SciX](https://scixplorer.org/abs/2024MNRAS.528.1615O/abstract).
