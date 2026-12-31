# The hydrodynamic wind

Stellar XUV photons heat the upper atmosphere, and where the gas is collisional enough the heating drives a fluid wind. The dispatcher computes this wind on both sides of the [boil-off criterion](boiloff.md): while the criterion holds the wind competes with the bolometric outflow, and otherwise the [collisionality switch](collisionality.md) decides whether it exists at all. Its rate is the smallest of three limits built on one wind base and one wind temperature. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The wind base

XUV photons deposit their energy where the atmosphere first reaches unit optical depth to them. Over one scale height that is the pressure level of Lopez (2017)[^cite-lopez2017],

$$P_\mathrm{base} \;=\; \frac{\bar{m}\, g_\mathrm{base}}{\sigma_{\nu_0}}, \qquad g_\mathrm{base} = \frac{G M_\mathrm{p}}{R_\mathrm{base}^2} \tag{1}$$

about a nanobar. The gas is counted in atoms: $\bar{m}$ is the mean mass per atom of the atomised composition at that level, and $\sigma_{\nu_0}$ its photoionisation cross section per atom, the one of Eq. (2) below. Heavier atoms absorb more, so for the same gravity the base of a carbon dioxide atmosphere lies at only 2.7 times the pressure of the base of an atomic hydrogen atmosphere, although its atoms are 14.6 times heavier. Because $\bar{m}$ and $R_\mathrm{base}$ depend on the level the pressure selects, the base is found by fixed-point iteration on the profile.

Two settings change the base:

- `base_out_of_range`: when the profile top is deeper than $P_\mathrm{base}$, the default clamps the base, that is, it uses the nearest level the profile supplies, the profile top, in its place. The flag `base_clamped` records it, with the distance moved in decades of pressure. The value `'extend'` evaluates the base on the extended upper structure of the [hydrostatic branch](hydrostatic.md) instead (`base_extended`).
- `base_method`: a fixed pressure, or the XUV radius of the BOREAS solver, in place of Eq. (1).

A base beyond the Hill radius is moved to it, with the flag `base_clamped`, because the gas further out is not bound to the planet. If the surface itself lies beyond the Hill radius, the base is at the surface.

The moved base takes the temperature and the composition of the profile there, or of the extended upper structure when the profile ends below. It does not take the density, which can be many decades above that of the layer where the XUV is absorbed. The XUV would stop in a thin skin of such dense gas, and the heated skin would expand until the XUV crosses about one scale height. That is the condition of Eq. (1), so the base gets the pressure of Eq. (1) for the gas and the gravity at the Hill radius.

A base whose pressure was already higher before the move keeps it, so that the wind has no step where the base reaches the Hill radius. This happens mostly when the profile ends too deep to reach the pressure of Eq. (1). The gas is then too dense, and its pressure depends on where the profile ends. With the other two methods, the pressure does not change in the move.

## The wind temperature

The wind state on this page, its temperature, ionisation, base ion density, and sonic-point Knudsen number, is evaluated at the surface-averaged flux $F_\mathrm{XUV}/4$. That is the full-surface geometry of Eqs. (3) and (8), which spread the power a disk intercepts over the whole sphere. Murray-Clay et al. (2009)[^cite-murrayclay2009] evaluate the wind at the substellar flux and apply it over the whole sphere. At a fixed wind temperature that doubles the recombination-limited rate, and the hotter wind the thermostat selects at the substellar flux raises it further, to 2 to 7 times on the states tested, the most on heavy atmospheres near their wind onset, where the thermostat temperature moves fastest with flux. With `base_method = 'boreas'` the BOREAS solver receives the incident flux and applies its own geometry, so its wind base does not share this convention.

The wind temperature $T_\mathrm{w}$ is not assumed to be the canonical $10^4$ K. A thermostat balances local photoionisation heating against radiative cooling at the base density $n_\mathrm{base}$ and the atomised base composition: every molecule at the base is split into its atoms, and $y_j$ is the resulting mole fraction of element $j$. $T_\mathrm{w}$ is the root of

$$\begin{aligned} (1 - f_+)\, n_\mathrm{base}\, \sigma_{\nu_0}\, \frac{F_\mathrm{XUV}/4}{h\nu_0}\, \left(h\nu_0 - E_\mathrm{ion}\right) \;=\;& Q_\mathrm{lines} + Q_{\mathrm{CO_2}} + Q_\mathrm{O} \\ &+ \tfrac{3}{2}\, k_\mathrm{B} T_\mathrm{w}\, \alpha_\mathrm{rec}(T_\mathrm{w})\, f_+^2\, n_\mathrm{base}^2 \end{aligned} \tag{2}$$

**Heating.** The left side is the photoionisation heating rate per unit volume in the monochromatic-front approximation. Each ionisation leaves $h\nu_0 - E_\mathrm{ion}$ in the gas, with $h\nu_0$ the front's photon energy, $E_\mathrm{ion}$ its ionisation potential, and $\sigma_{\nu_0}$ its photoionisation cross section. $f_+$ is the ionisation fraction from local photoionisation-recombination balance, $f_+^2 / (1 - f_+) = \sigma_{\nu_0} (F_\mathrm{XUV}/4) / (h\nu_0\, \alpha_\mathrm{rec}\, n_\mathrm{base})$. Each element $j$ has a front of its own, with a photon energy $h\nu_j$, an ionisation threshold $E_j$, and a photoionisation cross section $\sigma_{\nu,j}$:

| Element | $h\nu_j$ (eV) | $E_j$ (eV) | $\sigma_{\nu,j}$ (cm²) | Source |
|---|---|---|---|---|
| Hydrogen | 20 | 13.6 | $1.89 \times 10^{-18}$ | Murray-Clay et al. (2009)[^cite-murrayclay2009] |
| Helium | 33.6 | 24.59 | $4.38 \times 10^{-18}$ | Threshold and cross section at 33.6 eV from Verner et al. (1996)[^cite-verner1996] |
| Heavier elements | 33.6 | 14.53 | $10^{-17}$ | Photon energy and cross section of nitrogen from Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], threshold of nitrogen from NIST |

The constants of Eq. (2) describe an average atom of the gas. They are fixed by three sums over all elements: the cross section, the ionisation rate per unit flux, and the heating rate per unit flux,

$$\begin{gathered} \sigma_{\nu_0} = \sum_j y_j \sigma_{\nu,j}, \qquad \frac{\sigma_{\nu_0}}{h\nu_0} = \sum_j \frac{y_j \sigma_{\nu,j}}{h\nu_j}, \\ \sigma_{\nu_0} \left(1 - \frac{E_\mathrm{ion}}{h\nu_0}\right) = \sum_j y_j \sigma_{\nu,j} \left(1 - \frac{E_j}{h\nu_j}\right) \end{gathered}$$

The photon energy $h\nu_0$ is then the energy the gas absorbs divided by the number of photons it absorbs. Heavier atoms absorb about five times more per atom than hydrogen. A mixture therefore lies closer to their front than its mole fractions suggest: steam has $h\nu_0 = 28.3$ eV.

**Cooling.** Four terms stand on the right, each with its own setting, and at least one must stay on:

- $Q_\mathrm{lines}$ (`cool_atomic`): atomic line cooling by H, C, C$^+$, N, N$^+$, O, and O$^+$, in three-level statistical equilibrium under electron impact, with every emitted photon escaping. This is the treatment of Chatterjee & Pierrehumbert (2026), their Eqs. (26) to (30), on the atomic data of Nakayama et al. (2022)[^cite-nakayama2022]. The hydrogen system carries Lyman alpha.
- $Q_{\mathrm{CO_2}}$ (`cool_co2_band`): the CO$_2$ 15 micron band (Johnstone et al. 2018[^cite-johnstone2018]). It is a coolant of the region near the base, evaluated on molecular abundances, with the photon escape probability of their Eq. (38) taken for the CO$_2$ column above the base in hydrostatic balance, $x_{\mathrm{CO_2}} P_\mathrm{base} / (\mu g)$.
- $Q_\mathrm{O}$ (`cool_o_finestructure`): the atomic oxygen fine-structure lines at 63 and 147 micron, from the same source.
- The last term (`cool_recombination`): the continuum part of recombination cooling, with $\alpha_\mathrm{rec} = \alpha_\mathrm{B}$ the case B coefficient of Eq. (5).

**The root.** The balance is scanned upward from $T_\mathrm{eq}$ to $50\,000$ K, and the first downward crossing of heating through cooling is taken, which selects the lowest stable root. A balance with no root in that range is clamped to the nearer edge and flagged `thermostat_clamped`. A low clamp happens at a low XUV flux, where the cooling is already stronger than the heating at $T_\mathrm{eq}$. A high clamp is expected at dense bases, where electron densities far above the critical densities of the forbidden lines quench the line coolants and the wind runs hot. The upper edge is a validity limit: raising it finds a root near $10^5$ K, but the coolants are neutral three-level systems and gas at that temperature is fully ionised, so that root is outside the model. A clamped temperature is therefore the edge of the range, not a solution, and every rate below that is built on $T_\mathrm{w}$ inherits that.

## The energy-limited rate

If a fraction $\epsilon$ of the intercepted XUV power lifts gas out of the tidally reduced well, the rate is that power divided by the escape energy per unit mass. The dispatcher uses the form of Erkaev et al. (2007)[^cite-erkaev2007], their Eq. (21), which is `scaling=2` of the [energy-limited entry point](../energy_limited.md):

$$\dot{M}_\mathrm{EL} \;=\; \frac{\epsilon\,\pi\,F_\mathrm{XUV}\,R_\mathrm{p}\,R_\mathrm{XUV}^2}{G\,M_\mathrm{p}\,K(\xi)}, \qquad R_\mathrm{XUV} = \min\left(R_\mathrm{base},\ R_\mathrm{Hill}\right) \tag{3}$$

with $K$ and $\xi = R_\mathrm{Hill}/R_\mathrm{p}$ from [Eq. (2) of the overview](../regimes.md#tidal-geometry). The absorbing disk $\pi R_\mathrm{XUV}^2$ is taken at the wind base, where the XUV is absorbed (Lopez 2017[^cite-lopez2017]). All three limits of the wind, the sonic-point Knudsen number, and the fractionation use this base. The Hill radius limits the disk only when the surface lies beyond it, because the base is [otherwise inside](#the-wind-base). The [Roche screen](roche.md#the-roche-screen) renames a wind that starts there. The barrier $G M_\mathrm{p} K / R_\mathrm{p}$ is taken at the interior radius. The factor $\pi$ spreads the intercepted power over the full surface and is not a dayside cross section.

The efficiency $\epsilon$ is the setting `efficiency` (default 0.1). Under `efficiency_mode = 'caldiroli'` it is instead the fitted evaporation efficiency $\eta$ of Caldiroli et al. (2022)[^cite-caldiroli2022], their Appendix A.1. Their $\eta$ is defined against an $R_\mathrm{p}^3$ geometry, so it is converted to $\epsilon = \eta\, (R_\mathrm{p}/R_\mathrm{XUV})^2$ before use. Below the fit's flux bound the fixed efficiency is used instead, and a flag says so.

## The recombination-limited rate

At high flux the energy absorbed at the base is spent ionising and is re-radiated on recombination, so the base ionisation, not the energy budget, sets the rate. The calculation is the analytic one of Murray-Clay et al. (2009)[^cite-murrayclay2009], their Section 3.2, generalised to any atomised composition with the mean-mass rule of Lopez (2017)[^cite-lopez2017]. With hydrogen fully ionised, the heavier atoms singly ionised, and the electrons counted among the particles, the wind's mean mass per ion and per particle, its sound speed, sonic radius, and base Jeans parameter are

$$\begin{gathered} \mu_+ = \sum_j y_j A_j, \qquad \mu_\mathrm{w} = \frac{\mu_+}{2}, \\ c_\mathrm{s} = \sqrt{\frac{k_\mathrm{B} T_\mathrm{w}}{\mu_\mathrm{w} m_\mathrm{p}}}, \qquad R_\mathrm{s} = \frac{G M_\mathrm{p}}{2 c_\mathrm{s}^2}, \qquad \lambda_\mathrm{b} = \frac{G M_\mathrm{p}}{R_\mathrm{base}\, c_\mathrm{s}^2} \end{gathered} \tag{4}$$

with $A_j$ the atomic mass of element $j$ in atomic mass units. The code multiplies by the proton mass where Lopez writes the hydrogen atom mass. The recombination coefficient is the mole-fraction-weighted case B set,

$$\alpha_\mathrm{B}(T_\mathrm{w}) \;=\; \sum_j y_j\, \alpha_{\mathrm{B},j}(10^4\ \mathrm{K}) \left(\frac{T_\mathrm{w}}{10^4\ \mathrm{K}}\right)^{-0.9} \tag{5}$$

with hydrogen's $2.7 \times 10^{-13}$ cm³ s⁻¹ and its $T^{-0.9}$ scaling from Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (7), and archival values at $10^4$ K for He, C, N, and O, which take hydrogen's exponent as an approximation (other elements take oxygen's value).

Balancing photoionisation of the unit-optical-depth column against recombination removes the cross section and fixes the base ion density,

$$n_+ \;=\; \sqrt{\frac{(F_\mathrm{XUV}/4)\, G M_\mathrm{p}}{h\nu_0\, \alpha_\mathrm{B}\, c_\mathrm{s}^2\, R_\mathrm{base}^2}} \tag{6}$$

with $h\nu_0$ the front energy of Eq. (2) and the surface-averaged flux of the section above. An isothermal Parker wind carries the base mass density $n_+\, \mu_+\, m_\mathrm{p}$ to the sonic point, and the rate is the mass flux there over the sonic sphere:

$$\dot{M}_\mathrm{RR} \;=\; 4\pi\, \rho_\mathrm{s}\, c_\mathrm{s}\, R_\mathrm{s}^2, \qquad \rho_\mathrm{s} = n_+\, \mu_+\, m_\mathrm{p}\; e^{\,3/2 - \lambda_\mathrm{b} + \mathcal{M}_\mathrm{b}^2/2} \tag{7}$$

The barometric factor $e^{\,3/2 - \lambda_\mathrm{b} + \mathcal{M}_\mathrm{b}^2/2}$ is the exact isothermal Bernoulli value, with $\mathcal{M}_\mathrm{b}$ the Mach number of the Parker wind at the base, the $\mathcal{M}$ of [boil-off](boiloff.md), Eq. (3), with $x = R_\mathrm{base}/R_\mathrm{s} = 2/\lambda_\mathrm{b}$. It reaches 1 at $\lambda_\mathrm{b} = 2$, where the base is the sonic point. The analytic estimate of Murray-Clay et al. omits the kinetic energy at both levels and carries $e^{\,2 - \lambda_\mathrm{b}}$. When the sonic radius falls below the base, $R_\mathrm{s}$ is floored at $R_\mathrm{base}$ with $\rho_\mathrm{s}$ the base density (no barometric factor), and the state is flagged `subcritical_sonic`. At a fixed wind temperature the rate rises as $F_\mathrm{XUV}^{1/2}$, the analytic exponent, where the numerical models of Murray-Clay et al. give 0.6. The thermostat warms the wind with flux, which raises the barometric factor, so the recombination-limited rate rises faster: as $F_\mathrm{XUV}^{0.71}$ from 3 to 300 W m⁻² on a 1 Earth-mass carbon dioxide atmosphere at $T_\mathrm{eq} = 1000$ K.

## The photon-limited rate

A third limit counts photons rather than energy. Where recombination is slow and every escaping particle is ionised once, each intercepted ionising photon removes at most one particle. This is Eq. (10) of Owen & Alvarez (2016)[^cite-owenalvarez2016], generalised from pure hydrogen, with the photon energy of Eq. (2) and the mass per ion of Eq. (4):

$$\dot{M}_\mathrm{PL} \;=\; \pi R_\mathrm{XUV}^2\, \frac{F_\mathrm{XUV}}{h\nu_0}\, \mu_+ m_\mathrm{p} \tag{8}$$

It is evaluated on the disk of the energy-limited rate, so the two share one photon budget and their ratio $\dot{M}_\mathrm{EL} / \dot{M}_\mathrm{PL} = \epsilon / \epsilon_\mathrm{PL}$ does not depend on the absorbing radius. Here

$$\epsilon_\mathrm{PL} \;=\; \frac{G M_\mathrm{p}\, K\, \mu_+ m_\mathrm{p}}{h\nu_0\, R_\mathrm{p}} \tag{9}$$

is the fraction of a photon's energy that lifting one particle out of the well costs, reported as `efficiency_photon_limit`. The photon limit binds when the efficiency exceeds it, which happens on shallow wells ([measured below](#measured-behaviour)). The [limitations page](../limitations.md) explains why the count is an estimate rather than a bound.

## The hydrodynamic candidate

The three limits combine as

$$\dot{M}_\mathrm{hyd} \;=\; \min\left(\dot{M}_\mathrm{EL},\ \dot{M}_\mathrm{RR},\ \dot{M}_\mathrm{PL}\right) \tag{10}$$

and the smallest names the sub-label, `hydrodynamic:EL`, `hydrodynamic:RR`, or `hydrodynamic:PL`. `photon_limit = False` removes $\dot{M}_\mathrm{PL}$ from the minimum and `recombination_limit = False` removes $\dot{M}_\mathrm{RR}$. With both off the wind is the energy-limited rate alone, the configuration most of the literature computes. The recombination-limited calculation still runs when its rate is off, because the collisionality switch reads its sonic radius and speed. The [switch](collisionality.md) takes the density from $\dot{M}_\mathrm{hyd}$, so its verdict can move with both settings and with the efficiency. Without the recombination limit a wind can carry more ions than recombination allows. A wind can then start at a lower XUV flux. On a 3 Earth-mass, 1.4 Earth-radius planet at 0.1 au with an isothermal CO$_2$ atmosphere of 1 bar at 1000 K, it starts at $1.9 \times 10^{4}$ W m⁻² with the limit and at 5.2 W m⁻² without it. On a planet of 1 Earth mass and 1 Earth radius the two values differ by 4%.

**What an RR label means.** The minimum can select the recombination-limited rate for two physically different reasons:

- the recombination-limited base ionisation of Eq. (6) sets the rate, which is what the label names,
- the barometric factor of Eq. (7) is tiny at large $\lambda_\mathrm{b}$, so the wind cannot carry material to the sonic point, and calling the result recombination-limited would be a category error.

The barometric factor, reported as `rr_chain['barometric_factor']`, separates them: near 1 the sonic-point density is the base density, while several decades below 1 the rate is small because the wind is throttled. The flux scaling does not separate them, since the base ion density follows $\sqrt{F_\mathrm{XUV}}$ at every $\lambda_\mathrm{b}$. The flux at which the sub-labels cross depends on the wind temperature, which enters through the sound speed, the barometric exponent, and the recombination coefficient.

## Measured behaviour

Numbers measured with this code, on the states named:

- $\epsilon_\mathrm{PL}$ is 0.032 for a 1 Earth-mass, 1.05 Earth-radius hydrogen and helium envelope, and 0.052 at 2 Earth masses and 1.3 Earth radii, so at the default efficiency of 0.1 both winds are photon-limited rather than energy-limited. On the 2 Earth-mass envelope at $T_\mathrm{eq} = 600$ K the recombination limit takes over above about 86 W m⁻². For a 1 Earth-mass carbon dioxide atmosphere $\epsilon_\mathrm{PL}$ is 0.26.
- On a 1 Earth-mass CO$_2$ atmosphere at $T_\mathrm{eq} = 600$ K, the band carries 22% of the cooling at the wind temperature the thermostat selects under $F_\mathrm{XUV} = 1$ W m⁻², 3.0% under 10, and 0.3% under 1000 W m⁻². At a base held at 1000 to 3000 K under 10 W m⁻² it carries 30 to 39%. The overlying column above the default wind base lowers the band's cooling by 5 to 16% at those temperatures.

[^cite-lopez2017]: E. D. Lopez, *[Born dry in the photoevaporation desert: Kepler's ultra-short-period planets formed water-poor](https://doi.org/10.1093/mnras/stx1558)*, Monthly Notices of the Royal Astronomical Society, 472, 245-253, 2017. [SciX](https://scixplorer.org/abs/2017MNRAS.472..245L/abstract).

[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).

[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).

[^cite-nakayama2022]: A. Nakayama, M. Ikoma, N. Terada, *[Survival of Terrestrial N₂-O₂ Atmospheres in Violent XUV Environments through Efficient Atomic Line Radiative Cooling](https://doi.org/10.3847/1538-4357/ac86ca)*, The Astrophysical Journal, 937, 72, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...937...72N/abstract).

[^cite-johnstone2018]: C. P. Johnstone, M. Güdel, H. Lammer, K. G. Kislyakova, *[Upper atmospheres of terrestrial planets: Carbon dioxide cooling and the Earth’s thermospheric evolution](https://doi.org/10.1051/0004-6361/201832776)*, Astronomy & Astrophysics, 617, A107, 2018. [SciX](https://scixplorer.org/abs/2018A%26A...617A.107J/abstract).


[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).

[^cite-caldiroli2022]: A. Caldiroli, F. Haardt, E. Gallo, R. Spinelli, I. Malsky, E. Rauscher, *[Irradiation-driven escape of primordial planetary atmospheres. II. Evaporation efficiency of sub-Neptunes through hot Jupiters](https://doi.org/10.1051/0004-6361/202142763)*, Astronomy & Astrophysics, 663, A122, 2022. [SciX](https://scixplorer.org/abs/2022A%26A...663A.122C/abstract).

[^cite-owenalvarez2016]: J. E. Owen, M. A. Alvarez, *[UV Driven Evaporation of Close-in Planets: Energy-limited, Recombination-limited, and Photon-limited Flows](https://doi.org/10.3847/0004-637X/816/1/34)*, The Astrophysical Journal, 816, 34, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...816...34O/abstract).
[^cite-verner1996]: D. A. Verner, G. J. Ferland, K. T. Korista, D. G. Yakovlev, *[Atomic Data for Astrophysics. II. New Analytic Fits for Photoionization Cross Sections of Atoms and Ions](https://doi.org/10.1086/177435)*, The Astrophysical Journal, 465, 487, 1996. [SciX](https://scixplorer.org/abs/1996ApJ...465..487V/abstract).
