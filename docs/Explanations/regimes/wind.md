# The hydrodynamic wind

Stellar XUV photons heat the upper atmosphere, and where the gas is collisional enough the heating drives a fluid wind. The dispatcher computes this wind on both sides of the [boil-off criterion](boiloff.md): while the criterion holds the wind competes with the bolometric outflow, and otherwise the [collisionality switch](collisionality.md) decides whether it exists at all. Its rate is the smallest of three limits built on one wind base and one wind temperature. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The wind base

XUV photons deposit their energy where the atmosphere first reaches unit optical depth to them. Over one scale height that is the pressure level of Lopez (2017)[^cite-lopez2017],

$$P_\mathrm{base} \;=\; \frac{\mu_\mathrm{base}\, g_\mathrm{base}}{\sigma_{\nu_0,\mathrm{H}}}, \qquad g_\mathrm{base} = \frac{G M_\mathrm{p}}{R_\mathrm{base}^2} \tag{1}$$

about a nanobar, with $\mu_\mathrm{base}$ the profile's mean molecular mass at that level. The cross section is the hydrogen photoionisation cross section of Murray-Clay et al. (2009)[^cite-murrayclay2009] at their representative photon energy $h\nu_0 = 20$ eV, $\sigma_{\nu_0,\mathrm{H}} = 6 \times 10^{-18} (h\nu_0 / 13.6\ \mathrm{eV})^{-3}$ cm², used for every composition. Because $\mu_\mathrm{base}$ and $R_\mathrm{base}$ depend on the level the pressure selects, the base is found by fixed-point iteration on the profile.

Two settings change the base:

- `base_method` chooses how the base is found:
    - `'lopez'` (default) solves Eq. (1).
    - `'fixed_pressure'` takes the pressure `P_base_fixed` (default 5 Pa).
    - `'boreas'` takes the XUV radius of the optional BOREAS solver. If BOREAS is absent or finds no solution, the code uses `'lopez'` and raises the flag `base_method_fallback`.
- `base_out_of_range` chooses what happens when the profile does not reach $P_\mathrm{base}$:
    - `'clamp'` (default) uses the nearest level that the profile has. This is the profile top if $P_\mathrm{base}$ lies above it, or the bottom level if the atmosphere is too thin to absorb the XUV light. The flag `base_clamped` is raised, and `base_clamp_decades` gives the distance in decades of pressure.
    - `'extend'` places a base above the profile top on the extended upper structure of the [hydrostatic branch](hydrostatic.md) and raises `base_extended`. If that structure ends below the base, the clamp stays, with the flag `base_extension_truncated`.

## The wind temperature

**The flux.** All properties of the wind on this page are evaluated at the surface-averaged flux $F_\mathrm{XUV}/4$: its temperature, its ionisation, its base ion density, and its Knudsen number at the sonic point. The planet intercepts the light on a disc, and Eqs. (3) and (8) spread that power over the whole sphere, whose area is four times larger.

Murray-Clay et al. (2009)[^cite-murrayclay2009] evaluate the wind at the substellar flux instead and apply it over the whole sphere. At a fixed wind temperature that doubles the [recombination-limited rate](#the-recombination-limited-rate). The wind is also hotter at the substellar flux, which raises the rate further, to 2 to 7 times on the states tested. The factor is largest on heavy atmospheres near their wind onset, where the wind temperature moves fastest with flux.

With `base_method = 'boreas'` the BOREAS solver receives the incident flux and applies its own geometry, so its wind base does not share this convention.

**The balance.** The wind temperature $T_\mathrm{w}$ is not assumed to be the canonical $10^4$ K. A thermostat balances local photoionisation heating against radiative cooling at the wind base:

- The number density is $n_\mathrm{base} = P_\mathrm{base} / (k_\mathrm{B} T_\mathrm{base})$ (m⁻³), with $T_\mathrm{base}$ the profile temperature at the base. It stays fixed while the code searches for $T_\mathrm{w}$.
- The composition is atomised: every molecule at the base is split into its atoms, and $y_j$ is the resulting mole fraction of element $j$.

$T_\mathrm{w}$ is the root of

$$\begin{aligned} (1 - f_+)\, n_\mathrm{base}\, \sigma_{\nu_0}\, \frac{F_\mathrm{XUV}/4}{h\nu_0}\, \left(h\nu_0 - E_\mathrm{ion}\right) \;=\;& Q_\mathrm{lines} + Q_{\mathrm{CO_2}} + Q_\mathrm{O} \\ &+ \tfrac{3}{2}\, k_\mathrm{B} T_\mathrm{w}\, \alpha_\mathrm{rec}(T_\mathrm{w})\, f_+^2\, n_\mathrm{base}^2 \end{aligned} \tag{2}$$

Every term is a power per unit volume (W m⁻³). `diagnostics['thermostat']` gives the terms in cgs units (erg s⁻¹ cm⁻³). $\alpha_\mathrm{rec}$ is the recombination coefficient, the case B value $\alpha_\mathrm{B}$ of Eq. (5).

### Photoionisation heating

The left side is the photoionisation heating rate in the monochromatic-front approximation. Each ionisation leaves $h\nu_0 - E_\mathrm{ion}$ in the gas, with $h\nu_0$ the front's photon energy, $E_\mathrm{ion}$ its ionisation potential, and $\sigma_{\nu_0}$ its photoionisation cross section. $f_+$ is the ionisation fraction from local photoionisation-recombination balance, $f_+^2 / (1 - f_+) = \sigma_{\nu_0} (F_\mathrm{XUV}/4) / (h\nu_0\, \alpha_\mathrm{rec}\, n_\mathrm{base})$. Each element $j$ has a front of its own, with a photon energy $h\nu_j$, an ionisation threshold $E_j$, and a photoionisation cross section $\sigma_{\nu,j}$:

| Element | $h\nu_j$ (eV) | $E_j$ (eV) | $\sigma_{\nu,j}$ (cm²) | Source |
|---|---|---|---|---|
| Hydrogen | 20 | 13.6 | $1.89 \times 10^{-18}$ | Murray-Clay et al. (2009)[^cite-murrayclay2009] |
| Helium | 33.6 | 24.59 | $4.38 \times 10^{-18}$ | Threshold and cross section at 33.6 eV from Verner et al. (1996)[^cite-verner1996] |
| Heavier elements | 33.6 | 14.53 | $10^{-17}$ | Photon energy and cross section of nitrogen from Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], threshold of nitrogen from NIST |

The constants of Eq. (2) describe an average atom of the gas. They are fixed by three sums over all elements: the cross section, the ionisation rate per unit flux, and the heating rate per unit flux,

$$\begin{gathered} \sigma_{\nu_0} = \sum_j y_j \sigma_{\nu,j}, \qquad \frac{\sigma_{\nu_0}}{h\nu_0} = \sum_j \frac{y_j \sigma_{\nu,j}}{h\nu_j}, \\ \sigma_{\nu_0} \left(1 - \frac{E_\mathrm{ion}}{h\nu_0}\right) = \sum_j y_j \sigma_{\nu,j} \left(1 - \frac{E_j}{h\nu_j}\right) \end{gathered}$$

The photon energy $h\nu_0$ is then the energy the gas absorbs divided by the number of photons it absorbs. Heavier atoms absorb about five times more per atom than hydrogen. A mixture therefore lies closer to their front than its mole fractions suggest: steam has $h\nu_0 = 28.3$ eV.

### Radiative cooling

Four terms stand on the right, each with its own setting, and at least one must stay on:

- $Q_\mathrm{lines}$ (`cool_atomic`): atomic line cooling by H, C, C$^+$, N, N$^+$, O, and O$^+$, in three-level statistical equilibrium under electron impact, with every emitted photon escaping. This is the treatment of Chatterjee & Pierrehumbert (2026), their Eqs. (26) to (30), on the atomic data of Nakayama et al. (2022)[^cite-nakayama2022]. The hydrogen system carries Lyman alpha.
- $Q_{\mathrm{CO_2}}$ (`cool_co2_band`): the CO$_2$ 15 micron band (Johnstone et al. 2018[^cite-johnstone2018]). It is a coolant of the region near the base, evaluated on molecular abundances, with the photon escape probability of their Eq. (38) taken for the CO$_2$ column above the base in hydrostatic balance, $X_{\mathrm{CO_2}} P_\mathrm{base} / (\mu_\mathrm{base}\, g_\mathrm{base})$ (molecules m⁻²). Here $X_{\mathrm{CO_2}}$ is the mole fraction of CO$_2$ at the base, and $\mu_\mathrm{base}$ and $g_\mathrm{base}$ are those of Eq. (1).
- $Q_\mathrm{O}$ (`cool_o_finestructure`): the atomic oxygen fine-structure lines at 63 and 147 micron, from the same source.
- The last term (`cool_recombination`): the continuum part of recombination cooling.

### Temperature limits

For $T_\mathrm{eq} \geq 50\,000$ K, the solver returns $50\,000$ K with `thermostat_clamped = 'high'` and skips the scan. Otherwise the solver scans upwards from $T_\mathrm{eq}$ to $50\,000$ K. It selects the first crossing where heating drops from above the cooling rate to or below it. If there is no such crossing, $T_\mathrm{w}$ is set to an edge of the range, and the flag `thermostat_clamped` names the edge:

- `'low'`: cooling matches or exceeds heating at $T_\mathrm{eq}$, so $T_\mathrm{w} = T_\mathrm{eq}$.
- `'high'`: heating exceeds cooling at $T_\mathrm{eq}$ and still exceeds it at $50\,000$ K, so $T_\mathrm{w} = 50\,000$ K.

A high clamp is expected at dense bases, where electron densities far above the critical densities of the forbidden lines quench the line coolants and the wind runs hot. The upper edge is a validity limit. Raising it finds a root near $10^5$ K, but gas at that temperature is fully ionised, and the neutral atoms and singly charged ions that cool the gas in this model are gone. A clamp alone does not establish thermal balance. Both the recombination-limited rate and the sonic-point Knudsen number depend on the temperature at that edge.

**Where this is checked.** The [thermostat tests](../../Validation/thermostat.md) check the heating and cooling terms.

## The energy-limited rate

If a fraction $\epsilon$ of the intercepted XUV power lifts gas out of the tidally reduced well, the rate is that power divided by the escape energy per unit mass. The dispatcher uses the form of Erkaev et al. (2007)[^cite-erkaev2007], their Eq. (21), which is `scaling=2` of the [energy-limited entry point](../energy_limited.md):

$$\dot{M}_\mathrm{EL} \;=\; \frac{\epsilon\,\pi\,F_\mathrm{XUV}\,R_\mathrm{p}\,R_\mathrm{XUV}^2}{G\,M_\mathrm{p}\,K(\xi)}, \qquad R_\mathrm{XUV} = R_\mathrm{ph} \tag{3}$$

with $K$ and $\xi = R_\mathrm{Hill}/R_\mathrm{p}$ from [Eq. (2) of the overview](../regimes.md#tidal-geometry). The absorbing disc $\pi R_\mathrm{XUV}^2$ is taken at the photospheric working level and the barrier $G M_\mathrm{p} K / R_\mathrm{p}$ at the interior radius. The factor $\pi$ spreads the intercepted power over the full surface and is not a dayside cross section.

The setting `efficiency_mode` chooses the efficiency $\epsilon$:

- `'fixed'` (default) takes the setting `efficiency` (default 0.1).
- `'caldiroli'` takes the fitted evaporation efficiency $\eta$ of Caldiroli et al. (2022)[^cite-caldiroli2022], their Appendix A.1. It depends on the reduced potential $K G M_\mathrm{p} / R_\mathrm{p}$ and on the XUV flux over the mean density of the planet. Their $\eta$ is defined against an $R_\mathrm{p}^3$ geometry, so it is converted to $\epsilon = \eta\, (R_\mathrm{p}/R_\mathrm{XUV})^2$ before use.

Two limits of the fit raise flags. Below its flux bound it has no value, so the fixed efficiency is used (`caldiroli_below_flux_bound` and `efficiency_fallback_fixed`). Outside the range of potentials and fluxes that it was fitted on, its value is still used (`caldiroli_out_of_box`).

## The recombination-limited rate

At high flux the energy absorbed at the base is spent ionising and is re-radiated on recombination, so the base ionisation, not the energy budget, sets the rate. The calculation is the analytic one of Murray-Clay et al. (2009)[^cite-murrayclay2009], their Section 3.2, generalised to any atomised composition with the mean-mass rule of Lopez (2017)[^cite-lopez2017]. With hydrogen fully ionised, the heavier atoms singly ionised, and the electrons counted among the particles, the wind's mean mass per ion and per particle, its sound speed, sonic radius, and base Jeans parameter are

$$\begin{gathered} \mu_+ = \sum_j y_j A_j, \qquad \mu_\mathrm{w} = \frac{\mu_+}{2}, \\ c_\mathrm{s} = \sqrt{\frac{k_\mathrm{B} T_\mathrm{w}}{\mu_\mathrm{w} m_\mathrm{p}}}, \qquad R_\mathrm{s} = \frac{G M_\mathrm{p}}{2 c_\mathrm{s}^2}, \qquad \lambda_\mathrm{b} = \frac{G M_\mathrm{p}}{R_\mathrm{base}\, c_\mathrm{s}^2} \end{gathered} \tag{4}$$

with $A_j$ the atomic mass of element $j$ in atomic mass units. The code multiplies by the proton mass where Lopez writes the hydrogen atom mass. The recombination coefficient is the mole-fraction-weighted case B set,

$$\alpha_\mathrm{B}(T_\mathrm{w}) \;=\; \sum_j y_j\, \alpha_{\mathrm{B},j}(10^4\ \mathrm{K}) \left(\frac{T_\mathrm{w}}{10^4\ \mathrm{K}}\right)^{-0.9} \tag{5}$$

with hydrogen's $2.7 \times 10^{-13}$ cm³ s⁻¹ and its $T^{-0.9}$ scaling from Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (7), and archival values at $10^4$ K for He ($2.81 \times 10^{-13}$ cm³ s⁻¹), C ($2.40 \times 10^{-13}$), N ($2.61 \times 10^{-13}$), and O ($1.41 \times 10^{-13}$). These take hydrogen's exponent as an approximation. Other elements take oxygen's value.

### From the base to the sonic point

Balancing photoionisation of the unit-optical-depth column against recombination removes the cross section and fixes the base ion density,

$$n_+ \;=\; \sqrt{\frac{(F_\mathrm{XUV}/4)\, G M_\mathrm{p}}{h\nu_0\, \alpha_\mathrm{B}\, c_\mathrm{s}^2\, R_\mathrm{base}^2}} \tag{6}$$

with $h\nu_0$ the front energy of Eq. (2) and the surface-averaged flux of the section above. An isothermal Parker wind carries the base mass density $n_+\, \mu_+\, m_\mathrm{p}$ to the sonic point, and the rate is the mass flux there over the sonic sphere:

$$\dot{M}_\mathrm{RR} \;=\; 4\pi\, \rho_\mathrm{s}\, c_\mathrm{s}\, R_\mathrm{s}^2, \qquad \rho_\mathrm{s} = n_+\, \mu_+\, m_\mathrm{p}\; e^{\,3/2 - \lambda_\mathrm{b} + \mathcal{M}_\mathrm{b}^2/2} \tag{7}$$

The barometric factor $e^{\,3/2 - \lambda_\mathrm{b} + \mathcal{M}_\mathrm{b}^2/2}$ is the exact isothermal Bernoulli value, with $\mathcal{M}_\mathrm{b}$ the Mach number of the Parker wind at the base, the $\mathcal{M}$ of [boil-off](boiloff.md), Eq. (3), with $x = R_\mathrm{base}/R_\mathrm{s} = 2/\lambda_\mathrm{b}$. It reaches 1 at $\lambda_\mathrm{b} = 2$, where the base is the sonic point. The analytic estimate of Murray-Clay et al. omits the kinetic energy at both levels and carries $e^{\,2 - \lambda_\mathrm{b}}$. When the sonic radius falls below the base, $R_\mathrm{s}$ is floored at $R_\mathrm{base}$ with $\rho_\mathrm{s}$ the base density (no barometric factor), and the state is flagged `subcritical_sonic`. At a fixed wind temperature the rate rises as $F_\mathrm{XUV}^{1/2}$, the analytic exponent, where the numerical models of Murray-Clay et al. give 0.6. The thermostat warms the wind with flux, which raises the barometric factor, so the recombination-limited rate rises faster: as $F_\mathrm{XUV}^{0.75}$ from 3 to 300 W m⁻² on a 1 Earth-mass carbon dioxide atmosphere.

## The photon-limited rate

A third limit counts photons rather than energy. Where recombination is slow and every escaping particle is ionised once, each intercepted ionising photon removes at most one particle. This is Eq. (10) of Owen & Alvarez (2016)[^cite-owenalvarez2016], generalised from pure hydrogen, with the photon energy of Eq. (2) and the mass per ion of Eq. (4):

$$\dot{M}_\mathrm{PL} \;=\; \pi R_\mathrm{XUV}^2\, \frac{F_\mathrm{XUV}}{h\nu_0}\, \mu_+ m_\mathrm{p} \tag{8}$$

It is evaluated on the disc of the energy-limited rate, so the two share one photon budget and their ratio $\dot{M}_\mathrm{EL} / \dot{M}_\mathrm{PL} = \epsilon / \epsilon_\mathrm{PL}$ does not depend on the absorbing radius. Here

$$\epsilon_\mathrm{PL} \;=\; \frac{G M_\mathrm{p}\, K\, \mu_+ m_\mathrm{p}}{h\nu_0\, R_\mathrm{p}} \tag{9}$$

is the fraction of a photon's energy that lifting one particle out of the well costs. The dispatcher reports it as `diagnostics['hydrodynamic']['efficiency_photon_limit']`. For $\epsilon > \epsilon_\mathrm{PL}$ the photon rate lies below the energy-limited rate. It sets the XUV wind rate only if enabled and below the recombination rate too ([examples](#measured-behaviour)). The [limitations page](../limitations.md) explains why the count is an estimate rather than a bound.

## The hydrodynamic candidate

The three limits combine as

$$\dot{M}_\mathrm{hyd} \;=\; \min\left(\dot{M}_\mathrm{EL},\ \dot{M}_\mathrm{RR},\ \dot{M}_\mathrm{PL}\right) \tag{10}$$

and the smallest names the sub-label, `hydrodynamic:EL`, `hydrodynamic:RR`, or `hydrodynamic:PL`. `photon_limit = False` removes $\dot{M}_\mathrm{PL}$ from the minimum and `recombination_limit = False` removes $\dot{M}_\mathrm{RR}$. With both off the wind is the energy-limited rate alone, the configuration most of the literature computes. The recombination-limited rate is still evaluated when it is off, because the collisionality switch reads its sonic point, so the switch's verdict does not move with that setting.

**What an RR label means.** The minimum can select the recombination-limited rate for two physically different reasons:

- the recombination-limited base ionisation of Eq. (6) sets the rate, which is what the label names,
- the barometric factor of Eq. (7) is tiny at large $\lambda_\mathrm{b}$, so the wind cannot carry material to the sonic point, and calling the result recombination-limited would be a category error.

The barometric factor, reported as `diagnostics['hydrodynamic']['rr_chain']['barometric_factor']`, separates them: near 1 the sonic-point density is the base density, while several decades below 1 the rate is small because the wind is throttled. A state with the flag `subcritical_sonic` is an exception. Its factor is set to 1 because the sonic radius was floored at the base, so the value says nothing about the wind. The flux scaling does not separate them, since the base ion density follows $\sqrt{F_\mathrm{XUV}}$ at every $\lambda_\mathrm{b}$. The flux at which the sub-labels cross depends on the wind temperature, which enters through the sound speed, the barometric exponent, and the recombination coefficient.

## Measured behaviour

Numbers measured with this code. The planets have a circular orbit around a star of 1 solar mass, and an envelope is 90% H$_2$ and 10% He.

- $\epsilon_\mathrm{PL}$ is 0.032 for a 1 Earth-mass, 1.05 Earth-radius envelope at 0.1 au, and 0.052 at 2 Earth masses and 1.3 Earth radii, so at the default efficiency of 0.1 the photon rate is lower than the energy-limited rate in both cases. On the 2 Earth-mass envelope at $T_\mathrm{eq} = 600$ K the recombination limit takes over near 2200 W m⁻². For a CO$_2$ atmosphere on a planet of 1 Earth mass and 1 Earth radius at 0.0775 au, $\epsilon_\mathrm{PL}$ is 0.26.
- On the same CO$_2$ planet at $T_\mathrm{eq} = 600$ K, the band carries 13% of the cooling at the wind temperature the thermostat selects under $F_\mathrm{XUV} = 1$ W m⁻², 1.4% under 10, and 0.03% under 1000 W m⁻². At a base held at 1000 to 3000 K under 10 W m⁻² it carries 37 to 54%. Without the overlying column its escape probability would sit at the ceiling of 0.5, about a hundred times too high at the default wind base, and the band would carry 87 to 90% at those base temperatures.

[^cite-lopez2017]: E. D. Lopez, *[Born dry in the photoevaporation desert: Kepler's ultra-short-period planets formed water-poor](https://doi.org/10.1093/mnras/stx1558)*, Monthly Notices of the Royal Astronomical Society, 472, 245-253, 2017. [SciX](https://scixplorer.org/abs/2017MNRAS.472..245L/abstract).

[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).

[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).

[^cite-nakayama2022]: A. Nakayama, M. Ikoma, N. Terada, *[Survival of Terrestrial N₂-O₂ Atmospheres in Violent XUV Environments through Efficient Atomic Line Radiative Cooling](https://doi.org/10.3847/1538-4357/ac86ca)*, The Astrophysical Journal, 937, 72, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...937...72N/abstract).

[^cite-johnstone2018]: C. P. Johnstone, M. Güdel, H. Lammer, K. G. Kislyakova, *[Upper atmospheres of terrestrial planets: Carbon dioxide cooling and the Earth’s thermospheric evolution](https://doi.org/10.1051/0004-6361/201832776)*, Astronomy & Astrophysics, 617, A107, 2018. [SciX](https://scixplorer.org/abs/2018A%26A...617A.107J/abstract).


[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).

[^cite-caldiroli2022]: A. Caldiroli, F. Haardt, E. Gallo, R. Spinelli, I. Malsky, E. Rauscher, *[Irradiation-driven escape of primordial planetary atmospheres. II. Evaporation efficiency of sub-Neptunes through hot Jupiters](https://doi.org/10.1051/0004-6361/202142763)*, Astronomy & Astrophysics, 663, A122, 2022. [SciX](https://scixplorer.org/abs/2022A%26A...663A.122C/abstract).

[^cite-owenalvarez2016]: J. E. Owen, M. A. Alvarez, *[UV Driven Evaporation of Close-in Planets: Energy-limited, Recombination-limited, and Photon-limited Flows](https://doi.org/10.3847/0004-637X/816/1/34)*, The Astrophysical Journal, 816, 34, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...816...34O/abstract).
[^cite-verner1996]: D. A. Verner, G. J. Ferland, K. T. Korista, D. G. Yakovlev, *[Atomic Data for Astrophysics. II. New Analytic Fits for Photoionization Cross Sections of Atoms and Ions](https://doi.org/10.1086/177435)*, The Astrophysical Journal, 465, 487, 1996. [SciX](https://scixplorer.org/abs/1996ApJ...465..487V/abstract).
