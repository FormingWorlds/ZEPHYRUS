# The collisionality switch

A fluid wind exists only if the gas is still collisional where it becomes supersonic. Where it is not, molecules leave one by one from an exobase and the [hydrostatic branch](hydrostatic.md) gives the rate. The switch between the two compares the mean free path with the scale height at the sonic point of the [hydrodynamic wind](wind.md). It is not applied while the [boil-off criterion](boiloff.md) holds. Symbols shared across the section are in the [notation tables](../regimes.md#notation).

## The Knudsen number at the sonic point

Following Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], their Eqs. (17) and (18),

$$\mathrm{Kn}_\mathrm{s} \;=\; \frac{\ell_\mathrm{s}}{H_\mathrm{s}}, \qquad \ell_\mathrm{s} = \frac{1}{\sqrt{2}\,\sigma_\mathrm{C}\, n_\mathrm{s}}, \qquad H_\mathrm{s} = \frac{(1+\gamma)\, R_\mathrm{s}}{4 + \sqrt{2}\sqrt{5 - 3\gamma}}, \qquad n_\mathrm{s} = \frac{\rho_\mathrm{s}}{\mu_+ m_\mathrm{p}} \tag{1}$$

where $\ell_\mathrm{s}$ is the Maxwell mean free path (m) and $H_\mathrm{s}$ the scale height (m) at the sonic radius $R_\mathrm{s}$ (m). $n_\mathrm{s}$ is the number density of heavy particles at the sonic point (m⁻³). It follows from the sonic-point density $\rho_\mathrm{s}$ (kg m⁻³) and the mass per ion $\mu_+$ of the [recombination-limited rate](wind.md#the-recombination-limited-rate), with the proton mass $m_\mathrm{p}$. $\gamma$ is the polytropic index (`gamma_wind`, 1 to 5/3), and the default of 1 is an isothermal wind. The result carries $\mathrm{Kn}_\mathrm{s}$ as `diagnostics['knudsen']['kn_sc']`.

$\sigma_\mathrm{C}$ (m²) is the collision cross section of the atomised mixture at the wind temperature, their Eq. (25),

$$\sigma_\mathrm{C} \;=\; \sum_j y_j\, \sigma_j(T_\mathrm{w}) \tag{2}$$

where $y_j$ is the mole fraction of element $j$ in the atomised composition of the wind base (every molecule split into its atoms), and $\sigma_j(T_\mathrm{w})$ is the collision cross section (m²) of element $j$ at the wind temperature $T_\mathrm{w}$ (K). The diagnostics hold $\sigma_\mathrm{C}$ as `sigma_c` in the same group.

Each element's cross section comes from the first available source in a fixed order. `diagnostics['knudsen']['provenance']` names the source of each element with the class in brackets:

1. For C, N, and O, tabulated collision integrals (`'laricchiuta'`). They give the momentum-transfer cross section $\pi s^2 \Omega^{(1,1)*}$, with $s$ the collision diameter of the pair and $\Omega^{(1,1)*}$ its reduced collision integral (Laricchiuta et al. 2009[^cite-laricchiuta2009], their Eqs. (2) to (4)). The [laboratory comparison](../../Validation/knudsen.md) tests four molecular viscosities. These use a different integral, $\Omega^{(2,2)*}$, so they do not directly test atomic momentum transfer.
2. For hydrogen (`'zk90-scaled'`), an inversion of the diffusion coefficient (Zahnle et al. 1990[^cite-zahnle1990], their Eq. (30), on the compilation of Zahnle & Kasting 1986[^cite-zahnle1986]).
3. For all other elements, a hard sphere $\pi (2 r_\mathrm{vdW})^2$ with the van der Waals radius $r_\mathrm{vdW}$ (`'geometric-vdw'`). It has no temperature dependence and is too large by a factor of a few at $10^4$ K. This makes $\mathrm{Kn}_\mathrm{s}$ too low and favours a wind verdict.

Seven elements (Al, P, Cl, K, Ca, Ti, V) have no tabulated radius. They take an assumed radius of 1.5 Å and the class `'geometric-assumed-radius'`. No entry in `flags` marks a hard sphere or an assumed radius, so read `provenance`. The table of radii in `zephyrus.composition` names its sources, and the [knudsen validation page](../../Validation/knudsen.md) discusses the gaps.

The cross sections are neutral-neutral, while the wind can be substantially ionised. This is the neutral onset, which Chatterjee & Pierrehumbert choose deliberately. Including the ion channels would shorten the mean free path and lower $\mathrm{Kn}_\mathrm{s}$, so the switch errs toward hydrostatic verdicts on an ionised wind ([limitations](../limitations.md)).

## The threshold and its band

A state with $\mathrm{Kn}_\mathrm{s}$ at or below the threshold $\mathrm{Kn}_\mathrm{c}$ (`kn_crit`) sustains the wind, and the hydrodynamic candidate is admitted. Above it, the gas decouples before reaching sonic conditions, and the hydrostatic candidate takes the place of the wind. If the exosphere is unstable, the wind still competes ([hydrostatic escape](hydrostatic.md#the-exosphere-stability-test)). The switch does not decide on the other two candidates, the residual and the transfer through L1, which can compete on either side ([how the rate is chosen](../regimes.md#how-the-rate-is-chosen)).

The default threshold is 1, and its physical band is 0.1 to 3. The two ends come from different arguments:

- Kinetic simulations place the transition near 0.1 when the heating is deposited in a sharp layer and near 1 when it is distributed (Johnson et al. 2013[^cite-johnson2013]). The lower part of the band is the physics of the heating geometry, not tuning freedom.
- The upper edge is not Johnson's number. Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026] argue, citing the same work, that the energy limit may survive to a sonic Knudsen number of 1 to 3 or beyond, and call how far it survives an open question.

The diagnostics report the label at both band edges beside every verdict (`diagnostics['knudsen']['counterfactual_labels']`). Each is the label that a dispatch with `kn_crit` at that edge returns when no previous branch is supplied. The edge moves both the switch and the fluid condition of the [L1 transfer](roche.md#where-the-transfer-applies). A state that neither of them decides reports the same label at both edges.

## Hysteresis

For a time-stepping caller, supplying the previous result's `rate_branch` as `prev_regime` opens a hysteresis window. The threshold becomes $h\,\mathrm{Kn}_\mathrm{c}$ while leaving a hydrodynamic state and $\mathrm{Kn}_\mathrm{c}/h$ while leaving a hydrostatic one, with $h$ the setting `kn_hysteresis` (default 1.5). $h = 1$ switches the window off, and a value below 1 raises a `ValueError`. An evolutionary track then cannot switch back and forth between branches on numerical noise. Pass `rate_branch` and not `regime`: a wind renamed `roche_overflow` by the Roche screen is still a wind, but its `regime` label opens no window and raises no error. After a boil-off or an L1 transfer the switch stays sharp. The flag `hysteresis_active` marks a moved threshold, and `diagnostics['knudsen']['threshold_applied']` holds its value.

## Measured behaviour

At high XUV flux a heavy atmosphere is almost fully ionised at the wind base, so cross sections for neutral atoms describe it worst there. On a planet of 0.1 Earth masses and 0.5 Earth radii with 80% N$_2$ and 20% O$_2$ at 600 K, the ionisation fraction at the base (`f_plus_base` in `diagnostics['hydrodynamic']['rr_chain']`) is above 0.99 at $F_\mathrm{XUV} = 10^5$ W m⁻².

[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).

[^cite-laricchiuta2009]: A. Laricchiuta, D. Bruno, M. Capitelli, C. Catalfamo, R. Celiberto, G. Colonna, P. Diomede, D. Giordano, C. Gorse, S. Longo, D. Pagano, F. Pirani, *[High temperature Mars atmosphere. Part I: transport cross sections](https://doi.org/10.1140/epjd/e2009-00192-7)*, The European Physical Journal D, 54, 607-612, 2009. [SciX](https://scixplorer.org/abs/2009EPJD...54..607L/abstract).

[^cite-zahnle1990]: K. Zahnle, J. F. Kasting, J. B. Pollack, *[Mass fractionation of noble gases in diffusion-limited hydrodynamic hydrogen escape](https://doi.org/10.1016/0019-1035(90)90050-J)*, Icarus, 84, 502-527, 1990. [SciX](https://scixplorer.org/abs/1990Icar...84..502Z/abstract).

[^cite-zahnle1986]: K. J. Zahnle, J. F. Kasting, *[Mass fractionation during transonic escape and implications for loss of water from Mars and Venus](https://doi.org/10.1016/0019-1035(86)90051-5)*, Icarus, 68, 462-480, 1986. [SciX](https://scixplorer.org/abs/1986Icar...68..462Z/abstract).

[^cite-johnson2013]: R. E. Johnson, A. N. Volkov, J. T. Erwin, *[Molecular-kinetic Simulations of Escape from the Ex-planet and Exoplanets: Criterion for Transonic Flow](https://doi.org/10.1088/2041-8205/768/1/L4)*, The Astrophysical Journal Letters, 768, L4, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...768L...4J/abstract).
