# Troubleshooting the dispatcher

A regime verdict looks wrong, or a flag fired and you want to know whether it matters. On this page, each section starts from a symptom and points to what to check. Every flag and diagnostics key is defined in the [dispatch results reference](../Reference/results.md), and the physics is on the [escape regimes](../Explanations/regimes.md) page. This page sits between them and starts from what you observed.

Start with the two questions that dispose of most surprises:

1. **Is the rate physically meaningful at all?** One proton per year through the surface, about $5.3 \times 10^{-35}$ kg s⁻¹, is the smallest rate with content. Below it, the label is describing an outflow that does not exist.
2. **Was the state near a regime boundary?** `diagnostics['knudsen']['counterfactual_labels']` gives the label the state would get at each edge of the collisionality criterion's band. If the two agree, the verdict does not depend on where in the band the threshold sits. If they disagree, the state sits inside a transition band and the label depends on where the threshold is set, not on the planet.

## The rate is zero, or absurdly small

**Symptom.** A `hydrostatic` verdict returns $10^{-70}$ kg s⁻¹ or smaller.

**Cause.** Nothing is wrong. Jeans escape depends exponentially on the Jeans parameter at the exobase, and a heavy species on a strongly bound planet sits at a Jeans parameter of hundreds. Read `diagnostics['hydrostatic']['detail']['species'][name]['lambda_exo']`: above roughly 30, the exponential has already taken the rate out of physical relevance.

**What to do.** Report no escape rather than the number. If you expected loss here, the missing physics is probably not thermal: the nonthermal channels that actually remove heavy species from a real exosphere are absent everywhere in ZEPHYRUS, which is what `hydrostatic_lower_limit` says on every hydrostatic result. A trace of a light species changes the picture completely, because it escapes at the diffusion-limited supply rate rather than its own Jeans rate.

## The bulk rate barely responds to the exobase temperature

**Symptom.** A hydrostatic verdict whose rate is insensitive to `T_exo_value`, against the documented exponential sensitivity.

**Cause.** The species carrying the rate is supply limited, not Jeans limited. The species that carries no cap at all is `diagnostics['hydrostatic']['detail']['dominant']`, which supplies itself. Compare `phi_jeans` against `phi_diffusion` in `diagnostics['hydrostatic']['detail']['species'][name]`: when the diffusion-limited supply is much smaller than the Jeans flux, half their harmonic mean approaches the supply and the exobase temperature has little effect on the rate.

**What to do.** Nothing, but do not report the insensitivity as a general property of the branch: the heavy species in the same result will be moving by orders of magnitude over the same temperature range.

## `thermostat_clamped` fired

**Symptom.** The wind temperature sits at an edge of its range, at $50\,000$ K (`'high'`) or at the equilibrium temperature (`'low'`). The flag appears on hydrodynamic and on hydrostatic results.

**Cause.** The local heating against cooling balance had no root in the bracket. At a dense wind base this is physical: electron densities far above the critical densities of the forbidden lines quench the line coolants collisionally, so nothing balances the heating and the wind runs hot. At a low XUV flux, mostly on atmospheres that cool well such as CO$_2$, the cooling is already stronger than the heating at the equilibrium temperature, and the wind is held there.

**What to do.** Read `diagnostics['hydrodynamic']['T_wind']` and decide whether that temperature is one you are willing to carry. It propagates: the sound speed, the barometric exponent, and the recombination coefficient all depend on it, so it moves the boundaries between the hydrodynamic sub-labels. It also sets the sonic radius and the speed there, and with them the Knudsen number that decides between a wind and hydrostatic escape. The thermostat evaluates one level and does not model the temperature structure through the sonic region, which is the limitation behind the clamp.

## `subcritical_sonic` fired

**Symptom.** The flag on a hydrodynamic or a hydrostatic result.

**Cause.** The isothermal sonic radius $R_\mathrm{s} = G M_\mathrm{p} / (2 c_\mathrm{s}^2)$ came out below the wind base, which happens when the base Jeans parameter $\lambda_\mathrm{b} = G M_\mathrm{p} / (R_\mathrm{base} c_\mathrm{s}^2)$ drops below 2. The gas at the base is then already unbound in the isothermal sense: there is no subsonic region above the base for a wind to accelerate through, so there is no transonic point to anchor a rate on. The branch responds by flooring the sonic radius at the base and dropping the barometric factor, which keeps the rate finite and continuous, and flags that it did.

Physically, a state in that corner is not an XUV wind launched at an ionisation front. It is the blow-off corner, where the whole upper atmosphere streams away, the transonic point sits below the base, and the rate is set by the energy supplied rather than by radiation. The boil-off branch, admitted by the restricted Jeans parameter, describes that corner. A result with the label `boiloff` does not carry the flag.

**What to do.** Read `diagnostics['hydrodynamic']['rr_chain']['lambda_b']` and `diagnostics['hydrodynamic']['selection_mechanism']` together, then split by which candidate won:

- `EL-selected` or `PL-selected`: the rate counts energy or photons and never used the sonic point, so it survives the condition intact. The Knudsen number is then evaluated at the wind base, and it can still decide between a wind and hydrostatic escape.
- `RR-selected:subcritical-floor`: the number is a floored placeholder rather than a rate, because the minimum compared a real energy-limited rate against a formula evaluated outside its own domain. Compare against the bolometric candidate in `diagnostics['bolometric']` before using it, and expect the label to be one of the extreme ones.

## The label is `hydrodynamic:RR` and you want to know why

**Symptom.** A recombination-limited verdict, and the question of whether recombination is what limited it.

**Cause.** The minimum over the hydrodynamic limits can select the recombination-limited rate for two physically different reasons. One is genuine saturation: the base ion density follows photoionisation against recombination balance, so the rate grows as $\sqrt{F_\mathrm{XUV}}$ while the energy-limited rate grows linearly, and the former wins at high flux. The other is barometric suppression: at large $\lambda_\mathrm{b}$ the isothermal wind is exponentially throttled between the base and the sonic point, and the smallness has nothing to do with radiation.

**What to do.** Read `diagnostics['hydrodynamic']['rr_chain']['barometric_factor']`, the fraction of the base density that survives to the sonic point. Near 1 the sonic-point density is the base density and the rate is set by the recombination-limited base ionisation, which is the mechanism the label names. Several decades below 1 the rate is small mostly because the isothermal wind cannot carry material that far, and attributing the smallness to recombination misplaces it.

Do not expect `selection_mechanism` to answer this. It reports which candidate won, `EL-selected`, `RR-selected`, or `RR-selected:subcritical-floor`, and nothing about why. A threshold on the base Jeans parameter cannot make that separation either: the canonical recombination-limited case of the literature sits near $\lambda_\mathrm{b} = 5.5$, where a fixed cut would have to be chosen with no published basis.

The flux scaling will not separate them either: the base ion density follows $\sqrt{F_\mathrm{XUV}}$ at every $\lambda_\mathrm{b}$ in this chain, so a fitted exponent sits near 1/2 whichever case holds, departing from it only where the thermostat is still moving the wind temperature quickly with flux. Use the factor, and do not describe a strongly suppressed point as recombination limited in text or in a figure legend.

## `base_clamped` fired

**Symptom.** The wind base sits at the profile top, at the Hill radius, or on a thin atmosphere at the profile bottom, with a clamp distance of several decades. The flag reaches `flags` when the XUV wind won the rate, when the result is hydrostatic, or when a transfer through L1 launched on the wind's column leaves on at least a part of the orbit, and `diagnostics['base_level']['flags']` reports it on every call.

**Cause.** At the top, the profile does not extend to the pressure where XUV photons are absorbed, near a nanobar. An isothermal hydrogen envelope, in particular, becomes unbound and truncates well below that. A base beyond the Hill radius is moved to the Hill radius, whatever the profile, and the clamp distance is then the one between the profile there and the physical base. At the bottom, the atmosphere is too thin to absorb the XUV before the surface, so the base sits on the bottom level. The radius of the base also sets the energy-limited and photon-limited rates, which grow with its square.

**What to do.** The base level is $\bar{m} g / \sigma_{\nu_0}$, so where it sits depends on the state: a few nanobars on an Earth-mass carbon dioxide planet, and below a nanobar on a low-gravity hydrogen envelope, where a profile stopping at a nanobar still misses it. A base moved to the Hill radius keeps the flag however far the profile reaches. If its `p_heated_Pa` equals the pressure of the profile top, extend the profile all the same, because the heated gas is then too dense. For a base at the profile top, extend the profile past the `p_physical_Pa` the diagnostics report for the state at hand rather than trusting one number for all of them. A clamp at the top also matters on a `hydrostatic` result. The collisionality switch reads the rate and the temperature of the wind, which both depend on the base, so a clamped base moves the boundary. The `base_out_of_range = 'extend'` setting evaluates the base on the extended upper structure instead. `base_extension_truncated` means even that did not reach it.

## `roche_overflow` on a state that should not be overflowing

**Symptom.** The overflow label on a small or quiescent planet, sometimes at a rate that is negligible in absolute terms, and sometimes flipping to another label under a small change in an input or a setting.

**Cause.** The label has two readings. A nozzle win is a rate: the transfer through the inner Lagrange point L1 beat every bound candidate. A rename by the Roche screen is a geometry: the flow radius of the winning branch reached the periapsis Hill radius, and the rate is still that branch's own.

The geometric reading is where surprises come from. When the bolometric residual wins, which it can do only where `residual_mode = 'luminosity_capped'` admits it, the tested radius is the bolometric sonic radius $R_\mathrm{B} = \Lambda R_\mathrm{ph}\, 2^{1/4} / 2$, which grows with the Jeans parameter $\Lambda$. A tightly bound heavy atmosphere therefore puts it several Hill radii out while the atmosphere itself sits deep inside, which is the opposite of overflowing.

The flipping under a small change has a separate cause. The radius the screen tests belongs to the candidate that won the rate comparison, so wherever two candidates are within a few % of each other, a small input change swaps the tested radius and with it the label. The rate does not move with it, because the screen never changes the rate.

**What to do.** Read four things:

- `diagnostics['roche']['rate_branch']`: `roche_overflow` means the L1 transfer itself was dispatched, and any other value means the Roche screen renamed a state whose rate that branch produced.
- `diagnostics['roche']['r_atmosphere']` against `diagnostics['nozzle']['r_lobe']`: whether the atmosphere itself reaches its Roche lobe, which `roche_subflag` reports as `dynamical`.
- `diagnostics['rate_floor']['above_floor']`: whether the rate is a number at all.
- `flags['bolometric_residual']`: whether the residual carried the rate.

They sort the state into one of five cases:

- `rate_branch` reading `roche_overflow`: the rate is the tidally driven transfer through L1 (Jackson et al. 2017[^cite-jackson2017]). It won inside its two applicability criteria, the sonic radius reaching L1 and a fluid at L1 (`kn_L1` in `diagnostics['nozzle']` at most `kn_crit`). It is a real transfer rate, and `diagnostics['nozzle']` carries the barrier, the saturation state, and the lift power against the available luminosities. The subflag reads `dynamical` when the atmosphere's own extent passes the lobe and `neither` when it does not, so it describes the geometry and not the mechanism. On an eccentric orbit the rate is an orbit average over the arc where the description applies: read `applicable_orbit_fraction`, and treat a value below one as a rate that omits the wind driven on the rest of the orbit.
- Subflag `dynamical` on a bound branch and a rate above the floor: the atmosphere reaches its Roche lobe while the nozzle candidate lost or did not apply. The rate is the bound-flow estimate, and the real rate is higher by whatever the tidal flow would carry. Treat it as a lower limit.
- Subflag `no_transonic` with `r_atmosphere` well inside the lobe: only the would-be sonic surface passes the lobe. On a heavy bound atmosphere this is the tightly bound case above, not an overflow. The [Roche screen](../Explanations/regimes/roche.md#the-roche-screen) explains why the two look alike to it.
- `above_floor` false: the label is decided by the ordering of two rates with no numerical content. Report no escape and treat the geometry as a note.
- A rate above the floor but far below anything that matters. The floor, one proton per Julian year, marks what is distinguishable from zero in floating point, many decades below a rate that could change an atmosphere. Read `diagnostics['self_consistency']` beside it: the depletion timescale against the age you passed in settles whether a rate matters, not the floor.

Points whose flow radius exceeds two thirds of the Hill radius raise `near_roche` instead of the label. The tidal factor is steep there, so a rate from that region carries the tidal correction's sensitivity with it.

## `contested_ion` fired

**Symptom.** The flag, plus a `diagnostics['contested_ion']` group holding two rates.

**Cause.** The neutral escape temperature and the plasma escape temperature, which is half of it because an ambipolar field shares each ion's binding energy with its electron, disagree about whether the exosphere can stay hydrostatic. The physics that would decide it is ion outflow, which this version does not model.

**What to do.** Report both rates, or report the point as contested. Do not resolve it with the `gate` setting: that setting chooses which convention gates the branch, and choosing one does not make the other wrong. In the nitrogen and oxygen corner the two conventions can differ by four orders of magnitude in rate.

## The label flips between neighbouring points of a smooth sweep

**Symptom.** A parameter grid or a time series whose label alternates.

**Cause.** Either the state is sitting inside the collisionality band, where the criterion does not decide the label, or two candidate rates are within a hair of each other and the comparison keeps changing hands.

**What to do.** For an evolutionary track, pass the previous result's `rate_branch` as `prev_regime`. That opens a hysteresis window around the threshold, so the previous branch wins inside it and a track cannot chatter on numerical noise. Pass `rate_branch` rather than `regime`, because a wind renamed `roche_overflow` is still a wind. `hysteresis_active` says the window moved the threshold, and `diagnostics['knudsen']['threshold_applied']` shows where it moved it. For a static grid, quote the boundary with the width its criterion implies rather than as a line: re-dispatch at `kn_crit` of 0.1 and 3 and report the range. The [tutorial](../Tutorials/dispatch.md) measures such a band as a factor of 34 in boundary flux for one planet.

## The per-species rates look like a bulk split

**Symptom.** Element shares that match their reservoir mass fractions.

**Cause.** Either fractionation is off, or the verdict is not a confirmed wind. The closure runs only on a hydrodynamic verdict with `fractionate` on. Every other branch splits by reservoir mass fractions, except the hydrostatic branch, which is natively per-species.

**What to do.** Check the label and the `fractionate` setting, and look for `split_from_base_composition`, which says the split fell back to the wind-base composition because no reservoirs were supplied. A 3% departure from the mass fractions is a real result for a well-coupled heavy wind, not a sign the closure failed to run. `diagnostics['closure']` carries the active set and the mass residual if you need to confirm it did.

## The rate is large and the planet should not have survived

**Symptom.** A plausible-looking rate on a grid point whose atmosphere would be long gone.

**Cause.** Nothing in the module knows the state's history. `diagnostics['self_consistency']` is the check: it divides the supplied inventory by the dispatched rate and compares against the supplied age.

**What to do.** When `inconsistent` is `True`, the grid point is describing a state that cannot have persisted to the age it claims. That is a statement about the grid, not the rate. Report the flagged fraction of a static grid rather than dropping the points silently.

## The fitted efficiency returns something implausible

**Symptom.** `efficiency_mode = 'caldiroli'` returning a value near one, with `caldiroli_out_of_box`.

**Cause.** The fit was made on sub-Neptunes through hot Jupiters. A one Earth-mass planet sits below the gravitational potential range it covers, so the value is an extrapolation, and the flag says so rather than silently refusing.

**What to do.** Below the fit's flux bound the value is rejected outright and `caldiroli_below_flux_bound` plus `efficiency_fallback_fixed` tell you the fixed setting was used instead. Outside the potential box, prefer a swept fixed efficiency over the extrapolated fit, and report the sweep range rather than one value. The efficiency jumps at the flux bound, and the Knudsen number follows the rate, so a wind can stop where the flux rises past the bound and start again at a higher flux. The rate can rise between the two.

## When none of the above applies

Print the whole container for the offending call and read it in the order the [tutorial](../Tutorials/dispatch.md) uses: which branch and how close, what set the rate, whether the heating could drive a flow at all, how the verdict translates into other taxonomies, and whether the snapshot is self-consistent. If the verdict still looks wrong after that, the input state is the next suspect: check the profile spans the pressures the branches need, that the composition is what you meant, and that every scalar is in SI.

[^cite-jackson2017]: B. Jackson, P. Arras, K. Penev, S. Peacock, P. Marchant, *[A New Model of Roche Lobe Overflow for Short-period Gaseous Planets and Binary Stars](https://doi.org/10.3847/1538-4357/835/2/145)*, The Astrophysical Journal, 835, 145, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...835..145J/abstract).
