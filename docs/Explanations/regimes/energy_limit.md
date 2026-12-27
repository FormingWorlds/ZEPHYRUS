# The energy limit of the fast outflows

How fast can a planet lose its gas before star and interior run out of power to lift it?

Two rates of the dispatcher follow from the gas alone: [boil-off](boiloff.md) and the [transfer through L1](roche.md#the-transfer-through-l1), the inner Lagrange point between planet and star. They assume that the outflow does not cool the gas while it climbs out of the gravity of the planet. Something has to supply the energy for that climb. For each of the 2 rates, the dispatcher therefore takes the smaller of 2 values: the rate that the gas sets, and the largest one that star and interior can pay for. On an eccentric orbit it does this at points along the orbit and returns the [mean in time](#an-eccentric-orbit). The flag `energy_limited` marks a result whose own rate the limit lowers, on the whole orbit or on a part of it.

**The flag describes the winner only.** After the limit, the dispatcher compares the rates of all branches that apply to the planet and returns the largest one. If the limit lowers boil-off or the transfer so far that another branch wins, the flag does not show this, although the limit has changed the result. `diagnostics['energy']` holds the limit of both rates on every call. The limit lowers boil-off if `binding_cap` in `diagnostics['bolometric']` is `'energy'`, and the transfer if `energy_limited_orbit_fraction` in `diagnostics['nozzle']` is above 0.

**The limit can slow the loss by a factor of 10 to 100.** A young planet of 0.77 Earth masses would boil off at 2.6 × 10$^{14}$ kg s$^{-1}$ and lose its gas in 1.6 years. Star and interior pay for 5.4 × 10$^{12}$ kg s$^{-1}$, so the gas lasts for about 75 years.

## What 1 kg of gas costs

The gas starts at rest at the surface and leaves the planet at the Hill radius with the speed of sound. Without the tide of the star (`tidal = False`) it leaves at infinity. In a steady flow the energy $q$ (J kg$^{-1}$) that star and interior must supply follows from the first law, as in Eq. (14) of Erkaev et al. (2007)[^cite-erkaev2007] and Eq. (18) of Tang et al. (2024)[^cite-tang2024]:

$$
q \;=\; \underbrace{\frac{G M_\mathrm{p}}{R_\mathrm{p}}\, K}_\text{lift} \;+\; \underbrace{\frac{c_\mathrm{s}^2}{2}}_\text{speed} \;-\; \underbrace{\int_{T_\mathrm{out}}^{T_\mathrm{surf}} c_p \, \mathrm{d}T}_\text{heat of the gas}
\tag{1}
$$

- **Lift.** $G M_\mathrm{p} / R_\mathrm{p}$ is the depth of the gravity well at the surface radius $R_\mathrm{p}$ (m), for a planet of mass $M_\mathrm{p}$ (kg) and the gravitational constant $G$. $K$ is the [tidal factor](../regimes.md#tidal-geometry): the pull of the star makes the climb shorter. With `tidal = False` the gas climbs out of the whole well, so $K = 1$.
- **Speed.** $c_\mathrm{s}$ is the isothermal sound speed of the outflow (m s$^{-1}$).
- **Heat.** The gas cools from the surface temperature $T_\mathrm{surf}$ to the outflow temperature $T_\mathrm{out}$ (K) and gives off heat. $c_p$ is its heat capacity (J kg$^{-1}$ K$^{-1}$). The integral goes up the column until the gas reaches $T_\mathrm{out}$, and each temperature counts once, so an inversion adds nothing. If no level is as cold as $T_\mathrm{out}$, the heat capacity of the coldest level holds for the rest. If the outflow is hotter than the surface, the gas takes up heat and $q$ grows.

$T_\mathrm{out}$ and $c_\mathrm{s}$ are those of the rate that is limited: the wind temperature $T_\mathrm{eq} / 2^{1/4}$ for boil-off, with the equilibrium temperature $T_\mathrm{eq}$ (K), and the temperature of the [gas at L1](roche.md#the-transfer-through-l1) for the transfer. On an eccentric orbit the distance to L1 changes, so the gas at L1 has its own $T_\mathrm{out}$ and $c_\mathrm{s}$ at each point of the orbit.

If the heat pays for everything, $q$ is 0 or negative and there is no limit.

## The power at hand

$$
\dot{M}_\mathrm{max} \;=\; \frac{\pi R_\mathrm{disc}^2 F_\mathrm{bol} + 4 \pi R_\mathrm{p}^2 F_\mathrm{int}}{q}
\tag{2}
$$

The star gives its flux $F_\mathrm{bol}$ on a disc of radius $R_\mathrm{disc}$. The interior gives its heat flux $F_\mathrm{int}$ through the whole surface, as in Eq. (8) of Gupta & Schlichting (2019)[^cite-gupta2019]. Both fluxes are in W m$^{-2}$.

**The disc ends where the gas needs help.** Near the surface the gas pays for its lift with its own heat. $R_\mathrm{disc}$ is the radius where this heat is used up:

$$
\Phi(R_\mathrm{disc}) - \Phi(R_\mathrm{p}) \;=\; \int_{T_\mathrm{out}}^{T_\mathrm{surf}} c_p \, \mathrm{d}T, \qquad \Phi(r) = -\frac{G M_\mathrm{p}}{r} \left( 1 + \frac{r^3}{2 R_\mathrm{Hill}^3} \right)
\tag{3}
$$

$\Phi$ is the potential of planet and star on the line between them. In an envelope that convects, this radius is the top of the convective part. Tang et al. (2025)[^cite-tang2025] take the same disc in their Eq. (13). The disc ends at the photosphere (`P_photo`, 20 mbar by default) or at the Hill radius if one of them is lower. It is never smaller than the planet. `zephyrus.energy.starlight_radius` holds this choice.

**Without the tide there is no Hill radius.** With `tidal = False`, $\Phi$ is the potential of the planet alone and only the photosphere bounds the disc. The same light then gives boil-off the same limit at each distance from the star. The transfer through L1 still depends on the distance: its rate without the limit always uses the pull of the star, and on an eccentric orbit each phase without a transfer counts as 0 in its limit.

## A worked example

These are the numbers at the start of the loss for the young planet of the opening. It has 0.77 Earth masses and 0.93 Earth radii, a surface at 3100 K and an outflow at 639 K:

| Term | Value |
|---|---|
| Lift | 47.43 MJ kg$^{-1}$ |
| Speed | 1.09 MJ kg$^{-1}$ |
| Heat of the gas | 32.06 MJ kg$^{-1}$ |
| Energy to supply, $q$ | 16.46 MJ kg$^{-1}$ |
| Disc of the starlight | 2.61 planet radii |
| Power of the star | 3.65 × 10$^{19}$ W |
| Power of the interior | 5.25 × 10$^{19}$ W |
| Largest rate, $\dot{M}_\mathrm{max}$ | 5.4 × 10$^{12}$ kg s$^{-1}$ |

## An eccentric orbit

Near periapsis, the point of the orbit closest to the star, the light is stronger and the climb is shorter. So the limit changes along the orbit, and the rate is a mean over the orbit in time:

$$
\langle \dot{M} \rangle \;=\; \frac{1}{2\pi} \int_0^{2\pi} \min\!\left[ \dot{M}_\mathrm{gas},\, \dot{M}_\mathrm{max}(d) \right] (1 - e \cos E)\, \mathrm{d}E, \qquad d = a\,(1 - e \cos E)
\tag{4}
$$

- $e$ is the eccentricity, $a$ the semi-major axis (m), $E$ the eccentric anomaly and $d$ the distance to the star. The factor $1 - e \cos E$ gives more time to the points far from the star, where the planet moves slowly.
- The starlight at the distance $d$ is $F_\mathrm{bol} \sqrt{1 - e^2}\, (a/d)^2$, where $F_\mathrm{bol}$ is the mean over the orbit. The Hill radius grows in proportion to $d$.
- $\dot{M}_\mathrm{gas}$ is the rate that the gas alone sets. Boil-off has 1 value for the whole orbit, because it takes 1 temperature. The transfer through L1 has its own value at each point, and 0 where it does not apply.
- Where the heat of the gas pays for everything ($q \le 0$), there is no $\dot{M}_\mathrm{max}$, and the gas leaves with $\dot{M}_\mathrm{gas}$.

**Power left over at one point does not help another one.** The model stores no energy from periapsis for the rest of the orbit. So the smaller rate is taken at each point, before the mean.

**Example.** A planet of 0.8 Earth masses and 1 Earth radius has a Hill radius of 5 planet radii at the semi-major axis, and a surface at 1500 K. The mean starlight is 5 × 10$^4$ W m$^{-2}$, and the interior gives 1000 W m$^{-2}$. On a circular orbit it loses 5.3 × 10$^{11}$ kg s$^{-1}$. At $e = 0.6$ and the same mean light it loses 1.4 × 10$^{12}$ kg s$^{-1}$. A single limit, from the mean light and the short climb of periapsis, would give 3 times this last value.

### How the mean is calculated

The gas flow of boil-off is 1 value for the whole orbit, and its limit only falls on the way from periapsis to apoapsis, the point farthest from the star. So the gas flow sets the rate from periapsis up to at most 1 point, and the limit sets it beyond that point. The dispatcher splits the integral at this point, where there is one. It also splits it where the limit of the interior alone starts to act, where the lift starts to pass the heat of the gas, where $q$ passes 0, and where the Hill radius equals the surface radius $R_\mathrm{p}$.

If $q$ is close to 0 at periapsis, the limit has a narrow peak there. The panels of the integral are very short at the start of each part and grow outwards, so they follow this peak.

The transfer through L1 has [its own integral](roche.md#how-the-orbit-integral-is-calculated), because its gas flow changes along the orbit and can stop. It also takes the smaller rate at each point before the mean.

## The budget of an orbit

`diagnostics['energy']` holds the budget of both rates, `boiloff` and `nozzle` (the transfer through L1), for the whole orbit. Each has a limit, `rate_limit_kg_s`.

The rules below give `rate_limit_kg_s`. They hold with `bolometric_limit` on or off.

- If the limit is below the gas flow anywhere on the part of the orbit that loses gas, the entry is a mean in time over the whole orbit. It is the mean of the smaller of the 2, Eq. (4) for boil-off, with 0 where the transfer does not apply. With `bolometric_limit` on, the rate of that branch then equals it.
- If the limit is nowhere below the gas flow, the entry for boil-off is the limit at apoapsis, the smallest one of the orbit.
- For the transfer through L1 in this case, it is the rate at which the limit would start to act, if the gas flow grew by the same factor everywhere.
- If the transfer applies nowhere, it is the smallest limit of the orbit.

An entry can also be infinite. The [results reference](../../Reference/results.md#the-energy-group-on-an-eccentric-orbit) gives the exact rules.

## Does the loss need more power than there is?

2 more entries answer this for the orbit as a whole: `power_needed_W` ($P_\mathrm{need}$) and `power_available_W` ($P_\mathrm{have}$). Both are means in time over the part of the orbit that loses gas:

$$
P_\mathrm{need} = \left\langle \dot M(E)\, \max(q(E), 0) \right\rangle, \qquad P_\mathrm{have} = \left\langle P_\star(E) + P_\mathrm{int} \right\rangle \tag{5}
$$

$\dot M(E)$ is the rate at which the gas leaves at the point $E$ of the orbit, and $q(E)$ is the energy that 1 kg of gas needs there. $P_\star(E)$ is the power of the starlight on its disc and $P_\mathrm{int}$ the power of the interior. On a circular orbit $P_\mathrm{need} / P_\mathrm{have}$ is the rate over its limit. A ratio above 1 means that the loss needs more power than there is. With `bolometric_limit` on, the ratio is at most 1.

Why not the mean of the limits? Where the heat of the gas starts to pay for everything, $q$ goes through 0 and the limit $(P_\star + P_\mathrm{int}) / q$ goes to infinity. Its mean over the orbit has no finite value. The power that the gas needs goes to 0 there instead.

**A ratio below 1 can hide a loss that is too fast on a part of the orbit.** The power at one point of the orbit cannot pay for the loss at another one, but Eq. (5) adds both. With `bolometric_limit` on, the flag `energy_limited` shows that the limit lowers the dispatched rate, on the whole orbit or a part of it. It does not report a branch that lost to another one. With the setting off, no flag shows a loss that is too fast. Compare the rate with the limit instead. Where the loss is too fast, `rate_kg_s` in `diagnostics['bolometric']` is above `diagnostics['energy']['boiloff']['rate_limit_kg_s']`. For the transfer, `rate_kg_s` in `diagnostics['nozzle']` is above `diagnostics['energy']['nozzle']['rate_limit_kg_s']`.

## What the limit gets wrong

The limit is an estimate and no strict bound: it can be too high or too low.

It does not cover the XUV wind. That wind has its own source of energy, the XUV flux, and its own [energy-limited rate](wind.md), so it can win with a rate above this limit.

### Where it is too high

4 simplifications make the limit too high:

- **Slow losers lose their gas too fast.** Eq. (2) adds the power of star and interior. But starlight does not reach the deepest layers of a thick envelope, so only the interior can lift the gas there. Tang et al. (2024) take the smaller of 2 separate limits. The limit can be more than 10$^4$ times the rate that the interior alone can pay for: in the [tutorial](../../Tutorials/dispatch.md) these are 2.0 × 10$^{12}$ and 3.2 × 10$^{7}$ kg s$^{-1}$.
- **All of the power goes into the loss.** In reality a part of it radiates to space.
- **The gas leaves at the speed of sound.** Where the Hill radius lies outside the sonic point, the gas is faster there and costs more.
- **The interior does not cool faster.** ZEPHYRUS returns a rate and does not change the interior. A coupled model that radiates $F_\mathrm{int}$ to space counts the same heat a second time for the lift.

`diagnostics['energy']` shows which planets this affects. It holds the rate that the interior alone can pay for, `rate_interior_kg_s`, beside the limit `rate_limit_kg_s`. A dispatched rate far above `rate_interior_kg_s` rests on the starlight, and the gas can then last much longer than this rate says.

### Where it is too low

Starlight and heat that the calculation leaves out make the limit too low:

- **Starlight above the disc is not counted.** The disc ends at $R_\mathrm{disc}$, but the gas above it also absorbs starlight, and this light can help to lift it. The gap is large where the gas brings little heat of its own. With a surface at 1000 K, the planet of the [worked example](#a-worked-example) would have a disc of 1.10 planet radii. A photosphere at 2 planet radii takes up 3.3 times the light of this disc. If the surface is colder than the outflow, the disc is the bare planet. Eq. (3) is our choice and does not follow from the first law.
- **The surface temperature is optional.** Without `T_surf` the gas starts at the temperature of the lowest level. If the surface is hotter, its extra heat is missing.
- **The heat capacity is optional.** `Profile.cp` gives $c_p$ at each level. Without it the gas counts as diatomic, $c_p = \tfrac{7}{2} k_\mathrm{B} / \mu$, with the Boltzmann constant $k_\mathrm{B}$ and the mean particle mass $\mu$ of the lowest level. Hot molecules also vibrate and hold more heat than this.
- **Heat of condensation is not counted.** Neither is the heat of chemical reactions, such as hydrogen atoms that form H$_2$.

### Close to the Roche lobe

**The transfer through L1 uses 2 estimates of the lift.** Its [closed form](roche.md#the-transfer-through-l1) takes the mean potential over a surface that encloses a given volume, and the climb ends at L1. There is no climb left when the launch level fills the lobe. The limit takes the potential on the line to the star, from the surface to the Hill radius. The 2 disagree close to the lobe. For example, a planet of 3 Earth masses at 0.008 au from a star of 0.5 solar masses, with a radius of 0.74 Hill radii, fills its lobe, so the closed form has no climb, but the limit still asks for 6.9 MJ kg$^{-1}$ of lift.

### On an eccentric orbit

**The orbit counts as a chain of steady flows.** The gas needs the time $R_\mathrm{Hill} / c_\mathrm{s}$ to cross the Hill radius. For 5 Earth masses at 0.05 au from the Sun and molecular hydrogen (H$_2$) at 800 K this is a fifth of the orbital period. Near the periapsis of a strongly eccentric orbit the light changes faster than that. The real flow can then lag behind the light, and Eq. (4) does not follow this. For boil-off the temperature of the outflow is also 1 value for the whole orbit.

### With a temperature inversion

If the gas cools, warms and cools again on its way up, each temperature counts only at the level where the gas first reaches it. The limit then leaves out the heat that the warm layer takes up and gives off again, and the disc of the starlight does not follow it.

## Settings

`bolometric_limit = False` switches the limit off for both rates. The rates are then those of the gas alone, and `diagnostics['energy']` still holds the budget. No other rate of the dispatcher changes with this setting. The [settings table](../../Reference/parameters.md) lists it with the inputs `T_surf` and `Profile.cp`.

If a rate still needs more power than its budget holds, `dispatch` raises a `RuntimeError`.

**Where this is checked.**

- [The rate is the smaller of the gas flow and the first law](../../Validation/energy.md#the-rate-is-the-smaller-of-the-gas-flow-and-the-first-law)
- [The starlight limit follows a published run](../../Validation/energy.md#the-starlight-limit-follows-a-published-run)
- [The loss on an eccentric orbit is the mean in time](../../Validation/energy.md#the-loss-on-an-eccentric-orbit-is-the-mean-in-time)
- [A small eccentricity changes the loss with its square](../../Validation/energy.md#a-small-eccentricity-changes-the-loss-with-its-square)
- [The loss without a tide does not depend on the distance](../../Validation/energy.md#the-loss-without-a-tide-does-not-depend-on-the-distance)

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).

[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).

[^cite-gupta2019]: A. Gupta, H. E. Schlichting, *[Sculpting the valley in the radius distribution of small exoplanets as a by-product of planet formation: the core-powered mass-loss mechanism](https://doi.org/10.1093/mnras/stz1230)*, Monthly Notices of the Royal Astronomical Society, 487, 24-33, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.487...24G/abstract).

[^cite-tang2025]: Y. Tang, J. J. Fortney, F. Nimmo, D. Thorngren, K. Ohno, R. Murray-Clay, *[Reassessing Sub-Neptune Structure, Radii, and Thermal Evolution](https://doi.org/10.3847/1538-4357/ade7ff)*, The Astrophysical Journal, 989, 28, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989...28T/abstract).
