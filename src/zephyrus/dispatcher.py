"""
!!! info "`dispatcher.py`"
    The escape-regime dispatcher: one call, one regime, one rate.<br>
    Author: Mara Attia
"""

from __future__ import annotations

import functools
import math
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from itertools import groupby, pairwise

import numpy as np

from zephyrus import boiloff as bl
from zephyrus import diagnostics as dg
from zephyrus import energy as en
from zephyrus import hydrodynamic as hy
from zephyrus import hydrostatic as hs
from zephyrus import knudsen as kn
from zephyrus import nozzle as nz
from zephyrus import thermostat as th
from zephyrus.composition import atomize, mean_particle_mass
from zephyrus.constants import G, ergcm2stoWm2, ev2joule, kb, m_p
from zephyrus.fractionation import closure_per_species, unfractionated_split
from zephyrus.profiles import (
    Profile,
    interp_at_pressure,
    lopez_base_pressure,
    photospheric_level,
    pressure_at_radius,
    wind_base_level,
)

# The dispatcher assembles the escape branches of this package into one
# total prescription: every physically posed input state returns one
# regime label, one bulk mass-loss rate, per-species rates summing to it,
# flags, and a diagnostics container. Exceptions are reserved for
# malformed input. The fixed evaluation order:
#
# 1. The bolometric candidate is computed at every call. Below the
#    restricted Jeans parameter threshold the atmosphere boils off (Owen &
#    Wu 2016) and the larger of that candidate and the XUV wind of step 2
#    is the rate, the stronger outflow setting it (Owen & Schlichting
#    2024); past it the same machinery is a luminosity-capped residual
#    (Gupta & Schlichting 2019), competing only when ``residual_mode``
#    admits it, off by default since its persistence is disputed (Tang et
#    al. 2024). The power of star and interior caps the candidate, and the
#    nozzle rate of step 5 too, unless ``power_limit`` is off.
# 2. The hydrodynamic candidate: wind base by the configured method, at the
#    Hill radius at most, wind temperature from the thermostat, rate
#    min(EL, RR, PL) with the winner naming the sub-label.
# 3. The sonic-point Knudsen switch, past the activation gate only,
#    confirms the wind or re-routes the point to the hydrostatic branch.
#    The density there is that of the rate of step 2.
# 4. The hydrostatic branch: per-species Jeans escape with the
#    diffusion-limited supply on the extended upper structure. Where its
#    escape-temperature gate finds the exosphere unstable, the wind rate
#    competes and the larger one wins; contested conventions are flagged.
# 5. The final rate is the largest of the surviving branch rate, the
#    admitted bolometric residual, and the L1 nozzle rate (Jackson et al.
#    2017), labeled by the winner. Of the bolometric candidate and the
#    nozzle only the one with the larger gas flow competes; where the power
#    limit acts on an eccentric orbit, each phase makes this choice.
# 6. The Roche screen tests the winning branch's flow radius against the
#    periapsis Hill radius and renames an overflowing state
#    ``roche_overflow`` without changing its rate.
#
# Diagnostics are boxed: nothing in this module branches on anything the
# diagnostics container carries.

REGIME_LABELS = (
    'boiloff',
    'hydrodynamic:EL',
    'hydrodynamic:RR',
    'hydrodynamic:PL',
    'hydrostatic',
    'roche_overflow',
)
# The label 'impact' is reserved for impact-driven escape (see collision.py
# for the erosion scaling law; the dispatcher does not yet route to it).

# The final comparison. Each candidate is admitted by a condition on the
# state and the largest rate that ``select_outflow`` leaves is dispatched;
# ties go to the earlier entry. The table is the reference the regimes page reproduces.
CANDIDATES = ('hydrostatic', 'boiloff', 'hydrodynamic', 'residual', 'nozzle')

_TINY = 1e-300


def admitted(
    gate_open: bool, collisional: bool, unstable: bool, residual: bool, nozzle: bool
) -> tuple[str, ...]:
    """Candidates a state admits to the final comparison, in tie-breaking order.

    ``gate_open``: the boil-off activation parameter is below its threshold.
    ``collisional``: the sonic-point Knudsen number is at or below its
    threshold. ``unstable``: the exobase is hotter than half the gating escape
    temperature. ``residual``: the setting admits the post-gate bolometric
    residual. ``nozzle``: the L1 nozzle description applies on some part of
    the orbit. The XUV wind or the Jeans rate is always admitted, so the
    result is never empty.
    """
    rows = (
        ('hydrostatic', not gate_open and not collisional),
        ('boiloff', gate_open),
        ('hydrodynamic', gate_open or collisional or unstable),
        ('residual', not gate_open and residual),
        ('nozzle', nozzle),
    )
    return tuple(name for name, ok in rows if ok)


def select(candidates: tuple[str, ...], rates: dict[str, float]) -> str:
    """The candidate with the largest rate, the earliest one on a tie.

    Raises ``ValueError`` when an admitted rate is not finite and
    non-negative, since a NaN loses every comparison and would otherwise
    keep whichever candidate came first.
    """
    for name in candidates:
        if not (math.isfinite(rates[name]) and rates[name] >= 0.0):
            raise ValueError(f'candidate {name!r} returned the rate {rates[name]!r}')
    best = candidates[0]
    for name in candidates[1:]:
        if rates[name] > rates[best]:
            best = name
    return best


def select_outflow(
    candidates: tuple[str, ...], gas_rates: dict[str, float], rates: dict[str, float]
) -> tuple[str, str]:
    """The winning candidate, and the winner among those bound to the planet.

    Boil-off (or its residual) and the L1 transfer draw on the same power, so ``gas_rates``,
    the rates [kg/s] without the power of star and interior, pick the one that competes. Its
    limited rate in ``rates`` [kg/s] then meets the other candidates. A nozzle win leaves the
    largest of the other rates as the bound winner; any other winner is bound itself.
    """
    pair = tuple(name for name in candidates if name in gas_rates)
    chosen = select(pair, gas_rates) if pair else None
    winner = select(tuple(c for c in candidates if c == chosen or c not in pair), rates)
    if winner != 'nozzle':
        return winner, winner
    return winner, select(tuple(c for c in candidates if c != 'nozzle'), rates)


def larger_flows(
    phases: list[nz.Phase], boil_gas: float, boil_mean: Callable, nozzle_budget: Callable
) -> tuple[dict[str, float], dict | None, bool]:
    """Loss over an orbit whose larger gas flow, boil-off or the L1 transfer, leaves at each point.

    Parameters
    ----------
    phases : list of Phase
        Those of :func:`~zephyrus.nozzle.nozzle_candidate` on an eccentric orbit, with
        ``boil_gas`` as the ``rival``, so that the orbit is split where the larger flow changes.
    boil_gas : float
        Rate of boil-off without the power limit [kg/s].
    boil_mean : callable
        Budget of boil-off from :func:`~zephyrus.energy.orbit_budget` for a list of ranges of the
        eccentric anomaly [rad]. An integral over the ranges of boil-off holds the narrow peak that its
        limit can have at periapsis, and leaves it out where L1 has the larger gas flow there.
    nozzle_budget : callable
        Budget of the transfer at a separation [m], with the gas at L1 there [K, m/s].

    Returns
    -------
    (part, budget, boil_limited)
        The part of each branch in the mean rate over the orbit [kg/s], the mean budget,
        whose ``rate_limit_kg_s`` is the ceiling of the sum, and whether the limit lowers
        boil-off where it leaves. Where 1 branch has the larger gas flow on the whole orbit,
        its part is 1, the other one 0, the budget ``None`` and the last item ``False``.
    """
    phases = sorted(phases, key=lambda phase: phase.anomaly)
    at_l1 = [phase.flow is not None and phase.rate > boil_gas for phase in phases]
    owners = {owner for phase, owner in zip(phases, at_l1, strict=True) if phase.weight}
    if len(owners) == 1:
        return dict(boiloff=float(False in owners), nozzle=float(True in owners)), None, False
    middles = [0.5 * (one.anomaly + other.anomaly) for one, other in pairwise(phases)]
    edges = [0.0, *middles, math.pi]
    arcs, stop = [], 0
    for owner, group in groupby(at_l1):
        start, stop = stop, stop + len(list(group))
        if not owner:
            arcs.append((edges[start], edges[stop]))
    boil = boil_mean(arcs)
    boil_limited = boil['rate_limit_kg_s'] < boil_gas
    transfer = [phase for phase, owner in zip(phases, at_l1, strict=True) if owner]
    nozzle = en.orbit_mean(
        [(p.weight, nozzle_budget(p.separation, p.T, p.v_th), p.flow) for p in transfer]
    )
    time = math.fsum(phase.weight for phase in transfer)
    flow = math.fsum(phase.weight * phase.flow for phase in transfer) / time
    # A limit above the gas flow lets no more gas leave.
    for key in en.RATES:
        boil[key], nozzle[key] = min(boil[key], boil_gas), min(nozzle[key], flow)
    share = time / math.fsum(phase.weight for phase in phases)
    part = dict(boiloff=(1.0 - share) * boil['rate_limit_kg_s'], nozzle=share * flow)
    budget = {key: (1.0 - share) * boil[key] + share * nozzle[key] for key in boil}
    return part, budget, boil_limited


def roche_label(
    xi_flow: float, xi_ktide: float, nozzle_won: bool, reaches_lobe: bool
) -> tuple[bool, str | None, bool]:
    """The Roche screen: ``(renamed, subflag, near_roche)``.

    The state is renamed ``roche_overflow`` when the winning flow radius passes
    the periapsis Hill radius (``xi_flow <= 1``), when the Hill radius sits
    inside the planet (``xi_ktide <= 1``), or when the nozzle won the rate.
    The subflag follows Owen & Jackson (2012): ``dynamical`` when the
    atmosphere itself reaches the Roche lobe (``reaches_lobe``) or the planet
    fills its Hill sphere, ``no_transonic`` when only the flow radius passes
    the Hill radius, ``neither`` when only the rate crossing put it there. A
    state not renamed warns ``near_roche`` below ``xi_flow = 1.5``.
    """
    # A flow that starts at the Hill radius counts as past it, round-off included.
    passes = xi_flow <= 1.0 + 1e-9
    if passes or xi_ktide <= 1.0 or nozzle_won:
        if xi_ktide <= 1.0 or reaches_lobe:
            return True, 'dynamical', False
        if passes:
            return True, 'no_transonic', False
        return True, 'neither', False
    return False, None, xi_flow < 1.5


@dataclass
class DispatchSettings:
    """Dispatch options; every default is the documented reference choice."""

    base_method: str = 'lopez'  # 'lopez' | 'fixed_pressure' | 'boreas'
    base_out_of_range: str = 'clamp'  # 'clamp' | 'extend'
    P_photo: float = 2000.0  # Pa; photospheric level of boil-off, L1 and the starlight disc
    P_base_fixed: float = 5.0  # Pa; only for base_method = 'fixed_pressure'
    kn_crit: float = 1.0  # sonic-point Knudsen threshold
    kn_hysteresis: float = 1.5  # window factor, consumed only with prev_regime
    gate: str = 'neutral'  # 'neutral' | 'plasma' hydrostatic gate convention
    efficiency: float = 0.1
    efficiency_mode: str = 'fixed'  # 'fixed' | 'caldiroli'
    T_exo_mode: str = 'prescribed'  # 'prescribed' | 'thermostat'
    T_exo_value: float = 1000.0  # K; the prescribed exobase temperature
    cool_atomic: bool = True
    cool_co2_band: bool = True
    cool_o_finestructure: bool = True
    cool_recombination: bool = True
    fractionate: bool = True
    tidal: bool = True
    photon_limit: bool = True  # cap the XUV wind at one particle per photon
    recombination_limit: bool = True  # admit the recombination-limited rate
    nozzle_temperature: str = 'photospheric'  # 'photospheric' (the profile's) | 'wind'
    residual_mode: str = 'off'  # 'off' | 'luminosity_capped'
    lambda_crit: float = 20.0  # boil-off activation threshold (band 15 to 35)
    gamma_bates: float = 0.75  # Bates profile shape parameter
    T_anchor_decades: float = 3.0  # top decades of the profile the Bates anchor averages over
    kzz: float = 3.0e2  # m^2/s eddy diffusion when the profile carries none
    gamma_wind: float = 1.0  # polytropic index at the sonic point (isothermal)
    hydrostatic_levels_min: int = 200  # first quadrature grid of the supply integrals
    hydrostatic_levels_max: int = 3200  # refinement ceiling
    hydrostatic_rtol: float = 1.0e-2  # target relative change in the bulk rate
    power_limit: bool = True  # cap boil-off and nozzle at the power of star and interior

    def validate(self) -> None:
        """Raise ``ValueError`` on an unsupported option combination."""
        if self.base_method not in ('lopez', 'fixed_pressure', 'boreas'):
            raise ValueError("base_method must be 'lopez', 'fixed_pressure', or 'boreas'")
        if self.base_out_of_range not in ('clamp', 'extend'):
            raise ValueError("base_out_of_range must be 'clamp' or 'extend'")
        if self.gate not in ('neutral', 'plasma'):
            raise ValueError("gate must be 'neutral' or 'plasma'")
        if self.efficiency_mode not in ('fixed', 'caldiroli'):
            raise ValueError("efficiency_mode must be 'fixed' or 'caldiroli'")
        if self.T_exo_mode not in ('prescribed', 'thermostat'):
            raise ValueError("T_exo_mode must be 'prescribed' or 'thermostat'")
        if self.nozzle_temperature not in ('photospheric', 'wind'):
            raise ValueError("nozzle_temperature must be 'photospheric' or 'wind'")
        if self.residual_mode not in ('off', 'luminosity_capped'):
            raise ValueError("residual_mode must be 'off' or 'luminosity_capped'")
        if not (
            self.cool_atomic
            or self.cool_co2_band
            or self.cool_o_finestructure
            or self.cool_recombination
        ):
            raise ValueError('all cooling channels disabled; at least one must stay on')
        if not isinstance(self.power_limit, bool):
            raise ValueError(f'power_limit must be True or False, got {self.power_limit!r}')
        # Numeric bounds. Outside them the closed forms leave their domains
        # and fail with a bare math error or a silently different label.
        for name, value in (
            ('P_photo', self.P_photo),
            ('P_base_fixed', self.P_base_fixed),
            ('kn_crit', self.kn_crit),
            ('T_exo_value', self.T_exo_value),
            ('lambda_crit', self.lambda_crit),
            ('kzz', self.kzz),
            ('gamma_bates', self.gamma_bates),
            ('hydrostatic_rtol', self.hydrostatic_rtol),
        ):
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f'{name} must be a positive finite value, got {value!r}')
        if self.T_anchor_decades < 0.0 or not math.isfinite(self.T_anchor_decades):
            raise ValueError(
                'T_anchor_decades is a number of pressure decades at or above 0, '
                f'got {self.T_anchor_decades!r}'
            )
        if self.kn_hysteresis < 1.0 or not math.isfinite(self.kn_hysteresis):
            raise ValueError(
                'kn_hysteresis is a window factor at or above 1 (1 disables the '
                f'window), got {self.kn_hysteresis!r}'
            )
        if not 0.0 < self.efficiency <= 1.0:
            raise ValueError(
                f'efficiency is a fraction of the deposited power, got {self.efficiency!r}'
            )
        if (
            self.hydrostatic_levels_min < 2
            or self.hydrostatic_levels_max < 4 * self.hydrostatic_levels_min
        ):
            # Convergence needs two successive changes, so two doublings.
            raise ValueError(
                'hydrostatic_levels_min must be at least 2 and hydrostatic_levels_max '
                f'at least four times it, got {self.hydrostatic_levels_min!r} and '
                f'{self.hydrostatic_levels_max!r}'
            )
        # The sonic-point scale height of Chatterjee & Pierrehumbert Eq. (17)
        # carries sqrt(5 - 3 gamma), which leaves the reals above the monatomic
        # 5/3. Below 1 the polytrope is no longer a wind solution.
        if not 1.0 <= self.gamma_wind <= 5.0 / 3.0:
            raise ValueError(
                'gamma_wind must lie in [1, 5/3], the domain of the sonic-point '
                f'scale height, got {self.gamma_wind!r}'
            )


@dataclass
class EscapeInputs:
    """One dispatch call's physical state. SI at every boundary."""

    M_p: float  # kg, planet (interior) mass
    R_p: float  # m, planet (interior) radius
    M_star: float  # kg
    a: float  # m, semi-major axis
    e: float  # eccentricity
    T_eq: float  # K, equilibrium temperature
    F_xuv: float  # W m^-2
    F_bol: float  # W m^-2, bolometric instellation, mean over the orbit (power limit)
    F_int: float  # W m^-2, interior heat flux (luminosity cap and power limit)
    kappa_photo: float  # m^2 kg^-1, photospheric opacity
    profile: Profile
    settings: DispatchSettings = field(default_factory=DispatchSettings)
    prev_regime: str | None = None  # previous result's rate_branch, for evolutionary use
    atm_converged: bool | None = None  # data-quality passthrough
    age: float | None = None  # s; consumed only by the snapshot screen
    reservoirs: dict | None = None  # element -> kg; screens and the split
    dt: float | None = None  # s; carried for the caller's supply cap only
    T_surf: float | None = None  # K, surface temperature; None takes the lowest level

    def validate(self) -> None:
        """Raise ``ValueError`` on a malformed physical state."""
        for name in ('M_p', 'R_p', 'M_star', 'a', 'T_eq', 'kappa_photo'):
            value = getattr(self, name)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f'{name} must be positive and finite, got {value!r}')
        for name in ('F_xuv', 'F_bol', 'F_int'):
            value = getattr(self, name)
            if not math.isfinite(value) or value < 0:
                raise ValueError(f'{name} must be finite and >= 0, got {value!r}')
        if not (0.0 <= self.e < 1.0):
            raise ValueError('e must be in [0, 1)')
        if self.T_surf is not None and not (math.isfinite(self.T_surf) and self.T_surf > 0.0):
            raise ValueError(f'T_surf must be positive and finite, got {self.T_surf!r}')
        if self.prev_regime is not None and self.prev_regime not in REGIME_LABELS:
            raise ValueError(f'prev_regime must be a regime label, got {self.prev_regime!r}')
        self.settings.validate()
        self.profile.validate()


@dataclass
class EscapeResult:
    """One dispatch call's outcome."""

    regime: str  # one of REGIME_LABELS
    rate_branch: str  # label of the branch whose rate won, before the Roche rename
    mdot: float  # kg/s bulk rate, >= 0
    per_species: dict  # element -> kg/s, non-negative, summing to mdot
    flags: dict  # dispatch flags (clamps, screens, fallbacks)
    diagnostics: dict  # boxed reporting container; never gates anything


def dispatch(inputs: EscapeInputs) -> EscapeResult:
    """Dispatch one atmospheric state to its escape regime and rate.

    Runs the fixed evaluation order documented in the module notes and
    returns an :class:`EscapeResult`. Raises ``ValueError`` on malformed
    input, and on a non-finite candidate rate, which is a defect rather
    than a physical state, and ``RuntimeError`` on a boil-off or nozzle rate
    that needs more power than star and interior give. Every physically posed
    state returns a labeled, finite, non-negative result whose per-species
    rates sum to the bulk rate.
    """
    inputs.validate()
    # np.float32 cannot hold the product of 2 masses in kg.
    single = {k: float(v) for k, v in vars(inputs).items() if isinstance(v, np.float32)}
    inputs = replace(inputs, **single)
    st = inputs.settings
    flags: dict = {}
    diag: dict = {
        'documentation': {
            'murray_clay_exponents': dict(dg.MURRAY_CLAY_EXPONENTS),
            'dayside_factors': dict(dg.DAYSIDE_FACTORS),
            'kn_band': kn.KN_BAND,
            'lambda_crit_band': bl.LAMBDA_BAND,
        }
    }
    if inputs.atm_converged is False:
        flags['stale_input'] = True

    r_hill = hy.hill_radius_periapsis(inputs.M_p, inputs.M_star, inputs.a, inputs.e)
    photo, f = photospheric_level(inputs.profile, st.P_photo)
    flags.update(f)

    # The tidal reduction of the escape barrier, needed by both rate
    # branches that measure one: the energy-limited rate and the
    # luminosity cap on the bolometric residual.
    xi_ktide = r_hill / inputs.R_p
    # The factor has a double root at xi = 1 and the rates divide by it. At
    # and below the root the barrier is gone, so the rates are computed
    # without it (the smaller reading) and the Roche screen relabels the state.
    if st.tidal and xi_ktide <= 1.0:
        k_factor = 1.0
        flags['k_tide_undefined'] = True
    elif st.tidal:
        k_factor = hy.k_tide(xi_ktide)
    else:
        k_factor = 1.0

    # Step 1: bolometric candidate, computed at every point.
    # At the launch level, the photospheric surface the threshold is
    # calibrated on; R_p is the interior radius in a coupled call.
    lam_gate = bl.lambda_restricted(inputs.M_p, photo['r'], inputs.T_eq, photo['mmw'])
    bolo_rate, bolo = bl.bolometric_candidate(
        inputs.M_p,
        inputs.R_p,
        inputs.T_eq,
        inputs.kappa_photo,
        photo,
        inputs.F_int,
        lam_gate,
        st.lambda_crit,
        k_tide=k_factor,
        residual_mode=st.residual_mode,
    )

    @functools.cache
    def heat(T_out):
        """Heat [J/kg] that the gas of this column gives off down to a temperature [K]."""
        return en.gas_heat(inputs.profile, _surface_temperature(inputs), T_out)

    @functools.cache
    def power_budget(separation, T_out, c_s):
        """Power for a loss at a separation [m] whose gas ends at T_out [K] and c_s [m/s]."""
        return _power_budget(inputs, photo['r'], T_out, c_s, separation, heat(T_out))

    # The rate without the limit is 1 value for the orbit; light and lift belong to each point.
    bolo_gas = bolo['rate_gas_kg_s'] = bolo_rate

    def boil_mean(arcs=((0.0, math.pi),)):
        """Mean budget of boil-off over ranges of the eccentric anomaly [rad]."""
        return en.orbit_budget(
            lambda x: power_budget(inputs.a * x, bolo['T_wind'], bolo['c_s']),
            bolo_gas,
            inputs.e,
            arcs,
            limited=st.power_limit,
        )

    bolo_budget = boil_mean()
    bolo_ceiling = min(bolo_rate, bolo_budget['rate_limit_kg_s'])
    # Candidate warnings are merged if that candidate wins, and those of the wind also
    # on a hydrostatic result; input-hygiene flags merge as they are found.
    bolo_flags = bolo['flags']
    if st.power_limit and bolo_ceiling < bolo_rate:
        bolo_rate = bolo_ceiling
        bolo.update(rate_kg_s=bolo_rate, binding_cap='power')
        bolo_flags = dict(bolo_flags, power_limited=True)
        bolo_flags.pop('luminosity_capped', None)
    diag['lambda_gate'] = lam_gate
    diag['bolometric'] = {k: v for k, v in bolo.items() if k != 'flags'}

    # Step 2: hydrodynamic candidate (always computed; it is cheap).
    channels = dict(
        cool_atomic=st.cool_atomic,
        cool_co2_band=st.cool_co2_band,
        cool_o_finestructure=st.cool_o_finestructure,
        cool_recombination=st.cool_recombination,
    )
    # Resolved once so the hydrostatic upper structure and the extended wind
    # base are built at the same exobase temperature.
    t_exo = _resolve_t_exo(inputs, channels)
    # The wind base sets only the XUV wind (all three of its limits) and a nozzle launched
    # on its column, so its flags travel with those and with a verdict against the wind.
    free_base, free_flags = _resolve_wind_base(inputs, t_exo)
    # Gas beyond the Hill radius is not bound to the planet, so no wind starts there.
    method = free_flags.get('base_method_fallback', st.base_method)
    base = _base_inside(inputs, free_base, t_exo, r_hill, method)
    base_flags = dict(free_flags)
    if base is not free_base:
        decades = math.log10(base['p_profile'] / base['p_physical'])
        base_flags.update(base_clamped=True, base_clamp_decades=decades)
        if base['r'] <= inputs.profile.r[-1]:
            # The move brought the base back from the extension to the profile.
            base_flags.pop('base_extended', None)
    # The XUV is absorbed at the base. A surface beyond the Hill radius adds no disk.
    r_xuv = min(base['r'], r_hill)
    f_mean = _wind_flux(inputs.F_xuv)

    def wind_state(level):
        """Elements, temperature [K], and thermostat record of a wind from ``level``."""
        gas = atomize(level['vmr'])
        col = th.overlying_co2_column(level, inputs.M_p)
        temperature, record = th.solve_wind_temperature(
            inputs.T_eq, level, gas, f_mean, col_co2=col, **channels
        )
        return gas, temperature, record

    elements, t_wind, thermo = wind_state(base)
    # Held aside and merged only if the wind wins or the result is hydrostatic; the
    # record of the wind stays in diag['hydrodynamic'].
    hydro_flags: dict = dict(base_flags)
    if thermo.get('clamped'):
        hydro_flags['thermostat_clamped'] = thermo['clamped']
    rr = hy.rr_chain(inputs.M_p, f_mean, base['r'], t_wind, elements)
    if rr['subcritical']:
        hydro_flags['subcritical_sonic'] = True

    eps = st.efficiency
    if st.efficiency_mode == 'caldiroli':
        eta_eff, cf = hy.caldiroli_efficiency(inputs.F_xuv, inputs.M_p, inputs.R_p, k_factor)
        hydro_flags.update(cf)
        if eta_eff is not None:
            # Their efficiency is defined against an R_p^3 rate geometry.
            eps = eta_eff * (inputs.R_p / r_xuv) ** 2
        else:
            hydro_flags['efficiency_fallback_fixed'] = True
    mdot_el = hy.el_rate(eps, inputs.F_xuv, inputs.R_p, r_xuv, inputs.M_p, k_factor)
    # Off, the chain is still evaluated: the Knudsen switch reads its sonic radius and speed.
    mdot_rr = rr['mdot_rr'] if st.recombination_limit else math.inf
    # One particle per intercepted front photon, on the EL disk so the two
    # share one photon budget (Owen & Alvarez 2016, Eq. 10).
    e_ion = rr['hnu0_eV'] * ev2joule
    m_ion = rr['mu_plus_wind'] * m_p
    mdot_pl = hy.pl_rate(inputs.F_xuv, r_xuv, e_ion, m_ion) if st.photon_limit else math.inf
    candidates = {'EL': mdot_el, 'RR': mdot_rr, 'PL': mdot_pl}
    winner = min(candidates, key=candidates.get)
    mdot_hydro = candidates[winner]
    hydro_label = f'hydrodynamic:{winner}'
    diag['hydrodynamic'] = dict(
        mdot_el=mdot_el,
        mdot_rr=mdot_rr,
        mdot_pl=mdot_pl,
        photon_limit=st.photon_limit,
        recombination_limit=st.recombination_limit,
        efficiency_photon_limit=G * inputs.M_p * k_factor * m_ion / (e_ion * inputs.R_p),
        efficiency=eps,
        K_tide=k_factor,
        T_wind=t_wind,
        selection_mechanism=hy.selection_mechanism(rr, winner),
        rr_chain={
            k: rr[k]
            for k in (
                'c_s',
                'R_s',
                'R_s_calc',
                'lambda_b',
                'rho_s',
                'f_plus_base',
                'barometric_factor',
                'mu_wind',
                'mu_plus_wind',
                'hnu0_eV',
            )
        },
    )
    diag['thermostat'] = thermo

    # The L1 nozzle candidate (Jackson et al. 2017 Eq. 3). The photospheric
    # setting follows the profile's own temperature from the launch level to
    # L1; the wind setting keeps the wind temperature above the wind base.
    column = None
    if st.nozzle_temperature == 'wind':
        # The transfer has its own limit at the lobe, so it keeps the free base.
        vmr_nozzle, t_nozzle, thermo_nozzle = wind_state(free_base)
        mu_nozzle, mu_heavy = (mu * m_p for mu in hy.wind_mean_masses(vmr_nozzle))
        # Ideal-gas density at the base pressure for the wind's state, since
        # pressure is continuous across the temperature transition and
        # density is not.
        r_nozzle = free_base['r']
        rho_nozzle = free_base['p'] * mu_nozzle / (kb * t_nozzle)
    else:
        t_nozzle, mu_nozzle, mu_heavy = photo['T'], photo['mmw'], None
        r_nozzle, rho_nozzle = photo['r'], photo['rho']
        vmr_nozzle = photo['vmr']
        column = _column_above(inputs.profile, photo)
    sigma_nozzle, _ = kn.sigma_mixture(vmr_nozzle, t_nozzle)

    def nozzle_limit(*phase):
        """Rate [kg/s] that star and interior pay for, from the input of ``power_budget``."""
        return power_budget(*phase)['rate_limit_kg_s']

    nozzle_args = dict(
        rho_ph=rho_nozzle,
        r_ph=r_nozzle,
        T=t_nozzle,
        mu_kg=mu_nozzle,
        sigma_m2=sigma_nozzle,
        mu_heavy_kg=mu_heavy,
        column=column,
        rate_limit=nozzle_limit if st.power_limit else None,
        budget_at=power_budget,
        states={},
        rival=bolo_gas if bolo['competes'] else math.inf,
    )
    nozzle_full, noz = nz.nozzle_candidate(
        inputs.M_p, inputs.M_star, inputs.a, inputs.e, kn_crit=st.kn_crit, **nozzle_args
    )
    # The competed rate is duty-cycled over the arc where overflow applies;
    # the unguarded average is kept so the closed form stays comparable with
    # the primary's published rates.
    phases = noz.pop('phases')
    budgets = [(p.weight, power_budget(p.separation, p.T, p.v_th), p.flow) for p in phases]
    nozzle_budget = en.orbit_mean(budgets)
    nozzle_rate = noz['rate_applicable_kg_s']
    # The gas of each phase, at most what the power of this phase pays for.
    paid = [w * min(b['rate_limit_kg_s'], flow) for w, b, flow in budgets if flow]
    nozzle_ceiling = math.fsum(paid) / math.fsum(p.weight for p in phases)
    nozzle_applicable = noz['applicable']
    noz['rate_kg_s'] = nozzle_rate
    noz['rate_full_orbit_kg_s'] = nozzle_full
    noz['temperature_mode'] = st.nozzle_temperature
    noz['r_launch'] = r_nozzle
    noz['rho_launch'] = rho_nozzle
    # The lift power is reported against what the planet has, to show where the
    # isothermal assumption is strained.
    noz['L_int_W'] = 4.0 * math.pi * inputs.R_p**2 * inputs.F_int
    noz['L_bol_intercepted_W'] = math.pi * inputs.R_p**2 * inputs.F_bol
    diag['nozzle'] = dict(noz)
    diag['power'] = dict(boiloff=bolo_budget, nozzle=nozzle_budget)

    # Step 3: the sonic-point Knudsen switch.
    # Heavy-particle density [m^-3] of the wind that competes, from its own rate.
    n_sc = mdot_hydro / (4.0 * math.pi * rr['R_s'] ** 2 * rr['c_s'] * rr['mu_plus_wind'] * m_p)
    if n_sc > _TINY:
        kn_sc, sigma_c, sigma_prov = kn.kn_sonic(
            n_sc, rr['R_s'], elements, t_wind, gamma=st.gamma_wind
        )
    else:
        kn_sc, sigma_c, sigma_prov = math.inf, math.nan, {}
    threshold = kn.effective_threshold(st.kn_crit, st.kn_hysteresis, inputs.prev_regime)
    diag['knudsen'] = dict(
        kn_sc=kn_sc,
        threshold_applied=threshold,
        sigma_c=sigma_c,
        provenance=sigma_prov,
    )
    if threshold != st.kn_crit:
        flags['hysteresis_active'] = True

    # Step 4: hydrostatic branch (always evaluated: its exobase quantities
    # feed the diagnostics at every dispatch).
    hs_per_element, hsd = hs.hydrostatic_rates_refined(
        inputs.profile,
        inputs.M_p,
        t_exo,
        gamma_bates=st.gamma_bates,
        kzz_default=st.kzz,
        n_levels_min=st.hydrostatic_levels_min,
        n_levels_max=st.hydrostatic_levels_max,
        rtol=st.hydrostatic_rtol,
        anchor_decades=st.T_anchor_decades,
    )
    hs_flags = hsd.pop('flags')
    mdot_hs = sum(hs_per_element.values())
    hnu, _e_ion, sigma_front = th.front_constants(elements)
    f_plus_exo = th.ionization_fraction(
        hsd['n_exo'] * 1e-6,
        hsd['T_exo'],
        f_mean / ergcm2stoWm2,
        hnu,
        sigma_front,
        th.recombination_alpha(elements, hsd['T_exo']),
    )
    unstable, contested = hs.gate_unstable(hsd['T_exo'], hsd, st.gate, f_plus_exo)
    diag['hydrostatic'] = dict(
        rate_kg_s=mdot_hs,
        convergence=hsd['convergence'],
        T_exo=hsd['T_exo'],
        T_exo_mode=st.T_exo_mode,
        r_exo=hsd['r_exo'],
        f_plus_exo=f_plus_exo,
        T_esc_neutral=hsd['T_esc_neutral'],
        T_esc_plasma=hsd['T_esc_plasma'],
        gate=st.gate,
        gate_unstable=unstable,
        detail=hsd,
    )
    if contested:
        flags['contested_ion'] = True
        diag['contested_ion'] = dict(
            hydrostatic_rate=mdot_hs,
            hydrodynamic_rate=mdot_hydro,
            note=(
                'the neutral and plasma escape-temperature conventions disagree '
                'here, so the branch assignment depends on ion physics this '
                'version does not model; both rates are recorded'
            ),
        )

    # Route. ``branch`` names the physics that produced the rate and decides
    # the split; ``label`` is what the caller reads, and the Roche screen
    # may overwrite it.
    gate_open = bolo['active']
    collisional = kn_sc <= threshold
    if not gate_open and not collisional and unstable:
        # The escape-temperature gate admits the wind beside the Jeans rate,
        # outside its own domain there (Volkov et al. 2011).
        flags['gate_rerouted'] = True
    admit = admitted(gate_open, collisional, unstable, bolo['competes'], nozzle_applicable)
    rates = dict(
        hydrostatic=mdot_hs,
        boiloff=bolo_rate,
        hydrodynamic=mdot_hydro,
        residual=bolo_rate,
        nozzle=nozzle_rate,
    )

    def compete(noz, phases):
        """Gas flows and rates [kg/s] for ``select_outflow``, and the result of a mixed orbit.

        If the limit acts on an eccentric orbit, the larger gas flow leaves at each phase, and the
        branch that carries more mass stands for both. The limit never raises the rate. The last
        item is ``None`` or the budget of both and whether the limit lowers boil-off there.
        """
        gas = dict(boiloff=bolo_gas, residual=bolo_gas, nozzle=noz['rate_gas_kg_s'])
        limited = dict(rates, nozzle=noz['rate_applicable_kg_s'])
        limit_acts = bolo_rate < bolo_gas or noz['power_limited_orbit_fraction'] > 0.0
        shared = inputs.e > 0.0 and bolo['competes'] and bolo_gas > 0.0 and noz['applicable']
        if not (limit_acts and shared):
            return gas, limited, None
        part, budget, boil_limited = larger_flows(phases, bolo_gas, boil_mean, power_budget)
        part['residual'] = part['boiloff']
        if budget is None:
            return part, limited, None
        shared_rate = min(part['boiloff'] + part['nozzle'], max(gas.values()))
        # The other branch keeps its own rate, which the Roche screen compares with the wind.
        lead = max(part.values())
        limited |= {name: shared_rate for name in part if part[name] == lead}
        return part, limited, (budget, boil_limited)

    gas_rates, limited, mixed = compete(noz, phases)
    # A nozzle win keeps the bound winner's flow radius: the lobe radius
    # would pin xi_flow at the fixed lobe-to-Hill ratio.
    winner, bound = select_outflow(admit, gas_rates, limited)
    flow_radii = {
        'hydrostatic': hsd['r_exo'],
        'boiloff': bolo['R_sonic'],
        'hydrodynamic': max(base['r'], rr['R_s']),
        'residual': bolo['R_sonic'],
    }
    flow_radius = flow_radii[bound]
    rate = limited[winner]
    per_species = dict(hs_per_element) if winner == 'hydrostatic' else None
    branch_of = {
        'hydrostatic': 'hydrostatic',
        'boiloff': 'boiloff',
        'hydrodynamic': hydro_label,
        'residual': 'boiloff',
        'nozzle': 'roche_overflow',
    }
    branch = branch_of[winner]
    mixed = mixed if winner in gas_rates else None
    if mixed:
        budget, boil_limited = mixed
        bolo_flags = bolo_flags if boil_limited else bolo['flags']
    nozzle_flags = _nozzle_flags(phases, inputs.e, bolo_gas if mixed else -math.inf)
    if st.nozzle_temperature == 'wind':
        # Launched on the wind's column at the thermostat's temperature.
        nozzle_flags.update(free_flags)
        if thermo_nozzle.get('clamped'):
            nozzle_flags['thermostat_clamped'] = thermo_nozzle['clamped']
    candidate_flags = {
        'hydrostatic': hs_flags,
        'boiloff': bolo_flags,
        'hydrodynamic': hydro_flags,
        'residual': dict(bolo_flags, bolometric_residual=True),
        'nozzle': nozzle_flags,
    }
    ceiling = nozzle_ceiling if winner == 'nozzle' else bolo_ceiling
    if mixed:
        flags.update(candidate_flags['boiloff' if gate_open else 'residual'], **nozzle_flags)
        diag['power']['nozzle' if winner == 'nozzle' else 'boiloff'] = budget
        ceiling = budget['rate_limit_kg_s']
    # Only the warnings of the outflows that leave reach the result. A hydrostatic verdict
    # also depends on the wind that the switch rejected.
    if winner == 'hydrostatic':
        flags.update(hydro_flags)
    flags.update(candidate_flags[winner])
    label = branch

    # Step 6: the Roche screen renames the state and never touches the rate,
    # which keeps the dispatched rate continuous across the label boundary,
    # since the tested flow radius belongs to the branch that won the rate.
    xi_flow = r_hill / flow_radius if flow_radius > 0 else math.inf
    # The atmosphere's outer extent separates the two overflow geometries
    # but does not trigger the screen, which asks whether the escaping flow
    # stays bound; triggering on it would move the label boundary.
    r_atm = max(float(inputs.profile.r[-1]), hsd['r_exo'])
    diag['roche'] = dict(
        R_hill_periapsis=r_hill,
        flow_radius=flow_radius,
        xi_flow=xi_flow,
        xi_ktide=xi_ktide,
        k_tide=k_factor,
        tidal_inflation=1.0 / k_factor,
        r_atmosphere=r_atm,
        rate_branch=branch,
    )
    # Two routes into the label, geometric or a nozzle win, with a geometric
    # subflag under either; ``near_roche`` warns about a bound rate's tidal
    # inflation, so it is not raised on a labeled state.
    reaches_lobe = r_atm >= noz['r_lobe']
    renamed, subflag, near = roche_label(xi_flow, xi_ktide, winner == 'nozzle', reaches_lobe)
    if renamed:
        label = 'roche_overflow'
        flags['roche_overflow'] = True
        flags['roche_subflag'] = subflag
    elif near:
        flags['near_roche'] = True

    # The label at either edge of the collisionality band, through the same
    # admission, selection, and screen as the verdict itself. The nozzle is
    # re-evaluated there, since its fluid condition at L1 reads the threshold.
    counterfactual = {}
    for edge in kn.KN_BAND:
        _, noz_e = nz.nozzle_candidate(
            inputs.M_p, inputs.M_star, inputs.a, inputs.e, kn_crit=edge, **nozzle_args
        )
        adm = admitted(
            gate_open, kn_sc <= edge, unstable, bolo['competes'], noz_e['applicable']
        )
        won, bound_e = select_outflow(adm, *compete(noz_e, noz_e['phases'])[:2])
        radius = flow_radii[bound_e]
        xi_e = r_hill / radius if radius > 0 else math.inf
        renamed_e = roche_label(xi_e, xi_ktide, won == 'nozzle', reaches_lobe)[0]
        counterfactual[edge] = 'roche_overflow' if renamed_e else branch_of[won]
    diag['knudsen']['counterfactual_labels'] = counterfactual

    # Per-species split, by the branch that produced the rate.
    if per_species is None:
        if branch.startswith('hydrodynamic') and st.fractionate and rate > 0.0:
            per_species, cdiag, cflags = closure_per_species(
                rate, elements, t_wind, inputs.M_p, base['r']
            )
            flags.update(cflags)
            diag['closure'] = cdiag
        else:
            per_species, sflags = unfractionated_split(rate, inputs.reservoirs, elements)
            flags.update(sflags)

    # Boxed diagnostics (nothing above this line reads them back).
    m_bar = mean_particle_mass(elements)
    ratio, q_net, q_c = dg.q_net_over_qc(
        eps,
        inputs.F_xuv,
        r_xuv,
        rr['R_s'],
        base['r'],
        inputs.M_p,
        m_bar,
        sigma_c if sigma_c == sigma_c else 1e-19,
    )
    diag['johnson_q'] = dict(q_net_over_qc=ratio, q_net_W=q_net, q_c_W=q_c)
    diag['guo_triple'] = dg.guo_triple(
        inputs.M_p,
        inputs.R_p,
        inputs.T_eq,
        photo['mmw'],
        inputs.M_star,
        inputs.a,
        inputs.e,
        hsd['lambda_exo_bulk'],
    )
    diag['potential_screens'] = dg.potential_screens(inputs.M_p, inputs.R_p)
    diag['erkaev_tc_K'] = dg.erkaev_tc(inputs.M_p, inputs.R_p, hsd['r_exo'], r_hill)
    diag['fluid_check'] = dg.along_profile_fluid_check(
        inputs.profile, inputs.M_p, rr['R_s'], st.kn_crit
    )
    # On the closed-form wind before the luminosity cap: that cap is L/(g R_p K)
    # and the check's cooling time is set by the same L, so testing it against
    # itself would return K rather than a verdict on the wind.
    wind_rate = min(bolo['mdot_parker'], bolo['mdot_bondi'])
    diag['tang_timescale'] = bl.tang_timescale_check(
        inputs.M_p, inputs.R_p, inputs.F_int, wind_rate, inputs.reservoirs
    )
    diag['self_consistency'] = dg.self_consistency_screen(inputs.reservoirs, rate, inputs.age)
    diag['rate_floor'] = dg.rate_floor_screen(rate)
    diag['base_level'] = dict(
        # PROTEUS finds R_xuv from p_Pa, so it is the pressure of the profile at r_m.
        p_Pa=base.get('p_profile', base['p']),
        p_heated_Pa=base['p'],
        p_physical_Pa=base.get('p_physical'),
        r_m=base['r'],
        T_K=base['T'],
        clamp_decades=base_flags.get('base_clamp_decades'),
        flags=dict(base_flags),
    )

    # Output contract: non-negative bulk rate, per-species rates summing to
    # it exactly.
    rate = max(rate, 0.0)
    per_species = {el: max(v, 0.0) for el, v in per_species.items()}
    tot = sum(per_species.values())
    if tot > 0.0 and rate > 0.0 and abs(tot - rate) / rate > 1e-9:
        per_species = {el: v * rate / tot for el, v in per_species.items()}
    if st.power_limit and winner in ('boiloff', 'residual', 'nozzle'):
        en.check_rate(rate, ceiling)
    return EscapeResult(
        regime=label,
        rate_branch=branch,
        mdot=rate,
        per_species=per_species,
        flags=flags,
        diagnostics=diag,
    )


def _power_budget(
    inputs: EscapeInputs,
    r_photo: float,
    T_out: float,
    c_s: float,
    separation: float,
    heat: float | None = None,
) -> dict:
    """Power that star and interior give to an outflow, from :func:`~zephyrus.energy.outflow_limit`.

    The starlight and the Hill radius are those at the orbital ``separation`` [m].
    """
    # The mean of (a / d)^2 over the orbit in time is 1 / sqrt(1 - e^2).
    flux_factor = (inputs.a / separation) ** 2 * math.sqrt(1.0 - inputs.e**2)
    return en.outflow_limit(
        M_p=inputs.M_p,
        R_p=inputs.R_p,
        r_hill=hy.hill_radius_periapsis(inputs.M_p, inputs.M_star, separation, 0.0),
        r_photo=r_photo,
        F_bol=inputs.F_bol * flux_factor,
        F_int=inputs.F_int,
        profile=inputs.profile,
        T_surf=_surface_temperature(inputs),
        T_out=T_out,
        c_s=c_s,
        tidal=inputs.settings.tidal,
        heat=heat,
    )


def _surface_temperature(inputs: EscapeInputs) -> float:
    """Surface temperature [K], the one of the lowest level if none is given."""
    return float(inputs.profile.T[0] if inputs.T_surf is None else inputs.T_surf)


def _column_above(profile: Profile, level: dict) -> nz.GasColumn:
    """The profile from ``level`` up, with the cross section of the gas per level."""
    above = np.flatnonzero(np.asarray(profile.p) < level['p'] * (1.0 - 1e-9))
    p, T, mmw = [level['p']], [level['T']], [level['mmw']]
    sigma = [kn.sigma_mixture(level['vmr'], level['T'])[0]]
    for i in above:
        T_i = float(profile.T[i])
        p.append(float(profile.p[i]))
        T.append(T_i)
        mmw.append(float(profile.mmw[i]))
        vmr = {sp: float(np.asarray(v)[i]) for sp, v in profile.vmr.items()}
        sigma.append(kn.sigma_mixture(vmr, T_i)[0])
    return nz.GasColumn(p=p, T=T, mu_kg=mmw, sigma_m2=sigma)


def _nozzle_flags(phases: list[nz.Phase], e: float, rival: float) -> dict:
    """Warnings of the gas that leaves through L1 on an orbit of eccentricity ``e``.

    Only the ``phases`` count where L1 has more gas than the ``rival`` flow [kg/s] of boil-off.
    """
    timed = [phase for phase in phases if phase.weight]
    larger = [phase for phase in timed if phase.rate > rival]
    leaving = [phase for phase in larger if phase.flow is not None]
    out = {}
    if any(phase.saturated for phase in leaving):
        # The photospheric potential reached the L1 value, so the rate is the
        # lobe-filling boundary value of the model rather than an interior point.
        out['nozzle_saturated'] = True
    if e > 0.0:
        # A time average of the circular formula over the orbit, since periapsis
        # bounds the rate from opposite sides with and without saturation.
        out['nozzle_orbit_averaged'] = True
    if len(leaving) < len(timed):
        # Gas leaves through L1 only on a part of the orbit, so its duty-cycled
        # rate omits the wind driven on the rest of the orbit.
        out['nozzle_partial_orbit'] = True
    if any(phase.limited for phase in larger):
        out['power_limited'] = True
    return out


def _resolve_wind_base(inputs: EscapeInputs, t_exo: float) -> tuple[dict, dict]:
    """The wind-base level, and what happens when the profile cannot reach it.

    Locates the base by the configured method; when the physical base
    pressure lies above the profile top and the policy is ``'extend'``,
    the level is re-evaluated on the Bates extension at ``t_exo``, which is
    the exobase temperature the hydrostatic branch is given, so the two
    structures are one structure. Flagged ``base_extended``; under
    ``'clamp'`` (default) the clamped top level and its recorded clamp
    distance stand.
    """
    st = inputs.settings
    boreas_scalars = None
    if st.base_method == 'boreas':
        boreas_scalars = {'R_p': inputs.R_p, 'T_eq': inputs.T_eq, 'F_xuv': inputs.F_xuv}
    base, flags = wind_base_level(
        inputs.profile,
        inputs.M_p,
        method=st.base_method,
        fixed_pressure=st.P_base_fixed,
        boreas_scalars=boreas_scalars,
    )
    if flags.get('base_clamped') and st.base_out_of_range == 'extend':
        p_target = base.get('p_physical')
        # Only a base above the profile top lies on the extension.
        if p_target is not None and p_target < float(inputs.profile.p[-1]):
            ext = hs.bates_extension(
                inputs.profile,
                inputs.M_p,
                t_exo,
                gamma=st.gamma_bates,
                anchor_decades=st.T_anchor_decades,
            )
            p_ext = np.asarray(ext['p'])
            if p_target >= p_ext[-1]:
                lz = np.log(p_ext[::-1])
                lt = math.log(p_target)
                r = float(np.interp(lt, lz, ext['r'][::-1]))
                T = float(np.interp(lt, lz, ext['T'][::-1]))
                n = p_target / (kb * T)
                base = dict(
                    p=float(p_target),
                    p_physical=float(p_target),
                    r=r,
                    T=T,
                    mmw=float(ext['mu']),
                    n=float(n),
                    rho=float(n * ext['mu']),
                    vmr=dict(ext['vmr']),
                    kzz=None,
                )
                flags.pop('base_clamped', None)
                flags.pop('base_clamp_decades', None)
                flags['base_extended'] = True
            else:
                # The extension itself truncates (unbound) above the target
                # level; the clamp to the profile top stands, flagged.
                flags['base_extension_truncated'] = True
    return base, flags


def _base_inside(
    inputs: EscapeInputs, base: dict, t_exo: float, r_hill: float, method: str
) -> dict:
    """The wind base, moved to the Hill radius when it lies beyond.

    The temperature and the composition there come from the profile, or from the Bates
    extension when the profile ends below. The XUV does not reach gas as dense as the
    profile, so the base keeps its pressure from before the move. With the ``method``
    ``'lopez'`` this pressure rises to the Lopez (2017) base pressure for the gas and the
    gravity at the new radius. ``p_profile`` is the pressure of the profile there, which the
    base never exceeds. A planet whose surface lies beyond the Hill radius has its base at the
    surface.
    """
    r = np.asarray(inputs.profile.r, dtype=float)
    r_edge = max(r_hill, float(r[0]))
    if base['r'] <= r_edge:
        return base
    if r_edge <= r[-1]:
        level = interp_at_pressure(
            inputs.profile, pressure_at_radius(inputs.profile, r_edge)[0]
        )
    else:
        st = inputs.settings
        ext = hs.bates_extension(
            inputs.profile,
            inputs.M_p,
            t_exo,
            gamma=st.gamma_bates,
            anchor_decades=st.T_anchor_decades,
        )
        level = dict(
            base,
            p=math.exp(float(np.interp(r_edge, ext['r'], np.log(ext['p'])))),
            T=float(np.interp(r_edge, ext['r'], ext['T'])),
            mmw=float(ext['mu']),
        )
    p = base['p']
    if method == 'lopez':
        g = G * inputs.M_p / r_edge**2
        p = max(p, lopez_base_pressure(atomize(level['vmr']), g))
    p = min(p, level['p'])
    n = p / (kb * level['T'])
    moved = dict(r=r_edge, p=p, n=n, rho=n * level['mmw'], p_physical=base['p_physical'])
    return dict(level, **moved, p_profile=level['p'])


def _wind_flux(F_xuv: float) -> float:
    """The flux that sets the wind state [W m^-2], the surface average F_xuv / 4.

    It is the full-surface geometry of the energy- and photon-limited
    rates, which spread the power a disk intercepts over the sphere.
    Murray-Clay et al. (2009) evaluate the wind at the substellar flux.
    """
    return 0.25 * F_xuv


def _resolve_t_exo(inputs: EscapeInputs, channels: dict) -> float:
    """The hydrostatic exobase temperature per the configured mode.

    The default is the prescribed value: the exobase temperature is the
    branch's dominant sensitivity and is owned by the caller. The optional
    thermostat mode evaluates the local heating-cooling balance at the
    profile top under the surface-averaged flux F_xuv / 4. A conduction-free
    local balance biases the estimate high (heating scales with density, the cooling channels with its square),
    so the mode is an estimator, not a default.
    """
    st = inputs.settings
    if st.T_exo_mode != 'thermostat':
        return st.T_exo_value
    prof = inputs.profile
    top = {
        'p': float(prof.p[-1]),
        'r': float(prof.r[-1]),
        'mmw': float(prof.mmw[-1]),
        'n': float(prof.p[-1]) / (kb * float(prof.T[-1])),
        'vmr': {sp: float(np.asarray(v)[-1]) for sp, v in prof.vmr.items()},
    }
    t_exo, _detail = th.solve_wind_temperature(
        inputs.T_eq,
        top,
        atomize(top['vmr']),
        _wind_flux(inputs.F_xuv),
        col_co2=th.overlying_co2_column(top, inputs.M_p),
        **channels,
    )
    return t_exo
