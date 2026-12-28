"""
!!! info "`energy.py`"
    Power limit of the bolometrically driven outflows, boil-off and the L1 nozzle.<br>
    Author: Tim Lichtenberg
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from itertools import pairwise

import numpy as np
from scipy.optimize import brentq

from zephyrus.constants import G, kb
from zephyrus.profiles import Profile


def lift(M_p: float, R_p: float, r: float, r_hill: float) -> float:
    """Energy that raises gas from the surface to radius ``r`` [J kg^-1].

    Difference of the potential ``-(G M_p / r) (1 + r^3 / (2 r_hill^3))`` on the
    line to the star, the limit of Erkaev et al. (2007, A&A 472, 329, Eqs. 2 and
    5) for a planet far lighter than its star and far smaller than its orbit. At
    ``r = r_hill`` it is ``G M_p / R_p`` times their Eq. (17), p. 331. The
    factored form does not cancel for ``R_p`` close to ``r_hill``.

    Parameters
    ----------
    M_p : float
        Planet mass [kg].
    R_p, r : float
        Surface radius and target radius [m]. The result rises with ``r`` up to
        ``r_hill``.
    r_hill : float
        Hill radius [m]; ``math.inf`` leaves the tide out.
    """
    return G * M_p * (r - R_p) * (1.0 / (r * R_p) - (r + R_p) / (2.0 * r_hill**3))


def gas_heat(profile: Profile, T_surf: float, T_out: float) -> float:
    """Heat that the gas gives off between the surface and the outflow [J kg^-1].

    Minus the integral of ``cp dT`` from the surface up the column to the outflow
    temperature. Each temperature counts once, with the ``cp`` where the gas first
    reaches it, so an inversion adds nothing. The result is negative where the
    outflow is hotter than the surface. ``cp`` is linear in T between 2 levels, and
    the lowest level holds it down to the surface. Beyond the coldest level (the
    hottest one for a warm outflow) the ``cp`` of that level holds.

    Parameters
    ----------
    profile : Profile
        Atmosphere column, base to top. Without ``cp`` the gas counts as diatomic,
        with the constant ``7/2 k / m`` for the mean particle mass m of the lowest
        level.
    T_surf, T_out : float
        Temperature of the surface and of the outflow [K].
    """
    if profile.cp is None:
        return 3.5 * kb / float(profile.mmw[0]) * (T_surf - T_out)
    T = np.concatenate(([T_surf], profile.T), dtype=float)
    cp = np.concatenate((profile.cp[:1], profile.cp), dtype=float)
    # y is the way from T_surf towards T_out [K]; a level adds the part beyond all lower ones.
    sign, goal = math.copysign(1.0, T_out - T_surf), abs(T_out - T_surf)
    y = sign * (T - T_surf)
    reached = np.minimum(np.maximum.accumulate(y), goal)
    step = np.diff(reached)
    slope = np.divide(np.diff(cp), np.diff(y), out=np.zeros_like(step), where=step > 0.0)
    middle = 0.5 * (reached[1:] + reached[:-1])
    heat = np.sum(step * (cp[:-1] + slope * (middle - y[:-1])))
    return -sign * float(heat + (goal - reached[-1]) * cp[np.argmax(y)])


def starlight_radius(M_p: float, R_p: float, heat: float, r_max: float, r_hill: float) -> float:
    """Radius of the disc that takes up the starlight [m].

    The height that the gas reaches with its own heat, where ``lift`` equals
    ``heat``; above it the gas needs power from outside. In an adiabatic envelope
    this is the radiative-convective boundary, the disc radius of Tang et al.
    (2025, ApJ 989, 28, Eq. 13). Tang et al. (2024, p. 13) take the larger radius
    where the starlight reaches an optical depth of about 10. The starlight that
    the gas absorbs above this disc is left out, so the limit can be too low.

    Parameters
    ----------
    M_p, R_p : float
        Planet mass [kg] and surface radius [m].
    heat : float
        Heat that the gas gives off on its way up [J kg^-1].
    r_max : float
        Upper bound of the disc [m], at most ``r_hill``.
    r_hill : float
        Hill radius [m]; ``math.inf`` leaves the tide out, as in :func:`lift`.
    """
    if heat <= 0.0 or r_max <= R_p:
        return R_p
    if lift(M_p, R_p, r_max, r_hill) <= heat:
        return r_max
    return brentq(lambda r: lift(M_p, R_p, r, r_hill) - heat, R_p, r_max, rtol=1e-12)


def outflow_limit(
    M_p: float,
    R_p: float,
    r_hill: float,
    r_photo: float,
    F_bol: float,
    F_int: float,
    profile: Profile,
    T_surf: float,
    T_out: float,
    c_s: float,
    tidal: bool = True,
    heat: float | None = None,
) -> dict:
    """Largest mass-loss rate that star and interior can pay for.

    Energy balance of 1 kg of gas in a steady stream, from rest at the surface to the
    sound speed at the Hill radius (Erkaev et al. 2007, Eq. 14, p. 331), or at infinity
    without the tide of the star::

        need = lift(r_hill) + c_s^2 / 2 - gas_heat
        rate <= (pi R_disc^2 F_bol + 4 pi R_p^2 F_int) / need

    Tang et al. (2024, ApJ 976, 221) build the same balance in their Eq. (18),
    p. 12, with the starlight on a disc in Eq. (22), p. 13. The interior power is
    that of Gupta & Schlichting (2019, MNRAS 487, 24, Eq. 8). This takes both
    powers as fully used, while Tang et al. let the interior alone pay for the depths
    that no starlight reaches (Eq. 27, p. 14). A stream that passes the Hill radius
    above the sound speed needs more than ``need``.

    Parameters
    ----------
    M_p, R_p : float
        Planet mass [kg] and surface radius [m].
    r_hill : float
        Hill radius [m] at the separation of planet and star that ``F_bol`` belongs to.
        It has no effect without the tide.
    r_photo : float
        Photospheric radius [m]. The disc of the starlight stays inside it, and inside
        the Hill radius with the tide.
    F_bol, F_int : float
        Stellar flux at the planet and interior heat flux at the surface [W m^-2],
        both at or above 0.
    profile : Profile
        Atmosphere column, for the heat of the gas.
    T_surf : float
        Surface temperature [K].
    T_out, c_s : float
        Temperature [K] and isothermal sound speed [m s^-1] of the outflow.
    tidal : bool
        Whether the star lowers the barrier. Without it the gas climbs to infinity, and
        equal light gives an equal limit at each distance.
    heat : float or None
        Result of :func:`gas_heat` [J kg^-1] for this column and these temperatures, to use it
        again.

    Returns
    -------
    dict
        ``rate_limit_kg_s`` and ``rate_interior_kg_s``, both ``inf`` where the
        heat of the gas pays for everything; the 3 parts ``lift_J_kg``,
        ``kinetic_J_kg`` and ``heat_J_kg`` of ``need_J_kg``; the disc radius
        ``R_starlight``; and the powers ``L_star_W`` and ``L_int_W``.

    Raises
    ------
    ValueError
        For a flux that is negative or not finite, and for any other number that is
        not positive and finite.
    """
    positive = dict(M_p=M_p, R_p=R_p, r_hill=r_hill, r_photo=r_photo)
    positive |= dict(T_surf=T_surf, T_out=T_out, c_s=c_s)
    given = positive | dict(F_bol=F_bol, F_int=F_int)
    for name, value in given.items():
        if not (0.0 <= value < math.inf) or (name in positive and value == 0.0):
            bound = 'positive and finite' if name in positive else 'finite and >= 0'
            raise ValueError(f'{name} must be {bound}, got {value!r}')
    M_p, R_p, r_hill, r_photo, T_surf, T_out, c_s, F_bol, F_int = map(float, given.values())
    r_hill = r_hill if tidal else math.inf
    heat = gas_heat(profile, T_surf, T_out) if heat is None else heat
    climb = lift(M_p, R_p, max(r_hill, R_p), r_hill) if tidal else G * M_p / R_p
    kinetic = 0.5 * c_s**2
    need = climb + kinetic - heat
    r_disc = starlight_radius(M_p, R_p, heat, min(r_photo, r_hill), r_hill)
    L_star = math.pi * r_disc**2 * F_bol
    L_int = 4.0 * math.pi * R_p**2 * F_int
    return dict(
        rate_limit_kg_s=math.inf if need <= 0.0 else (L_star + L_int) / need,
        rate_interior_kg_s=math.inf if need <= 0.0 else L_int / need,
        need_J_kg=need,
        lift_J_kg=climb,
        kinetic_J_kg=kinetic,
        heat_J_kg=heat,
        R_starlight=r_disc,
        L_star_W=L_star,
        L_int_W=L_int,
    )


# Entries of a budget that can be infinite, so that their mean over an orbit has its own rule.
RATES = ('rate_limit_kg_s', 'rate_interior_kg_s')


def _mean_power(phases: list[tuple[float, dict, float]]) -> dict:
    """Mean power [W] that the gas flow of some phases needs, and the one they have.

    A phase whose heat pays for everything needs 0, and its power pays for no other phase. So a
    need that crosses 0 on the orbit gives no large terms, unlike a mean of power over need.
    """
    time = math.fsum(w for w, _, _ in phases)
    needed = math.fsum(w * flow * max(b['need_J_kg'], 0.0) for w, b, flow in phases)
    available = math.fsum(w * (b['L_star_W'] + b['L_int_W']) for w, b, _ in phases)
    return dict(power_needed_W=needed / time, power_available_W=available / time)


def orbit_mean(phases: list[tuple[float, dict, float | None]]) -> dict:
    """Mean over an orbit of the budgets of :func:`outflow_limit` at its phases.

    Parameters
    ----------
    phases : list of tuple
        Time weight, budget and gas flow [kg s^-1] of each phase. The flow can be above the
        limit of its budget. It is ``None`` where the outflow is closed. A phase of weight 0
        counts only for the smallest limit.

    Returns
    -------
    dict
        The weighted mean of each entry, with other rules for the rates and the powers.
        Where a limit is at or below the flow of any phase, its rate is the mean of the
        smaller of the 2, with 0 for a closed phase. Else it is the mean flow times the
        smallest limit over flow: the loss at which the limit starts to act. It is ``inf``
        if no phase that loses gas needs power, and the smallest limit if no gas leaves.
        ``power_needed_W`` and ``power_available_W`` are means over the phases that lose gas.
        If none does, they are 0 and the mean over the orbit.
    """
    total = math.fsum(w for w, _, _ in phases)
    keys = [key for key in phases[0][1] if key not in RATES]
    mean = {key: math.fsum(w * b[key] for w, b, _ in phases) / total for key in keys}
    losing = [phase for phase in phases if phase[2]]
    losing = losing if any(w for w, _, _ in losing) else []
    for key in RATES:
        if not losing:
            mean[key] = min(b[key] for _, b, _ in phases)
        elif any(b[key] <= flow for _, b, flow in losing):
            mean[key] = math.fsum(w * min(flow, b[key]) for w, b, flow in losing) / total
        else:
            loss = math.fsum(w * flow for w, _, flow in losing) / total
            mean[key] = min(loss / flow * b[key] for _, b, flow in losing)
    return mean | _mean_power(losing or [(w, b, 0.0) for w, b, _ in phases])


def switch_angles(
    conditions_at: Callable, angles: Iterable[float], rtol: float
) -> set[tuple[float, float]]:
    """Angles [rad] at which a condition switches between 2 neighbours of ``angles``.

    Parameters
    ----------
    conditions_at : callable
        Sequence of booleans at an angle, always the same conditions in the same order.
    angles : iterable of float
        Rising angles [rad], at least 0. A condition that switches twice between 2 of them is
        not found.
    rtol : float
        Largest distance between the 2 angles of a switch, relative to the angle, and at
        least 1e-15 rad.

    Returns
    -------
    set of tuple
        For each switch the last known angle before it and the first one after it. Conditions
        that switch together share it.
    """
    known = [(angle, conditions_at(angle)) for angle in angles]
    switches = set()
    for (start, before), (stop, after) in pairwise(known):
        for i in range(len(before)):
            if before[i] == after[i]:
                continue
            low, high = start, stop
            while high - low > max(rtol * high, 1e-15):
                middle = 0.5 * (low + high)
                if conditions_at(middle)[i] == before[i]:
                    low = middle
                else:
                    high = middle
            switches.add((low, high))
    return switches


def budget_switches(budget: dict, flow: float) -> tuple[bool, ...]:
    """Conditions of a budget of :func:`outflow_limit` that bend its entries where they switch.

    Whether each of the 2 limits is below the ``flow`` [kg s^-1], the lift passes the heat of the
    gas, the gas needs power, and the Hill radius lies above the surface, so that a lift exists.
    """
    return (
        *(budget[key] < flow for key in RATES),
        budget['lift_J_kg'] > budget['heat_J_kg'],
        budget['need_J_kg'] > 0.0,
        budget['lift_J_kg'] > 0.0,
    )


def orbit_budget(
    budget_at: Callable,
    flow: float,
    e: float,
    limited: bool = True,
    arcs: Iterable[tuple[float, float]] = ((0.0, math.inf),),
) -> dict:
    """Mean over an orbit of the budget of a gas flow that is the same along the whole orbit.

    Stronger light and a shorter climb raise the limit towards periapsis, so the limit lowers
    the flow around apoapsis first. The mean in time is an integral over the eccentric anomaly
    E with ``dt`` proportional to ``(1 - e cos E) dE``. It is split where the limit or the one
    of the interior starts to act, and at the other conditions of :func:`budget_switches`. From
    the start of each part the panels grow by a factor of 4, with 12 Gauss-Legendre nodes each.
    They follow the narrow peak of the limit at periapsis that a need close to 0 there gives.

    Parameters
    ----------
    budget_at : callable
        Budget of :func:`outflow_limit` at a separation in units of the semi-major axis. Its
        limits must not rise with the separation, and its lift must not fall.
    flow : float
        Rate without the power limit [kg s^-1].
    e : float
        Eccentricity.
    limited : bool
        Whether the gas leaves at the smaller of flow and limit at each phase. It changes
        ``power_needed_W`` only.
    arcs : iterable of (float, float)
        Ranges of the separation, in units of the semi-major axis, that the mean covers,
        without overlap.

    Returns
    -------
    dict
        The mean of each entry over the arcs. The 2 rates are the mean of the smaller of flow and
        limit if the limit lowers the flow anywhere on the orbit, and else the limit at apoapsis,
        the smallest one. ``power_needed_W`` and ``power_available_W`` are the mean powers of
        the loss.

    Raises
    ------
    ValueError
        If ``e`` lies outside [0, 1) or ``flow`` is negative or NaN.
    """
    if not (0.0 <= e < 1.0 and flow >= 0.0):
        raise ValueError(f'need an eccentricity below 1 and a flow of at least 0: {e}, {flow}')

    def loss(budget):
        """Gas flow [kg/s] that leaves at a phase."""
        return min(flow, budget['rate_limit_kg_s']) if limited else flow

    if e == 0.0:
        budget = budget_at(1.0)
        return budget | _mean_power([(1.0, budget, loss(budget))])

    def at(E):
        """Budget at the eccentric anomaly E, in a form that is exact near periapsis."""
        x = 1.0 - e + 2.0 * e * math.sin(0.5 * E) ** 2
        return x, budget_at(x)

    def anomaly(x):
        """Eccentric anomaly at the separation x, 0 inside and pi outside the orbit."""
        return 2.0 * math.asin(math.sqrt(min(max((x - 1.0 + e) / (2.0 * e), 0.0), 1.0)))

    arcs = [(anomaly(low), anomaly(high)) for low, high in arcs]
    ends = (0.0, math.pi)
    switches = switch_angles(lambda E: budget_switches(at(E)[1], flow), ends, rtol=1e-14)
    breaks = {high for _, high in switches}.union(ends, *arcs)
    _, far = at(math.pi)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    phases = []
    for start, stop in pairwise(sorted(breaks)):
        if not any(low <= start < high for low, high in arcs):
            continue
        edges = start + (stop - start) * np.append(0.0, 4.0 ** np.arange(-17, 1))
        for low, high in pairwise(np.unique(edges)):
            for node, weight in zip(nodes, weights, strict=True):
                x, budget = at(0.5 * (low + high + (high - low) * node))
                phases.append((weight * (high - low) * x, budget))
    total = math.fsum(w for w, _ in phases)
    keys = [key for key in far if key not in RATES]
    mean = {key: math.fsum(w * b[key] for w, b in phases) / total for key in keys}
    for key in RATES:
        held = math.fsum(w * min(flow, b[key]) for w, b in phases) / total
        mean[key] = far[key] if far[key] >= flow else held
    return mean | _mean_power([(w, b, loss(b)) for w, b in phases])


def check_rate(rate: float, ceiling: float) -> None:
    """Raise ``RuntimeError`` when a rate passes the one that star and interior pay for.

    Both are in kg s^-1. The margin of 1e-9 covers round-off in the
    sums over the orbit. A NaN raises too.
    """
    if not rate <= ceiling * (1.0 + 1e-9):
        raise RuntimeError(
            f'the loss of {rate:.6g} kg/s needs more power than star and interior give, '
            f'which pay for {ceiling:.6g} kg/s'
        )
