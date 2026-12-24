"""
!!! info "`energy.py`"
    Energy limit of the bolometrically driven outflows, boil-off and the L1 nozzle.<br>
    Author: Tim Lichtenberg
"""

from __future__ import annotations

import math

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

    Minus the integral of ``cp dT`` from the surface up the column, to the point
    where the gas first reaches the outflow temperature. It is negative where the
    outflow is hotter than the surface. ``cp`` is linear in T between 2 levels,
    and the lowest level holds it down to the surface. When no level reaches the
    outflow, the integral goes on from the point nearest in T, a level or the
    surface, with the ``cp`` of that point.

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
    if T_surf == T_out:
        return 0.0
    T = np.concatenate(([T_surf], profile.T))
    cp = np.concatenate((profile.cp[:1], profile.cp))
    reached = (T - T_out) * (T_surf - T_out) <= 0.0
    if reached.any():
        end = int(np.argmax(reached))
        w = (T_out - T[end - 1]) / (T[end] - T[end - 1])
        cp_out = (1.0 - w) * cp[end - 1] + w * cp[end]
    else:
        end = int(np.argmin(np.abs(T - T_out))) + 1
        cp_out = cp[end - 1]
    return -float(np.trapezoid(np.append(cp[:end], cp_out), np.append(T[:end], T_out)))


def starlight_radius(M_p: float, R_p: float, heat: float, r_max: float, r_hill: float) -> float:
    """Radius of the disc that takes up the starlight [m].

    The height that the gas reaches with its own heat, where ``lift`` equals
    ``heat``. Below it the gas pays for its lift itself; above it, it needs power
    from outside. In an adiabatic envelope this is the radiative-convective
    boundary, the disc radius of Tang et al. (2025, arXiv 2410.21584, Eq. 13).
    Tang et al. (2024, p. 13) take the larger radius where the starlight reaches
    an optical depth of about 10.

    Parameters
    ----------
    M_p, R_p : float
        Planet mass [kg] and surface radius [m].
    heat : float
        Heat that the gas gives off on its way up [J kg^-1].
    r_max : float
        Upper bound of the disc [m], at most ``r_hill``.
    r_hill : float
        Hill radius [m], as in :func:`lift`.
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
) -> dict:
    """Largest mass-loss rate that star and interior can pay for.

    First law for 1 kg of gas in a steady stream, from rest at the surface to the
    sound speed at the Hill radius (Erkaev et al. 2007, Eq. 14, p. 331)::

        need = lift(r_hill) + c_s^2 / 2 - gas_heat
        rate <= (pi R_disc^2 F_bol + 4 pi R_p^2 F_int) / need

    Tang et al. (2024, ApJ 976, 221) build the same balance in their Eq. (18),
    p. 12, with the starlight on a disc in Eq. (22), p. 13. The interior power is
    that of Gupta & Schlichting (2019, MNRAS 487, 24, Eq. 8). This is an upper
    limit: it adds both powers and takes them as fully used, while Tang et al.
    let the interior alone pay for the depths that no starlight reaches (Eq. 27,
    p. 14). The rate that the interior alone can pay comes with it.

    Parameters
    ----------
    M_p, R_p : float
        Planet mass [kg] and surface radius [m].
    r_hill : float
        Hill radius at periapsis [m].
    r_photo : float
        Photospheric radius [m]. The disc of the starlight stays inside it.
    F_bol, F_int : float
        Stellar flux at the planet, averaged over the orbit, and interior heat
        flux at the surface [W m^-2], both at or above 0.
    profile : Profile
        Atmosphere column, for the heat of the gas.
    T_surf : float
        Surface temperature [K].
    T_out, c_s : float
        Temperature [K] and isothermal sound speed [m s^-1] of the outflow.
    tidal : bool
        Whether the star lowers the barrier. Without it the gas climbs to infinity.

    Returns
    -------
    dict
        ``rate_limit_kg_s`` and ``rate_interior_kg_s``, both ``inf`` where the
        heat of the gas pays for everything; the 3 parts ``lift_J_kg``,
        ``kinetic_J_kg`` and ``heat_J_kg`` of ``need_J_kg``; the disc radius
        ``R_starlight``; and the powers ``L_star_W`` and ``L_int_W``.
    """
    heat = gas_heat(profile, T_surf, T_out)
    climb = lift(M_p, R_p, max(r_hill, R_p), r_hill) if tidal else G * M_p / R_p
    kinetic = 0.5 * c_s**2
    need = climb + kinetic - heat
    r_disc = starlight_radius(
        M_p, R_p, heat, min(r_photo, r_hill), r_hill if tidal else math.inf
    )
    L_star = math.pi * r_disc**2 * F_bol
    L_int = 4.0 * math.pi * R_p**2 * F_int
    return dict(
        rate_limit_kg_s=(L_star + L_int) / need if need > 0.0 else math.inf,
        rate_interior_kg_s=L_int / need if need > 0.0 else math.inf,
        need_J_kg=need,
        lift_J_kg=climb,
        kinetic_J_kg=kinetic,
        heat_J_kg=heat,
        R_starlight=r_disc,
        L_star_W=L_star,
        L_int_W=L_int,
    )


def check_power(rate: float, budget: dict) -> None:
    """Raise ``RuntimeError`` when a rate [kg s^-1] needs more power than ``budget`` holds.

    ``budget`` is the result of :func:`outflow_limit`. The margin of 1e-9 covers
    round-off in the split of the rate over the elements.
    """
    power = budget['L_star_W'] + budget['L_int_W']
    if rate * budget['need_J_kg'] > power * (1.0 + 1e-9):
        raise RuntimeError(
            f'the loss of {rate:.6g} kg/s needs {rate * budget["need_J_kg"]:.6g} W, but star '
            f'and interior give {power:.6g} W'
        )
