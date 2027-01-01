"""
!!! info "`nozzle.py`"
    Roche-lobe overflow: the tidally driven nozzle flow through L1.<br>
    Author: Mara Attia
"""

from __future__ import annotations

import functools
import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from itertools import pairwise
from typing import NamedTuple

import numpy as np

from zephyrus.constants import G, kb
from zephyrus.energy import RATES, budget_switches, switch_angles

# Gauss-Legendre rule on [-1, 1], and the Legendre series of the polynomial through its nodes.
NODES, WEIGHTS = np.polynomial.legendre.leggauss(12)
TO_SERIES = np.polynomial.legendre.legfit(NODES, np.eye(12), 11)

# Provenance of the branch, all closed form, from Jackson et al. (2017,
# ApJ 835, 145):
#
# - Rate: their Eq. (3), isothermal transfer through the inner Lagrange
#   point in the lineage of Ritter (1988, A&A 202, 93),
#   Mdot = e^(-1/2) rho_ph exp(-(Phi_L1 - Phi_ph)/v_th^2) v_th
#          * 2 pi v_th^2 / (Omega^2 sqrt(A (A - 1))),
#   with v_th = sqrt(kB T / mu) the isothermal sound speed and
#   Omega^2 = G (M_d + M_a) / a^3. The factors are the density at L1
#   (their Eqs. 11 to 13, source of the e^(-1/2)), the transonic speed
#   there, and the elliptical nozzle area around L1 (their Eqs. 8 and 9).
# - Nozzle curvature: A(q) from their Eq. (10) fit,
#   A = 4 + b1 / (b2 + q^(1/3) + q^(-1/3)), b1 = 2 * 3^(2/3),
#   b2 = b1/4 - 2, accurate to 0.3% for all mass ratios (their Figure 2).
# - Lobe radius: the Eggleton (1983, ApJ 268, 368) fit as printed in their
#   Section 2.1, r_R = a 0.49 q^(2/3) / (0.6 q^(2/3) + ln(1 + q^(1/3))).
# - Potentials: their Eq. (14) volume-averaged Roche potential, at the lobe
#   radius for Phi_L1 and at the launch radius for Phi_ph. The expansion
#   converges only inside the lobe, so at and beyond contact the exponent
#   is clamped at zero, their lobe-filling case (Figure 5 solid curves).
# - Column: with a ``GasColumn`` the density at L1 follows hydrostatic
#   balance in that potential along the profile's own temperature, and L1
#   takes the sound speed found there. Koskinen et al. (2022, ApJ 929, 52,
#   their Section 3.1) take the pressure and temperature at L1 from an
#   atmosphere model in the Roche potential the same way. Without a column
#   the gas is isothermal, which is the primary's Eq. (3).
# - L1 distance: the small-mass-ratio expansion of the L1 root (see
#   ``l1_distance``).
# - Applicability: the nozzle is the flow's constriction where the
#   isothermal sonic radius G M_d / (2 v_th^2) of the gas at L1 reaches L1;
#   short of it the gas chokes at its own sonic surface first and the wind
#   branches apply. The comparison is their Section 4 and Figure 9; making
#   it a gate is this module's, not a rule they state.
# - Collisionality: the formula assumes a fluid column all the way to L1,
#   so a phase applies only where the Maxwell mean free path at the model's
#   own L1 density, rate / (v_th A), is below kn_crit times the nozzle's
#   Gaussian width sqrt(A / 2 pi) (their Eqs. 8 and 9 give A as 2 pi times
#   the product of the two transverse widths). This is the sonic-point
#   Knudsen construction of Chatterjee & Pierrehumbert (2026) moved to L1;
#   the primary does not state it.
# - Orbit average: the rate is the Kepler-weighted time average over the
#   orbit, each phase evaluated with the circular formula at its own
#   separation; the primary has no eccentric treatment.
# - Limitations carried from the primary: no heating or cooling of the flow
#   (their Section 3), a circular synchronous orbit, and no disk-stellar torque balance
#   (their Eq. 24 and Figure 6), whose regulation can make this rate an
#   overestimate.
#
# The temperature is the model's dominant uncertainty by the authors' own
# statement; the caller's `nozzle_temperature` setting chooses it.

_B1 = 2.0 * 3.0 ** (2.0 / 3.0)
_B2 = _B1 / 4.0 - 2.0


def _positive(name: str, value: float) -> float:
    """Return ``value``, or raise if it is not a positive finite number.

    The module is a public surface with its own reference page, so a caller
    reaching it directly gets a message rather than a negative mass-loss
    rate, a complex cube root, or a bare division by zero.
    """
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f'{name} must be positive and finite, got {value!r}')
    return value


def curvature_a(q: float) -> float:
    """Dimensionless L1 curvature A(q) of Jackson et al. (2017) Eq. (10).

    ``q`` is the donor-over-accretor mass ratio. The fit is symmetric under
    ``q`` to ``1/q``, equals 8 at equal masses, and tends to 4 at extreme
    ratios; it reproduces the numerical root of their Eq. (7) to 0.3% for
    all ``q`` (their Figure 2).
    """
    if q <= 0.0 or not math.isfinite(q):
        raise ValueError(f'q must be a positive finite mass ratio, got {q!r}')
    return 4.0 + _B1 / (_B2 + q ** (1.0 / 3.0) + q ** (-1.0 / 3.0))


def eggleton_lobe_radius(q: float, separation: float) -> float:
    """Volume-equivalent Roche lobe radius of the donor, in m.

    The Eggleton (1983, ApJ 268, 368) fit as printed in Jackson et al.
    (2017) Section 2.1, accurate to 1% for all mass ratios ``q`` (donor
    over accretor); ``separation`` is the orbital separation [m].
    """
    if q <= 0.0 or not math.isfinite(q):
        raise ValueError(f'q must be a positive finite mass ratio, got {q!r}')
    _positive('separation', separation)
    q13 = q ** (1.0 / 3.0)
    return separation * 0.49 * q13**2 / (0.6 * q13**2 + math.log(1.0 + q13))


def l1_distance(q: float, separation: float) -> float:
    """Distance from the donor's center to the inner Lagrange point, in m.

    The small-mass-ratio expansion of the L1 root, ``x_L1/a = eps -
    eps^2/3 - eps^3/9`` with ``eps = (q/3)^(1/3)``, which is the Hill
    radius at leading order and falls inside it beyond that, checked
    against the exact stationary point of the corotating axial potential.
    ``separation`` is the orbital separation [m].
    """
    if q <= 0.0 or not math.isfinite(q):
        raise ValueError(f'q must be a positive finite mass ratio, got {q!r}')
    _positive('separation', separation)
    eps = (q / 3.0) ** (1.0 / 3.0)
    return separation * (eps - eps**2 / 3.0 - eps**3 / 9.0)


def volume_averaged_potential(r_v: float, M_d: float, M_a: float, separation: float) -> float:
    """Volume-averaged Roche potential at volume-equivalent radius ``r_v``.

    Jackson et al. (2017) Eq. (14): the potential of the equipotential
    surface enclosing the same volume as a sphere of radius ``r_v`` around
    the donor ``M_d``, with accretor ``M_a`` at ``separation`` [m], in
    J/kg. The expansion converges inside the donor's Roche lobe and not
    outside it, and disagrees with a direct numerical evaluation by a few
    percent as ``r_v`` approaches the lobe radius, which the primary
    quantifies as about a factor of two in the final rate.
    """
    _positive('r_v', r_v)
    _positive('M_d', M_d)
    _positive('M_a', M_a)
    _positive('separation', separation)
    m_t = M_d + M_a
    x = r_v / separation
    bracket = (
        1.0
        + (m_t / M_d) * x**3 / 3.0
        + (4.0 / 45.0) * ((m_t**2 + 9.0 * M_a**2 + 3.0 * M_a * m_t) / M_d**2) * x**6
    )
    return (
        -(G * M_a / separation + G * M_a**2 / (2.0 * separation * m_t))
        - (G * M_d / r_v) * bracket
    )


def isothermal_column_density(
    rho_ref: float, r_ref: float, r: float, M_p: float, v_th: float
) -> float:
    """Density at ``r`` on an isothermal hydrostatic column through ``r_ref``.

    ``rho(r) = rho_ref exp[(G M_p / v_th^2)(1/r - 1/r_ref)]``, the closed
    solution of hydrostatic balance in a point-mass potential at constant
    sound speed. This is the column the Bernoulli argument behind the
    launch-level convention assumes: along it the product
    ``rho exp(Phi / v_th^2)`` is constant, so the nozzle rate does not
    depend on which level is called the launch level. It places that level
    consistently with the sound speed evaluating the barrier and makes no
    claim about the structure below the anchor.
    """
    _positive('r', r)
    _positive('r_ref', r_ref)
    _positive('M_p', M_p)
    _positive('v_th', v_th)
    if not math.isfinite(rho_ref) or rho_ref < 0.0:
        raise ValueError(f'rho_ref must be non-negative and finite, got {rho_ref!r}')
    return rho_ref * math.exp((G * M_p / v_th**2) * (1.0 / r - 1.0 / r_ref))


@dataclass(frozen=True)
class GasColumn:
    """The gas from the launch level up, for a transfer that follows a profile.

    Attributes
    ----------
    p : ndarray
        Pressure per level [Pa], strictly decreasing from the launch level.
    T : ndarray
        Temperature per level [K].
    mu_kg : ndarray
        Mean particle mass per level [kg].
    sigma_m2 : ndarray or None
        Collision cross section per level [m^2]; ``None`` skips the fluid
        condition at L1.
    """

    p: np.ndarray
    T: np.ndarray
    mu_kg: np.ndarray
    sigma_m2: np.ndarray | None = None

    def __post_init__(self) -> None:
        """Raise ``ValueError`` on a malformed column; store the climbed potential."""
        for name in ('p', 'T', 'mu_kg', 'sigma_m2'):
            value = getattr(self, name)
            if value is None:
                continue
            arr = np.atleast_1d(np.asarray(value, dtype=float))
            if arr.shape != np.shape(np.atleast_1d(self.p)) or arr.size == 0:
                raise ValueError(f'{name} must share the level count of p')
            if not np.all(np.isfinite(arr)) or np.any(arr <= 0.0):
                raise ValueError(f'{name} must be positive and finite at every level')
            object.__setattr__(self, name, arr)
        if np.any(np.diff(self.p) >= 0.0):
            raise ValueError('p must decrease strictly from the launch level')
        # Hydrostatic balance, d Psi = -(kB T / mu) d ln p, whatever the potential.
        c2 = kb * self.T / self.mu_kg
        ln_p = np.log(self.p / self.p[0])
        climbed = np.concatenate(([0.0], np.cumsum(-0.5 * (c2[1:] + c2[:-1]) * np.diff(ln_p))))
        object.__setattr__(self, '_ln_p', ln_p)
        object.__setattr__(self, '_climbed', climbed)

    def at_barrier(self, delta_phi: float) -> tuple[float, float, float, float | None]:
        """Gas state a potential difference ``delta_phi`` [J/kg] above the launch level.

        Returns ``(ln(p / p_launch), T, mu_kg, sigma_m2)``. Above its last
        level the column continues isothermally.
        """
        climbed = self._climbed
        T, mu = (float(np.interp(delta_phi, climbed, y)) for y in (self.T, self.mu_kg))
        sigma = self.sigma_m2
        if sigma is not None:
            sigma = float(np.interp(delta_phi, climbed, sigma))
        ln_p = float(np.interp(delta_phi, climbed, self._ln_p))
        ln_p -= max(delta_phi - float(climbed[-1]), 0.0) * mu / (kb * T)
        return ln_p, T, mu, sigma


class Phase(NamedTuple):
    """The transfer at a point of the orbit."""

    weight: float  # time, up to a common factor; 0 for a point that no mean counts
    anomaly: float  # rad, eccentric anomaly
    separation: float  # m
    T: float  # K, of the gas at L1
    v_th: float  # m/s, sound speed of the gas at L1
    rate: float  # kg/s, closed form
    flow: float | None  # kg/s, the rate to compete; None where the transfer does not apply
    limited: bool  # the rate limit lowers the flow or ends it
    saturated: bool  # the launch level is at or beyond the lobe


def _phase_state(
    M_p: float,
    M_star: float,
    sep: float,
    rho_ph: float,
    r_ph: float,
    column: GasColumn,
    q: float,
    a_curv: float,
    rate_limit: Callable[[float, float, float], float] | None = None,
) -> dict:
    """Rate, geometry, gas state at L1, and heat demand at one orbital separation.

    ``rate`` is the closed form and ``flow`` the part of it up to the ``rate_limit`` of the
    gas at L1, all in kg/s.
    """
    omega2 = G * (M_p + M_star) / sep**3
    r_lobe = eggleton_lobe_radius(q, sep)
    phi_l1 = volume_averaged_potential(r_lobe, M_p, M_star, sep)
    phi_ph = volume_averaged_potential(r_ph, M_p, M_star, sep)
    delta_phi = phi_l1 - phi_ph
    # Saturation is tested on geometry, not on the barrier: outside the lobe
    # the Eq. (14) expansion diverges downward and reports a spurious
    # barrier. The clamped lobe-filling rate is a lower bound on transfer.
    saturated = r_ph >= r_lobe
    barrier = 0.0 if saturated else delta_phi
    ln_p, T, mu_kg, sigma_m2 = column.at_barrier(barrier)
    v_th = math.sqrt(kb * T / mu_kg)
    # Log of the hydrostatic density at L1 over the launch density.
    exponent = ln_p + math.log(column.T[0] / column.mu_kg[0] * mu_kg / T)
    area = 2.0 * math.pi * v_th**2 / (omega2 * math.sqrt(a_curv * (a_curv - 1.0)))
    rate = rho_ph * math.exp(-0.5 + exponent) * v_th * area
    # Energy per unit mass from rest at the launch level to sonic at L1: the
    # applied barrier, zero at saturation, plus v_th^2/2. The enthalpy
    # difference between the two levels is left out.
    heat = max(barrier, 0.0) + 0.5 * v_th**2
    return dict(
        separation=sep,
        r_lobe=r_lobe,
        phi_L1=phi_l1,
        phi_ph=phi_ph,
        delta_phi=delta_phi,
        exponent_applied=exponent,
        area_m2=area,
        saturated=saturated,
        rate=rate,
        flow=min(rate, rate_limit(sep, T, v_th)) if rate_limit else rate,
        heat=heat,
        R_L1=l1_distance(q, sep),
        T=T,
        mu_kg=mu_kg,
        sigma_m2=sigma_m2,
        v_th=v_th,
        R_sonic=G * M_p / (2.0 * v_th**2),
    )


def _l1_density_and_width(st: dict) -> tuple[float, float]:
    """Density of colliding particles at L1 [m^-3] implied by the flow, and the nozzle's width [m]."""
    density = st['flow'] / (st['v_th'] * st['area_m2'] * st['mu_heavy_kg'])
    return density, math.sqrt(st['area_m2'] / (2.0 * math.pi))


def _kn_l1(n_l1: float, h_l1: float, sigma_m2: float | None) -> float:
    """Maxwell mean free path at L1 over the nozzle width; NaN without a cross section."""
    if sigma_m2 is None:
        return math.nan
    inverse = math.sqrt(2.0) * sigma_m2 * n_l1 * h_l1
    return math.inf if inverse <= 0.0 else 1.0 / inverse


def _collisional(st: dict, kn_crit: float) -> bool:
    """Whether the gas at L1 is a fluid at this phase; always True without a cross section."""
    if st['sigma_m2'] is None:
        return True
    return _kn_l1(*_l1_density_and_width(st), st['sigma_m2']) <= kn_crit


def _split(
    part: tuple[float, float, float, float], switches: Iterable[tuple[float, float]]
) -> list[tuple[float, float, float, float]]:
    """The parts of a part of the orbit between its switches.

    A part is its 2 ends and the known angles [rad] next to them on its side of the switches.
    """
    low, high, first, last = part
    marks = [(low, first), *sorted(switches), (last, high)]
    ends = [low, *(0.5 * sum(switch) for switch in marks[1:-1]), high]
    return [
        (*pair, start[1], stop[0])
        for pair, (start, stop) in zip(pairwise(ends), pairwise(marks), strict=True)
    ]


def orbit_phases(
    state_at: Callable, conditions: Callable, e: float, rates: Callable = lambda state: ()
) -> list[tuple]:
    """Time weights and states whose weighted mean is the mean over the orbit in time.

    The separation ``x a`` has ``x = 1 - e cos E`` with the eccentric anomaly E, and by Kepler
    ``dt`` is proportional to ``x dE``. Half an orbit is enough. The integral runs over the angle
    s with ``tan(s / 2) = ((1 + e) / (1 - e))^(1/4) tan(E / 2)``, halfway between E and the true
    anomaly: its equal steps are short near periapsis, and still short in time near apoapsis.

    The state is known at 33 equally spaced angles from s = 0 to pi. If no condition switches
    between them and the trapezoidal rules on all and on every 2nd angle agree to 0.3 percent,
    they are the nodes. Otherwise the orbit is split at each switch, with 12 Gauss-Legendre nodes
    in each part. The states at the 33 angles and at both sides of each switch then have the
    weight 0, for a caller that looks for a smallest value. The nodes of a part can show more
    switches, which split it too. A condition that switches twice between 2 neighbouring points can
    be missed.

    A rate can have a narrow peak at the end of a part, where the energy that the gas needs is
    close to 0. The polynomial through the nodes then misses the known rate at this end, and the
    part is split again, 1/16 of its length from there. Where it misses the rate at one of the 33
    angles inside the part, the part is split at this angle.

    Parameters
    ----------
    state_at : callable
        State of the gas, a dict, at a separation in units of the semi-major axis.
    conditions : callable
        Booleans of a state, always the same ones in the same order. The state must be smooth
        between their switches.
    e : float
        Eccentricity, at least 0 and below 1.
    rates : callable
        Quantities of a state, finite and at least 0, whose means get more nodes at a narrow
        peak.

    Returns
    -------
    list of tuple
        Weight, eccentric anomaly [rad], separation in units of the semi-major axis, and state of
        each phase. The weights are proportional to the time.

    Raises
    ------
    ValueError
        If ``e`` lies outside [0, 1).
    """
    if not 0.0 <= e < 1.0:
        raise ValueError(f'e must satisfy 0 <= e < 1, got {e!r}')
    if e == 0.0:
        return [(1.0, 0.0, 1.0, state_at(1.0))]
    stretch = math.sqrt((1.0 + e) / (1.0 - e))

    @functools.cache
    def at(s):
        """Time per angle up to a constant factor, E, separation, and state at the angle s."""
        near, far = stretch * math.cos(0.5 * s) ** 2, math.sin(0.5 * s) ** 2
        x = 1.0 - e + 2.0 * e * far / (near + far)
        E = 2.0 * math.atan2(math.sqrt(far), math.sqrt(near))
        return x / (near + far), E, x, state_at(x)

    def integrands(angles):
        """The time per angle, and the rates times this time, 1 row for each angle."""
        return np.array(
            [[w, *(w * rate for rate in rates(st))] for w, _, _, st in map(at, angles)]
        )

    steps = np.linspace(0.0, math.pi, 33).tolist()
    switch_at = functools.partial(switch_angles, lambda s: conditions(at(s)[-1]), rtol=1e-12)
    switches = switch_at(steps)
    if not switches:
        weights = np.array([0.5, *[1.0] * 31, 0.5])
        values = integrands(steps)
        # The 2 rules differ by over 0.3 percent where the steps do not resolve the time or a rate.
        fine, coarse = weights @ values, 2.0 * weights[::2] @ values[::2]
        if np.all(np.abs(fine - coarse) <= 0.003 * fine):
            return [(w, *at(s)[1:]) for w, s in zip(weights * values[:, 0], steps)]
    parts = _split((0.0, math.pi, 0.0, math.pi), switches)
    phases = [(0.0, *at(s)[1:]) for s in (*steps, *(s for pair in switches for s in pair))]
    done = 0.0  # integral over the finished parts
    while parts:
        trials = []
        for low, high, *ends in parts:
            angles = 0.5 * (low + high + (high - low) * NODES)
            values = integrands(angles)
            known = [ends[0], *(s for s in steps if low < s < high), ends[1]]
            place = (2.0 * np.array(known) - low - high) / (high - low)
            fit = np.polynomial.legendre.legval(place, TO_SERIES @ values).T
            miss = (high - low) * np.abs(fit - integrands(known))
            trials.append((0.5 * (high - low) * WEIGHTS @ values, miss, angles, known))
        total = done + sum(integral for integral, *_ in trials)
        again = []
        for part, trial in zip(parts, trials, strict=True):
            low, high, *ends = part
            integral, miss, angles, known = trial
            # The parts share the tolerance. The error of an integral is far below its miss.
            poor = np.any(miss > 0.06 * total / len(parts), axis=0) & (high - low > 1e-12)
            # The nodes can show a switch that the known angles miss. In shorter parts round-off can
            # switch a condition too.
            found = high - low > 1e-9 and switch_at(sorted({*known, *angles.tolist()}))
            if found:
                again += _split(part, found)
                phases += [(0.0, *at(s)[1:]) for pair in found for s in pair]
                continue
            if np.any(poor):
                edge = (high - low) / 16.0
                cuts = [low + edge, *known[1:-1], high - edge]
                cut = cuts[np.argmax(miss[:, np.argmax(poor)])]
                again += [(low, cut, ends[0], cut), (cut, high, cut, ends[1])]
                continue
            done = done + integral
            phases += [
                (weight * (high - low) * w, *point)
                for weight, (w, *point) in zip(WEIGHTS, map(at, angles), strict=True)
            ]
        parts = again
    return phases


def _averaged(st: dict) -> list[float]:
    """Rates [kg/s] and powers [W] of a state whose means over the orbit must be accurate.

    Each has a tolerance relative to its own mean. The unlimited gas flow needs its own one, since
    the closed form can be far larger where the transfer is closed.
    """
    flow = st['is_open'] * st['flow']
    budget = st['budget']
    if not budget:
        return [st['rate'], flow, st['gas']]
    passed = [st['is_open'] * min(st['rate'], budget[key]) for key in RATES]
    needed = flow * max(budget['need_J_kg'], 0.0)
    available = budget['L_star_W'] + budget['L_int_W']
    return [st['rate'], flow, st['gas'], *passed, needed, available]


def nozzle_candidate(
    M_p: float,
    M_star: float,
    a: float,
    e: float,
    rho_ph: float,
    r_ph: float,
    T: float,
    mu_kg: float,
    *,
    sigma_m2: float | None = None,
    mu_heavy_kg: float | None = None,
    kn_crit: float = 1.0,
    column: GasColumn | None = None,
    rate_limit: Callable[[float, float, float], float] | None = None,
    budget_at: Callable[[float, float, float], dict] | None = None,
    states: dict | None = None,
    rival: float = math.inf,
) -> tuple[float, dict]:
    """Orbit-averaged Roche-lobe overflow rate through the L1 nozzle.

    The rate is Jackson et al. (2017) Eq. (3) at each orbital separation,
    averaged in time over the orbit and duty-cycled over the arc where the
    overflow description applies.

    Parameters
    ----------
    M_p, M_star : float
        Donor (planet) and accretor (star) masses [kg].
    a, e : float
        Semi-major axis [m] and eccentricity.
    rho_ph, r_ph : float
        Density [kg m^-3] and radius [m] of the launch level. The profile
        radius stands in for the volume-equivalent photospheric radius
        without the primary's Appendix distortion conversion. The level
        choice cancels along one hydrostatic column, up to the tidal terms
        between the levels: with ``column`` on any profile, without it only
        on an isothermal one.
    T, mu_kg : float
        Temperature [K] and mean particle mass [kg] of the launch level.
        Without ``column`` they hold all the way to L1.
    sigma_m2 : float or None
        Collision cross section [m^2] of the gas at L1. When given, a phase
        applies only where the L1 Knudsen number is at most ``kn_crit``;
        ``None`` skips that test, which leaves the closed form comparable
        with the primary's published rates.
    mu_heavy_kg : float or None
        Mean mass [kg] of the particles that ``sigma_m2`` belongs to, for the density in the
        L1 Knudsen number. An ionized gas needs it, because its ``mu_kg`` also counts the
        electrons. ``None`` takes the mean particle mass at L1. It holds with ``column`` too.
    kn_crit : float
        Knudsen threshold at L1, used only with a cross section.
    column : GasColumn or None
        The profile from the launch level up. When given, the density,
        temperature, mean particle mass, and cross section at L1 follow it,
        and ``T``, ``mu_kg``, and ``sigma_m2`` are not used.
    rate_limit : callable or None
        Largest rate [kg s^-1] that star and interior pay for, from the orbital
        separation [m] and the temperature [K] and sound speed [m s^-1] of the gas
        at L1 there. It caps the flow at each phase, before the L1 density
        and the fluid condition are taken from it. ``None`` sets no limit.
    budget_at : callable or None
        Budget of :func:`zephyrus.energy.outflow_limit` from the same input. The means over
        the phases of its power and of the smaller of the closed form and each of its limits
        are then accurate too, also without ``rate_limit``.
    states : dict or None
        States of the gas by separation, filled here. A next call that differs only in ``e``
        and ``kn_crit`` can take the same dict and saves their evaluation.
    rival : float
        Gas flow [kg s^-1] of another outflow, the same on the whole orbit. Each part of the
        orbit between 2 switches then has 1 larger gas flow.

    Returns
    -------
    (rate, detail)
        The orbit-averaged rate [kg/s], unguarded so that it stays
        comparable with the primary's published rates, and a detail dict.
        The rate a caller should compete is
        ``detail['rate_applicable_kg_s']``, the same average duty-cycled
        over the arc where the overflow description applies and held below
        ``rate_limit``, and ``detail['rate_gas_kg_s']`` is the one without
        ``rate_limit``; ``detail['phases']`` lists a :class:`Phase` for each point.
        The detail dict holds the mass ratio and curvature; the
        geometry (lobe radius, both potentials, the applied exponent, the
        nozzle area, ``saturated``) at periapsis; the applicable and saturated
        orbit fractions, and the fraction on which ``rate_limit`` lowers the
        applicable flow or ends it; the periapsis and apoapsis rates of the closed form;
        the temperature, mean particle mass, sound speed, sonic radius,
        density, Gaussian width, and Knudsen number of the flow at L1 at
        periapsis (``T_K``, ``mu_kg``, ``v_th``, ``R_sonic``, ``n_L1_m3``,
        ``H_L1_m``, ``kn_L1``), the density with ``mu_heavy_kg`` if given; and the lift power, of the applicable flow
        (``power_lift_W``) and of the closed form over the full orbit
        (``power_lift_full_orbit_W``).
    """
    for name, value in (
        ('M_p', M_p),
        ('M_star', M_star),
        ('a', a),
        ('r_ph', r_ph),
        ('T', T),
        ('mu_kg', mu_kg),
    ):
        _positive(name, value)
    if not math.isfinite(rho_ph) or rho_ph < 0.0:
        raise ValueError(f'rho_ph must be non-negative and finite, got {rho_ph!r}')
    if sigma_m2 is not None:
        _positive('sigma_m2', sigma_m2)
    if mu_heavy_kg is not None:
        _positive('mu_heavy_kg', mu_heavy_kg)
    _positive('kn_crit', kn_crit)
    if column is None:
        # One level: isothermal from the launch level to L1.
        column = GasColumn(
            p=[1.0], T=[T], mu_kg=[mu_kg], sigma_m2=None if sigma_m2 is None else [sigma_m2]
        )
    q = M_p / M_star
    a_curv = curvature_a(q)
    states = {} if states is None else states

    @functools.cache
    def state_at(x):
        """Gas at L1 at the separation ``x a``, and where the transfer is open and limited."""
        sep = a * x
        if sep not in states:
            st = _phase_state(M_p, M_star, sep, rho_ph, r_ph, column, q, a_curv, rate_limit)
            st['mu_heavy_kg'] = st['mu_kg'] if mu_heavy_kg is None else mu_heavy_kg
            st['budget'] = budget_at(sep, st['T'], st['v_th']) if budget_at else {}
            states[sep] = st
        st = dict(states[sep])
        # Where the sonic surface lies inside L1, or the gas at L1 is no fluid,
        # the nozzle carries nothing.
        sonic = st['R_sonic'] >= st['R_L1']
        fluid = _collisional(st, kn_crit)
        st['is_open'] = sonic and fluid
        # The limit counts also where it leaves too little gas for a fluid.
        limited = st['flow'] < st['rate']
        gas_fluid = _collisional(st | {'flow': st['rate']}, kn_crit) if limited else fluid
        st['is_limited'] = sonic and gas_fluid and limited
        st['gas'] = sonic * gas_fluid * st['rate']
        # Each condition by itself: L1 can open by one of them and close soon after by another.
        st['switches'] = (
            sonic,
            fluid,
            gas_fluid,
            limited,
            st['saturated'],
            st['rate'] > rival,
            *(budget_switches(st['budget'], st['rate']) if budget_at else ()),
        )
        return st

    # A secular caller needs mass per unit time, so each phase takes the
    # circular formula at its separation, weighted with its time.
    phases = orbit_phases(state_at, lambda st: st['switches'], e, _averaged)
    total = math.fsum(w for w, _, _, _ in phases)

    def mean(value):
        """Mean over the orbit in time of a function of the state."""
        return math.fsum(w * value(st) for w, _, _, st in phases) / total

    peri, apo = state_at(1.0 - e), state_at(1.0 + e)
    n_l1, h_l1 = _l1_density_and_width(peri)
    return mean(lambda st: st['rate']), dict(
        T_K=peri['T'],
        mu_kg=peri['mu_kg'],
        v_th=peri['v_th'],
        R_sonic=peri['R_sonic'],
        q=q,
        A=a_curv,
        a_periapsis=a * (1.0 - e),
        r_lobe=peri['r_lobe'],
        phi_L1=peri['phi_L1'],
        phi_ph=peri['phi_ph'],
        delta_phi=peri['delta_phi'],
        exponent_applied=peri['exponent_applied'],
        area_m2=peri['area_m2'],
        saturated=peri['saturated'],
        R_L1=peri['R_L1'],
        R_sonic_over_R_L1=peri['R_sonic'] / peri['R_L1'],
        R_sonic_over_R_L1_apoapsis=apo['R_sonic'] / apo['R_L1'],
        rate_periapsis_kg_s=peri['rate'],
        rate_apoapsis_kg_s=apo['rate'],
        rate_applicable_kg_s=mean(lambda st: st['is_open'] * st['flow']),
        rate_gas_kg_s=mean(lambda st: st['gas']),
        phases=[
            Phase(
                weight=w,
                anomaly=E,
                separation=a * x,
                T=st['T'],
                v_th=st['v_th'],
                rate=st['rate'],
                flow=st['flow'] if st['is_open'] else None,
                limited=st['is_limited'],
                saturated=st['saturated'],
            )
            for w, E, x, st in phases
        ],
        n_L1_m3=n_l1,
        H_L1_m=h_l1,
        kn_L1=_kn_l1(n_l1, h_l1, peri['sigma_m2']),
        applicable=any(w and st['is_open'] for w, _, _, st in phases),
        applicable_orbit_fraction=mean(lambda st: st['is_open']),
        saturated_orbit_fraction=mean(lambda st: st['saturated']),
        power_limited_orbit_fraction=mean(lambda st: st['is_limited']),
        power_lift_W=mean(lambda st: st['is_open'] * st['flow'] * st['heat']),
        power_lift_full_orbit_W=mean(lambda st: st['rate'] * st['heat']),
    )
