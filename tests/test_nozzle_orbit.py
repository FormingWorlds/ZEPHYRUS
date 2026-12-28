"""Tests for the orbit mean of the L1 transfer in ``src/zephyrus/nozzle.py``.

Invariants checked here:

- Mean in time: the rate on an eccentric orbit is the mean over the orbit of the rate that the
  same planet has on a circular orbit at each distance.
- Edges: a transfer that opens on a short part of the orbit counts with the length of this part.
- Closed form: a gas that flows without power below 1 distance has an integral by hand.

The reference integral is built in this file. It takes only the rate at 1 distance from the code.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import dataclasses
import math
from unittest import mock

import numpy as np
import pytest
from scipy.optimize import bisect

from zephyrus import dispatcher
from zephyrus.constants import G, amu, au2m, kb
from zephyrus.dispatcher import EscapeInputs, dispatch
from zephyrus.nozzle import nozzle_candidate, orbit_phases
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

GAS = {'H2': (2.016 * amu, 3.5), 'H2O': (18.015 * amu, 6.0)}  # particle mass [kg], cp in k_B
# Planets whose L1 transfer is open or held by the power limit on a part of the orbit.
NAMES = 'e M_p R_p gas p_surf T_surf T_eq M_star a F_bol F_int'.split()
PLANETS = [
    (0.3, 5.53, 1.58, 'H2O', 3.7e8, 1700.0, 508.0, 0.97, 0.00772, 15100.0, 390.0),
    (0.4, 4.6, 1.68, 'H2', 1.3e6, 3020.0, 287.0, 0.31, 0.00643, 1550.0, 7.2),
    (0.6, 0.527, 0.833, 'H2', 1.1e7, 1750.0, 222.0, 0.26, 0.0139, 549.0, 1.0e4),
    (0.6, 2.94, 1.32, 'H2', 3.1e6, 3170.0, 225.0, 0.17, 0.00954, 583.0, 130.0),
    (0.6, 7.49, 1.69, 'H2O', 6.6e7, 3680.0, 334.0, 0.11, 0.00624, 2830.0, 35.0),
    (0.8, 9.0, 1.9, 'H2O', 2.4e6, 3620.0, 1770.0, 0.69, 0.0256, 2.23e6, 140.0),
    (0.8, 2.16, 1.32, 'H2O', 2.4e7, 3380.0, 828.0, 0.44, 0.024, 1.06e5, 2.5e5),
    (0.8, 0.647, 0.901, 'H2', 2.2e7, 2460.0, 493.0, 0.84, 0.0215, 13400.0, 1000.0),
    (0.8, 3.99, 1.42, 'H2O', 1.4e8, 3380.0, 411.0, 0.76, 0.025, 6490.0, 380.0),
    (0.8, 5.1, 1.77, 'H2', 1.1e6, 2480.0, 561.0, 0.1, 0.0146, 22500.0, 3.0e5),
    # The limit starts to act and the transfer closes within 1 step of the search.
    (0.8, 0.641, 0.992, 'H2', 1.2e8, 3640.0, 2590.0, 1.3, 0.0253, 1.02e7, 75.0),
]


def _planet(e, M_p, R_p, gas, p_surf, T_surf, T_eq, M_star, a, F_bol, F_int, T_end=None):
    """A planet with a dry adiabat from the surface to ``T_eq`` and a level column above it.

    Masses are in Earth and solar masses, ``R_p`` in Earth radii, ``a`` in au, the rest in SI
    units. With ``T_end`` [K] the column goes from ``T_eq`` at 20 mbar to ``T_end`` at 1 Pa,
    linear in the logarithm of the pressure. It stops where the radius would pass 200 ``R_p``.
    """
    m, cp = GAS[gas]
    M_p, R_p = M_p * Me, R_p * Re
    lnp = np.linspace(math.log(p_surf), 0.0, 160)
    T = np.maximum(T_surf * np.exp((lnp - lnp[0]) / cp), T_eq)
    if T_end is not None:
        T += (T_end - T_eq) * np.maximum(1.0 - lnp / math.log(2000.0), 0.0)
    step = kb * 0.5 * (T[1:] + T[:-1]) / (G * M_p * m) * np.diff(lnp)
    inverse = 1.0 / R_p + np.concatenate(([0.0], np.cumsum(step)))
    n = int(np.sum(np.minimum.accumulate(inverse) > 0.005 / R_p))
    profile = Profile(
        p=np.exp(lnp[:n]),
        r=1.0 / inverse[:n],
        T=T[:n],
        vmr={gas: np.ones(n)},
        mmw=np.full(n, m),
        cp=np.full(n, cp * kb / m),
    )
    return EscapeInputs(
        M_p=M_p,
        R_p=R_p,
        M_star=M_star * Ms,
        a=a * au2m,
        e=e,
        T_eq=T_eq,
        F_xuv=1e-3 * F_bol,
        F_bol=F_bol,
        F_int=F_int,
        kappa_photo=0.01,
        profile=profile,
    )


def _dispatched(inp):
    """The result, and the rate [kg/s] of the L1 transfer on a circular orbit at a distance [m]."""
    with mock.patch.object(dispatcher.nz, 'nozzle_candidate', wraps=nozzle_candidate) as spy:
        res = dispatch(inp)
    (M_p, M_star, _, _), gas = spy.call_args_list[0]

    def circular(d):
        return nozzle_candidate(M_p, M_star, d, 0.0, **gas)[1]['rate_applicable_kg_s']

    return res, circular


def _mean_in_time(circular, a, e, parts=400, grading=1.5):
    """Mean of ``circular`` over an orbit, split where the transfer opens or closes.

    The integral runs over the eccentric anomaly E of half an orbit, with the time
    ``(1 - e cos E) dE`` and 4 Gauss-Legendre nodes in each of ``parts`` intervals, which are
    closer together near periapsis, the more so for a high ``grading``.
    """

    def rate(E):
        return circular(a * (1.0 - e + 2.0 * e * math.sin(0.5 * E) ** 2))

    edges = math.pi * (np.arange(parts + 1) / parts) ** grading
    flows = [rate(E) > 0.0 for E in edges]
    jumps = [
        bisect(lambda E: (rate(E) > 0.0) - 0.5, *edges[i : i + 2], xtol=1e-13)
        for i in range(parts)
        if flows[i] != flows[i + 1]
    ]
    edges = np.sort(np.append(edges, jumps))
    nodes, weights = np.polynomial.legendre.leggauss(4)
    E = 0.5 * (edges[:-1, None] + edges[1:, None] + np.diff(edges)[:, None] * nodes)
    dt = 0.5 * np.diff(edges)[:, None] * weights * (1.0 - e * np.cos(E))
    return float(np.sum(dt * np.vectorize(rate)(E)) / math.pi)


def _phase_mean(phases, value):
    """Mean in time of a function of the separation in units of the semi-major axis."""
    weighted = math.fsum(w * value(x) for w, _, x, _ in phases)
    return weighted / math.fsum(w for w, _, _, _ in phases)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [0.0, 1e-9, 0.3, 0.81, 0.99, 0.999, 0.9999])
def test_the_phases_follow_kepler(e):
    """The phases have the exact means over the time of an orbit.

    The mean of the separation x in units of the semi-major axis is 1 + e^2 / 2, and the one of
    the light 1 / x^2 is 1 / sqrt(1 - e^2). A state that ends at a separation lasts for the time
    E - e sin E of Kepler's equation, on both sides of periapsis or of apoapsis. The eccentric
    anomaly E of each phase gives its separation, and both ends of the half orbit are there.
    """

    def mean(value, conditions=lambda st: (), state_at=lambda x: {}):
        phases = orbit_phases(state_at, conditions, e)
        for _, E, x, _ in phases:
            assert x == pytest.approx(1.0 - e + 2.0 * e * math.sin(0.5 * E) ** 2, rel=1e-12)
        if e:
            anomalies = [E for _, E, _, _ in phases]
            assert [min(anomalies), max(anomalies)] == pytest.approx([0.0, math.pi], abs=1e-12)
        return _phase_mean(phases, value)

    error = 1e-12 if e < 0.999 else 2e-3
    light = math.sqrt(1.0 - e**2) * mean(lambda x: x**-2)
    assert light == pytest.approx(1.0, rel=error)
    assert mean(lambda x: x) == pytest.approx(1.0 + 0.5 * e**2, rel=error)
    for E in (1e-6, 1e-5, 1e-3, 0.02, 0.5, 2.0, 3.1) if e > 1e-3 else ():
        edge = 1.0 - e + 2.0 * e * math.sin(0.5 * E) ** 2
        near = mean(lambda x: x < edge, lambda near: [near], lambda x: x < edge)
        assert near == pytest.approx((E - e * math.sin(E)) / math.pi, rel=2e-3)


@pytest.mark.parametrize('centre, width', [(0.5, 1e-8), (0.9, 1e-3), (1.1, 1e-3), (1.5, 1e-8)])
@pytest.mark.parametrize('scale', [1.0, 1e35])
def test_a_peak_of_a_rate_is_found_between_the_steps(centre, width, scale):
    """A narrow peak at an end of the orbit, or one that touches a step inside it, has its mean.

    ``scale`` sets the size of a second, smooth rate. It must not send the search to the wrong
    end. Reference: the integral over the separation x, with ``x dE = x dx / (e sin E)``.
    """
    e = 0.5
    if abs(centre - 1.0) < 0.4:  # put the peak on a step
        steps = np.linspace(0.0, math.pi, 33)
        near = math.sqrt((1.0 + e) / (1.0 - e)) * np.cos(0.5 * steps) ** 2
        x = 1.0 - e + 2.0 * e * np.sin(0.5 * steps) ** 2 / (near + np.sin(0.5 * steps) ** 2)
        centre = x[np.argmin(np.abs(x - centre))]

    def peak(x):
        return math.exp(-(((x - centre) / width) ** 2))

    state = mock.Mock(side_effect=lambda x: x)
    phases = orbit_phases(state, lambda x: (), e, lambda x: (peak(x), scale * (x - 0.5) ** 6))
    assert state.call_count < 500
    mean = _phase_mean(phases, peak)
    # With x = centre +- u^2 at an end of the orbit the integrand is smooth, inside with u.
    u = np.linspace(0.0 if centre in (0.5, 1.5) else -6.0, 6.0, 4001)
    if centre in (0.5, 1.5):
        x = centre + (1.0 - centre) / e * width * u**2
        dx, sine = 2.0 * width * u, np.sqrt(width * np.abs(2.0 * e - width * u**2)) * u / e
        speed = np.divide(dx, e * sine, out=np.full_like(u, 0.0), where=u > 0.0)
        speed[0] = speed[1]
    else:
        x = centre + width * u
        speed = width / np.sqrt(e**2 - (1.0 - x) ** 2)
    shape = np.exp(-(((x - centre) / width) ** 2))
    assert mean == pytest.approx(np.trapezoid(shape * x * speed, u) / math.pi, rel=2e-2)


@pytest.mark.parametrize('waves', [20, 40])
def test_many_peaks_of_a_rate_share_the_error(waves):
    """A rate with many narrow peaks along the orbit has its mean to 1 percent.

    The peaks are the ones of a limit that passes a need of 0 many times, cut at the flow 1. An
    error that each peak passes on its own adds up to 8 and 14 percent here. The number of states
    stays bounded, because finished parts count in the total. Reference: the midpoint rule with
    400 000 steps.
    """
    e = 0.5

    def limited(x):
        return 1.0 / np.maximum(1.0, 100.0 * np.abs(np.sin(waves * x)))

    state = mock.Mock(side_effect=lambda x: x)
    phases = orbit_phases(state, lambda x: (), e, lambda x: (limited(x),))
    assert state.call_count < 70 * waves
    mean = _phase_mean(phases, limited)
    x = 1.0 - e * np.cos((np.arange(400_000) + 0.5) * math.pi / 400_000)
    assert mean == pytest.approx(np.average(limited(x), weights=x), rel=1e-2)


@pytest.mark.physics_invariant
def test_the_needed_power_has_its_mean_where_the_flow_is_smooth():
    """A narrow peak of the needed energy at periapsis counts, though no rate has a peak there.

    The needed power is the mean in time of flow times need. The 33 equal steps are accurate for
    the flow and wrong by 16 percent for this power. Reference: circular orbits.
    """
    a, e = 0.02 * au2m, 0.05
    planet = 3.0 * Me, Ms
    gas = dict(rho_ph=0.1, r_ph=2.0 * Re, T=1200.0, mu_kg=2.3 * amu)

    def need(d):
        return 1.0 + 1e6 * math.exp(-(((d / a - 1.0 + e) / 1e-4) ** 2))

    def budget(d, T, c_s):
        free = dict.fromkeys(('rate_limit_kg_s', 'rate_interior_kg_s'), math.inf)
        return free | dict(
            need_J_kg=need(d), lift_J_kg=1e7, heat_J_kg=0.0, L_star_W=1, L_int_W=0
        )

    def power(d):
        return need(d) * nozzle_candidate(*planet, d, 0.0, **gas)[1]['rate_applicable_kg_s']

    phases = nozzle_candidate(*planet, a, e, budget_at=budget, **gas)[1]['phases']
    needed = math.fsum(p.weight * p.flow * need(p.separation) for p in phases)
    mean = _mean_in_time(power, a, e, grading=5.0)
    assert needed / math.fsum(w for w, *_ in phases) == pytest.approx(mean, rel=1e-3)
    equal = orbit_phases(lambda x: x, lambda x: (), e)  # the 33 steps
    plain = _phase_mean(equal, lambda x: power(x * a))
    assert plain < 0.9 * mean


def test_a_transfer_that_opens_for_no_time_does_not_apply():
    """A state without time next to a switch can be open, but the transfer then moves no gas."""
    a = 0.02 * au2m
    gas = dict(rho_ph=0.1, r_ph=2.0 * Re, T=1200.0, mu_kg=2.3 * amu, sigma_m2=2e-19)

    def power(d, T, c_s):
        return math.inf if d < a else 0.0

    def phases(state_at, *_):
        return [(0.0, 0.0, 0.5, state_at(0.5)), (1.0, math.pi, 1.5, state_at(1.5))]

    with mock.patch('zephyrus.nozzle.orbit_phases', phases):
        rate, noz = nozzle_candidate(3.0 * Me, Ms, a, 0.5, rate_limit=power, **gas)
    assert rate > 0.0 and noz['phases'][0].flow > 0.0  # gas leaves in the state without time
    assert noz['rate_applicable_kg_s'] == 0.0 and noz['applicable'] is False


@pytest.mark.physics_invariant
@pytest.mark.parametrize('back', [1e-5, 1e-4, 1e-2])
@pytest.mark.parametrize('e', [0.1, 0.6])
def test_a_short_part_at_apoapsis_has_its_time(e, back):
    """A condition that switches ``back`` [rad] before apoapsis splits the orbit there.

    Kepler gives the part of the time after it, ``(back + e sin back) / pi``. A distance to the
    switch relative to the angle from periapsis is too coarse for the first 2 cases.
    """
    edge = 2.0 * e * math.sin(0.5 * back) ** 2  # distance of the switch from apoapsis
    phases = orbit_phases(lambda x: x, lambda x: (1.0 + e - x < edge,), e)
    share = _phase_mean(phases, lambda x: 1.0 + e - x < edge)
    assert 0.0 < share == pytest.approx((back + e * math.sin(back)) / math.pi, rel=1e-3)
    assert _phase_mean(phases, lambda x: x) == pytest.approx(1.0 + 0.5 * e**2, rel=1e-8)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('width', [None, 1e-3], ids=['first nodes', 'nodes at a peak'])
def test_a_short_window_that_only_a_node_shows_has_its_time(width):
    """A condition that holds on 2e-6 of the distance around 1 node has its time by Kepler.

    None of the 33 angles lies in the window. In the second case the node belongs to a part that
    is refined at a narrow peak of a rate at periapsis, so that the first nodes miss it too.
    """
    e = 0.5

    def rates(x):
        return () if width is None else (1.0 / (1.0 + ((x - 0.5) / width) ** 2),)

    def nodes(rates):
        return {
            x for w, _, x, _ in orbit_phases(lambda x: x, lambda x: (x < 0.8,), e, rates) if w
        }

    first = nodes(lambda x: ())
    fresh = sorted(first if width is None else nodes(rates) - first)
    centre = fresh[len(fresh) // 2]
    edges = centre - 1e-6, centre + 1e-6
    phases = orbit_phases(lambda x: x, lambda x: (x < 0.8, edges[0] < x < edges[1]), e, rates)
    start, stop = (math.acos((1.0 - x) / e) for x in edges)
    time = (stop - start - e * (math.sin(stop) - math.sin(start))) / math.pi
    share = _phase_mean(phases, lambda x: edges[0] < x < edges[1])
    assert share == pytest.approx(time, rel=1e-6, abs=0.0)
    for edge in edges:  # the states on both sides of a switch are there, without time
        near = [x - edge for w, _, x, _ in phases if w == 0.0 and abs(x - edge) < 1e-10]
        assert any(gap <= 0.0 for gap in near) and any(gap >= 0.0 for gap in near)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('acts, fluid', [(True, True), (False, True), (True, False)])
def test_the_limit_and_the_end_of_the_fluid_start_at_their_distance(acts, fluid):
    """The parts of the time with a limited flow, and with a fluid at L1, follow Kepler's equation.

    A limit of half the closed form starts at 1.1 a, or acts on the whole orbit. In the last case
    it falls with the distance, and the gas at L1 stops being a fluid where a circular planet finds
    the Knudsen number at its critical value.
    """
    a, e = 0.02 * au2m, 0.4
    planet = 3.0 * Me, Ms
    gas = 1e-6, 2.0 * Re, 1500.0, 2.3 * amu

    def closed_form(d):
        return nozzle_candidate(*planet, d, 0.0, *gas)[0]

    def power(d, T, c_s):
        if not fluid:
            return 0.5 * closed_form(a) * (a / d) ** 8
        return 0.5 * closed_form(d) if acts and d > 1.1 * a else math.inf

    def kn_l1(d):
        return nozzle_candidate(*planet, d, 0.0, *gas, sigma_m2=2e-19, rate_limit=power)[1][
            'kn_L1'
        ]

    kn_crit = 1.0 if fluid else kn_l1(1.1 * a)
    _, noz = nozzle_candidate(
        *planet, a, e, *gas, sigma_m2=2e-19, kn_crit=kn_crit, rate_limit=power
    )
    E = math.acos(-0.1 / e)  # 1 - e cos E = 1.1
    inside = (E - e * math.sin(E)) / math.pi
    limited = noz['power_limited_orbit_fraction']
    if fluid:
        assert limited == pytest.approx((1.0 - inside) * acts, rel=1e-9, abs=1e-15)
        assert noz['applicable_orbit_fraction'] == pytest.approx(1.0, rel=1e-12)
    else:
        assert kn_l1(1.05 * a) < kn_crit < kn_l1(1.15 * a)
        assert noz['applicable_orbit_fraction'] == pytest.approx(inside, rel=1e-9)
        assert 1.2 * inside < limited  # also where too little gas is left for a fluid


@pytest.mark.physics_invariant
def test_the_time_with_more_gas_at_l1_is_known_where_the_limit_closes_the_transfer():
    """The closed form is above the rate of the rival inside 1.1 a, for a time by Kepler's equation.

    The limit leaves too little gas for a fluid at L1 on the whole orbit, so that no phase is
    open. The warning about the power counts this time.
    """
    a, e = 0.02 * au2m, 0.4
    planet = 3.0 * Me, Ms
    gas = 1e-6, 2.0 * Re, 1500.0, 2.3 * amu
    rival = nozzle_candidate(*planet, 1.1 * a, 0.0, *gas)[0]
    _, noz = nozzle_candidate(
        *planet, a, e, *gas, sigma_m2=2e-19, rate_limit=lambda *_: 1e-20 * rival, rival=rival
    )
    phases = noz['phases']
    assert all(phase.flow is None and phase.limited for phase in phases)
    E = math.acos(-0.1 / e)  # 1 - e cos E = 1.1
    more = math.fsum(phase.weight for phase in phases if phase.rate > rival)
    total = math.fsum(phase.weight for phase in phases)
    assert more / total == pytest.approx((E - e * math.sin(E)) / math.pi, rel=1e-9)


@pytest.mark.parametrize('e', [-0.1, 1.0, 1.5, math.nan, math.inf])
def test_an_open_orbit_has_no_phases(e):
    """A time over the orbit needs a closed orbit. A NaN is refused too."""
    with pytest.raises(ValueError, match='0 <= e < 1'):
        orbit_phases(lambda x: {}, lambda st: (), e)
    assert len(orbit_phases(lambda x: {}, lambda st: (), 0.5)) > 30


def test_the_options_of_the_transfer_need_their_names():
    """A number without a name after the particle mass can take the place of another option."""
    state = 3.0 * Me, Ms, 0.02 * au2m, 0.1, 1e-6, 2.0 * Re, 1200.0, 2.3 * amu
    with pytest.raises(TypeError, match='positional'):
        nozzle_candidate(*state, 2e-19)
    assert nozzle_candidate(*state, sigma_m2=2e-19)[1]['kn_L1'] > 0.0


@pytest.mark.physics_invariant
@pytest.mark.parametrize('planet', PLANETS, ids=lambda p: f'e{p[0]}-{p[3]}-{p[1]}')
def test_a_transfer_on_a_part_of_the_orbit_has_its_mean_in_time(planet):
    """The rate is within 1 percent of the mean over circular orbits at all distances.

    On these orbits the transfer opens, closes or meets the power limit at some distance. A sum
    over 64 phases counts whole phases there. It is wrong by 5 to 35 percent for the first 10.
    """
    inp = _planet(*planet)
    res, circular = _dispatched(inp)
    assert res.rate_branch == 'roche_overflow'
    rate = res.diagnostics['nozzle']['rate_kg_s']
    assert rate == pytest.approx(_mean_in_time(circular, inp.a, inp.e), rel=1e-2)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('a', [0.5142558886694074, 0.5142558906694074, 0.55])
def test_a_short_transfer_near_periapsis_has_its_closed_form(a):
    """Without light and interior heat, gas crosses L1 only where its own heat pays for the lift.

    At e = 0.99 this is a short arc around periapsis, inside a distance d. The planet fills
    its lobe there, so the rate goes as the cube of the distance, and the mean is the integral of
    ``(1 - e cos E)^4`` up to this distance. The first 2 orbits differ by 300 m in size. A sum
    over 64 phases finds gas on the first one only.
    """
    inp = _planet(0.99, 3.0, 1.4, 'H2', 1e8, 3000.0, 700.0, 0.5, a, 0.0, 0.0)
    res, circular = _dispatched(inp)
    near = 1.01 * inp.a * (1.0 - inp.e)
    d = bisect(lambda x: (circular(x) > 1e-3 * circular(near)) - 0.5, near, inp.a, rtol=1e-13)
    E = np.linspace(0.0, math.acos((1.0 - d / inp.a) / inp.e), 4001)
    dose = np.trapezoid((1.0 - inp.e * np.cos(E)) ** 4, E) / math.pi
    law = circular(near) * (inp.a / near) ** 3 * dose
    assert E[-1] < 0.1 * math.pi
    assert res.diagnostics['nozzle']['rate_kg_s'] == pytest.approx(law, rel=1e-2)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('shift', [-1e-5, 0.0, 1e-6, 1e-5, 1e-3])
@pytest.mark.parametrize('limited', [True, False], ids=['limited', 'free'])
@pytest.mark.parametrize('light', [0.1, 100.0])
def test_a_narrow_peak_of_the_limit_at_periapsis_counts(shift, limited, light):
    """The limit goes to infinity where the heat of the gas starts to pay for the lift.

    With little light and interior heat the gas crosses L1 almost only next to this distance,
    which is ``shift`` inside or outside periapsis. The rate at 12 nodes on the
    arc is wrong by up to 60 percent. Without the limit the reported limit has the same peak.
    More ``light`` [W m^-2] widens the peak of this limit, not the one of the interior alone.
    """
    state = 0.55, 3.0, 1.4, 'H2O', 1e8, 3000.0, 1100.0, 0.5
    inp = _planet(*state, 0.009, light, 0.001)
    noz = _dispatched(inp)[0].diagnostics['nozzle']

    def budget(d):
        return dispatcher._power_budget(inp, noz['r_launch'], noz['T_K'], noz['v_th'], d)

    d = bisect(lambda d: budget(d)['need_J_kg'], 0.5 * inp.a * (1.0 - inp.e), inp.a, rtol=1e-15)
    inp = dataclasses.replace(inp, a=d / (1.0 - inp.e) * (1.0 + shift))
    res, circular = _dispatched(inp)
    mean, interior = (
        _mean_in_time(rate, inp.a, inp.e, parts=1600, grading=5.0)
        for rate in (circular, lambda d: min(circular(d), budget(d)['rate_interior_kg_s']))
    )
    if not limited:
        settings = dataclasses.replace(inp.settings, power_limit=False)
        res = dispatch(dataclasses.replace(inp, settings=settings))
        assert res.diagnostics['nozzle']['rate_kg_s'] > 10.0 * mean
    assert res.rate_branch == 'roche_overflow'
    reported = res.diagnostics['power']['nozzle']
    assert reported['rate_limit_kg_s'] == pytest.approx(mean, rel=2e-3)
    assert reported['rate_interior_kg_s'] == pytest.approx(interior, rel=2e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('limited', [True, False], ids=['limited', 'free'])
@pytest.mark.parametrize(
    'state',
    [
        (0.11, 3.0, 1.4, 'H2O', 1e8, 1191.612499, 1100.0, 0.5, 0.00368440945, 1.0, 0.0),
        (0.48, 3.0, 1.4, 'H2O', 1e8, 1191.666125, 1100.0, 0.5, 0.00281185336, 0.01, 0.0),
    ],
    ids=['no other switch', 'open near periapsis'],
)
def test_a_hill_radius_below_the_surface_bends_the_limit(state, limited):
    """Gas that starts beyond the Hill radius needs no lift, so the limit bends at this distance.

    The heat of the gas pays for almost all of the speed at L1, so the bend is strong. The Hill
    radius equals the surface radius at 1 distance on each of these orbits. A mean without a
    split there is wrong by 2 to 3 percent.
    """
    inp = _planet(*state)
    hill = (
        np.array([1.0 - inp.e, 1.0 + inp.e]) * inp.a * (inp.M_p / (3.0 * inp.M_star)) ** (1 / 3)
    )
    assert hill[0] < inp.R_p < hill[1]
    res, circular = _dispatched(inp)
    mean = _mean_in_time(circular, inp.a, inp.e)
    if not limited:
        settings = dataclasses.replace(inp.settings, power_limit=False)
        res = dispatch(dataclasses.replace(inp, settings=settings))
    assert res.rate_branch == 'roche_overflow'
    limit = res.diagnostics['power']['nozzle']['rate_limit_kg_s']
    assert limit == pytest.approx(mean, rel=3e-3)


@pytest.mark.physics_invariant
def test_the_rate_of_a_closed_transfer_has_its_mean():
    """The closed form is averaged over the whole orbit, also where the gas at L1 is no fluid.

    It falls by many decades from periapsis to apoapsis here. 33 equal steps are wrong by 7 percent.
    """
    inp = _planet(0.76, 4.47, 1.57, 'H2O', 1e7, 995.0, 549.0, 1.19, 0.0322, 278340.0, 100.0)
    with mock.patch.object(dispatcher.nz, 'nozzle_candidate', wraps=nozzle_candidate) as spy:
        noz = dispatch(inp).diagnostics['nozzle']
    (M_p, M_star, _, _), gas = spy.call_args_list[0]

    def full(d):
        return nozzle_candidate(M_p, M_star, d, 0.0, **gas)[0]

    assert noz['applicable'] is False and noz['rate_applicable_kg_s'] == 0.0
    mean = _mean_in_time(full, inp.a, inp.e)
    assert 0.0 < noz['rate_full_orbit_kg_s'] == pytest.approx(mean, rel=3e-3, abs=0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gap', [0.1, 1e-4, 1e-6, 1e-8, 1e-10])
def test_the_starlight_of_a_nearly_open_orbit_has_its_mean(gap):
    """The mean light is the given one at each eccentricity e = 1 - ``gap``, for a closed transfer.

    The gas takes up the light on the disc of the planet, because it has no heat for a lift. Almost
    all light falls close to periapsis, in a small part of the time.
    """
    e = 1.0 - gap
    inp = _planet(e, 3.0, 1.4, 'H2O', 1e8, 1000.0, 1000.0, 0.5, 0.02 / gap, 1.0, 0.0)
    budget = dispatch(inp).diagnostics['power']['nozzle']
    assert budget['power_needed_W'] == 0.0
    assert budget['power_available_W'] == pytest.approx(math.pi * inp.R_p**2, rel=1e-2)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state',
    [
        (0.7, 3.41, 1.4, 'H2', 1e8, 3596.0, 1267.0, 0.58, 0.0187, 5012329.0, 1000.0),
        (0.74, 0.96, 1.13, 'H2O', 1e8, 1601.0, 1622.0, 0.78, 0.0099, 4172799.0, 1000.0),
        (0.63, 2.9, 1.4, 'H2O', 1e8, 1747.0, 1876.0, 0.81, 0.0086, 1387304.0, 1000.0),
    ],
    ids=['whole orbit', 'open near periapsis', 'open on a third'],
)
def test_an_idle_limit_is_the_loss_at_which_it_starts_to_act(state):
    """The reported limit is the rate times the smallest limit over flow of the open arc.

    This value lies at an end of the arc. Reference: circular orbits at 4001 distances. The
    smallest value at the nodes inside the arc is over 4 percent too high.
    """
    inp = _planet(*state)
    with mock.patch.object(dispatcher.nz, 'nozzle_candidate', wraps=nozzle_candidate) as spy:
        res = dispatch(inp)
    (M_p, M_star, _, _), gas = spy.call_args_list[0]
    smallest = math.inf
    for E in np.linspace(0.0, math.pi, 4001):
        d = inp.a * (1.0 - inp.e * math.cos(E))
        (phase,) = nozzle_candidate(M_p, M_star, d, 0.0, **gas)[1]['phases']
        if phase.flow:
            smallest = min(smallest, gas['rate_limit'](d, phase.T, phase.v_th) / phase.flow)
    assert res.rate_branch == 'roche_overflow' and smallest > 1.0
    limit = res.diagnostics['power']['nozzle']['rate_limit_kg_s']
    assert limit == pytest.approx(res.mdot * smallest, rel=1e-2)


@pytest.mark.physics_invariant
def test_the_mean_does_not_jump_with_the_surface_temperature():
    """A tiny change of the surface temperature moves the edge of the arc, not the rate.

    The column warms above the launch level. Without light and interior heat the arc ends where
    the heat of the gas pays for the lift. A sum over 64 phases gains its first 2 phases between
    the 2 temperatures, so it goes from no loss to twice the mean.
    """
    rates = []
    state = (0.25, 3.0, 1.4, 'H2', 1e8, 3000.0, 1000.0, 0.5, 0.014, 0.0, 0.0)
    for T_surf in (6416.879143346612, 6416.879163346612):
        inp = dataclasses.replace(_planet(*state, T_end=1400.0), T_surf=T_surf)
        res, circular = _dispatched(inp)
        rates.append(res.diagnostics['nozzle']['rate_kg_s'])
        assert rates[-1] == pytest.approx(_mean_in_time(circular, inp.a, inp.e), rel=1e-2)
    assert rates[0] == pytest.approx(rates[1], rel=1e-3)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_mean_over_the_orbit_replaces_a_sum_over_phases():
    """The rate stays within 1 percent of the reference at 8 eccentricities up to 0.8.

    The 11 planets keep their mean light at each eccentricity. Reference: the integral over the
    rate on circular orbits, split where the transfer opens or closes. Discrimination: the sum
    over 64 phases with the same circular orbits is wrong by over 5 percent for 10 of them.
    """
    eccentricity = [0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8]
    errors, worst = [], []
    for e_0, *planet in PLANETS:
        midpoint_errors = []
        for e in eccentricity:
            inp = _planet(e, *planet)
            inp = dataclasses.replace(inp, a=inp.a * ((1.0 - e_0**2) / (1.0 - e**2)) ** 0.25)
            res, circular = _dispatched(inp)
            mean = _mean_in_time(circular, inp.a, e)
            if mean == 0.0:  # no gas crosses L1 on this orbit
                assert res.diagnostics['nozzle']['rate_kg_s'] == 0.0
                continue
            w = 1.0 - e * np.cos((np.arange(32) + 0.5) * math.pi / 32)
            total = np.average([circular(inp.a * x) for x in w], weights=w)
            errors.append(abs(res.diagnostics['nozzle']['rate_kg_s'] / mean - 1.0))
            midpoint_errors.append(abs(total / mean - 1.0))
        worst.append(max(midpoint_errors))
    assert sum(error > 0.05 for error in worst) == 10
    assert len(errors) > 30 and max(errors) < 0.01
