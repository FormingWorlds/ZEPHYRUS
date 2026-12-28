"""Property-based tests for ``src/zephyrus/energy.py``.

Companion to ``tests/test_energy.py`` with the Hypothesis sweeps, in a separate
module so the ``importorskip`` skips only them. The physical invariants swept here:

- Bounds: a dispatched rate is finite, not negative, at most the rate that the gas
  alone sets, and at most the rate that star and interior pay for.
- The starlight disc lies between the surface and its upper bound.
- The mean over an orbit: no phase loses more than the limit of the open phases allows, and
  the means over the parts of an orbit add up to the one over all of it. The gas needs at most
  the power there, and the ratio of the 2 powers is finite.
- Inputs: a heat capacity that is no positive finite number is refused.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import math
from fractions import Fraction
from unittest.mock import patch

import numpy as np
import pytest

from zephyrus import energy as en
from zephyrus.constants import G, amu, au2m, kb
from zephyrus.dispatcher import DispatchSettings, EscapeInputs, dispatch
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile, isothermal_profile

hyp = pytest.importorskip('hypothesis')
example, given = hyp.example, hyp.given
settings = hyp.settings
st = hyp.strategies

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

# W/m2, half of the draws down to the smallest float
FLUX = st.one_of(st.floats(-10.0, 8.0), st.floats(-323.0, 8.0)).map(lambda x: 10.0**x)
NOT_POSITIVE = st.one_of(st.floats(max_value=0.0), st.sampled_from([math.nan, math.inf]))


def _budget(mass, radius, hill, photo, F_bol, F_int, T_surf, T_out, cp, tidal):
    """Power budget of a hydrogen stream from a column with constant cp [J/kg/K]."""
    m = 2.016 * amu
    column = Profile(
        p=np.logspace(7, 3, 5),
        r=radius * np.linspace(1.0, 2.0, 5),
        T=np.linspace(T_surf, 0.5 * (T_surf + T_out), 5),
        vmr={},
        mmw=np.full(5, m),
        cp=np.full(5, cp),
    )
    return en.outflow_limit(
        M_p=mass,
        R_p=radius,
        r_hill=hill * radius,
        r_photo=photo * radius,
        F_bol=F_bol,
        F_int=F_int,
        profile=column,
        T_surf=T_surf,
        T_out=T_out,
        c_s=math.sqrt(kb * T_out / m),
        tidal=tidal,
    )


STATE = dict(
    mass=st.floats(1e23, 1e27),
    radius=st.floats(1e6, 1e8),
    hill=st.floats(0.5, 1e4),
    photo=st.floats(1.0, 1e4),
    F_bol=st.one_of(st.just(0.0), FLUX),
    F_int=st.one_of(st.just(0.0), FLUX),
    T_surf=st.floats(100.0, 8000.0),
    T_out=st.floats(30.0, 4000.0),
    cp=st.floats(1.0, 1e5),
    tidal=st.booleans(),
)


@pytest.mark.physics_invariant
@settings(max_examples=300, deadline=None, derandomize=True)
@given(**STATE)
def test_the_budget_is_bounded_and_closes(**state):
    """Disc, need, powers and both limits stay in bounds, down to zero light and zero heat.

    The limit is the exact quotient of power and need, rounded once, so also a rate
    below the smallest normal float has to match.
    """
    budget = _budget(**state)
    R_p = state['radius']
    hill = state['hill'] if state['tidal'] else math.inf
    top = max(R_p, R_p * min(hill, state['photo']))
    assert R_p <= budget['R_starlight'] <= top * (1.0 + 1e-12)
    limit, interior = budget['rate_limit_kg_s'], budget['rate_interior_kg_s']
    assert 0.0 <= interior <= limit
    areas = math.pi * budget['R_starlight'] ** 2, 4.0 * math.pi * R_p**2
    assert budget['L_star_W'] == pytest.approx(areas[0] * state['F_bol'], rel=1e-12, abs=0.0)
    assert budget['L_int_W'] == pytest.approx(areas[1] * state['F_int'], rel=1e-12, abs=0.0)
    if budget['need_J_kg'] > 0.0:
        power = budget['L_star_W'] + budget['L_int_W']
        assert limit == float(Fraction(power) / Fraction(budget['need_J_kg']))
    else:
        assert limit == interior == math.inf


PHASE = st.tuples(
    st.one_of(st.just(0.0), st.floats(0.01, 2.0)),  # time weight, 0 for a switch
    st.integers(-(10**7), 10**8),  # need [J/kg]
    st.floats(0.0, 1e20),  # power of the star [W]
    st.floats(0.0, 1e20),  # power of the interior [W]
    st.one_of(
        st.none(), st.just(0.0), st.floats(1e-200, 1e15)
    ),  # gas [kg/s], None where closed
)


@pytest.mark.physics_invariant
@settings(max_examples=500, deadline=None, derandomize=True)
@given(orbit=st.lists(PHASE, min_size=1, max_size=8), held=st.booleans())
def test_the_budget_of_an_orbit_bounds_its_rate_and_its_power(orbit, held):
    """The limit holds each rate that the power of its own phase pays for, also over an orbit.

    The powers are finite for every need, down to 0. Gas that is ``held`` at the limit
    of each phase needs at most the power of these phases. Gas that needs more than the power
    at each phase that loses gas has a ratio above 1, and a rate above the reported limit.
    Gas that leaves only at phases without time is no loss.
    """
    hyp.assume(any(phase[0] for phase in orbit))
    phases = []
    for w, need, L_star, L_int, gas in orbit:
        limit, interior = [math.inf if need <= 0 else x / need for x in (L_star + L_int, L_int)]
        budget = dict(need_J_kg=need, L_star_W=L_star, L_int_W=L_int)
        budget |= dict(rate_limit_kg_s=limit, rate_interior_kg_s=interior)
        phases.append((w, budget, min(gas, limit) if held and gas is not None else gas))
    mean = en.orbit_mean(phases)
    needed, available = mean['power_needed_W'], mean['power_available_W']
    limit = mean['rate_limit_kg_s']
    assert 0.0 <= needed < math.inf and 0.0 <= available < math.inf
    assert 0.0 <= mean['rate_interior_kg_s'] <= limit * (1.0 + 1e-12)
    losing = [phase for phase in phases if phase[2]]
    losing = losing if any(w for w, *_ in losing) else []
    counted = losing or phases
    assert (limit == math.inf) is all(b['need_J_kg'] <= 0 for _, b, _ in counted)
    rate = math.fsum(w * flow for w, _, flow in losing) / math.fsum(w for w, _, _ in phases)
    if held:
        assert rate <= limit * (1.0 + 1e-12) and needed <= available * (1.0 + 1e-12)
    excess = [flow * b['need_J_kg'] > b['L_star_W'] + b['L_int_W'] for _, b, flow in losing]
    if not held and excess and all(excess):
        assert needed > available * (1.0 - 1e-12) and rate > limit * (1.0 - 1e-12)


@pytest.mark.physics_invariant
@settings(max_examples=100, deadline=None, derandomize=True)
@given(
    e=st.floats(0.01, 0.95),
    cuts=st.sets(st.integers(1, 31), min_size=1, max_size=6),
    flow=st.floats(1e-3, 1e3),
    margin=st.floats(-2.0, 1.0),
)
@example(e=0.5, cuts={8, 20}, flow=10.0, margin=-1.1)
def test_the_parts_of_an_orbit_add_up_to_the_whole(e, cuts, flow, margin):
    """The orbit is cut into parts, and every second one goes into the first of 2 means.

    With the time of each part, (E - e sin E) / pi from Kepler, both means give the one over the
    whole orbit. The need falls towards periapsis and passes 0 on the orbit for
    some margins, as in the example, where gas at periapsis has no limit and leaves with its
    flow. A plain sum over 4096 phases gives the same rate for the whole orbit.
    """

    def budget_at(x):
        need = 2.0 + margin - (1.0 - e) / x  # 1 + margin at periapsis
        rates = [math.inf if need <= 0.0 else L / need for L in (0.5 + x**-2, 0.5)]
        parts = dict(need_J_kg=need, lift_J_kg=need + 1.0, heat_J_kg=1.0)
        parts |= dict(L_star_W=x**-2, L_int_W=0.5)
        return parts | dict(zip(('rate_limit_kg_s', 'rate_interior_kg_s'), rates, strict=True))

    edges = [0.0, *(cut * math.pi / 32 for cut in sorted(cuts)), math.pi]
    arcs = list(zip(edges, edges[1:]))
    whole, total = en.orbit_budget(budget_at, flow, e), dict.fromkeys(budget_at(1.0), 0.0)
    for part in (arcs[::2], arcs[1::2]):
        time = sum(b - a - e * (math.sin(b) - math.sin(a)) for a, b in part) / math.pi
        ranges = [tuple(1.0 - e * math.cos(E) for E in ends) for ends in part]
        mean = en.orbit_budget(budget_at, flow, e, arcs=ranges)
        for key in total:
            rate = key.startswith('rate')
            total[key] += time * (min(flow, mean[key]) if rate else mean[key])
    x = 1.0 - e * np.cos((np.arange(4096) + 0.5) * math.pi / 4096)
    limit = (0.5 + x**-2) / np.maximum(2.0 + margin - (1.0 - e) / x, 1e-300)
    plain = np.average(np.minimum(flow, limit), weights=x)
    assert min(flow, whole['rate_limit_kg_s']) == pytest.approx(plain, rel=1e-4)
    for key in total:
        expected = min(flow, whole[key]) if key.startswith('rate') else whole[key]
        assert total[key] == pytest.approx(expected, rel=1e-6)
    assert 0.0 < total['rate_interior_kg_s'] <= total['rate_limit_kg_s'] * (1.0 + 1e-12)


def _planet(mass, radius, T_eq, gas, F_xuv, F_bol, F_int, a, e, **settings_):
    """Dispatcher inputs of a planet with an isothermal column of one gas mixture."""
    M_p, R_p = mass * Me, radius * Re
    return EscapeInputs(
        M_p=M_p,
        R_p=R_p,
        M_star=Ms,
        a=a * au2m,
        e=e,
        T_eq=T_eq,
        F_xuv=F_xuv,
        F_bol=F_bol,
        F_int=F_int,
        kappa_photo=0.01,
        T_surf=1500.0,
        profile=isothermal_profile(M_p, R_p, T_eq, gas, 1e7, 1e-3, n_levels=80),
        settings=DispatchSettings(**settings_),
    )


GASES = [{'H2': 0.9, 'He': 0.1}, {'H2O': 1.0}, {'CO2': 0.9, 'N2': 0.1}, {'He': 1.0}]


@pytest.mark.physics_invariant
@settings(max_examples=120, deadline=None, derandomize=True)
@given(
    mass=st.floats(0.3, 5.0),
    radius=st.floats(1.0, 4.0),
    T_eq=st.floats(600.0, 2500.0),
    gas=st.sampled_from([*GASES, GASES[0], GASES[0]]),
    F_xuv=st.floats(-10.0, 8.0).map(lambda x: 10.0**x),
    F_bol=st.one_of(st.just(0.0), FLUX),
    F_int=st.one_of(st.just(0.0), FLUX),
    a=st.floats(0.004, 0.1),
    e=st.sampled_from([0.0, 0.0, 0.2, 0.6, 0.95]),
    tidal=st.booleans(),
)
def test_a_dispatched_rate_never_exceeds_gas_flow_or_power(**planet):
    """The limit only lowers a rate, also for gases without hydrogen.

    With the limit off the same planet loses at least as much. A rate of boil-off or
    of the nozzle needs no more power than its budget holds, also without the final
    check of the dispatcher. The switch changes no other candidate rate.
    """
    G_M = G * planet['mass'] * Me
    m = {'H2': 2.2, 'H2O': 18.0, 'CO2': 42.0, 'He': 4.0}[next(iter(planet['gas']))] * amu
    hyp.assume(G_M * m / (kb * planet['T_eq'] * planet['radius'] * Re) > 6.0)
    with patch.object(en, 'check_rate'):
        on = dispatch(_planet(**planet))
    off = dispatch(_planet(**planet, power_limit=False))
    assert math.isfinite(on.mdot) and 0.0 <= on.mdot <= off.mdot * (1.0 + 1e-12)
    assert sum(on.per_species.values()) == pytest.approx(on.mdot, rel=1e-9, abs=1e-300)
    assert on.diagnostics['hydrodynamic'] == off.diagnostics['hydrodynamic']
    held = {'boiloff': 'boiloff', 'roche_overflow': 'nozzle'}.get(on.rate_branch)
    if held:
        budget = on.diagnostics['power'][held]
        assert on.mdot <= budget['rate_limit_kg_s'] * (1.0 + 1e-9)
        assert budget['rate_interior_kg_s'] <= budget['rate_limit_kg_s'] * (1.0 + 1e-12)
    assert 'power_limited' not in off.flags


@pytest.mark.physics_invariant
@settings(max_examples=500, deadline=None, derandomize=True)
@given(
    mass=st.floats(0.3, 10.0),
    radius=st.floats(1.0, 4.0),
    T_eq=st.floats(300.0, 2500.0),
    T_surf=st.floats(300.0, 6000.0),
    F_bol=st.floats(0.0, 8.0).map(lambda x: 10.0**x),
    F_int=st.floats(-3.0, 6.0).map(lambda x: 10.0**x),
    a=st.floats(0.004, 0.1),
    e=st.one_of(st.just(0.0), st.floats(0.0, 0.99)),
    limit=st.booleans(),
)
def test_the_power_ratio_of_a_random_orbit_is_finite(T_surf, e, limit, **planet):
    """Power needed over power available is a finite number for both rates.

    On a circular orbit it is the rate over its limit. With the limit on it is at most 1.
    """
    well = G * planet['mass'] * Me / (planet['radius'] * Re)
    hyp.assume(well * 2.2 * amu / (kb * planet['T_eq']) > 6.0)
    inp = _planet(**planet, gas=GASES[0], F_xuv=1.0, e=e, power_limit=limit)
    inp.T_surf = T_surf
    diag = dispatch(inp).diagnostics
    rates = dict(boiloff=diag['bolometric']['rate_kg_s'], nozzle=diag['nozzle']['rate_kg_s'])
    for name, rate in rates.items():
        budget = diag['power'][name]
        ratio = budget['power_needed_W'] / budget['power_available_W']
        assert 0.0 <= ratio < math.inf
        assert ratio <= 1.0 + 1e-9 or not limit
        if e == 0.0:
            assert ratio == pytest.approx(
                rate / budget['rate_limit_kg_s'], rel=1e-12, abs=1e-300
            )


@settings(max_examples=60, deadline=None, derandomize=True)
@given(bad=NOT_POSITIVE, level=st.integers(0, 4))
def test_a_heat_capacity_that_is_no_positive_number_is_refused(bad, level):
    """One bad level is enough, and a column of another length is refused too."""
    column = dict(
        p=np.logspace(7, 3, 5),
        r=Re * np.linspace(1.0, 2.0, 5),
        T=np.full(5, 1000.0),
        vmr={'H2': np.ones(5)},
        mmw=np.full(5, 2.016 * amu),
    )
    cp = np.full(5, 1.4e4)
    Profile(**column, cp=cp).validate()
    cp[level] = bad
    with pytest.raises(ValueError, match='cp must be positive and finite'):
        Profile(**column, cp=cp).validate()
    with pytest.raises(ValueError, match='cp must share the level count'):
        Profile(**column, cp=np.full(level + 6, 1.4e4)).validate()
