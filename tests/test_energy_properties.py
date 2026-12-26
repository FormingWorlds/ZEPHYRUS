"""Property-based tests for ``src/zephyrus/energy.py``.

Companion to ``tests/test_energy.py`` with the Hypothesis sweeps, in a separate
module so the ``importorskip`` skips only them. The physical invariants swept here:

- Bounds: a dispatched rate is finite, not negative, at most the rate that the gas
  alone sets, and at most the rate that star and interior pay for.
- The heat of the gas has the sign of its cooling, for every column.
- The starlight disc lies between the surface and its upper bound.
- The mean over an orbit: gas held at the limit of each phase needs at most the power there,
  and the ratio of the 2 powers is finite.
- The limit never rises with the distance to the star, so 2 sums bracket the mean over an orbit.
- Without the tide of the star the orbit does not change the loss of a limited planet.
- Monotonicity: more light, more interior heat or a hotter surface never lowers
  the limit.
- Inputs: a heat capacity or surface temperature that is no positive finite number
  is refused.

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
given = hyp.given
settings = hyp.settings
st = hyp.strategies

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

# W/m2, half of the draws down to the smallest float
FLUX = st.one_of(st.floats(-10.0, 8.0), st.floats(-323.0, 8.0)).map(lambda x: 10.0**x)
NOT_POSITIVE = st.one_of(st.floats(max_value=0.0), st.sampled_from([math.nan, math.inf]))


def _budget(mass, radius, hill, photo, F_bol, F_int, T_surf, T_out, cp, tidal):
    """Energy budget of a hydrogen stream from a column with constant cp [J/kg/K]."""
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


@pytest.mark.physics_invariant
@settings(max_examples=150, deadline=None, derandomize=True)
@given(more=st.sampled_from(['F_bol', 'F_int', 'T_surf']), factor=st.floats(1.0, 10.0), **STATE)
def test_more_power_never_lowers_the_limit(more, factor, **state):
    """More light, more interior heat, or a hotter surface let at least as much gas go."""
    before = _budget(**state)['rate_limit_kg_s']
    after = _budget(**state | {more: factor * state[more]})['rate_limit_kg_s']
    assert after >= before * (1.0 - 1e-9)
    assert not math.isnan(after)


@pytest.mark.physics_invariant
@settings(max_examples=150, deadline=None, derandomize=True)
@given(other=st.floats(0.5, 1e4), **STATE)
def test_without_the_tide_the_hill_radius_changes_nothing(other, **state):
    """The budget is the same number for each Hill radius, and the lift ends at infinity.

    With the tide the star helps, so the lift is never larger than this one.
    """
    state['tidal'] = False
    bare = _budget(**state)
    assert bare == _budget(**state | dict(hill=other))
    well = G * state['mass'] / state['radius']
    assert bare['lift_J_kg'] == pytest.approx(well, rel=1e-12)
    assert _budget(**state | dict(tidal=True))['lift_J_kg'] <= well * (1.0 + 1e-12)


@pytest.mark.physics_invariant
@settings(max_examples=200, deadline=None, derandomize=True)
@given(farther=st.floats(1.0, 100.0), **STATE)
def test_a_planet_farther_from_its_star_never_has_a_higher_limit(farther, **state):
    """The light falls with the square of the distance, and the Hill radius rises with it.

    So the limit of a gas flow falls from periapsis to apoapsis, and it lowers the flow on 1
    part of the orbit only. The split of the mean over the orbit needs this.
    """
    near = _budget(**state)
    moved = dict(hill=farther * state['hill'], F_bol=state['F_bol'] / farther**2)
    far = _budget(**state | moved)
    assert far['rate_limit_kg_s'] <= near['rate_limit_kg_s'] * (1.0 + 1e-9)
    assert far['rate_interior_kg_s'] <= near['rate_interior_kg_s'] * (1.0 + 1e-9)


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


LEVEL = st.tuples(st.integers(100, 8000), st.integers(100, 30000))  # T [K] and cp [J/kg/K]


@pytest.mark.physics_invariant
@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    levels=st.lists(LEVEL, min_size=3, max_size=8),
    T_surf=st.integers(100, 8000),
    T_out=st.integers(100, 8000),
    dtype=st.sampled_from([np.int16, np.uint16, np.float32, np.float64]),
)
def test_the_heat_has_the_sign_of_the_cooling(levels, T_surf, T_out, dtype):
    """Each temperature between surface and outflow counts once, also past inversions.

    So the heat lies between the smallest and the largest cp times the cooling. It goes
    to 0 with the cooling, and a colder outflow never gives less heat.
    """
    T, cp = np.array(levels, dtype=dtype).T
    n = len(T)
    column = Profile(
        p=np.logspace(7, 3, n), r=Re * np.linspace(1, 2, n), T=T, vmr={}, mmw=np.ones(n), cp=cp
    )
    heat = en.gas_heat(column, T_surf, T_out)
    ends = sorted([(T_surf - T_out) * float(cp.min()), (T_surf - T_out) * float(cp.max())])
    assert ends[0] - 1e-6 <= heat <= ends[1] + 1e-6
    colder = en.gas_heat(column, T_surf, 0.9 * T_out)
    assert colder >= heat - 1e-6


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
    F_xuv=FLUX,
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
    off = dispatch(_planet(**planet, bolometric_limit=False))
    assert math.isfinite(on.mdot) and 0.0 <= on.mdot <= off.mdot * (1.0 + 1e-12)
    assert sum(on.per_species.values()) == pytest.approx(on.mdot, rel=1e-9, abs=1e-300)
    assert on.diagnostics['hydrodynamic'] == off.diagnostics['hydrodynamic']
    held = {'boiloff': 'boiloff', 'roche_overflow': 'nozzle'}.get(on.rate_branch)
    if held:
        assert on.mdot <= on.diagnostics['energy'][held]['rate_limit_kg_s'] * (1.0 + 1e-9)
    assert 'energy_limited' not in off.flags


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
    inp = _planet(**planet, gas=GASES[0], F_xuv=1.0, e=e, bolometric_limit=limit)
    inp.T_surf = T_surf
    diag = dispatch(inp).diagnostics
    rates = dict(boiloff=diag['bolometric']['rate_kg_s'], nozzle=diag['nozzle']['rate_kg_s'])
    for name, rate in rates.items():
        budget = diag['energy'][name]
        ratio = budget['power_needed_W'] / budget['power_available_W']
        assert 0.0 <= ratio < math.inf
        assert ratio <= 1.0 + 1e-9 or not limit
        if e == 0.0:
            assert ratio == pytest.approx(
                rate / budget['rate_limit_kg_s'], rel=1e-12, abs=1e-300
            )


@pytest.mark.physics_invariant
@settings(max_examples=80, deadline=None, derandomize=True)
@given(
    F_bol=FLUX,
    F_int=st.one_of(st.just(0.0), FLUX),
    T_surf=st.floats(300.0, 6000.0),
    a=st.floats(-2.5, 0.0).map(lambda x: 10.0**x),
    e=st.one_of(st.floats(0.0, 0.8), st.floats(0.8, 0.9999)),
)
def test_without_the_tide_the_orbit_changes_no_boiloff_limit(F_bol, F_int, T_surf, a, e):
    """At equal mean light a limited planet loses as much as on a circular orbit at 1 au.

    The need is the same at each phase, so the mean of the limits is the limit of the mean
    light. Where strong light at periapsis lets the gas flow alone set the rate, the loss is
    at most the smaller of the 2, since a phase of strong light pays for no other phase.
    """
    drawn, circle = (
        _planet(1.0, 1.5, 900.0, GASES[0], 1.0, F_bol, F_int, *orbit, tidal=False)
        for orbit in ((a, e), (1.0, 0.0))
    )
    drawn.T_surf = circle.T_surf = T_surf
    got, ref = dispatch(drawn).diagnostics, dispatch(circle).diagnostics
    budget, wind = ref['energy']['boiloff'], ref['bolometric']
    rate, same = got['bolometric']['rate_kg_s'], wind['rate_kg_s']
    light = budget['L_star_W'] * math.sqrt(1.0 - e**2) / (1.0 - e) ** 2
    need = budget['need_J_kg'] * min(wind['mdot_parker'], wind['mdot_bondi'])
    if need > light + budget['L_int_W']:
        assert rate == pytest.approx(same, rel=1e-6, abs=1e-300)
        assert got['energy']['boiloff']['rate_limit_kg_s'] == rate
    assert rate <= same * (1.0 + 1e-6)


@pytest.mark.physics_invariant
@settings(max_examples=60, deadline=None, derandomize=True)
@given(
    F_bol=st.floats(-3.0, 8.0).map(lambda x: 10.0**x),
    F_int=st.floats(-6.0, 6.0).map(lambda x: 10.0**x),
    T_surf=st.floats(900.0, 6000.0),
    a=st.floats(0.01, 0.1),
    e=st.floats(0.01, 0.99),
    tidal=st.booleans(),
)
def test_the_loss_over_an_orbit_lies_between_2_sums(F_bol, F_int, T_surf, a, e, tidal):
    """The limit falls with the distance, so circular orbits at 24 separations bracket the mean.

    Each part of the orbit loses at most what it would lose at its end near periapsis, and at
    least what it would lose at the other end. The same holds for the interior alone. The
    limits come from circular orbits, which take no mean.
    """
    planet = _planet(1.0, 1.5, 900.0, GASES[0], 1.0, F_bol, F_int, a, e, tidal=tidal)
    hyp.assume(a * au2m * (1.0 - e) * (planet.M_p / 3.0 / Ms) ** (1.0 / 3.0) > planet.R_p)
    planet.T_surf = T_surf
    got = dispatch(planet).diagnostics
    flow = min(got['bolometric']['mdot_parker'], got['bolometric']['mdot_bondi'])
    E = np.linspace(0.0, math.pi, 24)
    time = np.diff(E - e * np.sin(E)) / math.pi
    circles = []
    for x in 1.0 - e * np.cos(E):
        light = F_bol * math.sqrt(1.0 - e**2) / x**2
        circle = _planet(1.0, 1.5, 900.0, GASES[0], 1.0, light, F_int, a * x, 0.0, tidal=tidal)
        circle.T_surf = T_surf
        circles.append(dispatch(circle).diagnostics['energy']['boiloff'])
    for key in ('rate_limit_kg_s', 'rate_interior_kg_s'):
        held = np.array([min(flow, budget[key]) for budget in circles])
        mean = min(flow, got['energy']['boiloff'][key])
        assert np.sum(time * held[1:]) * (1.0 - 1e-6) <= mean
        assert mean <= np.sum(time * held[:-1]) * (1.0 + 1e-6)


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


@settings(max_examples=40, deadline=None, derandomize=True)
@given(bad=NOT_POSITIVE)
def test_a_surface_temperature_that_is_no_positive_number_is_refused(bad):
    """A NaN would compare false and switch the limit off, so the state is refused."""
    planet = _planet(5.0, 1.5, 800.0, GASES[0], 1.0, 1e5, 1e3, 0.05, 0.0)
    planet.validate()
    planet.T_surf = bad
    with pytest.raises(ValueError, match='T_surf must be positive and finite'):
        dispatch(planet)
