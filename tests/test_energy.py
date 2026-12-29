"""Tests for ``src/zephyrus/energy.py`` and its use in the dispatcher.

Invariants checked here:

- Energy: the gas that boil-off or the L1 nozzle removes needs no more power
  than the starlight on the reached disc and the interior give.
- The reference value is built in this file from the energy balance alone, with the
  reach of the gas from the roots of its cubic, so it shares no line with the
  source.
- Tang et al. (2024): the starlight limit follows the loss rate of their
  bolometric-limited run.
- Bounds: the disc of the starlight lies between the surface, the photosphere and
  the Hill radius; the limit never raises a rate and never changes other branches.
- An eccentric orbit: boil-off and the L1 nozzle keep to the power of each orbital phase,
  the larger gas flow of each phase leaves, and the reported limit covers the phases on
  which gas leaves.
- Without the tide of the star the limit depends on the light and not on the distance.
- With ``power_limit`` off, both rates are the ones that the gas alone sets.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import csv
import dataclasses
import math
from itertools import pairwise
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann
from scipy.optimize import bisect

from zephyrus import dispatcher
from zephyrus import energy as en
from zephyrus.constants import G, amu, au2m, ergpersecondtowatt, kb
from zephyrus.dispatcher import DispatchSettings, EscapeInputs, dispatch, larger_flows
from zephyrus.hydrodynamic import k_tide
from zephyrus.nozzle import Phase, nozzle_candidate
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile, isothermal_profile

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

MU_H2 = 2.016 * amu  # kg
OFF = DispatchSettings(power_limit=False)
# A heavy planet close to its star, whose gas crosses L1; it is too heavy to boil off.
LOBE = dict(M_p=3.0 * Me, R_p=1.4 * Re, a=0.008 * au2m)
# Rate branch and state of the 2 outflows with a limit.
OUTFLOWS = [('boiloff', {}), ('roche_overflow', LOBE)]
HELD = {'boiloff': 'boiloff', 'roche_overflow': 'nozzle'}  # rate branch -> its power budget


def _column(M_p, R_p, T_surf, T_top, T_end=None):
    """Hydrogen column: dry adiabat from the surface to ``T_top``, isothermal above.

    With ``T_end`` [K] the temperature goes from ``T_top`` at 20 mbar to ``T_end`` at 1 Pa,
    linear in the logarithm of the pressure. The column stops where the hydrostatic radius
    would pass 200 surface radii.
    """
    lnp = np.linspace(math.log(1e8), 0.0, 160)
    T = np.maximum(T_surf * np.exp((lnp - lnp[0]) / 3.5), T_top)
    if T_end is not None:
        T += (T_end - T_top) * np.maximum(1.0 - lnp / math.log(2000.0), 0.0)
    step = kb * 0.5 * (T[1:] + T[:-1]) / (G * M_p * MU_H2) * np.diff(lnp)
    inverse = 1.0 / R_p + np.concatenate(([0.0], np.cumsum(step)))
    m = int(np.sum(inverse > 0.005 / R_p))
    return Profile(
        p=np.exp(lnp[:m]),
        r=1.0 / inverse[:m],
        T=T[:m],
        vmr={'H2': np.ones(m)},
        mmw=np.full(m, MU_H2),
    )


def _state(M_p=0.8 * Me, R_p=Re, T_eq=700.0, T_base=3000.0, **kw):
    """A hydrogen planet whose lowest level is at ``T_base`` [K]; the defaults boil off."""
    defaults = dict(
        M_p=M_p,
        R_p=R_p,
        M_star=0.5 * Ms,
        a=0.05 * au2m,
        e=0.0,
        T_eq=T_eq,
        F_xuv=1.0,
        F_bol=5e4,
        F_int=1e3,
        kappa_photo=0.01,
        profile=_column(M_p, R_p, T_base, T_eq),
    )
    return EscapeInputs(**(defaults | kw))


def _balance(inp, T_out, heat=None, disc=None, F_bol=None, r_photo=math.inf):
    """Limit on the rate [kg/s] and need [J/kg] from the energy balance, built from scratch.

    One kg rests at the surface and leaves the Hill radius at the sound speed.
    Its heat pays the lift to the radius y R_p, at most the Hill radius, with y the root of
    ``h y^3 / 2 + (H R_p / G M - 1 - h / 2) y + 1`` with ``h = (R_p / r_H)^3``.
    ``heat`` [J/kg], ``disc`` [m] and ``F_bol`` [W/m2] replace the right values, and
    ``r_photo`` [m] is an upper bound of the disc. Without a tide r_H is infinite.
    """
    r_hill = inp.a * (1.0 - inp.e) * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
    r_hill = max(r_hill, inp.R_p)  # a planet that fills its Hill sphere lifts nothing
    r_hill = r_hill if inp.settings.tidal else math.inf
    well, x = G * inp.M_p / inp.R_p, inp.R_p / r_hill
    if heat is None:
        heat = 3.5 * kb / MU_H2 * (inp.profile.T[0] - T_out)
    need = well * (1.0 - 1.5 * x + 0.5 * x**3) + 0.5 * kb * T_out / MU_H2 - heat
    if disc is None:
        roots = np.roots([0.5 * x**3, 0.0, heat / well - 1.0 - 0.5 * x**3, 1.0])
        real = [z.real for z in roots if abs(z.imag) < 1e-9 and z.real > 1.0 - 1e-6]
        reach = min(real, default=math.inf)  # no root: the heat pays past the Hill radius
        disc = min(reach * inp.R_p, r_hill, r_photo)
    F_bol = inp.F_bol if F_bol is None else F_bol
    power = math.pi * disc**2 * F_bol + 4.0 * math.pi * inp.R_p**2 * inp.F_int
    return power / need, need


# Entries of a made-up budget: 1 J/kg of need, all of it lift, and 1 W of starlight.
UNIT_NEED = dict(need_J_kg=1.0, lift_J_kg=1.0, heat_J_kg=0.0, L_star_W=1.0, L_int_W=0.0)


def _without_flow(budget):
    """The entries of an energy budget that do not depend on the rate that the gas leaves with."""
    return {key: value for key, value in budget.items() if key != 'power_needed_W'}


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'M_p, R_p, a, warmth, branch',
    [(3.0, 1.5, 0.03, 1.3, 'roche_overflow'), (2.952, 2.537, 0.01347, 0.6424, 'boiloff')],
    ids=['more gas through L1', 'more gas by boil-off'],
)
def test_the_outflow_with_more_gas_wins_whatever_it_costs(M_p, R_p, a, warmth, branch):
    """The gas picks between boil-off and the L1 transfer, and the limit then lowers the winner.

    2 hydrogen and helium planets of a Sun-like star, isothermal at ``warmth`` times T_eq. The gas
    at L1 is hotter than the boil-off wind on the first one and colder on the second one, and hotter
    gas has less heat to give, so it needs more power. With its own limit the loser would lose gas
    over 1.2 times faster than the winner, and the choice would follow the temperature.
    """
    gas = {'H2': 0.86, 'He': 0.14}
    F_bol = 1361.0 / a**2
    T_eq = (F_bol / 4.0 / Stefan_Boltzmann) ** 0.25
    column = isothermal_profile(M_p * Me, R_p * Re, warmth * T_eq, gas, 1e8, 1e-3)
    state = dict(M_star=Ms, a=a * au2m, F_bol=F_bol, F_int=1.0, profile=column)
    inp = _state(M_p * Me, R_p * Re, T_eq, **state)
    res, off = dispatch(inp), dispatch(dataclasses.replace(inp, settings=OFF))
    assert res.rate_branch == off.rate_branch == branch
    assert res.flags['power_limited'] is True and res.mdot < off.mdot
    limits = {
        name: res.diagnostics['power'][held]['rate_limit_kg_s'] for name, held in HELD.items()
    }
    assert res.mdot == pytest.approx(limits.pop(branch), rel=1e-12)
    (loser,) = limits.values()
    assert loser > 1.2 * res.mdot


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_rate_is_the_smaller_of_gas_flow_and_energy_balance():
    """Both branches follow the closed form over 8 decades of starlight.

    Physical scenario: a hydrogen planet that boils off and one that overflows
    its Roche lobe, both with cp = 7/2 k/m at every level. Only the bolometric flux
    changes: at low flux the interior pays, at medium flux the star, and at high
    flux the gas alone sets the rate. Reference: the energy balance of a steady stream
    with the potential of Erkaev et al. (2007, Eqs. 14 and 17), to 1e-6.
    Discrimination, where the star pays: a disc of the Hill radius or of the
    surface, a quarter of the flux, a gas that keeps its heat, and a gas that leaves at
    rest all miss by over 5 percent.
    """
    flux = np.logspace(0.0, 8.0, 17)
    for branch, state in OUTFLOWS:
        laws = []
        for F_bol in flux:
            inp = _state(F_bol=F_bol, **state)
            res, off = dispatch(inp), dispatch(_state(F_bol=F_bol, settings=OFF, **state))
            assert res.rate_branch == off.rate_branch == branch
            wind, noz = res.diagnostics['bolometric'], res.diagnostics['nozzle']
            T_out = noz['T_K'] if branch == 'roche_overflow' else wind['T_wind']
            law, _ = _balance(inp, T_out)
            free = off.mdot
            assert res.mdot == pytest.approx(min(law, free), rel=1e-6)
            assert res.flags.get('power_limited', False) == (law < free)
            laws.append(law)
        # The scan meets all 3 cases: interior alone, star, no limit.
        assert laws[0] == pytest.approx(_balance(inp, T_out, F_bol=0.0)[0], rel=1e-2)
        assert laws[-1] > 10.0 * free
        # Where the star gives 10 times the interior, each wrong rule misses.
        inp = _state(F_bol=flux[np.searchsorted(laws, 11.0 * laws[0])], **state)
        right = _balance(inp, T_out)[0]
        assert right < free
        r_hill = inp.a * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
        for wrong in (
            {'disc': r_hill},
            {'disc': inp.R_p},
            {'heat': 0.0},
            {'F_bol': inp.F_bol / 4},
        ):
            assert abs(_balance(inp, T_out, **wrong)[0] / right - 1.0) > 0.05, wrong
        need = _balance(inp, T_out)[1]
        assert need / (need - 0.5 * kb * T_out / MU_H2) > 1.05  # a gas that leaves at rest


def _tang_figures():
    """Curves of Figs. 5 and 7 of Tang et al. (2024), the mean of the 2 reads, by name."""
    path = Path(__file__).parent / 'validation' / 'data' / 'tang2024_fig5_fig7.csv'
    with open(path) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith('#')))
    curves = {}
    for row in rows:
        read = [10.0 ** float(row[f'log10_read_{i}']) for i in (1, 2)]
        assert read[0] == pytest.approx(read[1], rel=0.05), row
        curves.setdefault(row['curve'], []).append(0.5 * sum(read))
    return {name: np.array(values) for name, values in curves.items()}


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_starlight_limit_follows_the_run_of_tang_2024():
    """The limit without interior heat gives the bolometric-limited rate of Tang et al.

    Physical scenario: a core of 3.6 Earth masses with a H/He envelope of 1.3 to 4.7
    percent, at 100 times the flux of the Earth (Tang et al. 2024, Figs. 5 and 7).
    The energy per kg of gas is the ratio of 2 curves of their run without a limit.
    It is G M / R at the top R of the convective part (the last form of their
    Eq. 19, p. 12), the radius of the disc. Reference: the mass-loss rate of their
    bolometric-limited run at the same gas fraction, within 5 percent. G M / R is the
    climb out of the whole well without a tide, so the code runs with ``tidal=False``.
    This form leaves out the speed, a term that lowers the code by 2 to 4 percent.
    Discrimination: the larger disc at an optical depth of 10 of their Fig. 5, the rate
    without a limit, and the tide of a star of 1 solar mass at 0.1 au all miss.
    """
    fig = _tang_figures()
    F_bol, R_p, mu, cp = 100.0 * 1361.0, 1.5 * Re, 2.35 * amu, 1.0e4
    T_out = (F_bol / 4.0 / Stefan_Boltzmann) ** 0.25
    free = fig['mdot_free'] * 1e-3
    need = fig['need_total'] * ergpersecondtowatt / free  # J/kg
    levels = np.linspace(1.0, 0.5, 5)
    order = np.argsort(fig['fraction_bol'])
    log_rate = np.interp(
        np.log(fig['fraction_free']),
        np.log(fig['fraction_bol'][order]),
        np.log(fig['mdot_bol'][order] * 1e-3),
    )
    tang, limits, speed, with_tide = np.exp(log_rate), [], [], []
    for f_gas, e in zip(fig['fraction_free'], need):
        M_p = 3.6 * Me / (1.0 - f_gas)
        heat = G * M_p / R_p - e
        T_surf = T_out + heat / cp
        column = Profile(
            p=1e8 * levels,
            r=R_p / levels,
            T=np.linspace(T_surf, T_out, 5),
            vmr={},
            mmw=np.full(5, mu),
            cp=np.full(5, cp),
        )
        args = dict(r_photo=1e12, F_bol=F_bol, F_int=0.0, profile=column)
        args |= dict(T_surf=T_surf, T_out=T_out, c_s=math.sqrt(kb * T_out / mu))
        budget = en.outflow_limit(M_p, R_p, r_hill=1e12, tidal=False, **args)
        assert budget['R_starlight'] == pytest.approx(G * M_p / e, rel=1e-9)
        limits.append(budget['rate_limit_kg_s'])
        speed.append(budget['kinetic_J_kg'] / e)
        r_hill = 0.1 * au2m * (M_p / (3.0 * Ms)) ** (1.0 / 3.0)
        near = en.outflow_limit(M_p, R_p, r_hill, **args)
        with_tide.append(near['rate_limit_kg_s'])
    np.testing.assert_allclose(limits, tang, rtol=0.05)
    assert 0.02 < min(speed) and max(speed) < 0.04
    assert np.all(with_tide / tang > 1.15) and np.all(with_tide / tang < 1.3)
    depth_10 = fig['L_bol'] * ergpersecondtowatt / need
    assert np.all(depth_10 / tang > 1.15) and np.all(free / tang > 1.5)


@pytest.mark.physics_invariant
def test_the_lift_ends_at_the_tidal_barrier_of_erkaev():
    """At the Hill radius the lift is G M / R_p times K of Erkaev et al. (2007, Eq. 17).

    Without a star it is the plain difference of 1 / r. For a surface just below
    the Hill radius, delta = 1e-6, it is 1.5 delta^2 G M / r_H, which a difference
    of 2 potentials loses to round-off.
    """
    well = G * Me / Re
    for xi in (1.5, 3.0, 30.0):
        assert en.lift(Me, Re, xi * Re, xi * Re) == pytest.approx(well * k_tide(xi), rel=1e-12)
    assert en.lift(Me, Re, 3.0 * Re, math.inf) == pytest.approx(well * 2.0 / 3.0, rel=1e-12)
    assert en.lift(Me, Re, Re, 3.0 * Re) == pytest.approx(0.0, abs=0.0)
    delta = 1e-6
    thin = en.lift(Me, (1.0 - delta) * Re, Re, Re)
    assert thin == pytest.approx(1.5 * delta**2 * well, rel=1e-5)


def _gas(T, cp=None):
    """Column of the levels T [K] with heat capacity cp [J/kg/K], for the heat of the gas."""
    n = len(T)
    p, r = np.logspace(7, 3, n), Re * np.linspace(1.0, 2.0, n)
    return Profile(p=p, r=r, T=np.array(T), vmr={}, mmw=np.full(n, MU_H2), cp=cp)


@pytest.mark.physics_invariant
def test_gas_heat_integrates_the_heat_capacity_along_the_column():
    """cp = a T integrates to a (T_surf^2 - T_out^2) / 2 on levels linear in T.

    Outside the column the cp of the nearest level holds. Without cp the gas is
    diatomic with the particle mass of the lowest level. A gas that warms on its
    way takes up heat.
    """
    T = np.linspace(3000.0, 1000.0, 41)
    column = _gas(T, 5.0 * T)
    heat = en.gas_heat(column, 3000.0, 1000.0)
    assert heat == pytest.approx(2.5 * (3000.0**2 - 1000.0**2), rel=1e-12)
    below = en.gas_heat(column, 3000.0, 600.0)
    assert below - heat == pytest.approx(5.0 * 1000.0 * 400.0, rel=1e-12)
    skin = en.gas_heat(column, 3100.0, 1000.0)
    assert skin - heat == pytest.approx(5.0 * 3000.0 * 100.0, rel=1e-12)
    warmed = en.gas_heat(column, 3000.0, 3010.0)
    assert warmed == pytest.approx(-5.0 * 3000.0 * 10.0, rel=1e-12)
    diatomic = _gas(T)
    diatomic.mmw = MU_H2 * np.linspace(1.0, 3.0, 41)
    heat = en.gas_heat(diatomic, 3000.0, 1000.0)
    assert heat == pytest.approx(3.5 * kb / MU_H2 * 2000.0, rel=1e-12)
    assert en.gas_heat(column, 900.0, 900.0) == pytest.approx(0.0, abs=0.0)


@pytest.mark.physics_invariant
def test_gas_heat_ends_where_the_gas_first_reaches_the_outflow():
    """Levels above the outflow add no heat, also past an inversion.

    With cp = 5 T the heat from 3000 K to 1510 K is 2.5 (3000^2 - 1510^2) J/kg on a
    column that goes on to 600 K, and also when its top turns warm again. Below an
    inversion the gas reaches 1500 K where cp is 1000 J/kg/K; ending at the last
    level pair around 1500 K gives 1.93 MJ/kg in place of 1.5. An outflow colder
    than every level goes on from the coldest one, not from the top.
    """
    exact = 2.5 * (3000.0**2 - 1510.0**2)
    falling = np.linspace(3000.0, 600.0, 25)
    for T in (falling, np.append(falling, [1300.0, 2500.0, 400.0])):
        assert en.gas_heat(_gas(T, 5.0 * T), 3000.0, 1510.0) == pytest.approx(exact, rel=1e-12)
    rising = _gas(falling[::-1], 5.0 * falling[::-1])
    warmed = en.gas_heat(rising, 600.0, 1510.0)
    assert warmed == pytest.approx(-2.5 * (1510.0**2 - 600.0**2), rel=1e-12)
    T, cp = np.array([3e3, 1.6e3, 1e3, 2e3, 9e2]), np.array([1e3, 1e3, 1e3, 1.2e3, 5e3])
    assert en.gas_heat(_gas(T, cp), 3000.0, 1500.0) == pytest.approx(1.5e6, rel=1e-12)
    assert en.gas_heat(_gas(T[:4], cp[:4]), 3e3, 800.0) == pytest.approx(2.2e6, rel=1e-12)


@pytest.mark.physics_invariant
def test_the_starlight_disc_stays_between_surface_and_bound():
    """The disc is the height that the heat pays for, inside [R_p, r_max].

    A gas that gives off no heat leaves the light on the surface disc, and enough
    heat fills the disc up to its bound. In between the lift to the disc equals
    the heat.
    """
    r_max, r_hill = 5.0 * Re, 8.0 * Re
    for heat in (-1e6, 0.0):
        assert en.starlight_radius(Me, Re, heat, r_max, r_hill) == Re
    assert en.starlight_radius(Me, Re, 1e6, 0.9 * Re, r_hill) == Re
    full = en.lift(Me, Re, r_max, r_hill)
    assert en.starlight_radius(Me, Re, 1.001 * full, r_max, r_hill) == r_max
    for share in (1e-6, 0.5, 0.999):
        disc = en.starlight_radius(Me, Re, share * full, r_max, r_hill)
        assert Re < disc < r_max
        assert en.lift(Me, Re, disc, r_hill) == pytest.approx(share * full, rel=1e-6)


@pytest.mark.physics_invariant
def test_the_photosphere_bounds_the_disc_in_the_dispatcher():
    """Heat that pays for a height above 20 mbar still leaves the disc at 20 mbar.

    The gas of this planet of 3 Earth masses, very close to its star, reaches the Hill
    radius with its own heat, while its 20 mbar level lies lower.
    """
    inp = _state(3.0 * Me, 1.5 * Re, a=0.0065 * au2m)
    res = dispatch(inp)
    budget = res.diagnostics['power']['nozzle']
    r_photo = res.diagnostics['nozzle']['r_launch']
    assert budget['R_starlight'] == pytest.approx(r_photo, rel=1e-12)
    T_out = res.diagnostics['nozzle']['T_K']
    limit, _ = _balance(inp, T_out, disc=r_photo)
    assert budget['rate_limit_kg_s'] == pytest.approx(limit, rel=1e-9)
    assert _balance(inp, T_out)[0] > 1.01 * limit


@pytest.mark.physics_invariant
def test_a_planet_that_fills_its_hill_sphere_lifts_nothing():
    """At R_p >= r_H only the speed is left to pay, and a gas with heat pays that itself."""
    c_s, T_out = 2.0e3, 1000.0
    for r_hill in (Re, 0.5 * Re):
        args = (Me, Re, r_hill, 3.0 * Re, 1e5, 50.0)
        cold = en.outflow_limit(*args, _gas([1000.0] * 3), T_out, T_out, c_s)
        power = math.pi * Re**2 * (1e5 + 4.0 * 50.0)
        assert cold['rate_limit_kg_s'] == pytest.approx(power / (0.5 * c_s**2), rel=1e-12)
        warm = en.outflow_limit(*args, _gas([3000.0, 1000.0, 900.0]), 3000.0, T_out, c_s)
        assert warm['need_J_kg'] < 0.0
        assert warm['rate_limit_kg_s'] == warm['rate_interior_kg_s'] == math.inf


@pytest.mark.physics_invariant
def test_without_the_tide_the_gas_climbs_out_of_the_whole_well():
    """``tidal=False`` lifts the gas to infinity, so the same power moves less of it."""
    inp = _state()
    bare = dispatch(_state(settings=DispatchSettings(tidal=False)))
    tidal, wind = dispatch(inp), bare.diagnostics['bolometric']
    budget = bare.diagnostics['power']['boiloff']
    assert budget['lift_J_kg'] == pytest.approx(G * inp.M_p / inp.R_p, rel=1e-12)
    heat = 3.5 * kb / MU_H2 * (3000.0 - wind['T_wind'])
    disc = 1.0 / (1.0 / inp.R_p - heat / (G * inp.M_p))
    assert budget['R_starlight'] == pytest.approx(disc, rel=1e-9)
    assert bare.mdot == pytest.approx(budget['rate_limit_kg_s'], rel=1e-12)
    assert bare.mdot < 0.97 * tidal.mdot


@pytest.mark.parametrize('branch, state', OUTFLOWS, ids=['boil-off', 'L1'])
def test_the_switch_turns_the_limit_off_and_keeps_the_budget(branch, state):
    """Off, the rate is the one that the gas sets, bit for bit; the budget is still reported.

    The power that the loss needs grows with the rate. At the limit it is all the power there is.
    """
    off, on = dispatch(_state(settings=OFF, **state)), dispatch(_state(**state))
    wind, noz = off.diagnostics['bolometric'], off.diagnostics['nozzle']
    gas = {
        'boiloff': min(wind['mdot_parker'], wind['mdot_bondi']),
        'roche_overflow': noz['rate_full_orbit_kg_s'],
    }[branch]
    assert off.rate_branch == branch and off.mdot == gas and off.mdot > 10.0 * on.mdot
    assert 'power_limited' not in off.flags and on.flags['power_limited'] is True
    for name in ('boiloff', 'nozzle'):
        same = [_without_flow(res.diagnostics['power'][name]) for res in (off, on)]
        assert same[0] == same[1]
    asks, has = (res.diagnostics['power'][HELD[branch]] for res in (off, on))
    assert has['power_needed_W'] == pytest.approx(has['power_available_W'], rel=1e-12)
    ratio = asks['power_needed_W'] / asks['power_available_W']
    assert ratio == pytest.approx(off.mdot / on.mdot, rel=1e-12)
    held = on.diagnostics['bolometric']['binding_cap']
    capped = 'power' if branch == 'boiloff' else 'parker'
    assert (held, wind['binding_cap']) == (capped, 'parker')
    share = {el: rate / on.mdot for el, rate in on.per_species.items()}
    assert share == pytest.approx({el: rate / off.mdot for el, rate in off.per_species.items()})


@pytest.mark.physics_invariant
def test_the_interior_rate_leaves_the_starlight_out():
    """The rate of the interior alone is the limit at zero starlight and scales with F_int."""
    lit, dark = dispatch(_state()), dispatch(_state(F_bol=0.0))
    interior = lit.diagnostics['power']['boiloff']['rate_interior_kg_s']
    assert 0.0 < interior < 0.1 * lit.mdot
    assert dark.mdot == pytest.approx(interior, rel=1e-12)
    double = dispatch(_state(F_int=2e3)).diagnostics['power']['boiloff']
    assert double['rate_interior_kg_s'] == pytest.approx(2.0 * interior, rel=1e-12)


def _at_distance(inp, d):
    """The planet of ``inp`` on a circular orbit of radius ``d`` [m], with the flux it has there.

    The flux falls with the square of the distance, and its mean over the orbit in time
    is the given one: the mean of (a / d)^2 is 1 / sqrt(1 - e^2).
    """
    flux = inp.F_bol * (inp.a / d) ** 2 * math.sqrt(1.0 - inp.e**2)
    return dataclasses.replace(inp, a=d, e=0.0, F_bol=flux)


def _phases(inp):
    """Time weight of the orbital phases of L1, and the planet on a circular orbit at each one.

    ``test_nozzle_orbit.py`` checks the weights and the distances.
    """
    with mock.patch.object(dispatcher.nz, 'nozzle_candidate', wraps=nozzle_candidate) as spy:
        dispatch(inp)
    args, options = spy.call_args_list[0]
    w, _, distances, *_ = zip(*nozzle_candidate(*args, **options)[1]['phases'], strict=True)
    return np.array(w), [_at_distance(inp, d) for d in distances]


def _outflows(inp, parts=48):
    """Time weight, planet and result on circular orbits along half an eccentric orbit.

    4 Gauss-Legendre nodes lie in each of ``parts`` intervals of the eccentric anomaly E, which
    are shorter near periapsis. An interval is split where the circular planet gets another outflow or
    where the limit starts to act, because the loss jumps or bends there. Kepler gives the
    time ``(1 - e cos E) dE``.
    """

    def planet(E):
        return _at_distance(inp, inp.a * (1.0 - inp.e + 2.0 * inp.e * math.sin(0.5 * E) ** 2))

    def kind(E):
        res = dispatch(planet(E))
        return res.rate_branch, 'power_limited' in res.flags

    edges = math.pi * (np.arange(parts + 1) / parts) ** 1.5
    kinds = [kind(E) for E in edges]
    cuts = [
        bisect(lambda E: (kind(E)[i] == kinds[k][i]) - 0.5, *edges[k : k + 2], xtol=1e-10)
        for k in range(parts)
        for i in range(2)
        if kinds[k][i] != kinds[k + 1][i]
    ]
    edges = np.unique(np.append(edges, cuts))
    nodes, weights = np.polynomial.legendre.leggauss(4)
    E = (0.5 * (edges[:-1, None] + edges[1:, None] + np.diff(edges)[:, None] * nodes)).ravel()
    w = (np.diff(edges)[:, None] * weights).ravel() * (1.0 - inp.e * np.cos(E))
    circles = [planet(x) for x in E]
    return w, circles, [dispatch(c) for c in circles]


# Semi-major axis [m] where the Hill radius of the default planet is 5 planet radii.
TIDE = 5.0 * Re * (3.0 * 0.5 * Ms / (0.8 * Me)) ** (1.0 / 3.0)
# Eccentric boil-off: the limit holds on the whole orbit, or not near periapsis, where the light
# is strong or the heat of the gas pays for the lift.
HELD_ORBIT = dict(a=TIDE, e=0.6, T_base=1500.0)
STRONG_LIGHT = dict(a=0.025 * au2m, e=0.45, T_base=1500.0, F_bol=1e6)
HEAT_PAYS = HELD_ORBIT | dict(T_base=2500.0)
# The heat lifts the gas to the Hill radius near periapsis only, so the disc of the light has a kink.
HEAT_LIFTS = dict(a=0.5 * TIDE, e=0.2, T_base=1750.0, F_bol=2e5, F_int=1.0, kappa_photo=1e-3)
# The need is only just above 0 at periapsis, so the limit has a narrow peak there.
NARROW = HELD_ORBIT | dict(T_base=1755.0, kappa_photo=1e-4, F_bol=1e3, F_int=1.0)
# Without a tide the need is the same at each phase, and only the light sets the limit.
BARE = dict(T_base=1500.0, F_int=0.0, settings=DispatchSettings(tidal=False))


# Hydrogen and steam, adiabatic from 113 bar to 0.2 Pa. The orbit opens L1 only near periapsis.
STEAM = dict(
    M_p=4.745e24,
    R_p=6.3635e6,
    M_star=Ms,
    a=0.06 * au2m,
    e=0.5,
    T_eq=1310.0,
    F_bol=4.45e5,
    F_int=1.03e5,
    profile=Profile(
        p=np.array([1.131e7, 2205.0, 0.2283, 2.364e-5, 1.059e-5]),
        r=6.3635e6 * np.array([1.0001, 5.3343, 6.8422, 6.8581, 6.8591]),
        T=np.array([3227.0, 2090.0, 878.6, 658.5, 620.0]),
        vmr={'H2': np.full(5, 0.86), 'H2O': np.full(5, 0.14)},
        mmw=np.full(5, 4.64 * amu),
    ),
)
BRIGHT = STEAM | dict(a=0.045 * au2m, F_bol=4.45e7)
STEAM_L1 = STEAM | dict(e=0.7, a=0.0833 * au2m, F_bol=5.6e4, F_int=2.2e4)
# The limit acts far from the star only, where L1 is closed.
FAR = STEAM | dict(e=0.863, a=0.0243 * au2m / 0.137, F_bol=3.2e7, kappa_photo=0.00434)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, branch, held, l1_part',
    [
        (STEAM, 'boiloff', 'boiloff', (0.0, 0.1)),
        (BRIGHT, 'roche_overflow', 'nozzle', (0.6, 0.7)),
        (FAR, 'boiloff', 'boiloff', (0.2, 0.4)),
    ],
    ids=['mostly boil-off', 'mostly L1', 'free L1'],
)
def test_the_larger_gas_flow_leaves_at_each_phase(state, branch, held, l1_part):
    """The loss is the mean over circular planets, each with the outflow of its distance.

    L1 opens near periapsis and there carries more gas than boil-off, which leaves on the rest
    of the orbit. The branch with more mass names the regime. A choice for the whole orbit
    loses the other outflow: for the first planet its rate is 17 times too low. The reported
    budget is the mean of those of the outflows that leave, and the warnings are those of both.
    """
    inp = _state(**state)
    res = dispatch(inp)
    w, _, alone = _outflows(inp)
    l1 = np.array([c.rate_branch == 'roche_overflow' for c in alone])
    loss = np.array([c.mdot for c in alone])
    mean = np.average(loss, weights=w)
    assert res.mdot == pytest.approx(mean, rel=3e-4)
    assert res.rate_branch == branch and res.flags['power_limited'] is True
    assert l1_part[0] < np.average(loss * l1, weights=w) / mean < l1_part[1]
    for part in (loss * l1, loss * ~l1):
        assert np.average(part, weights=w) < 0.99 * res.mdot
    budget = res.diagnostics['power'][held]
    assert res.mdot <= budget['rate_limit_kg_s'] * (1.0 + 1e-12)
    for key, rel in dict(need_J_kg=1e-4, L_star_W=1e-4, L_int_W=1e-9).items():
        paid = [c.diagnostics['power'][HELD[c.rate_branch]][key] for c in alone]
        assert budget[key] == pytest.approx(np.average(paid, weights=w), rel=rel)
    assert res.flags['nozzle_orbit_averaged'] and res.flags['nozzle_partial_orbit']
    assert 'bolometric_residual' not in res.flags
    assert dispatch(dataclasses.replace(inp, settings=OFF)).mdot > 1.2 * res.mdot


@pytest.mark.physics_invariant
@pytest.mark.parametrize('kappa', [2.8142e-4, 2.9e-4, 3.162e-4])
def test_a_short_transfer_takes_only_its_own_share(kappa):
    """L1 takes over a short arc of a boil-off whose limit has a narrow peak at periapsis.

    Reference: the integral of boil-off alone, less boil-off and plus the transfer on the part of
    L1. A plain sum over 64 phases misses the peak and is over 3 times too low.
    """
    inp = _state(**NARROW | dict(kappa_photo=kappa))
    res = dispatch(inp)
    wind = res.diagnostics['bolometric']
    column = dict(T_out=wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])
    whole, _ = _mean_loss(inp, wind['rate_gas_kg_s'], **column)
    w, _, alone = _outflows(inp)
    l1 = np.array([c.rate_branch == 'roche_overflow' for c in alone])
    gain = [c.mdot - c.diagnostics['bolometric']['rate_kg_s'] for c in alone]
    assert 0.0 < np.average(l1, weights=w) < 0.3
    assert res.mdot == pytest.approx(whole + np.average(gain * l1, weights=w), rel=1e-4)
    x = 1.0 - inp.e * np.cos((np.arange(32) + 0.5) * math.pi / 32)
    plain = np.average([dispatch(_at_distance(inp, inp.a * d)).mdot for d in x], weights=x)
    assert plain < 0.3 * res.mdot
    assert res.flags.get('nozzle_orbit_averaged') is True


# The launch level is beyond the lobe near periapsis. For the first planet the gas at L1 is thin
# there, so boil-off has the larger gas flow, and L1 leaves only farther out.
THIN_LOBE = dict(T_base=1700.0, T_eq=800.0, a=5.79e9, e=0.5, kappa_photo=3.06e-4)
FULL_LOBE = dict(T_base=2033.0, T_eq=515.0, a=2.74e9, e=0.66, kappa_photo=2.62e-5, F_bol=3.8e5)
COLUMN = _state(**FULL_LOBE).profile
# A thin layer of 300 K high in the column makes the gas at L1 dense on 1e-4 of the distance.
COLD_LAYER = FULL_LOBE | dict(
    profile=dataclasses.replace(
        COLUMN, T=np.where(np.arange(COLUMN.T.size) == 97, 300.0, COLUMN.T)
    )
)
# The gas at L1 is hot near periapsis, where the closed transfer has the largest closed form.
COOLING = dict(
    M_p=3.0 * Me, a=1.329e10, e=0.6, profile=_column(3.0 * Me, Re, 3000.0, 3000.0, 80.0)
)


@pytest.mark.parametrize(
    'rate, weight, expected', [(3.0, 1.0, True), (1.0, 1.0, False), (3.0, 0.0, False)]
)
def test_a_limit_that_ends_the_transfer_on_a_part_of_the_orbit_is_reported(
    rate, weight, expected
):
    """A phase that the limit closes counts if L1 has more gas than boil-off there, and time.

    The other phase, which leaves, is not limited. The rate of boil-off is 2 kg/s.
    """
    common = dict(anomaly=0.0, separation=1e9, T=1000.0, v_th=2000.0, saturated=False)
    leaves = Phase(weight=1.0, rate=5.0, flow=5.0, limited=False, **common)
    closed = Phase(weight=weight, rate=rate, flow=None, limited=True, **common)
    flags = dispatcher._nozzle_flags([leaves, closed], 0.3, 2.0)
    assert flags.get('power_limited', False) is expected
    assert flags.get('nozzle_partial_orbit', False) is (weight > 0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, saturated, open_everywhere',
    [(THIN_LOBE, False, False), (FULL_LOBE, True, True)],
    ids=['only boil-off leaves while the lobe is full', 'gas leaves through a full lobe'],
)
def test_a_shared_orbit_has_the_warnings_of_the_gas_through_l1(
    state, saturated, open_everywhere
):
    """The saturation flag needs a point where L1 has the larger gas flow and the lobe is full.

    Reference: circular planets along the orbit, each with its own outflow and flags. A look at
    periapsis alone, or at the whole orbit, raises the flag for both planets. The transfer of the
    second one is open on the whole orbit but leaves on a part of it, so the partial flag must
    not rest on ``applicable_orbit_fraction``.
    """
    inp = _state(**state)
    res = dispatch(inp)
    nozzle = res.diagnostics['nozzle']
    assert nozzle['saturated_orbit_fraction'] > 0.1
    assert 0.0 < nozzle['applicable_orbit_fraction'] <= 1.0 + 1e-12
    assert (nozzle['applicable_orbit_fraction'] > 1.0 - 1e-12) is open_everywhere
    w, _, alone = _outflows(inp)
    l1 = np.array([c.rate_branch == 'roche_overflow' for c in alone])
    assert 0.0 < np.average(l1, weights=w) < 1.0
    full = [c.flags.get('nozzle_saturated', False) for c in alone]
    assert any(full) is saturated and not any(np.array(full) & ~l1)
    assert res.flags.get('nozzle_saturated', False) is saturated
    assert res.flags.get('nozzle_partial_orbit') is True
    assert res.flags['power_limited'] is any('power_limited' in c.flags for c in alone)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, x, half, kn_crit',
    [
        (THIN_LOBE | dict(T_eq=818.0), 0.70001, 2e-3, 1.0),
        (THIN_LOBE | dict(kappa_photo=2.98e-4), 0.71608, 2e-3, 1.0),
        (THIN_LOBE | dict(T_eq=818.2715), 0.70013115, 2.5e-7, 1.0),
        (BRIGHT | dict(a=6.56e9, F_bol=5e8, kappa_photo=4e-4), 0.701, 2e-3, 4.007e-12),
    ],
    ids=['warmer', 'clearer', 'close switches', 'fluid before the lobe'],
)
def test_a_short_time_with_more_gas_through_l1_is_found(state, x, half, kn_crit):
    """L1 has the larger gas flow only on a short range of distances, and boil-off next to it.

    One condition opens the transfer there and another one ends it, between 2 neighbouring points
    of the search. Reference: the integral of boil-off alone, and between the 2 ends of the range,
    found with circular planets, the transfer less boil-off.
    """
    inp = _state(**state, settings=DispatchSettings(kn_crit=kn_crit))

    def circle(E):
        return dispatch(_at_distance(inp, inp.a * (1.0 - inp.e * math.cos(E))))

    def through_l1(E):
        return (circle(E).rate_branch == 'roche_overflow') - 0.5

    ends = [math.acos((1.0 - d) / inp.e) for d in (x - half, x, x + half)]
    assert [through_l1(E) for E in ends] == [-0.5, 0.5, -0.5]
    low, high = (bisect(through_l1, *pair, xtol=1e-12) for pair in pairwise(ends))
    E = low + (high - low) * (np.arange(20) + 0.5) / 20
    alone = [circle(angle) for angle in E]
    gain = [c.mdot - c.diagnostics['bolometric']['rate_kg_s'] for c in alone]
    gain = np.mean(gain * (1.0 - inp.e * np.cos(E))) * (high - low) / math.pi
    res = dispatch(inp)
    boil = res.diagnostics['bolometric']['rate_kg_s']
    assert res.mdot - boil == pytest.approx(gain, rel=0.02)
    assert abs(gain) > 1e-9 * boil
    full = [c.flags.get('nozzle_saturated', False) for c in alone]
    assert res.flags.get('nozzle_saturated', False) is any(full)
    assert (
        res.flags.get('nozzle_partial_orbit') is res.flags.get('nozzle_orbit_averaged') is True
    )


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state',
    [
        dict(T_eq=900.0, e=0.3, a=1.37e9, F_int=0.0, F_bol=1.275e7, kappa_photo=2e-3),
        dict(T_eq=900.0, e=0.3, a=1.3702e9, F_int=0.0, F_bol=1.275e7, kappa_photo=2e-3),
        dict(T_eq=900.0, e=0.3, a=1372466000.0, F_int=0.0, F_bol=1.275e7, kappa_photo=2e-3),
        dict(T_eq=1000.0, T_surf=3600.0, F_bol=1e6, kappa_photo=3.5e-3),
        dict(T_eq=1000.0, T_surf=3600.0, F_bol=1e6, kappa_photo=3.5e-3, a=2.741e9),
    ],
    ids=['weak interior', 'rounded down', 'rounded down farther out', 'hot', 'hot farther out'],
)
def test_boiloff_that_never_leaves_raises_no_power_warning(state):
    """The limit is below the gas flow of boil-off only where L1 has more gas, which it can pay for.

    No circular planet along the orbit is held by the limit, so the rate is the one without it.
    The mean of the constant flow of boil-off can be 1 bit below this flow, which is no limit.
    """
    inp = dataclasses.replace(_state(**FULL_LOBE), **state)
    res = dispatch(inp)
    assert res.diagnostics['bolometric']['binding_cap'] == 'power'
    _, _, alone = _outflows(inp, parts=12)
    assert {c.rate_branch for c in alone} == {'boiloff', 'roche_overflow'}
    assert not any('power_limited' in c.flags for c in alone)
    assert 'power_limited' not in res.flags and res.flags['nozzle_partial_orbit'] is True
    assert res.mdot == pytest.approx(
        dispatch(dataclasses.replace(inp, settings=OFF)).mdot, rel=1e-9
    )


@pytest.mark.physics_invariant
def test_a_limit_on_boiloff_alone_raises_the_warning_of_a_shared_orbit():
    """The limit lowers boil-off on a part of its arc, and the gas through L1 nowhere.

    Reference: circular planets along the orbit. Only those that lose their gas by boil-off are
    held by the limit, so the warning of the orbit cannot come from the transfer.
    """
    weak = dict(T_eq=900.0, e=0.3, a=1.37e9, F_int=0.0, F_bol=8.5e6, kappa_photo=2e-3)
    inp = dataclasses.replace(_state(**FULL_LOBE), **weak)
    _, _, alone = _outflows(inp, parts=12)
    assert {c.rate_branch for c in alone} == {'boiloff', 'roche_overflow'}
    assert {c.rate_branch for c in alone if 'power_limited' in c.flags} == {'boiloff'}
    assert dispatch(inp).flags.get('power_limited') is True


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [1e-16, 2e-16, 1e-14, 1e-8])
def test_a_nearly_circular_orbit_shared_by_both_outflows_has_a_rate(e):
    """The separations of an orbit with e near 1e-16 are equal in double precision.

    The 2 gas flows are equal at the semi-major axis, so each leaves for half the time, and the
    rate is the mean of those of the 2 outflows alone. Below 1e-14 the orbit has too few different
    separations for this mean, but the rate still lies between the 2.
    """
    inp = _state(**FULL_LOBE | dict(T_eq=516.0, e=e, a=1563543232.7831109))
    res = dispatch(inp)
    rates = [res.diagnostics[key]['rate_kg_s'] for key in ('bolometric', 'nozzle')]
    assert 0.0 < min(rates) * (1.0 - 1e-6) <= res.mdot <= max(rates) * (1.0 + 1e-6)
    assert max(rates) > 1.5 * min(rates)
    if e >= 1e-14:
        assert res.mdot == pytest.approx(np.mean(rates), rel=1e-6 if e > 1e-9 else 0.01)
        assert res.flags.get('nozzle_partial_orbit') is True
    assert sum(res.per_species.values()) == pytest.approx(res.mdot, rel=1e-12)


@pytest.mark.physics_invariant
def test_a_shared_orbit_carries_the_warnings_of_the_wind_column():
    """Boil-off has more mass, and L1 leaves near periapsis from a clamped wind column.

    Without the wind column the transfer starts at the photosphere and has no such warning.
    """
    state = HELD_ORBIT | dict(F_xuv=0.0, kappa_photo=1.0)
    wind = dispatch(_state(**state, settings=DispatchSettings(nozzle_temperature='wind')))
    assert wind.rate_branch == 'boiloff' and wind.flags.get('nozzle_partial_orbit') is True
    assert wind.flags.get('base_clamped') is True
    assert wind.flags.get('thermostat_clamped') == 'low'
    photo = dispatch(_state(**state))
    assert photo.rate_branch == 'roche_overflow' and photo.mdot > 0.0
    assert not {'base_clamped', 'thermostat_clamped'} & photo.flags.keys()


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas_l1, part_l1', [(5.0, 0.0), (5.001, 0.25)], ids=['tie', 'more'])
def test_boiloff_keeps_a_phase_where_both_gas_flows_are_equal(gas_l1, part_l1):
    """Boil-off carries 5 kg/s everywhere, and the gas flow of L1 meets it on 1 phase of 2.

    The power allows 2 kg/s of boil-off and 1 kg/s through L1, open on both phases with a time
    weight of 0.5 and 1.5. The transfer carries 0.8 kg/s of this 1 kg/s. A tie leaves the whole
    orbit to boil-off.
    """

    def budget(rate):
        return UNIT_NEED | dict(rate_limit_kg_s=rate, rate_interior_kg_s=0.5 * rate)

    phases = [
        Phase(1.5, 3.0, 3e9, 300.0, 1e3, 4.0, 0.8, True, False),
        Phase(0.5, 1.0, 1e9, 300.0, 1e3, gas_l1, 0.8, True, False),
    ]
    arcs = []
    part, mixed, boil_limited = larger_flows(
        phases,
        5.0,
        lambda ranges: arcs.append(ranges) or budget(2.0),
        lambda *_: budget(1.0),
    )
    if part_l1:
        assert arcs == [[(2.0, math.pi)]]  # rad, from the middle between the 2 phases
        assert boil_limited is True
        assert part == pytest.approx(dict(boiloff=0.75 * 2.0, nozzle=0.25 * 0.8))
        assert mixed['rate_limit_kg_s'] == pytest.approx(1.7)  # the loss itself
        assert mixed['rate_interior_kg_s'] == pytest.approx(0.875)
    else:
        assert part['boiloff'] > part['nozzle'] == 0.0 and mixed is None and not arcs


@pytest.mark.physics_invariant
def test_a_transfer_that_needs_no_power_counts_with_its_flow():
    """Gas whose own heat pays for everything has no limit, and the shared budget stays finite.

    The first of 2 phases, 1/4 of the time, belongs to L1 with 0.8 kg/s and a need below 0. The
    limit of boil-off lowers its 5 kg/s to 2 kg/s, and a limit of 5 kg/s does not act.
    """
    free = UNIT_NEED | dict(
        rate_limit_kg_s=math.inf, rate_interior_kg_s=math.inf, need_J_kg=-1.0
    )
    held = UNIT_NEED | dict(rate_limit_kg_s=2.0, rate_interior_kg_s=1.0)
    phases = [
        Phase(0.5, 1.0, 1e9, 300.0, 1e3, 6.0, 0.8, True, False),
        Phase(1.5, 3.0, 3e9, 300.0, 1e3, 4.0, 0.8, True, False),
    ]
    part, mixed, acts = larger_flows(phases, 5.0, lambda _: dict(held), lambda *_: free)
    level = held | dict(rate_limit_kg_s=5.0)
    equal = larger_flows(phases, 5.0, lambda _: dict(level), lambda *_: free)
    assert acts is True and equal[2] is False
    assert equal[0]['boiloff'] == pytest.approx(0.75 * 5.0)
    assert part == pytest.approx(dict(boiloff=0.75 * 2.0, nozzle=0.25 * 0.8))
    assert mixed['rate_limit_kg_s'] == pytest.approx(0.75 * 2.0 + 0.25 * 0.8)
    assert mixed['rate_interior_kg_s'] == pytest.approx(0.75 * 1.0 + 0.25 * 0.8)


# Orbits where L1 leaves at periapsis, on the narrow peak of the limit of boil-off. The last 2
# planets are random ones: one in weak light, one with the light of its orbit.
PEAK_AT_L1 = NARROW | dict(kappa_photo=0.02, F_bol=10.0, F_xuv=0.0)
COLUMNS = [_column(0.8 * Me, Re, T_base, 850.0) for T_base in (1756.0, 1760.0)]
WEAK_LIGHT = dict(M_p=2.99983811e24, R_p=1.005813237e7, a=5.434785517e9, e=0.54508094655)
WEAK_LIGHT |= dict(T_base=1320.7808086, kappa_photo=1.26418e-4, F_bol=12.80425, F_int=45.439705)
OWN_LIGHT = dict(M_p=4.69036927e24, R_p=1.390751387e7, a=5.081629431e9, e=0.44493395732)
OWN_LIGHT |= dict(T_base=1322.7921717, kappa_photo=1.136325e-4, F_bol=226594.0, F_int=1.6739666)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state',
    [
        PEAK_AT_L1 | dict(profile=COLUMNS[0]),
        PEAK_AT_L1 | dict(profile=COLUMNS[1]),
        WEAK_LIGHT,
        OWN_LIGHT,
    ],
    ids=['peak missed', 'peak overrated', 'weak light', 'light of the orbit'],
)
def test_boiloff_takes_nothing_from_the_phases_of_l1(state):
    """Where L1 leaves at periapsis, the narrow peak of boil-off there adds nothing to the loss.

    Reference: circular planets, each with the outflow of its distance. The peak lies on the part
    of L1. Boil-off alone loses over 20 percent of the loss there.
    """
    inp = _state(**state)
    res = dispatch(inp)
    w, _, alone = _outflows(inp)
    loss = np.array([c.mdot for c in alone])
    l1 = np.array([c.rate_branch == 'roche_overflow' for c in alone])
    assert l1[0] and not l1[-1]
    assert res.mdot == pytest.approx(np.average(loss, weights=w), rel=1e-3)
    boil = np.array([c.diagnostics['bolometric']['rate_kg_s'] for c in alone])
    rest = np.average(boil * ~l1, weights=w)
    assert res.diagnostics['bolometric']['rate_kg_s'] - rest > 0.2 * res.mdot


@pytest.mark.physics_invariant
@pytest.mark.parametrize('kappa', [3e-4, 5e-3])
def test_a_shared_orbit_without_starlight_has_1_budget(kappa):
    """In the dark the interior pays for everything, so both reported limits are the same.

    L1 leaves on a part of the orbit, which grows with the opacity. With light the interior
    alone pays for less.
    """
    state = NARROW | dict(kappa_photo=kappa, F_xuv=0.0)
    dark, lit = (dispatch(_state(**state | dict(F_bol=F_bol))) for F_bol in (0.0, 1e3))
    for res in (dark, lit):
        alone = [res.diagnostics[name]['rate_kg_s'] for name in ('bolometric', 'nozzle')]
        assert res.flags['nozzle_orbit_averaged'] and res.mdot not in alone  # both leave
    held = [
        res.diagnostics['power'][HELD[res.diagnostics['roche']['rate_branch']]]
        for res in (dark, lit)
    ]
    assert held[0]['rate_interior_kg_s'] == pytest.approx(held[0]['rate_limit_kg_s'], rel=1e-12)
    assert held[0]['rate_limit_kg_s'] == pytest.approx(dark.mdot, rel=1e-12)
    assert held[1]['rate_interior_kg_s'] < 0.99 * held[1]['rate_limit_kg_s']


@pytest.mark.physics_invariant
def test_a_phase_without_power_stays_with_its_outflow():
    """Boil-off has the larger gas flow far from the star and no power, so nothing leaves there.

    Without starlight and interior heat, only the heat of the gas pays, and only near periapsis,
    where L1 carries more gas. L1 does not take the other phases, and 1e-10 W/m2 of interior heat
    changes nothing.
    """
    dark = dict(F_xuv=0.0, F_bol=0.0, F_int=0.0, kappa_photo=0.0017, T_surf=3050.0)
    column = _column(0.8 * Me, Re, 1500.0, 700.0)
    inp = _state(a=TIDE, e=0.25, T_eq=1200.0, profile=column, **dark)
    res = dispatch(inp)
    w, _, alone = _outflows(inp)
    mean = np.average([c.mdot for c in alone], weights=w)
    assert res.mdot == pytest.approx(mean, rel=1e-4) and mean > 0.0
    assert dispatch(dataclasses.replace(inp, F_int=1e-10)).mdot == pytest.approx(mean, rel=1e-4)
    assert res.diagnostics['nozzle']['rate_kg_s'] > 1.5 * res.mdot


@pytest.mark.physics_invariant
def test_a_wind_that_is_not_admitted_takes_no_phase():
    """Past the boil-off threshold and with the residual off, L1 leaves alone."""
    settings = DispatchSettings(residual_mode='off', lambda_crit=0.05)
    inp = _state(**STEAM_L1, settings=settings)
    res = dispatch(inp)
    diag = res.diagnostics
    assert diag['bolometric']['competes'] is False and res.rate_branch == 'roche_overflow'
    assert res.mdot == diag['nozzle']['rate_kg_s'] < 0.5 * diag['bolometric']['rate_kg_s']


@pytest.mark.physics_invariant
def test_an_xuv_wind_that_beats_a_shared_orbit_keeps_its_own_flags():
    """The budgets then stay those of each outflow alone, and no limit marks the XUV wind."""
    settings = DispatchSettings(photon_limit=False, recombination_limit=False)
    inp = _state(**STEAM | dict(F_xuv=5.623e5), settings=settings)
    res, dim = dispatch(inp), dispatch(dataclasses.replace(inp, F_xuv=1.0))
    assert dim.rate_branch == 'boiloff' and res.mdot > dim.mdot
    assert res.rate_branch.startswith('hydrodynamic') and 'power_limited' not in res.flags
    assert 'nozzle_orbit_averaged' not in res.flags
    power, wind = res.diagnostics['power']['boiloff'], res.diagnostics['bolometric']
    assert power['rate_limit_kg_s'] == wind['rate_kg_s'] > 1.01 * dim.mdot


# A cold envelope whose residual wind is far weaker than its XUV wind and its transfer.
ENVELOPE = dict(M_p=8.0 * Me, R_p=3.0 * Re, M_star=Ms, a=0.07 * au2m, e=0.4, T_eq=1000.0)
ENVELOPE |= dict(F_int=1e-5, F_bol=1e-3, F_xuv=2e-4)


def _envelope(**kw):
    """``ENVELOPE`` with an isothermal column of hydrogen and helium and the residual admitted."""
    gas = {'H2': 0.9, 'He': 0.1}
    column = isothermal_profile(8.0 * Me, 3.0 * Re, 1000.0, gas, 1e7, 1e-4, n_levels=80)
    given = dict(residual_mode='luminosity_capped', lambda_crit=0.05) | kw.pop('settings', {})
    return _state(**ENVELOPE | dict(profile=column, settings=DispatchSettings(**given)) | kw)


def _xuv_wind(diag):
    """Rate of the XUV wind [kg/s], the smallest of its 3 caps."""
    return min(diag['hydrodynamic'][f'mdot_{cap}'] for cap in ('el', 'rr', 'pl'))


@pytest.mark.physics_invariant
def test_the_roche_screen_takes_the_strongest_wind_beside_l1():
    """A mixed orbit led by L1 keeps the flow radius of the stronger of the 2 other winds.

    The residual wind alone is over 100 times weaker than the XUV wind. With the rate of the
    whole orbit it would count as the stronger one, and its sonic point lies past the Hill radius.
    """
    res = dispatch(_envelope())
    diag = res.diagnostics
    assert res.rate_branch == 'roche_overflow' and res.flags.get('bolometric_residual') is True
    assert res.mdot > diag['nozzle']['rate_kg_s']  # both leave
    assert _xuv_wind(diag) > 100.0 * diag['bolometric']['rate_kg_s'] > 0.0
    roche = diag['roche']
    assert roche['flow_radius'] < roche['R_hill_periapsis'] < diag['bolometric']['R_sonic']
    assert res.flags['roche_subflag'] == 'neither'
    # Without interior heat the residual wind is 0 and leaves the orbit to L1.
    calm = dispatch(_envelope(F_int=0.0))
    assert calm.rate_branch == 'roche_overflow' and 'bolometric_residual' not in calm.flags
    assert calm.mdot == calm.diagnostics['nozzle']['rate_kg_s'] > 0.0


@pytest.mark.physics_invariant
def test_the_label_at_a_knudsen_edge_counts_both_outflows():
    """The XUV wind lies between the transfer alone and the loss with the residual wind.

    The label reported for each edge is the one of a dispatch with that threshold.
    """
    inp = _envelope(F_xuv=0.0012505)
    labels = dispatch(inp).diagnostics['knudsen']['counterfactual_labels']
    edges = {k: dispatch(_envelope(F_xuv=inp.F_xuv, settings=dict(kn_crit=k))) for k in labels}
    assert labels == {k: res.regime for k, res in edges.items()}
    top = edges[max(labels)]
    alone = top.diagnostics['nozzle']['rate_kg_s']
    assert alone < _xuv_wind(top.diagnostics) < top.mdot and top.rate_branch == 'roche_overflow'


@pytest.mark.physics_invariant
def test_the_residual_wind_and_l1_share_an_eccentric_orbit():
    """A wind with a luminosity cap, 1 value for the orbit, also leaves where L1 carries less.

    Reference: at each distance the larger of this cap and the gas flow at L1,
    held below the energy balance. The wind alone loses over 15 percent less.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    inp = _state(**STEAM, settings=settings)
    res = dispatch(inp)
    cap = res.diagnostics['bolometric']['mdot_luminosity']
    w, _, alone = _outflows(inp)
    loss = []
    for circle in alone:
        diag = circle.diagnostics
        noz, limit = diag['nozzle'], diag['power']['boiloff']['rate_limit_kg_s']
        l1_wins = noz['applicable'] and noz['rate_gas_kg_s'] > cap
        loss.append(noz['rate_kg_s'] if l1_wins else min(cap, limit))
    assert res.mdot == pytest.approx(np.average(loss, weights=w), rel=1e-4)
    assert (
        res.flags.get('bolometric_residual') is True and res.flags.get('power_limited') is True
    )
    assert res.diagnostics['bolometric']['rate_kg_s'] < 0.85 * res.mdot


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'planet, state, kn_crit',
    [
        ('steam', dict(F_bol=3e8, kappa_photo=0.04), 4.2e-12),
        ('small', dict(F_bol=900.0, kappa_photo=2e-3), 2e-6),
        ('full', dict(F_bol=2.675e7, kappa_photo=0.04), 1.921012e-12),
        ('full', dict(F_bol=2.6675371e7, kappa_photo=0.04), 1.921012e-12),
        ('full', dict(F_bol=1e7, kappa_photo=0.04), 1.921012e-12),
        ('cold', dict(F_bol=1e7, kappa_photo=0.04), 1.78e-12),
        ('cooling', dict(F_bol=0.0, T_eq=80.0), 1.0),
    ],
)
def test_the_gas_flow_of_l1_does_not_depend_on_the_limit(planet, state, kn_crit):
    """The unlimited gas at L1 stops being a fluid at another distance than the limited one.

    The mean of the gas flow, which bounds the rate, must be split there too. For the planets with
    a full lobe the gas is a fluid only on 0.012 rad, between 2 neighbouring points of the search,
    and for the one with a cold layer on 0.002 rad. The gas at L1 of the last planet is hot near
    periapsis, where the closed transfer has by far the largest closed form.
    Reference: circular planets without the limit, close to each other where the gas starts or ends.
    """
    planets = dict(
        steam=BRIGHT, small=PARTIAL, full=FULL_LOBE, cold=COLD_LAYER, cooling=COOLING
    )
    settings = DispatchSettings(kn_crit=kn_crit)
    inp = _state(**planets[planet] | state, settings=settings)
    free = dataclasses.replace(inp, settings=dataclasses.replace(settings, power_limit=False))
    on, off = dispatch(inp), dispatch(free)
    gas_on, gas_off = (r.diagnostics['nozzle']['rate_gas_kg_s'] for r in (on, off))
    assert gas_on == pytest.approx(gas_off, rel=1e-9)
    assert 0.0 < on.mdot <= off.mdot * (1.0 + 1e-9)

    def gas(E):
        """Gas flow of L1 times the time per angle, for the circular planet at the angle E."""
        d = 1.0 - inp.e * math.cos(E)
        noz = dispatch(_at_distance(free, inp.a * d)).diagnostics['nozzle']
        return noz['rate_gas_kg_s'] * d

    total = 0.0
    # The cold layer is at L1 at this angle, between 2 of the 161 points.
    cold = [math.acos(0.01672 / inp.e)] if planet == 'cold' else []
    for low, high in pairwise(sorted([*np.linspace(0.0, math.pi, 161), *cold])):
        if (gas(low) > 0.0) != (gas(high) > 0.0):  # gas on a part of this step
            edge = bisect(lambda E: (gas(E) > 0.0) - 0.5, low, high, xtol=1e-9)
            low, high = (low, edge) if gas(low) > 0.0 else (edge, high)
        total += gas(0.5 * (low + high)) * (high - low) / math.pi
    assert gas_off == pytest.approx(total, rel=0.02)


def test_the_gas_flow_of_l1_needs_no_budget(monkeypatch):
    """A direct call with a limit and no budget has the gas flow of a call without a limit.

    The transfer is closed near periapsis, where its closed form is largest. An integral that
    is accurate for the closed form only then misses the gas flow by 0.2 percent.
    """
    calls = []
    monkeypatch.setattr(
        dispatcher.nz,
        'nozzle_candidate',
        lambda *a, **kw: calls.append((a, kw)) or nozzle_candidate(*a, **kw),
    )
    dispatch(_state(**COOLING, F_bol=0.0, T_eq=80.0))
    args, kwargs = calls[0]
    limited, free = (
        nozzle_candidate(*args, **kwargs | dict(states={}, budget_at=None, rate_limit=limit))[1]
        for limit in (kwargs['rate_limit'], None)
    )
    assert limited['rate_applicable_kg_s'] < 0.5 * free['rate_applicable_kg_s']
    # Regression value for the 12-point rule. The cooling case above checks the
    # accuracy of the orbit mean against circular orbits.
    gas_kg_s = 5.027302106051083e13
    assert free['rate_gas_kg_s'] == pytest.approx(gas_kg_s, rel=1e-4)
    assert limited['rate_gas_kg_s'] == pytest.approx(free['rate_gas_kg_s'], rel=1e-4)


@pytest.mark.parametrize('near', [0.0, math.pi], ids=['periapsis', 'apoapsis'])
def test_a_switch_close_to_an_end_of_the_orbit_has_its_distance_from_that_end(near):
    """A condition that switches 1e-6 rad from an end is found to 1e-3 of this distance."""
    exact = abs(near - 1e-6)
    ends = (0.0, 1.0, math.pi)
    ((low, high),) = en.switch_angles(lambda E: (E < exact,), ends, rtol=1e-3)
    assert low < exact <= high
    assert high - low < 2e-9


@pytest.mark.parametrize('arcs', [[(0.0, 0.5 * math.pi)], [(1.0, 0.5 * math.pi), (0.0, 0.4)]])
def test_a_limit_above_the_flow_on_all_arcs_is_the_smallest_one_there(arcs):
    """A limit that acts only outside of the arcs does not count for them.

    The limits are ``1 + 1 / x^2`` and ``0.5 + 1 / x^2`` at the separation x, and the arcs end at
    x = 1. A mean of the constant flow can be below it by round-off, so the limit there counts.
    """

    def budget_at(x):
        return UNIT_NEED | dict(rate_limit_kg_s=1.0 + x**-2, rate_interior_kg_s=0.5 + x**-2)

    budget = en.orbit_budget(budget_at, 1.49, 0.5, arcs)
    assert budget['rate_limit_kg_s'] == pytest.approx(2.0, rel=1e-12)
    assert budget['rate_interior_kg_s'] == pytest.approx(1.5, rel=1e-12)
    whole = en.orbit_budget(budget_at, 1.49, 0.5)
    assert whole['rate_limit_kg_s'] < 1.485 and whole['rate_interior_kg_s'] < 1.4


@pytest.mark.physics_invariant
def test_the_power_limit_never_raises_the_rate_of_an_eccentric_orbit():
    """The rate of both outflows stops at the rate without the limit, one outflow all orbit long.

    With this much light the limit acts only far from the star. The mean of the larger gas
    flow is then above the rate of the same planet with the limit off.
    """
    inp = _state(**BRIGHT | dict(F_bol=1.4e8))
    res, off = dispatch(inp), dispatch(dataclasses.replace(inp, settings=OFF))
    w, _, alone = _outflows(inp)
    assert np.average([c.mdot for c in alone], weights=w) > 1.001 * res.mdot
    assert res.mdot == pytest.approx(off.mdot, rel=1e-12) and res.flags['power_limited'] is True
    dim = dispatch(dataclasses.replace(inp, F_bol=1.25e8))
    assert 0.98 * off.mdot < dim.mdot < off.mdot


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e, F_bol, F_int', [(0.1, 2e4, 1.0), (0.3, 2e5, 1.0), (0.5, 2e4, 1e3)])
def test_an_eccentric_nozzle_keeps_to_the_power_of_each_phase(e, F_bol, F_int):
    """Over an orbit the rate is the mean of the smaller of gas flow and energy balance.

    Away from periapsis the barrier is higher and the light weaker. Reference: a circular
    orbit at the distance of each phase, with its own energy-balance limit. One budget with the
    barrier at periapsis for the whole orbit gives over 20 percent more.
    """
    a = 0.008 * au2m / (1.0 - e)
    inp = _state(**LOBE | dict(a=a, e=e, F_int=F_int, F_bol=F_bol))
    w, circles = _phases(inp)
    assert np.average([c.F_bol for c in circles], weights=w) == pytest.approx(inp.F_bol)
    free = [
        dispatch(dataclasses.replace(c, settings=OFF)).diagnostics['nozzle'] for c in circles
    ]
    gas = np.array([noz['rate_kg_s'] for noz in free])
    lift = np.array(
        [(0.5 - noz['exponent_applied']) * noz['v_th'] ** 2 for noz in free]
    )  # J/kg
    laws, needs = np.array([_balance(c, inp.profile.T[-1]) for c in circles]).T
    res = dispatch(inp)
    assert res.rate_branch == 'roche_overflow'
    assert res.mdot == pytest.approx(np.average(np.minimum(gas, laws), weights=w), rel=1e-6)
    assert res.flags['power_limited'] is True
    whole = min(np.average(gas, weights=w), _balance(inp, inp.profile.T[-1])[0])
    assert whole > 1.2 * res.mdot
    noz = res.diagnostics['nozzle']
    held = np.average(laws < gas, weights=w)  # part of the time, not of the phases
    assert noz['power_limited_orbit_fraction'] == pytest.approx(held, rel=1e-9) and held > 0.0
    assert noz['rate_full_orbit_kg_s'] == pytest.approx(np.average(gas, weights=w), rel=1e-6)
    for power, rate in (('lift', np.minimum(gas, laws)), ('lift_full_orbit', gas)):
        mean = np.average(rate * lift, weights=w)
        assert noz[f'power_{power}_W'] == pytest.approx(mean, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [0.0, 0.05])
@pytest.mark.parametrize('T_end, off', [(500.0, 0.9), (1400.0, 1.1)])
def test_the_nozzle_limit_takes_the_gas_at_l1(T_end, off, e):
    """The gas gives off heat down to its temperature at L1, not to the one at its launch.

    Above the launch level the column cools or warms with height, so the gas has another
    temperature and another sound speed at each distance to L1. Reference: circular orbits
    at these distances, each with the first law for the gas at its own L1. The temperature of
    the launch level gives a limit that is over 10 percent too low on the cooling column. On
    the warming one it is over 10 percent too high, and the flow would need more power than
    star and interior have.
    """
    M_p, R_p, a = 3.0 * Me, 1.4 * Re, 0.0105 * au2m / (1.0 - e)
    column = _column(M_p, R_p, 3000.0, 1000.0, T_end)
    inp = _state(M_p, R_p, T_eq=1000.0, a=a, e=e, F_bol=1e4, profile=column)
    res = dispatch(inp)
    assert res.rate_branch == 'roche_overflow'
    noz = res.diagnostics['nozzle']
    assert noz['power_limited_orbit_fraction'] == pytest.approx(1.0, rel=1e-12)
    w, circles = _phases(inp)
    gas = [dispatch(c).diagnostics['nozzle']['T_K'] for c in circles]
    r_photo = noz['r_launch']
    laws = [_balance(c, T, r_photo=r_photo)[0] for c, T in zip(circles, gas, strict=True)]
    launch = [_balance(c, 1000.0, r_photo=r_photo)[0] for c in circles]
    ratio = np.average(launch, weights=w) / np.average(laws, weights=w)
    assert ratio < off if off < 1.0 else ratio > off
    assert res.mdot == pytest.approx(np.average(laws, weights=w), rel=1e-6)
    budget = res.diagnostics['power']['nozzle']
    assert budget['rate_limit_kg_s'] == pytest.approx(res.mdot, rel=1e-12)


def _mean_loss(inp, gas, **column):
    """Mean over the orbit of the smaller of gas flow and energy balance [kg/s], and time at the law.

    A sum over half an orbit in ``s`` with the eccentric anomaly ``E = pi s^3``, so that the
    steps are short near periapsis. Kepler gives the weight ``(1 - e cos E) dE`` of the time.
    """
    s = (np.arange(4000) + 0.5) / 4000
    w = 1.0 - inp.e * np.cos(math.pi * s**3)
    laws, needs = np.array([_balance(_at_distance(inp, inp.a * x), **column) for x in w]).T
    held = np.where(needs > 0.0, np.minimum(gas, laws), gas)
    return [np.average(x, weights=w * s**2) for x in (held, held < gas)]


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, held',
    [
        (HELD_ORBIT, 1.0),
        (STRONG_LIGHT, 0.87),
        (HEAT_PAYS, 0.87),
        (HEAT_PAYS | dict(e=0.9), 0.90),
        (NARROW, 1.0),
        (BARE | dict(e=0.6, a=0.08 * au2m, F_bol=8e6), 0.50),
        (HEAT_LIFTS, 0.92),
    ],
    ids=[
        'whole orbit',
        'strong light',
        'heat pays',
        'high e',
        'narrow peak',
        'no tide',
        'disc',
    ],
)
def test_eccentric_boiloff_keeps_to_the_power_of_each_phase(state, held):
    """Over an orbit the rate is the mean of the smaller of gas flow and energy balance.

    Reference: circular orbits at 4000 separations, each with its own light and Hill
    radius, to 1e-4. ``held`` is the part of the time at the limit. The reported limit is
    the rate itself, and the one of the interior follows the same rule, to 1e-3, the error
    of the sum. One limit from the mean light and the periapsis misses by over 5 percent, and
    64 phases miss the narrow peak by over 50 percent. The test reads the boil-off candidate,
    since L1 carries more gas in 4 of the 7 states, and its budget with the limit off, since
    a dispatched rate can hold the gas of both.
    """
    inp = _state(**state)
    res = dispatch(inp)
    off = dispatch(
        dataclasses.replace(inp, settings=dataclasses.replace(inp.settings, power_limit=False))
    )
    wind, budget = res.diagnostics['bolometric'], off.diagnostics['power']['boiloff']
    rate, gas = wind['rate_kg_s'], min(wind['mdot_parker'], wind['mdot_bondi'])
    column = dict(T_out=wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])
    expected, part = _mean_loss(inp, gas, **column)
    assert part == pytest.approx(held, abs=0.01)
    assert wind['binding_cap'] == 'power' and rate == budget['rate_limit_kg_s'] < gas
    assert rate == pytest.approx(expected, rel=1e-4)
    alone, _ = _mean_loss(inp, gas, F_bol=0.0, **column)
    assert budget['rate_interior_kg_s'] == pytest.approx(alone, rel=1e-3)

    law, need = _balance(inp, **column)
    assert abs(min(gas, law if need > 0.0 else math.inf) / expected - 1.0) > 0.05
    w = 1.0 - inp.e * np.cos((np.arange(1024) + 0.5) * math.pi / 1024)
    circles = [_at_distance(inp, inp.a * x) for x in w]
    laws, needs = np.array([_balance(c, **column) for c in circles]).T
    assert budget['need_J_kg'] == pytest.approx(np.average(needs, weights=w), rel=1e-6)
    if state is NARROW:
        # Every 32nd step lies next to 1 of the 64 phases, taken on half of the orbit.
        flows = np.where(needs > 0.0, np.minimum(gas, laws), gas)
        mean_64 = np.average(flows[16::32], weights=w[16::32])
        assert mean_64 < 0.5 * expected


@pytest.mark.physics_invariant
@pytest.mark.filterwarnings('error')
@pytest.mark.parametrize(
    'e, T_base, F_bol, F_int, loss',
    [
        (0.99, 1755.1073503500165, 0.0, 1e-3, 2181304.0),
        (0.999, 1755.107281142417, 0.0, 1.0, 17044399.0),
        (0.6, 2500.0, 5e4, 1e-6, None),
        (0.99, 1755.107281142417, 1e-3, 0.0, None),
        (0.6, 2500.0, 1.0, 1e-10, None),
    ],
)
def test_a_need_close_to_zero_gives_a_loss_without_a_warning(e, T_base, F_bol, F_int, loss):
    """The peak of the limit at periapsis is up to 10 decades narrower than the orbit.

    The need there is below 1 part in 10^7 of the lift, or crosses 0 on the orbit. ``loss``
    [kg/s] is an integral with 64 nodes on each of many geometric panels, with the tidal
    potential in a form without cancellation. Without a value only the bounds hold.
    """
    a = 0.4 * TIDE / (1.0 - e)
    inp = _state(a=a, e=e, T_base=T_base, F_bol=F_bol, F_int=F_int, kappa_photo=1e-4)
    res = dispatch(inp)
    wind = res.diagnostics['bolometric']
    assert 0.0 < wind['rate_kg_s'] < min(wind['mdot_parker'], wind['mdot_bondi'])
    law, need = _balance(_at_distance(inp, a * (1.0 + e)), wind['T_wind'])
    assert need > 0.0 and wind['rate_kg_s'] > law
    assert loss is None or wind['rate_kg_s'] == pytest.approx(loss, rel=1e-4)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('share, limited', [(2.0, True), (0.5, True), (0.5, False)])
@pytest.mark.parametrize('e, edge', [(0.3, 0.95), (0.3, 0.9999), (0.3, 1.0 - 1e-9), (0.9, 0.3)])
def test_a_gas_that_needs_power_only_near_apoapsis_has_its_mean_power(e, edge, share, limited):
    """The mean power counts the part of the orbit where the heat of the gas falls short.

    The need is ``x - x0`` J/kg at the separation x, and 0 at ``edge`` of the way from periapsis to
    apoapsis. The lift stays below the heat of the gas there. The power at hand is ``share`` of
    the one that the flow needs at apoapsis, so for 0.5 the limit acts around apoapsis.
    """
    flow, x0 = 3.0, 1.0 - e + 2.0 * e * edge
    largest = 2.0 * e * (1.0 - edge)  # need at apoapsis

    def budget_at(x):
        need = x - x0
        limit = share * flow * largest / need if need > 0.0 else math.inf
        parts = dict(need_J_kg=need, lift_J_kg=need + 3.0, kinetic_J_kg=1.0, heat_J_kg=4.0)
        rates = dict(rate_limit_kg_s=limit, rate_interior_kg_s=limit)
        return UNIT_NEED | parts | rates

    budget = en.orbit_budget(budget_at, flow, e, limited=limited)
    # With E = pi - y: x = 1 + e cos y, and the need is 2 e (sin^2(back / 2) - sin^2(y / 2)).
    back, held = (
        2.0 * math.asin(math.sqrt(part * (1.0 - edge))) for part in (1.0, max(1.0 - share, 0.0))
    )
    node, weight = np.polynomial.legendre.leggauss(40)
    ends = np.array([[0.0, held], [held, back]])
    y = ends[:, :1] + np.diff(ends) * 0.5 * (1.0 + node)
    time = np.diff(ends) * 0.5 * weight * (1.0 + e * np.cos(y)) / math.pi
    need = 2.0 * e * np.sin(0.5 * (back + y)) * np.sin(0.5 * (back - y))
    power = flow * np.sum(time * (np.minimum(need, share * largest) if limited else need))
    assert budget['power_needed_W'] == pytest.approx(power, rel=1e-5, abs=0.0) and power > 0.0
    lost = np.sum(time[0] * (1.0 - share * largest / need[0]))  # part of the flow, 0 if idle
    limit = flow * (share if held == 0.0 else 1.0 - lost)
    assert budget['rate_limit_kg_s'] == pytest.approx(limit, rel=1e-5)


@pytest.mark.physics_invariant
@pytest.mark.filterwarnings('error')
def test_a_very_short_part_without_a_limit_gives_no_warning():
    """The lift passes the heat 1e-9 before the gas needs power, so the limit there is infinite.

    The steps of the integral over this part are below round-off, and 0 times infinity is not a
    number. The limit holds the flow of 2 kg/s at 1 kg/s beyond x = 1. The planet is
    there for the part 1/2 + e / pi of the time.
    """

    def budget_at(x):
        limit = 1.0 if x >= 1.0 else math.inf
        lift = 2.0 if x >= 1.0 - 1e-9 else 1.0
        parts = dict(need_J_kg=float(x >= 1.0), lift_J_kg=lift, heat_J_kg=1.5, L_star_W=1.0)
        return parts | dict(L_int_W=0.0, rate_limit_kg_s=limit, rate_interior_kg_s=0.0)

    budget = en.orbit_budget(budget_at, 2.0, 0.5)
    held = 0.5 + 0.5 / math.pi
    assert budget['need_J_kg'] == pytest.approx(held, rel=1e-9)
    assert budget['rate_limit_kg_s'] == pytest.approx(2.0 - held, rel=1e-9)
    assert budget['power_needed_W'] == pytest.approx(held, rel=1e-9)


@pytest.mark.parametrize(
    'flow, e', [(1.0, 1.0), (1.0, -0.1), (1.0, math.nan), (-1.0, 0.5), (math.nan, 0.5)]
)
def test_an_open_orbit_or_a_negative_flow_is_refused(flow, e):
    """The mean needs a closed orbit and a flow of 0 or more, and a NaN is refused too."""

    def budget_at(x):
        return UNIT_NEED | dict(rate_limit_kg_s=1.0 / x**2, rate_interior_kg_s=0.0)

    with pytest.raises(ValueError, match='eccentricity below 1 and a flow of at least 0'):
        en.orbit_budget(budget_at, flow, e)


@pytest.mark.physics_invariant
def test_a_limit_above_the_gas_flow_reports_its_value_at_apoapsis():
    """With much starlight the limit lowers no phase, and the smallest one of the orbit is reported."""
    inp = _state(e=0.3, F_bol=1e9)
    res = dispatch(inp)
    wind, budget = res.diagnostics['bolometric'], res.diagnostics['power']['boiloff']
    far = _at_distance(inp, 1.3 * inp.a)
    law, _ = _balance(far, wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])
    assert budget['rate_limit_kg_s'] == pytest.approx(law, rel=1e-6)
    assert wind['rate_kg_s'] == wind['rate_gas_kg_s'] < 0.5 * law


@pytest.mark.physics_invariant
def test_a_circular_orbit_takes_the_limit_itself():
    """Without eccentricity the rate and its limit are the ones of 1 budget, bit for bit."""
    inp = _state(a=TIDE)
    res = dispatch(inp)
    wind = res.diagnostics['bolometric']
    budget = en.outflow_limit(
        M_p=inp.M_p,
        R_p=inp.R_p,
        r_hill=inp.a * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0),
        r_photo=res.diagnostics['nozzle']['r_launch'],
        F_bol=inp.F_bol,
        F_int=inp.F_int,
        profile=inp.profile,
        T_surf=inp.profile.T[0],
        T_out=wind['T_wind'],
        c_s=wind['c_s'],
    )
    assert wind['rate_kg_s'] == budget['rate_limit_kg_s'] < wind['rate_gas_kg_s']
    powers = dict(power_needed_W=wind['rate_kg_s'] * budget['need_J_kg'])
    powers['power_available_W'] = budget['L_star_W'] + budget['L_int_W']
    assert res.diagnostics['power']['boiloff'] == budget | powers


def _in_time(inp, steps=3600):
    """The planet on a circular orbit at its separation at each of ``steps`` equal time steps.

    Newton's method solves Kepler's equation M = E - e sin E for the eccentric anomaly E.
    """
    M = (np.arange(steps) + 0.5) * 2.0 * math.pi / steps
    E = M + inp.e * np.sin(M)
    for _ in range(30):
        E -= (E - inp.e * np.sin(E) - M) / (1.0 - inp.e * np.cos(E))
    np.testing.assert_allclose(E - inp.e * np.sin(E), M, atol=1e-12)
    return [_at_distance(inp, inp.a * (1.0 - inp.e * math.cos(x))) for x in E]


# Eccentric orbits: the heat of the gas pays on a part of the phases, or on all of them; L1 is
# open on a part of the orbit; L1 is closed.
MIXED = LOBE | dict(e=0.1, a=0.0065 * au2m / 0.9, T_base=4000.0, F_bol=2e4, F_int=1.0)
FREE = LOBE | dict(e=0.02, a=0.006 * au2m, T_base=4000.0)
PARTIAL = dict(
    M_p=3 * Me, R_p=1.8 * Re, a=0.07 * au2m, e=0.3, F_xuv=0.0, F_bol=100.0, F_int=0.01
)
CLOSED = dict(a=au2m, e=0.2)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, held, ratio',
    [
        (MIXED, True, 0.570272),
        (PARTIAL, True, 1.0),
        (FREE, False, 0.0),
        (CLOSED, False, 0.0),
    ],
    ids=['heat pays at periapsis', 'open near periapsis', 'heat pays everywhere', 'closed'],
)
def test_the_reported_nozzle_budget_covers_the_phases_that_lose_gas(state, held, ratio):
    """Rates and powers of the budget count the phases that lose gas, each with its own first law.

    Where the limit acts, the reported limit is the mean of the smaller of gas flow and limit,
    the rate itself. A phase whose heat pays for everything needs no power, and its power pays for
    no other phase, so ``ratio``, the power needed over the one there, can be below 1 although the
    limit acts. No limit exists where no phase needs power, and without a transfer the
    smallest limit is left. Reference: a circular orbit at the distance of each phase.
    """
    # With this threshold there is no boil-off, so L1 has the whole orbit.
    alone, free = (DispatchSettings(lambda_crit=1e-9, power_limit=on) for on in (True, False))
    inp = _state(settings=alone, **state)
    res, off = dispatch(inp), dispatch(dataclasses.replace(inp, settings=free))
    noz, budget = res.diagnostics['nozzle'], res.diagnostics['power']['nozzle']
    w, circles = _phases(inp)
    free = [
        dispatch(dataclasses.replace(c, settings=OFF)).diagnostics['nozzle'] for c in circles
    ]
    gas = np.array([x['rate_full_orbit_kg_s'] for x in free])
    is_open = np.array([x['applicable'] for x in free])
    for name, light in (('rate_limit_kg_s', 1.0), ('rate_interior_kg_s', 0.0)):
        law, need = np.array(
            [
                _balance(c, noz['T_K'], F_bol=light * c.F_bol, r_photo=noz['r_launch'])
                for c in circles
            ]
        ).T
        limit = np.where(need > 0.0, law, np.inf)
        acts = np.any(is_open & (limit < gas))
        phase_loss = is_open * np.minimum(gas, limit)
        lost = np.average(phase_loss, weights=w)
        expected = lost if acts else np.inf if is_open.any() else limit.min()
        assert budget[name] == pytest.approx(expected, rel=1e-6)
        if name == 'rate_limit_kg_s':
            assert acts == held
            if held:
                assert noz['rate_kg_s'] == pytest.approx(lost, rel=1e-6)
            power, flow = law * need, phase_loss
    counted = w * is_open if is_open.any() else w
    needed = np.average(flow * np.maximum(need, 0.0), weights=counted)
    assert budget['power_needed_W'] == pytest.approx(needed, rel=1e-6)
    has = budget['power_available_W']
    assert has == pytest.approx(np.average(power, weights=counted), rel=1e-6)
    assert budget['power_needed_W'] / has == pytest.approx(ratio, rel=1e-3)
    same = _without_flow(budget)
    assert _without_flow(off.diagnostics['power']['nozzle']) == pytest.approx(same, rel=1e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, ratio, above',
    [
        (PARTIAL, 6.046, 6.016),
        (MIXED | dict(T_base=3800.0, F_bol=1e6), 0.6505, 1.213),
        (BARE | dict(e=0.6, a=0.08 * au2m, F_bol=8e6), 0.47443, 1.1385),
    ],
    ids=['L1 near periapsis', 'L1 on the whole orbit', 'boil-off'],
)
def test_the_power_ratio_follows_a_direct_sum_over_time(state, ratio, above):
    """Without the limit the powers are the means over equal steps in time of the open part.

    Reference: circular orbits at the distances of 600 steps from Kepler's equation. The last 2
    losses are too fast on a part of the orbit only, and their ratio is below 1. Then the rate is
    still ``above`` times the reported limit, and with the limit on ``power_limited`` is set.
    """
    held = _state(**state)
    inp = dataclasses.replace(
        held, settings=dataclasses.replace(held.settings, power_limit=False)
    )
    res = dispatch(inp)
    name = HELD[res.rate_branch]
    budget = res.diagnostics['power'][name]
    steps = [dispatch(circle).diagnostics for circle in _in_time(inp, 1200)[:600]]
    losing = [d for d in steps if name == 'boiloff' or d['nozzle']['applicable']]
    for key in ('power_needed_W', 'power_available_W'):
        mean = np.mean([d['power'][name][key] for d in losing])
        assert budget[key] == pytest.approx(mean, rel=5e-3), key
    got = budget['power_needed_W'] / budget['power_available_W']
    assert got == pytest.approx(ratio, rel=1e-3)
    assert res.mdot / budget['rate_limit_kg_s'] == pytest.approx(above, rel=1e-3)
    assert dispatch(held).flags['power_limited'] is True


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', [MIXED, STEAM_L1, FREE], ids=['mixed', 'partial', 'free'])
def test_a_transfer_above_the_flow_of_its_phases_stops_the_run(state):
    """The rate of the transfer is checked against its own phases, also without a limit.

    With this threshold there is no boil-off, so L1 has the whole orbit.
    """
    alone = DispatchSettings(lambda_crit=1e-9)
    assert dispatch(_state(settings=alone, **state)).rate_branch == 'roche_overflow'

    def faulty(*args, **options):
        full, noz = nozzle_candidate(*args, **options)
        noz['rate_applicable_kg_s'] *= 1.05
        return full, noz

    with (
        mock.patch.object(dispatcher.nz, 'nozzle_candidate', faulty),
        pytest.raises(RuntimeError, match='star and interior'),
    ):
        dispatch(_state(settings=alone, **state))


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', [MIXED, PARTIAL, LOBE], ids=['mixed', 'partial', 'circular'])
def test_a_transfer_without_its_limit_stops_the_run(state):
    """Each phase counts with at most the gas that its own power pays for.

    Here the transfer ignores the limit. Its rate then agrees with the sum of its own flows, so
    only the limit of each phase shows the fault.
    """

    def faulty(*args, **options):
        return nozzle_candidate(*args, **options | {'rate_limit': None})

    with (
        mock.patch.object(dispatcher.nz, 'nozzle_candidate', faulty),
        pytest.raises(RuntimeError, match='star and interior'),
    ):
        dispatch(_state(**state))


# 4 boil-off states without the tide of the star.
NO_TIDE = dict(M_star=Ms, R_p=1.5 * Re, T_base=1500.0, F_int=1.0)
NO_TIDE |= dict(settings=DispatchSettings(tidal=False))


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, rate, branch',
    [
        ({}, 6451606200110.22, 'boiloff'),
        (dict(a=TIDE), 21697600744884.594, 'roche_overflow'),
        (dict(a=TIDE, e=0.81), 62336806241869.34, 'roche_overflow'),
        (NO_TIDE | dict(a=0.006 * au2m), 1834504482366.5535, 'boiloff'),
        (NO_TIDE | dict(a=au2m), 1834504482366.5535, 'boiloff'),
        (NO_TIDE | dict(a=0.006 * au2m, e=0.2), 1834504482366.5535, 'boiloff'),
        (NO_TIDE | dict(a=au2m, e=0.2), 1834504482366.5535, 'boiloff'),
        (MIXED, 22776278828127.64, 'roche_overflow'),
        (PARTIAL, 1061292883.0871459, 'roche_overflow'),
    ],
)
def test_the_rates_of_known_planets_stay(state, rate, branch):
    """Rates [kg/s] of 5 boil-off and 4 L1 states, circular and eccentric, to 1e-12.

    The numbers come from this code. They show a change of a rate; the closed forms of
    the other tests show if a rate is right.
    """
    res = dispatch(_state(**state))
    assert res.mdot == pytest.approx(rate, rel=1e-12, abs=0.0)
    assert res.rate_branch == branch


@pytest.mark.physics_invariant
def test_the_fluid_test_at_l1_uses_the_limited_flow():
    """A nozzle with little power has thin gas at L1, so it is no fluid there.

    The density at L1 is the dispatched rate over speed, area and particle mass. With
    1e10 times less power the mean free path passes the width of the nozzle, and the
    nozzle closes.
    """
    lit = dispatch(_state(**LOBE))
    noz = lit.diagnostics['nozzle']
    n_l1 = lit.mdot / (noz['v_th'] * noz['area_m2'] * noz['mu_kg'])
    assert noz['n_L1_m3'] == pytest.approx(n_l1, rel=1e-9)
    dim = dispatch(_state(**LOBE | dict(F_bol=5e-6, F_int=1e-7))).diagnostics['nozzle']
    assert dim['kn_L1'] == pytest.approx(1e10 * noz['kn_L1'], rel=1e-6)
    assert dim['kn_L1'] > 1.0 and dim['applicable'] is False
    for planet, F_bol in ((LOBE, 0.0), ({}, 1e-320)):  # the second one overflows
        dark = dispatch(_state(**planet | dict(F_bol=F_bol, F_int=0.0))).diagnostics['nozzle']
        assert (dark['kn_L1'], dark['rate_kg_s'], dark['applicable']) == (math.inf, 0.0, False)
    open_ = dispatch(_state(settings=OFF, **LOBE | dict(F_bol=0.0, F_int=0.0)))
    assert open_.rate_branch == 'roche_overflow' and open_.diagnostics['nozzle']['kn_L1'] < 1.0


@pytest.mark.physics_invariant
def test_a_dispatched_limit_takes_the_heat_capacity_and_the_surface_temperature():
    """The limit of a column with its own cp and a hotter surface, against its enthalpy.

    With cp = 9000 + 2 T [J/kg/K] the enthalpy is 9000 T + T^2. Without this cp the
    limit differs by over 5 percent, and without the hotter surface by over 5 too.
    """
    inp = _state(T_surf=3300.0)
    inp.profile.cp = 9000.0 + 2.0 * inp.profile.T
    res = dispatch(inp)
    T_out = res.diagnostics['bolometric']['T_wind']

    def enthalpy(T):
        return 9000.0 * T + T**2

    cp_skin = 9000.0 + 2.0 * 3000.0  # the lowest level holds its cp down to the surface
    cp_top = 9000.0 + 2.0 * 700.0  # and the top level up to the outflow
    heat = enthalpy(3000.0) - enthalpy(700.0) + 300.0 * cp_skin + (700.0 - T_out) * cp_top
    limit, _ = _balance(inp, T_out, heat=heat)
    assert res.rate_branch == 'boiloff' and res.mdot == pytest.approx(limit, rel=1e-6)
    assert abs(dispatch(_state(T_surf=3300.0)).mdot / limit - 1.0) > 0.05
    inp.T_surf = None
    assert dispatch(inp).mdot < 0.95 * limit


@pytest.mark.parametrize(
    'bad',
    [
        *({'M_p': math.nan}, {'R_p': 0.0}, {'r_hill': -Re}, {'T_out': math.inf}),
        *({'F_bol': -1.0}, {'F_int': math.nan}, {'F_bol': math.inf}),
    ],
    ids=lambda bad: next(iter(bad)),
)
def test_the_limit_refuses_an_input_outside_its_range(bad):
    """Used on its own, the limit names the input that is no physical value."""
    args = dict(M_p=Me, R_p=Re, r_hill=9.0 * Re, r_photo=3.0 * Re, F_bol=1e5, F_int=50.0)
    args |= dict(profile=_gas([3e3, 2e3, 1e3]), T_surf=3e3, T_out=1e3, c_s=2e3)
    assert 0.0 < en.outflow_limit(**args)['rate_limit_kg_s'] < math.inf
    name = next(iter(bad))
    bound = 'finite and >= 0' if name in ('F_bol', 'F_int') else 'positive and finite'
    with pytest.raises(ValueError, match=f'{name} must be {bound}'):
        en.outflow_limit(**args | bad)


@pytest.mark.physics_invariant
def test_the_residual_wind_stops_at_the_smaller_of_its_2_caps():
    """An admitted residual wind keeps its own cap, and the power at hand can be lower.

    Gas that starts as cold as the outflow gives off no heat, so the speed of the gas
    comes on top of the lift. Without starlight the power at hand is then below the
    luminosity cap, and the flag names the cap that holds, also on an eccentric orbit.
    The rate is the mean over the orbit of the smaller of this cap and the energy balance.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    hot = dispatch(_state(settings=settings))
    assert hot.flags['luminosity_capped'] is True and 'power_limited' not in hot.flags
    for e in (0.0, 0.3):
        inp = _state(settings=settings, T_surf=700.0 / 2**0.25, F_bol=0.0, e=e)
        cold = dispatch(inp)
        wind = cold.diagnostics['bolometric']
        assert cold.flags['bolometric_residual'] is True
        assert cold.flags['power_limited'] is True and 'luminosity_capped' not in cold.flags
        cap = wind['mdot_luminosity']
        assert wind['binding_cap'] == 'power' and cold.mdot < 0.99 * cap
        r_photo = cold.diagnostics['nozzle']['r_launch']
        loss, _ = _mean_loss(inp, cap, T_out=wind['T_wind'], r_photo=r_photo, heat=0.0)
        assert cold.mdot == pytest.approx(loss, rel=1e-4)


@pytest.mark.parametrize(
    'name, value',
    [('T_surf', v) for v in (0.0, -5.0, math.nan, math.inf)]
    + [(flux, v) for flux in ('F_bol', 'F_int') for v in (-1.0, math.nan, math.inf)],
)
def test_a_temperature_or_flux_outside_its_range_is_refused(name, value):
    """A NaN would turn the limit into NaN and compare false, so the input is refused."""
    for check in (EscapeInputs.validate, dispatch):
        with pytest.raises(ValueError, match=f'{name} must be (positive and|finite)'):
            check(_state(**{name: value}))
    assert dispatch(_state(T_surf=3000.0)).mdot > 0.0


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [0.0, 0.5, 0.85])
@pytest.mark.parametrize('residual', [False, True], ids=['boil-off', 'residual'])
def test_numbers_in_single_precision_change_no_rate(e, residual):
    """Inputs that single precision holds exactly give the same rate as in double precision.

    The product of 2 masses in kg is above the largest number of single precision, 3.4e38. The
    states take boil-off, L1, or both on parts of the orbit, and a capped residual wind.
    """
    settings = DispatchSettings()
    if residual:
        settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    names = 'M_p R_p M_star a e T_eq F_xuv F_bol F_int kappa_photo T_surf'.split()
    for state in (STEAM, BRIGHT, WEAK_LIGHT, LOBE):
        inp = _state(**state | dict(e=e, F_bol=5e4, T_surf=1500.0, settings=settings))
        single = {name: np.float32(getattr(inp, name)) for name in names}
        double = {name: float(value) for name, value in single.items()}
        short, full = (dispatch(dataclasses.replace(inp, **x)) for x in (single, double))
        assert short.mdot == full.mdot > 0.0 and type(short.mdot) is float
        assert short.flags == full.flags


@pytest.mark.parametrize('value', [0, 1, 'false', None, math.nan])
def test_the_switch_takes_only_a_bool(value):
    """A text such as 'false' counts as true in Python and would leave the limit on."""
    with pytest.raises(ValueError, match='power_limit must be True or False'):
        DispatchSettings(power_limit=value).validate()
    assert DispatchSettings().power_limit is True


@pytest.mark.physics_invariant
def test_a_rate_above_the_power_stops_the_run():
    """The final check refuses a rate above its ceiling or a NaN and lets round-off pass."""
    limit = dispatch(_state()).diagnostics['power']['boiloff']['rate_limit_kg_s']
    en.check_rate(limit * (1.0 + 1e-12), limit)
    en.check_rate(1e30, math.inf)
    en.check_rate(0.0, 0.0)
    refused = [(1.001 * limit, limit), (0.5 * limit, math.nan), (math.nan, limit)]
    for rate, ceiling in [*refused, (1e-300, 0.0), (5e-324, 0.0)]:
        with pytest.raises(RuntimeError, match='star and interior give'):
            en.check_rate(rate, ceiling)


def test_each_limited_rate_meets_the_final_check(monkeypatch):
    """``dispatch`` hands its rate and the ceiling of the outflows that leave to ``check_rate``."""
    seen = []
    monkeypatch.setattr(en, 'check_rate', lambda *given: seen.append(given))
    for state, name in (({}, 'boiloff'), (LOBE, 'nozzle'), (STEAM, 'boiloff')):
        res = dispatch(_state(**state))
        limit = res.diagnostics['power'][name]['rate_limit_kg_s']
        assert seen == [(res.mdot, pytest.approx(limit, rel=1e-12))]
        seen.clear()
    dispatch(_state(settings=OFF))
    dispatch(_state(a=au2m, T_eq=300.0, T_base=300.0, F_xuv=100.0))  # the XUV wind wins
    assert not seen
