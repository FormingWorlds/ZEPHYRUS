"""Tests for ``src/zephyrus/energy.py`` and its use in the dispatcher.

Invariants checked here:

- Energy: the gas that boil-off or the L1 nozzle removes needs no more power
  than the starlight on the reached disc and the interior give.
- The reference value is built in this file from the first law alone, with the
  reach of the gas from the roots of its cubic, so it shares no line with the
  source.
- Tang et al. (2024): the starlight limit follows the loss rate of their
  bolometric-limited run.
- Bounds: the disc of the starlight lies between the surface, the photosphere and
  the Hill radius; the limit never raises a rate and never changes other branches.
- With ``bolometric_limit`` off, both rates are the ones that the gas alone sets.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from zephyrus import energy as en
from zephyrus.constants import G, amu, kb
from zephyrus.dispatcher import DispatchSettings, EscapeInputs, dispatch
from zephyrus.hydrodynamic import k_tide
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

AU = 1.496e11  # m
MU_H2 = 2.016 * amu  # kg
OFF = DispatchSettings(bolometric_limit=False)
DARK = 1e-10  # W/m2, the smallest flux that PROTEUS passes on; the dispatcher refuses 0
# A heavy planet close to its star, whose gas crosses L1; it is too heavy to boil off.
LOBE = dict(M_p=3.0 * Me, R_p=1.4 * Re, a=0.008 * AU)


def _column(M_p, R_p, T_surf, T_top, p_surf=1e8, p_top=1.0, n=160):
    """Hydrogen column: dry adiabat from the surface to ``T_top``, isothermal above.

    It stops where the hydrostatic radius would pass 200 surface radii.
    """
    lnp = np.linspace(math.log(p_surf), math.log(p_top), n)
    T = np.maximum(T_surf * np.exp((lnp - lnp[0]) / 3.5), T_top)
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
        a=0.05 * AU,
        e=0.0,
        T_eq=T_eq,
        F_xuv=1.0,
        F_bol=5e4,
        F_int=1e3,
        kappa_photo=0.01,
        profile=_column(M_p, R_p, T_base, T_eq),
    )
    return EscapeInputs(**(defaults | kw))


def _first_law(inp, T_out, m, heat=None, disc=None, F_bol=None):
    """Limit on the rate [kg/s] and need [J/kg] from the first law, built from scratch.

    One kg rests at the surface and leaves the Hill radius at the sound speed.
    Its heat pays the lift to the radius y R_p, the root of the cubic
    ``h y^3 / 2 + (H R_p / G M - 1 - h / 2) y + 1`` with ``h = (R_p / r_H)^3``.
    ``heat`` [J/kg], ``disc`` [m] and ``F_bol`` [W/m2] replace the right values.
    """
    r_hill = inp.a * (1.0 - inp.e) * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
    well, x = G * inp.M_p / inp.R_p, inp.R_p / r_hill
    if heat is None:
        heat = 3.5 * kb / m * (inp.profile.T[0] - T_out)
    need = well * (1.0 - 1.5 * x + 0.5 * x**3) + 0.5 * kb * T_out / m - heat
    if disc is None:
        roots = np.roots([0.5 * x**3, 0.0, heat / well - 1.0 - 0.5 * x**3, 1.0])
        reach = min(z.real for z in roots if abs(z.imag) < 1e-9 and z.real > 1.0 - 1e-6)
        disc = min(reach * inp.R_p, r_hill)
    F_bol = inp.F_bol if F_bol is None else F_bol
    power = math.pi * disc**2 * F_bol + 4.0 * math.pi * inp.R_p**2 * inp.F_int
    return power / need, need


@pytest.mark.physics_invariant
def test_boiloff_stops_at_the_power_of_star_and_interior():
    """Boil-off that asks for more power than there is runs at the energy limit.

    The Parker rate of this planet needs over 10 times the power of star and
    interior, so the dispatched rate must equal the first-law limit instead.
    """
    inp = _state()
    res = dispatch(inp)
    assert res.rate_branch == 'boiloff'
    wind = res.diagnostics['bolometric']
    limit, need = _first_law(inp, wind['T_wind'], MU_H2)
    assert need > 0.0
    assert min(wind['mdot_parker'], wind['mdot_bondi']) > 10.0 * limit
    assert res.mdot == pytest.approx(limit, rel=1e-6, abs=0.0)


@pytest.mark.physics_invariant
def test_nozzle_stops_at_the_power_of_star_and_interior():
    """Transfer through L1 that asks for more power than there is runs at the limit.

    This planet is too heavy to boil off (its restricted Jeans parameter is 29),
    but on its close orbit the gas crosses L1 at over 10 times the first-law
    limit at the launch temperature.
    """
    inp = _state(**LOBE)
    res = dispatch(inp)
    assert res.rate_branch == 'roche_overflow'
    noz = res.diagnostics['nozzle']
    limit, need = _first_law(inp, noz['T_K'], MU_H2)
    assert need > 0.0
    assert noz['rate_applicable_kg_s'] > 10.0 * limit
    assert res.mdot == pytest.approx(limit, rel=1e-6, abs=0.0)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_rate_is_the_smaller_of_gas_flow_and_first_law(validation_plot):
    """Both branches follow the closed form over 8 decades of starlight.

    Physical scenario: a hydrogen planet that boils off and one that overflows
    its Roche lobe, both with cp = 7/2 k/m at every level. Only the bolometric flux
    changes: at low flux the interior pays, at medium flux the star, and at high
    flux the gas alone sets the rate. Reference: the first law of a steady stream
    with the potential of Erkaev et al. (2007, Eqs. 14 and 17), to 1e-6.
    Discrimination, where the star pays: a disc of the Hill radius or of the
    surface, a quarter of the flux, and a gas that keeps its heat all miss by over
    5 percent.
    """
    flux, lines = np.logspace(0.0, 8.0, 17), []
    for state in ({}, LOBE):
        rates, laws, free = [], [], None
        for F_bol in flux:
            inp = _state(F_bol=F_bol, **state)
            res, off = dispatch(inp), dispatch(_state(F_bol=F_bol, settings=OFF, **state))
            assert (
                res.rate_branch == off.rate_branch == ('roche_overflow' if state else 'boiloff')
            )
            wind, noz = res.diagnostics['bolometric'], res.diagnostics['nozzle']
            T_out = noz['T_K'] if state else wind['T_wind']
            law, _ = _first_law(inp, T_out, MU_H2)
            free = noz['rate_applicable_kg_s'] if state else off.mdot
            assert off.mdot == pytest.approx(free, rel=1e-12)
            assert res.mdot == pytest.approx(min(law, free), rel=1e-6)
            assert res.flags.get('energy_limited', False) == (law < free)
            rates.append(res.mdot)
            laws.append(law)
        # The scan meets all 3 cases: interior alone, star, no limit.
        assert laws[0] == pytest.approx(_first_law(inp, T_out, MU_H2, F_bol=0.0)[0], rel=1e-2)
        assert laws[-1] > 10.0 * free
        # Where the star gives 10 times the interior, each wrong rule misses.
        inp = _state(F_bol=flux[np.searchsorted(laws, 11.0 * laws[0])], **state)
        right = _first_law(inp, T_out, MU_H2)[0]
        assert right < free
        r_hill = inp.a * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
        for wrong in (
            {'disc': r_hill},
            {'disc': inp.R_p},
            {'heat': 0.0},
            {'F_bol': inp.F_bol / 4},
        ):
            assert abs(_first_law(inp, T_out, MU_H2, **wrong)[0] / right - 1.0) > 0.05, wrong
        lines.append((rates, laws, free))

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 5))
        for (rates, laws, free), name in zip(lines, ('Boil-off', 'L1')):
            (line,) = ax.loglog(flux, laws, '-', label=f'{name}, first law')
            ax.axhline(free, ls='--', color=line.get_color(), label=f'{name}, gas alone')
            ax.loglog(flux, rates, 'o', color=line.get_color(), label=f'{name}, code')
        ax.set_xlabel(r'Bolometric flux of the star $F_\mathrm{bol}$ [W m$^{-2}$]')
        ax.set_ylabel(r'Mass-loss rate [kg s$^{-1}$]')
        ax.minorticks_off()
        ax.set_ylim(
            0.3 * min(min(line[1]) for line in lines), 30 * max(line[2] for line in lines)
        )
        fig.legend(loc='outside upper center', ncols=2, fontsize=9)
        return fig

    validation_plot(figure, 'energy_limit_closed_form')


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
def test_the_starlight_limit_follows_the_run_of_tang_2024(validation_plot):
    """The limit without interior heat gives the bolometric-limited rate of Tang et al.

    Physical scenario: a core of 3.6 Earth masses with a H/He envelope of 1.3 to 4.7
    percent, at 100 times the flux of the Earth (Tang et al. 2024, Figs. 5 and 7).
    The energy per kg of gas is the ratio of 2 curves of their run without a limit.
    It fixes the height that the gas reaches with its own heat, the radius of the
    disc. Reference: the mass-loss rate of their bolometric-limited run at the same
    gas fraction, within 12 percent. Discrimination: the larger disc at an optical
    depth of 10 of their Fig. 5 and the rate without a limit both miss.
    """
    fig = _tang_figures()
    F_bol, R_p, T_out = 100.0 * 1361.0, 1.5 * Re, (100.0 * 1361.0 / 4 / 5.670374e-8) ** 0.25
    mu, cp = 2.35 * amu, 1.0e4
    need = fig['need_total'] * 1e-7 / (fig['mdot_free'] * 1e-3)  # J/kg
    order = np.argsort(fig['fraction_bol'])
    log_rate = np.interp(
        np.log(fig['fraction_free']),
        np.log(fig['fraction_bol'][order]),
        np.log(fig['mdot_bol'][order] * 1e-3),
    )
    tang, limits = np.exp(log_rate), []
    for f_gas, e in zip(fig['fraction_free'], need):
        M_p = 3.6 * Me / (1.0 - f_gas)
        heat = G * M_p / R_p - e
        levels = np.linspace(1.0, 0.5, 5)
        column = Profile(
            p=1e8 * levels,
            r=R_p / levels,
            T=np.linspace(T_out + heat / cp, T_out, 5),
            vmr={},
            mmw=np.full(5, mu),
            cp=np.full(5, cp),
        )
        budget = en.outflow_limit(
            M_p,
            R_p,
            r_hill=1e12,
            r_photo=1e12,
            F_bol=F_bol,
            F_int=0.0,
            profile=column,
            T_surf=T_out + heat / cp,
            T_out=T_out,
            c_s=math.sqrt(kb * T_out / mu),
            tidal=False,
        )
        assert budget['R_starlight'] == pytest.approx(G * M_p / e, rel=1e-9)
        limits.append(budget['rate_limit_kg_s'])
    np.testing.assert_allclose(limits, tang, rtol=0.12)
    depth_10 = fig['L_bol'] * 1e-7 / need
    free = fig['mdot_free'] * 1e-3
    assert np.all(depth_10 / tang > 1.15) and np.all(free / tang > 1.5)

    def figure():
        import matplotlib.pyplot as plt

        gas = 100.0 * fig['fraction_free']
        fig_, ax = plt.subplots(figsize=(6.4, 5))
        ax.semilogy(gas, tang, '-', label='Tang et al. (2024), star limit')
        ax.semilogy(gas, depth_10, '--', label='Disc at optical depth 10')
        ax.semilogy(gas, free, ':', label='Tang et al. (2024), no limit')
        ax.semilogy(gas, limits, 'o', label='ZEPHYRUS, starlight only')
        ax.set_xlabel('Gas in the envelope [% of the planet mass]')
        ax.set_ylabel(r'Mass-loss rate [kg s$^{-1}$]')
        ax.minorticks_off()
        ax.set_ylim(2e12, 2e16)
        fig_.legend(loc='outside upper center', ncols=2, fontsize=9)
        return fig_

    validation_plot(figure, 'energy_limit_tang2024')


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


def _gas(T, cp=None, mmw=MU_H2):
    """Column of the levels T [K] with heat capacity cp [J/kg/K], for the heat of the gas."""
    n = len(T)
    p, r = np.logspace(7, 3, n), Re * np.linspace(1.0, 2.0, n)
    return Profile(p=p, r=r, T=np.array(T), vmr={}, mmw=np.full(n, mmw), cp=cp)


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
    diatomic = en.gas_heat(_gas(T), 3000.0, 1000.0)
    assert diatomic == pytest.approx(3.5 * kb / MU_H2 * 2000.0, rel=1e-12)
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
    inp = _state(3.0 * Me, 1.5 * Re, a=0.0065 * AU)
    res = dispatch(inp)
    budget = res.diagnostics['energy']['nozzle']
    r_photo = res.diagnostics['nozzle']['r_launch']
    assert budget['R_starlight'] == pytest.approx(r_photo, rel=1e-12)
    T_out = res.diagnostics['nozzle']['T_K']
    limit, _ = _first_law(inp, T_out, MU_H2, disc=r_photo)
    assert budget['rate_limit_kg_s'] == pytest.approx(limit, rel=1e-9)
    assert _first_law(inp, T_out, MU_H2)[0] > 1.01 * limit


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
    budget = bare.diagnostics['energy']['boiloff']
    assert budget['lift_J_kg'] == pytest.approx(G * inp.M_p / inp.R_p, rel=1e-12)
    heat = 3.5 * kb / MU_H2 * (3000.0 - wind['T_wind'])
    disc = 1.0 / (1.0 / inp.R_p - heat / (G * inp.M_p))
    assert budget['R_starlight'] == pytest.approx(disc, rel=1e-9)
    assert bare.mdot == pytest.approx(budget['rate_limit_kg_s'], rel=1e-12)
    assert bare.mdot < 0.97 * tidal.mdot


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', [{}, LOBE], ids=['boil-off', 'L1'])
def test_the_rate_is_continuous_where_the_limit_begins(state):
    """At the flux where the star pays for exactly the gas flow, the rate has no jump."""
    off = dispatch(_state(settings=OFF, **state))
    energy = off.diagnostics['energy']['nozzle' if state else 'boiloff']
    F_edge = (off.mdot * energy['need_J_kg'] - energy['L_int_W']) / (
        math.pi * energy['R_starlight'] ** 2
    )
    held = dispatch(_state(F_bol=F_edge * (1.0 - 1e-7), **state))
    free = dispatch(_state(F_bol=F_edge * (1.0 + 1e-7), **state))
    assert held.flags.get('energy_limited') is True and 'energy_limited' not in free.flags
    assert held.mdot == pytest.approx(off.mdot, rel=2e-7) and held.mdot < off.mdot
    assert free.mdot == off.mdot


@pytest.mark.parametrize('state', [{}, LOBE], ids=['boil-off', 'L1'])
def test_the_switch_turns_the_limit_off_and_keeps_the_budget(state):
    """Off, the rate is the one that the gas sets, bit for bit; the budget is still reported."""
    off, on = dispatch(_state(settings=OFF, **state)), dispatch(_state(**state))
    wind, noz = off.diagnostics['bolometric'], off.diagnostics['nozzle']
    gas = noz['rate_applicable_kg_s'] if state else min(wind['mdot_parker'], wind['mdot_bondi'])
    assert off.mdot == gas and off.mdot > 10.0 * on.mdot
    assert 'energy_limited' not in off.flags and on.flags['energy_limited'] is True
    for name in ('boiloff', 'nozzle'):
        assert off.diagnostics['energy'][name] == on.diagnostics['energy'][name]
    held = on.diagnostics['bolometric']['binding_cap']
    assert (held, wind['binding_cap']) == (('parker' if state else 'energy'), 'parker')
    share = {el: rate / on.mdot for el, rate in on.per_species.items()}
    assert share == pytest.approx({el: rate / off.mdot for el, rate in off.per_species.items()})


@pytest.mark.physics_invariant
def test_the_interior_rate_leaves_the_starlight_out():
    """The rate of the interior alone is the limit at zero starlight and scales with F_int."""
    lit, dark = dispatch(_state()), dispatch(_state(F_bol=DARK))
    interior = lit.diagnostics['energy']['boiloff']['rate_interior_kg_s']
    assert 0.0 < interior < 0.1 * lit.mdot
    assert dark.mdot == pytest.approx(interior, rel=1e-12)
    double = dispatch(_state(F_int=2e3)).diagnostics['energy']['boiloff']
    assert double['rate_interior_kg_s'] == pytest.approx(2.0 * interior, rel=1e-12)


@pytest.mark.physics_invariant
def test_a_planet_without_light_and_heat_loses_no_gas_by_these_branches():
    """At zero starlight and zero interior heat the power is 0, and only the XUV wind is left."""
    res = dispatch(_state(F_bol=DARK, F_int=DARK))
    assert res.diagnostics['energy']['boiloff']['rate_limit_kg_s'] < 1.0
    assert res.rate_branch.startswith('hydrodynamic') and 0.0 < res.mdot < 1e10
    still = dispatch(_state(F_bol=DARK, F_int=DARK, F_xuv=0.0))
    assert math.isfinite(still.mdot) and 0.0 <= still.mdot < 1.0


@pytest.mark.physics_invariant
def test_a_warm_nozzle_needs_the_heat_that_the_gas_takes_up():
    """With the nozzle at the wind temperature the gas warms, so the limit falls.

    The starlight then falls on the disc of the surface, because the gas gives off no
    heat on its way.
    """
    inp = _state(settings=DispatchSettings(nozzle_temperature='wind'), **LOBE)
    res = dispatch(inp)
    T_out = res.diagnostics['nozzle']['T_K']
    assert T_out > 3000.0
    limit, _ = _first_law(inp, T_out, MU_H2, disc=inp.R_p)
    m = kb * T_out / res.diagnostics['nozzle']['v_th'] ** 2
    kinetic = 0.5 * kb * T_out * (1.0 / m - 1.0 / MU_H2)
    need = _first_law(inp, T_out, MU_H2, disc=inp.R_p)[1] + kinetic
    budget = res.diagnostics['energy']['nozzle']
    assert budget['need_J_kg'] == pytest.approx(need, rel=1e-9)
    assert budget['R_starlight'] == inp.R_p
    assert budget['rate_limit_kg_s'] < 0.5 * dispatch(_state(**LOBE)).mdot


@pytest.mark.physics_invariant
def test_the_residual_wind_stops_at_the_smaller_of_its_2_caps():
    """An admitted residual wind keeps its own cap, and the power at hand can be lower.

    Gas that starts as cold as the outflow gives off no heat, so the speed of the gas
    comes on top of the lift. Without starlight the power at hand is then below the
    luminosity cap, and the flag names the cap that holds.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    hot = dispatch(_state(settings=settings))
    assert hot.flags['luminosity_capped'] is True and 'energy_limited' not in hot.flags
    cold = dispatch(_state(settings=settings, T_surf=700.0 / 2**0.25, F_bol=DARK))
    wind = cold.diagnostics['bolometric']
    assert cold.flags['bolometric_residual'] is True
    assert cold.flags['energy_limited'] is True and 'luminosity_capped' not in cold.flags
    assert wind['binding_cap'] == 'energy' and cold.mdot < 0.99 * wind['mdot_luminosity']


def test_the_surface_temperature_defaults_to_the_lowest_level():
    """Without ``T_surf`` the gas starts as hot as the lowest level; a hotter surface pays more."""
    default, same, hot = (
        dispatch(_state(**kw)) for kw in ({}, {'T_surf': 3e3}, {'T_surf': 3.5e3})
    )
    assert default.mdot == same.mdot
    assert hot.mdot > 1.1 * same.mdot


@pytest.mark.parametrize(
    'name, value', [('T_surf', v) for v in (0.0, -5.0, math.nan, math.inf)]
)
def test_a_surface_temperature_that_is_no_temperature_is_refused(name, value):
    """A NaN would turn the limit into NaN and compare false, so the input is refused."""
    with pytest.raises(ValueError, match='T_surf must be positive and finite'):
        dispatch(_state(**{name: value}))
    assert dispatch(_state(**{name: 3000.0})).mdot > 0.0


@pytest.mark.parametrize('value', [0, 1, 'on', None, math.nan])
def test_the_switch_takes_only_a_bool(value):
    """The text 'off' is true in Python, so only True and False are accepted."""
    with pytest.raises(ValueError, match='bolometric_limit must be True or False'):
        DispatchSettings(bolometric_limit=value).validate()
    assert DispatchSettings().bolometric_limit is True


@pytest.mark.physics_invariant
def test_a_rate_above_the_power_stops_the_run():
    """The final check refuses a rate above its budget and lets round-off pass."""
    budget = dispatch(_state()).diagnostics['energy']['boiloff']
    limit = budget['rate_limit_kg_s']
    en.check_power(limit * (1.0 + 1e-12), budget)
    with pytest.raises(RuntimeError, match='star and interior give'):
        en.check_power(1.001 * limit, budget)
    en.check_power(1e30, {**budget, 'need_J_kg': -1.0})


def test_the_dispatcher_checks_the_power_of_the_rate_it_returns(monkeypatch):
    """A fault between the limit and the result raises instead of passing on.

    Here the budget loses its starlight after the limit was taken from it. With the
    limit off nothing is checked.
    """
    outflow_limit = en.outflow_limit
    monkeypatch.setattr(
        en, 'outflow_limit', lambda **kw: outflow_limit(**kw) | {'L_star_W': 0.0}
    )
    with pytest.raises(RuntimeError, match='star and interior give'):
        dispatch(_state())
    assert dispatch(_state(settings=OFF)).mdot > 0.0


@pytest.mark.physics_invariant
def test_the_labels_at_the_band_edges_use_the_limited_nozzle_rate():
    """A nozzle without power loses to the XUV wind, also in the reported band labels.

    On the close planet the nozzle wins at both edges of the collisionality band while
    star and interior pay for it. At zero starlight and interior heat the XUV wind wins.
    """
    label = 'counterfactual_labels'
    paid = dispatch(_state(**LOBE)).diagnostics['knudsen'][label]
    unpaid = dispatch(_state(F_bol=DARK, F_int=DARK, **LOBE))
    assert set(paid.values()) == {'roche_overflow'}
    assert unpaid.rate_branch.startswith('hydrodynamic')
    assert set(unpaid.diagnostics['knudsen'][label].values()) == {unpaid.regime}
