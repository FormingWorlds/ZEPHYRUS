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
- An eccentric orbit: boil-off and the L1 nozzle keep to the power of each orbital phase,
  and the reported limit covers the phases on which gas leaves.
- Without the tide of the star the limit depends on the light and not on the distance.
- With ``bolometric_limit`` off, both rates are the ones that the gas alone sets.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import csv
import dataclasses
import math
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann

from zephyrus import dispatcher
from zephyrus import energy as en
from zephyrus.constants import G, amu, au2m, ergpersecondtowatt, kb
from zephyrus.dispatcher import DispatchSettings, EscapeInputs, dispatch
from zephyrus.hydrodynamic import k_tide
from zephyrus.nozzle import nozzle_candidate
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

MU_H2 = 2.016 * amu  # kg
OFF = DispatchSettings(bolometric_limit=False)
# A heavy planet close to its star, whose gas crosses L1; it is too heavy to boil off.
LOBE = dict(M_p=3.0 * Me, R_p=1.4 * Re, a=0.008 * au2m)
# Rate branch and state of the 2 outflows with a limit.
OUTFLOWS = [('boiloff', {}), ('roche_overflow', LOBE)]
HELD = {'boiloff': 'boiloff', 'roche_overflow': 'nozzle'}  # rate branch -> its energy budget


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


def _first_law(inp, T_out, heat=None, disc=None, F_bol=None, r_photo=math.inf):
    """Limit on the rate [kg/s] and need [J/kg] from the first law, built from scratch.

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


def _legend_clear_of_the_axes(fig):
    """The figure, after a check that its legend lies outside all axes."""
    fig.canvas.draw()
    legend = fig.legends[0].get_window_extent()
    assert not any(legend.overlaps(ax.get_window_extent()) for ax in fig.axes)
    return fig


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
    limit, need = _first_law(inp, wind['T_wind'])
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
    limit, need = _first_law(inp, noz['T_K'])
    assert need > 0.0
    assert noz['rate_full_orbit_kg_s'] > 10.0 * limit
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
    surface, a quarter of the flux, a gas that keeps its heat, and a gas that leaves at
    rest all miss by over 5 percent.
    """
    flux, lines = np.logspace(0.0, 8.0, 17), []
    for branch, state in OUTFLOWS:
        rates, laws = [], []
        for F_bol in flux:
            inp = _state(F_bol=F_bol, **state)
            res, off = dispatch(inp), dispatch(_state(F_bol=F_bol, settings=OFF, **state))
            assert res.rate_branch == off.rate_branch == branch
            wind, noz = res.diagnostics['bolometric'], res.diagnostics['nozzle']
            T_out = noz['T_K'] if branch == 'roche_overflow' else wind['T_wind']
            law, _ = _first_law(inp, T_out)
            free = off.mdot
            assert res.mdot == pytest.approx(min(law, free), rel=1e-6)
            assert res.flags.get('energy_limited', False) == (law < free)
            rates.append(res.mdot)
            laws.append(law)
        # The scan meets all 3 cases: interior alone, star, no limit.
        assert laws[0] == pytest.approx(_first_law(inp, T_out, F_bol=0.0)[0], rel=1e-2)
        assert laws[-1] > 10.0 * free
        # Where the star gives 10 times the interior, each wrong rule misses.
        inp = _state(F_bol=flux[np.searchsorted(laws, 11.0 * laws[0])], **state)
        right = _first_law(inp, T_out)[0]
        assert right < free
        r_hill = inp.a * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
        for wrong in (
            {'disc': r_hill},
            {'disc': inp.R_p},
            {'heat': 0.0},
            {'F_bol': inp.F_bol / 4},
        ):
            assert abs(_first_law(inp, T_out, **wrong)[0] / right - 1.0) > 0.05, wrong
        need = _first_law(inp, T_out)[1]
        assert need / (need - 0.5 * kb * T_out / MU_H2) > 1.05  # a gas that leaves at rest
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
    budget = res.diagnostics['energy']['nozzle']
    r_photo = res.diagnostics['nozzle']['r_launch']
    assert budget['R_starlight'] == pytest.approx(r_photo, rel=1e-12)
    T_out = res.diagnostics['nozzle']['T_K']
    limit, _ = _first_law(inp, T_out, disc=r_photo)
    assert budget['rate_limit_kg_s'] == pytest.approx(limit, rel=1e-9)
    assert _first_law(inp, T_out)[0] > 1.01 * limit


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
@pytest.mark.reference_pinned
def test_the_loss_without_a_tide_does_not_change_with_the_distance(validation_plot):
    """``tidal=False`` leaves no trace of the distance, and the tide fades far from the star.

    A planet of 0.8 Earth masses gets the same light at 0.006 to 1 au from a star of 1
    solar mass. Without a tide its loss is the first law with the lift G M / R, to 1e-6, also
    with e = 0.5. On the circular orbits the budget of the L1 transfer does not change
    either. With the tide the loss is larger, falls with the distance and ends within 3
    percent of that value. Discrimination: a disc of the starlight that ends at the Hill
    radius gives 6 times less at 0.006 au.
    """
    state = dict(M_star=Ms, settings=DispatchSettings(tidal=False))
    distance = np.geomspace(0.006, 1.0, 12)  # au
    budgets, bare, tidal, cut = [], [], [], []
    for a in distance:
        inp = _state(a=a * au2m, **state)
        res, tide = dispatch(inp), dispatch(_state(M_star=Ms, a=a * au2m))
        wind = res.diagnostics['bolometric']
        law, need = _first_law(inp, wind['T_wind'])
        assert need > 0.0 and res.rate_branch == 'boiloff'
        eccentric = dispatch(_state(a=a * au2m, e=0.5, **state)).diagnostics['bolometric']
        assert eccentric['rate_kg_s'] == pytest.approx(law, rel=1e-6)
        r_hill = inp.a * (inp.M_p / (3.0 * Ms)) ** (1.0 / 3.0)
        disc = min(res.diagnostics['energy']['boiloff']['R_starlight'], r_hill)
        cut.append(_first_law(inp, wind['T_wind'], disc=disc)[0])
        bare.append(res.mdot)
        tidal.append(tide.diagnostics['bolometric']['rate_kg_s'])
        budgets.append(res.diagnostics['energy'])
    assert bare == pytest.approx([law] * distance.size, rel=1e-6)
    for name in ('boiloff', 'nozzle'):
        fixed = [_without_flow(budget[name]) for budget in budgets]
        assert all(budget == fixed[0] for budget in fixed)
    assert cut[0] < 0.17 * law and cut[-1] == pytest.approx(law, rel=1e-6)
    assert np.all(np.diff(tidal) <= 0.0) and 1.0 < tidal[-1] / law < 1.03

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 5))
        ax.axhline(law, label='No tide, first law')
        ax.loglog(distance, bare, 'o', color='C0', zorder=3, label='No tide, code')
        ax.loglog(distance, tidal, 's-', color='C1', label='With the tide, code')
        ax.loglog(distance, cut, '--', color='C2', label='No tide, disc cut at the Hill radius')
        ax.set_xlabel('Distance to the star [au], at the same light')
        ax.set_ylabel(r'Mass-loss rate [kg s$^{-1}$]')
        ax.minorticks_off()
        fig.legend(loc='outside upper center', ncols=2, fontsize=9)
        return _legend_clear_of_the_axes(fig)

    validation_plot(figure, 'energy_limit_no_tide')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('branch, state', OUTFLOWS, ids=['boil-off', 'L1'])
def test_the_rate_is_continuous_where_the_limit_begins(branch, state):
    """At the flux where the star pays for exactly the gas flow, the rate has no jump."""
    off = dispatch(_state(settings=OFF, **state))
    assert off.rate_branch == branch
    energy = off.diagnostics['energy'][HELD[branch]]
    F_edge = (off.mdot * energy['need_J_kg'] - energy['L_int_W']) / (
        math.pi * energy['R_starlight'] ** 2
    )
    held = dispatch(_state(F_bol=F_edge * (1.0 - 1e-7), **state))
    free = dispatch(_state(F_bol=F_edge * (1.0 + 1e-7), **state))
    assert held.flags.get('energy_limited') is True and 'energy_limited' not in free.flags
    assert held.mdot == pytest.approx(off.mdot, rel=2e-7) and held.mdot < off.mdot
    assert free.mdot == off.mdot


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
    assert 'energy_limited' not in off.flags and on.flags['energy_limited'] is True
    for name in ('boiloff', 'nozzle'):
        same = [_without_flow(res.diagnostics['energy'][name]) for res in (off, on)]
        assert same[0] == same[1]
    asks, has = (res.diagnostics['energy'][HELD[branch]] for res in (off, on))
    assert has['power_needed_W'] == pytest.approx(has['power_available_W'], rel=1e-12)
    ratio = asks['power_needed_W'] / asks['power_available_W']
    assert ratio == pytest.approx(off.mdot / on.mdot, rel=1e-12)
    held = on.diagnostics['bolometric']['binding_cap']
    capped = 'energy' if branch == 'boiloff' else 'parker'
    assert (held, wind['binding_cap']) == (capped, 'parker')
    share = {el: rate / on.mdot for el, rate in on.per_species.items()}
    assert share == pytest.approx({el: rate / off.mdot for el, rate in off.per_species.items()})


@pytest.mark.physics_invariant
def test_the_interior_rate_leaves_the_starlight_out():
    """The rate of the interior alone is the limit at zero starlight and scales with F_int."""
    lit, dark = dispatch(_state()), dispatch(_state(F_bol=0.0))
    interior = lit.diagnostics['energy']['boiloff']['rate_interior_kg_s']
    assert 0.0 < interior < 0.1 * lit.mdot
    assert dark.mdot == pytest.approx(interior, rel=1e-12)
    double = dispatch(_state(F_int=2e3)).diagnostics['energy']['boiloff']
    assert double['rate_interior_kg_s'] == pytest.approx(2.0 * interior, rel=1e-12)


@pytest.mark.physics_invariant
def test_a_planet_without_light_and_heat_loses_no_gas_by_these_branches():
    """At zero starlight and zero interior heat the power is 0, and only the XUV wind is left."""
    res = dispatch(_state(F_bol=0.0, F_int=0.0, reservoirs={'H': 1e20}))
    budget = res.diagnostics['energy']['boiloff']
    assert budget['rate_limit_kg_s'] == budget['rate_interior_kg_s'] == 0.0
    assert res.diagnostics['tang_timescale']['t_cool_s'] == math.inf
    assert res.rate_branch.startswith('hydrodynamic') and 0.0 < res.mdot < 1e10
    for F_int in (0.0, 5e-324):  # the second one is the smallest float
        inp = _state(F_bol=0.0, F_int=F_int, F_xuv=0.0)
        still = dispatch(inp)
        paid, _ = _first_law(inp, still.diagnostics['bolometric']['T_wind'])
        assert still.rate_branch == 'boiloff' and (paid > 0.0) == (F_int > 0.0)
        assert still.mdot == pytest.approx(paid, rel=1e-6, abs=0.0)


@pytest.mark.parametrize('name', ['F_bol', 'F_int'])
@pytest.mark.parametrize('value', [-1.0, math.nan, math.inf])
def test_a_flux_that_is_negative_or_no_number_is_refused(name, value):
    """Zero is a physical flux; a negative or NaN one would corrupt the power at hand."""
    with pytest.raises(ValueError, match=f'{name} must be finite and >= 0'):
        dispatch(_state(**{name: value}))
    assert dispatch(_state(**{name: 0.0})).mdot > 0.0


@pytest.mark.physics_invariant
def test_a_warm_nozzle_needs_the_heat_that_the_gas_takes_up():
    """With the nozzle at the wind temperature the gas warms, so the limit falls.

    The starlight then falls on the disc of the surface, because the gas gives off no
    heat on its way. The nozzle of this planet of 10 Earth masses wins with and without
    the limit, which lowers its rate by over a factor of 10.
    """
    warm = dict(M_p=10.0 * Me, R_p=1.4 * Re, a=0.004 * au2m, F_bol=1e3, F_int=1.0)
    inp = _state(settings=DispatchSettings(nozzle_temperature='wind'), **warm)
    res = dispatch(inp)
    off = dispatch(
        _state(
            settings=DispatchSettings(nozzle_temperature='wind', bolometric_limit=False), **warm
        )
    )
    assert res.rate_branch == off.rate_branch == 'roche_overflow'
    T_out = res.diagnostics['nozzle']['T_K']
    assert T_out > 3000.0
    c_s = res.diagnostics['nozzle']['v_th']
    _, need_h2 = _first_law(inp, T_out, disc=inp.R_p)
    need = need_h2 + 0.5 * (c_s**2 - kb * T_out / MU_H2)
    power = math.pi * inp.R_p**2 * (inp.F_bol + 4.0 * inp.F_int)
    assert res.diagnostics['energy']['nozzle']['R_starlight'] == inp.R_p
    assert res.mdot == pytest.approx(power / need, rel=1e-9)
    assert off.mdot > 10.0 * res.mdot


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
    w, distances, *_ = zip(*nozzle_candidate(*args, **options)[1]['phases'], strict=True)
    return np.array(w), [_at_distance(inp, d) for d in distances]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e, F_bol, F_int', [(0.1, 2e4, 1.0), (0.3, 2e5, 1.0), (0.5, 2e4, 1e3)])
def test_an_eccentric_nozzle_keeps_to_the_power_of_each_phase(e, F_bol, F_int):
    """Over an orbit the rate is the mean of the smaller of gas flow and first law.

    Away from periapsis the barrier is higher and the light weaker. Reference: a circular
    orbit at the distance of each phase, with its own first-law limit. One budget with the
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
    laws, needs = np.array([_first_law(c, inp.profile.T[-1]) for c in circles]).T
    res = dispatch(inp)
    assert res.rate_branch == 'roche_overflow'
    assert res.mdot == pytest.approx(np.average(np.minimum(gas, laws), weights=w), rel=1e-6)
    assert res.flags['energy_limited'] is True
    whole = min(np.average(gas, weights=w), _first_law(inp, inp.profile.T[-1])[0])
    assert whole > 1.2 * res.mdot
    noz = res.diagnostics['nozzle']
    held = np.average(laws < gas, weights=w)  # part of the time, not of the phases
    assert noz['energy_limited_orbit_fraction'] == pytest.approx(held, rel=1e-9) and held > 0.0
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
    assert noz['energy_limited_orbit_fraction'] == pytest.approx(1.0, rel=1e-12)
    w, circles = _phases(inp)
    gas = [dispatch(c).diagnostics['nozzle']['T_K'] for c in circles]
    r_photo = noz['r_launch']
    laws = [_first_law(c, T, r_photo=r_photo)[0] for c, T in zip(circles, gas, strict=True)]
    launch = [_first_law(c, 1000.0, r_photo=r_photo)[0] for c in circles]
    ratio = np.average(launch, weights=w) / np.average(laws, weights=w)
    assert ratio < off if off < 1.0 else ratio > off
    assert res.mdot == pytest.approx(np.average(laws, weights=w), rel=1e-6)
    budget = res.diagnostics['energy']['nozzle']
    assert budget['rate_limit_kg_s'] == pytest.approx(res.mdot, rel=1e-12)


@pytest.mark.physics_invariant
def test_a_limit_that_closes_a_part_of_the_orbit_is_flagged():
    """The flag marks a rate that falls because the limit leaves too little gas at some phases.

    Near periapsis the heat of the gas pays for the lift. On the rest of the orbit a dark star
    and a cold interior pay for so little that the gas at L1 is no fluid and the transfer ends.
    """
    inp = _state(3.0 * Me, 1.4 * Re, a=0.007 * au2m, e=0.25, F_bol=0.0, F_int=0.0, F_xuv=0.0)
    off, on = dispatch(dataclasses.replace(inp, settings=OFF)), dispatch(inp)
    whole, part = (r.diagnostics['nozzle'] for r in (off, on))
    assert on.rate_branch == off.rate_branch == 'roche_overflow' and on.mdot < 0.5 * off.mdot
    lost = whole['applicable_orbit_fraction'] - part['applicable_orbit_fraction']
    assert whole['applicable_orbit_fraction'] > 0.99 and 0.0 < lost < 1.0
    assert part['energy_limited_orbit_fraction'] == pytest.approx(lost, rel=1e-12)
    assert on.flags['energy_limited'] is True and 'energy_limited' not in off.flags


# Semi-major axis [m] where the Hill radius of the default planet is 5 planet radii.
TIDE = 5.0 * Re * (3.0 * 0.5 * Ms / (0.8 * Me)) ** (1.0 / 3.0)
# Eccentric boil-off: the limit holds on the whole orbit, or not near periapsis, where the light
# is strong or the heat of the gas pays for the lift.
HELD_ORBIT = dict(a=TIDE, e=0.6, T_base=1500.0)
STRONG_LIGHT = dict(a=0.025 * au2m, e=0.45, T_base=1500.0, F_bol=1e6)
HEAT_PAYS = HELD_ORBIT | dict(T_base=2500.0)
# The need is only just above 0 at periapsis, so the limit has a narrow peak there.
NARROW = HELD_ORBIT | dict(T_base=1755.0, kappa_photo=1e-4, F_bol=1e3, F_int=1.0)
# Without a tide the need is the same at each phase, and only the light sets the limit.
BARE = dict(T_base=1500.0, F_int=0.0, settings=DispatchSettings(tidal=False))


def _mean_loss(inp, gas, **column):
    """Mean over the orbit of the smaller of gas flow and first law [kg/s], and time at the law.

    A sum over half an orbit in ``s`` with the eccentric anomaly ``E = pi s^3``, so that the
    steps are short near periapsis. Kepler gives the weight ``(1 - e cos E) dE`` of the time.
    """
    s = (np.arange(4000) + 0.5) / 4000
    w = 1.0 - inp.e * np.cos(math.pi * s**3)
    laws, needs = np.array([_first_law(_at_distance(inp, inp.a * x), **column) for x in w]).T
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
    ],
    ids=['whole orbit', 'strong light', 'heat pays', 'high e', 'narrow peak', 'no tide'],
)
def test_eccentric_boiloff_keeps_to_the_power_of_each_phase(state, held):
    """Over an orbit the rate is the mean of the smaller of gas flow and first law.

    Reference: circular orbits at 4000 separations, each with its own light and Hill
    radius, to 1e-4. ``held`` is the part of the time at the limit. The reported limit is
    the rate itself, and the one of the interior follows the same rule, to 1e-3, the error
    of the sum. One limit from the mean light and the periapsis misses by over 5 percent, and
    64 phases miss the narrow peak by over 50 percent.
    """
    inp = _state(**state)
    res = dispatch(inp)
    wind, budget = res.diagnostics['bolometric'], res.diagnostics['energy']['boiloff']
    gas = min(wind['mdot_parker'], wind['mdot_bondi'])
    column = dict(T_out=wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])
    expected, part = _mean_loss(inp, gas, **column)
    assert part == pytest.approx(held, abs=0.01)
    assert res.rate_branch == 'boiloff' and res.flags['energy_limited'] is True
    assert wind['binding_cap'] == 'energy' and wind['rate_kg_s'] == res.mdot < gas
    assert res.mdot == pytest.approx(expected, rel=1e-4)
    assert budget['rate_limit_kg_s'] == res.mdot
    alone, _ = _mean_loss(inp, gas, F_bol=0.0, **column)
    assert budget['rate_interior_kg_s'] == pytest.approx(alone, rel=1e-3)

    law, need = _first_law(inp, **column)
    assert abs(min(gas, law if need > 0.0 else math.inf) / expected - 1.0) > 0.05
    w = 1.0 - inp.e * np.cos((np.arange(1024) + 0.5) * math.pi / 1024)
    circles = [_at_distance(inp, inp.a * x) for x in w]
    laws, needs = np.array([_first_law(c, **column) for c in circles]).T
    assert budget['need_J_kg'] == pytest.approx(np.average(needs, weights=w), rel=1e-6)
    if state is NARROW:
        # Every 32nd step lies next to 1 of the 64 phases, taken on half of the orbit.
        flows = np.where(needs > 0.0, np.minimum(gas, laws), gas)
        mean_64 = np.average(flows[16::32], weights=w[16::32])
        assert mean_64 < 0.5 * expected


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [0.3, 0.6, 0.9, 0.999, 0.9999])
def test_without_a_tide_the_mean_over_the_orbit_has_a_closed_form(e):
    """Only the light changes along the orbit, so the limit goes as 1 / w^2, w = 1 - e cos E.

    The gas flow g leaves whole up to the anomaly E_c with cos E_c = (1 - sqrt(C / g)) / e,
    where C is the limit at the semi-major axis. The rest is the integral of C / w,
    2 C / sqrt(1 - e^2) atan(sqrt((1 + e) / (1 - e)) tan(E / 2)). Tolerance 1e-8. The orbit
    must not change the rate of a planet that the light holds everywhere, and the reported
    power pays for exactly this rate.
    """
    inp = _state(e=e, a=au2m, F_bol=5e6, **BARE)
    wind = dispatch(inp).diagnostics['bolometric']
    gas = min(wind['mdot_parker'], wind['mdot_bondi'])
    law, _ = _first_law(inp, wind['T_wind'])
    C = law * math.sqrt(1.0 - e**2)
    edge = math.acos((1.0 - math.sqrt(C / gas)) / e)
    turn = 2.0 * math.atan(math.sqrt((1.0 + e) / (1.0 - e)) * math.tan(edge / 2.0))
    rest = C * (math.pi - turn) / math.sqrt(1.0 - e**2)
    mean = (gas * (edge - e * math.sin(edge)) + rest) / math.pi
    assert 0.0 < edge < math.pi and mean < 0.95 * min(gas, law)
    assert wind['rate_kg_s'] == pytest.approx(mean, rel=1e-8)

    dim = _state(e=e, a=au2m, F_bol=1.0, **BARE)
    diag = dispatch(dim).diagnostics
    rate, budget = diag['bolometric']['rate_kg_s'], diag['energy']['boiloff']
    law, _ = _first_law(dim, diag['bolometric']['T_wind'])
    assert rate == pytest.approx(law, rel=1e-9)
    assert budget['L_star_W'] == pytest.approx(rate * budget['need_J_kg'], rel=1e-9)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state',
    [
        BARE | dict(e=0.3, a=0.08 * au2m, F_bol=1e8, F_int=1e3),
        dict(a=3.0 * TIDE, e=0.3, T_base=1500.0, F_int=1e7),
        dict(e=0.3, T_base=4500.0),
    ],
    ids=['light pays', 'interior pays', 'heat pays'],
)
def test_an_eccentric_wind_below_its_limit_keeps_the_gas_flow(state):
    """Where star and interior pay for more than the gas flow on the whole orbit, nothing changes.

    The reported limit is then the one at apoapsis, the smallest of the orbit, and
    infinite where the heat of the gas pays for everything also there.
    """
    inp = _state(**state)
    res = dispatch(inp)
    wind, budget = res.diagnostics['bolometric'], res.diagnostics['energy']['boiloff']
    assert res.rate_branch == 'boiloff' and 'energy_limited' not in res.flags
    assert res.mdot == min(wind['mdot_parker'], wind['mdot_bondi'])
    assert wind['binding_cap'] != 'energy'
    apoapsis = _at_distance(inp, inp.a * (1.0 + inp.e))
    column = dict(T_out=wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])
    law, need = _first_law(apoapsis, **column)
    interior, _ = _first_law(apoapsis, F_bol=0.0, **column)
    assert need <= 0.0 or law > res.mdot
    for key, smallest in (('rate_limit_kg_s', law), ('rate_interior_kg_s', interior)):
        expected = smallest if need > 0.0 else math.inf
        assert budget[key] == pytest.approx(expected, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.filterwarnings('error')
@pytest.mark.parametrize(
    'e, T_base, F_bol, F_int, loss',
    [
        (0.99, 1755.1073503500165, 0.0, 1e-3, 2181304.0),
        (0.999, 1755.107281142417, 0.0, 1.0, 17044399.0),
        (0.6, 2500.0, 5e4, 1e-6, None),
        (0.99, 1755.107281142417, 1e-3, 0.0, None),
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
    law, need = _first_law(_at_distance(inp, a * (1.0 + e)), wind['T_wind'])
    assert need > 0.0 and wind['rate_kg_s'] > law
    assert loss is None or wind['rate_kg_s'] == pytest.approx(loss, rel=1e-4)


@pytest.mark.physics_invariant
def test_the_mean_over_an_orbit_never_passes_the_gas_flow():
    """A limit 1 float below the gas flow on a part of the orbit gives the flow to round-off."""
    flow = 2.347e13
    below = math.nextafter(flow, 0.0)

    def budget_at(x):
        limit = flow if x < 1.0 else below
        return UNIT_NEED | dict(rate_limit_kg_s=limit, rate_interior_kg_s=0.5 * limit)

    for e in np.linspace(0.05, 0.95, 60):
        budget = en.orbit_budget(budget_at, flow, e)
        assert budget['rate_limit_kg_s'] == pytest.approx(flow, rel=1e-14)
        assert budget['rate_interior_kg_s'] == pytest.approx(0.5 * flow, rel=1e-12)
        assert budget['need_J_kg'] == pytest.approx(1.0, rel=1e-12)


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

    budget = en.orbit_budget(budget_at, flow, e, limited)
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
    assert budget['power_needed_W'] == pytest.approx(power, rel=1e-5)
    lost = np.sum(time[0] * (1.0 - share * largest / need[0]))  # part of the flow, 0 if idle
    limit = flow * (share if held == 0.0 else 1.0 - lost)
    assert budget['rate_limit_kg_s'] == pytest.approx(limit, rel=1e-5)


@pytest.mark.parametrize('e', [0.3, 0.32, 0.5, 0.95])
def test_a_limit_that_acts_only_at_apoapsis_gives_the_gas_flow(e):
    """The part of the orbit at the limit can be shorter than the round-off of the separation."""

    def budget_at(x):
        limit = 0.5 if x >= 1.0 + e else 1.0
        return UNIT_NEED | dict(rate_limit_kg_s=limit, rate_interior_kg_s=0.0)

    budget = en.orbit_budget(budget_at, 1.0, e)
    assert budget['rate_limit_kg_s'] == pytest.approx(1.0, rel=1e-6)
    assert budget['rate_interior_kg_s'] == 0.0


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
@pytest.mark.parametrize('gap', [0.5, 1e-3, 1e-6, 1e-9, 1e-12])
def test_the_mean_light_of_a_nearly_open_orbit_has_its_closed_form(gap):
    """The mean of 1 / x^2 in time is 1 / sqrt(1 - e^2), also ``gap`` = 1 - e short of open.

    Near periapsis 1 - e cos E loses its digits: at the smallest gap the mean is then wrong
    by over 1 part in 10^6.
    """
    e = 1.0 - gap

    def budget_at(x):
        return UNIT_NEED | dict(rate_limit_kg_s=1.0 / x**2, rate_interior_kg_s=0.0)

    budget = en.orbit_budget(budget_at, math.inf, e)
    mean = 1.0 / math.sqrt((1.0 - e) * (1.0 + e))
    assert budget['rate_limit_kg_s'] == pytest.approx(mean, rel=1e-9)
    assert budget['need_J_kg'] == pytest.approx(1.0, rel=1e-12)  # the mean of a constant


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
    assert res.rate_branch == 'boiloff' and res.mdot == budget['rate_limit_kg_s']
    powers = dict(power_needed_W=res.mdot * budget['need_J_kg'])
    powers['power_available_W'] = budget['L_star_W'] + budget['L_int_W']
    assert res.diagnostics['energy']['boiloff'] == budget | powers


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


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_eccentric_boiloff_follows_a_direct_sum_over_time(validation_plot):
    """The rate equals the mean over 3600 equal steps in time of the orbit.

    2 planets of 0.8 Earth masses have a Hill radius of 5 planet radii at the semi-major
    axis. The limit holds the cool one on the whole orbit. On the hot one the heat of the gas
    pays for the lift near periapsis. Reference: the smaller of gas flow and first law at each
    step. Tolerance: 1e-9 where the limit holds on the whole orbit, and 1e-4 where it starts to
    act between 2 steps. Discrimination at e = 0.6: the mean light with the Hill radius
    of periapsis gives over 3 times the loss.
    """
    eccentricity, lines = np.array([0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]), []
    for T_base in (1500.0, 2500.0):
        rates, sums, one_limit = [], [], []
        for e in eccentricity:
            inp = _state(a=TIDE, e=e, T_base=T_base)
            res = dispatch(inp)
            wind = res.diagnostics['bolometric']
            gas = min(wind['mdot_parker'], wind['mdot_bondi'])
            column = dict(T_out=wind['T_wind'], r_photo=res.diagnostics['nozzle']['r_launch'])

            def loss(planet):
                law, need = _first_law(planet, **column)
                return min(gas, law) if need > 0.0 else gas

            in_time = np.array([loss(planet) for planet in _in_time(inp)])
            assert res.rate_branch == 'boiloff'
            whole = in_time.max() < gas  # the limit holds on the whole orbit
            assert res.mdot == pytest.approx(in_time.mean(), rel=1e-9 if whole else 1e-4)
            rates.append(res.mdot)
            sums.append(in_time.mean())
            one_limit.append(loss(inp))
        assert one_limit[0] == pytest.approx(rates[0], rel=1e-9)
        assert one_limit[-1] > 3.0 * rates[-1]
        assert whole == (T_base < 2000.0)
        lines.append((rates, sums, one_limit, in_time))

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 4.8), sharey=True)
        time = np.linspace(0.0, 1.0, 61)
        for (rates, sums, one_limit, in_time), name, color in zip(
            lines, ('Cool', 'Hot'), ('C0', 'C1')
        ):
            steps = (np.arange(in_time.size) + 0.5) / in_time.size
            at_time = np.interp(time, steps, in_time)
            left.semilogy(time, at_time, '-', color=color)
            right.semilogy(eccentricity, sums, '-', color=color, label=f'{name}, sum in time')
            right.semilogy(eccentricity, rates, 'o', color=color, label=f'{name}, code')
            right.semilogy(eccentricity, one_limit, '--', color=color, label=f'{name}, 1 limit')
        left.set_xlabel('Time since periapsis [orbits]')
        left.set_ylabel(r'Mass-loss rate [kg s$^{-1}$]')
        right.set_xlabel('Eccentricity $e$')
        for ax in (left, right):
            ax.minorticks_off()
        handles, _ = right.get_legend_handles_labels()
        pairs = [handles[i] for i in (0, 3, 1, 4, 2, 5)]  # the cool planet above the hot one
        fig.legend(handles=pairs, loc='outside upper center', ncols=3, fontsize=9)
        return _legend_clear_of_the_axes(fig)

    validation_plot(figure, 'energy_limit_orbit_mean')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_small_eccentricity_changes_the_loss_with_its_square(validation_plot):
    """For e to 0 the loss goes to the one of the circular orbit, with the slope 2.

    Cold gas without interior heat needs ``(G M / R) D`` per kg, with ``x = R / r_H(a)``,
    ``D = 1 - 1.5 x + 0.5 x^3 + s`` and ``s = R c_s^2 / (2 G M)``. A series of the mean over the
    orbit gives ``1 + A2 e^2`` for the loss over the circular one, with
    ``A1 = 1.5 x (1 - x^2) / D`` and ``A2 = A1 + A1^2 / 2 - 0.75 x^3 / D``. The next term goes
    as e^4. Discrimination: the mean light with the Hill radius of periapsis changes the loss
    by ``A1 e``, over 25 times more at e = 0.03.
    """
    T_wind = 700.0 / 2**0.25  # K, also the surface: the gas has no heat to give
    cold = dict(a=TIDE, T_surf=T_wind, F_int=0.0)
    inp = _state(**cold)
    res = dispatch(inp)
    circle, c_s = res.mdot, res.diagnostics['bolometric']['c_s']
    x, s = 0.2, inp.R_p * c_s**2 / (2.0 * G * inp.M_p)
    D = 1.0 - 1.5 * x + 0.5 * x**3 + s
    A1 = 1.5 * x * (1.0 - x**2) / D
    A2 = A1 + 0.5 * A1**2 - 0.75 * x**3 / D
    eccentricity = np.array([0.001, 0.003, 0.01, 0.03, 0.1, 0.3])
    planets = [_state(e=e, **cold) for e in eccentricity]
    change = np.array([dispatch(p).mdot for p in planets]) / circle - 1.0
    one_limit = np.array([_first_law(p, T_wind, heat=0.0)[0] for p in planets]) / circle - 1.0
    square = A2 * eccentricity**2
    assert np.all(np.abs(change / square - 1.0) < 1e-6 + 3.0 * eccentricity**2)
    assert one_limit[:3] == pytest.approx(A1 * eccentricity[:3], rel=0.03)
    assert np.all(one_limit[:4] > 25.0 * change[:4])

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 5))
        ax.loglog(eccentricity, square, '-', label='Orbit mean, series $A_2 e^2$')
        ax.loglog(eccentricity, change, 'o', color='C0', label='Orbit mean, code')
        ax.loglog(eccentricity, one_limit, '--', color='C1', label='Mean light at periapsis')
        ax.set_xlabel('Eccentricity $e$')
        ax.set_ylabel('Loss over the circular orbit, minus 1')
        ax.minorticks_off()
        fig.legend(loc='outside upper center', ncols=2, fontsize=9)
        return _legend_clear_of_the_axes(fig)

    validation_plot(figure, 'energy_limit_small_eccentricity')


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, branch_off',
    [
        (STRONG_LIGHT, 'roche_overflow'),
        (HEAT_PAYS, 'roche_overflow'),
        (BARE | dict(e=0.6, a=0.08 * au2m, F_bol=8e6), 'boiloff'),
    ],
    ids=['strong light', 'heat pays', 'no tide'],
)
def test_the_switch_leaves_the_flow_of_an_eccentric_wind_alone(state, branch_off):
    """Off, the boil-off candidate has the rate of the gas, bit for bit, and the same budget."""
    inp = _state(**state)
    unlimited = dataclasses.replace(inp.settings, bolometric_limit=False)
    on, off = dispatch(inp), dispatch(dataclasses.replace(inp, settings=unlimited))
    wind = off.diagnostics['bolometric']
    assert on.flags['energy_limited'] is True and on.mdot < wind['rate_kg_s']
    assert wind['rate_kg_s'] == min(wind['mdot_parker'], wind['mdot_bondi'])
    assert off.rate_branch == branch_off and 'energy_limited' not in off.flags
    assert wind['binding_cap'] != 'energy'
    held, free = (res.diagnostics['energy']['boiloff'] for res in (on, off))
    assert _without_flow(held) == _without_flow(free)
    assert held['power_needed_W'] <= held['power_available_W'] * (1.0 + 1e-12)
    assert free['power_needed_W'] > held['power_needed_W']


@pytest.mark.physics_invariant
@pytest.mark.parametrize('e', [0.0, 0.002, 0.0099, 0.02, 0.05])
def test_a_limited_nozzle_runs_at_the_orbit_mean_of_its_limits(e):
    """A nozzle at the limit on the whole orbit loses exactly the reported limit.

    This planet almost fills its Hill sphere. The Hill radius bounds the disc of the
    starlight, so the starlight on it does not fall with the distance, and a budget from
    the mean flux and the periapsis lies below the mean of the limits. Reference:
    a circular orbit at the distance of each phase.
    """
    M_p, R_p = 0.77545977 * Me, 2.93022266 * Re
    state = dict(T_eq=970.2, T_base=1083.7, a=0.0109512577 * au2m, F_bol=1e5, F_int=0.482)
    inp = _state(M_p, R_p, e=e, **state)
    res = dispatch(inp)
    noz, budget = res.diagnostics['nozzle'], res.diagnostics['energy']['nozzle']
    assert res.rate_branch == 'roche_overflow'
    assert noz['energy_limited_orbit_fraction'] == pytest.approx(1.0, rel=1e-12)
    assert res.mdot == pytest.approx(budget['rate_limit_kg_s'], rel=1e-12)
    w, circles = _phases(inp)
    laws = [_first_law(c, noz['T_K'])[0] for c in circles]
    assert res.mdot == pytest.approx(np.average(laws, weights=w), rel=1e-6)
    alone = [_first_law(c, noz['T_K'], F_bol=0.0)[0] for c in circles]
    assert budget['rate_interior_kg_s'] == pytest.approx(np.average(alone, weights=w), rel=1e-6)


@pytest.mark.physics_invariant
def test_no_eccentric_planet_near_its_hill_radius_is_stopped():
    """Each random planet with r_H / R_p of 1.001 to 1.05 at periapsis gets a rate.

    No rate passes the reported limit, and none stops at the final check of the power.
    """
    rng, overflow, held = np.random.default_rng(1), 0, 0
    for _ in range(400):
        M_p = Me * 10.0 ** rng.uniform(-0.3, 1.0)
        R_p = Re * (M_p / Me) ** 0.27 * rng.uniform(1.0, 3.0)
        M_star, e = Ms * rng.uniform(0.1, 1.0), 10.0 ** rng.uniform(-3.0, -1.0)
        a = (
            (1.0 + 10.0 ** rng.uniform(-3.0, -1.3))
            * R_p
            * (3.0 * M_star / M_p) ** (1.0 / 3.0)
            / (1.0 - e)
        )
        T_eq = rng.uniform(500.0, 2200.0)
        state = dict(M_star=M_star, a=a, e=e, T_eq=T_eq, T_base=T_eq * rng.uniform(1.02, 1.3))
        state |= dict(F_bol=4.0 * Stefan_Boltzmann * T_eq**4, F_int=10.0 ** rng.uniform(-2, 5))
        res = dispatch(_state(M_p, R_p, F_xuv=0.0, **state))
        if res.rate_branch == 'roche_overflow':
            overflow += 1
            limit = res.diagnostics['energy']['nozzle']['rate_limit_kg_s']
            held += 'energy_limited' in res.flags and limit < math.inf
            assert 0.0 < res.mdot <= limit * (1.0 + 1e-12)
    assert overflow > 250 and held > 50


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
    inp = _state(**state)
    res, off = dispatch(inp), dispatch(_state(settings=OFF, **state))
    noz, budget = res.diagnostics['nozzle'], res.diagnostics['energy']['nozzle']
    w, circles = _phases(inp)
    free = [
        dispatch(dataclasses.replace(c, settings=OFF)).diagnostics['nozzle'] for c in circles
    ]
    gas = np.array([x['rate_full_orbit_kg_s'] for x in free])
    is_open = np.array([x['applicable'] for x in free])
    laws = {}
    for name, light in (('rate_limit_kg_s', 1.0), ('rate_interior_kg_s', 0.0)):
        law, need = np.array(
            [
                _first_law(c, noz['T_K'], F_bol=light * c.F_bol, r_photo=noz['r_launch'])
                for c in circles
            ]
        ).T
        laws[name] = np.where(need > 0.0, law, np.inf)
        acts = np.any(is_open & (laws[name] < gas))
        lost = np.average(is_open * np.minimum(gas, laws[name]), weights=w)
        expected = lost if acts else np.inf if is_open.any() else laws[name].min()
        assert budget[name] == pytest.approx(expected, rel=1e-6)
        if name == 'rate_limit_kg_s':
            assert acts == held
            if held:
                assert noz['rate_kg_s'] == pytest.approx(lost, rel=1e-6)
            power = law * need
    flow = np.where(is_open, np.minimum(gas, laws['rate_limit_kg_s']), 0.0)
    counted = w * is_open if is_open.any() else w
    needed = np.average(flow * np.maximum(need, 0.0), weights=counted)
    assert budget['power_needed_W'] == pytest.approx(needed, rel=1e-6)
    has = budget['power_available_W']
    assert has == pytest.approx(np.average(power, weights=counted), rel=1e-6)
    assert budget['power_needed_W'] / has == pytest.approx(ratio, rel=1e-3)
    same = _without_flow(budget)
    assert _without_flow(off.diagnostics['energy']['nozzle']) == pytest.approx(same, rel=1e-3)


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
    still ``above`` times the reported limit, and with the limit on ``energy_limited`` is set.
    """
    held = _state(**state)
    inp = dataclasses.replace(
        held, settings=dataclasses.replace(held.settings, bolometric_limit=False)
    )
    res = dispatch(inp)
    name = HELD[res.rate_branch]
    budget = res.diagnostics['energy'][name]
    steps = [dispatch(circle).diagnostics for circle in _in_time(inp, 1200)[:600]]
    losing = [d for d in steps if name == 'boiloff' or d['nozzle']['applicable']]
    for key in ('power_needed_W', 'power_available_W'):
        mean = np.mean([d['energy'][name][key] for d in losing])
        assert budget[key] == pytest.approx(mean, rel=5e-3), key
    got = budget['power_needed_W'] / budget['power_available_W']
    assert got == pytest.approx(ratio, rel=1e-3)
    assert res.mdot / budget['rate_limit_kg_s'] == pytest.approx(above, rel=1e-3)
    assert dispatch(held).flags['energy_limited'] is True


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', [MIXED, PARTIAL, FREE], ids=['mixed', 'partial', 'free'])
def test_a_transfer_above_the_flow_of_its_phases_stops_the_run(state):
    """The rate of the transfer is checked against its own phases, also without a limit."""
    assert dispatch(_state(**state)).rate_branch == 'roche_overflow'

    def faulty(*args, **options):
        full, noz = nozzle_candidate(*args, **options)
        noz['rate_applicable_kg_s'] *= 1.05
        return full, noz

    with (
        mock.patch.object(dispatcher.nz, 'nozzle_candidate', faulty),
        pytest.raises(RuntimeError, match='star and interior'),
    ):
        dispatch(_state(**state))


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


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', [MIXED, PARTIAL, FREE], ids=['mixed', 'partial', 'free'])
def test_the_power_check_covers_only_the_phases_that_lose_gas(monkeypatch, state):
    """A rate 5 percent higher needs more power than the open phases have, and raises.

    The limits of the closed phases of the second planet would allow 40 percent more. The
    third planet has no limit, and its rate still has a ceiling, the gas flow.
    """
    res = dispatch(_state(**state))
    assert res.rate_branch == 'roche_overflow'
    limit = res.diagnostics['energy']['nozzle']['rate_limit_kg_s']
    assert 1.05 * res.mdot > limit or limit == math.inf
    real = dispatcher.select

    def faulty(names, rates):
        winner = real(names, rates)
        rates[winner] *= 1.05
        return winner

    monkeypatch.setattr(dispatcher, 'select', faulty)
    with pytest.raises(RuntimeError, match='star and interior'):
        dispatch(_state(**state))


# 4 boil-off states without the tide of the star.
NO_TIDE = dict(M_star=Ms, R_p=1.5 * Re, T_base=1500.0, F_int=1.0)
NO_TIDE |= dict(settings=DispatchSettings(tidal=False))


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'state, rate',
    [
        (dict(a=TIDE), 71860203630149.9),
        (dict(a=TIDE, e=0.81), 61155526118374.59),
        (NO_TIDE | dict(a=0.006 * au2m), 1834504482366.5535),
        (NO_TIDE | dict(a=au2m), 1834504482366.5535),
        (NO_TIDE | dict(a=0.006 * au2m, e=0.2), 1834504482366.5535),
        (NO_TIDE | dict(a=au2m, e=0.2), 1834504482366.5535),
        (MIXED, 22776278845617.004),
        (PARTIAL, 1012622908.4632465),
    ],
)
def test_the_rates_of_known_planets_stay(state, rate):
    """Rates [kg/s] of 6 boil-off and 2 L1 states, circular and eccentric, to 1e-12.

    The numbers come from this code. They show a change of a rate; the closed forms of
    the other tests show if a rate is right.
    """
    res = dispatch(_state(**state))
    assert res.mdot == pytest.approx(rate, rel=1e-12, abs=0.0)
    assert res.rate_branch == ('boiloff' if state.get('M_p') is None else 'roche_overflow')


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
    limit, _ = _first_law(inp, T_out, heat=heat)
    assert res.rate_branch == 'boiloff' and res.mdot == pytest.approx(limit, rel=1e-6)
    assert abs(dispatch(_state(T_surf=3300.0)).mdot / limit - 1.0) > 0.05
    inp.T_surf = None
    assert dispatch(inp).mdot < 0.95 * limit


@pytest.mark.physics_invariant
@pytest.mark.parametrize('dtype', [np.int16, np.float16, np.float32])
def test_the_number_type_of_the_input_changes_no_limit(dtype):
    """Columns and radii in narrow number types give the limit of 64-bit floats.

    With 16-bit integers a difference of temperatures or the cube of a radius would
    overflow, and with 16-bit floats the heat of the gas is infinite.
    """
    T, cp = np.array([3000, 2000, 1000]), np.array([15000, 14000, 13000])
    args = dict(M_p=Me, R_p=Re, r_photo=3.0 * Re, F_bol=1e5, F_int=50.0, T_surf=3000.0)
    args |= dict(T_out=1000.0, c_s=2e3)
    r_hill = 10**8  # m; its cube passes the range of a 64-bit integer
    wide = en.outflow_limit(profile=_gas(T, cp.astype(float)), r_hill=float(r_hill), **args)
    column = dataclasses.replace(_gas(T), T=T.astype(dtype), cp=cp.astype(dtype))
    narrow = en.outflow_limit(profile=column, r_hill=np.int64(r_hill), **args)
    assert narrow['heat_J_kg'] == pytest.approx(2.8e7, rel=1e-12)
    assert narrow == pytest.approx(wide, rel=1e-12)


@pytest.mark.parametrize(
    'bad',
    [{'M_p': math.nan}, {'R_p': 0.0}, {'r_hill': -Re}, {'F_bol': -1.0}, {'F_int': math.nan}],
    ids=lambda bad: next(iter(bad)),
)
def test_the_limit_refuses_an_input_outside_its_range(bad):
    """Used on its own, the limit names the input that is no physical value."""
    args = dict(M_p=Me, R_p=Re, r_hill=9.0 * Re, r_photo=3.0 * Re, F_bol=1e5, F_int=50.0)
    args |= dict(profile=_gas([3e3, 2e3, 1e3]), T_surf=3e3, T_out=1e3, c_s=2e3)
    assert 0.0 < en.outflow_limit(**args)['rate_limit_kg_s'] < math.inf
    with pytest.raises(ValueError, match=f'{next(iter(bad))} must be'):
        en.outflow_limit(**args | bad)


def test_the_new_options_come_last():
    """A caller that passes the settings by position keeps its meaning."""
    names = [f.name for f in dataclasses.fields(DispatchSettings)]
    assert names[-1] == 'bolometric_limit'
    assert names[names.index('recombination_limit') + 1] == 'nozzle_temperature'
    assert [f.name for f in dataclasses.fields(EscapeInputs)][-1] == 'T_surf'
    assert [f.name for f in dataclasses.fields(Profile)][-1] == 'cp'


@pytest.mark.physics_invariant
def test_the_limit_leaves_a_jeans_rate_alone():
    """A planet that loses gas molecule by molecule has the same result with the switch off."""
    state = dict(M_p=Me, R_p=Re, T_eq=300.0, T_base=310.0, a=0.3 * au2m, F_xuv=0.0)
    on, off = dispatch(_state(**state)), dispatch(_state(settings=OFF, **state))
    assert on.rate_branch == off.rate_branch == 'hydrostatic'
    assert (on.mdot, on.per_species, on.flags) == (off.mdot, off.per_species, off.flags)


@pytest.mark.physics_invariant
def test_the_residual_wind_stops_at_the_smaller_of_its_2_caps():
    """An admitted residual wind keeps its own cap, and the power at hand can be lower.

    Gas that starts as cold as the outflow gives off no heat, so the speed of the gas
    comes on top of the lift. Without starlight the power at hand is then below the
    luminosity cap, and the flag names the cap that holds, also on an eccentric orbit.
    The rate is the mean over the orbit of the smaller of this cap and the first law.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    hot = dispatch(_state(settings=settings))
    assert hot.flags['luminosity_capped'] is True and 'energy_limited' not in hot.flags
    for e in (0.0, 0.3):
        inp = _state(settings=settings, T_surf=700.0 / 2**0.25, F_bol=0.0, e=e)
        cold = dispatch(inp)
        wind = cold.diagnostics['bolometric']
        assert cold.flags['bolometric_residual'] is True
        assert cold.flags['energy_limited'] is True and 'luminosity_capped' not in cold.flags
        cap = wind['mdot_luminosity']
        assert wind['binding_cap'] == 'energy' and cold.mdot < 0.99 * cap
        r_photo = cold.diagnostics['nozzle']['r_launch']
        loss, _ = _mean_loss(inp, cap, T_out=wind['T_wind'], r_photo=r_photo, heat=0.0)
        assert cold.mdot == pytest.approx(loss, rel=1e-4)


def test_the_surface_temperature_defaults_to_the_lowest_level():
    """Without ``T_surf`` the gas starts as hot as the lowest level; a hotter surface pays more."""
    default, same, hot = (
        dispatch(_state(**kw)) for kw in ({}, {'T_surf': 3e3}, {'T_surf': 3.5e3})
    )
    assert default.mdot == same.mdot
    assert hot.mdot > 1.1 * same.mdot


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


@pytest.mark.parametrize('value', [0, 1, 'on', None, math.nan])
def test_the_switch_takes_only_a_bool(value):
    """The text 'off' is true in Python, so only True and False are accepted."""
    with pytest.raises(ValueError, match='bolometric_limit must be True or False'):
        DispatchSettings(bolometric_limit=value).validate()
    assert DispatchSettings().bolometric_limit is True


@pytest.mark.physics_invariant
def test_a_rate_above_the_power_stops_the_run():
    """The final check refuses a rate above its ceiling or a NaN and lets round-off pass."""
    limit = dispatch(_state()).diagnostics['energy']['boiloff']['rate_limit_kg_s']
    en.check_rate(limit * (1.0 + 1e-12), limit)
    en.check_rate(1e30, math.inf)
    en.check_rate(0.0, 0.0)
    refused = [(1.001 * limit, limit), (0.5 * limit, math.nan), (math.nan, limit)]
    for rate, ceiling in [*refused, (1e-300, 0.0), (5e-324, 0.0)]:
        with pytest.raises(RuntimeError, match='star and interior give'):
            en.check_rate(rate, ceiling)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'branch, state, branch_off',
    [
        *((branch, state, branch) for branch, state in OUTFLOWS),
        ('boiloff', dict(e=0.3), 'boiloff'),
        ('boiloff', STRONG_LIGHT, 'roche_overflow'),
        ('boiloff', HEAT_PAYS, 'roche_overflow'),
        ('boiloff', dict(e=0.3, T_base=4500.0), 'boiloff'),
    ],
    ids=['boil-off', 'L1', 'eccentric', 'strong light', 'heat pays', 'heat pays everywhere'],
)
def test_the_dispatcher_checks_the_power_of_the_rate_it_returns(
    monkeypatch, branch, state, branch_off
):
    """A fault between the limit and the result raises instead of passing on.

    Here the selection hands on 1.01 times the rate. The ceiling is the mean over the orbit of
    what each phase can lose, so spare power near periapsis hides no fault. Where the heat
    of the gas pays, a phase can lose the flow of the gas. With the limit off nothing is checked.
    """
    assert dispatch(_state(**state)).rate_branch == branch
    real = dispatcher.select

    def faulty(names, rates):
        winner = real(names, rates)
        rates[winner] *= 1.01
        return winner

    monkeypatch.setattr(dispatcher, 'select', faulty)
    with pytest.raises(RuntimeError, match='star and interior give'):
        dispatch(_state(**state))
    assert dispatch(_state(settings=OFF, **state)).rate_branch == branch_off


@pytest.mark.physics_invariant
def test_the_dispatcher_checks_the_power_of_an_admitted_residual(monkeypatch):
    """A residual wind at the energy limit has the same final check as boil-off.

    The gas starts as cold as the outflow and no starlight falls in, so the power of the
    interior holds the wind. A rate of 1.01 times it raises.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped', lambda_crit=0.05)
    cold = dict(settings=settings, T_surf=700.0 / 2**0.25, F_bol=0.0)
    wind = dispatch(_state(**cold))
    assert wind.flags['bolometric_residual'] is True and wind.flags['energy_limited'] is True
    limit = wind.diagnostics['energy']['boiloff']['rate_limit_kg_s']
    assert wind.mdot == pytest.approx(limit, rel=1e-12)
    real = dispatcher.select

    def faulty(names, rates):
        winner = real(names, rates)
        rates[winner] *= 1.01
        return winner

    monkeypatch.setattr(dispatcher, 'select', faulty)
    with pytest.raises(RuntimeError, match='star and interior give'):
        dispatch(_state(**cold))


@pytest.mark.physics_invariant
def test_the_labels_at_the_band_edges_use_the_limited_nozzle_rate():
    """A nozzle without power loses to the XUV wind, also in the reported band labels.

    On the close planet the nozzle wins at both edges of the collisionality band while
    star and interior pay for it. At zero starlight and interior heat the XUV wind wins.
    """
    label = 'counterfactual_labels'
    paid = dispatch(_state(**LOBE)).diagnostics['knudsen'][label]
    unpaid = dispatch(_state(F_bol=0.0, F_int=0.0, **LOBE))
    assert set(paid.values()) == {'roche_overflow'}
    assert unpaid.rate_branch.startswith('hydrodynamic')
    assert set(unpaid.diagnostics['knudsen'][label].values()) == {unpaid.regime}
