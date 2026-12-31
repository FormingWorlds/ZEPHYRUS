"""Tests for ``src/zephyrus/dispatcher.py``.

Exercises the assembled regime dispatcher end to end on synthetic
atmospheres, so the whole file carries the smoke tier (real code path, no
mocks). The properties under test:

- Totality: 200 random physically posed inputs return exactly one label, a
  finite non-negative bulk rate, per-species rates summing to it, and a
  populated diagnostics container, with no exception.
- Routing: an inflated light envelope dispatches to boil-off; a bound heavy
  atmosphere under weak XUV to hydrostatic; a light envelope under strong
  XUV to a hydrodynamic sub-label; a Roche-filling geometry to overflow.
  Below the boil-off gate the larger of the bolometric and XUV outflows
  takes the rate, so the rate falls with mass on both sides of the gate.
  Past the escape-temperature gate the larger of the wind and Jeans rates
  is dispatched, so heating the exosphere never lowers the escape.
  The L1 nozzle competes only where its flow is collisional at L1.
- The Roche screen renames a state without changing its rate, so the
  dispatched rate is continuous across the overflow boundary, and its
  subflag separates the two published overflow geometries by the extent of
  the atmosphere rather than of the photosphere.
- Cross-implementation pin: the dispatcher's energy-limited candidate
  equals the released ``EL_escape`` at the same inputs.
- Boxedness: sabotaging every diagnostics producer with garbage stubs
  leaves the verdict, the rate, and the split unchanged, so no diagnostic
  feeds control flow.
- Error contract: malformed settings and physical states raise.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import dataclasses
import itertools
import math
import re
from pathlib import Path

import numpy as np
import pytest

from zephyrus import profiles
from zephyrus import thermostat as th
from zephyrus.composition import atomize, mean_particle_mass, species_mass_amu
from zephyrus.constants import G, amu, kb, m_p
from zephyrus.dispatcher import (
    CANDIDATES,
    REGIME_LABELS,
    DispatchSettings,
    EscapeInputs,
    _nozzle_flags,
    admitted,
    dispatch,
    roche_label,
    select,
    select_outflow,
)
from zephyrus.escape import EL_escape
from zephyrus.hydrodynamic import caldiroli_efficiency, rr_chain
from zephyrus.hydrostatic import bates_extension
from zephyrus.knudsen import sigma_mixture, sonic_scale_height
from zephyrus.nozzle import Phase, isothermal_column_density, nozzle_candidate
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile, isothermal_profile, photospheric_level, wind_base_level

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

AU = 1.496e11  # m

COMPOSITIONS = [
    {'H2': 1.0},
    {'H2': 0.9, 'He': 0.1},
    {'H2O': 1.0},
    {'N2': 1.0},
    {'CO2': 1.0},
    {'CO2': 0.7, 'N2': 0.3},
    {'H2': 0.5, 'H2O': 0.5},
    {'N2': 0.8, 'O2': 0.2},
]


def _inputs(M_p, R_p, T_eq, comp, F_xuv, a=0.1 * AU, e=0.0, p_surf=1e7, p_top=1e-5, **kw):
    """Physically posed dispatch inputs on an isothermal test atmosphere."""
    prof = isothermal_profile(M_p, R_p, T_eq, comp, p_surf, p_top)
    defaults = dict(
        M_p=M_p,
        R_p=R_p,
        M_star=Ms,
        a=a,
        e=e,
        T_eq=T_eq,
        F_xuv=F_xuv,
        F_bol=1e4,
        F_int=0.5,
        kappa_photo=0.01,
        profile=prof,
    )
    defaults.update(kw)
    return EscapeInputs(**defaults)


def _inverted_profile(M_p, R_p, T_base, T_top, comp, p_surf=1e7, p_top=1e-5, n=160):
    """Hydrostatic profile whose temperature rises with altitude.

    On the isothermal builder the profile temperature equals ``T_eq``
    everywhere, so no test can tell the two apart or see the launch-level
    cancellation fail. This ramps the temperature linearly in log pressure,
    which breaks the isothermal Bernoulli argument as a real column does.
    """
    tot = sum(comp.values())
    mu = sum(x * species_mass_amu(sp) for sp, x in comp.items()) / tot * amu
    lnp = np.linspace(math.log(p_surf), math.log(p_top), n)
    frac = (lnp - lnp[0]) / (lnp[-1] - lnp[0])
    T = T_base + (T_top - T_base) * frac
    r = np.empty(n)
    r[0] = R_p
    last = n - 1
    for i in range(n - 1):
        H = kb * T[i] * r[i] ** 2 / (G * M_p * mu)
        r[i + 1] = r[i] - H * (lnp[i + 1] - lnp[i])
        if G * M_p * mu / (kb * T[i + 1] * r[i + 1]) < 2.2:
            # The same boundedness stop the isothermal builder uses: past
            # it the scale height grows faster than the radius and the
            # integration runs away instead of describing an atmosphere.
            last = i
            break
    lnp, r, T = lnp[: last + 1], r[: last + 1], T[: last + 1]
    n = last + 1
    vmr = {sp: np.full(n, x / tot) for sp, x in comp.items()}
    return Profile(p=np.exp(lnp), r=r, T=T, vmr=vmr, mmw=np.full(n, mu), kzz=None)


def _random_inputs(rng):
    """One random draw over masses, radii, temperatures, and compositions."""
    M_p = rng.uniform(0.5, 20.0) * Me
    R_p = rng.uniform(0.7, 4.0) * Re
    T_eq = rng.uniform(200.0, 2500.0)
    comp = COMPOSITIONS[rng.integers(len(COMPOSITIONS))]
    p_surf = 10 ** rng.uniform(4.0, 9.0)
    p_top = 10 ** rng.uniform(-6.0, -2.0)
    try:
        prof = isothermal_profile(M_p, R_p, T_eq, comp, p_surf, p_top)
    except ValueError:
        return None  # unbound at the surface: not a physically posed input
    return EscapeInputs(
        M_p=M_p,
        R_p=R_p,
        M_star=Ms * rng.uniform(0.3, 1.5),
        a=10 ** rng.uniform(math.log10(0.01), 0.0) * AU,
        e=rng.uniform(0.0, 0.5),
        T_eq=T_eq,
        F_xuv=0.0 if rng.random() < 0.05 else 10 ** rng.uniform(-3.0, 4.0),
        F_bol=10 ** rng.uniform(2.0, 6.0),
        F_int=10 ** rng.uniform(-2.0, 2.0),
        kappa_photo=10 ** rng.uniform(-3.0, -1.0),
        profile=prof,
        prev_regime=None
        if rng.random() < 0.7
        else ['boiloff', 'hydrodynamic:EL', 'hydrostatic'][rng.integers(3)],
        reservoirs=None
        if rng.random() < 0.5
        else {'H': 10 ** rng.uniform(15.0, 20.0), 'O': 10 ** rng.uniform(15.0, 20.0)},
        age=None if rng.random() < 0.5 else 10 ** rng.uniform(14.0, 17.5),
    )


@pytest.mark.physics_invariant
def test_totality_over_random_physical_inputs():
    """Every physically posed input returns one consistent, finite result.

    200 random draws across compositions, masses, radii, fluxes (including
    zero), eccentricities, and profile depths: one known label, a finite
    non-negative bulk rate, per-species rates summing to it, and a populated
    diagnostics container. This is the conservation and boundedness contract.
    """
    rng = np.random.default_rng(42)
    n_ok = 0
    seen = set()
    while n_ok < 200:
        inp = _random_inputs(rng)
        if inp is None:
            continue
        res = dispatch(inp)
        assert res.regime in REGIME_LABELS, res.regime
        assert math.isfinite(res.mdot)
        assert res.mdot >= 0.0
        assert all(math.isfinite(v) and v >= 0.0 for v in res.per_species.values())
        tot = sum(res.per_species.values())
        if res.mdot > 0.0:
            assert tot == pytest.approx(res.mdot, rel=1e-6, abs=0.0)
        else:
            # A zero bulk rate is still a conservation statement: nothing may
            # leave. About a quarter of the draws underflow on every branch,
            # so skipping them would leave the split unchecked.
            assert res.mdot == 0.0
            assert tot == 0.0
            assert all(v == 0.0 for v in res.per_species.values())
        assert isinstance(res.diagnostics, dict)
        assert 'knudsen' in res.diagnostics
        if res.regime.startswith('hydrodynamic'):
            # The photon count caps every XUV wind the dispatcher returns.
            assert res.mdot <= res.diagnostics['hydrodynamic']['mdot_pl'] * (1 + 1e-12)
        seen.add(res.regime)
        n_ok += 1
    # The sweep must genuinely exercise more than one branch.
    assert len(seen) >= 3, seen


def test_routing_boiloff_for_inflated_light_envelope():
    """A hot, loosely bound H2 envelope dispatches to boil-off.

    The restricted Jeans parameter sits below the activation threshold, so
    the bolometric branch owns the point: label ``boiloff``, a positive
    rate even at zero XUV flux (the driver is bolometric, not XUV), and an
    unfractionated split (fractionation stays off on this branch).
    """
    inp = _inputs(2 * Me, 2.2 * Re, 1800.0, {'H2': 1.0}, F_xuv=0.0, a=0.05 * AU)
    res = dispatch(inp)
    assert res.diagnostics['lambda_gate'] < 20.0
    assert res.regime == 'boiloff'
    assert res.mdot > 0.0
    assert 'closure' not in res.diagnostics  # no fractionation on this branch


def test_routing_hydrostatic_for_bound_heavy_atmosphere():
    """A massive CO2 atmosphere under weak XUV dispatches to hydrostatic.

    The wind's sonic point is rarefied (Knudsen number far above the
    switch), the exobase is cool against both escape temperatures, and the
    rates are per-species with the lower-limit flag: non-thermal channels
    are absent from the hydrostatic branch.
    """
    inp = _inputs(10 * Me, 1.8 * Re, 800.0, {'CO2': 1.0}, F_xuv=1.0, a=0.5 * AU)
    res = dispatch(inp)
    assert res.regime == 'hydrostatic'
    assert res.diagnostics['knudsen']['kn_sc'] > res.diagnostics['knudsen']['threshold_applied']
    assert res.flags.get('hydrostatic_lower_limit') is True
    assert res.diagnostics['hydrostatic']['gate_unstable'] is False
    # Cool against both conventions: the point is not contested either.
    assert 'contested_ion' not in res.flags


@pytest.mark.reference_pinned
def test_routing_hydrodynamic_and_el_candidate_matches_el_escape():
    """A strongly irradiated light envelope goes hydrodynamic, EL-consistent.

    The dispatcher's energy-limited candidate must equal the released
    ``EL_escape`` evaluated with the same efficiency, radii, flux, and
    tidal factor (the cross-implementation pin tying the dispatcher to the
    package's public energy-limited contract). The label carries the
    min(EL, RR, PL) winner as its sub-label.
    """
    inp = _inputs(5 * Me, 1.8 * Re, 1100.0, {'H2': 0.9, 'He': 0.1}, F_xuv=200.0, a=0.05 * AU)
    res = dispatch(inp)
    assert res.regime.startswith('hydrodynamic')
    hydro = res.diagnostics['hydrodynamic']
    # Reconstruct the EL candidate through the public entry point.
    eps = hydro['efficiency']
    r_xuv = _base_radius(inp)
    # The base sits well above the 20 mbar level here, so the two radii are told apart.
    assert r_xuv > 1.05 * photospheric_level(inp.profile, inp.settings.P_photo)[0]['r']
    ref = EL_escape(True, inp.a, inp.e, inp.M_p, inp.M_star, eps, inp.R_p, r_xuv, inp.F_xuv, 2)
    assert hydro['mdot_el'] == pytest.approx(ref, rel=1e-9, abs=0.0)
    rates = {'EL': hydro['mdot_el'], 'RR': hydro['mdot_rr'], 'PL': hydro['mdot_pl']}
    winner = min(rates, key=rates.get)
    assert res.mdot == pytest.approx(rates[winner], rel=1e-9, abs=0.0)
    assert res.regime == f'hydrodynamic:{winner}'


@pytest.mark.physics_invariant
def test_el_and_pl_share_the_base_of_the_configured_method():
    """The absorbing disk follows ``base_method`` and ``base_out_of_range``.

    On an envelope whose profile stops at 1e-3 Pa, below the Lopez base, the three
    choices give three radii: the top level, the Bates extension above it, and the
    level at 5 Pa. EL and PL use the reported base in each case, and so does the power
    absorbed in the Johnson et al. (2013) criterion. The 20 mbar radius is a fourth
    value, at least 5% away.
    """
    radii = []
    for kw in (
        {},
        dict(base_out_of_range='extend'),
        dict(base_method='fixed_pressure', P_base_fixed=5.0),
    ):
        inp = _inputs(
            1.9 * Me,
            Re,
            1000.0,
            {'H2': 0.9, 'He': 0.1},
            F_xuv=1.0,
            p_top=1e-3,
            settings=DispatchSettings(tidal=False, **kw),
        )
        diag = dispatch(inp).diagnostics
        hydro, r_base = diag['hydrodynamic'], diag['base_level']['r_m']
        disk = math.pi * r_base**2 * inp.F_xuv
        lift = G * inp.M_p / inp.R_p
        eps, eps_pl = hydro['efficiency'], hydro['efficiency_photon_limit']
        assert hydro['mdot_el'] == pytest.approx(eps * disk / lift, rel=1e-12, abs=0.0)
        assert hydro['mdot_pl'] == pytest.approx(eps_pl * disk / lift, rel=1e-12, abs=0.0)
        assert diag['johnson_q']['q_net_W'] == pytest.approx(eps * disk, rel=1e-12, abs=0.0)
        photo, _ = photospheric_level(inp.profile, inp.settings.P_photo)
        assert abs(r_base / photo['r'] - 1.0) > 0.05
        radii.append(r_base)
    top, extended, fixed = radii
    assert extended > 1.05 * top and top > 1.05 * fixed


def _record_heated_levels(monkeypatch):
    """List that receives the level of each wind temperature the dispatcher solves for."""
    levels = []
    solve = th.solve_wind_temperature

    def record(T_eq, level, *args, **kwargs):
        levels.append(level)
        return solve(T_eq, level, *args, **kwargs)

    monkeypatch.setattr(th, 'solve_wind_temperature', record)
    return levels


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'gas', [{'H2': 0.9, 'He': 0.1}, {'N2': 0.9, 'H2': 0.1}], ids=['H2', 'N2']
)
@pytest.mark.parametrize(
    'policy, p_top, nozzle',
    [('clamp', 1e-5, 'wind'), ('extend', 1e-3, 'photospheric')],
    ids=['on the profile', 'on the extension'],
)
def test_the_wind_base_stays_inside_the_hill_radius(gas, policy, p_top, nozzle, monkeypatch):
    """The base follows the shrinking Hill radius, and the wind has no step where they meet.

    A puffy envelope moves toward its star, to the orbit where its surface meets the Hill
    radius. The base is never outside, and one that was moved there raises ``base_clamped``
    with the distance to the physical base in decades. The EL rate counts the XUV on the disk
    of the base, also after the move. The gas that sets the wind temperature is the layer that
    absorbs the XUV, at one optical depth over a scale height (Lopez 2017), or at the pressure
    of the base before the move when that is deeper. The profile itself can be more than ten
    decades denser there. The three limits of the wind are compared on neighboring orbits all
    the way in: the Hill radius changes by 4% from one to the next, the EL and PL limits with
    its square, and at this flux the RR limit by less than 6%, where the density of the
    profile would give steps of up to 13% or 20%. The other outflows keep their own levels: the
    Jeans rate and the launch of the L1 transfer stay the same.
    """
    levels = _record_heated_levels(monkeypatch)
    M_p, R_p = (5 * Me, 1.76 * Re) if 'He' in gas else (1.2 * Me, 3.2 * Re)
    st = DispatchSettings(
        base_out_of_range=policy, nozzle_temperature=nozzle, power_limit=False, tidal=False
    )
    a_surface = R_p * (3.0 * Ms / M_p) ** (1.0 / 3.0)  # Hill radius at the surface
    last, moved, extended = None, 0, 0
    for x in 1.04 ** np.arange(65, 0, -1):
        inp = _inputs(
            M_p, R_p, 1500.0, gas, F_xuv=100.0, a=x * a_surface, p_top=p_top, settings=st
        )
        levels.clear()
        diag = dispatch(inp).diagnostics
        base, hydro = diag['base_level'], diag['hydrodynamic']
        ratio = base['r_m'] / diag['roche']['R_hill_periapsis']
        assert ratio <= 1.0 + 1e-12
        el = hydro['efficiency'] * math.pi * base['r_m'] ** 2 * 100.0 * R_p / (G * M_p)
        assert hydro['mdot_el'] == pytest.approx(el, rel=1e-9, abs=0.0)
        if ratio > 1.0 - 1e-12:
            moved += 1
            on_extension = bool(base['r_m'] > inp.profile.r[-1])
            extended += on_extension
            assert ('base_extended' in base['flags']) is on_extension
            decades = math.log10(base['p_Pa'] / base['p_physical_Pa'])
            assert base['flags']['base_clamped'] is True and decades > 0.0
            assert base['clamp_decades'] == pytest.approx(decades, rel=1e-12, abs=0.0)
            heated = levels[0]
            atoms = atomize(gas)
            sigma = th.front_constants(atoms)[2] * 1e-4
            weight = mean_particle_mass(atoms) * G * M_p / base['r_m'] ** 2
            floor = inp.profile.p[-1] if policy == 'clamp' else base['p_physical_Pa']
            absorbs = min(max(weight / sigma, floor), base['p_Pa'])
            assert heated['r'] == base['r_m'] and heated['T'] == base['T_K']
            assert heated['p'] == pytest.approx(absorbs, rel=1e-9, abs=0.0)
            assert heated['n'] * kb * heated['T'] == pytest.approx(absorbs, rel=1e-9, abs=0.0)
            if nozzle == 'wind':
                assert diag['nozzle']['r_launch'] > diag['roche']['R_hill_periapsis']
        limits = np.log([hydro['mdot_el'], hydro['mdot_rr'], hydro['mdot_pl']])
        own = (
            diag['hydrostatic']['rate_kg_s'],
            diag['nozzle']['T_K'],
            diag['nozzle']['r_launch'],
        )
        if last is not None:
            assert np.abs(limits - last[0]).max() < 2.1 * math.log(1.04)
            assert abs(limits[1] - last[0][1]) < 0.06
            assert own == pytest.approx(last[1], rel=1e-12, abs=0.0)
        last = limits, own
    assert 5 < moved < 64
    assert (extended > 3) is (policy == 'extend')


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'method, p_boreas',
    [('boreas', None), ('boreas', 2e-5), ('fixed_pressure', None)],
    ids=['boreas falls back to lopez', 'boreas', 'fixed pressure'],
)
def test_a_moved_base_takes_the_gas_at_its_new_radius(method, p_boreas, monkeypatch):
    """A base moved to the Hill radius has the temperature and the gas of that radius.

    The column gets hotter and changes from steam to H2 with height, so the gas at the Hill
    radius is told apart from the gas of the base before the move. The Lopez (2017) pressure
    follows that gas and the gravity there, also when BOREAS gives no answer. A pressure from
    BOREAS or from the settings, here 2e-5 Pa and below the Lopez value, stays. All three
    limits of the wind use the new radius, the one at periapsis on an eccentric orbit. With
    the surface beyond the Hill radius, the base is at the surface and the disk that absorbs
    the XUV has the Hill radius. The gas is set by hand on the radii of an H2 column, so this
    column is not in hydrostatic balance, which the interpolation does not need.
    """
    monkeypatch.setattr(profiles, '_boreas_base_pressure', lambda *args: p_boreas)
    levels = _record_heated_levels(monkeypatch)
    M_p, R_p = 5 * Me, 1.76 * Re
    column = _inverted_profile(M_p, R_p, 450.0, 900.0, {'H2': 1.0}, p_top=1e-5, n=2000)
    light = np.linspace(0.0, 1.0, column.p.size)
    vmr = {'H2': light, 'H2O': 1.0 - light}
    mmw = amu * sum(x * species_mass_amu(sp) for sp, x in vmr.items())
    column = dataclasses.replace(column, vmr=vmr, mmw=mmw)
    st = DispatchSettings(
        base_method=method, P_base_fixed=2e-5, tidal=False, nozzle_temperature='wind'
    )
    a_surface = R_p * (3.0 * Ms / M_p) ** (1.0 / 3.0)
    for x, e in ((1.3, 0.5), (0.9, 0.0)):
        a = x * a_surface / (1.0 - e)
        inp = _inputs(M_p, R_p, 700.0, {'H2': 1.0}, F_xuv=100.0, a=a, e=e, settings=st)
        inp = dataclasses.replace(inp, profile=column)
        levels.clear()
        res = dispatch(inp)
        diag = res.diagnostics
        base, heated = diag['base_level'], levels[0]
        # The wind sets the rate, and only the move clamps the base.
        assert res.rate_branch.startswith('hydrodynamic')
        assert res.flags['base_clamped'] is True
        r_new = max(x * R_p, column.r[0])
        assert base['r_m'] == heated['r'] == pytest.approx(r_new, rel=1e-12, abs=0.0)
        gas = {sp: float(np.interp(r_new, column.r, q)) for sp, q in vmr.items()}
        assert heated['vmr'] == pytest.approx(gas, rel=1e-9, abs=1e-9)
        T = float(np.interp(r_new, column.r, column.T))
        assert base['T_K'] == heated['T'] == pytest.approx(T, rel=1e-9, abs=0.0)
        p = math.exp(np.interp(r_new, column.r, np.log(column.p)))
        assert base['p_Pa'] == pytest.approx(p, rel=1e-9, abs=0.0)
        atoms = atomize(gas)
        sigma = th.front_constants(atoms)[2] * 1e-4
        lopez = mean_particle_mass(atoms) * G * M_p / r_new**2 / sigma
        kept = 2e-5 if method == 'fixed_pressure' or p_boreas else None
        assert lopez > 3.0 * 2e-5
        assert base['p_heated_Pa'] == pytest.approx(kept or lopez, rel=1e-9, abs=0.0)
        rho = base['p_heated_Pa'] * heated['mmw'] / (kb * heated['T'])
        assert heated['rho'] == pytest.approx(rho, rel=1e-9, abs=0.0)
        hydro = diag['hydrodynamic']
        per_eps = math.pi * min(r_new, x * R_p) ** 2 * 100.0 * R_p / (G * M_p)
        for name, eps in (('el', 'efficiency'), ('pl', 'efficiency_photon_limit')):
            limit = hydro[eps] * per_eps
            assert hydro[f'mdot_{name}'] == pytest.approx(limit, rel=1e-9, abs=0.0)
        rr = rr_chain(M_p, 25.0, r_new, hydro['T_wind'], atoms)['mdot_rr']
        assert hydro['mdot_rr'] == pytest.approx(rr, rel=1e-6, abs=0.0)
        free = wind_base_level(column, M_p, method=method, fixed_pressure=2e-5)[0]
        assert base['p_physical_Pa'] == pytest.approx(free['p_physical'], rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
def test_a_moved_base_on_the_extension_takes_its_temperature():
    """Where the profile ends below the Hill radius, the gas comes from the Bates extension.

    The extension warms from 700 K at the profile top toward an exobase at 1200 K.
    """
    M_p, R_p, gas = 5 * Me, 1.76 * Re, {'H2': 0.9, 'He': 0.1}
    st = DispatchSettings(base_out_of_range='extend', T_exo_value=1200.0)
    r_top = isothermal_profile(M_p, R_p, 700.0, gas, 1e7, 1.0).r[-1]
    a = 1.1 * r_top * (3.0 * Ms / M_p) ** (1.0 / 3.0)  # Hill radius 10% above the top
    inp = _inputs(M_p, R_p, 700.0, gas, F_xuv=100.0, a=a, p_top=1.0, settings=st)
    diag = dispatch(inp).diagnostics
    base = diag['base_level']
    assert base['r_m'] == pytest.approx(diag['roche']['R_hill_periapsis'], rel=1e-12, abs=0.0)
    assert base['r_m'] > inp.profile.r[-1]
    ext = bates_extension(
        inp.profile, M_p, 1200.0, gamma=st.gamma_bates, anchor_decades=st.T_anchor_decades
    )
    T = float(np.interp(base['r_m'], ext['r'], ext['T']))
    p = math.exp(np.interp(base['r_m'], ext['r'], np.log(ext['p'])))
    assert base['p_Pa'] == pytest.approx(p, rel=1e-9, abs=0.0)
    assert T > 750.0
    assert base['T_K'] == pytest.approx(T, rel=1e-9, abs=0.0)
    assert base['p_heated_Pa'] < base['p_Pa'] < 1.0


def _base_radius(inp):
    """The radius of the Lopez (2017) wind base on an input's profile."""
    base, _ = wind_base_level(inp.profile, inp.M_p)
    return base['r']


def test_photon_limit_caps_the_wind_at_its_efficiency_threshold():
    """The photon cap takes over from EL where the efficiency passes eps_PL.

    On one shared disk the photon-limited and energy-limited rates cross at
    ``eps_PL = G M_p K m_ion / (e_ion R_p)``, which the diagnostics report.
    Bisecting the efficiency on a two Earth-mass hydrogen and helium wind
    brackets the label change from ``hydrodynamic:EL`` to
    ``hydrodynamic:PL`` at that value, with the dispatched rate continuous
    across it; above it the rate stops growing with the efficiency. With
    ``photon_limit`` off the label is never PL and the rate is min(EL, RR).
    """
    comp = {'H2': 0.9, 'He': 0.1}

    def at(eps, **kw):
        st = DispatchSettings(efficiency=eps, **kw)
        return dispatch(
            _inputs(2 * Me, 1.3 * Re, 600.0, comp, F_xuv=1.0, a=0.1 * AU, settings=st)
        )

    lo, hi = 0.01, 0.6
    assert at(lo).regime == 'hydrodynamic:EL'
    assert at(hi).regime == 'hydrodynamic:PL'
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if at(mid).regime == 'hydrodynamic:EL':
            lo = mid
        else:
            hi = mid
    below, above = at(lo), at(hi)
    eps_pl = below.diagnostics['hydrodynamic']['efficiency_photon_limit']
    assert lo == pytest.approx(eps_pl, rel=1e-9, abs=0.0)
    assert below.mdot == pytest.approx(above.mdot, rel=1e-9, abs=0.0)
    assert at(0.6).mdot == pytest.approx(at(0.3).mdot, rel=1e-12, abs=0.0)
    off = at(0.6, photon_limit=False)
    hydro = off.diagnostics['hydrodynamic']
    assert off.regime in ('hydrodynamic:EL', 'hydrodynamic:RR')
    assert off.mdot == pytest.approx(
        min(hydro['mdot_el'], hydro['mdot_rr']), rel=1e-12, abs=0.0
    )
    assert off.mdot > 1.5 * at(0.6).mdot


def test_recombination_limit_removes_the_rr_candidate_only():
    """With ``recombination_limit`` off the wind is min(EL, PL), and the switch follows it.

    A one Earth-mass carbon dioxide atmosphere under 1e4 W m^-2 is
    recombination-limited by default, at about a ninth of its
    energy-limited rate. Switching the candidate off returns that energy-limited rate and
    label, and the sonic-point Knudsen number falls by the ratio of the two rates, since
    the denser wind has the same sonic radius and speed. On a five Earth-mass hydrogen
    and helium wind that is photon-limited, removing RR leaves the verdict alone and
    removing both caps returns the energy-limited rate.
    """
    co2 = dict(comp={'CO2': 1.0}, F_xuv=1.0e4, a=0.05 * AU)
    on = dispatch(_inputs(Me, Re, 1000.0, **co2))
    off = dispatch(
        _inputs(Me, Re, 1000.0, settings=DispatchSettings(recombination_limit=False), **co2)
    )
    assert on.regime == 'hydrodynamic:RR'
    assert off.regime == 'hydrodynamic:EL'
    assert off.mdot == pytest.approx(
        on.diagnostics['hydrodynamic']['mdot_el'], rel=1e-12, abs=0.0
    )
    assert off.mdot > 3.0 * on.mdot
    assert off.diagnostics['hydrodynamic']['mdot_rr'] == math.inf
    kn_on, kn_off = (x.diagnostics['knudsen']['kn_sc'] for x in (on, off))
    assert kn_off == pytest.approx(kn_on * on.mdot / off.mdot, rel=1e-9, abs=0.0)
    hhe = dict(comp={'H2': 0.9, 'He': 0.1}, F_xuv=100.0, a=0.05 * AU)
    pl = dispatch(_inputs(5 * Me, 1.8 * Re, 1100.0, **hhe))
    no_rr = dispatch(
        _inputs(
            5 * Me,
            1.8 * Re,
            1100.0,
            settings=DispatchSettings(recombination_limit=False),
            **hhe,
        )
    )
    neither = DispatchSettings(recombination_limit=False, photon_limit=False)
    bare = dispatch(_inputs(5 * Me, 1.8 * Re, 1100.0, settings=neither, **hhe))
    assert pl.regime == 'hydrodynamic:PL'
    assert no_rr.regime == 'hydrodynamic:PL'
    assert no_rr.mdot == pytest.approx(pl.mdot, rel=1e-12, abs=0.0)
    assert no_rr.diagnostics['knudsen']['kn_sc'] == pytest.approx(
        pl.diagnostics['knudsen']['kn_sc'], rel=1e-12, abs=0.0
    )
    assert bare.regime == 'hydrodynamic:EL'
    assert bare.mdot == pytest.approx(
        pl.diagnostics['hydrodynamic']['mdot_el'], rel=1e-12, abs=0.0
    )


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'comp, mass, radius, f_xuv, winner, branch',
    [
        ({'CO2': 1.0}, 1.0, 1.0, 1.0e4, 'RR', 'hydrodynamic:RR'),
        ({'CO2': 1.0}, 0.7, 0.9, 1.5, 'EL', 'hydrodynamic:EL'),
        ({'H2': 0.9, 'He': 0.1}, 5.0, 1.8, 1.0, 'PL', 'hydrodynamic:PL'),
        ({'H2': 0.9, 'He': 0.1}, 3.0, 1.7, 0.05, 'PL', 'boiloff'),
        ({'H2': 0.9, 'He': 0.1}, 1.0, 1.5, 0.05, 'PL', 'boiloff'),
    ],
    ids=['recombination-limited', 'energy-limited', 'photon-limited', 'residual', 'boil-off'],
)
def test_switch_reads_the_density_of_the_wind_that_competes(
    comp, mass, radius, f_xuv, winner, branch
):
    """The density in the sonic-point Knudsen number carries the rate of the wind.

    Inverted from the Knudsen number, the density crosses the sonic sphere at the sound
    speed with the smallest of the three limits, whichever sets it. The density of the
    recombination-limited wind would carry more than the energy or the photons pay for.
    Where another outflow wins, the density is still that of the wind.
    """
    settings = DispatchSettings(residual_mode='luminosity_capped')
    res = dispatch(_inputs(mass * Me, radius * Re, 1000.0, comp, f_xuv, settings=settings))
    assert res.rate_branch == branch
    d = res.diagnostics
    hydro, knudsen = d['hydrodynamic'], d['knudsen']
    chain = hydro['rr_chain']
    limits = {k: hydro[f'mdot_{k.lower()}'] for k in ('EL', 'RR', 'PL')}
    assert min(limits, key=limits.get) == winner
    path = knudsen['kn_sc'] * sonic_scale_height(chain['R_s'])
    n_s = 1.0 / (math.sqrt(2.0) * knudsen['sigma_c'] * path)
    flux = n_s * chain['mu_plus_wind'] * m_p * chain['c_s']
    carried = 4.0 * math.pi * chain['R_s'] ** 2 * flux
    assert carried == pytest.approx(limits[winner], rel=1e-9, abs=0.0)
    if winner != 'RR':
        assert limits['RR'] > 1.2 * carried
    if branch == 'boiloff':
        assert res.mdot > 1.2 * carried


def test_routing_roche_overflow_inside_the_hill_sphere():
    """A planet whose Hill sphere sits inside its radius overflows, flagged.

    At 0.003 au the periapsis Hill radius of a 5 Earth-mass planet drops
    below its own radius: the label is ``roche_overflow`` with the
    dynamical subflag, and the rate is finite and non-negative.
    """
    inp = _inputs(5 * Me, 1.5 * Re, 1500.0, {'H2': 1.0}, F_xuv=100.0, a=0.003 * AU)
    res = dispatch(inp)
    assert res.diagnostics['roche']['xi_ktide'] < 1.0
    assert res.regime == 'roche_overflow'
    assert res.flags.get('roche_subflag') == 'dynamical'
    assert math.isfinite(res.mdot)
    assert res.mdot >= 0.0


def test_roche_screen_renames_without_changing_the_rate():
    """Crossing the overflow boundary changes the label and not the rate.

    The screen tests the winning branch's flow radius, so both sides of the
    boundary hold the same branch and the rate must be continuous. The
    family is a luminosity-capped bolometric residual (admitted through
    ``residual_mode``) whose sonic radius crosses the Hill radius as the
    orbit widens, with the XUV rate negligible and the nozzle inapplicable,
    so the rename is the only change. So weak a wind is not a fluid, and a high
    ``kn_crit`` keeps the Jeans rate out. Bisecting in orbital distance, the
    rates on either side agree to machine precision and equal the capped
    residual. Discrimination: the Bondi-capped rate at the overflow
    geometry, which a rate-changing screen would return, bypasses the
    luminosity cap and is more than a decade larger.
    """
    comp = {'H2': 0.9, 'He': 0.1}
    admitted = DispatchSettings(residual_mode='luminosity_capped', kn_crit=50.0)

    def at(a):
        return dispatch(
            _inputs(
                3 * Me, 1.7 * Re, 1000.0, comp, F_xuv=1e-3, a=a, F_int=0.05, settings=admitted
            )
        )

    lo, hi = 0.078 * AU, 0.3 * AU
    inner = at(lo)
    assert inner.regime == 'roche_overflow'
    assert inner.diagnostics['nozzle']['applicable'] is False
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if at(mid).regime == inner.regime:
            lo = mid
        else:
            hi = mid
    below, above = at(lo), at(hi)
    assert below.regime == 'roche_overflow'
    assert above.regime == 'boiloff'
    assert below.mdot == pytest.approx(above.mdot, rel=1e-9, abs=0.0)
    bolo = below.diagnostics['bolometric']
    assert below.mdot == pytest.approx(bolo['mdot_luminosity'], rel=1e-9, abs=0.0)
    assert below.diagnostics['roche']['rate_branch'] == above.regime
    overflow_geometry_rate = min(bolo['mdot_parker'], bolo['mdot_bondi'])
    assert overflow_geometry_rate > 10.0 * below.mdot


def test_roche_subflag_separates_the_two_geometries():
    """The subflag reads the atmosphere's extent, not the photosphere's.

    Owen & Jackson (2012) separate dynamical overflow, where the atmosphere
    itself reaches the lobe, from the narrow band where only the would-be
    sonic surface does. A Mars-mass CO2 planet at 0.028 au with a 2000 K
    exobase has its extended structure outside the Hill radius while its
    photosphere sits far inside, so the subflag is dynamical even though the
    Hill sphere still encloses the planet many times over; an inflated CO2
    atmosphere whose sonic radius alone passes the Hill radius
    gets the other subflag, with its atmosphere well inside.
    """
    dyn = dispatch(
        _inputs(
            0.107 * Me,
            0.53 * Re,
            1600.0,
            {'CO2': 1.0},
            F_xuv=1e-4,
            a=0.028 * AU,
            settings=DispatchSettings(T_exo_value=2000.0),
        )
    )
    roche = dyn.diagnostics['roche']
    assert dyn.regime == 'roche_overflow'
    assert dyn.flags.get('roche_subflag') == 'dynamical'
    assert roche['xi_ktide'] > 1.0  # not the trivial planet-inside-its-lobe case
    assert roche['r_atmosphere'] > roche['R_hill_periapsis']

    # Second subflag: inside its Roche lobe, sonic surface past the Hill
    # radius, the narrow band of Owen & Jackson (2012). The lobe is the
    # comparator because it, not the Hill radius, is the critical surface.
    bound = dispatch(
        _inputs(
            0.5 * Me,
            1.3 * Re,
            900.0,
            {'CO2': 1.0},
            F_xuv=0.2,
            a=0.014 * AU,
            settings=DispatchSettings(T_exo_value=1000.0),
        )
    )
    roche_b = bound.diagnostics['roche']
    assert bound.regime == 'roche_overflow'
    assert bound.flags.get('roche_subflag') == 'no_transonic'
    assert roche_b['rate_branch'].startswith('hydrodynamic')
    assert roche_b['xi_flow'] <= 1.0  # the sonic surface is outside the Hill radius
    assert roche_b['r_atmosphere'] < bound.diagnostics['nozzle']['r_lobe']  # the gas is not
    assert roche_b['xi_ktide'] > 1.0

    # The third: the label won by the rate crossing alone, with neither
    # the atmosphere nor the flow radius reaching out. A steam envelope at
    # 0.01 au is collisional at L1 while its extent stays inside the lobe.
    neither = dispatch(
        _inputs(
            0.5 * Me,
            0.8 * Re,
            1000.0,
            {'H2O': 1.0},
            F_xuv=1e-4,
            a=0.01 * AU,
            settings=DispatchSettings(T_exo_value=1000.0),
        )
    )
    roche_n = neither.diagnostics['roche']
    assert neither.regime == 'roche_overflow'
    assert roche_n['rate_branch'] == 'roche_overflow'
    assert neither.diagnostics['nozzle']['kn_L1'] < 1.0
    assert neither.flags.get('roche_subflag') == 'neither'
    assert roche_n['r_atmosphere'] < neither.diagnostics['nozzle']['r_lobe']
    assert roche_n['xi_flow'] > 1.0


def test_nozzle_win_relabels_with_the_transfer_rate():
    """A nozzle win labels ``roche_overflow`` and carries a real transfer rate.

    A puffy sub-Neptune whose photosphere sits within a few thermal units
    of its lobe dispatches the Jackson et al. (2017) L1 rate: the label is
    ``roche_overflow``, the branch is ``roche_overflow`` too, the subflag reads
    ``dynamical`` because this envelope's extended structure itself reaches
    past the Hill sphere and the geometric reading takes precedence, the
    split is unfractionated (the nozzle is a bulk photospheric flow, not
    the closure's wind base), and ``near_roche`` stays down because it
    warns about the tidal inflation of a bound rate, which this is not.
    """
    res = dispatch(
        _inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU)
    )
    noz = res.diagnostics['nozzle']
    assert res.regime == 'roche_overflow'
    assert res.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert res.flags.get('roche_subflag') == 'dynamical'
    assert (
        res.diagnostics['roche']['r_atmosphere'] > res.diagnostics['roche']['R_hill_periapsis']
    )
    assert res.mdot == pytest.approx(noz['rate_kg_s'], rel=1e-12, abs=0.0)
    assert noz['applicable'] is True
    assert 'near_roche' not in res.flags
    assert 'closure' not in res.diagnostics
    assert sum(res.per_species.values()) == pytest.approx(res.mdot, rel=1e-9, abs=0.0)


def test_nozzle_competes_only_inside_its_domain():
    """The nozzle candidate needs applicability and a non-empty rate to win.

    Two refusals, one per condition. A bound CO2 planet's isothermal column
    reaches L1 with a density so low that the gas there is collisionless,
    so the fluid formula has no flow to describe and the candidate reports
    without competing. A residual-driven sub-Neptune at a wide orbit, with the
    residual admitted through its setting, has a nozzle candidate above
    its own dispatched rate, but the isothermal sonic radius sits inside
    the L1 distance (Jackson et al. 2017, their Figure 9), so a spherical
    wind chokes first, the candidate reports without competing, and the
    bolometric verdict stands.
    """
    empty = dispatch(_inputs(Me, Re, 700.0, {'CO2': 1.0}, F_xuv=10.0, a=0.1 * AU))
    noz = empty.diagnostics['nozzle']
    assert noz['R_sonic_over_R_L1'] >= 1.0  # the sonic criterion alone would admit it
    assert noz['kn_L1'] > 1.0e10
    assert noz['applicable'] is False
    assert noz['rate_kg_s'] == 0.0
    assert empty.regime.startswith('hydrodynamic')

    outside = dispatch(
        _inputs(
            3 * Me,
            2.0 * Re,
            1000.0,
            {'H2': 0.9, 'He': 0.1},
            F_xuv=0.1,
            a=0.12 * AU,
            settings=DispatchSettings(residual_mode='luminosity_capped'),
        )
    )
    noz_o = outside.diagnostics['nozzle']
    assert noz_o['applicable'] is False
    assert noz_o['R_sonic_over_R_L1'] < 1.0
    # The unguarded Eq. (3) average would have won; the duty-cycled rate
    # the dispatcher competes is zero, because no arc of the orbit is
    # inside the overflow description.
    assert noz_o['rate_full_orbit_kg_s'] > outside.mdot
    assert noz_o['rate_kg_s'] == 0.0
    assert noz_o['applicable_orbit_fraction'] == 0.0
    assert outside.regime == 'boiloff'


def test_nozzle_crossing_is_continuous():
    """The dispatched rate is continuous across the nozzle rate crossing.

    Where the nozzle candidate overtakes the standing branch rate the label
    changes because two rates cross, so the dispatched rate on either side
    of the bisected boundary is the same number: the boundary is a rate
    crossing, unlike the criterion boundaries (the activation gate, the
    Knudsen switch, the applicability edge), whose jumps are results.
    """

    def at(a):
        return dispatch(
            _inputs(8 * Me, 3.0 * Re, 1200.0, {'H2': 0.9, 'He': 0.1}, F_xuv=1.0, a=a)
        )

    lo, hi = 0.044 * AU, 0.046 * AU
    inner, outer = at(lo), at(hi)
    assert inner.regime == 'roche_overflow'
    assert inner.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert outer.regime == 'hydrodynamic:PL'
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if at(mid).regime == inner.regime:
            lo = mid
        else:
            hi = mid
    below, above = at(lo), at(hi)
    assert below.regime == 'roche_overflow'
    assert above.regime == 'hydrodynamic:PL'
    # Still inside both applicability conditions on the far side, so the
    # label changed because the rates crossed, not because a criterion did.
    noz = above.diagnostics['nozzle']
    assert noz['applicable'] is True and noz['kn_L1'] < 1.0 and noz['rate_kg_s'] > 0.0
    assert below.mdot == pytest.approx(above.mdot, rel=1e-6, abs=0.0)


def test_nozzle_saturation_flag_marks_lobe_contact():
    """A launch level at or beyond the lobe wins at the boundary value, flagged.

    A loose hydrogen envelope whose photospheric level sits far outside its
    shrunken lobe dispatches the saturated nozzle rate, here without the power
    limit, with ``nozzle_saturated`` raised; the unsaturated nozzle win of the puffy
    sub-Neptune family must not raise it.
    """
    saturated = dispatch(
        _inputs(
            2 * Me,
            2.5 * Re,
            1500.0,
            {'H2': 0.9, 'He': 0.1},
            F_xuv=13.4,
            a=0.015 * AU,
            p_top=1e3,
            settings=DispatchSettings(power_limit=False),
        )
    )
    assert saturated.regime == 'roche_overflow'
    assert saturated.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert saturated.flags.get('nozzle_saturated') is True
    assert saturated.diagnostics['nozzle']['saturated'] is True
    assert math.isfinite(saturated.mdot)

    unsaturated = dispatch(
        _inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU)
    )
    assert unsaturated.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert 'nozzle_saturated' not in unsaturated.flags


def test_nozzle_orbit_average_on_eccentric_wins_only():
    """An eccentric nozzle win dispatches a duty-cycled orbit average.

    The primary treats a circular, synchronously rotating donor, so both
    the quasi-static evaluation at each separation and the duty cycle over
    the arc where the overflow description applies are this module's
    conventions, and the flags make them visible on the result they
    produced. A circular win must raise neither, and its average must be
    the instantaneous rate exactly, so the convention costs nothing where
    it does not apply. The power limit is off, so the rates are the orbit
    averages themselves.
    """
    state = dict(
        M_p=3 * Me,
        R_p=2.2 * Re,
        T_eq=1000.0,
        comp={'H2': 0.9, 'He': 0.1},
        F_xuv=13.4,
        a=0.07 * AU,
        settings=DispatchSettings(power_limit=False),
    )
    ecc = dispatch(_inputs(e=0.3, **state))
    noz = ecc.diagnostics['nozzle']
    assert ecc.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert ecc.flags.get('nozzle_orbit_averaged') is True
    # The periapsis separation is the one the geometry is built on, and it
    # is not the semi-major axis: a rate taken at ``a`` instead would sit
    # 31% below the periapsis value on this state.
    assert noz['a_periapsis'] == pytest.approx(0.7 * 0.07 * AU, rel=1e-12)
    # The applicable arc surrounds periapsis, because the L1 distance grows
    # with separation while the sonic radius does not.
    assert noz['R_sonic_over_R_L1'] > 1.0 > noz['R_sonic_over_R_L1_apoapsis']
    assert 0.0 < noz['applicable_orbit_fraction'] < 1.0
    assert ecc.flags.get('nozzle_partial_orbit') is True
    # Duty-cycled below the full-orbit average, which is itself below the
    # periapsis rate: this donor is unsaturated, so the rate falls with
    # separation and periapsis is the richest phase.
    assert noz['rate_kg_s'] < noz['rate_full_orbit_kg_s'] < noz['rate_periapsis_kg_s']
    assert ecc.mdot == pytest.approx(noz['rate_kg_s'], rel=1e-12)

    circ = dispatch(_inputs(**state))
    noz_c = circ.diagnostics['nozzle']
    assert circ.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert 'nozzle_orbit_averaged' not in circ.flags
    assert 'nozzle_partial_orbit' not in circ.flags
    # At most one by construction, so this is the whole-orbit claim without
    # an equality against a float literal.
    assert noz_c['applicable_orbit_fraction'] >= 1.0
    # Every phase of a circular orbit is the same phase, so the quadrature
    # returns the instantaneous rate and the convention is free.
    assert noz_c['rate_kg_s'] == pytest.approx(noz_c['rate_periapsis_kg_s'], rel=1e-12)
    assert noz_c['rate_apoapsis_kg_s'] == pytest.approx(noz_c['rate_periapsis_kg_s'], rel=1e-12)


@pytest.mark.physics_invariant
def test_wind_launch_level_cancels_along_the_wind_column():
    """In wind mode the launch level cancels along the wind's own column.

    The Bernoulli invariance of ``rho exp(Phi / v_th^2)`` holds only when
    density and sound speed belong to one column. The wind setting launches
    from the wind base at the wind's temperature, so moving the level along
    that isothermal column must leave the rate alone. Discrimination: taking
    the density from the profile's far colder structure moves the rate by
    more than two decades over the same levels.

    The base is placed by hand because the Lopez default puts it outside the
    lobe on this planet, where the clamped rate is invariant along no column.
    """
    state = _inputs(
        3 * Me,
        2.2 * Re,
        1000.0,
        {'H2': 0.9, 'He': 0.1},
        F_xuv=13.4,
        a=0.07 * AU,
        settings=DispatchSettings(
            nozzle_temperature='wind', base_method='fixed_pressure', P_base_fixed=5.0
        ),
    )
    noz = dispatch(state).diagnostics['nozzle']
    assert not noz['saturated']
    r_ref, rho_ref, v_th = noz['r_launch'], noz['rho_launch'], noz['v_th']
    reference = noz['rate_full_orbit_kg_s']

    # The discriminator is the same closed form at the wrong sound speed,
    # the profile's own, which is inconsistent with the wind's column.
    v_cold = math.sqrt(kb * state.T_eq / noz['mu_kg'])
    on_column, cold_column = [], []
    for factor in (0.6, 0.8, 1.5, 2.5):
        r = r_ref * factor
        for bucket, speed in ((on_column, v_th), (cold_column, v_cold)):
            rho = isothermal_column_density(rho_ref, r_ref, r, state.M_p, speed)
            bucket.append(
                nozzle_candidate(
                    state.M_p,
                    state.M_star,
                    state.a,
                    state.e,
                    rho,
                    r,
                    noz['T_K'],
                    noz['mu_kg'],
                )[0]
            )
    for value in on_column:
        assert value == pytest.approx(reference, rel=0.01)
    assert max(cold_column) / min(cold_column) > 5.0


def test_nozzle_temperature_setting_selects_and_validates():
    """The nozzle temperature setting moves the diagnostic and validates.

    The default evaluates the sound speed at the photospheric level (the
    primary's construction); ``wind`` evaluates it at the thermostat's wind
    state; anything else is rejected by the settings validator.
    """
    state = dict(F_xuv=13.4, a=0.07 * AU)
    photo = dispatch(_inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, **state))
    assert photo.diagnostics['nozzle']['temperature_mode'] == 'photospheric'
    assert photo.diagnostics['nozzle']['T_K'] == pytest.approx(1000.0, rel=1e-9, abs=0.0)
    wind = dispatch(
        _inputs(
            3 * Me,
            2.2 * Re,
            1000.0,
            {'H2': 0.9, 'He': 0.1},
            settings=DispatchSettings(nozzle_temperature='wind'),
            **state,
        )
    )
    assert wind.diagnostics['nozzle']['temperature_mode'] == 'wind'
    assert wind.diagnostics['nozzle']['T_K'] == pytest.approx(
        wind.diagnostics['hydrodynamic']['T_wind'], rel=1e-9, abs=0.0
    )
    with pytest.raises(ValueError):
        DispatchSettings(nozzle_temperature='photosphere').validate()


@pytest.mark.physics_invariant
def test_residual_setting_admits_the_post_gate_candidate():
    """The bolometric residual competes past the gate only when admitted.

    Past the activation gate the candidate is reported but, by default,
    does not compete: on a contracted 3 Earth-mass hydrogen envelope the
    luminosity cap sits 4 times above the XUV rate, which the
    default dispatches with ``competes`` false. Admitted, the candidate
    dispatches as ``boiloff`` with ``bolometric_residual`` and
    ``luminosity_capped`` raised, so the modes differ by that factor
    (the discrimination). Invariants: the admitted rate is never below the
    default, since it ranges over a superset of candidates, and below the
    gate the modes agree to machine precision. An unknown mode raises.
    """
    admitted = DispatchSettings(residual_mode='luminosity_capped')
    past = dict(comp={'H2': 0.9, 'He': 0.1}, F_xuv=0.05, a=0.12 * AU)
    off = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, **past))
    on = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, settings=admitted, **past))
    assert off.diagnostics['lambda_gate'] > 20.0
    bolo_off = off.diagnostics['bolometric']
    assert off.regime.startswith('hydrodynamic')
    assert 'bolometric_residual' not in off.flags
    assert 'luminosity_capped' not in off.flags
    assert bolo_off['residual_mode'] == 'off'
    assert bolo_off['competes'] is False
    # The candidate is reported in full even though it did not compete, and
    # it is the luminosity cap that would have won by a factor of 4.
    assert bolo_off['rate_kg_s'] == pytest.approx(
        bolo_off['mdot_luminosity'], rel=1e-12, abs=0.0
    )
    assert bolo_off['rate_kg_s'] > 2.0 * off.mdot
    bolo_on = on.diagnostics['bolometric']
    assert on.regime == 'boiloff'
    assert on.flags.get('bolometric_residual') is True
    assert on.flags.get('luminosity_capped') is True
    for name in ('base_clamped', 'subcritical_sonic'):  # warnings of the wind that lost
        assert name in off.flags and name not in on.flags
    assert bolo_on['residual_mode'] == 'luminosity_capped'
    assert bolo_on['competes'] is True
    assert on.mdot == pytest.approx(bolo_off['rate_kg_s'], rel=1e-12, abs=0.0)
    assert on.mdot >= off.mdot
    # Below the gate the candidate is the rate under either mode, so the
    # setting changes nothing there and no residual flag is raised.
    below = dict(comp={'H2': 0.9, 'He': 0.1}, F_xuv=10.0, a=0.0775 * AU)
    b_off = dispatch(_inputs(Me, 1.5 * Re, 1000.0, **below))
    b_on = dispatch(_inputs(Me, 1.5 * Re, 1000.0, settings=admitted, **below))
    assert b_off.regime == 'boiloff'
    assert b_on.regime == 'boiloff'
    assert b_off.diagnostics['bolometric']['competes'] is True
    assert b_on.diagnostics['bolometric']['competes'] is True
    assert b_on.diagnostics['bolometric']['residual_mode'] == 'luminosity_capped'
    assert b_on.mdot == pytest.approx(b_off.mdot, rel=1e-12, abs=0.0)
    assert 'bolometric_residual' not in b_on.flags
    with pytest.raises(ValueError, match='residual_mode'):
        DispatchSettings(residual_mode='on').validate()


def test_activation_gate_boundary_and_the_candidate_it_reports():
    """At the threshold itself the gate is closed, and the check is on the candidate.

    The activation test is a strict inequality, so a state whose own
    ``lambda_gate`` is set as ``lambda_crit`` is past the gate: not boil-off,
    not active, and not competing under the default. The Tang timescale
    diagnostic reads the closed-form wind before the luminosity cap, so on a
    luminosity-capped state past the gate it is identical whether or not the
    residual is admitted and whether or not tides divide the cap.
    """
    comp = {'H2': 0.9, 'He': 0.1}
    envelope = {'H': 0.01 * 3 * Me * 0.75, 'He': 0.01 * 3 * Me * 0.25}
    state = dict(comp=comp, F_xuv=0.05, a=0.12 * AU, reservoirs=envelope)
    probe = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, **state))
    at = DispatchSettings(lambda_crit=probe.diagnostics['lambda_gate'])
    edge = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, settings=at, **state))
    assert edge.regime != 'boiloff'
    assert edge.diagnostics['bolometric']['active'] is False
    assert edge.diagnostics['bolometric']['competes'] is False
    admitted = DispatchSettings(residual_mode='luminosity_capped')
    on = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, settings=admitted, **state))
    assert on.mdot > 2.0 * probe.mdot
    assert probe.diagnostics['tang_timescale']['evaluated'] is True
    assert on.diagnostics['tang_timescale'] == probe.diagnostics['tang_timescale']
    # The check reads the closed-form wind, not the luminosity cap, so the
    # tidal factor that divides only the cap cannot move its verdict.
    flat = dispatch(
        _inputs(3 * Me, 1.7 * Re, 1000.0, settings=DispatchSettings(tidal=False), **state)
    )
    assert probe.diagnostics['bolometric']['binding_cap'] == 'luminosity'
    assert flat.diagnostics['tang_timescale'] == probe.diagnostics['tang_timescale']


def test_roche_rename_keeps_the_rate_under_the_default_settings():
    """The geometric rename leaves the rate continuous with the defaults.

    An inflated one Earth-mass envelope boils off with its sonic radius
    near the Hill radius, and bisecting in orbital distance brackets the
    point where the screen renames it. The nozzle stays outside its
    criterion on both sides, so the rename is the only thing that changes,
    and the rates either side agree to machine precision.
    """
    comp = {'H2': 0.9, 'He': 0.1}

    def at(a):
        return dispatch(_inputs(Me, 1.5 * Re, 1000.0, comp, F_xuv=10.0, a=a))

    lo, hi = 0.030 * AU, 0.045 * AU
    assert at(lo).regime == 'roche_overflow'
    assert at(hi).regime == 'boiloff'
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if at(mid).regime == 'roche_overflow':
            lo = mid
        else:
            hi = mid
    below, above = at(lo), at(hi)
    assert below.diagnostics['nozzle']['applicable'] is False
    assert below.diagnostics['roche']['rate_branch'] == 'boiloff'
    assert below.mdot == pytest.approx(above.mdot, rel=1e-9, abs=0.0)


def test_non_finite_fluxes_are_rejected():
    """A NaN or infinite flux raises rather than silently dropping a cap.

    ``min`` never selects a NaN, so a NaN interior flux would remove the
    luminosity cap from the candidate without any error.
    """
    for name, bad in (('F_int', math.nan), ('F_int', math.inf), ('F_xuv', math.nan)):
        kw = {name: bad}
        with pytest.raises(ValueError, match=name):
            dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, {'H2': 1.0}, **{'F_xuv': 0.1, **kw}))


def test_bolometric_diagnostics_keys_match_the_results_page():
    """The bolometric diagnostics group carries the keys the reference lists.

    The key list parsed from the row in ``docs/Reference/results.md`` must
    match the live keys on a state past the gate and one below it, so a key
    added or dropped on either side fails here.
    """
    from pathlib import Path

    page = Path(__file__).resolve().parents[1] / 'docs' / 'Reference' / 'results.md'
    row = next(
        line for line in page.read_text().splitlines() if line.startswith('| `bolometric` |')
    )
    documented = set(re.findall(r'`([A-Za-z_]+)`', row.split('|')[2]))
    assert len(documented) >= 15
    past = dispatch(
        _inputs(3 * Me, 2 * Re, 1000.0, comp={'H2': 0.9, 'He': 0.1}, F_xuv=0.1, a=0.12 * AU)
    )
    below = dispatch(
        _inputs(Me, 1.5 * Re, 1000.0, comp={'H2': 0.9, 'He': 0.1}, F_xuv=10.0, a=0.0775 * AU)
    )
    for result in (past, below):
        assert set(result.diagnostics['bolometric']) == documented


def test_nozzle_power_diagnostic_reports_the_lift_cost():
    """The lift power travels beside the two luminosities on every call.

    The nozzle carries no energy cap, so the diagnostic is what shows where
    the isothermal assumption is strained: the power to lift the dispatched
    flow to L1, against the interior luminosity and the intercepted
    instellation, present and finite whether the candidate won or lost.
    """
    for res in (
        dispatch(
            _inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU)
        ),
        dispatch(_inputs(Me, Re, 700.0, {'CO2': 1.0}, F_xuv=10.0, a=0.1 * AU)),
    ):
        noz = res.diagnostics['nozzle']
        for key in ('power_lift_W', 'L_int_W', 'L_bol_intercepted_W'):
            assert math.isfinite(noz[key])
            assert noz[key] >= 0.0
        assert noz['L_int_W'] > 0.0
        assert noz['L_bol_intercepted_W'] > 0.0


@pytest.mark.physics_invariant
def test_counterfactual_labels_are_what_a_dispatch_at_the_edge_returns():
    """The label reported at each band edge is the label a re-dispatch gets.

    Re-dispatching with the switch threshold at each edge of the Knudsen
    band must return the reported label, on a hand-picked set that includes
    a gate-open state renamed roche_overflow (where the switch decides
    nothing), two states whose Knudsen number at L1 sits inside the band
    (0.33 and 2.2), so the nozzle's own fluid condition moves with the
    edge, and on 60 random states. The labels once mapped the edge
    straight to hydrodynamic or hydrostatic, ignoring the gate, the
    unstable-exosphere row, the nozzle, and the Roche screen, and later
    held the nozzle's admission at the configured threshold.
    """
    envelope = (8 * Me, 3 * Re, 1000.0, {'H2': 0.9, 'He': 0.1})
    states = [
        _inputs(3 * Me, 2.0 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=1e-3, a=0.0775 * AU),
        _inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=0.72, a=0.0775 * AU),
        _inputs(*envelope, F_xuv=1e-4, a=0.045 * AU),
        _inputs(*envelope, F_xuv=1e-4, a=0.06 * AU),
    ]
    rng = np.random.default_rng(3)
    while len(states) < 64:
        draw = _random_inputs(rng)
        if draw is not None:
            states.append(dataclasses.replace(draw, prev_regime=None))
    straddling = 0
    for state in states:
        reported = dispatch(state).diagnostics['knudsen']['counterfactual_labels']
        for edge, label in reported.items():
            settings = DispatchSettings(kn_crit=edge)
            assert dispatch(dataclasses.replace(state, settings=settings)).regime == label
        straddling += reported[0.1] != reported[3.0]
    first = dispatch(states[0])
    assert first.regime == 'roche_overflow'
    assert set(first.diagnostics['knudsen']['counterfactual_labels'].values()) == {
        'roche_overflow'
    }
    # Inside the L1 band the nozzle drops out at the low edge and enters at the high one.
    inner, outer = (dispatch(states[i]) for i in (2, 3))
    assert (
        0.1
        < inner.diagnostics['nozzle']['kn_L1']
        < 1.0
        < outer.diagnostics['nozzle']['kn_L1']
        < 3.0
    )
    assert inner.regime == 'roche_overflow'
    assert inner.diagnostics['knudsen']['counterfactual_labels'][0.1] != 'roche_overflow'
    assert outer.diagnostics['knudsen']['counterfactual_labels'][3.0] == 'roche_overflow'
    # The band decides the label somewhere in the sample, so the check is not vacuous.
    assert straddling >= 2


@pytest.mark.physics_invariant
def test_wind_thermostat_sees_the_co2_column_above_the_base():
    """The dispatched wind temperature uses the CO2 column above the base.

    On a 1 Earth-mass CO2 atmosphere at 1 W m-2 the CO2 band cooling the
    thermostat reports equals the band evaluated with the hydrostatic
    column over the Lopez wind base, not the zero-column ceiling, and the
    wind runs hotter than the zero-column balance would leave it. The base
    is the tau = 1 level, so that column is 1 / (3 sigma) molecules for the
    three atoms of CO2 at 1e-17 cm^2 each. The hydrogen cross section with
    the mass per molecule would put it 16 times higher.
    """
    from zephyrus import thermostat as th
    from zephyrus.composition import atomize
    from zephyrus.profiles import wind_base_level

    state = _inputs(Me, Re, 600.0, {'CO2': 1.0}, F_xuv=1.0, a=0.3 * AU)
    out = dispatch(state)
    t_wind = out.diagnostics['hydrodynamic']['T_wind']
    base, _flags = wind_base_level(state.profile, state.M_p)
    elements = atomize(base['vmr'])
    column = th.overlying_co2_column(base, state.M_p)
    assert column == pytest.approx(1.0 / (3.0 * 1.0e-17), rel=1e-6, abs=0.0)  # cm^-2
    _r, covered = th.balance_at(t_wind, base, elements, 1.0, col_co2=column)
    parts = out.diagnostics['thermostat']['parts']
    assert parts['co2_band'] == pytest.approx(covered['parts']['co2_band'], rel=1e-9, abs=0.0)
    t_open, _d = th.solve_wind_temperature(state.T_eq, base, elements, 0.25)
    assert t_wind > t_open + 50.0


@pytest.mark.physics_invariant
def test_wind_state_uses_the_surface_averaged_flux():
    """The whole wind state is evaluated at F_xuv / 4, the full-surface geometry.

    The energy- and photon-limited rates spread the power a disk intercepts
    over the whole sphere. The thermostat's wind temperature, the
    recombination-limited chain, and the exobase ionization of the plasma
    gate match that at a quarter of the substellar flux. The RR rate scales
    as the square root of the flux, so the substellar value would be twice
    as large, and the substellar wind runs hotter, by about 400 K here;
    both discriminate.
    """
    from zephyrus import hydrodynamic as hy
    from zephyrus import thermostat as th
    from zephyrus.composition import atomize
    from zephyrus.constants import ergcm2stoWm2
    from zephyrus.profiles import wind_base_level

    state = _inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=10.0, a=0.05 * AU)
    out = dispatch(state)
    hydro = out.diagnostics['hydrodynamic']
    base, _flags = wind_base_level(state.profile, state.M_p)
    elements = atomize(base['vmr'])
    t_wind = hydro['T_wind']
    quarter = hy.rr_chain(state.M_p, 0.25 * state.F_xuv, base['r'], t_wind, elements)
    full = hy.rr_chain(state.M_p, state.F_xuv, base['r'], t_wind, elements)
    assert hydro['mdot_rr'] == pytest.approx(quarter['mdot_rr'], rel=1e-12, abs=0.0)
    assert full['mdot_rr'] == pytest.approx(2.0 * quarter['mdot_rr'], rel=1e-9, abs=0.0)
    column = th.overlying_co2_column(base, state.M_p)
    t_quarter, _d = th.solve_wind_temperature(
        state.T_eq, base, elements, 0.25 * state.F_xuv, col_co2=column
    )
    t_full, _d = th.solve_wind_temperature(
        state.T_eq, base, elements, state.F_xuv, col_co2=column
    )
    assert t_wind == pytest.approx(t_quarter, rel=1e-9, abs=0.0)
    assert t_full > t_quarter + 200.0
    hsd = out.diagnostics['hydrostatic']
    hnu, _e, sigma = th.front_constants(elements)
    f_exo = th.ionization_fraction(
        hsd['detail']['n_exo'] * 1e-6,
        hsd['T_exo'],
        0.25 * state.F_xuv / ergcm2stoWm2,
        hnu,
        sigma,
        th.recombination_alpha(elements, hsd['T_exo']),
    )
    assert hsd['f_plus_exo'] == pytest.approx(f_exo, rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'gas, rest, x', [('H2', 'CO', 0.5), ('N2', 'CO', 0.5), ('H2', 'He', 1e-9)]
)
def test_wind_is_continuous_in_composition(gas, rest, x):
    """A 2e-9 change of composition moves every reader of the front by under 1e-4."""
    states = []
    for y in (x - 1e-9, x + 1e-9):
        diag = dispatch(_inputs(Me, Re, 300.0, {gas: y, rest: 1 - y}, F_xuv=2.52)).diagnostics
        hydro, rr = diag['hydrodynamic'], diag['hydrodynamic']['rr_chain']
        states.append([hydro[k] for k in ('T_wind', 'mdot_pl', 'mdot_rr')])
        states[-1] += [rr['f_plus_base'], rr['hnu0_eV'], diag['hydrostatic']['f_plus_exo']]
    assert states[1] == pytest.approx(states[0], rel=1e-4, abs=0.0)
    assert 20.0 < states[0][4] < 33.7


def test_a_wind_launched_transfer_carries_the_thermostat_clamp():
    """An L1 transfer launched on the wind column reports a clamped wind temperature.

    Under nozzle_temperature = 'wind' the transfer runs at the thermostat's
    temperature, so when the thermostat clamped at its bracket edge the
    winning transfer rate inherits that clamp and the flag must reach the
    result: a dense 8.8 Earth-mass nitrogen planet on an eccentric 0.0103 au
    orbit, where collisional quenching clamps the wind high. The base is set
    at 0.03 Pa so that the transfer is a fluid at L1. Under the default
    photospheric launch the same state is hydrostatic, and the flag then
    describes the wind that the collisionality switch rejected.
    """
    state = _inputs(
        8.837 * Me,
        0.7178 * Re,
        1112.3,
        {'N2': 1.0},
        F_xuv=1.0e3,
        a=0.010296 * AU,
        e=0.316,
        F_bol=509.16,
        F_int=20.49,
        kappa_photo=0.04014,
        M_star=1.197 * Ms,
        p_surf=1.894e7,
        p_top=8.42e-5,
        settings=DispatchSettings(
            nozzle_temperature='wind', base_method='fixed_pressure', P_base_fixed=0.03
        ),
    )
    out = dispatch(state)
    assert out.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert out.diagnostics['thermostat']['clamped'] == 'high'
    assert out.flags.get('thermostat_clamped') == 'high'
    settings = dataclasses.replace(state.settings, nozzle_temperature='photospheric')
    photo = dispatch(dataclasses.replace(state, settings=settings))
    assert photo.rate_branch == 'hydrostatic'
    assert photo.flags.get('thermostat_clamped') == 'high'


@pytest.mark.physics_invariant
def test_density_at_l1_counts_the_particles_that_collide():
    """The density at L1 leaves out the electrons of a transfer launched on the ionized wind.

    The cross section is that of the neutral atoms, as at the sonic point. With the
    electrons, the density of a hydrogen wind would be twice as high.
    """
    settings = DispatchSettings(nozzle_temperature='wind', power_limit=False)
    comp = {'H2': 0.9, 'He': 0.1}
    d = dispatch(
        _inputs(3 * Me, 2.2 * Re, 1000.0, comp, 10.0, a=0.05 * AU, settings=settings)
    ).diagnostics
    noz = d['nozzle']
    heavy = d['hydrodynamic']['rr_chain']['mu_plus_wind'] * m_p
    carried = noz['n_L1_m3'] * heavy * noz['v_th'] * noz['area_m2']
    assert carried == pytest.approx(noz['rate_periapsis_kg_s'], rel=1e-9, abs=0.0)
    assert noz['mu_kg'] < 0.6 * heavy


def test_a_wind_launched_transfer_carries_the_clamp_of_the_wind_base():
    """The clamped base reaches the flags of an L1 transfer that starts on the wind column.

    The column of a 6.4 Earth-mass carbon dioxide planet ends below the wind base, and the
    thermostat finds a root, so it adds no warning.
    """
    out = dispatch(
        _inputs(
            6.4 * Me,
            3.6 * Re,
            394.0,
            {'CO2': 0.9, 'N2': 0.1},
            F_xuv=35.0,
            a=0.03 * AU,
            M_star=0.32 * Ms,
            p_surf=1.8e6,
            p_top=1e-3,
            settings=DispatchSettings(nozzle_temperature='wind'),
        )
    )
    assert out.rate_branch == 'roche_overflow'
    assert out.flags.get('base_clamped') is True and out.flags['base_clamp_decades'] > 0.5
    assert out.diagnostics['thermostat']['clamped'] is None
    assert 'thermostat_clamped' not in out.flags


@pytest.mark.physics_invariant
def test_exobase_temperature_estimator_uses_the_surface_averaged_flux():
    """The thermostat estimate of the exobase temperature is taken at F_xuv / 4.

    With T_exo_mode = 'thermostat' the exobase temperature is the heating and
    cooling balance at the profile top. Prescribing the balance at a quarter
    of the flux reproduces the dispatched exobase; prescribing it at the full
    flux does not.
    """
    from zephyrus import thermostat as th
    from zephyrus.composition import atomize

    state = _inputs(
        Me,
        Re,
        600.0,
        {'CO2': 0.99, 'H2': 0.01},
        F_xuv=1.0,
        a=0.3 * AU,
        settings=DispatchSettings(T_exo_mode='thermostat'),
    )
    prof = state.profile
    top = {
        'p': float(prof.p[-1]),
        'r': float(prof.r[-1]),
        'mmw': float(prof.mmw[-1]),
        'n': float(prof.p[-1]) / (kb * float(prof.T[-1])),
        'vmr': {sp: float(np.asarray(v)[-1]) for sp, v in prof.vmr.items()},
    }
    column = th.overlying_co2_column(top, state.M_p)
    t_quarter, _d = th.solve_wind_temperature(
        state.T_eq, top, atomize(top['vmr']), 0.25 * state.F_xuv, col_co2=column
    )
    t_full, _d = th.solve_wind_temperature(
        state.T_eq, top, atomize(top['vmr']), state.F_xuv, col_co2=column
    )
    assert t_full > t_quarter * 1.01
    got = dispatch(state).diagnostics['hydrostatic']['T_exo']
    for t_inf, match in ((t_quarter, True), (t_full, False)):
        fixed = dataclasses.replace(state, settings=DispatchSettings(T_exo_value=t_inf))
        same = dispatch(fixed).diagnostics['hydrostatic']['T_exo'] == pytest.approx(
            got, rel=1e-9, abs=0.0
        )
        assert same is match


def test_a_result_cannot_change_the_next_one():
    """Editing a returned result leaves the module and later results intact.

    The documentation group once handed out the module-level dicts
    themselves, so writing into one result changed every later call.
    """
    from zephyrus import diagnostics as dg

    state = _inputs(Me, Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=10.0)
    first = dispatch(state)
    doc = first.diagnostics['documentation']
    doc['murray_clay_exponents']['RR_numerical'] = 999.0
    doc['dayside_factors']['energy_limited'] = 999.0
    assert dg.MURRAY_CLAY_EXPONENTS['RR_numerical'] == pytest.approx(0.6, rel=1e-12, abs=0.0)
    assert dg.DAYSIDE_FACTORS['energy_limited'] == pytest.approx(0.26, rel=1e-12, abs=0.0)
    again = dispatch(state).diagnostics['documentation']
    assert again['murray_clay_exponents'] == dg.MURRAY_CLAY_EXPONENTS
    assert again['dayside_factors'] == dg.DAYSIDE_FACTORS


def test_diagnostics_are_boxed(monkeypatch):
    """Sabotaging every diagnostics producer changes no dispatch outcome.

    The container is reporting only: with every diagnostics-side producer
    stubbed to return garbage of the right shape, the regime, bulk rate, and
    per-species rates are unchanged. One state per branch, each with a rate
    of order unity or above, since a rate near the denormal floor would
    compare equal to anything and not discriminate.
    """
    states = {
        'hydrostatic': _inputs(
            0.107 * Me, 0.53 * Re, 440.0, {'CO2': 0.99, 'H2': 0.01}, F_xuv=0.01, a=0.2 * AU
        ),
        'hydrodynamic:EL': _inputs(Me, Re, 1000.0, {'N2': 1.0}, F_xuv=100.0),
        'hydrodynamic:RR': _inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=5000.0),
        'boiloff': _inputs(
            Me, 1.5 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=10.0, a=0.0775 * AU
        ),
        'roche_overflow': _inputs(
            3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU
        ),
    }
    reference = {k: dispatch(v) for k, v in states.items()}
    for expected, res in zip(states, reference.values()):
        assert res.regime == expected, (expected, res.regime)
        assert res.mdot > 1.0, (expected, res.mdot)
    nan = float('nan')
    monkeypatch.setattr('zephyrus.diagnostics.q_net_over_qc', lambda *a, **k: (nan, nan, nan))
    monkeypatch.setattr('zephyrus.diagnostics.guo_triple', lambda *a, **k: {})
    monkeypatch.setattr('zephyrus.diagnostics.erkaev_tc', lambda *a, **k: nan)
    monkeypatch.setattr('zephyrus.diagnostics.potential_screens', lambda *a, **k: {})
    monkeypatch.setattr('zephyrus.diagnostics.along_profile_fluid_check', lambda *a, **k: {})
    monkeypatch.setattr('zephyrus.diagnostics.self_consistency_screen', lambda *a, **k: {})
    monkeypatch.setattr('zephyrus.diagnostics.rate_floor_screen', lambda *a, **k: {})
    monkeypatch.setattr('zephyrus.boiloff.tang_timescale_check', lambda *a, **k: {})
    for name, inp in states.items():
        sabotaged = dispatch(inp)
        ref = reference[name]
        assert sabotaged.regime == ref.regime, name
        assert sabotaged.mdot == pytest.approx(ref.mdot, rel=1e-12, abs=0.0), name
        assert set(sabotaged.per_species) == set(ref.per_species), name
        for el, v in ref.per_species.items():
            assert sabotaged.per_species[el] == pytest.approx(v, rel=1e-12, abs=0.0), (name, el)
        assert sabotaged.flags == ref.flags, name
        # The sabotage genuinely reached the container.
        assert sabotaged.diagnostics['guo_triple'] == {}


def test_hysteresis_memory_moves_the_threshold():
    """A previous regime label activates the hysteresis window, flagged.

    With no memory the sharp threshold applies; with a hydrodynamic
    previous label the applied threshold rises by the window factor, and
    the flag records that the memory was consumed.
    """
    inp = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0)
    sharp = dispatch(inp)
    assert 'hysteresis_active' not in sharp.flags
    assert sharp.diagnostics['knudsen']['threshold_applied'] == pytest.approx(1.0)
    inp2 = _inputs(
        5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, prev_regime='hydrodynamic:EL'
    )
    remembered = dispatch(inp2)
    assert remembered.flags.get('hysteresis_active') is True
    assert remembered.diagnostics['knudsen']['threshold_applied'] == pytest.approx(1.5)
    # After a boil-off the switch stays sharp, and the flag says so.
    after_boiloff = dispatch(
        _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, prev_regime='boiloff')
    )
    assert 'hysteresis_active' not in after_boiloff.flags
    assert after_boiloff.diagnostics['knudsen']['threshold_applied'] == pytest.approx(1.0)
    # After a hydrostatic state the window narrows the threshold, flagged too.
    after_jeans = dispatch(
        _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, prev_regime='hydrostatic')
    )
    assert after_jeans.flags.get('hysteresis_active') is True
    assert after_jeans.diagnostics['knudsen']['threshold_applied'] == pytest.approx(1.0 / 1.5)
    # A string that is not a label would silently leave the switch sharp.
    for bad in ('Hydrodynamic:EL', 'hydrodynamic', 'wind'):
        with pytest.raises(ValueError, match='prev_regime'):
            dispatch(_inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, prev_regime=bad))


def test_hysteresis_remembers_a_wind_the_roche_screen_renamed():
    """A wind renamed roche_overflow is remembered as a wind.

    An 8 Earth-mass, 1.43 Earth-radius steam and hydrogen envelope on an
    eccentric 0.0135 au orbit: its recombination-limited wind passes the
    Hill radius and is renamed, with a sonic-point Knudsen number of 0.195.
    At a switch threshold of 0.15 the wind is rarefied without memory, so
    the hysteresis window (0.225) is what keeps it. The memory is the result's
    rate_branch; the renamed label carried none, and the state dropped to a
    hydrostatic rate more than nine decades below the wind (seventeen here).
    """
    state = _inputs(
        8.02 * Me,
        1.431 * Re,
        1794.0,
        {'H2': 0.5, 'H2O': 0.5},
        F_xuv=25.0,
        a=0.0135 * AU,
        e=0.328,
        F_bol=3.47e5,
        F_int=3.23,
        kappa_photo=0.00166,
        M_star=0.953 * Ms,
        p_surf=8.34e7,
        p_top=1.46e-6,
    )
    wind = dispatch(state)
    assert (wind.regime, wind.rate_branch) == ('roche_overflow', 'hydrodynamic:RR')
    assert wind.rate_branch == wind.diagnostics['roche']['rate_branch']
    assert 0.15 < wind.diagnostics['knudsen']['kn_sc'] < 0.225
    settings = DispatchSettings(kn_crit=0.15)
    kept = dispatch(dataclasses.replace(state, settings=settings, prev_regime=wind.rate_branch))
    assert (kept.regime, kept.rate_branch) == ('roche_overflow', 'hydrodynamic:RR')
    assert kept.flags.get('hysteresis_active') is True
    assert kept.diagnostics['knudsen']['threshold_applied'] == pytest.approx(0.225)
    forgot = dispatch(dataclasses.replace(state, settings=settings, prev_regime=wind.regime))
    assert forgot.regime == 'hydrostatic'
    assert 'hysteresis_active' not in forgot.flags
    assert forgot.mdot < 1e-9 * kept.mdot


def test_base_out_of_range_extend_mode():
    """A profile too shallow for the wind base extends instead of clamping.

    On a profile truncated at 0.01 Pa the physical Lopez base lies above
    the top: the default policy clamps (flagged, with the distance in
    decades); the extend policy evaluates the base on the extended upper
    structure instead, replacing the clamp flag with ``base_extended`` and
    placing the base at a lower pressure than the profile top. Either way
    the diagnostics report the pressure the base method requested. The
    flags reach the result when the wind, which stands on that base, wins the
    rate at 30 W m-2, and also at 1 W m-2, where the switch rejects the wind
    and the same state is hydrostatic.
    """
    quiet = dispatch(_inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, p_top=1e-2))
    assert quiet.regime == 'hydrostatic'
    assert quiet.flags.get('base_clamped') is True and 'base_clamp_decades' in quiet.flags
    assert quiet.diagnostics['base_level']['flags'].get('base_clamped') is True
    inp_clamp = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=30.0, p_top=1e-2)
    res_clamp = dispatch(inp_clamp)
    assert res_clamp.regime == 'hydrodynamic:EL'
    assert res_clamp.flags.get('base_clamped') is True
    assert res_clamp.flags['base_clamp_decades'] > 0.0
    # The clamped base sits at the profile top, above its own target, and
    # the recorded distance is the gap between the two. A diagnostic that
    # echoed the clamped level instead would give a zero distance here.
    base_clamp = res_clamp.diagnostics['base_level']
    assert base_clamp['p_Pa'] == pytest.approx(1e-2, rel=1e-9, abs=0.0)
    assert base_clamp['p_physical_Pa'] < base_clamp['p_Pa']
    decades = np.log10(base_clamp['p_Pa'] / base_clamp['p_physical_Pa'])
    assert decades == pytest.approx(res_clamp.flags['base_clamp_decades'], rel=1e-9, abs=0.0)
    settings = DispatchSettings(base_out_of_range='extend')
    inp_ext = _inputs(
        5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=30.0, p_top=1e-2, settings=settings
    )
    res_ext = dispatch(inp_ext)
    assert res_ext.flags.get('base_extended') is True
    assert 'base_clamped' not in res_ext.flags
    assert res_ext.diagnostics['base_level']['p_Pa'] < 1e-2
    # On the extension the base reaches its target, so the two agree.
    base_ext = res_ext.diagnostics['base_level']
    assert base_ext['p_physical_Pa'] == pytest.approx(base_ext['p_Pa'], rel=1e-9, abs=0.0)


def test_fractionation_toggle_and_split_protocol():
    """The hydrodynamic split follows the fractionation toggle.

    With fractionation on, a hydrodynamic verdict carries the closure
    diagnostics and per-element rates that need not follow the base mass
    fractions; with it off, the split is unfractionated (flagged when it
    falls back to the base composition), and both sum to the bulk rate.
    """
    on = dispatch(
        _inputs(5 * Me, 1.8 * Re, 1100.0, {'H2': 0.9, 'He': 0.1}, F_xuv=200.0, a=0.05 * AU)
    )
    assert on.regime.startswith('hydrodynamic')
    assert 'closure' in on.diagnostics
    assert sum(on.per_species.values()) == pytest.approx(on.mdot, rel=1e-6, abs=0.0)
    settings = DispatchSettings(fractionate=False)
    off = dispatch(
        _inputs(
            5 * Me,
            1.8 * Re,
            1100.0,
            {'H2': 0.9, 'He': 0.1},
            F_xuv=200.0,
            a=0.05 * AU,
            settings=settings,
        )
    )
    assert off.regime.startswith('hydrodynamic')
    assert 'closure' not in off.diagnostics
    assert off.flags.get('split_from_base_composition') is True
    assert sum(off.per_species.values()) == pytest.approx(off.mdot, rel=1e-6, abs=0.0)


@pytest.mark.physics_invariant
def test_rock_vapour_trace_species_dispatch_with_fractionation():
    """Trace rock-vapour species do not stop a fractionated dispatch.

    CO2 with 1 percent HCl and N2 with 1 percent KCl are atmospheres a
    coupled run can pass in, and neither Cl nor K has a kinetic diameter.
    With fractionation on, each hydrodynamic verdict returns a finite rate
    equal to the unfractionated one (the split never moves the bulk rate),
    per-element rates summing to it, and the substituted elements named in
    the flags.
    """
    for comp, subs in (
        ({'CO2': 0.99, 'HCl': 0.01}, ['Cl']),
        ({'N2': 0.99, 'KCl': 0.01}, ['Cl', 'K']),
    ):
        for f_xuv in (10.0, 1.0e3):
            on = dispatch(_inputs(Me, Re, 1000.0, comp, F_xuv=f_xuv, a=0.0775 * AU))
            off = dispatch(
                _inputs(
                    Me,
                    Re,
                    1000.0,
                    comp,
                    F_xuv=f_xuv,
                    a=0.0775 * AU,
                    settings=DispatchSettings(fractionate=False),
                )
            )
            assert on.regime in REGIME_LABELS and on.regime.startswith('hydrodynamic')
            assert math.isfinite(on.mdot) and on.mdot > 0.0
            assert on.mdot == pytest.approx(off.mdot, rel=1e-12, abs=0.0)
            assert sum(on.per_species.values()) == pytest.approx(on.mdot, rel=1e-9, abs=0.0)
            assert on.flags.get('substituted_bij') == subs
            assert 'substituted_bij' not in off.flags


@pytest.mark.physics_invariant
def test_xuv_wind_competes_below_the_boiloff_gate():
    """Below the activation gate the stronger of the two outflows sets the rate.

    Owen & Schlichting (2024, Sect. 2.1.3) give the rate to photoevaporation
    when the XUV-driven wind is stronger than the bolometric one. On a
    hydrogen envelope of 1 R_E at T_eq = 1000 K and F_xuv = 1e4 W m-2 the
    XUV wind wins from Lambda of about 15 up to the gate, so a planet 1
    percent lighter than the gate must not lose mass 95 times more slowly.
    Every state below the gate dispatches the larger candidate, a winning
    wind is split by the closure, and at 1 W m-2 and below the boil-off rate
    still wins below the gate and the rate falls with mass across it. At 10
    and 1e4 W m-2 the rate can rise with mass, but only as a
    recombination-limited wind whose base is clamped to the end of the
    column. Without XUV the bolometric rate
    stands alone.
    """
    hhe = {'H2': 0.9, 'He': 0.1}
    masses = np.linspace(1.3, 2.0, 15)  # Lambda 13 to 25 across the gate
    rises = {}
    for f_xuv in (1.0e4, 10.0, 1.0):
        out = [
            dispatch(_inputs(m * Me, Re, 1000.0, hhe, F_xuv=f_xuv, a=0.0775 * AU))
            for m in masses
        ]
        rising = [(a, b) for a, b in zip(out, out[1:]) if b.mdot > a.mdot * (1.0 + 1e-12)]
        rises[f_xuv] = len(rising)
        for _, b in rising:
            assert b.regime == 'hydrodynamic:RR'
            assert b.flags.get('base_clamped') is True
        lams = [o.diagnostics['lambda_gate'] for o in out]
        assert lams[0] < 20.0 < lams[-1]
        for o in out:
            if o.diagnostics['bolometric']['active']:
                h = o.diagnostics['hydrodynamic']
                xuv = min(h['mdot_el'], h['mdot_rr'], h['mdot_pl'])
                best = max(xuv, o.diagnostics['bolometric']['rate_kg_s'])
                assert o.mdot == pytest.approx(best, rel=1e-12, abs=0.0)
    assert rises[1.0] == 0 and rises[1.0e4] > 0
    below = dispatch(_inputs(1.70 * Me, Re, 1000.0, hhe, F_xuv=1.0e4, a=0.0775 * AU))
    above = dispatch(_inputs(1.75 * Me, Re, 1000.0, hhe, F_xuv=1.0e4, a=0.0775 * AU))
    assert below.diagnostics['bolometric']['active']
    assert below.regime == 'hydrodynamic:RR'
    assert below.mdot > 50.0 * below.diagnostics['bolometric']['rate_kg_s']
    assert 'closure' in below.diagnostics
    assert above.mdot == pytest.approx(below.mdot, rel=0.2, abs=0.0)
    # Discrimination: at 0.1 W m-2 the boil-off rate still dominates below the
    # gate, and the gate keeps its downward jump.
    low = dispatch(_inputs(1.70 * Me, Re, 1000.0, hhe, F_xuv=0.1, a=0.0775 * AU))
    low_above = dispatch(_inputs(1.75 * Me, Re, 1000.0, hhe, F_xuv=0.1, a=0.0775 * AU))
    assert low.regime == 'boiloff'
    assert low_above.mdot < 0.2 * low.mdot
    # Limit input: with no XUV the bolometric candidate is the only outflow.
    dark = dispatch(_inputs(1.70 * Me, Re, 1000.0, hhe, F_xuv=0.0, a=0.0775 * AU))
    assert dark.regime == 'boiloff'
    assert dark.mdot == pytest.approx(low.mdot, rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
def test_unstable_exosphere_never_escapes_slower_than_a_stable_one():
    """Past the escape-temperature gate the wind competes with the Jeans rate.

    An exobase hotter than half its escape temperature is unstable, and
    neither candidate is built for it (Volkov et al. 2011: below a Jeans
    parameter of about 2 the kinetic rate sits near the free-evaporation
    flux), so heating must not lower the rate. On a 5 M_E, 1.6 R_E hydrogen
    envelope with no XUV the wind rate is
    zero, so the gate must keep the Jeans rate: the rate rises with T_exo
    across the gate and the flag marks the unstable side only. On an Earth-mass
    steam atmosphere under the plasma gate the wind is the larger candidate
    and takes the rate and the label, which rules out always keeping Jeans.
    """
    hhe = {'H2': 0.9, 'He': 0.1}
    t_exos = (1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 6000.0, 12000.0)
    out = [
        dispatch(
            _inputs(
                5 * Me,
                1.6 * Re,
                1000.0,
                hhe,
                F_xuv=0.0,
                a=0.0775 * AU,
                settings=DispatchSettings(T_exo_value=t),
            )
        )
        for t in t_exos
    ]
    rates = [o.mdot for o in out]
    assert all(b >= a for a, b in zip(rates, rates[1:]))
    unstable = [o.diagnostics['hydrostatic']['gate_unstable'] for o in out]
    assert unstable[0] is False and unstable[-1] is True
    for o, u in zip(out, unstable):
        assert bool(o.flags.get('gate_rerouted')) == u
        if u:
            assert o.regime == 'hydrostatic'
            assert o.mdot == pytest.approx(
                o.diagnostics['hydrostatic']['rate_kg_s'], rel=1e-12, abs=0.0
            )
            assert o.mdot > 1.0e4  # kg/s; the zero wind rate would fail this
    # Discrimination: where the wind is larger it wins under the gate.
    steam = dispatch(
        _inputs(
            Me,
            Re,
            400.0,
            {'H2O': 1.0},
            F_xuv=0.01,
            a=0.5 * AU,
            settings=DispatchSettings(T_exo_value=15000.0, gate='plasma'),
        )
    )
    h = steam.diagnostics['hydrodynamic']
    wind = min(h['mdot_el'], h['mdot_rr'], h['mdot_pl'])
    assert steam.flags.get('gate_rerouted') is True
    assert steam.regime.startswith('hydrodynamic')
    assert wind > 1.5 * steam.diagnostics['hydrostatic']['rate_kg_s']
    assert steam.mdot == pytest.approx(wind, rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
def test_nozzle_needs_a_collisional_flow_at_l1():
    """Bound planets whose gas is collisionless at L1 keep their own label.

    The Jackson et al. (2017) rate assumes a fluid column out to L1. An
    Earth-mass steam atmosphere at 1000 K with no XUV has an isothermal
    column whose density at L1 implies a Knudsen number of order 1e37 there,
    so the candidate must not compete and the state stays hydrostatic; a
    Mars-mass CO2 planet under weak XUV likewise. Raising the threshold far
    above those values restores the old overflow label, which shows the
    collisionality condition, not some other change, removed it. A puffy
    sub-Neptune near its lobe is collisional at L1 by eight decades and
    keeps its overflow win.
    """
    steam_in = _inputs(Me, Re, 1000.0, {'H2O': 1.0}, F_xuv=0.0, a=0.0775 * AU)
    steam = dispatch(steam_in)
    noz = steam.diagnostics['nozzle']
    assert steam.regime == 'hydrostatic'
    assert noz['R_sonic_over_R_L1'] >= 1.0
    assert noz['kn_L1'] > 1.0e30
    assert noz['applicable'] is False and noz['rate_kg_s'] == 0.0
    # The reported density is the one the rate implies at L1.
    assert noz['n_L1_m3'] * noz['v_th'] * noz['area_m2'] * noz['mu_kg'] == pytest.approx(
        noz['rate_periapsis_kg_s'], rel=1e-12, abs=0.0
    )
    assert noz['H_L1_m'] == pytest.approx(
        math.sqrt(noz['area_m2'] / (2.0 * math.pi)), rel=1e-12, abs=0.0
    )
    lax = dispatch(
        _inputs(
            Me,
            Re,
            1000.0,
            {'H2O': 1.0},
            F_xuv=0.0,
            a=0.0775 * AU,
            settings=DispatchSettings(kn_crit=1.0e40),
        )
    )
    assert lax.regime == 'roche_overflow'
    assert lax.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    mars = dispatch(
        _inputs(
            0.107 * Me,
            0.53 * Re,
            1000.0,
            {'CO2': 1.0},
            F_xuv=0.01,
            a=0.0775 * AU,
            settings=DispatchSettings(T_exo_value=1000.0),
        )
    )
    assert mars.regime != 'roche_overflow'
    assert mars.diagnostics['nozzle']['kn_L1'] > 1.0
    puffy = dispatch(
        _inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU)
    )
    assert puffy.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    assert puffy.diagnostics['nozzle']['kn_L1'] < 1.0e-6


CONDITIONS = list(itertools.product((False, True), repeat=5))


@pytest.mark.physics_invariant
def test_admission_rule_over_every_condition():
    """Each candidate is admitted exactly where the admission rule says.

    The regimes page states the rule: the Jeans rate with the gate closed and
    the wind rarefied, the bolometric rate with the gate open, the XUV wind
    with the gate open or the wind collisional or the exosphere unstable, the
    residual with the gate closed and the setting admitting it, the nozzle
    where it applies. All 32 combinations are checked, the result is never
    empty and keeps the tie order, and every condition changes the admitted
    set somewhere, so none of the five tests is dead.
    """
    for g, k, u, c, n in CONDITIONS:
        adm = admitted(g, k, u, c, n)
        assert ('hydrostatic' in adm) == (not g and not k)
        assert ('boiloff' in adm) == g
        assert ('hydrodynamic' in adm) == (g or k or u)
        assert ('residual' in adm) == (not g and c)
        assert ('nozzle' in adm) == n
        assert adm and list(adm) == [x for x in CANDIDATES if x in adm]
    for i in range(5):
        flips = 0
        for cond in CONDITIONS:
            other = list(cond)
            other[i] = not other[i]
            flips += set(admitted(*cond)) != set(admitted(*other))
        assert flips > 0, i
    # The unstable exosphere matters only with the gate closed and the wind
    # rarefied, which is where the escape-temperature gate sits.
    for g, k, c, n in itertools.product((False, True), repeat=4):
        if g or k:
            assert admitted(g, k, False, c, n) == admitted(g, k, True, c, n)


@pytest.mark.physics_invariant
def test_selection_takes_the_largest_admitted_rate():
    """The dispatched candidate is the admitted one with the largest rate.

    Every combination of conditions against all 24 orderings of four distinct
    rates (the residual carries the bolometric rate): the winner is admitted,
    its rate is the admitted maximum, admitting one more candidate never
    lowers the dispatched rate, and every candidate wins somewhere. On a tie
    the earlier entry of the table wins.
    """
    wins = set()
    for g, k, u, c, n in CONDITIONS:
        adm = admitted(g, k, u, c, n)
        for perm in itertools.permutations((1.0, 2.0, 3.0, 4.0)):
            rates = dict(
                hydrostatic=perm[0],
                boiloff=perm[1],
                hydrodynamic=perm[2],
                residual=perm[1],
                nozzle=perm[3],
            )
            win = select(adm, rates)
            wins.add(win)
            assert win in adm
            assert rates[win] == max(rates[x] for x in adm)
            for i in range(5):
                bigger = list((g, k, u, c, n))
                bigger[i] = not bigger[i]
                adm_b = admitted(*bigger)
                if set(adm) < set(adm_b):
                    assert rates[select(adm_b, rates)] >= rates[win]
        tie = dict.fromkeys(CANDIDATES, 1.0)
        assert select(adm, tie) == adm[0]
    assert wins == set(CANDIDATES)
    # The residual and the gate-open bolometric rate share one rate but never
    # one state, so the tie between them is never decided.
    assert not any({'boiloff', 'residual'} <= set(admitted(*cond)) for cond in CONDITIONS)


def test_selection_refuses_a_rate_that_is_not_finite():
    """An admitted NaN, infinite, or negative rate raises instead of winning.

    A NaN fails every comparison, so a first-listed NaN candidate would keep
    the label against any finite rival and ship a NaN bulk rate.
    """
    adm = ('hydrostatic', 'hydrodynamic')
    for bad in (math.nan, math.inf, -1.0):
        with pytest.raises(ValueError, match="candidate 'hydrostatic'"):
            select(adm, {'hydrostatic': bad, 'hydrodynamic': 5.0})
    # A candidate that is not admitted is not inspected.
    assert select(('hydrodynamic',), {'hydrostatic': math.nan, 'hydrodynamic': 5.0}) == (
        'hydrodynamic'
    )


@pytest.mark.physics_invariant
def test_roche_label_over_its_inputs():
    """The Roche screen renames on geometry or a nozzle win, never otherwise.

    Over flow-radius ratios on both sides of 1 and of the 1.5 warning line,
    Hill-to-planet ratios on both sides of 1, and both values of the nozzle
    win and of the atmosphere reaching the lobe: the rename fires exactly on
    the three routes, the subflag reads the geometry in precedence order
    (dynamical, then no transonic solution, then neither), the near-miss
    warning appears only on states not renamed, and every outcome occurs.
    """
    seen = set()
    for xi_flow, xi_k, won, reach in itertools.product(
        (0.5, 1.0, 1.2, 2.0), (0.5, 1.0, 2.0), (False, True), (False, True)
    ):
        renamed, sub, near = roche_label(xi_flow, xi_k, won, reach)
        assert renamed == (xi_flow <= 1.0 or xi_k <= 1.0 or won)
        if renamed:
            expected = (
                'dynamical'
                if (xi_k <= 1.0 or reach)
                else ('no_transonic' if xi_flow <= 1.0 else 'neither')
            )
            assert sub == expected and near is False
        else:
            assert sub is None and near == (xi_flow < 1.5)
        seen.add((renamed, sub, near))
    assert seen == {
        (True, 'dynamical', False),
        (True, 'no_transonic', False),
        (True, 'neither', False),
        (False, None, True),
        (False, None, False),
    }
    # Round-off at the Hill radius does not drop the label, and a real gap does.
    assert roche_label(1.0 + 1e-12, 5.0, False, True) == (True, 'dynamical', False)
    assert roche_label(1.0 + 1e-6, 5.0, False, True) == (False, None, True)


def test_regimes_page_table_matches_the_admission_rule():
    """The admission table printed on the regimes page is the one the code runs.

    Each row of the page's decision table (boil-off criterion met, wind collisional,
    exosphere unstable, admitted candidates) is expanded over its ``any``
    entries and compared with ``admitted``; the four rows cover all eight
    combinations once; and the page's tie-order sentence lists the
    candidates in the order the code breaks ties.
    """
    page = (Path(__file__).parents[1] / 'docs' / 'Explanations' / 'regimes.md').read_text()
    header = '| Boil-off criterion met | Wind collisional | Exosphere unstable | Admitted |'
    assert header in page
    lines = page[page.index(header) :].splitlines()[2:]
    rows = []
    for line in lines:
        if not line.startswith('|'):
            break
        rows.append([cell.strip() for cell in line.strip('|').split('|')])
    assert len(rows) == 4
    covered = []
    for g_txt, k_txt, u_txt, names in rows:
        listed = set(re.findall(r'`([a-z]+)`', names))
        assert listed
        for g, k, u in itertools.product(
            *[
                {'yes': (True,), 'no': (False,), 'any': (False, True)}[t]
                for t in (g_txt, k_txt, u_txt)
            ]
        ):
            assert set(admitted(g, k, u, False, False)) == listed, (g, k, u)
            covered.append((g, k, u))
    assert sorted(covered) == sorted(itertools.product((False, True), repeat=3))
    order = re.search(r'Ties go to the earliest of (.*?)\.', page)
    assert order is not None
    assert re.findall(r'`([a-z]+)`', order.group(1)) == list(CANDIDATES)


# One state per routing path: (gate open, wind collisional, exosphere unstable
# with the gate closed and the wind rarefied, winner, renamed by the Roche
# screen), then mass and radius in Earth units, T_eq, composition, F_xuv,
# a in au, e, T_exo, residual_mode, gate.
ROUTING_WITNESSES = [
    (
        (False, False, False, 'hydrostatic', False),
        8.535,
        0.4473,
        504.8,
        {'CO2': 0.99, 'H2': 0.01},
        1822.0,
        0.4116,
        0.0,
        589.3,
        'off',
        'plasma',
    ),
    (
        (False, False, False, 'hydrostatic', True),
        5.0,
        1.5,
        1000.0,
        {'H2': 0.9, 'He': 0.1},
        0.0,
        0.014,
        0.0,
        2900.0,
        'off',
        'neutral',
    ),
    (
        (False, False, False, 'nozzle', False),
        2.875,
        1.966,
        354.6,
        {'CO2': 1.0},
        0.0145,
        0.0084,
        0.0,
        1000.0,
        'off',
        'neutral',
    ),
    (
        (False, False, True, 'hydrodynamic', False),
        1.0,
        0.8,
        400.0,
        {'H2O': 1.0},
        0.03,
        0.02,
        0.0,
        25000.0,
        'off',
        'plasma',
    ),
    (
        (False, False, True, 'hydrodynamic', True),
        1.0,
        0.8,
        400.0,
        {'H2O': 1.0},
        0.03,
        0.007,
        0.0,
        25000.0,
        'off',
        'plasma',
    ),
    (
        (False, False, True, 'hydrostatic', False),
        0.4041,
        3.858,
        265.0,
        {'CO2': 0.7, 'N2': 0.3},
        0.0004713,
        0.2599,
        0.0,
        28320.0,
        'luminosity_capped',
        'plasma',
    ),
    (
        (False, False, True, 'hydrostatic', True),
        0.08948,
        0.7528,
        631.9,
        {'CO2': 0.7, 'N2': 0.3},
        0.0005217,
        0.03512,
        0.3141,
        2378.0,
        'luminosity_capped',
        'neutral',
    ),
    (
        (False, False, True, 'nozzle', False),
        1.493,
        2.078,
        399.2,
        {'H2O': 0.7, 'H2': 0.3},
        2.11e-7,
        0.0126,
        0.0,
        17648.0,
        'off',
        'neutral',
    ),
    (
        (False, True, None, 'hydrodynamic', False),
        3.115,
        0.4693,
        375.2,
        {'N2': 1.0},
        5121.0,
        0.4012,
        0.0,
        18920.0,
        'off',
        'plasma',
    ),
    (
        (False, True, None, 'hydrodynamic', True),
        5.0,
        1.54,
        750.0,
        {'N2': 0.8, 'O2': 0.2},
        320.0,
        0.0095,
        0.09,
        1000.0,
        'off',
        'neutral',
    ),
    (
        (False, True, None, 'nozzle', False),
        8.0,
        3.0,
        900.0,
        {'H2': 0.9, 'He': 0.1},
        10.0,
        0.016,
        0.0,
        1000.0,
        'off',
        'neutral',
    ),
    (
        (False, True, None, 'residual', False),
        5.633,
        1.938,
        1531.0,
        {'H2': 0.9, 'He': 0.1},
        0.06176,
        0.2043,
        0.0,
        1884.0,
        'luminosity_capped',
        'neutral',
    ),
    (
        (False, True, None, 'residual', True),
        2.809,
        2.068,
        736.9,
        {'H2': 0.9, 'He': 0.1},
        0.08644,
        0.1053,
        0.0,
        916.5,
        'luminosity_capped',
        'neutral',
    ),
    (
        (True, None, None, 'boiloff', False),
        0.2308,
        0.6232,
        1040.0,
        {'H2': 0.9, 'He': 0.1},
        24.79,
        0.3746,
        0.0,
        9719.0,
        'luminosity_capped',
        'neutral',
    ),
    (
        (True, None, None, 'boiloff', True),
        1.0,
        1.3,
        1200.0,
        {'H2': 0.9, 'He': 0.1},
        1000.0,
        0.005,
        0.0,
        1000.0,
        'off',
        'neutral',
    ),
    (
        (True, None, None, 'hydrodynamic', False),
        0.4957,
        2.498,
        1899.0,
        {'N2': 1.0},
        3995.0,
        0.3103,
        0.0,
        3528.0,
        'luminosity_capped',
        'neutral',
    ),
    (
        (True, None, None, 'hydrodynamic', True),
        2.0,
        1.05,
        1200.0,
        {'H2': 0.9, 'He': 0.1},
        30000.0,
        0.0345,
        0.0,
        700.0,
        'off',
        'neutral',
    ),
    (
        (True, None, None, 'nozzle', False),
        0.07648,
        3.825,
        768.3,
        {'N2': 1.0},
        83.36,
        0.01566,
        0.2143,
        21270.0,
        'luminosity_capped',
        'neutral',
    ),
]
# Paths the table admits but no state has shown: the residual winning on the
# rarefied side. In searches over hydrogen envelopes just past the gate, the
# Jeans rate of the extended exobase stayed at least 5 times larger.
UNWITNESSED = {
    (False, False, True, 'residual', False),
    (False, False, True, 'residual', True),
    (False, False, False, 'residual', False),
    (False, False, False, 'residual', True),
}


def test_every_routing_path_has_a_witness_state():
    """Each path the admission table opens is reached by a physical state.

    A path is the gate side, the collisionality verdict, the exosphere
    verdict where it matters, the winning candidate, and whether the Roche
    screen renamed the state. The pinned states reach eighteen of the
    twenty-two paths the table opens, most of them about 10 percent or more
    from every threshold and rate tie they depend on; the other four are listed
    with the search that did not find them, so a change that makes one
    reachable or unreachable shows up here.
    """
    expected = set()
    for g, k, u in (
        (True, None, None),
        (False, True, None),
        (False, False, True),
        (False, False, False),
    ):
        adm = admitted(bool(g), bool(k), bool(u), True, True)
        for win in adm:
            for renamed in (False,) if win == 'nozzle' else (False, True):
                expected.add((g, k, u, win, renamed))
    seen = set()
    for path, m, r, t_eq, comp, f_xuv, a, e, t_exo, residual, gate in ROUTING_WITNESSES:
        res = dispatch(
            _inputs(
                m * Me,
                r * Re,
                t_eq,
                comp,
                F_xuv=f_xuv,
                a=a * AU,
                e=e,
                settings=DispatchSettings(T_exo_value=t_exo, residual_mode=residual, gate=gate),
            )
        )
        d = res.diagnostics
        branch = d['roche']['rate_branch']
        if branch == 'roche_overflow':
            win = 'nozzle'
        elif res.flags.get('bolometric_residual'):
            win = 'residual'
        else:
            win = branch.split(':')[0]
        g = bool(d['bolometric']['active'])
        k = None if g else d['knudsen']['kn_sc'] <= d['knudsen']['threshold_applied']
        u = None if (g or k) else bool(d['hydrostatic']['gate_unstable'])
        got = (g, k, u, win, res.regime == 'roche_overflow' and win != 'nozzle')
        assert got == path, (path, got)
        assert bool(res.flags.get('gate_rerouted')) == (u is True)
        if win == 'hydrostatic':  # renamed or not, it carries the wind base's warnings
            assert d['base_level']['flags'].items() <= res.flags.items()
        seen.add(got)
    assert len(expected) == 22
    assert seen | UNWITNESSED == expected
    assert not seen & UNWITNESSED


def test_anchor_decades_must_be_a_non_negative_number():
    """The anchor averages over zero or more pressure decades; anything else is refused."""
    for bad in (-0.5, math.inf, math.nan):
        with pytest.raises(ValueError, match='T_anchor_decades'):
            DispatchSettings(T_anchor_decades=bad).validate()
    DispatchSettings(T_anchor_decades=0.0).validate()
    assert DispatchSettings().T_anchor_decades == pytest.approx(3.0, rel=1e-15)


def test_settings_and_inputs_error_contract():
    """Malformed settings and physical states raise before any physics runs.

    Unknown option strings, all cooling channels off, non-positive masses,
    and an eccentricity outside [0, 1) all raise ``ValueError``; the same
    state with the defect repaired dispatches normally.
    """
    with pytest.raises(ValueError, match='base_method'):
        DispatchSettings(base_method='nonsense').validate()
    with pytest.raises(ValueError, match='cooling'):
        DispatchSettings(
            cool_atomic=False,
            cool_co2_band=False,
            cool_o_finestructure=False,
            cool_recombination=False,
        ).validate()
    # Numeric knobs are bounded too. Unbounded, an out-of-domain value either
    # surfaced as a bare math domain error from inside a branch or, for a
    # negative efficiency, changed the regime label with nothing said.
    for field, value, expected in (
        ('gamma_wind', 2.0, 'gamma_wind'),
        ('T_exo_value', -100.0, 'T_exo_value'),
        ('efficiency', -0.5, 'efficiency'),
        ('efficiency', 5.0, 'efficiency'),
        ('kn_crit', -1.0, 'kn_crit'),
        ('kzz', -300.0, 'kzz'),
        ('lambda_crit', -5.0, 'lambda_crit'),
        ('gamma_bates', 0.0, 'gamma_bates'),
        ('kn_hysteresis', 0.5, 'kn_hysteresis'),
        ('P_photo', float('nan'), 'P_photo'),
        ('hydrostatic_levels_min', 1, 'hydrostatic_levels_min'),
        ('hydrostatic_levels_max', 799, 'hydrostatic_levels_max'),
    ):
        with pytest.raises(ValueError, match=expected):
            DispatchSettings(**{field: value}).validate()
    # The physical edges of each range stay legal: an isothermal wind, the
    # monatomic index that is the domain limit of the sonic scale height, a
    # disabled hysteresis window, and full efficiency.
    for legal in (
        {'gamma_wind': 1.0},
        {'gamma_wind': 5.0 / 3.0},
        {'kn_hysteresis': 1.0},
        {'efficiency': 1.0},
        {'hydrostatic_levels_max': 800},
        {'efficiency': 0.6},
    ):
        DispatchSettings(**legal).validate()
    good = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0)
    bad_e = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, e=1.0)
    with pytest.raises(ValueError, match='e must be'):
        dispatch(bad_e)
    bad_m = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0)
    bad_m.M_p = -1.0
    with pytest.raises(ValueError, match='M_p'):
        dispatch(bad_m)
    res = dispatch(good)
    assert res.regime in REGIME_LABELS


def test_caldiroli_efficiency_mode_applies_and_falls_back():
    """The fitted-efficiency mode applies inside its box and falls back below.

    Above the fit's flux-to-density validity bound the dispatched
    energy-limited candidate carries the converted fitted efficiency, which
    must differ resolvably from the fixed default; below the bound the fit
    is rejected and the dispatcher falls back to the fixed efficiency with
    both flags recorded, also where the switch then rejects the wind.
    """
    settings = DispatchSettings(efficiency_mode='caldiroli')
    strong = dispatch(
        _inputs(
            5 * Me,
            1.8 * Re,
            1100.0,
            {'H2': 0.9, 'He': 0.1},
            F_xuv=200.0,
            a=0.05 * AU,
            settings=settings,
        )
    )
    eff = strong.diagnostics['hydrodynamic']['efficiency']
    assert 'efficiency_fallback_fixed' not in strong.flags
    assert eff != pytest.approx(0.1, rel=0.05, abs=0.0)
    assert 0.0 < eff < 1.0
    for f_xuv, branch in ((0.2, 'hydrodynamic:PL'), (0.1, 'hydrostatic')):
        comp = {'H2': 0.9, 'He': 0.1}
        weak = dispatch(
            _inputs(5 * Me, 1.8 * Re, 1100.0, comp, f_xuv, a=0.05 * AU, settings=settings)
        )
        assert weak.rate_branch == branch
        assert weak.flags.get('caldiroli_below_flux_bound') is True
        assert weak.flags.get('efficiency_fallback_fixed') is True
        assert weak.diagnostics['hydrodynamic']['efficiency'] == pytest.approx(
            0.1, rel=1e-12, abs=0.0
        )


def test_t_exo_thermostat_mode_estimates_and_reports_itself():
    """The thermostat exobase mode estimates a temperature and records itself.

    On the bound CO2 case the estimator returns a temperature inside the
    thermostat bracket (above the equilibrium temperature, below the upper
    bracket edge), the diagnostics (not the flags, since the mode is not a
    warning) record which mode produced it, and the per-species sum holds.
    """
    settings = DispatchSettings(T_exo_mode='thermostat')
    res = dispatch(
        _inputs(
            10 * Me, 1.8 * Re, 800.0, {'CO2': 1.0}, F_xuv=1.0, a=0.5 * AU, settings=settings
        )
    )
    assert res.diagnostics['hydrostatic']['T_exo_mode'] == 'thermostat'
    assert 'T_exo_thermostat' not in res.flags
    prescribed = dispatch(
        _inputs(10 * Me, 1.8 * Re, 800.0, {'CO2': 1.0}, F_xuv=1.0, a=0.5 * AU)
    )
    assert prescribed.diagnostics['hydrostatic']['T_exo_mode'] == 'prescribed'
    assert (
        prescribed.diagnostics['hydrostatic']['T_exo']
        != res.diagnostics['hydrostatic']['T_exo']
    )
    assert 800.0 <= res.diagnostics['hydrostatic']['T_exo'] <= 5.0e4
    if res.mdot > 0.0:
        assert sum(res.per_species.values()) == pytest.approx(res.mdot, rel=1e-6, abs=0.0)


def test_a_base_below_the_surface_is_clamped_not_extended():
    """A wind base below the profile bottom clamps there under either policy.

    A 0.1 Earth-mass nitrogen atmosphere with 1e-6 Pa at the surface
    absorbs the XUV only below its surface. The base clamps to the bottom
    level, flagged with its distance, and the extend policy, whose
    extension lies above the profile top, leaves that clamp alone instead
    of reporting a base on the extension.
    """
    for policy in ('clamp', 'extend'):
        settings = DispatchSettings(base_out_of_range=policy)
        out = dispatch(
            _inputs(
                0.1 * Me,
                0.5 * Re,
                300.0,
                {'N2': 1.0},
                F_xuv=1.0,
                p_surf=1e-6,
                p_top=1e-12,
                settings=settings,
            )
        )
        base = out.diagnostics['base_level']
        assert base['flags'].get('base_clamped') is True
        assert 'base_extended' not in base['flags']
        assert base['p_Pa'] == pytest.approx(1e-6, rel=1e-12, abs=0.0)
        assert base['p_physical_Pa'] > 1e-5
        assert base['clamp_decades'] == pytest.approx(
            np.log10(base['p_physical_Pa'] / 1e-6), rel=1e-9, abs=0.0
        )


def test_extend_mode_truncated_extension_keeps_the_clamp():
    """When the extension itself unbinds, the clamp stands, flagged.

    A loosely bound hot H2 envelope truncates its own upper structure
    before reaching the physical base pressure: the extend policy cannot
    place the base there, so the clamped level stands and the truncation
    is recorded alongside the clamp flags. The dispatch still returns a
    consistent result (totality).
    """
    settings = DispatchSettings(base_out_of_range='extend')
    inp = _inputs(
        1 * Me,
        1.0 * Re,
        2000.0,
        {'H2': 1.0},
        F_xuv=10.0,
        p_top=1e-6,  # requested; the bound structure truncates far deeper
        settings=settings,
    )
    res = dispatch(inp)
    base_flags = res.diagnostics['base_level']['flags']
    assert base_flags.get('base_extension_truncated') is True
    assert base_flags.get('base_clamped') is True
    # The boil-off outflow wins and does not stand on the wind base.
    assert res.regime == 'boiloff'
    assert not any(k.startswith('base_') for k in res.flags)
    assert math.isfinite(res.mdot)


def test_stale_input_and_boreas_fallback_flags(monkeypatch):
    """Data-quality and base-method fallbacks surface as flags, not errors.

    An unconverged upstream atmosphere marks the result ``stale_input``
    without changing the contract; requesting the BOREAS base method with
    the dependency absent falls back to the Lopez base, flagged, and the
    negative-flux error contract still raises.
    """
    import sys

    monkeypatch.setitem(sys.modules, 'boreas', None)  # forces ImportError
    settings = DispatchSettings(base_method='boreas')
    inp = _inputs(
        5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0, settings=settings, atm_converged=False
    )
    res = dispatch(inp)
    assert res.flags.get('stale_input') is True
    assert res.diagnostics['base_level']['flags'].get('base_method_fallback') == 'lopez'
    assert res.regime in REGIME_LABELS
    bad = _inputs(5 * Me, 1.5 * Re, 800.0, {'N2': 1.0}, F_xuv=1.0)
    bad.F_xuv = -1.0
    with pytest.raises(ValueError, match='F_xuv'):
        dispatch(bad)


def test_settings_option_raises_cover_every_knob():
    """Every enumerated settings knob rejects an unknown value.

    Each option string raises with a message naming the knob, so a typo in
    a configuration surfaces at validation rather than as a silent default.
    The default settings validate silently.
    """
    with pytest.raises(ValueError, match='base_out_of_range'):
        DispatchSettings(base_out_of_range='nonsense').validate()
    with pytest.raises(ValueError, match='residual_mode'):
        DispatchSettings(residual_mode='nonsense').validate()
    with pytest.raises(ValueError, match='gate'):
        DispatchSettings(gate='nonsense').validate()
    with pytest.raises(ValueError, match='efficiency_mode'):
        DispatchSettings(efficiency_mode='nonsense').validate()
    with pytest.raises(ValueError, match='T_exo_mode'):
        DispatchSettings(T_exo_mode='nonsense').validate()
    DispatchSettings().validate()  # the defaults are a valid configuration


def test_flags_describe_what_the_verdict_depends_on():
    """A warning reaches a verdict only if the verdict depends on it.

    A caution about the wind temperature or the sonic radius must not ride
    along on a bolometric verdict, whose rate those did not set. The
    hydrodynamic candidates are computed at every dispatch, so the scoping
    has to be enforced. A hydrostatic verdict stands on the rate of the wind
    that the switch rejected, so it carries the cautions of that wind.
    """
    hydro = dispatch(_inputs(Me, Re, 1000.0, {'H2O': 1.0}, F_xuv=100.0, a=0.0775 * AU))
    assert hydro.regime.startswith('hydrodynamic')
    assert hydro.flags.get('subcritical_sonic') is True
    boiloff = dispatch(
        _inputs(Me, 1.5 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=10.0, a=0.0775 * AU)
    )
    assert boiloff.regime == 'boiloff'
    # The same chain runs on this state and still reports subcritical in the
    # diagnostics, but the dispatched rate is the bolometric one.
    assert boiloff.diagnostics['hydrodynamic']['rr_chain']['R_s'] > 0.0
    for leaked in (
        'subcritical_sonic',
        'thermostat_clamped',
        'efficiency_fallback_fixed',
        'hydrostatic_lower_limit',
    ):
        assert leaked not in boiloff.flags, leaked
    # The hydrostatic lower-limit caution appears on, and only on, a
    # hydrostatic verdict.
    static = dispatch(_inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=0.1, a=0.0775 * AU))
    assert static.regime == 'hydrostatic'
    assert static.flags.get('hydrostatic_lower_limit') is True
    assert 'subcritical_sonic' not in static.flags
    assert static.diagnostics['hydrodynamic']['rr_chain']['lambda_b'] > 2.0
    weak = dispatch(_inputs(3 * Me, 1.7 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=0.01))
    assert weak.regime == 'hydrostatic'
    assert weak.flags.get('subcritical_sonic') is True
    assert weak.flags.get('hydrostatic_lower_limit') is True


def test_one_exobase_temperature_per_call():
    """The base extension and the branch stand on one upper structure.

    Under the extend policy the wind base sits on a Bates extension, and
    the hydrostatic branch stands on one too; both must use the same
    exobase temperature. The thermostat moves it well off the equilibrium
    temperature, so a base built at ``T_eq`` instead is discriminated.
    """
    m_p, r_p, t_eq = 10 * Me, 1.8 * Re, 800.0
    # A profile whose top lies above the Lopez base, so the policy engages.
    settings = DispatchSettings(T_exo_mode='thermostat', base_out_of_range='extend')
    res = dispatch(
        _inputs(
            m_p,
            r_p,
            t_eq,
            {'CO2': 1.0},
            F_xuv=10.0,
            a=0.5 * AU,
            p_top=1.0,
            settings=settings,
        )
    )
    prof = isothermal_profile(m_p, r_p, t_eq, {'CO2': 1.0}, 1e7, 1.0)
    assert res.diagnostics['base_level']['flags'].get('base_extended') is True
    t_branch = res.diagnostics['hydrostatic']['T_exo']
    t_base = res.diagnostics['base_level']['T_K']
    t_top = float(prof.T[-1])
    # The thermostat must have moved off the equilibrium temperature, or the
    # test cannot tell the two resolutions apart.
    assert t_branch > 5.0 * t_eq
    # The base sits on the same extension: between the anchor and the
    # exobase, and far from the equilibrium temperature.
    assert t_top < t_base <= t_branch
    assert t_base > 0.5 * t_branch
    assert t_base != pytest.approx(t_eq, rel=0.1, abs=0.0)


# Each row is (flag, a state that must raise it, a state that must not).
# Every warning the result can carry belongs here, so none goes unasserted;
# the negative state stops a flag that fires on everything from passing.
FLAG_CASES = (
    (
        'near_roche',
        dict(
            M_p=3 * Me,
            R_p=1.7 * Re,
            T_eq=1000.0,
            comp={'H2': 0.9, 'He': 0.1},
            F_xuv=0.1,
            a=0.0775,
        ),
        dict(
            M_p=3 * Me,
            R_p=1.7 * Re,
            T_eq=1000.0,
            comp={'H2': 0.9, 'He': 0.1},
            F_xuv=0.1,
            a=0.30,
        ),
    ),
    (
        'k_tide_undefined',
        dict(M_p=Me, R_p=2 * Re, T_eq=2000.0, comp={'H2': 0.9, 'He': 0.1}, F_xuv=1.0, a=0.004),
        dict(M_p=Me, R_p=2 * Re, T_eq=2000.0, comp={'H2': 0.9, 'He': 0.1}, F_xuv=1.0, a=0.10),
    ),
    (
        'roche_overflow',
        dict(
            M_p=3 * Me,
            R_p=2.2 * Re,
            T_eq=1000.0,
            comp={'H2': 0.9, 'He': 0.1},
            F_xuv=13.4,
            a=0.07,
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'bolometric_residual',
        dict(
            M_p=3 * Me,
            R_p=1.7 * Re,
            T_eq=1000.0,
            comp={'H2': 0.9, 'He': 0.1},
            F_xuv=0.1,
            a=0.0775,
            settings=DispatchSettings(residual_mode='luminosity_capped'),
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'power_limited',
        dict(M_p=Me, R_p=2 * Re, T_eq=1000.0, comp={'H2': 0.9, 'He': 0.1}, F_xuv=1.0, a=0.05),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'thermostat_clamped',
        dict(
            M_p=8 * Me, R_p=Re, T_eq=1000.0, comp={'N2': 0.8, 'O2': 0.2}, F_xuv=2000.0, a=0.0775
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'caldiroli_out_of_box',
        dict(
            M_p=Me,
            R_p=Re,
            T_eq=1000.0,
            comp={'CO2': 1.0},
            F_xuv=10.0,
            a=0.0775,
            settings=DispatchSettings(efficiency_mode='caldiroli'),
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'volkov_extrapolated',
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=0.1, a=0.0775),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
    (
        'contested_ion',
        dict(
            M_p=0.107 * Me,
            R_p=0.53 * Re,
            T_eq=440.0,
            comp={'CO2': 0.99, 'H2': 0.01},
            F_xuv=0.01,
            a=0.2,
            settings=DispatchSettings(T_exo_value=6000.0),
        ),
        dict(
            M_p=0.107 * Me,
            R_p=0.53 * Re,
            T_eq=440.0,
            comp={'CO2': 0.99, 'H2': 0.01},
            F_xuv=0.01,
            a=0.2,
        ),
    ),
    (
        'extension_unbound',
        dict(
            M_p=0.107 * Me,
            R_p=0.53 * Re,
            T_eq=440.0,
            comp={'CO2': 0.99, 'H2': 0.01},
            F_xuv=0.01,
            a=0.2,
            settings=DispatchSettings(T_exo_value=6000.0),
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=0.1, a=0.0775),
    ),
    (
        'gate_rerouted',
        dict(
            M_p=0.107 * Me,
            R_p=0.53 * Re,
            T_eq=440.0,
            comp={'CO2': 0.99, 'H2': 0.01},
            F_xuv=0.01,
            a=0.2,
            settings=DispatchSettings(T_exo_value=15000.0),
        ),
        dict(
            M_p=0.107 * Me,
            R_p=0.53 * Re,
            T_eq=440.0,
            comp={'CO2': 0.99, 'H2': 0.01},
            F_xuv=0.01,
            a=0.2,
            settings=DispatchSettings(T_exo_value=3000.0),
        ),
    ),
    (
        'base_clamp_decades',
        dict(
            M_p=5 * Me,
            R_p=1.5 * Re,
            T_eq=800.0,
            comp={'N2': 1.0},
            F_xuv=30.0,
            a=0.1,
            p_top=1e-2,
        ),
        dict(M_p=Me, R_p=Re, T_eq=1000.0, comp={'CO2': 1.0}, F_xuv=10.0, a=0.0775),
    ),
)


@pytest.mark.physics_invariant
def test_every_warning_flag_has_a_state_that_raises_it_and_one_that_does_not():
    """Each flag fires on a state that warrants it and stays off otherwise.

    Each row pins one flag against a state that must raise it and a state
    that must not; the negative state keeps a flag that fires on everything
    from passing as a working warning.
    """
    for flag, on, off in FLAG_CASES:
        res_on = dispatch(_inputs(**_flag_state(on)))
        assert flag in res_on.flags, f'{flag} did not fire on its positive state'
        res_off = dispatch(_inputs(**_flag_state(off)))
        assert flag not in res_off.flags, f'{flag} fired on its negative state'


def _flag_state(spec):
    """Expand a FLAG_CASES row into _inputs keyword arguments."""
    kw = dict(spec)
    comp = kw.pop('comp')
    m_p, r_p, t_eq = kw.pop('M_p'), kw.pop('R_p'), kw.pop('T_eq')
    kw['a'] = kw['a'] * AU
    return dict(M_p=m_p, R_p=r_p, T_eq=t_eq, comp=comp, **kw)


@pytest.mark.physics_invariant
def test_launch_level_cancels_on_a_column_that_is_not_isothermal():
    """The transfer rate does not depend on the launch level on a real column.

    The density at L1 follows hydrostatic balance along the profile's own
    temperature, so moving the launch level along that column over three
    decades of pressure leaves the rate alone, up to the tidal terms between
    the levels. Checked on an isothermal column and on one that warms by
    600 K with height. Discrimination: carrying each launch level's own
    temperature to L1 moves the rate by a factor on the second one. The gas
    at L1 has the temperature found there, not that of the launch level.
    """
    comp = {'H2': 0.9, 'He': 0.1}
    inverted = _inverted_profile(3 * Me, 2.2 * Re, 1000.0, 1600.0, comp)
    spreads = {}
    for label, profile in (('inverted', inverted), ('isothermal', None)):
        rates, carried = [], []
        for p_photo in (2.0e4, 2.0e3, 2.0e2, 2.0e1):
            extra = {'profile': profile} if profile is not None else {}
            state = _inputs(
                3 * Me,
                2.2 * Re,
                1000.0,
                comp,
                F_xuv=13.4,
                a=0.07 * AU,
                settings=DispatchSettings(P_photo=p_photo),
                **extra,
            )
            noz = dispatch(state).diagnostics['nozzle']
            rates.append(noz['rate_full_orbit_kg_s'])
            level, _ = photospheric_level(state.profile, p_photo)
            carried.append(
                nozzle_candidate(
                    state.M_p,
                    state.M_star,
                    state.a,
                    0.0,
                    level['rho'],
                    level['r'],
                    level['T'],
                    level['mmw'],
                )[0]
            )
            assert noz['T_K'] >= level['T'] * (1.0 - 1e-12)
        spreads[label] = max(rates) / min(rates)
        spreads[f'{label}, carried'] = max(carried) / min(carried)
    assert spreads['isothermal'] < 1.2
    assert spreads['inverted'] < 1.2
    assert spreads['inverted, carried'] > 2.0


@pytest.mark.physics_invariant
def test_transfer_takes_the_composition_found_at_l1():
    """On a column that grades from steam to H2, L1 sees the gas found there.

    The mean mass at L1 gives the local mixture, whose cross section has to
    reproduce the reported Knudsen number; the launch composition is steam.
    The density at L1 carries the rate with this mean mass.
    The lift power is the barrier plus the kinetic energy at the sound speed
    per unit mass, whatever the mean mass does on the way.
    """
    settings = DispatchSettings(power_limit=False)
    state = _inputs(
        3 * Me, 2.2 * Re, 1000.0, {'H2O': 1.0}, 10.0, a=0.03 * AU, settings=settings
    )
    iso = state.profile
    x = np.linspace(0.0, 1.0, len(iso.p))
    m_h2o, m_h2 = species_mass_amu('H2O'), species_mass_amu('H2')
    graded = Profile(
        p=iso.p,
        r=iso.r,
        T=iso.T,
        vmr={'H2O': 1.0 - x, 'H2': x},
        mmw=(m_h2o * (1.0 - x) + m_h2 * x) * amu,
    )
    noz = dispatch(dataclasses.replace(state, profile=graded)).diagnostics['nozzle']
    x_l1 = (m_h2o - noz['mu_kg'] / amu) / (m_h2o - m_h2)
    assert 0.3 < x_l1 <= 1.0
    sigma, _ = sigma_mixture({'H2O': 1.0 - x_l1, 'H2': x_l1}, noz['T_K'])
    kn_l1 = 1.0 / (math.sqrt(2.0) * sigma * noz['n_L1_m3'] * noz['H_L1_m'])
    assert noz['kn_L1'] == pytest.approx(kn_l1, rel=1e-2, abs=0.0)
    carried = noz['n_L1_m3'] * noz['mu_kg'] * noz['v_th'] * noz['area_m2']
    assert carried == pytest.approx(noz['rate_periapsis_kg_s'], rel=1e-9, abs=0.0)
    lift = noz['power_lift_full_orbit_W'] / noz['rate_full_orbit_kg_s']
    assert lift == pytest.approx(noz['delta_phi'] + 0.5 * noz['v_th'] ** 2, rel=1e-9, abs=0.0)


def test_an_outflow_that_lost_on_gas_never_counts_as_the_bound_winner():
    """L1 has more gas than boil-off, and the XUV wind beats its limited rate, so the wind is bound.

    The limited boil-off rate is the largest of all, but it left the comparison before.
    """
    names = ('boiloff', 'hydrodynamic', 'nozzle')
    gas, limited = (
        dict(boiloff=6.0, nozzle=9.0),
        dict(boiloff=5.0, hydrodynamic=4.0, nozzle=3.0),
    )
    assert select_outflow(names, gas, limited) == ('hydrodynamic', 'hydrodynamic')
    assert select_outflow(names, gas, limited | {'nozzle': 4.5}) == ('nozzle', 'boiloff')


def test_nozzle_win_keeps_the_losing_branch_flow_radius():
    """A nozzle win reports the wind's flow radius, not the lobe radius.

    The lobe radius is a fixed fraction of the Hill radius at every
    planetary mass ratio, so substituting it would pin the reported ratio
    at a constant and discard the one geometric fact the screen still
    carries on this branch. The lobe radius has its own key.
    """
    res = dispatch(
        _inputs(3 * Me, 2.2 * Re, 1000.0, {'H2': 0.9, 'He': 0.1}, F_xuv=13.4, a=0.07 * AU)
    )
    roche, noz = res.diagnostics['roche'], res.diagnostics['nozzle']
    assert roche['rate_branch'] == 'roche_overflow'
    assert roche['flow_radius'] == res.diagnostics['bolometric']['R_sonic']
    assert roche['flow_radius'] != pytest.approx(noz['r_lobe'], rel=1e-6)
    assert roche['xi_flow'] == pytest.approx(
        roche['R_hill_periapsis'] / roche['flow_radius'], rel=1e-12
    )
    # The constant the substitution would have produced, for contrast.
    assert roche['R_hill_periapsis'] / noz['r_lobe'] == pytest.approx(1.418, rel=0.01)


def test_nozzle_win_splits_by_reservoir_not_by_the_losing_branch():
    """A nozzle win carries a bulk split, not the split its rival computed.

    The transfer is a bulk flow through L1 with no per-species physics, so
    the elements leave in their reservoir proportions. The state below is
    the discriminator: its hydrostatic rival gives hydrogen the entire
    flux by Jeans selection, so inheriting that split instead of replacing
    it would be visible as hydrogen dominating a carbon dioxide planet.
    """
    settings = DispatchSettings(T_exo_value=2000.0)
    won = dispatch(
        _inputs(
            0.107 * Me,
            0.53 * Re,
            600.0,
            {'CO2': 0.99, 'H2': 0.01},
            F_xuv=1e-4,
            a=0.008 * AU,
            settings=settings,
        )
    )
    assert won.diagnostics['roche']['rate_branch'] == 'roche_overflow'
    total = sum(won.per_species.values())
    assert total == pytest.approx(won.mdot, rel=1e-12)
    shares = {k: v / total for k, v in won.per_species.items()}
    assert shares['O'] > shares['C'] > shares['H']
    assert shares['H'] < 1e-2
    # The same composition on the branch the nozzle displaced, for contrast.
    rival = dispatch(
        _inputs(
            0.107 * Me,
            0.53 * Re,
            600.0,
            {'CO2': 0.99, 'H2': 0.01},
            F_xuv=1e-4,
            a=0.2 * AU,
            settings=settings,
        )
    )
    assert rival.regime == 'hydrostatic'
    rival_total = sum(rival.per_species.values())
    assert rival.per_species['H'] / rival_total > 0.99


def test_dispatched_split_names_the_element_that_leaves():
    """The dispatched split is checked by identity, not only by its sum.

    The per-species rates are renormalized onto the bulk rate, so a sum
    check passes for a permuted mapping that removes the wrong elements.
    Both branches that produce a split are pinned by which element dominates.
    """
    # Hydrostatic: only hydrogen is light enough to leave the Mars-mass host,
    # and it carries the rate by nineteen decades over the heavy background.
    static = dispatch(
        _inputs(0.107 * Me, 0.53 * Re, 440.0, {'CO2': 0.99, 'H2': 0.01}, F_xuv=0.01, a=0.2 * AU)
    )
    assert static.regime == 'hydrostatic'
    assert set(static.per_species) == {'H', 'C', 'O'}
    assert max(static.per_species, key=static.per_species.get) == 'H'
    assert static.per_species['H'] > 1.0e19 * static.per_species['O']
    assert static.per_species['O'] > static.per_species['C']  # two O per C, heavier
    # Hydrodynamic: a carbon dioxide wind carries oxygen over carbon, in the
    # ratio the closure returns rather than one this test recomputes, but the
    # ordering and the absence of hydrogen are its own statement.
    wind = dispatch(_inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=5.0e3, a=0.0775 * AU))
    assert wind.regime.startswith('hydrodynamic')
    assert set(wind.per_species) == {'C', 'O'}
    assert wind.per_species['O'] > wind.per_species['C']
    assert 1.5 < wind.per_species['O'] / wind.per_species['C'] < 4.0
    # And the sum still holds, which is the weaker claim of the two.
    for res in (static, wind):
        assert sum(res.per_species.values()) == pytest.approx(res.mdot, rel=1e-9, abs=0.0)


@pytest.mark.reference_pinned
def test_caldiroli_efficiency_geometry_conversion():
    """The fitted efficiency is converted to the geometry it is used in.

    Caldiroli et al. (2022) define their efficiency against a rate on an
    ``R_p^3`` geometry, while the dispatcher's energy-limited rate is the
    Erkaev form on ``R_p R_XUV^2`` (``scaling=2``), so the fitted value must
    be converted by ``(R_p / R_XUV)^2``. The factor is purely geometric and
    leaves the rate's shape unchanged, so it is pinned against the two radii
    the call reports, on a state where the factor differs from 1.
    """
    settings = DispatchSettings(efficiency_mode='caldiroli')
    inp = _inputs(Me, Re, 1000.0, {'CO2': 1.0}, F_xuv=10.0, a=0.0775 * AU, settings=settings)
    res = dispatch(inp)
    hy = res.diagnostics['hydrodynamic']
    raw, _flags = caldiroli_efficiency(10.0, Me, Re, hy['K_tide'])
    assert raw is not None
    # The XUV radius of the Erkaev geometry, recomputed from the profile so
    # the test does not depend on the module reporting it.
    r_xuv = _base_radius(inp)
    factor = (Re / r_xuv) ** 2
    assert hy['efficiency'] == pytest.approx(raw * factor, rel=1e-9, abs=0.0)
    # Discrimination: the factor is not 1 on this state, so an unconverted
    # efficiency is a different number.
    assert factor != pytest.approx(1.0, rel=1e-3, abs=0.0)
    assert hy['efficiency'] != pytest.approx(raw, rel=1e-3, abs=0.0)
    # The XUV radius is above the planetary radius, so the conversion always
    # reduces the efficiency: the fitted value refers to a larger absorbing
    # area than the Erkaev geometry charges for.
    assert r_xuv > Re
    assert hy['efficiency'] < raw


@pytest.mark.parametrize(
    'phases, rival, expected',
    [
        ([(1, 5, 5, False, True)], -math.inf, {'nozzle_saturated'}),
        ([(1, 5, 2, True, True)], 3, {'nozzle_saturated', 'power_limited'}),
        (
            [(1, 5, 5, False, True), (1, 2, 2, False, False)],
            3,
            {'nozzle_partial_orbit', 'nozzle_saturated'},
        ),
        ([(1, 5, 5, False, False), (1, 2, 2, False, True)], 3, {'nozzle_partial_orbit'}),
        ([(1, 5, 5, False, False), (1, 2, 1, True, False)], 3, {'nozzle_partial_orbit'}),
        (
            [(1, 5, 5, False, False), (1, 4, None, True, True)],
            3,
            {'nozzle_partial_orbit', 'power_limited'},
        ),
        ([(1, 5, 5, False, False), (1, 1, None, True, True)], 3, {'nozzle_partial_orbit'}),
        ([(1, 5, 5, False, False), (0, 4, None, True, True)], 3, set()),
        ([(1, 5, 5, False, False), (0, 4, 4, False, True)], 3, set()),
        ([(1, 3, 3, True, True), (1, 5, 5, False, False)], 3, {'nozzle_partial_orbit'}),
    ],
    ids=[
        'full lobe, no boil-off',
        'power limits an open L1 flow below the rival rate',
        'full lobe where L1 leaves',
        'full lobe where boil-off leaves',
        'limited where boil-off leaves',
        'closed by the limit where L1 has more gas',
        'closed by the limit where boil-off leaves',
        'closed at a point without time',
        'full lobe at a point without time',
        'equal gas flows leave as boil-off',
    ],
)
def test_nozzle_warnings_count_only_the_gas_that_leaves(phases, rival, expected):
    """A warning needs a point with time weight where L1 has more gas than the rival flow.

    The columns are the weight, the closed-form rate, the flow (``None`` where L1 is closed), and
    whether the limit lowers it and the lobe is full. The limit counts also where it closes L1.
    """
    made = [
        Phase(w, 1.0, 1e9, 1e3, 2e3, rate, flow, held, full)
        for w, rate, flow, held, full in phases
    ]
    assert set(_nozzle_flags(made, 0.5, rival)) == expected | {'nozzle_orbit_averaged'}
    assert set(_nozzle_flags(made, 0.0, rival)) == expected
