"""Tests for ``src/zephyrus/hydrostatic.py``.

Exercises the Bates upper structure, the kinetic-corrected Jeans escape,
the diffusion-limited supply, and the escape-temperature gate. The physical
invariants under test:

- Reference pins: the Volkov et al. (2011) bulk-velocity correction reduces
  to unity at rest with its printed linear coefficient across lambda 1 to
  106 (verifying that the flat factor and that correction are distinct
  quantities that must not both be applied); the Yelle (2024) Figure 1 Mars
  model, whose hydrogen flux the branch reproduces through the
  Jeans-to-diffusion transition.
- Conservation: element rates sum to the species rates exactly.
- Closed forms: the escape-temperature identities and the gate semantics.
- Boundedness / error contract: the extension truncates flagged where it
  becomes unbound; sub-floor trace species are pruned, never dropped.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import math

import numpy as np
import pytest
from scipy.special import erfcx

from zephyrus.composition import species_mass_amu
from zephyrus.constants import G, amu, kb
from zephyrus.hydrostatic import (
    anchor_temperature,
    bates_extension,
    bates_state,
    find_exobase,
    gate_unstable,
    hydrostatic_rates,
    hydrostatic_rates_refined,
    jeans_effusion_velocity,
    volkov_flat_factor,
)
from zephyrus.knudsen import sigma_mixture
from zephyrus.profiles import Profile

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

M_MARS = 6.4171e23  # kg, adopted value
R_MARS = 3.3895e6  # m


def volkov_eq9_ratio(S, lam):
    """Volkov et al. (2011, Phys. Fluids 23, 066601) Eq. (9) flux ratio.

    The modified-over-Jeans flux ratio for a drifting Maxwellian with speed
    ratio S, in the exp(lambda)-factored form that stays stable at large
    lambda (erfcx is the scaled complementary error function).
    """
    se = math.sqrt(lam)
    t1 = 0.5 * math.exp(-S * S)
    t2 = (S * se + S * S - 0.5) * math.exp(2.0 * S * se - S * S)
    t3 = math.sqrt(math.pi) * S**3 * erfcx(se - S) * math.exp(2.0 * S * se - S * S)
    return (t1 + t2 + t3) / (S * S * (1.0 + lam))


def c_lambda(lam):
    """Closed-form linear coefficient of Eq. (9) about S = 0."""
    return (4.0 * lam**1.5 / 3.0 + 2.0 * math.sqrt(lam)) / (1.0 + lam) + math.sqrt(
        math.pi
    ) * erfcx(math.sqrt(lam)) / (1.0 + lam)


# Printed c(lambda) values of Volkov et al. (2011), Phys. Fluids table.
VOLKOV_C_TABLE = {
    1: 2.0456,
    3: 2.7254,
    6: 3.5536,
    10: 4.4355,
    15: 5.3410,
    60: 10.4126,
    106: 13.7917,
}


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_volkov_flat_factor_against_published_correction():
    """The source's flat factor is distinct from the published Eq. (9).

    Two anchors against Volkov et al. (2011). The test-local Eq. (9) oracle
    reduces to unity at zero bulk velocity and its leading correction is
    linear in the speed ratio with the printed c(lambda) table (tolerance
    6e-4, the precision of the published table at large lambda). The
    source's ``volkov_flat_factor`` (1.7 at lambda = 6 to 1.4 at lambda =
    15, held at the endpoints) falls with lambda while the Eq. (9)
    correction rises: opposite slopes, so the two are different quantities
    and applying both would double-count.
    """
    for lam, c_ref in VOLKOV_C_TABLE.items():
        assert c_lambda(lam) == pytest.approx(c_ref, rel=6e-4, abs=0.0), lam
        r = volkov_eq9_ratio(1e-4, lam)
        assert (r - 1.0) / 1e-4 == pytest.approx(c_lambda(lam), rel=2e-3, abs=0.0)
        assert volkov_eq9_ratio(1e-6, lam) == pytest.approx(1.0, abs=1e-4)
    assert volkov_flat_factor(6.0) == pytest.approx(1.7, rel=1e-12, abs=0.0)
    assert volkov_flat_factor(15.0) == pytest.approx(1.4, rel=1e-12, abs=0.0)
    assert volkov_flat_factor(50.0) == pytest.approx(1.4, rel=1e-12, abs=0.0)  # held
    assert volkov_flat_factor(10.5) == pytest.approx(1.55, rel=0.01, abs=0.0)
    assert volkov_flat_factor(15.0) < volkov_flat_factor(6.0)
    assert volkov_eq9_ratio(0.1, 15.0) > volkov_eq9_ratio(0.1, 6.0)


def _mars_profile():
    """Minimal profile ending at the Yelle (2024) Mars anchor level.

    Their fully specified model: p = 0.1 Pa at 80 km altitude, T = 100 K,
    CO2 background carrying 10 ppm total hydrogen.
    """
    r0 = R_MARS + 8.0e4
    p = np.array([10.0, 1.0, 0.1])
    T = np.full(3, 100.0)
    mu = 44.0095 * amu
    r = np.empty(3)
    r[2] = r0
    for i in (1, 0):
        H = kb * 100.0 * r[i + 1] ** 2 / (G * M_MARS * mu)
        r[i] = r[i + 1] - H * math.log(p[i] / p[i + 1])
    vmr = {'CO2': np.full(3, 1.0 - 1e-5), 'H': np.full(3, 1e-5)}
    return Profile(p=p, r=r, T=T, vmr=vmr, mmw=np.full(3, mu), kzz=None)


def _co2_hydrogen_profile(x_h2):
    """The Mars anchor profile with the hydrogen abundance set explicitly."""
    r0 = R_MARS + 8.0e4
    p = np.array([10.0, 1.0, 0.1])
    T = np.full(3, 100.0)
    mu = 44.0095 * amu
    r = np.empty(3)
    r[2] = r0
    for i in (1, 0):
        H = kb * 100.0 * r[i + 1] ** 2 / (G * M_MARS * mu)
        r[i] = r[i + 1] - H * math.log(p[i] / p[i + 1])
    vmr = {'CO2': np.full(3, 1.0 - x_h2)}
    if x_h2 > 0.0:
        vmr['H'] = np.full(3, x_h2)
    return Profile(p=p, r=r, T=T, vmr=vmr, mmw=np.full(3, mu), kzz=None)


def _mars_h_flux(t_inf):
    """Hydrogen number flux per surface area, cm^-2 s^-1, at exobase T."""
    prof = _mars_profile()
    per_el, det = hydrostatic_rates(prof, M_MARS, t_inf, gamma_bates=0.75, kzz_default=3.0e2)
    rate = det['per_species_rate'].get('H', 0.0)
    m_h = 1.008 * amu
    return rate / m_h / (4.0 * math.pi * R_MARS**2) * 1e-4, det


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_yelle_figure1_mars_hydrogen_flux():
    """The branch reproduces the Yelle (2024) Figure 1 Mars hydrogen flux.

    On their Mars model the hydrogen escape flux is diffusion limited above
    about 200 K exobase temperature. The model curve of the figure reads
    1.82e8 cm^-2 s^-1 at 300 K, to about 2 percent, and falls by a factor of
    1.19 from 200 to 400 K. The paper does not give its H-CO2 coefficient.
    The one used here is about 5 percent larger, judging by the classical
    limiting flux of the figure (about 2.45e8), and so is the flux. The
    tolerance of 10 percent excludes that classical limit. Below about 150 K
    the flux collapses to Jeans-limited escape; the 100 K point is on the
    exponential edge, so it is checked as a regime, not a value.
    """
    f100, _ = _mars_h_flux(100.0)
    f200, _ = _mars_h_flux(200.0)
    f300, _ = _mars_h_flux(300.0)
    f400, _ = _mars_h_flux(400.0)
    assert f300 == pytest.approx(1.82e8, rel=0.1, abs=0.0)
    assert f400 / f300 == pytest.approx(1.0, abs=0.2)  # saturated plateau
    assert f200 / f400 == pytest.approx(1.19, rel=0.05, abs=0.0)
    assert f100 / f400 < 0.07  # Jeans-limited collapse


@pytest.mark.physics_invariant
def test_escape_temperature_identities_and_gate():
    """Escape temperatures obey their defining identities; the gate splits.

    The neutral escape temperature is ``G M m / (2 kB r)`` at the exobase
    and the plasma value is half of it exactly. Gate semantics: unstable
    when the exobase temperature exceeds half the gating escape
    temperature; points where only the plasma convention is exceeded are
    contested (the ion physics decides them), reported through the second
    return.
    """
    prof = _mars_profile()
    _per, det = hydrostatic_rates(prof, M_MARS, 300.0)
    m = det['m_bar']
    r = det['r_exo']
    assert det['T_esc_neutral'] == pytest.approx(
        G * M_MARS * m / (2 * kb * r), rel=1e-12, abs=0.0
    )
    assert det['T_esc_plasma'] == pytest.approx(det['T_esc_neutral'] / 2.0, rel=1e-12, abs=0.0)
    det2 = dict(det, T_esc_neutral=500.0, T_esc_plasma=250.0)
    # Gate thresholds: neutral at 250 K, plasma at 125 K exobase temperature.
    assert gate_unstable(260.0, det2, 'neutral', 0.0) == (True, False)
    assert gate_unstable(120.0, det2, 'neutral', 0.0) == (False, False)
    assert gate_unstable(200.0, det2, 'neutral', 0.0) == (False, True)
    assert gate_unstable(200.0, det2, 'plasma', 0.0) == (True, True)


@pytest.mark.physics_invariant
def test_element_mapping_conserves_mass_and_dominant_bypass():
    """Element rates sum to species rates; the dominant species self-supplies.

    Stoichiometric mapping conserves the total mass rate exactly. The
    dominant species (CO2 here) has no diffusion-limited supply cap: it
    supplies itself, so its diffusion flux is infinite and the bypass is
    recorded against that species and no other.
    """
    prof = _mars_profile()
    per_el, det = hydrostatic_rates(prof, M_MARS, 300.0)
    assert sum(per_el.values()) == pytest.approx(
        sum(det['per_species_rate'].values()), rel=1e-9
    )
    # The dominant species is the most abundant one at the exobase, and it
    # is the only one whose supply cap is bypassed.
    assert det['dominant'] == 'CO2'
    assert det['species']['CO2']['dl_bypass'] is True
    assert math.isinf(det['species']['CO2']['phi_diffusion'])
    assert det['species']['H']['dl_bypass'] is False
    assert math.isfinite(det['species']['H']['phi_diffusion'])
    # The CO2 mass rate splits onto C and O in stoichiometric proportion.
    rate_co2 = det['per_species_rate']['CO2']
    assert per_el['C'] + per_el['O'] + per_el['H'] == pytest.approx(
        rate_co2 + det['per_species_rate']['H'], rel=1e-9, abs=0.0
    )


def test_extension_truncates_when_unbound_and_flags():
    """The Bates extension stops, flagged, where the structure unbinds.

    A very hot exobase temperature on a small planet drives the local Jeans
    parameter below 2 within the extension; the structure must end where it
    reaches 2, with ``unbound`` set, rather than continue into an unbound
    tail. A cool case runs the full requested span. Radii grow strictly
    monotonically in both cases.
    """
    prof = _mars_profile()
    hot = bates_extension(prof, M_MARS, 4000.0)
    assert hot['unbound'] is True
    assert hot['zeta_end'] < 40.0
    lam_end = G * M_MARS * hot['mu'] / (kb * hot['T'][-1] * hot['r'][-1])
    assert lam_end == pytest.approx(2.0, rel=1e-9, abs=0.0)
    cool = bates_extension(prof, M_MARS, 200.0)
    assert cool['unbound'] is False
    assert cool['zeta_end'] == pytest.approx(40.0, rel=1e-15, abs=0.0)
    assert len(cool['zeta']) == 400
    for ext in (hot, cool):
        assert np.all(np.diff(ext['r']) > 0)
    # The Bates profile approaches its asymptotic temperature from below.
    assert cool['T'][-1] == pytest.approx(200.0, rel=1e-6, abs=0.0)
    assert cool['T'][0] == pytest.approx(100.0, rel=1e-9, abs=0.0)


@pytest.mark.physics_invariant
def test_bates_structure_is_the_closed_form_hydrostatic_solution():
    """The extension satisfies dr/dzeta = H at any resolution.

    The closed form 1/r = 1/r0 - kB/(G M mu) integral of T dzeta is exact,
    so a fine finite-difference derivative of r matches the local scale
    height to the differencing error, and two resolutions agree node for
    node where they share a zeta. A step error, as an Euler integration
    would carry, fails both.
    """
    prof = _mars_profile()
    fine = bates_extension(prof, M_MARS, 300.0, n_levels=4001)
    h = kb * fine['T'] * fine['r'] ** 2 / (G * M_MARS * fine['mu'])
    drdz = np.gradient(fine['r'], fine['zeta'])
    np.testing.assert_allclose(drdz[1:-1], h[1:-1], rtol=1e-4, atol=0.0)
    coarse = bates_extension(prof, M_MARS, 300.0, n_levels=41)
    np.testing.assert_allclose(coarse['r'], fine['r'][::100], rtol=1e-13, atol=0.0)


@pytest.mark.physics_invariant
def test_bates_structure_reaches_the_isothermal_limit_at_small_gamma():
    """The closed form stays exact as the shape parameter goes to zero.

    At gamma = 0 the Bates profile is isothermal at the anchor temperature
    and 1/r = 1/r0 - kB T zeta / (G M mu). The integral (1 - e^-gamma zeta) /
    gamma cancels catastrophically below gamma zeta of about 1e-16, which
    once moved the rate fourfold at gamma = 1e-17 and failed at gamma = 0.
    """
    prof = _mars_profile()
    ref, _ = hydrostatic_rates(prof, M_MARS, 3000.0, gamma_bates=1e-12)
    for gamma in (1e-17, 0.0):
        per, det = hydrostatic_rates(prof, M_MARS, 3000.0, gamma_bates=gamma)
        # gamma = 1e-12 itself moves T by about gamma zeta, which the Jeans
        # exponent of about 300 amplifies to near 1e-8.
        assert sum(per.values()) == pytest.approx(sum(ref.values()), rel=1e-7, abs=0.0)
    ext = bates_extension(prof, M_MARS, 3000.0, gamma=0.0, n_levels=11)
    mu = ext['mu']
    np.testing.assert_allclose(ext['T'], 100.0, rtol=1e-15, atol=0.0)
    inv_r = 1.0 / ext['r0'] - kb * 100.0 * ext['zeta'] / (G * M_MARS * mu)
    np.testing.assert_allclose(1.0 / ext['r'], inv_r, rtol=1e-12, atol=0.0)


@pytest.mark.physics_invariant
def test_bates_series_and_expm1_branches_meet():
    """The closed form is exact on both sides of its series switch.

    1/r is checked against the integral written with math.expm1 at gamma
    zeta from 1e-7 to 1e-3, where a series used too far would err by about
    (gamma zeta)^2 / 6, and at negative gamma, where the series is wrong at
    any size.
    """
    prof = _mars_profile()
    base = bates_extension(prof, M_MARS, 300.0, n_levels=3)
    for gamma in (1e-7, 1e-5, 1e-3, -1e-3, -0.5):
        ext = dict(base, gamma=gamma)
        for zeta in (0.5, 1.0, 3.0):
            _r, _t, _n, inv_r = bates_state(ext, zeta)
            rise = -math.expm1(-gamma * zeta) / gamma
            t_int = ext['T_exo'] * zeta - (ext['T_exo'] - ext['T_top']) * rise
            expected = 1.0 / ext['r0'] - kb * t_int / (G * M_MARS * ext['mu'])
            assert float(inv_r) == pytest.approx(expected, rel=1e-13, abs=0.0)
    # Either side of the switch at gamma zeta = 1e-8 the two forms agree.
    below = bates_state(dict(base, gamma=0.999e-8), 1.0)[3]
    above = bates_state(dict(base, gamma=1.001e-8), 1.0)[3]
    assert float(above) == pytest.approx(float(below), rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
def test_exobase_locator_contract():
    """The exobase is where the mean free path equals the scale height.

    On the Mars model the exobase lies inside the extension (no flags) and
    the two lengths agree there to the root-finding tolerance. An extension
    that ends below the crossing returns its end with
    ``exobase_not_reached``; an anchor already rarefied enough returns
    zeta = 0 with ``exobase_at_anchor``.
    """
    prof = _mars_profile()
    ext = bates_extension(prof, M_MARS, 300.0)
    z_x, flags = find_exobase(ext, M_MARS)
    assert 0.0 < z_x < ext['zeta_end']
    assert flags == {}
    r, t, n, _inv = bates_state(ext, z_x)
    sigma, _prov = sigma_mixture(ext['vmr'], float(t))
    mfp = 1.0 / (math.sqrt(2.0) * sigma * float(n))
    h = kb * float(t) * float(r) ** 2 / (G * M_MARS * ext['mu'])
    assert mfp == pytest.approx(h, rel=1e-9, abs=0.0)
    short = bates_extension(prof, M_MARS, 300.0, zeta_max=0.5 * z_x)
    z_t, flags_t = find_exobase(short, M_MARS)
    assert flags_t.get('exobase_not_reached') is True
    assert z_t == pytest.approx(0.5 * z_x, rel=1e-12, abs=0.0)
    # A very rarefied anchor puts the exobase at the anchor itself.
    thin = dict(ext)
    thin['p0'] = ext['p0'] * 1e-12
    z_a, flags_a = find_exobase(thin, M_MARS)
    assert flags_a.get('exobase_at_anchor') is True
    assert z_a == 0.0


@pytest.mark.physics_invariant
def test_exobase_and_rate_do_not_move_with_the_quadrature_grid():
    """The quadrature grid sets the integration error and nothing else.

    The exobase state is identical at every grid, and the bulk rate on a
    trace-hydrogen carbon dioxide profile, where the supply integrals set
    the hydrogen rate, converges monotonically with the first-order error
    halving per doubling. An exobase snapped to the nearest grid level made
    the exobase move with the grid and let two grids agree by chance.
    """
    prof = _co2_hydrogen_profile(0.01)
    rates, exo = [], set()
    for n_levels in (100, 141, 200, 283, 400, 800):
        per, det = hydrostatic_rates(prof, M_MARS, 1000.0, n_levels=n_levels)
        rates.append(sum(per.values()))
        exo.add((det['zeta_exo'], det['r_exo'], det['T_exo'], det['n_exo']))
    assert len(exo) == 1
    assert all(b < a for a, b in zip(rates[:-1], rates[1:]))
    # Doublings 100 -> 200 -> 400 -> 800: the change halves each time.
    d1, d2, d3 = rates[0] - rates[2], rates[2] - rates[4], rates[4] - rates[5]
    assert d1 / d2 == pytest.approx(2.0, rel=0.05, abs=0.0)
    assert d2 / d3 == pytest.approx(2.0, rel=0.05, abs=0.0)


def test_trace_species_below_floor_are_pruned_not_dropped():
    """Sub-floor trace species skip the supply integrals but keep a rate.

    A species whose supply-free Jeans rate is already below one proton mass
    per year is numerically negligible; the branch must skip its expensive
    supply integrals (``pruned`` set) while still returning its (tiny,
    non-negative) Jeans rate, so totality is preserved. A heavy trace
    species on the cold Mars model is such a case.
    """
    prof = _mars_profile()
    vmr = {
        'CO2': prof.vmr['CO2'] - 1e-7,
        'H': prof.vmr['H'],
        'Kr': np.full(3, 1e-7),  # heavy trace: Jeans rate far below the floor
    }
    prof2 = Profile(p=prof.p, r=prof.r, T=prof.T, vmr=vmr, mmw=prof.mmw, kzz=None)
    per_el, det = hydrostatic_rates(prof2, M_MARS, 250.0)
    assert det['species']['Kr']['pruned'] is True
    assert det['species']['H']['pruned'] is False
    assert det['per_species_rate']['Kr'] >= 0.0
    assert det['per_species_rate']['Kr'] < det['per_species_rate']['H']
    # Conservation still holds with the pruned species included.
    assert sum(per_el.values()) == pytest.approx(
        sum(det['per_species_rate'].values()), rel=1e-9
    )


@pytest.mark.physics_invariant
def test_jeans_effusion_velocity_shape():
    """The effusion velocity carries the (1 + lambda) exp(-lambda) shape.

    Exact two-point ratio in lambda at fixed temperature and mass, and the
    thermal-speed prefactor scales as sqrt(T/m): heavier species at the
    same temperature effuse more slowly on both counts.
    """
    T, m = 300.0, 1.008 * amu
    v5 = jeans_effusion_velocity(T, m, 5.0)
    v10 = jeans_effusion_velocity(T, m, 10.0)
    assert v10 / v5 == pytest.approx((11.0 / 6.0) * math.exp(-5.0), rel=1e-12, abs=0.0)
    v_heavy = jeans_effusion_velocity(T, 16 * m, 5.0)
    assert v5 / v_heavy == pytest.approx(4.0, rel=0.01, abs=0.0)  # sqrt(16) prefactor
    assert v_heavy > 0.0


@pytest.mark.physics_invariant
def test_trace_species_survive_into_the_exobase_anchor():
    """A trace light species keeps its rate however thin it is.

    The escaping flux of a minor species is linear in its mixing ratio, so
    on a heavy background whose own rate is twenty decades lower the bulk
    rate must follow the trace hydrogen down without a step. A lower cut on
    the anchor mixing ratio would instead delete the species that carries
    the whole rate, and the rate would fall to the background's the moment
    the abundance crossed it.
    """
    rates, keys = [], []
    fractions = (1e-6, 1e-8, 1e-9, 1e-12, 1e-15)
    for x_h2 in fractions:
        prof = _co2_hydrogen_profile(x_h2)
        per_el, _det = hydrostatic_rates(prof, M_MARS, 1000.0)
        rates.append(sum(per_el.values()))
        keys.append(set(per_el))
    # Linear in abundance across nine decades, so no threshold sits inside.
    for x, rate in zip(fractions, rates):
        assert rate / x == pytest.approx(rates[0] / fractions[0], rel=1e-3, abs=0.0), (x, rate)
    # Hydrogen is reported at every abundance, never dropped from the split.
    assert all('H' in k for k in keys)
    # Removing it entirely is the only way to lose it, and then the rate
    # collapses to the heavy background, which is what the step looked like.
    bare = _co2_hydrogen_profile(0.0)
    per_el_bare, _ = hydrostatic_rates(bare, M_MARS, 1000.0)
    assert 'H' not in per_el_bare
    assert sum(per_el_bare.values()) < 1e-4 * rates[-1]


@pytest.mark.physics_invariant
def test_supply_quadrature_refines_to_its_target():
    """The supply integrals are refined until they stop moving the rate.

    The integrals are first-order in the log-pressure step, so the change
    between a grid and its refinement estimates the remaining error.
    Doubling from a coarse start must drive the change below the target and
    say so, the answer must be the finest grid's rather than an
    extrapolation, and a ceiling reached without meeting the target must be
    reported as such.
    """
    prof = _co2_hydrogen_profile(0.01)
    per, det = hydrostatic_rates_refined(prof, M_MARS, 1000.0, rtol=1e-2)
    conv = det['convergence']
    assert conv['converged'] is True
    assert conv['rel_change_bulk'] <= 1e-2
    assert conv['n_levels'] >= conv['n_levels_min']
    # The returned rates are the ones the finest grid produced.
    per_at_n, _ = hydrostatic_rates(prof, M_MARS, 1000.0, n_levels=conv['n_levels'])
    assert sum(per.values()) == pytest.approx(sum(per_at_n.values()), rel=1e-12, abs=0.0)
    # First order in the step: the coarse grid is measurably off, and the
    # refinement moves the answer toward the fine one monotonically.
    coarse, _ = hydrostatic_rates(prof, M_MARS, 1000.0, n_levels=100)
    fine, _ = hydrostatic_rates(prof, M_MARS, 1000.0, n_levels=3200)
    assert abs(sum(coarse.values()) - sum(fine.values())) / sum(fine.values()) > 1e-2
    assert sum(coarse.values()) > sum(per.values()) >= sum(fine.values())
    # A ceiling below the target is reported, not hidden.
    _p, det_capped = hydrostatic_rates_refined(
        prof, M_MARS, 1000.0, n_levels_min=50, n_levels_max=100, rtol=1e-12
    )
    assert det_capped['convergence']['converged'] is False
    assert det_capped['convergence']['n_levels'] == 100
    assert det_capped['convergence']['rel_change_bulk'] > 1e-12


def _n2_hydrogen_profile(m_p, r_top, t, x_h2):
    """Three-level isothermal nitrogen profile with a molecular hydrogen admixture."""
    mu = (1.0 - x_h2) * 28.0134 * amu + x_h2 * 2.016 * amu
    p = np.array([10.0, 1.0, 0.1])
    r = np.empty(3)
    r[2] = r_top
    for i in (1, 0):
        H = kb * t * r[i + 1] ** 2 / (G * m_p * mu)
        r[i] = r[i + 1] - H * math.log(p[i] / p[i + 1])
    vmr = {'N2': np.full(3, 1.0 - x_h2), 'H2': np.full(3, x_h2)}
    return Profile(p=p, r=r, T=np.full(3, t), vmr=vmr, mmw=np.full(3, mu), kzz=None)


@pytest.mark.physics_invariant
def test_refinement_converges_every_element_on_two_changes():
    """Refinement stops on two small changes, in the bulk and in every element.

    Nitrogen with 4.5% molecular hydrogen on a 0.176 Earth-mass planet at an
    exobase temperature of 3414 K: nitrogen sets the bulk alone and bypasses
    the supply integral, while the hydrogen rate still moves by about 5%,
    2.5%, 1.2%, and 0.6% per doubling (first order, so each change halves). A bulk-only criterion stopped at 800 levels
    with hydrogen 2.5% above its fine-grid value. At the default target the
    ceiling of 3200 is reached first and reported; with room to refine, the
    hydrogen rate lands within the target. At a 3% target the second small
    change comes at 1600 levels, where one small change would stop at 800.
    """
    m_p = 0.176 * 5.972e24
    prof = _n2_hydrogen_profile(m_p, 0.176**0.27 * 6.371e6 * 1.02, 162.4, 0.045)
    kw = dict(kzz_default=49.35)
    fine, _ = hydrostatic_rates(prof, m_p, 3414.0, n_levels=12800, **kw)
    per, det = hydrostatic_rates_refined(prof, m_p, 3414.0, **kw)
    conv = det['convergence']
    assert conv['rel_change_bulk'] < 1e-2  # the bulk alone would have stopped
    assert conv['converged'] is False and conv['n_levels'] == 3200
    h_rates = [
        hydrostatic_rates(prof, m_p, 3414.0, n_levels=n, **kw)[0]['H'] for n in (200, 400, 800)
    ]
    first, second = h_rates[0] / h_rates[1] - 1.0, h_rates[1] / h_rates[2] - 1.0
    assert 0.04 < first < 0.06 and second == pytest.approx(first / 2.0, rel=0.1, abs=0.0)
    per_more, det_more = hydrostatic_rates_refined(prof, m_p, 3414.0, n_levels_max=6400, **kw)
    assert det_more['convergence']['converged'] is True
    assert per_more['H'] == pytest.approx(fine['H'], rel=1e-2, abs=0.0)
    assert abs(per_more['H'] / fine['H'] - 1.0) < abs(per['H'] / fine['H'] - 1.0)
    _p, det_loose = hydrostatic_rates_refined(prof, m_p, 3414.0, rtol=3e-2, **kw)
    assert det_loose['convergence']['converged'] is True
    assert det_loose['convergence']['n_levels'] == 1600


@pytest.mark.physics_invariant
def test_exobase_temperature_floors_at_the_profile_top():
    """A prescribed exobase temperature never builds a falling thermosphere.

    An extension colder than its anchor puts the exobase more strongly
    bound than the anchor, inverting the construction and biasing the
    branch toward retention. A coupled run's profile top can warm past the
    prescribed value, so the value floors at the anchor, flagged, rather
    than raising.
    """
    prof = _co2_hydrogen_profile(0.01)
    t_top = float(prof.T[-1])
    above = bates_extension(prof, M_MARS, 4.0 * t_top)
    assert above['t_exo_floored'] is False
    assert float(above['T'][-1]) > t_top
    below = bates_extension(prof, M_MARS, 0.25 * t_top)
    assert below['t_exo_floored'] is True
    # Floored, not falling: the extension is isothermal at the anchor value.
    assert float(below['T'][-1]) == pytest.approx(t_top, rel=1e-12, abs=0.0)
    assert float(below['T'][0]) == pytest.approx(t_top, rel=1e-12, abs=0.0)
    # The exobase is no more bound than the level it extends from.
    per, det = hydrostatic_rates(prof, M_MARS, 0.25 * t_top)
    assert det['flags'].get('t_exo_floored_to_profile_top') is True
    lam_anchor = G * M_MARS * det['m_bar'] / (kb * t_top * float(prof.r[-1]))
    lam_exo = G * M_MARS * det['m_bar'] / (kb * det['T_exo'] * det['r_exo'])
    assert lam_exo <= lam_anchor
    # At the anchor temperature exactly, nothing is flagged.
    _p, det_eq = hydrostatic_rates(prof, M_MARS, t_top)
    assert 't_exo_floored_to_profile_top' not in det_eq['flags']


@pytest.mark.physics_invariant
def test_per_element_shares_follow_the_species_that_escape():
    """The split names which element leaves, not just how much in total.

    The split is renormalized onto the bulk rate, so a sum check passes for
    a permuted mapping; what must hold is the identity of the shares. On a
    CO2 host with one percent hydrogen, hydrogen carries the whole rate,
    decades above carbon and oxygen, and the CO2 that leaves splits onto
    carbon and oxygen in stoichiometric mass proportion.
    """
    prof = _co2_hydrogen_profile(0.01)
    per_el, det = hydrostatic_rates(prof, M_MARS, 1000.0)
    assert set(per_el) == {'H', 'C', 'O'}
    # Hydrogen carries the rate, and by twenty decades, so a permutation onto
    # carbon or oxygen cannot pass as a rounding difference.
    assert per_el['H'] > 1.0e19 * per_el['O']
    assert per_el['H'] > 1.0e19 * per_el['C']
    assert per_el['H'] == pytest.approx(det['per_species_rate']['H'], rel=1e-12, abs=0.0)
    # Oxygen above carbon, in the ratio the CO2 formula fixes: two oxygens of
    # 15.999 against one carbon of 12.011.
    assert per_el['O'] / per_el['C'] == pytest.approx(
        2.0 * species_mass_amu('O') / species_mass_amu('C'), rel=1e-9, abs=0.0
    )
    rate_co2 = det['per_species_rate']['CO2']
    m_co2 = species_mass_amu('CO2')
    assert per_el['C'] == pytest.approx(
        rate_co2 * species_mass_amu('C') / m_co2, rel=1e-9, abs=0.0
    )
    assert per_el['O'] == pytest.approx(
        rate_co2 * 2.0 * species_mass_amu('O') / m_co2, rel=1e-9, abs=0.0
    )


@pytest.mark.reference_pinned
def test_yelle_harmonic_mean_and_area_referral():
    """The Eq. 14 combination and the Eq. 15 area referral, at their scale.

    Yelle (2024, Icarus 416, 116099) combines the effusion flux and the
    diffusion-limited supply as half their harmonic mean in Eq. (14),
    ``phi = phi_J phi_l / (phi_J + phi_l)``, and refers the flux from the
    exobase back to the anchor radius through the ``(r_x / r_0)^2`` factor of
    Eq. (15). When the fluxes differ by orders of magnitude, the result
    approaches the smaller flux. The test uses comparable fluxes so the
    result differs appreciably from the minimum.
    """
    prof = _co2_hydrogen_profile(0.01)
    # 130 K puts the hydrogen effusion flux within a factor 1.6 of its supply.
    _per, det = hydrostatic_rates(prof, M_MARS, 130.0)
    d = det['species']['H']
    phi_j, phi_l, phi = d['phi_jeans'], d['phi_diffusion'], d['phi_per_area_r0']
    assert 0.5 < phi_j / phi_l < 3.0, 'the crossover state has drifted'
    assert phi == pytest.approx(phi_j * phi_l / (phi_j + phi_l), rel=1e-12, abs=0.0)
    # The minimum is about 1.6 times the combined flux here.
    assert phi < 0.75 * min(phi_j, phi_l)
    # Half the harmonic mean lies below both positive fluxes.
    assert phi < phi_j and phi < phi_l
    # Area referral: the flux is quoted at the anchor, so it carries the ratio
    # of the exobase and anchor areas explicitly.
    r_x, r_0 = det['r_exo'], det['r_anchor']
    assert r_x > r_0
    referral = (r_x / r_0) ** 2
    assert referral > 1.05, 'the referral factor is too close to 1 to discriminate'
    # Rebuild the effusion flux from the reported exobase quantities; the
    # referral is the only factor between local and quoted flux, and the
    # mixing ratio is the diffusively enriched exobase value.
    local = d['volkov_C'] * d['w_jeans'] * d['X_tilde_exo'] * det['n_exo']
    assert phi_j == pytest.approx(referral * local, rel=1e-9, abs=0.0)


def _ringing_top_profile(spike_K):
    """A Mars-mass CO2 column whose top level rings about a 200 K upper atmosphere.

    Pressure falls log-uniformly from 1e3 to 1e-5 Pa over 33 levels (eight
    decades); the temperature is 300 K in the bottom five decades and 200 K
    above, except the topmost level, which carries ``spike_K``. This is the
    pattern of an optically thin top layer whose radiative temperature the
    climate solve leaves poorly constrained.
    """
    p = np.logspace(3.0, -5.0, 33)
    T = np.where(np.log10(p) > -2.0, 300.0, 200.0)
    T[-1] = spike_K
    mu = 44.0095 * amu
    r = np.empty(33)
    r[0] = R_MARS
    for i in range(32):
        H = kb * T[i] * r[i] ** 2 / (G * M_MARS * mu)
        r[i + 1] = r[i] + H * math.log(p[i] / p[i + 1])
    vmr = {'CO2': np.full(33, 0.99), 'H': np.full(33, 0.01)}
    return Profile(p=p, r=r, T=T, vmr=vmr, mmw=np.full(33, mu), kzz=None)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_anchor_temperature_is_the_log_pressure_mean_of_the_top_decades():
    """The anchor is the trapezoidal log-pressure mean over the top decades.

    On the ringing column with a 1200 K top level, the top three decades
    span the 200 K layers and the spike, a quarter-decade apart: the
    trapezoid gives 200 K plus the spike's half cell, 1000 K times 0.125
    over 3 decades, so 241.67 K. One decade covers four cells of a quarter
    decade, giving 200 + 1000 * 0.125 = 325 K. Zero decades returns the top
    level, and more decades than the column holds average the whole column.
    The top level alone, the most plausible wrong anchor, lands 958 K away.
    """
    prof = _ringing_top_profile(1200.0)
    assert anchor_temperature(prof, 3.0) == pytest.approx(
        200.0 + 1000.0 * 0.125 / 3.0, rel=1e-9
    )
    assert anchor_temperature(prof, 1.0) == pytest.approx(325.0, rel=1e-9)
    assert anchor_temperature(prof, 0.0) == pytest.approx(1200.0, rel=1e-15)
    whole = np.trapezoid(prof.T, np.log10(prof.p)) / (
        np.log10(prof.p[-1]) - np.log10(prof.p[0])
    )
    assert anchor_temperature(prof, 40.0) == pytest.approx(whole, rel=1e-12)
    assert abs(anchor_temperature(prof, 3.0) - 1200.0) > 900.0


@pytest.mark.physics_invariant
def test_a_hot_top_spike_no_longer_sets_the_thermosphere():
    """A spike in the top level stops setting the thermosphere once the anchor averages.

    With the top level at 1200 K, above the 1000 K prescription, a top-level
    anchor floors the exobase temperature at the spike, and the hydrogen rate
    moves to 0.58 of that of the same column with a quiet 200 K top.
    Averaged over three decades the anchor is 242 K, nothing is floored, and
    the rate stays within 6% of the quiet column. A hotter anchor can raise
    or lower the rate depending on which limit sets it, so the size of the
    change is tested, not its sign.
    """
    spiked, quiet = _ringing_top_profile(1200.0), _ringing_top_profile(200.0)
    _p, det_top = hydrostatic_rates(spiked, M_MARS, 1000.0, anchor_decades=0.0)
    assert det_top['flags'].get('t_exo_floored_to_profile_top') is True
    assert det_top['T_exo'] == pytest.approx(1200.0, rel=1e-12)
    per_avg, det_avg = hydrostatic_rates(spiked, M_MARS, 1000.0)
    per_quiet, _d = hydrostatic_rates(quiet, M_MARS, 1000.0)
    per_top, _d = hydrostatic_rates(spiked, M_MARS, 1000.0, anchor_decades=0.0)
    assert 't_exo_floored_to_profile_top' not in det_avg['flags']
    assert abs(math.log(per_avg['H'] / per_quiet['H'])) < math.log(1.1)
    assert abs(math.log(per_top['H'] / per_quiet['H'])) > math.log(1.5)


@pytest.mark.physics_invariant
def test_anchor_weights_by_log_pressure_not_by_level():
    """On an uneven grid the anchor weights each layer by its pressure decades.

    Four levels at 1e-3.5, 1e-4, 1e-4.5 and 1e-5 Pa, at 400, 200, 200 and
    200 K, averaged over the top 1.5 decades: the bottom cell (half a decade,
    400 to 200 K) has mean 300 K and the two upper cells 200 K, so the
    trapezoid gives (0.5 * 300 + 1.0 * 200) / 1.5 = 233.33 K, while a mean over
    the four levels would give 250 K. A window narrower than one cell holds
    the top level alone and returns it.
    """
    lp = np.array([-3.5, -4.0, -4.5, -5.0])
    T = np.array([400.0, 200.0, 200.0, 200.0])
    prof = Profile(
        p=10.0**lp,
        r=R_MARS + np.array([0.0, 1.0e4, 2.0e4, 3.0e4]),
        T=T,
        vmr={'CO2': np.ones(4)},
        mmw=np.full(4, 44.0095 * amu),
        kzz=None,
    )
    assert anchor_temperature(prof, 1.5) == pytest.approx(700.0 / 3.0, rel=1e-9)
    assert abs(anchor_temperature(prof, 1.5) - float(np.mean(T))) > 10.0
    assert anchor_temperature(prof, 0.25) == pytest.approx(200.0, rel=1e-12)


@pytest.mark.physics_invariant
def test_anchor_window_holds_the_levels_inside_it():
    """A window edge between two levels averages the levels inside, without interpolating.

    Four levels at 1e-3.5, 1e-4, 1e-4.5 and 1e-5 Pa, at 400, 200, 260 and
    320 K, so the top differs from every level below it. A quarter decade
    holds the top level alone and returns its 320 K. An edge at 1.25 decades
    falls between the two lowest levels: the mean runs over the three levels
    inside, (0.5 * 230 + 0.5 * 290) / 1.0 = 260 K, where interpolating out to
    the edge would add a quarter-decade cell at 250 K and give 258 K.
    """
    lp = np.array([-3.5, -4.0, -4.5, -5.0])
    prof = Profile(
        p=10.0**lp,
        r=R_MARS + np.array([0.0, 1.0e4, 2.0e4, 3.0e4]),
        T=np.array([400.0, 200.0, 260.0, 320.0]),
        vmr={'CO2': np.ones(4)},
        mmw=np.full(4, 44.0095 * amu),
        kzz=None,
    )
    assert anchor_temperature(prof, 0.25) == pytest.approx(320.0, rel=1e-12)
    assert anchor_temperature(prof, 1.25) == pytest.approx(260.0, rel=1e-12)
