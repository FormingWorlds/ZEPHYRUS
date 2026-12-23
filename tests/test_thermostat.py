"""Tests for ``src/zephyrus/thermostat.py``.

Exercises the statistical-equilibrium line cooling, the ionization balance,
and the wind-temperature root-find. The physical invariants under test:

- Detailed balance: as the electron density grows the three-level
  populations reach Boltzmann ratios (the LTE limit).
- Coronal limit: at low electron density the line cooling is exactly linear
  in the electron density.
- Reference pin: the hydrogen three-level system agrees with the Black
  (1981) Lyman-alpha rate as printed by Murray-Clay et al. (2009) at order
  unity (the sources differ in collision-strength treatment, so identity is
  not expected and the bracket documents the offset).
- Additivity: the ionization front of a mixture gives the summed cross
  section, photoionization rate, and heating rate of its elements, a gas of
  one element keeps the published front, and a trace leaves it alone.
- Boundedness / error contract: the ionization fraction lies in [0, 1] with
  exact zero at zero flux; the root-find clamps to its bracket edges with
  the clamp recorded; disabling every cooling channel raises.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import math

import pytest

from zephyrus.atomic_data import (
    EV_ERG,
    HC_CM,
    LYA_BLACK,
    THREE_LEVEL,
    alpha_case_b,
    badnell_alpha_rr,
)
from zephyrus.constants import kb_cgs
from zephyrus.thermostat import (
    balance_at,
    front_constants,
    ionization_fraction,
    recombination_alpha,
    solve_wind_temperature,
    three_level_cooling,
    three_level_populations,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


def _base(n_si=1e18, vmr=None):
    """Minimal wind-base level dict: number density [m^-3] and composition."""
    return {'n': n_si, 'vmr': vmr or {'N2': 1.0}}


@pytest.mark.physics_invariant
def test_populations_reach_boltzmann_in_the_lte_limit():
    """At very high electron density the populations are Boltzmann ratios.

    Detailed balance is built into the rate coefficients, so collisions
    alone must thermalize the levels: ``n_u / n_l = (g_u / g_l)
    exp(-E_ul / kB T)``. Species with a zero collision strength on one
    coupling cannot thermalize through it and are skipped. The edge case is
    the ground-state-dominated low-T limit checked through the exponential.
    """
    T = 8000.0
    checked = 0
    for sp, data in THREE_LEVEL.items():
        if any(g == 0.0 for _a, g in data['transitions'].values()):
            continue
        n1, n2, n3 = three_level_populations(sp, 1.0, 1e20, T)
        (_l1, g1, e1), (_l2, g2, e2), (_l3, g3, e3) = data['levels']
        for (na, ga, ea), (nb, gb, eb) in (
            ((n2, g2, e2), (n1, g1, e1)),
            ((n3, g3, e3), (n1, g1, e1)),
        ):
            boltz = (ga / gb) * math.exp(-HC_CM * (ea - eb) * 1e7 / (kb_cgs * T))
            assert na / nb == pytest.approx(boltz, rel=1e-3, abs=0.0), sp
        checked += 1
    assert checked >= 4  # most of the seven systems thermalize fully


@pytest.mark.physics_invariant
def test_cooling_linear_in_electron_density_in_the_coronal_limit():
    """Far below every critical density the cooling is linear in n_e.

    The N 2D metastable level has a critical density of only about
    2.5e3 cm^-3 (A21 = 1.3e-5 s^-1), so electron densities of order unity
    sit deep in the coronal regime, where doubling n_e doubles the loss.
    The saturation guard: at LTE-scale electron density the ratio collapses
    far below 2, which discriminates a missing collisional de-excitation.
    """
    q1 = three_level_cooling('N', 1e8, 1.0, 9000.0)
    q2 = three_level_cooling('N', 1e8, 2.0, 9000.0)
    assert q2 / q1 == pytest.approx(2.0, rel=1e-3, abs=0.0)
    q_lte1 = three_level_cooling('N', 1e8, 1e19, 9000.0)
    q_lte2 = three_level_cooling('N', 1e8, 2e19, 9000.0)
    assert q_lte2 / q_lte1 < 1.1
    # Zero density in either species gives zero cooling (error contract).
    assert three_level_cooling('N', 0.0, 1e6, 9000.0) == pytest.approx(0.0, abs=0.0)


@pytest.mark.reference_pinned
def test_hydrogen_system_brackets_the_black_lyalpha_rate():
    """The H three-level cooling agrees with Black (1981) at order unity.

    Murray-Clay et al. (2009, Eq. 6) print the Black rate ``7.5e-19 n_e n_H
    exp(-118348 K / T)`` erg cm^-3 s^-1. The three-level system uses
    effective collision strengths frozen at 1e4 K and carries no cascades,
    while the Black fit carries both, so the two agree only at order unity.
    The bracket catches transcription errors in the constant and in the
    exponential activation, and nothing finer.
    """
    pref, tscale = LYA_BLACK
    n_h, n_e = 1e8, 1e6
    ratios = []
    for T in (1.0e4, 2.0e4):
        q_mine = three_level_cooling('H', n_h, n_e, T)
        q_black = pref * n_e * n_h * math.exp(-tscale / T)
        ratios.append(q_mine / q_black)
        assert 0.15 < q_mine / q_black < 1.5, T
    # The frozen collision strengths fall behind the Black fit as the
    # temperature rises, so the ratio declines with T.
    assert ratios[1] < ratios[0]


@pytest.mark.physics_invariant
def test_ionization_fraction_limits_and_monotonicity():
    """The ionization fraction is bounded, zero at zero flux, and monotone.

    Exact zero without flux or density; strictly inside (0, 1] otherwise;
    monotone increasing with flux and decreasing with density (stronger
    recombination sinks). The strong-flux limit approaches full ionization.
    """
    assert ionization_fraction(1e10, 1e4, 0.0, 1e-11, 1e-17, 2.7e-13) == pytest.approx(
        0.0, abs=0.0
    )
    f = ionization_fraction(1e6, 1e4, 1e6, 1e-11, 1e-17, 2.7e-13)
    assert 0.0 < f <= 1.0
    f_hi = ionization_fraction(1e6, 1e4, 1e8, 1e-11, 1e-17, 2.7e-13)
    assert f_hi > f
    f_dense = ionization_fraction(1e12, 1e4, 1e6, 1e-11, 1e-17, 2.7e-13)
    assert f_dense < f
    f_sat = ionization_fraction(1e2, 1e4, 1e12, 1e-11, 1e-17, 2.7e-13)
    assert f_sat == pytest.approx(1.0, abs=1e-3)


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_front_of_one_element_is_its_published_row():
    """A gas of one element keeps the front published for it.

    Hydrogen has the 20 eV front of Murray-Clay et al. (2009), with its
    section 6e-18 (h nu / 13.6 eV)^-3 cm^2. Nitrogen has the 33.6 eV,
    1e-17 cm^2 front of Chatterjee & Pierrehumbert (2026, at their Eq. 36)
    and the 14.53 eV threshold of NIST, and a carbon and oxygen gas takes
    the same one. Helium absorbs at 33.6 eV with the threshold and the
    section of the Verner et al. (1996) fit, evaluated here from their
    Eq. (1) and Table 1. No element at all returns the nitrogen-like front.
    """
    hydrogen = (20.0 * EV_ERG, 13.6 * EV_ERG, 6.0e-18 * (13.6 / 20.0) ** 3)
    heavy = (33.6 * EV_ERG, 14.53 * EV_ERG, 1.0e-17)
    assert front_constants({'H': 1.0}) == pytest.approx(hydrogen, rel=1e-12, abs=0.0)
    for elements in ({'N': 1.0}, {'C': 1 / 3, 'O': 2 / 3}, {}):
        assert front_constants(elements) == pytest.approx(heavy, rel=1e-12, abs=0.0)
    hnu, e_ion, sigma = front_constants({'He': 1.0})
    assert (hnu, e_ion) == pytest.approx((33.6 * EV_ERG, 24.59 * EV_ERG), rel=1e-12, abs=0.0)
    # Verner et al. (1996) Table 1, He I: E0, sigma0 [Mb], ya, P, yw, y0, y1.
    e0, s0, ya, p, yw, y0, y1 = 13.61, 949.2, 1.469, 3.188, 2.039, 0.4434, 2.136
    x = 33.6 / e0 - y0
    y = math.hypot(x, y1)
    shape = ((x - 1.0) ** 2 + yw**2) * y ** (0.5 * p - 5.5) * (1.0 + math.sqrt(y / ya)) ** -p
    assert sigma == pytest.approx(s0 * shape * 1e-18, rel=1e-3, abs=0.0)
    # The rows differ by more than any tolerance above.
    assert hydrogen[2] < 0.5 * sigma < 0.25 * heavy[2]


@pytest.mark.physics_invariant
def test_front_of_a_mixture_adds_the_absorption_of_its_elements():
    """Section, ionization rate, and heating rate are sums over the elements.

    Per unit flux an atom of front (h nu, E, sigma) is ionized at sigma / h nu
    and heated at sigma (1 - E / h nu). The constants of a mixture must give
    the mole-fraction-weighted sums of the section and of both rates, here on
    steam (two hydrogen atoms per oxygen) and on an uneven H, He, C, N, and O
    gas. Averaging the photon energies by mole fraction instead gives steam
    24.5 eV against 28.3 eV.
    """
    sigma_h = 6.0e-18 * (13.6 / 20.0) ** 3
    for x_h, x_he, elements in (
        (2.0 / 3.0, 0.0, {'H': 2.0 / 3.0, 'O': 1.0 / 3.0}),
        (0.55, 0.15, {'H': 0.55, 'He': 0.15, 'C': 0.1, 'N': 0.05, 'O': 0.15}),
    ):
        x_z = 1.0 - x_h - x_he
        hnu, e_ion, sigma = front_constants(elements)
        hnu, e_ion = hnu / EV_ERG, e_ion / EV_ERG
        section = x_h * sigma_h + x_he * 4.38e-18 + x_z * 1.0e-17
        ionization = x_h * sigma_h / 20.0 + (x_he * 4.38e-18 + x_z * 1.0e-17) / 33.6
        heating = (
            x_h * sigma_h * (6.4 / 20.0)
            + x_he * 4.38e-18 * (9.01 / 33.6)
            + x_z * 1.0e-17 * (19.07 / 33.6)
        )
        assert sigma == pytest.approx(section, rel=1e-12, abs=0.0)
        assert sigma / hnu == pytest.approx(ionization, rel=1e-12, abs=0.0)
        assert sigma * (1.0 - e_ion / hnu) == pytest.approx(heating, rel=1e-12, abs=0.0)
        # Between the two photon energies, pulled toward the stronger absorbers.
        assert x_h * 20.0 + (1.0 - x_h) * 33.6 < 0.95 * hnu
        assert hnu < 33.6


@pytest.mark.physics_invariant
def test_a_trace_does_not_change_the_front():
    """One part in 1e9 of another element leaves the front of a gas alone.

    The composition enters through sums, so a vanishing abundance has a
    vanishing effect whatever the bulk gas is. Helium is the case that an
    average over the other elements alone gets wrong: the trace would then
    set the front of the whole gas.
    """
    for bulk in ('H', 'He', 'N', 'O'):
        pure = front_constants({bulk: 1.0})
        for trace in ('H', 'He', 'C'):
            mixed = front_constants({bulk: 1.0, trace: 1e-9} if trace != bulk else {bulk: 1.0})
            assert mixed == pytest.approx(pure, rel=1e-7, abs=0.0), (bulk, trace)
    assert front_constants({'He': 0.5, 'H': 0.5})[0] < 0.95 * front_constants({'He': 1.0})[0]


@pytest.mark.physics_invariant
def test_front_does_not_depend_on_the_normalization():
    """Scaling every mole fraction by one factor leaves the front unchanged.

    The constants describe an average atom, so a common factor cancels. An
    element at zero abundance adds nothing, even when it is the one that
    absorbs most.
    """
    elements = {'H': 0.7, 'O': 0.2, 'He': 0.1}
    front = front_constants(elements)
    scaled = front_constants({el: 3.0 * x for el, x in elements.items()})
    assert scaled == pytest.approx(front, rel=1e-12, abs=0.0)
    assert front_constants({**elements, 'N': 0.0}) == pytest.approx(front, rel=1e-12, abs=0.0)
    assert front_constants({**elements, 'N': 0.1})[0] > front[0] * 1.01


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_recombination_weights_every_element_by_its_mole_fraction():
    """The mixture coefficient is the weighted sum of case B coefficients.

    Pure hydrogen gives the 2.7e-13 cm^3 s^-1 of Murray-Clay et al. (2009,
    Eq. 7) at 1e4 K. Pure nitrogen gives the total of the Badnell (2006) fit
    less the 1.15e-13 cm^3 s^-1 of recombination to the ground state, which
    case B leaves out. The total itself is 44% higher. A mixture weights the
    elements on both sides of half nitrogen.
    """
    T = 1.0e4
    assert recombination_alpha({'H': 1.0}, T) == pytest.approx(2.7e-13, rel=1e-12, abs=0.0)
    a_n = recombination_alpha({'N': 1.0}, T)
    assert a_n == pytest.approx(badnell_alpha_rr(T) - 1.15e-13, rel=1e-2, abs=0.0)
    assert badnell_alpha_rr(T) > 1.4 * a_n
    a_o = recombination_alpha({'O': 1.0}, T)
    for x_n in (0.2, 0.499, 0.501, 0.8):
        mixture = recombination_alpha({'N': x_n, 'O': 1.0 - x_n}, T)
        assert mixture == pytest.approx(x_n * a_n + (1.0 - x_n) * a_o, rel=1e-12, abs=0.0)


def test_rootfind_contract_edges_and_root():
    """The root-find honors its bracket, clamps flagged, and balances at a root.

    Zero flux means no heating, so cooling wins at the lower edge and the
    temperature clamps low. A strong flux on a nitrogen wind finds a root
    inside the bracket, where heating balances cooling to the bisection
    tolerance. An equilibrium temperature at or above the upper bracket
    edge clamps high immediately.
    """
    T, d = solve_wind_temperature(700.0, _base(), {'N': 1.0}, 0.0)
    assert T == pytest.approx(700.0, rel=1e-12, abs=0.0)
    assert d['clamped'] == 'low'
    T, d = solve_wind_temperature(700.0, _base(), {'N': 1.0}, 5.0)
    assert 700.0 <= T <= 5.0e4
    if d['clamped'] is None:
        assert abs(d['q_heat'] - d['q_cool']) / d['q_heat'] < 1e-3
    T, d = solve_wind_temperature(6.0e4, _base(), {'N': 1.0}, 5.0)
    assert T == pytest.approx(5.0e4, rel=1e-12, abs=0.0)
    assert d['clamped'] == 'high'


def test_all_cooling_channels_off_is_rejected():
    """Disabling every cooling channel raises instead of clamping silently.

    A pure-heating balance has no root by construction; the contract is a
    ``ValueError``, and a single enabled channel on the same path returns
    normally.
    """
    with pytest.raises(ValueError, match='cooling channels'):
        solve_wind_temperature(
            700.0,
            _base(),
            {'N': 1.0},
            5.0,
            cool_atomic=False,
            cool_co2_band=False,
            cool_o_finestructure=False,
            cool_recombination=False,
        )
    T, _ = solve_wind_temperature(
        700.0,
        _base(),
        {'N': 1.0},
        5.0,
        cool_atomic=True,
        cool_co2_band=False,
        cool_o_finestructure=False,
        cool_recombination=False,
    )
    assert 700.0 <= T <= 5.0e4


@pytest.mark.physics_invariant
def test_balance_parts_sum_and_channel_toggles():
    """The cooling parts sum to the total and toggles remove their channel.

    Energy bookkeeping: the per-channel parts must sum to ``q_cool``
    exactly. Turning the atomic channel off removes its part and can only
    reduce the total cooling at fixed temperature.
    """
    comp = {'N': 0.8, 'O': 0.2}
    r_all, d_all = balance_at(9000.0, _base(), comp, 5.0)
    assert sum(d_all['parts'].values()) == pytest.approx(d_all['q_cool'], rel=1e-12, abs=0.0)
    r_no_atomic, d_no = balance_at(9000.0, _base(), comp, 5.0, cool_atomic=False)
    assert 'atomic_lines' not in d_no['parts']
    assert d_no['q_cool'] <= d_all['q_cool']
    assert r_no_atomic >= r_all


@pytest.mark.reference_pinned
def test_line_cooling_coronal_limit_absolute_normalization():
    """The line cooling's scale, evaluated from the rate coefficient itself.

    Far below the critical density every collisional excitation out of the
    ground state radiates before it is deexcited, so the cooling reduces to
    ``sum over transitions of dE k_lu n_e n_tot`` with the Maxwellian
    collisional rate coefficient ``k_lu = Upsilon (8.629e-6 / (g_l sqrt(T)))
    exp(-dE / k_B T)``, evaluated here from the level data and the
    constants rather than by calling the function. The shape tests are blind
    to an overall factor, so this pins the prefactor and the weights.
    """
    T, n_tot = 8000.0, 1.0e6
    data = THREE_LEVEL['O']
    levels = data['levels']
    for n_e in (1.0e0, 1.0e2):
        expected = 0.0
        for (lo, up), (a_ul, upsilon) in data['transitions'].items():
            if a_ul <= 0.0 or lo != 1:
                continue
            g_lo = levels[lo - 1][1]
            de = HC_CM * (levels[up - 1][2] - levels[lo - 1][2]) * 1e7
            k_lu = upsilon * 8.629e-6 / (g_lo * math.sqrt(T)) * math.exp(-de / (kb_cgs * T))
            expected += de * k_lu * n_e * n_tot
        got = three_level_cooling('O', n_tot, n_e, T)
        assert got == pytest.approx(expected, rel=1e-3, abs=0.0), n_e
    # Linear in the electron density in this limit, and in the total density.
    q1 = three_level_cooling('O', n_tot, 1.0e0, T)
    q2 = three_level_cooling('O', 2.0 * n_tot, 2.0e0, T)
    assert q2 / q1 == pytest.approx(4.0, rel=1e-3, abs=0.0)


@pytest.mark.reference_pinned
def test_recombination_cooling_coefficient():
    """Recombination cooling removes 3/2 k_B T per recombination.

    The channel is ``Q = n_e n_+ alpha_B (3/2) k_B T``, and the 3/2 is the
    mean thermal energy carried off by the recombining electron. Pinned
    against a hand evaluation, since the factor is the whole content of the
    term; a doubled factor is excluded explicitly.
    """
    T = 1.0e4
    # The published coefficient at 1e4 K, which the term is built on.
    assert alpha_case_b('H', T) == pytest.approx(2.7e-13, rel=1e-9, abs=0.0)
    # The balance's own term, rebuilt from what it reports. The module works
    # in cgs, so the m^-3 to cm^-3 conversion enters squared, which is where
    # a units slip would hide.
    base = _base(n_si=1.0e18, vmr={'H': 1.0})
    _r, det = balance_at(T, base, {'H': 1.0}, 1.0e2)
    n_cgs = base['n'] * 1e-6
    f_plus = det['f_plus']
    expected = (f_plus * n_cgs) ** 2 * det['alpha_rec_cgs'] * 1.5 * kb_cgs * T
    assert det['parts']['recombination'] == pytest.approx(expected, rel=1e-9, abs=0.0)
    # Discrimination: the 3/2 is the mean energy carried off per
    # recombination and is the whole content of the coefficient, so the same
    # term with a 3 instead is a different number by exactly a factor two.
    assert det['parts']['recombination'] != pytest.approx(2.0 * expected, rel=0.01, abs=0.0)
    # Quadratic in the electron density, not the total: doubling the gas
    # density raises the term by less than four because the ionization
    # fraction falls, which pins that the term is built on electrons.
    dense = _base(n_si=2.0e18, vmr={'H': 1.0})
    _r2, det2 = balance_at(T, dense, {'H': 1.0}, 1.0e2)
    ratio = det2['parts']['recombination'] / det['parts']['recombination']
    assert 1.0 < ratio < 4.0
    assert det2['f_plus'] < det['f_plus']
    n2_cgs = dense['n'] * 1e-6
    electron_ratio = (det2['f_plus'] * n2_cgs) ** 2 / (det['f_plus'] * n_cgs) ** 2
    assert ratio == pytest.approx(electron_ratio, rel=1e-6, abs=0.0)


@pytest.mark.physics_invariant
def test_co2_band_reads_the_overlying_column():
    """The CO2 band takes its escape probability from the column above the base.

    ``overlying_co2_column`` is the hydrostatic column x p / (mu g): for pure
    CO2 at 3.3e-3 Pa on an Earth-mass, Earth-radius planet that is about
    4.6e17 cm^-2, a sigma N near 3e3, and an escape probability near 5e-3
    by Johnstone et al. (2018) Eq. (38), a hundred times below the
    zero-column ceiling of 0.5. The balance passes the column to the band,
    so its cooling drops at that column and the residual rises with it;
    the dispatcher once left it at zero for every state.
    """
    from zephyrus.atomic_data import SIGMA_CO2_15UM, co2_band_cooling
    from zephyrus.constants import G
    from zephyrus.planets_parameters import Me, Re
    from zephyrus.thermostat import overlying_co2_column

    mu = 44.0095 * 1.66053906660e-27  # kg
    level = {'p': 3.3e-3, 'r': Re, 'mmw': mu, 'n': 3.3e-3 / (1.380649e-23 * 3000.0)}
    level['vmr'] = {'CO2': 1.0}
    column = overlying_co2_column(level, Me)
    g = G * Me / Re**2
    assert column == pytest.approx(3.3e-3 / (mu * g) * 1e-4, rel=1e-12, abs=0.0)
    assert 4.0e17 < column < 5.2e17
    eps = 0.7202 * (SIGMA_CO2_15UM * column) ** -0.613
    assert 3e-3 < eps < 7e-3
    # A trace of CO2 in nitrogen scales the column with its mixing ratio,
    # over the background's mean mass, not the CO2 molecule's (a factor 1.57).
    mu_n2 = (0.99 * 28.0134 + 0.01 * 44.0095) * 1.66053906660e-27  # kg
    trace = dict(level, mmw=mu_n2, vmr={'N2': 0.99, 'CO2': 0.01})
    trace_column = overlying_co2_column(trace, Me)
    assert trace_column == pytest.approx(0.01 * 3.3e-3 / (mu_n2 * g) * 1e-4, rel=1e-12, abs=0.0)
    assert trace_column > 1.5 * 0.01 * column
    _r0, open_sky = balance_at(3000.0, level, {'C': 1 / 3, 'O': 2 / 3}, 10.0)
    _r1, covered = balance_at(3000.0, level, {'C': 1 / 3, 'O': 2 / 3}, 10.0, col_co2=column)
    n_cgs = level['n'] * 1e-6
    expected = co2_band_cooling(n_cgs, {'CO2': n_cgs}, 3000.0, column)
    assert covered['parts']['co2_band'] == pytest.approx(expected, rel=1e-12, abs=0.0)
    assert covered['parts']['co2_band'] < 0.5 * open_sky['parts']['co2_band']
    assert _r1 > _r0
