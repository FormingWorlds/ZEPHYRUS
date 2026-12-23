"""Tests for ``src/zephyrus/hydrodynamic.py``.

Exercises the energy-limited and radiation-recombination-limited rates and
the machinery that selects between them. The physical invariants under test:

- Reference pins: the Erkaev et al. (2007) Table 1 tidal enhancement
  factors within 1 percent, and the factor's leading-order value
  ``1.5 (xi - 1)^2`` next to its double root; the Caldiroli et al. (2022) efficiency fit at
  spot points of its validity box; the Lopez (2017) printed wind mean-mass
  pairs; the Murray-Clay et al. (2009) fiducial hot Jupiter (base Jeans
  parameter, sonic radius, and sonic-point Knudsen numbers with their
  Coulomb cross section).
- Monotonicity / symmetry: the RR rate scales as the square root of the
  XUV flux and the EL rate linearly in it.
- Boundedness / error contract: the subcritical floor holds the density at
  the base value, and the efficiency fit rejects its complex-valued region
  by falling back with a flag.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import math

import pytest

from zephyrus.atomic_data import EV_ERG, SIGMA_NU0_H, SIGMA_NU_N
from zephyrus.constants import G, ev2joule, m_p
from zephyrus.hydrodynamic import (
    caldiroli_efficiency,
    el_rate,
    hill_radius_periapsis,
    k_tide,
    pl_rate,
    rr_chain,
    selection_mechanism,
    wind_mean_masses,
)
from zephyrus.knudsen import mean_free_path, sonic_scale_height
from zephyrus.planets_parameters import Me, Mjup, Ms, Re, Rjup
from zephyrus.thermostat import front_constants

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

# Erkaev et al. (2007) Table 1: (xi, printed enhancement factor 1/K).
ERKAEV_TABLE1 = [
    (2.9, 1.97),
    (3.0, 1.92),
    (3.5, 1.70),
    (3.7, 1.65),
    (3.8, 1.63),
    (4.3, 1.53),
    (5.9, 1.34),
]

# Spot evaluations of the Caldiroli et al. (2022) Appendix A.1 fit at K = 1,
# (log10 phi [cgs], F_XUV/rho_p [cgs], eta), evaluated from the published
# formulas independently of this implementation.
CALDIROLI_SPOTS = [
    (12.20, 1e3, 8.8e-1),
    (12.20, 1e6, 1.5e-1),
    (12.80, 1e4, 4.5e-1),
    (13.00, 1e4, 1.2e-1),
    (13.10, 1e5, 2.6e-2),
    (13.29, 1e6, 8.7e-4),
]


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_erkaev_table1_enhancement_factors():
    """The tidal factor reproduces the published Table 1 within 1 percent.

    Erkaev et al. (2007) print the enhancement ``1/K`` for seven observed
    hot Jupiters; each must match, and the factor must fall monotonically
    toward 1 as ``xi`` grows (boundedness: ``K`` in (0, 1) throughout).
    """
    for xi, inv_k in ERKAEV_TABLE1:
        assert 1.0 / k_tide(xi) == pytest.approx(inv_k, rel=0.011, abs=0.0), xi
        assert 0.0 < k_tide(xi) < 1.0
    # Defined only above the double root: below it the polynomial exceeds 1
    # and would cut the rate where the tide is strongest, so it raises.
    for outside in (1.0, 0.5, 0.0, -2.0):
        with pytest.raises(ValueError, match='xi > 1'):
            k_tide(outside)
    # Divergence at the root, which is why a near-Roche rate is flagged:
    # the inflation is 83-fold at xi = 1.1 and 6.7e5-fold just above 1.
    assert 1.0 / k_tide(1.1) == pytest.approx(83.2, rel=0.01, abs=0.0)
    assert 1.0 / k_tide(1.001) == pytest.approx(6.68e5, rel=0.01, abs=0.0)
    factors = [1.0 / k_tide(xi) for xi, _ in ERKAEV_TABLE1]
    assert all(a >= b for a, b in zip(factors, factors[1:]))


@pytest.mark.physics_invariant
def test_k_tide_stays_positive_next_to_its_double_root():
    """The tidal factor keeps its leading-order value as xi approaches 1.

    Next to the double root ``K = (xi - 1)^2 (2 xi + 1) / (2 xi^3)`` tends
    to ``1.5 (xi - 1)^2``, with a relative correction of about
    ``2.3 (xi - 1)``. A planet whose radius grows toward its Hill radius
    passes through this corner, and the rates divide by ``K``, so the
    factor must stay positive and accurate down to the smallest ``xi > 1``.
    """
    for d in (1e-7, 1e-9, 1e-10, 1e-12):
        xi = 1.0 + d
        dxi = xi - 1.0  # exact in float64, so the reference carries no rounding
        assert k_tide(xi) > 0.0, d
        assert k_tide(xi) == pytest.approx(1.5 * dxi**2, rel=1e-6, abs=0.0), d
    # Edge case: the smallest float above the root still gives a positive factor.
    assert k_tide(math.nextafter(1.0, 2.0)) > 0.0
    # Discrimination: the expanded polynomial, the most plausible rewrite,
    # is off by more than 10 percent at xi - 1 = 1e-8 and goes negative at 3e-9.
    xi = 1.0 + 1e-8
    expanded = 1.0 - 3.0 / (2.0 * xi) + 1.0 / (2.0 * xi**3)
    assert abs(expanded / (1.5 * (xi - 1.0) ** 2) - 1.0) > 0.1
    xi = 1.0 + 3e-9
    assert 1.0 - 3.0 / (2.0 * xi) + 1.0 / (2.0 * xi**3) < 0.0
    with pytest.raises(ValueError, match='xi > 1'):
        k_tide(1.0)


def _planet_for(log_phi, f_over_rho_cgs):
    """Invert (log10 phi, F/rho in cgs) into (M_p, R_p, F_xuv) at 2 Earth radii."""
    r_p = 2.0 * Re
    phi_si = 10**log_phi * 1e-4
    m_planet = phi_si * r_p / G
    rho_p = m_planet / (4.0 / 3.0 * math.pi * r_p**3)
    f_cgs = f_over_rho_cgs * (rho_p * 1e-3)
    return m_planet, r_p, f_cgs * 1e-3


@pytest.mark.reference_pinned
def test_caldiroli_fit_spot_values_and_flux_guard():
    """The efficiency fit reproduces spot evaluations and rejects its floor.

    Six points across the fit's validity box reproduce the published
    formulas to 5 percent, spanning three decades of efficiency (the
    collapse toward 1e-3 at high potential is the physical content). Below
    ``F_XUV / rho_p = 1e2`` cgs the formulas turn complex; the fit must
    return None with the flag instead of a complex or extrapolated number.
    """
    for log_phi, f_over_rho, eta_ref in CALDIROLI_SPOTS:
        m_planet, r_p, f_xuv = _planet_for(log_phi, f_over_rho)
        eta, _flags = caldiroli_efficiency(f_xuv, m_planet, r_p, K=1.0)
        assert eta == pytest.approx(eta_ref, rel=0.05, abs=0.0), (log_phi, f_over_rho)
    m_planet, r_p, f_xuv = _planet_for(12.5, 0.5)  # F/rho below the 1e2 bound
    eta, flags = caldiroli_efficiency(f_xuv, m_planet, r_p, K=1.0)
    assert eta is None
    assert flags.get('caldiroli_below_flux_bound') is True


@pytest.mark.reference_pinned
def test_wind_mean_masses_against_lopez_pairs():
    """The mean-mass rule recovers the published pairs it can recover.

    Lopez (2017) prints (mu_wind, mu_plus) = (0.62, 1.3) for a 90/10 H/He
    wind and (3, 6) for steam (fully dissociated 2:1 H:O), in atomic mass
    units. The rule counts electrons and singly ionizes the heavies, so the
    per-ion mass is exactly twice the per-particle mass: the steam pair is
    recovered on both entries, while the H/He pair is internally
    inconsistent in the source (1.3 halves to 0.65, not 0.62). The test pins
    the per-ion reading rather than widening a tolerance until both fit.
    """
    mu_w, mu_i = wind_mean_masses({'H': 0.9, 'He': 0.1})
    assert mu_i == pytest.approx(1.3, rel=0.01, abs=0.0)
    assert mu_w == pytest.approx(0.65373, rel=1e-4, abs=0.0)
    assert mu_w != pytest.approx(0.62, rel=0.01, abs=0.0)
    mu_w, mu_i = wind_mean_masses({'H': 2.0 / 3.0, 'O': 1.0 / 3.0})
    assert mu_w == pytest.approx(3.0, rel=0.01, abs=0.0)
    assert mu_i == pytest.approx(6.0, rel=0.01, abs=0.0)
    assert mu_i == pytest.approx(2.0 * mu_w, rel=1e-12, abs=0.0)
    # Unit convention: the values are in atomic mass units, so a bare atom
    # comes back as its own standard atomic weight and not as a mass in kg.
    assert wind_mean_masses({'H': 1.0})[1] == pytest.approx(1.008, rel=1e-12, abs=0.0)
    assert wind_mean_masses({'O': 1.0})[1] == pytest.approx(15.999, rel=1e-12, abs=0.0)


@pytest.mark.physics_invariant
def test_rr_subcritical_floor_semantics():
    """A subcritical sonic point floors at the base with the base density.

    A cool 1e4 K hydrogen wind on an Earth-mass planet has its formal sonic
    radius inside the base radius; the chain must flag it, floor the sonic
    radius at the base, hold the density at the base value, and apply no
    barometric suppression (factor exactly 1).
    """
    rr = rr_chain(1.0 * Me, 10.0, 1.0 * Re, 1.0e4, {'H': 1.0})
    assert rr['subcritical'] is True
    assert rr['R_s'] == pytest.approx(1.0 * Re, rel=1e-12, abs=0.0)
    assert rr['R_s_calc'] < 1.0 * Re
    assert rr['rho_s'] == pytest.approx(rr['rho_base'], rel=1e-12, abs=0.0)
    assert rr['barometric_factor'] == pytest.approx(1.0, rel=1e-12, abs=0.0)
    assert selection_mechanism(rr, 'RR') == 'RR-selected:subcritical-floor'


@pytest.mark.physics_invariant
def test_rr_barometric_factor_separates_the_two_rr_regimes():
    """The barometric factor, not the label, says why an RR win is small.

    A heavy C-O wind on a massive planet is strongly bound: the factor is
    ``exp(3/2 - lambda_b)`` and suppresses the sonic-point density by
    decades, so its rate is small because the isothermal wind cannot carry
    material that far. A loosely bound hydrogen wind keeps a factor of
    order unity, so its rate is the recombination-limited base ionization.
    The selection string reports which candidate won and nothing more:
    both supercritical cases read ``RR-selected``.
    """
    rr = rr_chain(10.0 * Me, 10.0, 2.0 * Re, 1.0e4, {'C': 1.0 / 3.0, 'O': 2.0 / 3.0})
    assert rr['subcritical'] is False
    assert rr['barometric_factor'] == pytest.approx(
        math.exp(1.5 - rr['lambda_b']), rel=1e-12, abs=0.0
    )
    # Strongly bound: several decades of suppression, so the sonic-point
    # density is far below the base density.
    assert rr['lambda_b'] > 4.0
    assert rr['barometric_factor'] < 1.0e-2
    assert rr['rho_s'] == pytest.approx(
        rr['rho_base'] * rr['barometric_factor'], rel=1e-12, abs=0.0
    )

    rr_h = rr_chain(0.7 * Mjup, 5.0, 2.0 * Rjup, 1.0e4, {'H': 1.0})
    assert not rr_h['subcritical']
    # Loosely bound: the factor is of order unity, two decades above the
    # heavy case, so the factor separates the two RR readings.
    assert 2.0 < rr_h['lambda_b'] < 4.0
    assert rr_h['barometric_factor'] > 1.0e2 * rr['barometric_factor']
    assert 0.1 < rr_h['barometric_factor'] <= 1.0

    # The string has three outcomes and no threshold: both are supercritical
    # RR wins, so any split on lambda_b would label them differently.
    assert selection_mechanism(rr, 'RR') == 'RR-selected'
    assert selection_mechanism(rr_h, 'RR') == 'RR-selected'
    assert selection_mechanism(rr, 'EL') == 'EL-selected'
    assert selection_mechanism(rr, 'PL') == 'PL-selected'


@pytest.mark.physics_invariant
def test_flux_scalings_of_both_limits():
    """The RR rate scales as sqrt(F_XUV) and the EL rate linearly in it.

    The square root comes from ionization equilibrium at the base (ion
    density proportional to sqrt of the ionizing flux); linearity is the
    energy-limited budget. A spurious offset or a wrong power fails the
    exact two-point ratios.
    """
    a = rr_chain(5 * Me, 1.0, 1.5 * Re, 1e4, {'H': 1.0})
    b = rr_chain(5 * Me, 100.0, 1.5 * Re, 1e4, {'H': 1.0})
    assert b['mdot_rr'] / a['mdot_rr'] == pytest.approx(10.0, rel=1e-6, abs=0.0)
    lo = el_rate(0.1, 1.0, Re, 1.1 * Re, Me, 1.0)
    hi = el_rate(0.1, 100.0, Re, 1.1 * Re, Me, 1.0)
    assert hi / lo == pytest.approx(100.0, rel=1e-12, abs=0.0)
    # Zero-flux limits: no driver, no escape, for both chains.
    assert el_rate(0.1, 0.0, Re, 1.1 * Re, Me, 1.0) == pytest.approx(0.0, abs=1e-30)
    assert rr_chain(5 * Me, 0.0, 1.5 * Re, 1e4, {'H': 1.0})['mdot_rr'] == pytest.approx(
        0.0, abs=1e-30
    )


@pytest.mark.reference_pinned
def test_murray_clay_fiducial_hot_jupiter_anchors():
    """The chain reproduces the Murray-Clay et al. (2009) fiducial planet.

    Their planet (0.7 Jupiter masses, 1.4 Jupiter radii, ionized hydrogen
    wind at 1e4 K) has a base Jeans parameter of 5.49 (5 percent tolerance:
    their radius convention rounds R_Jup), a sonic point at
    ``lambda_b / 2`` planetary radii inside their stated 2 to 4, and
    sonic-point Knudsen numbers, evaluated with their proton-proton Coulomb
    cross section ``1e-13 (T / 1e4 K)^-2 cm^2``, near the printed 1e-4 at
    450 erg cm^-2 s^-1 and 1e-5 at 5e5 erg cm^-2 s^-1 (factor-3 tolerance:
    their scale-height convention differs at order unity).
    """
    m_planet, r_p = 0.7 * Mjup, 1.4 * Rjup
    rr = rr_chain(m_planet, 0.45, r_p, 1.0e4, {'H': 1.0})
    assert rr['lambda_b'] == pytest.approx(5.49, rel=0.05, abs=0.0)
    assert 2.0 < rr['R_s'] / r_p < 4.0
    assert rr['R_s'] / r_p == pytest.approx(rr['lambda_b'] / 2.0, rel=1e-9, abs=0.0)
    sigma_pp = 1e-13 * 1e-4  # cm^2 -> m^2 at 1e4 K
    for f_si, kn_ref in ((0.45, 1e-4), (500.0, 1e-5)):
        rr = rr_chain(m_planet, f_si, r_p, 1.0e4, {'H': 1.0})
        n_sc = rr['rho_s'] / (rr['mu_plus_wind'] * m_p)
        kn = mean_free_path(sigma_pp, n_sc) / sonic_scale_height(rr['R_s'], 1.0)
        assert kn_ref / 3.0 < kn < kn_ref * 3.0, f_si


def test_hill_radius_periapsis_geometry():
    """The periapsis Hill radius scales with a (1 - e) and the mass ratio.

    Eccentricity shrinks the periapsis linearly; the mass dependence is the
    cube root. The circular Earth-Sun value lands near 0.01 au (the
    well-known Hill-sphere scale), the sanity anchor.
    """
    r0 = hill_radius_periapsis(Me, Ms, 1.496e11, 0.0)
    r3 = hill_radius_periapsis(Me, Ms, 1.496e11, 0.3)
    assert r3 == pytest.approx(0.7 * r0, rel=1e-12, abs=0.0)
    r8m = hill_radius_periapsis(8 * Me, Ms, 1.496e11, 0.0)
    assert r8m == pytest.approx(2.0 * r0, rel=1e-12, abs=0.0)
    # Earth's Hill radius is about 1.5e9 m (0.01 au).
    assert 1.3e9 < r0 < 1.6e9


@pytest.mark.physics_invariant
def test_front_constants_come_from_one_front():
    """The photon energy and its cross section belong to the same front.

    The chain takes its ionizing front from the composition, and both
    constants of that front must follow it. The neutral base density
    scales as the inverse of the section, so the hydrogen-to-nitrogen density
    ratio must equal the section ratio of 5.3; a section left at hydrogen's
    would make it unity. The rate is built on the ion density and is
    untouched either way.
    """
    hydrogen = rr_chain(5 * Me, 100.0, 1.5 * Re, 1.0e4, {'H': 1.0})
    nitrogen = rr_chain(5 * Me, 100.0, 1.5 * Re, 1.0e4, {'N': 1.0})
    assert hydrogen['hnu0_eV'] == pytest.approx(20.0, rel=1e-12, abs=0.0)
    assert nitrogen['hnu0_eV'] == pytest.approx(33.6, rel=1e-12, abs=0.0)
    # Both densities scale as 1/(sigma c_s^2), so dividing out the sound
    # speed leaves the ratio of the two tabulated sections.
    section_ratio = SIGMA_NU_N / SIGMA_NU0_H
    measured = (hydrogen['n_0_base'] * hydrogen['c_s'] ** 2) / (
        nitrogen['n_0_base'] * nitrogen['c_s'] ** 2
    )
    assert measured == pytest.approx(section_ratio, rel=1e-9, abs=0.0)
    assert section_ratio == pytest.approx(5.3006, rel=1e-3, abs=0.0)
    # Discrimination: leaving the section at hydrogen's would make the ratio
    # unity, which the assertion above excludes.
    assert measured > 5.0
    # The base ionization fraction is a fraction, and the heavy wind's stays
    # high, which a hydrogen section on this front would understate.
    for chain in (hydrogen, nitrogen):
        assert 0.0 <= chain['f_plus_base'] <= 1.0
    assert nitrogen['f_plus_base'] > 0.8
    # Steam lies between the fronts, on the constants the thermostat uses. The
    # neutral base density G M / (sigma c_s^2 R^2) pins the section, in m^2.
    steam = {'H': 2.0 / 3.0, 'O': 1.0 / 3.0}
    for elements, sigma_m2 in (({'N': 1.0}, 1.0e-21), (steam, 4.591e-22)):
        chain = rr_chain(5 * Me, 100.0, 1.5 * Re, 1.0e4, elements)
        assert chain['hnu0_eV'] * EV_ERG == pytest.approx(
            front_constants(elements)[0], rel=1e-12, abs=0.0
        )
        n_0 = G * 5 * Me / (sigma_m2 * (chain['c_s'] * 1.5 * Re) ** 2)
        assert chain['n_0_base'] == pytest.approx(n_0, rel=1e-4, abs=0.0)
    assert 20.0 * 1.2 < chain['hnu0_eV'] < 33.6 / 1.1


@pytest.mark.reference_pinned
@pytest.mark.physics_invariant
def test_photon_limited_rate_and_its_crossover_with_el():
    """Owen & Alvarez (2016) Eq. (10), and where it meets the energy limit.

    For pure hydrogen at 20 eV per photon the rate is one hydrogen mass per
    intercepted photon, ``pi R^2 m_H F / e_ion``, pinned against that closed
    form. On the energy-limited rate's own disk the ratio EL/PL is
    ``eps e_ion R_p / (G M_p K m_ion)``, free of the absorbing radius, so
    the two cross at one efficiency; the test evaluates both kernels either
    side of it on asymmetric inputs (a 3 Earth-mass, 1.4 Earth-radius
    planet, K = 0.8, a disk at 1.3 R_p) so a swapped radius or a missing
    tidal factor moves the crossover. The rate is linear in the flux and
    independent of planet mass, and invalid inputs raise.
    """
    F, e_ion, m_ion = 3.7, 20.0 * ev2joule, 1.00794 * 1.66053906660e-27
    M_p, R_p, K = 3 * Me, 1.4 * Re, 0.8
    R_abs = 1.3 * R_p
    pl = pl_rate(F, R_abs, e_ion, m_ion)
    assert pl == pytest.approx(math.pi * R_abs**2 * F / e_ion * m_ion, rel=1e-15, abs=0.0)
    assert pl_rate(2 * F, R_abs, e_ion, m_ion) == pytest.approx(2 * pl, rel=1e-15, abs=0.0)
    eps_pl = G * M_p * K * m_ion / (e_ion * R_p)
    for factor, el_smaller in ((0.9, True), (1.1, False)):
        el = el_rate(factor * eps_pl, F, R_p, R_abs, M_p, K)
        assert (el < pl) is el_smaller
    assert el_rate(eps_pl, F, R_p, R_abs, M_p, K) == pytest.approx(pl, rel=1e-12, abs=0.0)
    with pytest.raises(ValueError):
        pl_rate(F, R_abs, 0.0, m_ion)
    with pytest.raises(ValueError):
        pl_rate(-1.0, R_abs, e_ion, m_ion)
    with pytest.raises(ValueError):
        selection_mechanism({'subcritical': False}, 'XX')
