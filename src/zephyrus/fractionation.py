"""
!!! info "`fractionation.py`"
    Simultaneous N-species fractionation closure for a hydrodynamic wind.<br>
    Author: Mara Attia
"""

from __future__ import annotations

import math

import numpy as np

from zephyrus.composition import ELEMENT_AMU
from zephyrus.constants import G, kb_cgs
from zephyrus.diffusion import ROCK_FORMERS, bmatrix, build_rows, masses_g, substitutable

# The closure generalizes the two-species fractionation of Hunten, Pepin &
# Walker (1987, Icarus 69, 532) to N species escaping through mutual binary
# diffusion, the constant-composition closure of the subsonic multispecies
# wind of Zahnle et al. (1990, Icarus 84, 502), with active-set dropout:
# retained species exert drag without escaping. Per active species j, with
# w_j = Phi_j / X_j:
#
#   sum_{i active} X_i (w_i - w_j) / b_ij
#       - w_j sum_{k retained} X_k / b_jk = m_j g0 / kT - 1/Hbar,
#
# with the mass constraint sum_{j active} m_j X_j w_j = phi, whose Lagrange
# multiplier is 1/Hbar, Hbar the density scale height every escaping gas
# shares. The Karush-Kuhn-Tucker conditions select the active set: active
# species have w > 0, and retained species satisfy the retention inequality
# (the drift imposed on them does not exceed their gravitational settling).
#
# Reductions the companion tests verify: Hunten et al. (1987) two-species,
# in the form of Cherubim et al. (2024, ApJ 967, 139, Eqs. 7-9); Gu & Chen
# (2023, Eqs. 4, 8, 9, 12); Odert et al. (2018, Icarus 307, 327, Eq. 5) and
# Zahnle et al. (1990, Eqs. 35, 36, 42); Zahnle & Kasting (2023, GeCoA 361,
# 228, Eqs. 19-20); Chassefière (1996, Icarus 124, 537, Eqs. 1, 6, 7); the
# universal-b closed form; and the Hunten et al. (1987) Earth, Mars, and
# Venus anchors.
#
# Species below TRACE_FRACTION are test particles: they do not enter the
# active-set solve, and each takes the X -> 0 limit of its own momentum
# equation, w_k = max(r_k, 0) / sum_{i != k} X_i / b_ik, with r_k the
# retention residual. In a fully entrained flow that residual is
# cancellation noise far above any absolute tolerance, and a trace species
# solved with the majors flipped in and out of the active set forever. The
# limit drops the trace's own share of the mass constraint, so where the
# traces carry more than TRACE_SHARE of the flux (a weak wind that a light
# trace can supply alone) each trace carrying over 1e-3 TRACE_SHARE joins
# the solve and the rest stay test particles.
#
# Solver units are cgs: phi in g cm^-2 s^-1, m in g, g0 in cm s^-2, b in
# cm^-1 s^-1, fluxes in cm^-2 s^-1. The per-species interface converts at
# the SI boundary.


TRACE_FRACTION = 1.0e-10  # mole fraction below which a species is a test particle
TRACE_SHARE = 1.0e-9  # test particles' mass share above which they join the solve


def _validate_inputs(phi, X, m, T, g0, b):
    X, m, b = np.asarray(X, float), np.asarray(m, float), np.asarray(b, float)
    n = len(X)
    if not all(np.isfinite(v) for v in (phi, T, g0)) or not (
        np.all(np.isfinite(X)) and np.all(np.isfinite(m))
    ):
        raise ValueError('phi, X, m, T, g0 must be finite')
    if phi < 0:
        raise ValueError('phi must be >= 0')
    if np.any(X < 0) or abs(X.sum() - 1.0) > 1e-6:
        raise ValueError('X must be non-negative and sum to 1')
    if np.any(m <= 0) or T <= 0 or g0 <= 0:
        raise ValueError('m, T, g0 must be positive')
    off = ~np.eye(n, dtype=bool)
    if not np.all(np.isfinite(b[off])) or np.any(b[off] <= 0):
        raise ValueError('off-diagonal b entries must be finite and positive')
    if not np.array_equal(b[off], b.T[off]):
        raise ValueError('b must be symmetric')
    return X, m, b


def solve_fixed_active(phi, X, m, T, g0, b, active):
    """Solve the linear closure on a fixed active set.

    Unknowns: ``w_j`` for j in ``active`` and the inverse ``1/Hbar`` of the
    shared density scale height. Returns ``(w_full, inv_h_bar)`` with
    ``w = 0`` for retained species. The single-active case is solved
    analytically, the general case with two-sided diagonal equilibration,
    which controls the roughly 25 decades the matrix entries can span.
    """
    kT = kb_cgs * T
    act = sorted(active)
    ret = [k for k in range(len(X)) if k not in active]
    na = len(act)
    if na == 1:
        j = act[0]
        w = np.zeros(len(X))
        w[j] = phi / (m[j] * X[j])
        inv_h_bar = m[j] * g0 / kT + w[j] * sum(X[k] / b[j, k] for k in ret)
        return w, inv_h_bar
    mat = np.zeros((na + 1, na + 1))
    rhs = np.zeros(na + 1)
    for row, j in enumerate(act):
        diag = 0.0
        for col, i in enumerate(act):
            if i == j:
                continue
            mat[row, col] += X[i] / b[i, j]
            diag += X[i] / b[i, j]
        for k in ret:
            diag += X[k] / b[j, k]
        mat[row, row] -= diag
        mat[row, na] = 1.0  # the +1/Hbar column
        rhs[row] = m[j] * g0 / kT
    for col, j in enumerate(act):
        mat[na, col] = m[j] * X[j]
    rhs[na] = phi
    # Two-sided equilibration: D_r M D_c y = D_r rhs, solution = D_c y.
    dr = 1.0 / np.max(np.abs(mat), axis=1)
    ms = mat * dr[:, None]
    dc = 1.0 / np.max(np.abs(ms), axis=0)
    ms = ms * dc[None, :]
    sol = dc * np.linalg.solve(ms, rhs * dr)
    w = np.zeros(len(X))
    for col, j in enumerate(act):
        w[j] = sol[col]
    return w, sol[na]


def solve_closure(phi, X, m, T, g0, b, return_diag=False):
    """Active-set solution of the N-species fractionation closure.

    Parameters
    ----------
    phi : float
        Total mass flux at the base [g cm^-2 s^-1], non-negative.
    X : array
        Mole fractions, non-negative, summing to 1.
    m : array
        Particle masses [g].
    T : float
        Temperature [K].
    g0 : float
        Gravity at the base [cm s^-2].
    b : array
        Symmetric matrix of binary diffusion parameters [cm^-1 s^-1],
        diagonal ignored (conventionally np.inf).
    return_diag : bool
        When True, also return the multiplier ``1/Hbar`` and the active set.

    Returns
    -------
    Phi : array
        Number fluxes [cm^-2 s^-1], guaranteed non-negative and satisfying
        ``sum m_i Phi_i = phi``. For ``phi = 0`` the fluxes are zero, the
        active set empty, and ``1/Hbar`` the continuous limit
        ``min_j m_j g0 / kT``.
    """
    flux, inv_h_bar, escaping, _failed = _solve(phi, X, m, T, g0, b)
    if return_diag:
        return flux, inv_h_bar, escaping
    return flux


def _solve(phi, X, m, T, g0, b):
    """``solve_closure`` with whether the re-solve with the traces failed."""
    X, m, b = _validate_inputs(phi, X, m, T, g0, b)
    kT = kb_cgs * T
    n = len(X)
    if phi == 0.0:
        return np.zeros(n), np.min(m) * g0 / kT, frozenset(), False
    majors = [k for k in range(n) if X[k] >= TRACE_FRACTION]
    flux, inv_h_bar, escaping = _active_set_solve(phi, X, m, T, g0, b, majors)
    failed = False
    shares = {k: float(m[k] * flux[k]) / phi for k in range(n) if k not in majors}
    if sum(shares.values()) > TRACE_SHARE:
        # The traces carry real mass, so the ones that do join the solve. An
        # ultra-trace stays a test particle, its residual being pure noise.
        joined = sorted(
            set(majors) | {k for k, sh in shares.items() if sh > 1e-3 * TRACE_SHARE}
        )
        try:
            flux, inv_h_bar, escaping = _active_set_solve(phi, X, m, T, g0, b, joined)
        except RuntimeError:
            failed = True  # keep the test-particle split rather than fail the call
    return flux, inv_h_bar, escaping, failed


def _active_set_solve(phi, X, m, T, g0, b, majors):
    """Active-set loop over ``majors``, with every other species a test particle."""
    kT = kb_cgs * T
    n = len(X)
    active = set(majors)
    wscale = phi / np.min(m)  # crude magnitude scale for the tolerances
    seen: set = set()
    for _ in range(4 * n + 8):
        w, inv_h_bar = solve_fixed_active(phi, X, m, T, g0, b, active)
        seen.add(frozenset(active))
        neg = {j for j in active if w[j] < -1e-12 * wscale}
        if neg:
            active -= neg
            if not active:
                raise RuntimeError('empty active set')
            continue
        # Retention check for the inactive major species.
        viol, worst = None, 0.0
        for k in majors:
            if k in active:
                continue
            r_k = _retention_residual(k, X, m, g0, kT, b, w, active, inv_h_bar)
            if r_k > 1e-12 * abs(m[k] * g0 / kT) and r_k > worst:
                viol, worst = k, r_k
        # A set already solved means the violation is roundoff that the
        # solve itself undoes, so the species stays retained.
        if viol is None or frozenset(active | {viol}) in seen:
            # Clamp within-tolerance negative drifts (magnitudes below the
            # solver's own tolerance) so the returned fluxes honor w >= 0.
            np.maximum(w, 0.0, out=w)
            w[[k for k in range(n) if k not in active]] = 0.0
            escaping = set(active)
            for k in range(n):
                if k not in majors:
                    r_k = _retention_residual(k, X, m, g0, kT, b, w, active, inv_h_bar)
                    drag = sum(X[i] / b[i, k] for i in range(n) if i != k)
                    w[k] = max(r_k, 0.0) / drag
                    if w[k] > 0.0:
                        escaping.add(k)
            flux = X * w
            # Below TRACE_SHARE of test-particle flux the rescale moves the
            # majors by less. Above it the caller re-solves, or flags a failure.
            flux *= phi / float(np.sum(m * flux))
            return flux, inv_h_bar, frozenset(escaping)
        active.add(viol)
    raise RuntimeError('active-set iteration did not converge')


def _retention_residual(k, X, m, g0, kT, b, w, active, inv_h_bar) -> float:
    """Drift the escaping species impose on species k, minus its settling."""
    return sum(X[i] * w[i] / b[i, k] for i in active) - (m[k] * g0 / kT - inv_h_bar)


def first_threshold(X, m, T, g0, b):
    """Mass flux at which the first heavy species entrains, in g cm^-2 s^-1.

    Below this flux only the lightest species escapes; the value is the
    smallest crossover over the heavier species of the multi-background
    drag balance.
    """
    kT = kb_cgs * T
    light = int(np.argmin(m))
    best = np.inf
    for k in range(len(X)):
        if k == light:
            continue
        denom = X[light] / b[light, k] + sum(
            X[kk] / b[light, kk] for kk in range(len(X)) if kk != light
        )
        w_star = (m[k] - m[light]) * g0 / kT / denom
        best = min(best, m[light] * X[light] * w_star)
    return best


def closure_per_species(
    mdot: float, element_fractions: dict, T_wind: float, M_p: float, r_base: float
) -> tuple[dict, dict, dict]:
    """Per-element escape rates [kg/s] from the closure at the wind base.

    SI boundary around the cgs solver: the bulk rate ``mdot`` [kg/s]
    converts to the base mass flux, the closure partitions it over the
    atomized composition with the binary-diffusion library coefficients,
    and the number fluxes convert back to per-element mass rates that sum
    to the bulk rate. Rock-forming species (Na, Mg, Si, Fe) raise the
    ``rock_former_bij`` flag: their coefficients are scaled from an
    estimated diameter (class ``scaled*``), with no measured value for any
    pair, and Na and Mg ionize where rock vapor exists while these are
    neutral-gas coefficients. Elements with no kinetic diameter
    (Al, P, Cl, K, Ca, Ti, V) take the coefficients of their nearest-mass
    covered substitute and raise the ``substituted_bij`` flag; their own
    masses still enter the closure.

    Returns ``(per_element, diagnostics, flags)`` with the diagnostics
    carrying the active set, the retained species, the multiplier, the
    relative mass-conservation residual, and the per-pair coefficient
    provenance.
    """
    flags: dict = {}
    species = sorted(element_fractions, key=lambda el: ELEMENT_AMU[el])
    X = np.array([element_fractions[el] for el in species], float)
    X = X / X.sum()
    m_g = masses_g(species)
    rows = build_rows(species)
    b = bmatrix(species, T_wind, rows=rows)
    prov = {f'{r.i}-{r.j}': (r.provenance, r.uncertainty) for r in rows}
    if any(el in ROCK_FORMERS for el in species):
        flags['rock_former_bij'] = [el for el in species if el in ROCK_FORMERS]
    covered = substitutable()
    substituted = [el for el in species if el not in covered and len(species) > 1]
    if substituted:
        flags['substituted_bij'] = substituted

    g0_cgs = (G * M_p / r_base**2) * 1e2  # m/s^2 -> cm/s^2
    phi_cgs = (mdot / (4.0 * math.pi * r_base**2)) * 0.1  # kg/m^2/s -> g/cm^2/s

    flux, inv_h_bar, active, failed = _solve(phi_cgs, X, m_g, T_wind, g0_cgs, b)
    if failed:
        flags['closure_trace_resolve_failed'] = True
    area_cm2 = 4.0 * math.pi * (r_base * 1e2) ** 2
    per_element = {
        el: float(flux[k]) * area_cm2 * float(m_g[k]) * 1e-3 for k, el in enumerate(species)
    }

    total = sum(per_element.values())
    conservation = abs(total - mdot) / mdot if mdot > 0 else 0.0
    diag = dict(
        active_set=sorted(species[k] for k in active),
        retained=[el for el in species if el not in {species[k] for k in active}],
        inv_H_bar_cgs=float(inv_h_bar),
        mass_conservation_rel=float(conservation),
        b_provenance=prov,
    )
    return per_element, diag, flags


def unfractionated_split(
    mdot: float, reservoirs: dict | None, element_fractions: dict
) -> tuple[dict, dict]:
    """Split a bulk rate over elements without fractionation.

    The protocol of the energy-limited path: reservoir mass fractions when
    reservoir masses are supplied; otherwise the mass fractions of the
    atomized wind-base composition, with the ``split_from_base_composition``
    flag recording the substitution. A reservoir that has run dry carries no
    proportions to split by, so it falls back to the same composition, which
    is the state the end of an evolutionary track reaches. Negative reservoir
    masses are malformed input. The split conserves the bulk rate exactly.
    """
    flags: dict = {}
    if reservoirs and any(m < 0.0 for m in reservoirs.values()):
        raise ValueError('reservoir masses must be non-negative')
    if reservoirs and sum(reservoirs.values()) > 0.0:
        tot = sum(reservoirs.values())
        fracs = {el: mass / tot for el, mass in reservoirs.items()}
    else:
        flags['split_from_base_composition'] = True
        mass = {el: x * ELEMENT_AMU[el] for el, x in element_fractions.items()}
        tot = sum(mass.values())
        fracs = {el: mm / tot for el, mm in mass.items()}
    return {el: mdot * f for el, f in fracs.items()}, flags
