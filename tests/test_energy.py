"""Tests for ``src/zephyrus/energy.py`` and its use in the dispatcher.

Invariants checked here:

- Energy: the gas that boil-off or the L1 nozzle removes needs no more power
  than the starlight on the reached disc and the interior give.
- The reference value is built in this file from the first law alone, with the
  reach of the gas from the roots of its cubic, so it shares no line with the
  source.

See ``docs/How-to/run_tests.md`` for the tier and marker conventions.
"""

import math

import numpy as np
import pytest

from zephyrus.constants import G, amu, kb
from zephyrus.dispatcher import EscapeInputs, dispatch
from zephyrus.planets_parameters import Me, Ms, Re
from zephyrus.profiles import Profile

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

AU = 1.496e11  # m
MU_H2 = 2.016 * amu  # kg
CP_H2 = 3.5 * kb / MU_H2  # J/kg/K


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


def _state(M_p=0.8 * Me, R_p=Re, T_eq=700.0, T_surf=3000.0, **kw):
    """A hot hydrogen planet; the defaults boil off, a heavy one close in overflows."""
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
        profile=_column(M_p, R_p, T_surf, T_eq),
    )
    return EscapeInputs(**(defaults | kw))


def _first_law(inp, T_out, m):
    """Limit on the rate [kg/s] and need [J/kg] from the first law, built from scratch.

    One kg rests at the surface and leaves the Hill radius at the sound speed.
    Its heat pays the lift to the radius y R_p, the root of the cubic
    ``h y^3 / 2 + (H R_p / G M - 1 - h / 2) y + 1`` with ``h = (R_p / r_H)^3``.
    """
    r_hill = inp.a * (1.0 - inp.e) * (inp.M_p / (3.0 * inp.M_star)) ** (1.0 / 3.0)
    well, x = G * inp.M_p / inp.R_p, inp.R_p / r_hill
    heat = 3.5 * kb / m * (inp.profile.T[0] - T_out)
    need = well * (1.0 - 1.5 * x + 0.5 * x**3) + 0.5 * kb * T_out / m - heat
    roots = np.roots([0.5 * x**3, 0.0, heat / well - 1.0 - 0.5 * x**3, 1.0])
    reach = min(z.real for z in roots if abs(z.imag) < 1e-9 and z.real > 1.0)
    disc = min(reach * inp.R_p, r_hill)
    power = math.pi * disc**2 * inp.F_bol + 4.0 * math.pi * inp.R_p**2 * inp.F_int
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
    inp = _state(3.0 * Me, 1.4 * Re, a=0.008 * AU)
    res = dispatch(inp)
    assert res.rate_branch == 'roche_overflow'
    noz = res.diagnostics['nozzle']
    limit, need = _first_law(inp, noz['T_K'], MU_H2)
    assert need > 0.0
    assert noz['rate_applicable_kg_s'] > 10.0 * limit
    assert res.mdot == pytest.approx(limit, rel=1e-6, abs=0.0)
