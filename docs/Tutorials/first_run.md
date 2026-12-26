# First run

This tutorial walks through your first ZEPHYRUS computation: the energy-limited atmospheric mass-loss history of an Earth-mass planet around a Sun-like star. By the end you will have produced a figure showing how the escape rate evolves over the lifetime of the system.

If you haven't installed ZEPHYRUS yet, follow the [installation guide](../How-to/installation.md) first and make sure you've run `mors download all` to download the stellar evolution tracks.

!!! info "What you'll do"
    - Load a stellar evolution track with MORS
    - Derive the XUV flux incident on a planet from the stellar luminosity
    - Call `EL_escape` for an evolutionary track
    - Plot the result with secondary units

---

## The full script

The complete example is the script `examples/demo_earth/demo_earth.py` in the repository. The PyPI package does not contain it, so clone the repository if you installed ZEPHYRUS with `pip install fwl-zephyrus`:

```sh
git clone https://github.com/FormingWorlds/ZEPHYRUS.git
cd ZEPHYRUS
```

Run the script from the repository root, so that it writes to the same `output/` folder as the [dispatcher tutorial](dispatch.md). The script creates the folder if it does not exist.

```sh
python examples/demo_earth/demo_earth.py
```

After a few seconds you should see `output/demo_earth_escape_vs_time_MORS.pdf`.

The rest of this page steps through what the script does.

---

## Step 1: Imports and system parameters

```python
import os

import numpy as np
import matplotlib.pyplot as plt
import mors

from zephyrus.constants import *
from zephyrus.planets_parameters import *
from zephyrus.escape import EL_escape
```

The two `import *` statements pull in the unit conversions (`au2m`, `au2cm`, `ergcm2stoWm2`, `s2yr`) and the Earth/Sun reference values (`Me`, `Re`, `a_earth`, `e_earth`) used throughout the script.

We then define the system:

```python
M_star                   = 1.0              # Star mass                              [M_sun]
Omega_sun                = 1.0              # Rotation rate at 1 Myr                 [solar rotation rate]
semi_major_axis_cm       = a_earth*au2cm    # Planetary semi-major axis              [cm]

tidal_contribution       = False            # Include the tidal correction           [True or False]
semi_major_axis          = a_earth*au2m     # Planetary semi-major axis              [m]
eccentricity             = e_earth          # Planetary eccentricity                 [dimensionless]
M_planet                 = Me               # Planetary mass                         [kg]
epsilon                  = 0.15             # Escape efficiency factor               [dimensionless]  
R_earth                  = Re               # Planetary radius                       [m]
Rxuv                     = Re               # XUV planetary radius                   [m]
```

A few choices worth noting:

- `epsilon = 0.15` is the conservative value adopted by Kasting & Pollack (1983)[^cite-kasting1983] and used in many subsequent rocky-planet studies. The full plausible range is roughly 0.1 to 0.6.
- `Rxuv = Re` sets the XUV-absorbing radius $R_\mathrm{XUV}$ equal to the planetary radius $R_\mathrm{p}$ (`R_earth` in the script). This gives a lower bound on the mass-loss rate, because the rate increases as $R_\mathrm{p} R_\mathrm{XUV}^2$. The option `scaling=3` of `EL_escape` uses $R_\mathrm{XUV}^3$ instead.
- `tidal_contribution = False` ignores the Roche-lobe enhancement of escape. At 1 au this is a negligible correction, but for close-in planets it should be enabled.

---

## Step 2: Compute the XUV flux at the planet

```python
star            = mors.Star(Mstar=M_star, Omega=Omega_sun)      # Load the stellar evolution tracks from MORS
Age_star        = star.Tracks['Age']                            # Stellar age                                      [Myr]
Lxuv_star       = star.Tracks['Lx']+star.Tracks['Leuv']         # XUV luminosity                                   [erg s-1]
Fxuv_star       = Lxuv_star/(4*np.pi*(semi_major_axis_cm)**2)   # XUV flux                                         [erg s-1 cm-2]
Fxuv_star_SI    = Fxuv_star*ergcm2stoWm2                        # XUV flux                                         [W m-2]
```

`mors.Star` computes the rotation and high-energy emission of a $1\,M_\odot$ star over its lifetime. `Omega=1.0` means that the star rotates at 1 Myr as fast as the Sun does today. The script adds the X-ray luminosity (`Lx`) and the extreme-ultraviolet luminosity (`Leuv`) to get the total XUV luminosity. It divides this by $4\pi a^2$, with $a$ the semi-major axis, to get the flux at the orbit of the planet. The factor `ergcm2stoWm2` from `zephyrus.constants` converts the flux to W m$^{-2}$.

`Age_star`, `Lxuv_star`, and `Fxuv_star_SI` are all arrays of the same length, one entry per timestep of the MORS track.

---

## Step 3: Compute the escape rate

```python
escape = EL_escape(
    tidal_contribution, semi_major_axis, eccentricity,
    M_planet, M_star, epsilon,
    R_earth, Rxuv, Fxuv_star_SI,
)
```
!!! warning "SI units"
    `EL_escape` expects all inputs in **SI** units. The XUV flux must be in W m$^{-2}$, so the script applies `ergcm2stoWm2` to the cgs flux. The stellar mass must be in kg, but `EL_escape` uses it only for the tidal correction. The call above passes `M_star` in solar masses, which works only because `tidal_contribution` is `False`. The [second run](#a-second-run-a-close-in-planet-with-tidal-correction) shows the call with tides.

Because `Fxuv_star_SI` is a NumPy array, `escape` comes out as an array of the same length: the mass-loss rate in kg s$^{-1}$ at each age. All other arguments are scalars, so the planet itself is static. Only the stellar flux varies.

---

## Step 4: Plot

```python
fig, ax1 = plt.subplots(figsize=(10, 8))

ax1.loglog(Age_star, escape, '-', color='orange', label='MORS stellar evolution tracks')
ax1.set_xlabel('Time [Myr]', fontsize=15)
ax1.set_ylabel(r'Mass loss rate [kg $s^{-1}$]', fontsize=15)
ax1.set_title('Zephyrus : EL escape for Sun-Earth system', fontsize=15)
ax1.grid(alpha=0.4)
ax1.legend()
ax1.set_yscale('log')

ax2 = ax1.twinx()
ylims = ax1.get_ylim()
ax2.set_ylim((ylims[0]/ s2yr) / Me,(ylims[1] / s2yr) / Me)
ax2.set_yscale('log')
ax2.set_ylabel(r'Mass loss rate [$M_{\oplus}$ $yr^{-1}$]', fontsize=15)

os.makedirs('output', exist_ok=True)
plt.savefig('output/demo_earth_escape_vs_time_MORS.pdf', dpi=180)
```

The right-hand axis converts the SI mass-loss rate (kg s$^{-1}$) into Earth masses per year ($M_\oplus$ yr$^{-1}$) so you can read off how much of the planet is lost per unit time in more intuitive units. The conversion uses `s2yr` and `Me`, both from the ZEPHYRUS imports.

You should see a curve that peaks near $7 \times 10^5$ kg s$^{-1}$ at 1 Myr, drops by roughly a factor of 40 over the first 30 Myr, stays near $2 \times 10^4$ kg s$^{-1}$ from 30 to 200 Myr, and then declines slowly to about $5 \times 10^3$ kg s$^{-1}$ by the end of the track at 11 Gyr. On the right axis these rates are about $4 \times 10^{-12}$, $10^{-13}$, and $2.4 \times 10^{-14}\,M_\oplus$ yr$^{-1}$.

---

## A second run: a close-in planet with tidal correction

The same script can model a planet close to its star. Copy `demo_earth.py` to a new file and make 2 changes. First, set the new orbit and switch the tidal correction on:

```python
semi_major_axis_cm = 0.05 * au2cm   # was: a_earth * au2cm
semi_major_axis    = 0.05 * au2m    # was: a_earth * au2m
tidal_contribution = True           # was: False
```

This places the Earth-mass planet at 0.05 au, where the tides of the star change the escape rate noticeably.

Second, pass the stellar mass in kg to `EL_escape`:

```python
M_star_kg           = 1.0  * Ms     # Star mass in kg              

# Adjust the escape call
escape = EL_escape(
    tidal_contribution, semi_major_axis, eccentricity,
    M_planet, M_star_kg, epsilon,
    R_earth, Rxuv, Fxuv_star_SI,
)
```

!!! warning "Stellar mass units"
    When tides are enabled, the stellar mass needs to be in kg, just like `M_planet`. MORS, however, expects the stellar mass in solar units, which is why an extra variable called `M_star_kg` is required.

The new curve is about 460 times higher than the 1 au case at every age. The smaller orbit gives a factor of $(1/0.05)^2 = 400$. The tides give another factor of 1.15: they lower the energy that the gas needs to escape, and `EL_escape` divides the rate by the tidal factor $K_\mathrm{tide} = 0.87$ (see [energy-limited escape](../Explanations/energy_limited.md#tidal-correction)).

Things to try from here:

- **Classify the regime**: everything above applies one prescription unconditionally. The [dispatcher tutorial](dispatch.md) runs the full framework instead, which decides which escape physics a state is in before it picks a rate.
- **Sweep $\epsilon$**: loop `epsilon` over `[0.1, 0.3, 0.5, 1.0]` and plot all four curves on the same axes. 
- **Sweep semi-major axis**: keep $\epsilon = 0.15$ fixed and try `[0.05, 0.1, 0.5, 1.0]` au. The integral of each curve over time gives the total mass lost in kg. The rate is per second and `Age_star` is in Myr, so convert the ages to seconds: `np.trapezoid(escape, Age_star * 1e6 / s2yr)`. Compare the result with the mass of the atmosphere of the Earth, $5.15 \times 10^{18}$ kg (`Me_atm`). At 1 au without tides it is about 420 such atmospheres.
- **Vary $R_\mathrm{XUV}$**: try `Rxuv = 1.5 * Re` to see how an extended XUV-absorbing region amplifies the mass-loss rate. 

[^cite-kasting1983]: J. F. Kasting, J. B. Pollack, *[Loss of water from Venus. I. Hydrodynamic escape of hydrogen](https://doi.org/10.1016/0019-1035(83)90212-9)*, Icarus, 53, 479-508, 1983. [SciX](https://scixplorer.org/abs/1983Icar...53..479K/abstract).