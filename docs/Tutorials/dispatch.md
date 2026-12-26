# Dispatching an escape regime

The [first run](first_run.md) applied one prescription, energy-limited escape, to every state. This tutorial uses the regime dispatcher instead. You give `zephyrus.dispatch` one planetary state. It decides which escape physics applies to that state and returns the rate that physics gives, split over elements, together with flags and diagnostics that say how close the state sat to each regime boundary.

The [escape regimes](../Explanations/regimes.md) page explains the physics behind every step. This page shows how to drive it.

!!! info "What you'll do"
    1. Build a planetary state: scalars plus an atmosphere profile
    2. Dispatch it and read the result
    3. Sweep the XUV flux across two regime boundaries
    4. Meet the boil-off and Roche-overflow labels
    5. Read the diagnostics
    6. Change the settings that move a boundary
    7. Follow one atmosphere along a stellar XUV history

---

## Before you start

The tutorial is one script, `examples/demo_dispatcher/demo_dispatcher.py`, and every code block on this page is a section of it, included verbatim. The script is not part of the installed package, so you need a clone of the repository:

```sh
git clone https://github.com/FormingWorlds/ZEPHYRUS.git
cd ZEPHYRUS
pip install -e .
```

Step 7 also needs the MORS stellar tracks: set `FWL_DATA` and run `mors download all` (see the [installation guide](../How-to/installation.md)).

There are two ways to follow along:

- Run the whole script from the repository root with `python examples/demo_dispatcher/demo_dispatcher.py`. It prints each step's output under a header such as `=== Step 3: ... ===` and writes both figures to `output/`. It takes about ten seconds.
- Or open a Python session (`python` or `ipython`) at the repository root and paste the blocks in page order. Each block uses names defined by the blocks above it, so do not skip one.

Every output shown below is what the script prints. Your last digit may differ between platforms.

The first block imports what the tutorial needs:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:setup"
```

`plot.apply_theme()` applies the PROTEUS figure style when the optional `proteus-mpl` package is installed, and does nothing otherwise.

---

## Step 1: build a planetary state

The energy-limited function takes scalars only. The dispatcher also needs the structure of the atmosphere, because the quantities that decide the regime are found at different heights in it:

- The wind base, the pressure level where stellar XUV photons are absorbed and a wind would be launched.
- The sonic point, where such a wind reaches the speed of sound.
- The exobase, above which particles rarely collide and escape one at a time.

A state is therefore a set of scalars plus a `Profile`. The profile holds pressure, radius, temperature, the volume mixing ratio of each species (`vmr`), and the mean molecular mass (`mmw`, in kg per particle) at each level. The levels go from the base to the top, so pressure must decrease and radius must increase. `build_state` assembles a state, and every later step calls it:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step1"
```

```text
=== Step 1: build a planetary state ===
T_eq        999.8 K
F_bol       2.266e+05 W m-2
levels      120, from 1e+07 to 1e-05 Pa
radius      1.000 to 1.091 Earth radii
reservoirs  C 1.406e+18 kg, O 3.744e+18 kg
```

In a coupled run the atmosphere module supplies the profile. Here `isothermal_profile` builds an isothermal atmosphere in hydrostatic balance, at the equilibrium temperature, from $100\,\mathrm{bar}$ up to $0.1\,\mathrm{nbar}$. That is crude, but it is enough to reach every branch of the dispatcher. Four choices in `build_state` change results, not only labels:

- The top pressure, $0.1\,\mathrm{nbar}$. The XUV wind base sits near $1\,\mathrm{nbar}$ ($2\,\mathrm{nbar}$ on this carbon dioxide planet, step 5). If the profile stops below the wind base, the code clamps the base: a clamp, in the code's terms, replaces a value outside the range the code can evaluate with the nearest value inside it. Here the base would be placed at the profile top, and the flags `base_clamped` and `base_clamp_decades` would report it and how many decades of pressure it moved.
- The photospheric opacity, $0.01\,\mathrm{m^2\,kg^{-1}}$. The rate at which gas alone can boil off (step 4) scales as its inverse. It does not set the level where that outflow starts: this is the photospheric level, at the pressure `P_photo` ($2000\,\mathrm{Pa}$ by default). The value is a typical grey opacity, not a computed one. A coupled run should pass the mean opacity that the atmosphere model (AGNI, in PROTEUS) finds at the photospheric level.
- The orbit. At $0.0775\,\mathrm{au}$ from a star of one solar luminosity, the equilibrium temperature is $1000\,\mathrm{K}$. Deriving the temperature and the bolometric flux from the orbit keeps the three consistent.
- The interior heat flux, $1\,\mathrm{W\,m^{-2}}$. Together with the starlight it pays for the lift of the gas, so it is a part of the energy limit in step 4. The starlight gives far more on this planet, so the interior changes that limit by less than 0.01%.

The age and the element inventories (`reservoirs`, here one Earth atmosphere of $\mathrm{CO_2}$ by mass) are optional. Supply them anyway: the diagnostics use them to check whether the rate could have been sustained for that long (step 5).

!!! warning "SI everywhere"
    Every input is in SI units: $\mathrm{kg}$, $\mathrm{m}$, $\mathrm{s}$, $\mathrm{K}$, $\mathrm{W\,m^{-2}}$, $\mathrm{m^2\,kg^{-1}}$. MORS returns luminosities in $\mathrm{erg\,s^{-1}}$, so step 7 converts them explicitly.

---

## Step 2: dispatch one state and read the result

Dispatch the carbon dioxide planet of step 1, with $1\,M_\oplus$ and $1\,R_\oplus$, at an XUV flux of $10\,\mathrm{W\,m^{-2}}$:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step2"
```

```text
=== Step 2: dispatch one state and read the result ===
regime       hydrodynamic:RR
mdot         2.0946e+06 kg/s
  C          5.9294e+05 kg/s
  O          1.5017e+06 kg/s
closure      True
flags        {}
diagnostics  20 groups
```

The result has six fields:

- `regime` is one of six labels, listed in the [results reference](../Reference/results.md#the-six-labels). Here it is `hydrodynamic:RR`: a fluid wind whose rate is set by the recombination-limited formula.
- `rate_branch` names the branch that set the rate. It differs from `regime` when the planet is close to its Roche lobe (step 4).
- `mdot` is the bulk mass-loss rate in $\mathrm{kg\,s^{-1}}$, never negative.
- `per_species` splits that rate over elements. The element rates add up to `mdot` to machine precision, which a coupled run relies on when it removes mass from each element's inventory. The `closure` line checks it.
- `flags` records every clamp (defined in step 1), fallback, or warning that fired. Empty means nothing needed reporting.
- `diagnostics` holds the supporting numbers that step 5 reads.

`dispatch` raises `ValueError` only for malformed input, such as a negative mass or a pressure profile that increases with height. Any physically posed state returns a result, however extreme.

---

## Step 3: sweep the XUV flux across two regime boundaries

A star's XUV output falls by orders of magnitude as it ages, so a sweep in flux at a fixed orbit shows what happens to the planet as its star ages. Dispatch the same planet at 30 fluxes, for two compositions, and print every third $\mathrm{CO_2}$ result:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step3_sweep"
```

```text
=== Step 3: sweep the XUV flux across two regime boundaries ===
F_xuv [W m-2]  regime           mdot [kg/s]     Kn_sc  label at Kn_crit 0.1 | 3
         0.01  hydrostatic       4.992e-123  5.69e+18  hydrostatic | hydrostatic
       0.0389  hydrostatic       4.992e-123  7.46e+08  hydrostatic | hydrostatic
        0.151  hydrostatic       4.992e-123       117  hydrostatic | hydrostatic
        0.587  hydrostatic       4.992e-123      3.16  hydrostatic | hydrostatic
         2.28  hydrodynamic:EL    5.356e+05     0.612  hydrostatic | hydrodynamic:EL
         8.87  hydrodynamic:RR    1.907e+06      0.19  hydrostatic | hydrodynamic:RR
         34.5  hydrodynamic:RR    5.202e+06    0.0687  hydrodynamic:RR | hydrodynamic:RR
          134  hydrodynamic:RR    1.273e+07    0.0278  hydrodynamic:RR | hydrodynamic:RR
          520  hydrodynamic:RR    2.805e+07    0.0126  hydrodynamic:RR | hydrodynamic:RR
     2.02e+03  hydrodynamic:RR    5.764e+07    0.0061  hydrodynamic:RR | hydrodynamic:RR
```

The label changes twice. At low flux the planet is `hydrostatic`: there is no wind, and particles escape one at a time from the exobase (Jeans escape). Above about $1.4\,\mathrm{W\,m^{-2}}$ it is a wind. Just above that flux the wind's rate is set by the energy-limited formula, and at higher fluxes by the recombination-limited one (`hydrodynamic:RR`).

The column `Kn_sc` is the Knudsen number at the sonic point: the mean free path of a particle divided by the local scale height. When it is small, particles collide often and the gas behaves as a fluid, so a wind can exist. The dispatcher calls the state a wind when `Kn_sc` is below the threshold `kn_crit`, which defaults to 1. The last column shows the label the state would get at `kn_crit` = 0.1 and 3, the edges of the threshold's physical range.

To find where each label changes, `boundary_flux` repeatedly halves a flux interval that brackets the change, until the interval is 0.001 dex wide:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step3_boundaries"
```

```text
CO2
  regime boundaries       1.41, 5.74 W m-2
  wind onset band         0.606 to 20.5 W m-2, a factor 34
  rate at 0.01 W m-2      4.99e-123 kg/s, above the floor: False
N2-O2
  regime boundaries       0.395 W m-2
  wind onset band         0.192 to 1.97 W m-2, a factor 10
  rate at 0.01 W m-2      1.53e-71 kg/s, above the floor: False
rate floor (1 proton/yr)  5.30e-35 kg/s
```

On the $\mathrm{CO_2}$ planet the wind sets in at $1.41\,\mathrm{W\,m^{-2}}$, and the recombination-limited rate takes over at $5.74\,\mathrm{W\,m^{-2}}$. The $\mathrm{N_2}$ and $\mathrm{O_2}$ planet of the same mass and radius starts its wind about 3.6 times lower, at $0.395\,\mathrm{W\,m^{-2}}$, and never reaches the recombination-limited label in this range. Composition moves the boundaries, not only the rates.

The last block draws both sweeps:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step3_figure"
```

![Regime labels across an XUV flux sweep for two compositions](../assets/dispatcher_regime_sweep.png)

Two features of this figure matter.

**The shaded band.** Kinetic simulations place the transition from fluid to free particles at a Knudsen number near 0.1 when the heating is deposited in a thin layer, and near 1 when it is spread out (Johnson et al. 2013[^cite-johnson2013]). So the threshold has a physical range of 0.1 to 3, and the boundary it sets is a band rather than a line. On the $\mathrm{CO_2}$ planet the wind sets in anywhere between $0.606$ and $20.5\,\mathrm{W\,m^{-2}}$, a factor of 34. Quote a regime boundary with this width. Every result already carries the labels at both edges, in `diagnostics['knudsen']['counterfactual_labels']`, so you do not need to rerun anything to find it.

**The open markers.** The hydrostatic rates, $5.0 \times 10^{-123}\,\mathrm{kg\,s^{-1}}$ for $\mathrm{CO_2}$ and $1.5 \times 10^{-71}\,\mathrm{kg\,s^{-1}}$ for $\mathrm{N_2}$ and $\mathrm{O_2}$, are zero for any practical purpose. Two comparisons help you decide whether a rate matters:

- The rate floor, one proton mass per year ($5.3 \times 10^{-35}\,\mathrm{kg\,s^{-1}}$), is the smallest rate with physical meaning. `diagnostics['rate_floor']['above_floor']` reports the comparison, and both rates fail it. The dispatcher never applies the floor itself: what counts as negligible is your decision.
- A rate above the floor can still be irrelevant. `diagnostics['self_consistency']` compares the time to empty the inventory with the age of the state (step 5).

These rates vanish because heavy molecules on an Earth-mass planet are tightly bound at the exobase. The hydrostatic branch prescribes the exobase temperature, $1000\,\mathrm{K}$ by default, and at that temperature a $\mathrm{CO_2}$ molecule needs about 300 times its thermal energy to escape (step 5). Hydrostatic escape does real work where the gas is lighter, the planet smaller, or the exobase hotter: step 6 shows a Mars-mass planet with 1% hydrogen losing $350\,\mathrm{kg\,s^{-1}}$ at the same default temperature.

---

## Step 4: boil-off and Roche overflow

Three of the six labels did not appear in the sweep: `boiloff`, `roche_overflow`, and `hydrodynamic:PL`. This step shows all three, on lighter gas and larger planets.

**Boil-off.** A hot, inflated hydrogen envelope can flow away on its own thermal energy, before stellar XUV matters. The dispatcher tests for this with the restricted Jeans parameter $\Lambda$, the gravitational binding energy of a gas particle divided by its thermal energy, at the photosphere. Below a threshold of 20 the envelope boils off:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step4_boiloff"
```

```text
=== Step 4: boil-off and Roche overflow ===
regime     boiloff
mdot       2.006e+12 kg/s
Lambda     2.89
threshold  20, band (15.0, 35.0)
flags      ['energy_limited']
```

At $1\,M_\oplus$ and $1.5\,R_\oplus$, this hydrogen and helium envelope has $\Lambda = 2.89$, far below 20, and loses $2.0 \times 10^{12}\,\mathrm{kg\,s^{-1}}$. Boil-off is the regime of the first few million years, while young planets are still hot and inflated. The threshold itself has a literature range of 15 to 35, printed beside it.

The flag `energy_limited` says what sets this rate. The gas alone would flow out faster, but it needs energy to climb out of the planet's gravity, and star and interior give only so much power. The dispatcher returns the largest rate that they can pay for, the [energy limit](../Explanations/regimes/energy_limit.md). This block compares the rates:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step4_power"
```

```text
gas alone           1.348e+14 kg/s
star and interior   2.006e+12 kg/s
interior alone      3.194e+07 kg/s
energy per kg       3.601e+07 J/kg
starlight disc      1.053 planet radii
```

Without the limit the loss would be 67 times faster. The setting `bolometric_limit = False` gives that rate. The line `interior alone` tells you how far to trust the limited rate. Here the interior could pay for only $3.2 \times 10^{7}\,\mathrm{kg\,s^{-1}}$, over 4 orders of magnitude less, so the rate rests on the starlight. In a thick envelope starlight does not reach the deepest layers, and the true rate can then be much lower. The limit can also be too low. The atmosphere of this example is isothermal, so the gas has little heat of its own to give. The hot, deep envelope of a real young planet gives more, and star and interior then have less to pay.

No other flag fires in the first dispatch of this step, although the XUV wind base was clamped: the isothermal envelope becomes unbound before it reaches $1\,\mathrm{nbar}$, so the profile stops early and the base sits at the profile top. The boil-off outflow starts from the photosphere, not the wind base, so the clamp does not affect the rate, and the flags describe only what the dispatched rate depends on. `diagnostics['base_level']['flags']` records the clamp on every call.

**An eccentric orbit.** The next block moves the same planet to 0.05 au and stretches its orbit. The planet then comes closer to its star at periapsis, where the light is stronger and the star helps to lift the gas. `F_bol` is the mean over the orbit in time, so it grows with the eccentricity $e$ at a fixed semi-major axis. The temperatures and the XUV flux stay as they are. So the gas flow of boil-off stays the same, and only its energy limit changes the boil-off rate. The last column switches the tide of the star off with `tidal = False`:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step4_orbit"
```

```text
  e  F_bol [W/m2]  with the tide  without it  [kg/s]
0.0     5.445e+05      5.386e+12   4.341e+12
0.3     5.707e+05      5.800e+12   4.551e+12
0.6     6.806e+05      7.998e+12   5.427e+12
```

Without the tide the climb is the same everywhere, so here the rate follows the mean light: at $e = 0.6$ both are 1.25 times the values of the circular orbit. With the tide the rate grows by 1.49 times, because the climb is short where the light is strong. The dispatcher takes the limit at each point of the orbit and returns the [mean in time](../Explanations/regimes/energy_limit.md#an-eccentric-orbit). At $e = 0.6$ the planet comes so close to its star that the sonic radius, where the outflow reaches the speed of sound, lies outside the Hill radius at periapsis. The [Roche screen](../Explanations/regimes/roche.md#the-roche-screen) then changes the label to `roche_overflow`, and the rate is still the one of boil-off.

**Roche overflow.** A planet's gravity dominates the star's only out to the Hill radius. Gas that reaches beyond the Roche lobe, a smaller surface at about 0.70 Hill radii, is no longer bound to the planet.

Take a hydrogen and helium planet with $3\,M_\oplus$ and $1.7\,R_\oplus$, at an XUV flux of $0.1\,\mathrm{W\,m^{-2}}$. Its gas is more tightly bound than in the boil-off example, with $\Lambda = 20.9$, just above the threshold of 20. The dispatcher still computes a boil-off outflow for it, with an upper limit set by the heat escaping from the planet's interior (the interior heat flux of step 1).

An outflow sustained by that heat is core-powered mass loss (CPML). Whether CPML continues once the envelope has contracted, with $\Lambda$ above 20, is disputed. Gupta & Schlichting (2019)[^cite-gupta2019] find that it persists for billions of years, while Tang et al. (2024)[^cite-tang2024] find that it removes at most 0.1% of the envelope once boil-off is modelled self-consistently. By default the dispatcher therefore reports this outflow but does not let it compete for the rate. The `residual_mode` setting lets it compete:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step4_overflow"
```

```text
regime            roche_overflow
mdot              8.968e+06 kg/s, from the boiloff rate
flow radius       1.132 Hill radii
atmosphere        1.350 Roche-lobe radii
roche_subflag     dynamical
```

Admitted, this outflow wins, and its flow reaches 1.13 Hill radii. The dispatcher then renames the state `roche_overflow`. The rate is unchanged by the renaming: it is still the boil-off rate, which is why the output names that rate. Read it as a lower limit on what tides would remove. The subflag `dynamical` says the atmosphere itself extends past the Roche lobe, to 1.35 lobe radii. The [troubleshooting guide](../How-to/troubleshooting.md) explains the other subflag values.

Now dispatch the same state with the default settings:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step4_default"
```

```text
regime            hydrodynamic:PL
mdot              4.219e+04 kg/s
flow radius       0.817 Hill radii
flags             ['base_clamp_decades', 'base_clamped', 'near_roche', 'subcritical_sonic']
bolometric        8.968e+06 kg/s, competes: False
L1 transfer       6.749e+08 kg/s, competes: False (R_sonic / R_L1 = 0.957)
```

The XUV wind now sets the rate, at $4.2 \times 10^{4}\,\mathrm{kg\,s^{-1}}$, two hundred times below the admitted outflow. The suffix PL means the rate is limited by the number of ionising photons arriving (step 6). The wind reaches 0.82 Hill radii. That is past the Roche lobe, at about 0.70 Hill radii, but the Roche-overflow label tests the flow radius against the Hill radius, not against the Roche lobe, so the state keeps its label and carries the `near_roche` warning. The other 3 flags describe the wind base and the sonic point of the XUV wind.

The last line is a third candidate. L1, the inner Lagrange point, is the point between planet and star where their gravity and the centrifugal force of the orbit balance. Gas can flow through it towards the star as through a nozzle. The dispatcher computes that transfer on every call. The printed $6.7 \times 10^{8}\,\mathrm{kg\,s^{-1}}$ is `rate_full_orbit_kg_s`, the closed form without any condition. The transfer competes only under 2 conditions: the sonic point of the gas at its launch level reaches L1, and the gas at L1 is dense enough to be a fluid. The launch level is the photosphere by default, so this sonic point is not the one of the XUV wind. Here it stops just short of L1 (`R_sonic / R_L1` = 0.957), so a spherical wind forms first and the transfer rate does not count.

---

## Step 5: read the diagnostics

The result of step 2 carries 20 groups of diagnostics. The dispatcher never reads them back when it decides, so they cannot change a verdict. They are there so you can judge how firm the verdict is. The [results reference](../Reference/results.md#diagnostics) documents every key. This block reads the most useful ones for the $\mathrm{CO_2}$ planet of step 2, in the order the questions usually come up:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step5"
```

```text
=== Step 5: read the diagnostics ===
Which branch, and how close was the switch?
  Kn_sc 0.173 against threshold 1
  label at the band edges: {0.1: 'hydrostatic', 3.0: 'hydrodynamic:RR'}
What set the rate?
  EL 2.348e+06, RR 2.095e+06, PL 6.137e+06 kg/s
  RR-selected, T_wind 6885 K, barometric factor 0.0026
Could the heating drive a transonic flow?
  Q_net / Q_c 9.73
How does the verdict read in other classifications?
  lambda_exo 301.1, lambda_rp 330.9, lambda_star 303.6
  log10(-phi) 11.8 (cgs), Salz screen: wind
Is the snapshot self-consistent?
  worst Kn below the sonic point 0.124
  inventory lasts 7.79e+04 yr, age 1e+08 yr, inconsistent: True
Where was the wind launched, and where did the cross sections come from?
  wind base 0.000205 Pa, clamped: False
  cross sections: {'C': 'laricchiuta', 'O': 'laricchiuta'}
```

What each answer says:

- The switch. A Knudsen number of 0.173 is about 6 times below the threshold, but not below the strict edge of the band, 0.1, where the label would be `hydrostatic`. Edge labels that differ mean the label depends on a choice within the criterion's range.
- The rate. The hydrodynamic wind rate is the smallest of three limits: energy-limited (EL), recombination-limited (RR), and photon-limited (PL). All three are computed, so you can see the margin. `T_wind` is the wind temperature set by the balance of heating and cooling, $6885\,\mathrm{K}$ here. The barometric factor is the fraction of the gas density at the wind base that survives to the sonic point. When an RR rate wins, as here, it tells you whether recombination at the base or the climb to the sonic point limited the wind. At 0.0026 it is the climb (see the [escape regimes](../Explanations/regimes/wind.md) page).
- The heating. $Q_\mathrm{net}/Q_\mathrm{c}$ compares the absorbed heating with the power needed to drive a flow through the sonic point (Johnson et al. (2013)[^cite-johnson2013]). Below 1, no wind is possible whatever a rate formula returns. At 10 there is an order of magnitude to spare.
- Other classifications. Papers classify escape with different quantities, and printing them lets a reader check the verdict in their own terms. Three are Jeans parameters: the gravitational binding energy of a particle divided by its thermal energy, each taken at a different place.
    - `lambda_exo` is taken at the exobase with the exobase temperature, the form that sets the Jeans escape flux (Volkov et al. (2011b)[^cite-volkov2011b]). Its value of 301 is why the hydrostatic rates of step 3 vanish: the Jeans flux falls as $e^{-301}$.
    - `lambda_rp` is taken at the planet radius with the equilibrium temperature. It is the restricted Jeans parameter of Fossati et al. (2017)[^cite-fossati2017], here with the mean molecular mass as in Guo (2024)[^cite-guo2024].
    - `lambda_star` is `lambda_rp` corrected for the star's tides. Guo (2024) uses it to tell thermally, tidally, and XUV-driven escape apart.
    - `log10(-phi)` is the logarithm of the gravitational potential $G M_\mathrm{p} / R_\mathrm{p}$ in cgs units ($\mathrm{erg\,g^{-1}}$). Salz et al. (2016)[^cite-salz2016] use it to separate winds (below 13.11) from stable upper atmospheres (above about 13.6). Their models are hydrogen-dominated, so read this verdict with care on a $\mathrm{CO_2}$ planet.
- Self-consistency. The fluid check reports the largest Knudsen number on the levels of the profile below the sonic point, 0.124. The profile here ends at 1.09 Earth radii, well below the sonic point, and `diagnostics['fluid_check']['truncated_at_profile_top']` says so. The inventory check is the sharp one: at this rate the planet empties one Earth atmosphere in $8 \times 10^{4}\,\mathrm{yr}$, against the age of $100\,\mathrm{Myr}$ supplied with the state. The state is valid input but cannot have lasted. A grid point that fails this check is a problem with the grid, not with the code.
- Provenance. The wind base was found inside the profile, so it was not clamped. The collision cross sections come from the tabulated collision integrals of Laricchiuta et al. (2009)[^cite-laricchiuta2009] for both elements. Where those tables lack a pair, a weaker fallback is used and named here.

---

## Step 6: settings that move a boundary

All settings live in `DispatchSettings` and are listed in the [parameter reference](../Reference/parameters.md#dispatcher-settings-dispatcherdispatchsettings). This step varies five of them.

### The Knudsen threshold

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step6_kn"
```

```text
=== Step 6: settings that move a boundary ===
kn_crit 0.1  at 2 W m-2: hydrostatic
kn_crit 1.0  at 2 W m-2: hydrodynamic:EL
kn_crit 3.0  at 2 W m-2: hydrodynamic:EL
```

At $2\,\mathrm{W\,m^{-2}}$ the $\mathrm{CO_2}$ planet sits inside the band of step 3: hydrostatic at the strict edge, a wind at the default and at the lenient edge.

### The exobase temperature

By default the hydrostatic branch does not compute the exobase temperature (the setting `T_exo_mode = 'thermostat'` estimates it from heating and cooling at the profile top). It takes a prescribed value, `T_exo_value`, $1000\,\mathrm{K}$ by default, and the Jeans flux depends on it exponentially. A Mars-mass planet ($0.107\,M_\oplus$, $0.53\,R_\oplus$) with 1% hydrogen in its $\mathrm{CO_2}$ shows what that does:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step6_texo"
```

```text
T_exo [K]  regime       mdot [kg/s]   H [kg/s]   C [kg/s]
     1000  hydrostatic        346.9      346.9   7.76e-10
     2000  hydrostatic          353      352.8     0.0356
     4000  hydrostatic         1580      355.5        334
H2 at 4000 K: lambda_exo 0.282, Jeans flux / diffusion supply 56.7
```

From $1000$ to $4000\,\mathrm{K}$ the bulk rate rises by a factor of 4.6, while the carbon rate rises by more than 11 orders of magnitude. The two elements are limited differently. Hydrogen escapes easily (its exobase Jeans parameter is 0.28 at $4000\,\mathrm{K}$), and its Jeans flux is 57 times what diffusion through the $\mathrm{CO_2}$ can supply from below. So the supply sets its rate, which changes by only 2.5% across the sweep. Carbon and oxygen are limited by the Jeans flux itself and carry the full exponential. The hydrostatic rate combines the two limits per species (Yelle 2024[^cite-yelle2024]), so a bulk rate can hide two very different mechanisms.

The sweep starts at $1000\,\mathrm{K}$ because that is the temperature at the top of this isothermal profile. A lower value would describe an upper atmosphere that cools with height, so the dispatcher replaces it with the temperature of the profile top and flags it. On a profile that is not isothermal, this temperature is the mean over the top 3 decades of pressure (setting `T_anchor_decades`).

### The heating efficiency and the three wind limits

The energy-limited rate assumes a fraction `efficiency` of the absorbed XUV energy lifts gas out of the planet's gravity well. The literature range is 0.1 to 0.6. Sweep it at two fluxes:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step6_efficiency"
```

```text
epsilon   F_xuv  regime                  EL         RR         PL  [kg/s]
    0.1       3  hydrodynamic:EL   7.04e+05   7.75e+05   1.84e+06
    0.1     300  hydrodynamic:RR   7.04e+07   2.06e+07   1.84e+08
    0.3       3  hydrodynamic:RR   2.11e+06   7.75e+05   1.84e+06
    0.3     300  hydrodynamic:RR   2.11e+08   2.06e+07   1.84e+08
    0.6       3  hydrodynamic:RR   4.23e+06   7.75e+05   1.84e+06
    0.6     300  hydrodynamic:RR   4.23e+08   2.06e+07   1.84e+08
photon-limit efficiency 0.261
```

The dispatched rate is the smallest of the three columns. At $3\,\mathrm{W\,m^{-2}}$ and the default efficiency of 0.1, the energy limit is lowest. At 0.3 and above the recombination limit is lower, so more efficient heating cannot remove more gas and the rate stays at $7.7 \times 10^{5}\,\mathrm{kg\,s^{-1}}$. The label changes although the wind itself does not. The photon limit would bind above an efficiency of 0.261: each ionising photon removes at most one particle, and lifting one particle out of the well of a $1\,M_\oplus$ planet costs about a quarter of a photon's energy (Owen & Alvarez 2016[^cite-owenalvarez2016]). On this planet the recombination limit is lower still. On a hydrogen envelope, where a particle is far less tightly bound, the photon limit binds already at efficiencies of a few % (see the [wind page](../Explanations/regimes/wind.md)).

Both the energy and photon limits are proportional to the flux. The recombination limit is not: a hundredfold rise in flux raises it only about 27 times. The base ion density follows the square root of the flux, and the wind also warms with flux, which lifts the rise from 10 to about 27. At $300\,\mathrm{W\,m^{-2}}$ it is lowest at every efficiency, and the efficiency no longer matters. The settings `photon_limit = False` and `recombination_limit = False` remove the PL and RR limits, which reproduces codes that carry only the energy-limited formula.

### Fractionation

In a wind, light elements can escape faster than heavy ones. The dispatcher solves for this with the closure on the [fractionation page](../Explanations/fractionation.md). Turning it off splits the rate by the inventory's mass fractions instead:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step6_fractionation"
```

```text
fractionate True   C 0.2831, O 0.7169
fractionate False  C 0.2729, O 0.7271
```

Carbon, the lighter element, is enriched by 4%. That is a small effect, as expected for a dense wind of heavy gas. On a hydrogen-rich atmosphere the difference is much larger, and it decides how the mean molecular weight of the atmosphere evolves.

### Hysteresis, for time-stepping

A time-stepping run passes the previous result's `rate_branch` as `prev_regime`, and the dispatcher then shifts the Knudsen threshold to favour that branch. The branch is the label before any Roche renaming, so a wind renamed `roche_overflow` is still remembered as a wind. The shift is set by `kn_hysteresis`, a factor of 1.5 by default. After a hydrostatic step a wind needs `Kn_sc` below `kn_crit / kn_hysteresis` = 1 / 1.5 = 0.667, and after a wind step the wind persists until `Kn_sc` exceeds `kn_crit * kn_hysteresis` = 1.5. A track therefore cannot flip between branches on numerical noise:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step6_hysteresis"
```

```text
F_xuv  previous label   regime            Kn_sc  threshold
 1.30  None             hydrostatic       1.095  1
 1.30  hydrostatic      hydrostatic       1.095  0.667
 1.30  hydrodynamic:EL  hydrodynamic:EL   1.095  1.5
 1.50  None             hydrodynamic:EL   0.936  1
 1.50  hydrostatic      hydrostatic       0.936  0.667
 1.50  hydrodynamic:EL  hydrodynamic:EL   0.936  1.5
```

Inside the window the previous label is kept, in both directions. The `threshold` column shows when it was in use.

---

## Step 7: follow a stellar XUV history

Load a MORS track for a Sun-like star, convert its luminosities to fluxes at $0.2\,\mathrm{au}$, and dispatch one planet at 40 ages. The planet has $1\,M_\oplus$ and $1\,R_\oplus$, $\mathrm{CO_2}$ with 1% hydrogen, and an inventory of 100 Earth atmospheres:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step7_track"
```

```text
=== Step 7: follow a stellar XUV history ===
age [Myr]   F_xuv  regime           mdot [kg/s]     Kn_sc  consistent
      1.0    58.4  hydrodynamic:RR    7.768e+06    0.0451  True
     45.0    1.62  hydrodynamic:EL    3.546e+05     0.962  True
    310.1     1.4  hydrodynamic:EL    3.048e+05      1.15  False
   1138.9   0.852  hydrostatic        4.902e-02      2.27  True
   3039.5   0.495  hydrostatic        4.902e-02      6.23  True
   6189.6    0.34  hydrostatic        4.902e-02      16.8  True
   9439.6   0.324  hydrostatic        4.902e-02      19.6  True
label changes between 5 and 10 Myr: 1.776e+06 to 7.413e+05 kg/s
label changes between 495 and 620 Myr: 2.666e+05 to 4.902e-02 kg/s
```

!!! warning "Snapshots, not an evolution"
    The atmosphere is frozen: the same profile is dispatched at every age, so the planet does not respond to the mass it loses, to its own cooling, or to the star. That keeps this tutorial standalone. A coupled PROTEUS run supplies a new profile from its atmosphere module at every time step and makes the same `dispatch` call as here.

The last block draws the track:

```python
--8<-- "examples/demo_dispatcher/demo_dispatcher.py:step7_figure"
```

![The same atmosphere dispatched along a solar XUV history](../assets/dispatcher_track.png)

What the track shows:

- The label belongs to the state, not to the planet. Nothing about the planet changed. The star became quieter, the wind went from recombination-limited to energy-limited, the Knudsen number rose through the threshold, and between $495$ and $620\,\mathrm{Myr}$ the escape changed from a wind to Jeans escape. At 310 Myr the Knudsen number is already 1.15, and the wind holds because the previous step was a wind: that is the hysteresis window of step 6, which keeps it until the number passes 1.5.
- The rate drops by more than six orders of magnitude at that crossing, from $2.7 \times 10^{5}$ to $4.9 \times 10^{-2}\,\mathrm{kg\,s^{-1}}$. There is no smoothing between branches, so the size of this jump is a result you can quote. It measures how much the two descriptions disagree at the same state.
- What escapes changes too (lower panel). The wind carries carbon and oxygen away with the hydrogen. After the crossing hydrogen escapes alone, and the carbon and oxygen rates drop to about $10^{-139}\,\mathrm{kg\,s^{-1}}$, off the bottom of the plot.
- The hydrostatic rate stays at $4.9 \times 10^{-2}\,\mathrm{kg\,s^{-1}}$ for the remaining ten billion years. That branch contains no XUV physics: a prescribed exobase temperature, a frozen profile, and a diffusion-limited supply that does not see the star. The flat line shows what the branch leaves out. It is also why hydrostatic rates of heavy elements are flagged as lower limits: the non-thermal processes that remove heavy species from real upper atmospheres are not modelled.
- The consistency check fails between $65$ and $495\,\mathrm{Myr}$ (shaded). At those ages the wind would have emptied the inventory faster than the star aged, so those snapshots cannot describe a planet of that age. After the crossing the check passes again, but only because escape has almost stopped.

Each call receives the previous rate branch, as a time-stepping run would, so the crossing age depends slightly on the sampling. The hysteresis window of step 6 bounds that dependence.

---

## Things to try

- Move the planet. Run the track at $0.1$ and at $0.4\,\mathrm{au}$, and find the distance inside which the planet never leaves the wind regime.
- Change the composition at fixed mass and radius: replace the hydrogen with water, or remove it, and see how the crossing age and the rate after it respond.
- Sweep the exobase temperature on pure $\mathrm{CO_2}$ at $0.003\,\mathrm{W\,m^{-2}}$. At $1\,M_\oplus$ the rate stays below the rate floor up to $3000\,\mathrm{K}$ and clears it only near $4000\,\mathrm{K}$. A Mars-mass planet ($0.107\,M_\oplus$, $0.53\,R_\oplus$) clears it at every temperature from $1000\,\mathrm{K}$ up.
- Print the whole container with `from pprint import pprint` and `pprint(result.diagnostics)`. Read the groups this page skipped, such as `thermostat`, `closure`, and `erkaev_tc_K`. The group `documentation` holds the bands of the criteria, so a stored result describes itself.
- Break a state on purpose: give the profile a pressure that increases outward, or a negative mass, and check that `dispatch` raises `ValueError`.

## Where to go next

- [Escape regimes](../Explanations/regimes.md): the physics and equations behind every step.
- [Dispatch results](../Reference/results.md): every flag and diagnostics key.
- [Troubleshooting](../How-to/troubleshooting.md): when a flag fires or a result looks wrong.
- [Model parameters](../Reference/parameters.md): every setting and input, with defaults.
- [Limitations](../Explanations/limitations.md): what none of this models.

[^cite-johnson2013]: R. E. Johnson, A. N. Volkov, J. T. Erwin, *[Molecular-kinetic Simulations of Escape from the Ex-planet and Exoplanets: Criterion for Transonic Flow](https://doi.org/10.1088/2041-8205/768/1/L4)*, The Astrophysical Journal Letters, 768, L4, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...768L...4J/abstract).

[^cite-gupta2019]: A. Gupta, H. E. Schlichting, *[Sculpting the valley in the radius distribution of small exoplanets as a by-product of planet formation: the core-powered mass-loss mechanism](https://doi.org/10.1093/mnras/stz1230)*, Monthly Notices of the Royal Astronomical Society, 487, 24-33, 2019. [SciX](https://scixplorer.org/abs/2019MNRAS.487...24G/abstract).

[^cite-tang2024]: Y. Tang, J. J. Fortney, R. Murray-Clay, *[Assessing Core-powered Mass Loss in the Context of Early Boil-off: Minimal Long-lived Mass Loss for the Sub-Neptune Population](https://doi.org/10.3847/1538-4357/ad8567)*, The Astrophysical Journal, 976, 221, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...976..221T/abstract).

[^cite-volkov2011b]: A. N. Volkov, O. J. Tucker, J. T. Erwin, R. E. Johnson, *[Kinetic simulations of thermal escape from a single component atmosphere](https://doi.org/10.1063/1.3592253)*, Physics of Fluids, 23, 066601, 2011. [SciX](https://scixplorer.org/abs/2011PhFl...23f6601V/abstract).

[^cite-fossati2017]: L. Fossati, N. V. Erkaev, H. Lammer, P. E. Cubillos, P. Odert, I. Juvan, K. G. Kislyakova, M. Lendl, D. Kubyshkina, S. J. Bauer, *[Aeronomical constraints to the minimum mass and maximum radius of hot low-mass planets](https://doi.org/10.1051/0004-6361/201629716)*, Astronomy & Astrophysics, 598, A90, 2017. [SciX](https://scixplorer.org/abs/2017A%26A...598A..90F/abstract).

[^cite-guo2024]: J. H. Guo, *[Characterization of the regimes of hydrodynamic escape from low-mass exoplanets](https://doi.org/10.1038/s41550-024-02269-w)*, Nature Astronomy, 8, 920-928, 2024. [SciX](https://scixplorer.org/abs/2024NatAs...8..920G/abstract).

[^cite-salz2016]: M. Salz, P. C. Schneider, S. Czesla, J. H. M. M. Schmitt, *[Energy-limited escape revised. The transition from strong planetary winds to stable thermospheres](https://doi.org/10.1051/0004-6361/201527042)*, Astronomy & Astrophysics, 585, L2, 2016. [SciX](https://scixplorer.org/abs/2016A%26A...585L...2S/abstract).

[^cite-laricchiuta2009]: A. Laricchiuta, D. Bruno, M. Capitelli, C. Catalfamo, R. Celiberto, G. Colonna, P. Diomede, D. Giordano, C. Gorse, S. Longo, D. Pagano, F. Pirani, *[High temperature Mars atmosphere. Part I: transport cross sections](https://doi.org/10.1140/epjd/e2009-00192-7)*, The European Physical Journal D, 54, 607-612, 2009. [SciX](https://scixplorer.org/abs/2009EPJD...54..607L/abstract).

[^cite-yelle2024]: R. V. Yelle, *[Diffusion limited escape of hydrogen from Mars](https://doi.org/10.1016/j.icarus.2024.116099)*, Icarus, 416, 116099, 2024. [SciX](https://scixplorer.org/abs/2024Icar..41616099Y/abstract).

[^cite-owenalvarez2016]: J. E. Owen, M. A. Alvarez, *[UV Driven Evaporation of Close-in Planets: Energy-limited, Recombination-limited, and Photon-limited Flows](https://doi.org/10.3847/0004-637X/816/1/34)*, The Astrophysical Journal, 816, 34, 2016. [SciX](https://scixplorer.org/abs/2016ApJ...816...34O/abstract).
