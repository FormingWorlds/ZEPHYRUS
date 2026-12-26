# Validation: `src/zephyrus/thermostat.py`

## What this page checks

Heating and radiative cooling at the wind base set the wind temperature. An error in this balance can change the escape rate that PROTEUS uses to calculate atmospheric mass loss. The `@pytest.mark.reference_pinned` tests compare individual terms with published rates or sums calculated from the level and ionisation data. Each case gives the comparison and its limits, followed by the command to run it.

## Hydrogen line cooling

**Why this check exists.** Hydrogen loses energy through Lyman-alpha radiation. An error in this rate shifts the temperature at which heating balances cooling.

**What it tests.** The test divides the cooling rate from `three_level_cooling('H', ...)` by the Black rate at 10,000 and 20,000 K.

**How we know the right answer.** For electron and hydrogen densities $n_e$ and $n_\mathrm{H}$ in cm⁻³ and temperature $T$ in K, the Black fit gives the following rate in erg cm⁻³ s⁻¹.

$$Q = 7.5 \times 10^{-19}\, n_e n_\mathrm{H} \exp(-118348\ \mathrm{K} / T).$$

**Why it matters.** Hydrogen line emission removes energy from the wind. Its strength affects the temperature at which the wind can radiate the absorbed power.

**Known limit.** The ratios are about 0.47 and 0.33. The calculation uses collision strengths at 10,000 K at both temperatures and omits cascades. The comparison tests the scale and the trend. Doubling the reference prefactor still passes.

??? info "Test details"
    - Reference: Black (1981)[^cite-black1981] Lyman-alpha cooling rate as printed by Murray-Clay et al. (2009)[^cite-murrayclay2009], their Eq. (6).

    - Tolerance: Both ratios must lie strictly between 0.15 and 1.5. The ratio must decrease as the temperature increases.

    - Test id: `tests/test_thermostat.py::test_hydrogen_system_brackets_the_black_lyalpha_rate`

    - Command:

        ```bash
        PYTHONPATH=src pytest tests/test_thermostat.py::test_hydrogen_system_brackets_the_black_lyalpha_rate
        ```

## Ionisation and recombination in a mixture

**Why this check exists.** A mixture can absorb the right number of photons yet receive the wrong heat per ionisation. The test checks both rates.

**What it tests.** `front_constants` returns the photon energy and ionisation energy in erg and the cross section in cm². Hydrogen and helium have their own values. Heavier elements use the nitrogen values. The test also checks that an empty composition gives the nitrogen front. The test also checks the case B recombination coefficient for 60% nitrogen and 40% oxygen by number at 10,000 K.

**How we know the right answer.** The test sums the cross sections, ionisation rates and heating rates per unit incident flux with the mole fractions as weights. For case B nitrogen it subtracts the ground-state contribution of $1.15 \times 10^{-13}$ cm³ s⁻¹ from the Badnell total.

**Why it matters.** The ionisation rate and the recombination coefficient set the ionised fraction. The heating rate enters the wind temperature calculation.

**Known limit.** The model and the comparison both use `alpha_case_b('O', 1e4)` for the oxygen contribution. The test checks the mixture weights but cannot detect an error in the shared oxygen coefficient.

??? info "Test details"
    - Reference: Murray-Clay et al. (2009)[^cite-murrayclay2009], 20 eV front of hydrogen. Verner et al. (1996)[^cite-verner1996], helium at 33.6 eV. Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], 33.6 eV front of nitrogen, with the 14.53 eV threshold of NIST. Badnell (2006)[^cite-badnell2006].

    - Tolerance: The cross section and both rates must match the weighted sums to $10^{-5}$ relative. The recombination coefficient must match its weighted sum to 1%.

    - Test id: `tests/test_thermostat.py::test_front_and_recombination_sum_over_the_elements`

    - Command:

        ```bash
        PYTHONPATH=src pytest tests/test_thermostat.py::test_front_and_recombination_sum_over_the_elements
        ```

## Oxygen line cooling at low density

**Why this check exists.** A wrong overall factor in the line emission can preserve the density dependence but give the wrong energy loss.

**What it tests.** The test evaluates `three_level_cooling('O', ...)` at 8000 K with $10^6$ oxygen atoms per cm³ and 1 or 100 electrons per cm³. It also doubles both densities from the case with 1 electron per cm³.

**How we know the right answer.** At low density almost all oxygen atoms occupy the ground state. The reference sum counts excitations from level 1 to levels 2 and 3. Each contributes the excitation energy times the number of excitations per unit volume and time. The sum excludes excitations from level 2 to level 3. Doubling both densities multiplies the rate by 4 in this limit.

**Why it matters.** The oxygen lines contribute to the cooling that sets the wind temperature.

**Known limit.** Both calculations use the same level data. An error in the shared level data can affect both sides.

??? info "Test details"
    - Reference: Nakayama et al. (2022)[^cite-nakayama2022], Eqs. (13) and (14).

    - Tolerance: Both the absolute cooling rates and the factor of 4 must agree to 0.1%.

    - Test id: `tests/test_thermostat.py::test_line_cooling_coronal_limit_absolute_normalization`

    - Command:

        ```bash
        PYTHONPATH=src pytest tests/test_thermostat.py::test_line_cooling_coronal_limit_absolute_normalization
        ```

## Recombination cooling

**Why this check exists.** Assigning $3 k_\mathrm{B} T$ to each recombination doubles the energy loss. The test rejects that value.

**What it tests.** The test checks the case B coefficient of hydrogen and the `recombination` term of `balance_at` at 10,000 K.

**How we know the right answer.** The hydrogen coefficient is $\alpha_\mathrm{B}=2.7 \times 10^{-13}$ cm³ s⁻¹. The electron and ion densities $n_e$ and $n_+$ are equal in this case. Their product times $\alpha_\mathrm{B}$ gives the recombination rate per unit volume. Each recombination removes a mean energy of $(3/2) k_\mathrm{B} T$.

**Why it matters.** The energy loss enters the wind temperature calculation. The rate depends on two densities, so a missed conversion from m⁻³ to cm⁻³ in both introduces the conversion factor twice.

??? info "Test details"
    - Reference: Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], Section 5.2. Murray-Clay et al. (2009)[^cite-murrayclay2009], Eq. (7).

    - Tolerance: Both the coefficient and the cooling rate $n_e n_+ \alpha_\mathrm{B} (3/2) k_\mathrm{B} T$ must agree to $10^{-9}$ relative.

    - Test id: `tests/test_thermostat.py::test_recombination_cooling_coefficient`

    - Command:

        ```bash
        PYTHONPATH=src pytest tests/test_thermostat.py::test_recombination_cooling_coefficient
        ```

## Notes

Identity with the Black fit is not expected and not asserted: the two treatments differ in how the collision strengths vary with temperature and in the cascades. Physics invariant tests in the same file check two limits of the three-level system. At high electron density, the level populations follow the Boltzmann distribution (local thermodynamic equilibrium). At low electron density, the line cooling is linear in the electron density.

## Anchor type

Published benchmarks (order-unity consistency with a printed rate, and printed front constants and coefficients) and analytical closed forms.

Date of last comparison against the sources: 2026-08-20 for the cooling, 2026-12-23 for the front constants.

[^cite-black1981]: J. H. Black, *[The physical state of primordial intergalactic clouds](https://doi.org/10.1093/mnras/197.3.553)*, Monthly Notices of the Royal Astronomical Society, 197, 553-563, 1981. [SciX](https://scixplorer.org/abs/1981MNRAS.197..553B/abstract).
[^cite-murrayclay2009]: R. A. Murray-Clay, E. I. Chiang, N. Murray, *[Atmospheric Escape From Hot Jupiters](https://doi.org/10.1088/0004-637X/693/1/23)*, The Astrophysical Journal, 693, 23-42, 2009. [SciX](https://scixplorer.org/abs/2009ApJ...693...23M/abstract).
[^cite-badnell2006]: N. R. Badnell, *[Radiative Recombination Data for Modeling Dynamic Finite-Density Plasmas](https://doi.org/10.1086/508465)*, The Astrophysical Journal Supplement Series, 167, 334-342, 2006. [SciX](https://scixplorer.org/abs/2006ApJS..167..334B/abstract).
[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).
[^cite-verner1996]: D. A. Verner, G. J. Ferland, K. T. Korista, D. G. Yakovlev, *[Atomic Data for Astrophysics. II. New Analytic Fits for Photoionization Cross Sections of Atoms and Ions](https://doi.org/10.1086/177435)*, The Astrophysical Journal, 465, 487, 1996. [SciX](https://scixplorer.org/abs/1996ApJ...465..487V/abstract).
[^cite-nakayama2022]: A. Nakayama, M. Ikoma, N. Terada, *[Survival of Terrestrial N₂-O₂ Atmospheres in Violent XUV Environments through Efficient Atomic Line Radiative Cooling](https://doi.org/10.3847/1538-4357/ac86ca)*, The Astrophysical Journal, 937, 72, 2022. [SciX](https://scixplorer.org/abs/2022ApJ...937...72N/abstract).
