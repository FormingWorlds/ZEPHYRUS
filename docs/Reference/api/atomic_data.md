# zephyrus.atomic_data

This module uses cgs units, unlike the SI inputs of [`dispatch`](dispatcher.md). Temperatures `T` are in K, number densities in cm⁻³, column densities in cm⁻² and rate coefficients in cm³ s⁻¹. Cooling rates are in erg s⁻¹ cm⁻³. Names that end in `_EV` are in eV, and `HC_CM` is in J cm.

`BADNELL_N`, the default `coeffs` of `badnell_alpha_rr`, holds `(T0, T1, T2, A, B, C)`: `T0` to `T2` in K, `A` in cm³ s⁻¹, `B` and `C` without unit. `co2_band_cooling` counts only the colliding species that are keys of `CO2_KD`. It ignores any other species.

::: zephyrus.atomic_data
    options:
      members:
        - badnell_alpha_rr
        - alpha_case_b
        - co2_band_cooling
        - o_finestructure_cooling
        - HC_CM
        - THREE_LEVEL
        - BADNELL_N
        - CASE_B_1E4K
        - HNU_15UM
        - T_15UM
        - A10_CO2
        - SIGMA_CO2_15UM
        - CO2_KD
        - EV_ERG
        - HNU0_H_EV
        - E_ION_H_EV
        - SIGMA_NU0_H
        - HNU_I_N_EV
        - E_ION_N_EV
        - SIGMA_NU_N
        - E_ION_HE_EV
        - SIGMA_NU_HE
        - FRONT_HEAVY
        - FRONT_OF
        - LYA_BLACK
      show_source: true
