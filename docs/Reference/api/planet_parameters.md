# zephyrus.planets_parameters

Reference values for the Sun, Earth, Jupiter and the TOI-561 system. The [parameter reference](../parameters.md#sun-and-earth-reference-values-planets_parameterspy) lists them with units and sources.

!!! warning "Not all values are in SI units"
    Semi-major axes (`a_earth`, `a_TOI561b`, `a_TOI561b_errorbar`) are in au. Ages are in years. [`EL_escape`](escape.md) and [`EscapeInputs`](dispatcher.md) need metres and seconds. Multiply by `au2m` or `yr_julian` from [`zephyrus.constants`](constants.md).

::: zephyrus.planets_parameters
    options:
      members: true
      inherited_members: false
      show_source: true