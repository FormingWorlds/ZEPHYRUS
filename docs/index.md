# ZEPHYRUS

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Docs](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/docs.yaml?branch=main&label=Docs)](https://proteus-framework.org/ZEPHYRUS/)
[![Coverage](https://img.shields.io/codecov/c/github/FormingWorlds/ZEPHYRUS?label=coverage&logo=codecov)](https://app.codecov.io/gh/FormingWorlds/ZEPHYRUS)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/tests.yaml?branch=main&label=Unit%20Tests)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/nightly.yml?branch=main&label=Integration%20Tests)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/nightly.yml)

**ZEPHYRUS** is the atmospheric escape module of the [PROTEUS](https://proteus-framework.org/PROTEUS) coupled atmosphere-interior evolution framework. Named after the Greek god of the west wind and messenger of spring, it models the atmospheric mass loss of rocky and sub-Neptune exoplanets through two channels:

- **Continuous thermal escape**, in six regimes: boil-off, energy-limited, recombination-limited, and photon-limited winds, hydrostatic Jeans escape, and Roche-lobe overflow. The regime dispatcher decides which regime applies to each planetary state and returns the rate of each element. A fractionation closure separates the elements in the hydrodynamic winds. Jeans escape is computed for each molecule. Boil-off and the transfer through the first Lagrange point (L1) split the rate by element mass fraction.
- **Impulsive erosion** by giant impacts during accretion.

Start with [the ZEPHYRUS model](Explanations/model.md) for the complete picture.

![ZEPHYRUS banner](assets/ZEPHYRUS_logo_white.png#only-light)
![ZEPHYRUS banner](assets/ZEPHYRUS_logo_black.png#only-dark)

!!! info "PROTEUS framework"
    ZEPHYRUS runs on its own or inside the [PROTEUS framework](https://proteus-framework.org/PROTEUS), which models the coupled evolution of the atmospheres and interiors of rocky and sub-Neptune planets. See [ZEPHYRUS in PROTEUS](Explanations/proteus.md) for the coupling.

To contribute to ZEPHYRUS, read the [contributing guidelines](Community/CONTRIBUTING.md) and the [Code of Conduct](Community/CODE_OF_CONDUCT.md).

If you have a problem or a question, open an [issue](https://github.com/FormingWorlds/ZEPHYRUS/issues).


!!! tip "New to ZEPHYRUS?"
    Go to [getting started](getting_started.md) for a quick path and basic usage. 

## License

Please see the included [license](https://github.com/FormingWorlds/ZEPHYRUS/blob/main/LICENSE.md).