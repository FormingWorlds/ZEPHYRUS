# Testing suite

[![codecov](https://img.shields.io/codecov/c/github/FormingWorlds/ZEPHYRUS?label=coverage&logo=codecov)](https://app.codecov.io/gh/FormingWorlds/ZEPHYRUS)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/tests.yaml?branch=main&label=Unit%20Tests)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/nightly.yml?branch=main&label=Integration%20Tests)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/nightly.yml)
[![tests](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/FormingWorlds/ZEPHYRUS/badges/tests-total.json)](https://proteus-framework.org/testing)

The badges show the test coverage of the nightly run, the status of the pull request and nightly workflows, and the number of tests.

The suite checks that changes do not break existing behaviour. Tests marked `physics_invariant` check conservation laws, bounds and monotonicity (a value only rises or only falls). Tests marked `reference_pinned` compare the code with an analytical limit, a published result or an independent calculation. The [Validation](../Validation/escape.md) pages list them. A passing test shows that the code agrees with that reference, not that the reference describes every real planet.

## Tiers and checks

Every test carries one tier marker: `unit`, `smoke`, `integration` or `slow`. A test that is switched off carries `skip` instead. Pull requests run the `unit` and `smoke` tiers. The nightly workflow runs all four tiers with the MORS stellar tracks. Both workflows require at least 90 % coverage of the `zephyrus` package. Pull requests also check the tier markers (`tools/validate_test_structure.sh`) and the quality of the tests (`tools/check_test_quality.py`).

For the commands and the full test rules, see [Run tests](../How-to/run_tests.md).

## Badge system

`tests-total.json` sits at the root of the `badges` branch, in the format that shields.io reads. A separate branch keeps the generated file off `main`, where direct pushes need review. The `Refresh test count badges` workflow counts the tests again when the tests or the source change on `main`. The same file feeds the ZEPHYRUS row on the [PROTEUS testing dashboard](https://proteus-framework.org/testing).
