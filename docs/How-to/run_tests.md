# Testing suite

[![codecov](https://img.shields.io/codecov/c/github/FormingWorlds/ZEPHYRUS?label=coverage&logo=codecov&color=brightgreen)](https://app.codecov.io/gh/FormingWorlds/ZEPHYRUS)
[![Unit Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/tests.yaml?branch=main&label=Unit%20Tests&color=brightgreen)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/tests.yaml)
[![Integration Tests](https://img.shields.io/github/actions/workflow/status/FormingWorlds/ZEPHYRUS/nightly.yml?branch=main&label=Integration%20Tests&color=brightgreen)](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/nightly.yml)
[![tests](https://img.shields.io/endpoint?url=https://proteus-framework.org/ZEPHYRUS/badges/tests-total.json)](https://proteus-framework.org/testing)

The suite catches changes of existing behaviour. It also compares the code with analytical limits and published results (see [Reference-pinned validation](#reference-pinned-validation)). A passing test shows that the code agrees with its reference, not that the reference describes every real planet.

This page describes the suite as a whole and how to run it.

## Test quality rules

Five layers enforce test rigour across the suite:

1. A four-marker tier scheme (`unit`, `smoke`, `integration`, `slow`) selects what runs in the PR gate versus the nightly.
2. Two validation markers (`physics_invariant`, `reference_pinned`) tag tests that carry physical meaning beyond pure code coverage.
3. A source-to-test mirroring rule pairs the physics source with a same-named test file.
4. An AST linter (`tools/check_test_quality.py`) rejects weak-test patterns on every PR.
5. A coverage gate held at the 90 % ceiling, enforced on every PR; a helper (`tools/update_coverage_threshold.py`, run manually) raises `fail_under` one-way toward that ceiling and never lets it drop.

Layers 1, 4, and 5 are blocking on PRs. Layers 2 and 3 are advisory: the linter reports gaps but does not fail the build.

## The four-marker tier scheme

Every test in the suite carries a tier marker, applied at module level (`pytestmark = [pytest.mark.X, pytest.mark.timeout(...)]`).

| Marker | What it tests | Per-test budget | CI surface |
|---|---|---|---|
| `unit` | Python logic: the closed-form mass-loss rate, the tidal factor, the radius-scaling branches, the MORS-flux hand-off with the stellar lookup mocked. No real MORS download. | < 100 ms | PR + nightly |
| `smoke` | Real dependency on a minimal input. | < 30 s | PR + nightly |
| `integration` | The real MORS-coupled escape: downloads the stellar-evolution tracks and runs the escape formula on them. | minutes | Nightly only |
| `slow` | Long parameter sweeps and convergence studies. | up to an hour | Nightly only |
| `skip` | Placeholder, deliberately disabled. | n/a | Never |

Tests without a tier marker are invisible to CI. The PR gate runs `pytest -m "(unit or smoke) and not skip"`; the nightly runs everything in `(unit or smoke or integration or slow) and not skip`.

## Module-level marker and timeout

Every test file declares its tier and its wall-time ceiling at module top:

```python
pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]
```

| Tier | Timeout |
|---|---|
| `unit` | 30 s |
| `smoke` | 60 s |
| `integration` | 300 s |
| `slow` | 3600 s |

The timeout is a defensive ceiling, not a target. A unit test that takes 25 s of wall time has either picked the wrong tier or has a leak somewhere; the ceiling catches future regressions that introduce a hang. Per-function markers such as `@pytest.mark.parametrize` add to the module-level marker and do not replace it. For this reason, a test in such a file cannot carry a second tier marker or `@pytest.mark.skip`. Put a test of another tier in a separate file.

## Physics-invariant tiering

Every physics source (the fourteen modules listed in `PHYSICS_SOURCES` of `tools/check_test_quality.py`, from `atomic_data.py` to `thermostat.py`) needs at least one test that asserts one of four invariant families. Stated for the energy-limited rate, they read:

- **Conservation**: the mass-loss rate equals the deposited XUV power divided by the gravitational binding energy per unit mass, up to the geometric and efficiency factors of the formula; in a coupled step the removed mass never exceeds the available atmospheric mass.
- **Positivity or boundedness**: the escape rate is non-negative for valid inputs. The tidal factor `K_tide` lies in `(0, 1)` when $\xi = R_\mathrm{Hill} / R > 1$, with $R = R_\mathrm{p}$ under `scaling=2` and $R_\mathrm{XUV}$ under `scaling=3`, rising toward 1 as the orbit widens, and the tidal branch raises `ValueError` for $\xi \le 1$. Radii, masses, and semi-major axis are strictly positive, and the XUV flux and efficiency are non-negative.
- **Monotonicity or symmetry**: the rate is linear in the XUV flux at fixed geometry; it scales as `1 / Mp`; it is larger with the tidal correction than without (`K_tide < 1`) for a close-in orbit; it is zero when the flux is zero.
- **Pinned numeric value with a discrimination guard**: a closed-form value pinned via `pytest.approx`, plus explicit assertions that a wrong exponent, a wrong scaling branch, a sign flip, or a unit slip would each differ from the correct value by more than the tolerance.

The two giant-impact laws in `collision.py` have their own checks. The impact parameter $b$ is 0 for a head-on and 1 for a grazing impact, and $v_\mathrm{esc}$ is the mutual escape speed of the two bodies.

- **Kegerreis et al. (2020)[^cite-kegerreis2020]**: the loss fraction stays in `[0, 1]` and is 1 for total erosion. It is zero at grazing impact and at zero contact speed, and never decreases with contact speed. The pinned values would fail for a wrong mass-ratio denominator, wrong exponents or a wrong gravitational constant.
- **Roche et al. (2026)[^cite-roche2026]**: the law splits the loss into a near-field part $X_\mathrm{NF}$ (close to the impact site) and a far-field part $X_\mathrm{FF}$. The loss fraction stays in `[0, 1]` and never decreases with contact speed inside the parameter range where the code evaluates the fit. Below $v_\mathrm{esc}$, $X_\mathrm{NF}$ keeps its value at $v_\mathrm{esc}$. At $b = 1$, $X_\mathrm{FF}$ equals its value at zero impact energy, $X_\mathrm{FF,zero}$. This value is 0 when the sum of the fit terms $\psi_1 + \psi_3$ is at or below 0. The code records it in `diagnostics['X_FF_zero_energy']` and flags it when it is above 0.

Tests that meet one or more of these are tagged `@pytest.mark.physics_invariant`. The marker is per-function, not module-level: an error-contract test (an unsupported `scaling` raising `ValueError`) does not carry it.

The physics sources in ZEPHYRUS are `atomic_data.py`, `boiloff.py`, `collision.py`, `diagnostics.py`, `diffusion.py`, `dispatcher.py`, `energy.py`, `fractionation.py`, `hydrodynamic.py`, `hydrostatic.py`, `knudsen.py`, `nozzle.py`, `profiles.py`, and `thermostat.py`. The utility sources (`__init__.py`, `composition.py`, `constants.py`, `escape.py`, which re-exports `EL_escape` from `hydrodynamic.py`, and `planets_parameters.py`) and the plotting module `plot.py` do not need `physics_invariant` or `reference_pinned` tests. Their tests must still pass the test-quality linter.

## Reference-pinned validation

Tests that pin behaviour against an external anchor are tagged `@pytest.mark.reference_pinned`. The anchor is one of a published benchmark, an analytical limit, or a cross-implementation check. Each physics source carries at least one such test, recorded on its own page of the Validation section of the reference (for example [`dispatcher`](../Validation/dispatcher.md)). The anchors of the energy-limited rate and the collision laws:

| Source | Anchor | Test |
|---|---|---|
| `escape.py` | Erkaev et al. (2007)[^cite-erkaev2007], Eq. (21): closed-form energy-limited rate for the default `scaling=2` radius term | `tests/test_escape.py::test_el_escape_scaling2_matches_erkaev2007_closed_form` |
| `escape.py` | Lehmer & Catling (2017)[^cite-lehmer2017], Eq. (1): closed-form rate for the `scaling=3` radius term | `tests/test_escape.py::test_el_escape_scaling3_matches_lehmer_catling_closed_form` |
| `collision.py` | Kegerreis et al. (2020)[^cite-kegerreis2020], Eq. (1): closed-form erosion fraction for identical twin bodies | `tests/test_collision.py::test_scaling_law_pins_the_kegerreis_closed_form` |
| `collision.py` | Kegerreis et al. (2020), Table 1 (body properties) and Table 2 (simulated loss fractions) | `tests/test_collision.py::test_scaling_law_reproduces_kegerreis_table2_simulations` |
| `collision.py` | Roche et al. (2026), Eqs. (4) to (11), Table C1-C3: 12 reference oracle rows from `scaling_law.csv` | `tests/test_collision.py::test_roche2026_oracle_reproduction` |
| `collision.py` | Roche et al. (2026), [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423): 8 reference oracle rows on 1 $M_\oplus$ targets through `impact_loss` | `tests/test_collision.py::test_roche2026_oracle_set_a_impact_loss` |
| `collision.py` | Roche et al. (2026), [Zenodo doi:10.5281/zenodo.23192423](https://doi.org/10.5281/zenodo.23192423): 4 reference oracle rows on 0.35 to 4.98 $M_\oplus$ targets through `impact_loss` | `tests/test_collision.py::test_roche2026_oracle_set_b_impact_loss` |
| `collision.py` | Roche et al. (2025)[^cite-roche2025], Eqs. (13) to (18): modified specific impact energy $Q'_\mathrm{R}$ | `tests/test_collision.py::test_roche2026_specific_impact_energy_calculation` |
| `collision.py` | Roche et al. (2026), Eq. (1): mutual escape speed $v_\mathrm{esc}$ using total target mass | `tests/test_collision.py::test_roche2026_mutual_escape_speed_calculation` |

Self-consistency checks for the Roche scaling law (such as the velocity floor property `test_roche2026_velocity_floor_property`, grazing continuity `test_roche2026_grazing_continuity_and_value`, and the Table D1 Moon-forming scenario regression pin `test_roche2026_table_d1_moon_forming_scenarios`) test implementation invariants and regression values computed by this code rather than external reference oracle rows.

The marker is not the same thing as physical correctness: a reference-pinned test certifies that this implementation reproduces that anchor; it does not certify that the anchor is the right physics for every planetary regime.

## Source-to-test mirroring

Each source module with executable content has a same-named companion in `tests/`:

| Source | Test |
|---|---|
| `src/zephyrus/atomic_data.py` | `tests/test_atomic_data.py` |
| `src/zephyrus/boiloff.py` | `tests/test_boiloff.py` |
| `src/zephyrus/collision.py` | `tests/test_collision.py` |
| `src/zephyrus/composition.py` | `tests/test_composition.py` |
| `src/zephyrus/constants.py` | `tests/test_constants.py` |
| `src/zephyrus/diagnostics.py` | `tests/test_diagnostics.py` |
| `src/zephyrus/diffusion.py` | `tests/test_diffusion.py` |
| `src/zephyrus/dispatcher.py` | `tests/test_dispatcher.py` |
| `src/zephyrus/energy.py` | `tests/test_energy.py` |
| `src/zephyrus/escape.py` | `tests/test_escape.py` |
| `src/zephyrus/fractionation.py` | `tests/test_fractionation.py` |
| `src/zephyrus/hydrodynamic.py` | `tests/test_hydrodynamic.py` |
| `src/zephyrus/hydrostatic.py` | `tests/test_hydrostatic.py` |
| `src/zephyrus/knudsen.py` | `tests/test_knudsen.py` |
| `src/zephyrus/nozzle.py` | `tests/test_nozzle.py` |
| `src/zephyrus/planets_parameters.py` | `tests/test_planets_parameters.py` |
| `src/zephyrus/plot.py` | `tests/test_plot.py` |
| `src/zephyrus/profiles.py` | `tests/test_profiles.py` |
| `src/zephyrus/thermostat.py` | `tests/test_thermostat.py` |

Cross-cutting and companion tests are the documented exception, not the rule:

- `tests/test_mors_coupling.py`: the MORS-to-escape flux hand-off with the stellar lookup mocked, so the coupling recipe runs in the fast unit tier without a download.
- `tests/test_earth.py`: an Earth-analogue regression that runs the real MORS lookup and the escape formula together. It carries the `integration` tier because it downloads the stellar-evolution tracks.
- `tests/test_escape_properties.py`: the Hypothesis-driven property sweeps for `escape.py`, kept in their own module so the `pytest.importorskip('hypothesis')` skip applies only to these tests and the closed-form pins in `tests/test_escape.py` still run when the develop-extra dependency is absent.
- `tests/test_energy_properties.py`: the same pattern for `energy.py`: no loss above the gas flow or above the power of star and interior, a budget that closes, and a limit that more power never lowers and more distance never raises.
- `tests/test_collision_properties.py`: the same pattern for `collision.py`: boundedness, speed monotonicity, angle monotonicity at equal densities, and the exact reduction of the interacting mass to the interacting volume.
- `tests/test_fractionation_ensembles.py`: randomised ensembles of the fractionation closure, in the smoke tier because they take seconds rather than milliseconds.
- `tests/test_examples.py`: the scripts under `examples/` and the numbers the documentation quotes from them, in the smoke tier.
- `tests/test_tutorial_track.py`: the tutorial step that needs the real stellar tracks, in the integration tier.
- `tests/test_nightly_workflow.py`: the data cache steps of `.github/workflows/nightly.yml`.

`__init__.py` sets the package version and re-exports `collision`, `dispatcher`, `escape`, `dispatch`, `DispatchSettings`, `EscapeInputs` and `EscapeResult`. It has no test file of its own.

## AST test-quality linter

`tools/check_test_quality.py` walks `tests/test_*.py` as an AST and enforces these rules:

| Rule | What it flags |
|---|---|
| `missing_module_pytestmark` | Test file with no module-level `pytestmark` (a tier marker is required). |
| `missing_docstring` | Test function with no docstring. |
| `single_assert` | Function with exactly one assertion (a single assert is rarely enough to discriminate the correct formula from plausible wrong ones). |
| `no_assertions` | Function with zero assertions. The linter counts `pytest.raises`, `pytest.warns`, `pytest.deprecated_call`, `pytest.fail`, `mock.assert_*` calls and `np.testing.assert_*` as one assertion each, and `match=` as one more. A test with only a bare `pytest.raises` block therefore breaks `single_assert`. |
| `weak_assert_*` | Standalone `assert result is not None`, `assert result > 0`, `assert len(result) > 0`, or `assert isinstance(...)` as the sole meaningful check. A weak assertion alongside a strong primary one (the sign guard in a discrimination pattern, for example) is not flagged. |
| `float_eq_literal` | `==` adjacent to a non-zero float literal in a test body (use `pytest.approx`). |
| `missing_importorskip` | An optional dependency (`hypothesis`) imported at module top without a preceding `pytest.importorskip('<name>')`. Without `importorskip`, test collection fails where the `develop` extra is not installed. |

The linter has two main modes:

- `python tools/check_test_quality.py --baseline` walks the suite and writes the per-rule violation counts to `tools/test_quality_baseline.json`. This is the floor. Regenerate it only after a deliberate reduction in violations.
- `python tools/check_test_quality.py --check` (CI mode) walks the suite and compares the counts with the baseline. It exits non-zero if the count of any rule, or the total, exceeds the baseline. It also fails if a `docs/Validation/` page names a `tests/test_*.py::test_*` function that does not exist.

The baseline ratchets one way. Override with `ZEPHYRUS_TEST_QUALITY_ALLOW_REGRESS=1` only when a new rule was added that surfaces pre-existing violations.

Two advisory modes report gaps without failing CI:

- `python tools/check_test_quality.py --reference-pinned-status`: lists physics sources whose test file has no `@pytest.mark.reference_pinned` test.
- `python tools/check_test_quality.py --physics-invariant-status`: lists physics-source tests that assert no invariant and are not tagged `@pytest.mark.physics_invariant`.

## Local commands

Install the test and linter tools first:

```console
pip install -e '.[develop]'
```

Then run the tiers you need:

```console
pytest -m unit                              # fast unit tests
pytest -m smoke                             # minimal-input dependency tests
pytest -m integration                       # real MORS-coupled escape
pytest -m slow                              # long-running validation (nightly tier)
pytest -m "(unit or smoke) and not skip"    # PR-gate selection
pytest -m "not skip"                        # everything that should ever run
```

The integration tier needs the stellar-evolution data downloaded once:

```console
export FWL_DATA=/path/to/your/data
mors download all
```

Coverage:

```console
pytest --cov=zephyrus --cov-report=term -m "not skip"
pytest --cov=zephyrus --cov-report=html -m "not skip"   # htmlcov/
```

Lint and structure:

```console
bash tools/validate_test_structure.sh         # one tier or skip marker per test
python tools/check_test_quality.py --check     # AST linter against baseline
python tools/check_test_quality.py --reference-pinned-status
python tools/check_test_quality.py --physics-invariant-status
```

## Public-facing badges versus internal taxonomy

Public-facing badges (README, project website) collapse `smoke + integration + slow` into a single `Integration Tests` category, because a four-way taxonomy is confusing to non-developer readers. The four-marker internal scheme remains for CI granularity: the PR gate runs `(unit or smoke)`, the nightly runs everything, and the test-count badges fetch the JSON files written into the documentation site during the docs deploy.

## Badge system

The documentation deploy (`.github/workflows/docs.yaml`) regenerates three JSON files, `tests-{total,unit,integration}.json`, from `pytest --collect-only` and writes them into the published site under `badges/`. Shields.io fetches them live via the endpoint URL embedded in the test-count badge. The counts refresh on every documentation build, so they track the suite without running it.

## Coverage gates

Two gates are declared in `pyproject.toml`:

| Gate | Tests included | Threshold key | Where it runs |
|---|---|---|---|
| Fast | `unit + smoke` | `[tool.zephyrus.coverage_fast].fail_under` | PR `Run unit + smoke tests` step |
| Full | `unit + smoke + integration + slow` | `[tool.coverage.report].fail_under` | Nightly `Run full suite with coverage` step |

Both gates sit at the 90 % ceiling. The `tools/update_coverage_threshold.py` helper (run manually) raises `fail_under` one-way toward the ceiling and never lets it drop; `ECOSYSTEM_CEILING = 90.0` caps it, and neither gate may be manually decreased. ZEPHYRUS has no compiled dependencies, so the unit and smoke tier already covers the whole package, which is why both gates are already at the ceiling. The PR gate has a pre-flight step that fetches the base branch's `pyproject.toml` and rejects any PR that drops `[tool.coverage.report].fail_under` below `min(base, 90.0)`.

### What the gate measures

The coverage source is the package, `source = ["zephyrus"]`, so `examples/` sits outside both gates, as in PROTEUS and every other submodule.

The example script is tested another way. The dispatcher tutorial includes each section of `examples/demo_dispatcher/demo_dispatcher.py` verbatim, and `tests/test_examples.py` checks that the page includes every section once and in order, runs the sections in that order, and compares what each prints with the output the page quotes (text exactly, floats to a relative $10^{-12}$). The stellar-history step needs the MORS tracks, so `tests/test_tutorial_track.py` checks it in the integration tier.

## PR validation pipeline

`.github/workflows/tests.yaml` runs on every push and pull request to `main`, and on manual `workflow_dispatch`. Draft PRs run only `ubuntu-latest` with Python 3.12; non-draft events run the full matrix (`ubuntu-latest`, `macos-latest` x Python 3.12). The step sequence:

1. **Validate test structure** (`bash tools/validate_test_structure.sh`): rejects a test without a tier or `skip` marker (on the function, class or module), with more than one tier marker, or with both a tier marker and `skip`.
2. **Run test-quality lint** (`python tools/check_test_quality.py --check`): blocking; rejects regression against `tools/test_quality_baseline.json`.
3. **Check agent instruction files** (`python tools/agents/check_agents_md.py`): checks `AGENTS.md`, `tests/AGENTS.md` and their `CLAUDE.md` files, which hold instructions for coding agents.
4. **Pre-flight fail_under ratchet check**: rejects any PR that drops `[tool.coverage.report].fail_under` below `min(base, 90.0)`.
5. **Run unit + smoke tests**: `pytest -m "(unit or smoke) and not skip" --cov=zephyrus --cov-fail-under=${FAST_FAIL_UNDER}`, where `FAST_FAIL_UNDER` is read live from `[tool.zephyrus.coverage_fast].fail_under`.

Steps 1 to 4 run only on `ubuntu-latest` with Python 3.12, to avoid repeated runs. Step 5 runs on the full matrix.

Nightly (`.github/workflows/nightly.yml`) runs the full suite, uploads coverage to Codecov, and enforces `--cov-fail-under=90`.

## Canonical specification

The repository-wide rules that every PROTEUS-ecosystem submodule follows are at [proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/](https://proteus-framework.org/PROTEUS/Explanations/ecosystem_testing_standard/).

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).

[^cite-lehmer2017]: O. R. Lehmer, D. C. Catling, *[Rocky Worlds Limited to ∼1.8 Earth Radii by Atmospheric Escape during a Star’s Extreme UV Saturation](https://doi.org/10.3847/1538-4357/aa8137)*, The Astrophysical Journal, 845, 130, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...845..130L/abstract).

[^cite-kegerreis2020]: J. A. Kegerreis, V. R. Eke, D. C. Catling, R. J. Massey, L. F. A. Teodoro, K. J. Zahnle, *[Atmospheric Erosion by Giant Impacts onto Terrestrial Planets: A Scaling Law for any Speed, Angle, Mass, and Density](https://doi.org/10.3847/2041-8213/abb5fb)*, The Astrophysical Journal Letters, 901, L31, 2020. [SciX](https://scixplorer.org/abs/2020ApJ...901L..31K/abstract).
[^cite-roche2026]: M. J. Roche, S. J. Lock, P. J. Carter, Z. M. Leinhardt, *[Giant Impacts Preferentially Remove Low-mass Atmospheres: A Generalised Scaling Law for Impact-driven Atmospheric Loss](https://doi.org/10.3847/2041-8213/aeb26a)*, The Astrophysical Journal Letters, 1011, L52, 2026. [SciX](https://scixplorer.org/abs/2026ApJ..1011L..52R/abstract). Dataset: [Zenodo](https://doi.org/10.5281/zenodo.23192423).
[^cite-roche2025]: M. J. Roche, S. J. Lock, J. Dou, P. J. Carter, J. A. Kegerreis, Z. M. Leinhardt, *[Atmospheric Loss during Giant Impacts: Mechanisms and Scaling of Near- and Far-field Loss](https://doi.org/10.3847/PSJ/add929)*, The Planetary Science Journal, 6, 149, 2025. [SciX](https://scixplorer.org/abs/2025PSJ.....6..149R/abstract).
