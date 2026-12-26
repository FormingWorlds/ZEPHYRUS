# Contributing guidelines

## Submitting changes

1. Create a branch from `main` for your change.
2. Add or update the tests and the documentation for any changed behaviour.
3. Open a pull request against `main` and complete the checklist of the pull request template. Follow the [PROTEUS contributing guidelines](https://proteus-framework.org/PROTEUS/Community/CONTRIBUTING.html).

## Development

### Building the documentation

The documentation is written in [markdown](https://www.markdownguide.org/basic-syntax/), and uses [Zensical](https://www.zensical.org/) to generate the pages.

To build the documentation for yourself:

```console
pip install -e '.[docs]'
zensical serve
```

You can find the documentation source in the [docs](https://github.com/FormingWorlds/ZEPHYRUS/tree/main/docs) directory.
If you are adding new pages, make sure to update the listing in the [`mkdocs.yml`](https://github.com/FormingWorlds/ZEPHYRUS/blob/main/mkdocs.yml) under the `nav` entry.

The documentation is hosted on [PROTEUS Framework](https://proteus-framework.org/ZEPHYRUS/).

### Running tests

ZEPHYRUS uses [pytest](https://docs.pytest.org/en/latest/) to run the tests. Install the development dependencies, then run the two fast test tiers that pull requests run:

```console
pip install -e '.[develop]'
pytest -m "(unit or smoke) and not skip"
```

The `integration` tier needs the MORS stellar evolution tracks. Download them once, then run all tiers:

```console
mors download all
pytest -m "not skip"
```

Before you open a pull request, check the coverage (at least 90 %) and run the other checks of the pull request workflow:

```console
pytest -m "(unit or smoke) and not skip" --cov=zephyrus --cov-report=term --cov-report=html --cov-fail-under=90
bash tools/validate_test_structure.sh
python tools/check_test_quality.py --check
python tools/agents/check_agents_md.py
```

The HTML coverage report is in `htmlcov/`. To run the `ruff` linter before each commit, install the git hook once with `pre-commit install -f`. The [testing guide](https://proteus-framework.org/ZEPHYRUS/How-to/run_tests.html) explains the test tiers and rules.

### Making a release

The versioning scheme is [CalVer](https://calver.org/).

1. Check that `pyproject.toml` lists all dependencies, that all changes are on `main` and that the tests pass there.
2. Create a [release](https://github.com/FormingWorlds/ZEPHYRUS/releases) from `main` with a new tag of the form `YY.MM.DD`, for example `26.07.10`, without a leading `v`. `setuptools-scm` reads the package version from this tag, so no file needs a version change.
3. Publishing the release starts [this workflow](https://github.com/FormingWorlds/ZEPHYRUS/actions/workflows/publish.yaml), which builds the package and uploads [`fwl-zephyrus` to PyPI](https://pypi.org/project/fwl-zephyrus/).
