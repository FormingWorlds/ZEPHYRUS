# Installation

!!! note "PROTEUS users"
    The standard way of installing ZEPHYRUS is within the PROTEUS Framework, as described in the [PROTEUS installation guide](https://proteus-framework.org/PROTEUS/installation.html#9-install-submodules-as-editable). When installed as part of PROTEUS, ZEPHYRUS is set up automatically alongside all other modules. The standalone instructions below are only needed if you want to use ZEPHYRUS independently of PROTEUS.

!!! info "Prerequisites"
    - **Python** ≥ 3.12
    - **pip** (`python -m pip --version`)
    - **Git**: only needed for the developer install (`git --version`)
    - **Internet access**: required once to download the stellar evolution tracks used by MORS
    - *(Optional)* **Conda** or **venv** : recommended to isolate the installation

---

## Standard install

ZEPHYRUS is available on [PyPI](https://pypi.org/project/fwl-zephyrus/). Install it with:

```sh
pip install fwl-zephyrus
```

ZEPHYRUS takes the stellar fluxes at the planet's orbit, in W m$^{-2}$, as inputs. `zephyrus.dispatch`, `EL_escape` and `impact_loss` therefore need no data files.

The installation also installs [`fwl-mors`](https://pypi.org/project/fwl-mors/). The tutorials use it to get the luminosity of a star over time. To run them, download the stellar evolution tracks:

```sh
mors download all
```

To store the tracks in your own folder, first set `FWL_DATA` as described in [Changing the data directory](#changing-the-data-directory). Then continue with the [first run](../Tutorials/first_run.md) or [dispatching a regime](../Tutorials/dispatch.md) tutorial.

---

## Developer install

Use this route if you want to modify the source code or contribute to ZEPHYRUS.

### 1. Create an isolated environment (recommended)

=== "Conda"

    ```sh
    conda create -n zephyrus python=3.12 -y
    conda activate zephyrus
    ```

=== "venv"

    ```sh
    python -m venv .venv
    source .venv/bin/activate   # Windows: .venv\Scripts\activate
    ```

### 2. Clone the repository

```sh
git clone https://github.com/FormingWorlds/ZEPHYRUS.git
cd ZEPHYRUS
```

### 3. Install in editable mode

```sh
pip install -e ".[develop,docs]"
pre-commit install -f
```

This installs ZEPHYRUS in editable mode, so your edits take effect without a new installation. The `develop` extra adds the test tools and the `docs` extra adds the documentation tools (see [`pyproject.toml`](https://github.com/FormingWorlds/ZEPHYRUS/blob/main/pyproject.toml)). The second command installs a git hook that runs `ruff` before each commit. Next, see [Run tests](run_tests.md) and [Documentation development](documentation.md).

---

## Stellar evolution data

ZEPHYRUS relies on `fwl-mors` for the stellar XUV history, which in turn requires a set of pre-computed stellar evolution tracks. After installation, download them with:

```sh
mors download all
```

This fetches both the [Spada](https://zenodo.org/records/15729101) and [Baraffe](https://zenodo.org/records/15729114) track sets from two Zenodo records, with DataverseNL as the fallback if Zenodo does not serve a file. If you only need one set, you can download them individually:

```sh
mors download spada
mors download baraffe
```

### Data location

By default, MORS stores data according to the [XDG Base Directory specification](https://specifications.freedesktop.org/basedir-spec/latest/). To check where data will be stored on your system:

```sh
mors env
```

### Changing the data directory

Set the `FWL_DATA` environment variable before you run `mors download`, so that MORS writes and reads the tracks in that folder:

```sh
export FWL_DATA=/path/to/your/data
```

If you downloaded the tracks before you set it, run `mors download all` again. To make the setting permanent, add the line to your shell configuration file (`~/.zshrc` for zsh, `~/.bashrc` for bash) and reload it:

```sh
echo 'export FWL_DATA=/path/to/your/data' >> ~/.bashrc   # or ~/.zshrc
source ~/.bashrc                                         # or ~/.zshrc
```

---

## Verifying the installation

After installing, run the following to confirm everything works:

```python
from zephyrus.escape import EL_escape
from zephyrus.planets_parameters import Me, Re, Fxuv_earth_today

mdot = EL_escape(
    tidal_contribution=False,
    a=0.0, e=0.0,                  # unused when tidal_contribution=False
    Mp=Me, Ms=0.0,                 # Ms unused when tidal_contribution=False
    epsilon=0.15,
    Rp=Re, Rxuv=Re,
    Fxuv=Fxuv_earth_today,
)
print(f"Earth-like EL mass-loss rate: {mdot:.3e} kg/s")
```

This prints:

```text
Earth-like EL mass-loss rate: 1.423e+03 kg/s
```

This check runs `EL_escape` only and does not read the stellar tracks. If you downloaded them, `mors env` prints the data folder that MORS uses. If you run into any issues, feel free to [contact the developers](../Community/contact.md) or open an issue on [GitHub](https://github.com/FormingWorlds/ZEPHYRUS/issues).