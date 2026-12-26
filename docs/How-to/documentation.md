# Documentation development

This page explains how to build, preview, and extend the ZEPHYRUS documentation locally.

## Overview

ZEPHYRUS' documentation is written in [Markdown](https://www.markdownguide.org/basic-syntax/) and generated using [Zensical](https://zensical.org/docs/get-started/).

Zensical is fully compatible with the project's `mkdocs.yml` configuration, which is used for the documentation build process and site structure.

The documentation source files live in the `docs/` directory of the repository.

## Local development

To build and preview the documentation locally, install the documentation dependencies and start the development server:

```console
pip install -e '.[docs]'
zensical serve
```

This command builds the documentation and starts a local server that shows your changes as you edit. To build the site once into `site/` without a server, as the documentation workflow does, run:

```console
zensical build --clean
```

Once the server is running, open the URL shown in your terminal in a browser. In most cases, it will look similar to:

```console
http://127.0.0.1:8000
```

!!! note "Using a different port"
    If port 8000 is already busy, serve the documentation on a different port:

    ```console
    zensical serve -a localhost:8001
    ```

!!! note "SSH connection"
    If you are connected to a remote server via SSH, for example on the Habrok, Snellius, or Kapteyn cluster, you may need to create an additional SSH tunnel. On your **local machine**, run:

    ```console
    ssh -L 4000:localhost:8000 account@server
    ```

    Then open `http://localhost:4000` in your browser.

## Documentation structure

Documentation source files are in the [`docs`](https://github.com/FormingWorlds/ZEPHYRUS/tree/main/docs) directory and mostly follow the [Diátaxis](https://diataxis.fr/) framework, with four kinds of page:

- **Tutorials**: step-by-step lessons for new users, such as a first escape calculation.
- **How-to guides**: instructions for one task, such as installation, troubleshooting, running tests or building the documentation.
- **Explanations**: the ideas behind the model, such as the escape regimes, the coupling to PROTEUS and the limitations.
- **Reference**: pages to look things up, such as model parameters, dispatch results, the API reference and the validation cases.

Each page has one purpose. Before you add a page, decide which of these four kinds it is.

## Layout of the `docs/` directory

Within the `docs/` directory, documentation pages are generally organised according to the categories above. In addition, several extra directories contain assets and project-level documentation material.

The current `docs/` folder structure is shown below:

```text
.
├── assets                  # Images, diagrams and logos
├── CODE_OF_CONDUCT.md      # Includes the code of conduct of the repository root
├── Community               # Contact, contributing, code of conduct
├── CONTRIBUTING.md         # Link to Community/CONTRIBUTING.md
├── Explanations            # Explanation pages such as a model overview
│   └── regimes             # One page for each escape regime topic
├── getting_started.md      # Getting started page with quicklinks
├── How-to                  # How-to guides such as this one
├── index.md                # Landing page (home)
├── javascripts             # Scripts for header links and Mermaid diagrams
├── overrides               # HTML overrides of the theme
├── proteus_framework.md    # Overview of PROTEUS and links to other modules
├── Reference               # Parameters, results and API reference
│   └── api                 # One API page per module
├── stylesheets             # CSS overrides and fonts
│   └── fonts               # Font files served with the site
├── Tutorials               # ZEPHYRUS tutorials
└── Validation              # Physics validation pages, one per module
```

## Adding a new page

When adding a new documentation page:

1. Create the Markdown file in the appropriate location under `docs/`.
2. Add the page to the navigation in `mkdocs.yml` under the `nav` section.
3. Start the local preview with `zensical serve`. If the preview is already open, saving `mkdocs.yml` should refresh the page (check this in the terminal).
4. Check that the page renders correctly and appears in the expected place in the navigation.
5. Verify that internal links, images, and code blocks display correctly.
6. If you changed the dispatcher tutorial, the dispatch results, the regimes overview or a validation page, run the checks that read them:

    ```console
    pip install -e '.[develop,docs]'
    pytest tests/test_examples.py tests/test_dispatcher.py
    python tools/check_test_quality.py --check
    ```

    The first two files compare the tutorial with the example script and some tables with the code. The last command checks that every test named on a validation page exists.

For example, a page stored at `docs/Tutorials/model_superearth.md` might be added to `mkdocs.yml` like this:

```yaml
nav:
  - Tutorials:
    - Simulate a super-Earth: Tutorials/model_superearth.md

```

!!! info "Documentation files are relative to `docs/` directory"
    Zensical looks for documentation files relative to the `docs/` directory. In `mkdocs.yml`, add files like this: `Tutorials/model_superearth.md` and not like this: `docs/Tutorials/model_superearth.md`.