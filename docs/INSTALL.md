[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | **Installation** | [About](./ABOUT.md)

[< Back to Home](./DOCS.md) | [Go to Quickstart >](./QUICKSTART.md)

# Installation

Install gbdraw from Bioconda, PyPI, or source to draw genome diagrams, or use it
in your browser. Learn which extra package adds command-line PNG and PDF export
and how to set up sequence searches.

Choose an installation route according to the version and interface you need:

| Method | Best for | Notes |
| --- | --- | --- |
| Hosted web app | Making a diagram without a local installation | Runs at [gbdraw.app](https://gbdraw.app/) in your browser. |
| Bioconda | Routine command-line use and reproducible environments | Recommended for most users. |
| PyPI | Installing a published version into an existing Python environment | Check [available packages](https://pypi.org/project/gbdraw/) before installing. |
| Source install | Developing or testing the current checkout | Uses `pip install -e ".[dev]"`. |

## 1. Hosted web app

To create a figure without installing `gbdraw`, open:

[https://gbdraw.app/](https://gbdraw.app/)

The hosted app is served by Cloudflare Workers with static assets at the `gbdraw.app`
custom domain. GitHub Pages is not used for deployment.

Pyodide and the main browser-side assets used by the hosted app are vendored and
self-hosted from the repository, so the web UI does not need to fetch those runtime
dependencies from third-party CDNs.

Uploaded genomic data is processed locally in the browser. The hosted deployment uses
Google Analytics 4 for aggregate page-usage metrics; gbdraw does not send uploaded
genome files or generated diagrams to Google Analytics.

The same UI can also be launched locally after installation with:

```bash
gbdraw gui
```

Local `gbdraw gui` analysis runs on your machine. Its packaged Web assets and
browser wheel have no hosted Google Analytics injection. Prepared local installs
include the browser runtime assets and GUI palette data needed for offline
analysis; obtaining the package and its dependencies initially requires network
access or a local package source. The interactive Gallery examples are hosted
separately at [gbdraw.app/gallery](https://gbdraw.app/gallery/) and are not bundled
into local installs.

## 2. Bioconda installation

Bioconda is the recommended local installation path for routine command-line use.
The command installs the version available on that channel. Channel availability
can differ from the source version or other package indexes.

```bash
mamba create -n gbdraw -c conda-forge -c bioconda gbdraw
conda activate gbdraw
gbdraw -h
```

The source conda recipe declares native `losat ==0.1.0` as a runtime
dependency. A gbdraw package built from that recipe installs lowercase
`bin/losat` into the same environment on `linux-64`, `osx-64`, and
`osx-arm64`; `--losat` comparisons select that executable automatically without
running `gbdraw setup-losat`. Check the published package metadata because the
recipe in this repository does not establish which gbdraw build is available
on the channel.

Optional: launch the local GUI:

```bash
gbdraw gui
```

## 3. PyPI installation

Check the [PyPI project](https://pypi.org/project/gbdraw/) for available versions.
The source version is `0.14.5`; a version is installable from PyPI only after it
appears there. If the project or desired version is unavailable, use a source
install below.

For a version available on PyPI, install in an activated environment using a
supported Python version (3.10, 3.11, 3.12, 3.13, or 3.14):

```bash
python -m pip install gbdraw
gbdraw -h
```

The PyPI package does not declare or bundle native LOSAT. Any `--losat` run on
the command line or in Python needs native LOSAT or NCBI BLAST+ on `PATH`;
install the pinned native release when you need it:

```bash
gbdraw setup-losat
```

Alternatively, place `losat` on `PATH` or pass an explicit executable path.

Use an isolated virtual environment rather than modifying the system Python installation.
An unpinned command selects the version available on PyPI, not an unpublished
candidate. For the release's notes, see the
[0.14.5 release notes](./RELEASE_NOTES_0.14.5.md), and for migration from 0.13
the [0.14.0 release notes](./RELEASE_NOTES_0.14.0.md).

## 4. Source installation for development

Use a source install when you want the current repository state, need to run tests, or plan to contribute.

```bash
git clone https://github.com/satoshikawato/gbdraw.git
cd gbdraw
python -m pip install -U pip
python -m pip install -e ".[dev]"
```

Verify the install:

```bash
python -m gbdraw.cli -h
pytest tests/ -v -m "not slow"
```

A source checkout contains no LOSAT binary. For `--losat` comparisons, run
`gbdraw setup-losat` once, or put `losat` or NCBI BLAST+ on `PATH`.

## Optional: non-SVG export support

SVG export works with the base install. PNG, PDF, EPS, and PS export require
CairoSVG. For a version available on PyPI:

```bash
python -m pip install "gbdraw[export]"
```

For an editable source checkout, use `python -m pip install -e ".[dev,export]"` instead.

CairoSVG also requires the cairo system library, which is installed separately
from the Python package. If export fails because CairoSVG is installed but the
cairo library could not be loaded, install it in the conda or mamba environment
that has gbdraw with `conda install -c conda-forge cairo`. On Debian and
Ubuntu, install the system package `libcairo2`.

## Supported and verified environments

The supported Python versions are 3.10, 3.11, 3.12, 3.13, and 3.14. Python 3.10
is deprecated: gbdraw 0.16.0 will need Python 3.11 or later
([Compatibility and deprecation](./REFERENCE/compatibility-and-deprecation.md#python-versions)).
Continuous
integration runs the test suite on Linux with each of them, and the web app's
browser tests use Chromium. Each release also installs its wheel into a clean
Linux environment, then draws a diagram and replays its Session with the
installed `gbdraw` command. Windows, macOS, and browsers other than Chromium
are not tested.

## Related commands

```bash
gbdraw circular --gbk genome.gb -o output -f svg
gbdraw linear --gbk genome1.gb genome2.gb -b comparison.out -o output -f svg
gbdraw gui
```

[< Back to Home](./DOCS.md) | [Go to Quickstart >](./QUICKSTART.md)

[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | **Installation** | [About](./ABOUT.md)
