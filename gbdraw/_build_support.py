"""Build-time helpers: package data, the browser wheel and the Pyodide asset config."""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import zipfile
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import ModuleType
from typing import NamedTuple


REPO_ROOT = Path(__file__).resolve().parents[1]
PYPROJECT_PATH = REPO_ROOT / "pyproject.toml"
WEB_ROOT = Path(__file__).resolve().parent / "web"
CONFIG_PATH = WEB_ROOT / "js" / "config.js"

BROWSER_WHEEL_BUILD_ENV = "GBDRAW_BUILDING_BROWSER_WHEEL"

_PROJECT_VERSION_RE = re.compile(r'^version\s*=\s*"([^"]+)"\s*$', re.MULTILINE)
_WHEEL_NAME_RE = re.compile(r'^(export const GBDRAW_WHEEL_NAME\s*=\s*")[^"]+(";\s*)$', re.MULTILINE)
_WHEEL_CACHE_BUST_RE = re.compile(
    r'^(export const GBDRAW_WHEEL_CACHE_BUST\s*=\s*)(?:null|"[^"]*")(;\s*)$', re.MULTILINE
)
# The file name suffix of the browser wheel's sidecar (write_runtime_inputs_digest).
RUNTIME_INPUTS_SIDECAR_SUFFIX = ".inputs.json"
# Hex digits of the wheel's SHA-256 that the hosted bundle puts in the wheel URL.
_WHEEL_CACHE_BUST_DIGITS = 16

_PYTHON_RUNTIME_PACKAGE_DATA = [
    "data/color_palettes.toml",
    "data/color_tables/*.tsv",
    "data/config.toml",
    "data/losat-release.json",
    "data/mode-slice-defaults.json",
    "data/*.ttf",
    "web/js/services/standalone-interactivity-assets.js",
]

_WEB_APP_PACKAGE_DATA = [
    "web/index.html",
    "web/css/tailwind.css",
    "web/open-source-notices.html",
    "web/gallery/palettes/palettes.json",
    "web/assets/*.ico",
    "web/assets/*.png",
    "web/assets/*.svg",
    "web/js/*.js",
    "web/js/app/*.js",
    "web/js/app/*/*.js",
    "web/js/contracts/*.js",
    "web/js/workers/*.js",
    "web/js/services/*.js",
    "web/js/services/*/*.js",
    "web/js/utils/*.js",
    "web/js/utils/*/*.js",
    "web/tutorial-data/*.json",
    "web/tutorial-data/*/*.bed",
    "web/tutorial-data/*/*.bedgraph",
    "web/tutorial-data/*/*.fna",
    "web/tutorial-data/*/*.gb",
    "web/tutorial-data/*/*.gbk",
    "web/tutorial-data/*/*.gff3",
    "web/tutorial-data/*/*.tsv",
    "web/vendor/fonts/*.ttf",
    "web/vendor/*/*.css",
    "web/vendor/*/*.js",
    "web/vendor/*/*.json",
    "web/vendor/*/*.svg",
    "web/vendor/*/*.ttf",
    "web/vendor/*/*.whl",
    "web/vendor/*/*.woff",
    "web/vendor/*/*.woff2",
    "web/vendor/*/*/*.css",
    "web/vendor/*/*/*.js",
    "web/vendor/*/*/*.json",
    "web/vendor/*/*/*.mjs",
    "web/vendor/*/*/*.svg",
    "web/vendor/*/*/*.ttf",
    "web/vendor/*/*/*.whl",
    "web/vendor/*/*/*.woff",
    "web/vendor/*/*/*.woff2",
    "web/vendor/*/*/*.zip",
    "web/vendor/*/*/*.wasm",
    "web/vendor/*/*/*/*.js",
    "web/vendor/*/*/*/*.json",
    "web/vendor/*/*/*/*.mjs",
    "web/vendor/*/*/*/*.whl",
    "web/vendor/*/*/*/*.zip",
    "web/vendor/*/*/*/*.wasm",
    "web/wasm/*/*.json",
    "web/wasm/*/*.md",
    "web/wasm/*/*.wasm",
]

BROWSER_WHEEL_MAX_BYTES = 20 * 1024 * 1024

_BROWSER_WHEEL_FORBIDDEN_PREFIXES = (
    "gbdraw/bin/",
    "gbdraw/web/assets/",
    "gbdraw/web/css/",
    "gbdraw/web/gallery/",
    "gbdraw/web/js/",
    "gbdraw/web/tutorial-data/",
    "gbdraw/web/vendor/",
    "gbdraw/web/wasm/",
)

_BROWSER_WHEEL_FORBIDDEN_FILES = {
    "gbdraw/web/index.html",
    "gbdraw/web/open-source-notices.html",
}

_BROWSER_WHEEL_ALLOWED_FILES = {
    "gbdraw/web/js/services/standalone-interactivity-assets.js",
}


def is_browser_wheel_build() -> bool:
    return os.environ.get(BROWSER_WHEEL_BUILD_ENV) == "1"


def get_package_data_patterns(*, include_browser_wheel: bool) -> list[str]:
    patterns = list(_PYTHON_RUNTIME_PACKAGE_DATA)
    if not is_browser_wheel_build():
        patterns.extend(_WEB_APP_PACKAGE_DATA)
    if include_browser_wheel and not is_browser_wheel_build():
        wheel_name = expected_browser_wheel_name()
        patterns[3:3] = [f"web/{wheel_name}", f"web/{wheel_name}{RUNTIME_INPUTS_SIDECAR_SUFFIX}"]
    return patterns


def get_excluded_package_data_patterns(*, include_browser_wheel: bool) -> list[str]:
    excluded = ["bin/*/*"]
    if not include_browser_wheel:
        excluded.extend(["web/*.whl", f"web/*.whl{RUNTIME_INPUTS_SIDECAR_SUFFIX}"])
    return excluded


def read_project_version() -> str:
    pyproject_text = PYPROJECT_PATH.read_text(encoding="utf-8")
    match = _PROJECT_VERSION_RE.search(pyproject_text)
    if match is None:
        raise RuntimeError(f"Could not determine project version from {PYPROJECT_PATH}")
    return match.group(1)


def expected_browser_wheel_name(version: str | None = None) -> str:
    if version is None:
        version = read_project_version()
    return f"gbdraw-{version}-py3-none-any.whl"


def read_browser_wheel_name_from_config() -> str:
    config_text = CONFIG_PATH.read_text(encoding="utf-8")
    match = _WHEEL_NAME_RE.search(config_text)
    if match is None:
        raise RuntimeError(f"Could not determine GBDRAW_WHEEL_NAME from {CONFIG_PATH}")
    _, value = match.group(0).split("=", 1)
    return value.strip().strip(";").strip().strip('"').strip("'")


def browser_wheel_cache_bust_token(wheel_path: Path) -> str:
    """The `?v=` token of the served gbdraw wheel: its content hash.

    A new wheel always gets a new URL, so no HTTP cache serves an older one.
    The hash is the one write_runtime_inputs_digest wrote next to the wheel.
    """
    return read_runtime_inputs(wheel_path).wheel_sha256[:_WHEEL_CACHE_BUST_DIGITS]


class RuntimeInputs(NamedTuple):
    """The sidecar of the gbdraw browser wheel (`<wheel name>.inputs.json`)."""

    wheel_sha256: str
    """SHA-256 of the gbdraw wheel."""
    runtime_inputs: str
    """runtime_inputs_digest of runtime_input_files: what a diagram Worker's runtime is made from."""


def runtime_inputs_sidecar_path(wheel_path: Path) -> Path:
    """Where write_runtime_inputs_digest writes the sidecar of `wheel_path`; the Worker fetches it."""
    return wheel_path.with_name(f"{wheel_path.name}{RUNTIME_INPUTS_SIDECAR_SUFFIX}")


def runtime_input_files(wheel_path: Path) -> list[tuple[str, Path]]:
    """Every file a diagram Worker's runtime is made from, by name, in a fixed order.

    The vendored Pyodide folder (its loader files and the distribution wheels it
    loads by name), the dependency wheels and the gbdraw wheel `wheel_path`.
    """
    web_assets = _load_web_assets_module()
    web_root: Path = web_assets.WEB_ROOT
    runtime_dir: Path = web_assets.PYODIDE_RUNTIME_DIR
    local_wheels: tuple[Path, ...] = web_assets.PYODIDE_LOCAL_WHEELS
    return [
        *((path.relative_to(web_root).as_posix(), path) for path in sorted(runtime_dir.rglob("*")) if path.is_file()),
        *((path.as_posix(), web_root / path) for path in local_wheels),
        (wheel_path.name, wheel_path),
    ]


def runtime_inputs_digest(files: list[tuple[str, Path]]) -> str:
    """SHA-256 over each file's name, length and bytes, in the order given."""
    digest = hashlib.sha256()
    for name, path in files:
        data = path.read_bytes()
        digest.update(f"{json.dumps([name, len(data)])}\n".encode())
        digest.update(data)
    return digest.hexdigest()


def write_runtime_inputs_digest(wheel_path: Path) -> Path:
    """Write the sidecar of the prepared gbdraw wheel `wheel_path` and return its path.

    The Worker's Pyodide snapshot key (js/workers/pyodide-snapshot.js) reads
    `runtimeInputs`, so a kept snapshot restores only into the runtime it was
    made from; the hosted bundle's wheel token reads `wheelSha256`.
    """
    sidecar = runtime_inputs_sidecar_path(wheel_path)
    payload = {
        "wheelSha256": hashlib.sha256(wheel_path.read_bytes()).hexdigest(),
        "runtimeInputs": runtime_inputs_digest(runtime_input_files(wheel_path)),
    }
    sidecar.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")
    return sidecar


def read_runtime_inputs(wheel_path: Path) -> RuntimeInputs:
    """The sidecar of `wheel_path`; it must name the wheel's bytes."""
    sidecar = runtime_inputs_sidecar_path(wheel_path)
    if not sidecar.exists():
        raise FileNotFoundError(f"Missing {sidecar.name}. Run `python tools/prepare_browser_wheel.py`.")
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    inputs = RuntimeInputs(wheel_sha256=str(payload["wheelSha256"]), runtime_inputs=str(payload["runtimeInputs"]))
    if inputs.wheel_sha256 != hashlib.sha256(wheel_path.read_bytes()).hexdigest():
        raise RuntimeError(f"{sidecar.name} names other wheel bytes. Run `python tools/prepare_browser_wheel.py`.")
    return inputs


def write_wheel_cache_bust(config_path: Path, token: str) -> None:
    """Write `token` as GBDRAW_WHEEL_CACHE_BUST into a bundle's copy of config.js."""
    config_text = config_path.read_text(encoding="utf-8")
    updated_text, replacements = _WHEEL_CACHE_BUST_RE.subn(
        lambda match: f'{match.group(1)}"{token}"{match.group(2)}',
        config_text,
        count=1,
    )
    if replacements != 1:
        raise RuntimeError(f"Could not update GBDRAW_WHEEL_CACHE_BUST in {config_path}")
    config_path.write_text(updated_text, encoding="utf-8")


def _load_web_assets_module() -> ModuleType:
    # By path, as setup.py loads this module: a build need not import `gbdraw`.
    path = Path(__file__).resolve().parent / "_web_assets.py"
    spec = spec_from_file_location("gbdraw_build_web_assets", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load the web asset manifest from {path}")
    module = module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def pyodide_runtime_dir() -> Path:
    """The vendored Pyodide directory that gbdraw/_web_assets.py names."""
    runtime_dir: Path = _load_web_assets_module().PYODIDE_RUNTIME_DIR
    return runtime_dir


def pyodide_asset_config_values() -> dict[str, str | list[str]]:
    """The config.js values that this module and gbdraw/_web_assets.py own, by constant name."""
    web_assets = _load_web_assets_module()

    def url(path: Path) -> str:
        return f"./{path.as_posix()}"

    return {
        "RUNTIME_INPUTS_SIDECAR_SUFFIX": RUNTIME_INPUTS_SIDECAR_SUFFIX,
        "PYODIDE_INDEX_URL": f"{url(web_assets.PYODIDE_RUNTIME_DIR.relative_to(web_assets.WEB_ROOT))}/",
        "PYODIDE_RUNTIME_FILES": list(web_assets.PYODIDE_LOADER_FILES),
        "PYODIDE_LOCAL_WHEELS": [url(path) for path in web_assets.PYODIDE_LOCAL_WHEELS],
        "PYODIDE_RUNTIME_WHEELS": [url(path) for path in web_assets.PYODIDE_RUNTIME_WHEELS],
    }


def render_pyodide_asset_config(config_text: str) -> str:
    """`config_text` with each value of pyodide_asset_config_values written in."""
    for name, value in pyodide_asset_config_values().items():
        pattern = re.compile(rf"^(export const {name} = ).*?(;)$", re.MULTILINE | re.DOTALL)
        config_text, replacements = pattern.subn(
            lambda match: f"{match.group(1)}{json.dumps(value, indent=2)}{match.group(2)}",
            config_text,
            count=1,
        )
        if replacements != 1:
            raise RuntimeError(f"Could not update {name} in {CONFIG_PATH}")
    return config_text


def update_browser_wheel_config(*, wheel_name: str) -> None:
    """Write GBDRAW_WHEEL_NAME and the values of pyodide_asset_config_values into config.js."""
    config_text = CONFIG_PATH.read_text(encoding="utf-8")
    updated_text, replacements = _WHEEL_NAME_RE.subn(
        lambda match: f'{match.group(1)}{wheel_name}{match.group(2)}',
        config_text,
        count=1,
    )
    if replacements != 1:
        raise RuntimeError(f"Could not update GBDRAW_WHEEL_NAME in {CONFIG_PATH}")
    updated_text = render_pyodide_asset_config(updated_text)
    if updated_text != config_text:
        CONFIG_PATH.write_text(updated_text, encoding="utf-8")


def refresh_open_source_notices() -> None:
    generator_path = REPO_ROOT / "tools" / "generate_open_source_notices.py"
    spec = spec_from_file_location("gbdraw_generate_open_source_notices", generator_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load open source notices generator from {generator_path}")

    module = module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    module.write_open_source_notices()


def inspect_browser_wheel_payload(path: Path) -> None:
    if path.stat().st_size > BROWSER_WHEEL_MAX_BYTES:
        raise RuntimeError(
            f"Browser wheel {path.relative_to(REPO_ROOT)} is too large: "
            f"{path.stat().st_size} bytes, expected at most {BROWSER_WHEEL_MAX_BYTES}. "
            "Run `python tools/prepare_browser_wheel.py`."
        )

    with zipfile.ZipFile(path) as zf:
        names = set(zf.namelist())

    forbidden = sorted(
        name
        for name in names
        if name in _BROWSER_WHEEL_FORBIDDEN_FILES
        or (
            name not in _BROWSER_WHEEL_ALLOWED_FILES
            and any(name.startswith(prefix) for prefix in _BROWSER_WHEEL_FORBIDDEN_PREFIXES)
        )
        or (name.startswith("gbdraw/web/gbdraw-") and name.endswith(".whl"))
    )
    if forbidden:
        preview = "\n".join(forbidden[:20])
        if len(forbidden) > 20:
            preview += f"\n... and {len(forbidden) - 20} more"
        raise RuntimeError(
            "Browser wheel contains hosted web assets that should remain outside the "
            "Pyodide runtime wheel:\n"
            f"{preview}\n"
            "Run `python tools/prepare_browser_wheel.py`."
        )

    required = {
        "gbdraw/data/color_palettes.toml",
        "gbdraw/data/config.toml",
        "gbdraw/web/js/services/standalone-interactivity-assets.js",
    }
    missing = sorted(required - names)
    if missing:
        raise RuntimeError(
            "Browser wheel is missing required Python runtime package data:\n"
            + "\n".join(missing)
            + "\nRun `python tools/prepare_browser_wheel.py`."
        )


def validate_browser_wheel_prepared() -> Path:
    expected_name = expected_browser_wheel_name()
    expected_path = WEB_ROOT / expected_name
    existing_wheels = sorted(WEB_ROOT.glob("gbdraw-*.whl"))

    if not expected_path.exists():
        raise FileNotFoundError(
            f"Missing browser wheel {expected_path.relative_to(REPO_ROOT)}. "
            "Run `python tools/prepare_browser_wheel.py`."
        )

    unexpected_wheels = [path.name for path in existing_wheels if path.name != expected_name]
    if unexpected_wheels:
        raise RuntimeError(
            "Unexpected browser wheel files in gbdraw/web: "
            f"{', '.join(unexpected_wheels)}. Run `python tools/prepare_browser_wheel.py` to refresh them."
        )

    configured_name = read_browser_wheel_name_from_config()
    if configured_name != expected_name:
        raise RuntimeError(
            f"gbdraw/web/js/config.js points to {configured_name}, expected {expected_name}. "
            "Run `python tools/prepare_browser_wheel.py`."
        )

    inspect_browser_wheel_payload(expected_path)
    read_runtime_inputs(expected_path)
    return expected_path
