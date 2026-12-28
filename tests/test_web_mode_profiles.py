from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from gbdraw.legend.table import pairwise_identity_legend_from_comparisons


REPO_ROOT = Path(__file__).resolve().parents[1]
WEB_ROOT = REPO_ROOT / "gbdraw" / "web"


# The `browser` marker puts this test in the jobs a Web-only pull request runs.
@pytest.mark.browser
def test_generated_web_mode_profiles_match_python_source() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "tools/generate_mode_profiles.py",
            "--check",
        ],
        cwd=REPO_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_web_mode_profile_consumers_use_mode_specific_defaults() -> None:
    state_source = (WEB_ROOT / "js" / "state.js").read_text(encoding="utf-8")
    contract_source = (
        WEB_ROOT / "js" / "services" / "session-active-config-contract.js"
    ).read_text(encoding="utf-8")
    reset_source = (WEB_ROOT / "js" / "services" / "reset.js").read_text(
        encoding="utf-8"
    )
    run_source = (WEB_ROOT / "js" / "app" / "run-analysis.js").read_text(
        encoding="utf-8"
    )
    candidate_source = (WEB_ROOT / "js" / "app" / "candidate-render.js").read_text(
        encoding="utf-8"
    )
    request_source = (WEB_ROOT / "js" / "services" / "session-request.js").read_text(
        encoding="utf-8"
    )
    sanitization_source = (
        WEB_ROOT / "js" / "services" / "svg-sanitization.js"
    ).read_text(encoding="utf-8")

    assert "createDefaultAdv = (mode = 'circular')" in contract_source
    assert "...comparisonStateForMode(mode)" in contract_source
    assert "features: [...MODE_DEFAULT_FEATURE_TYPES]" in contract_source
    assert "trackDefaultsForMode('circular')" in contract_source
    assert "trackDefaultsForMode('linear')" in contract_source
    assert "managedAdvStateForMode(mode).axis_stroke_color" in contract_source
    assert "'data-gbdraw-role'" in sanitization_source
    assert "'data-gbdraw-orientation'" in sanitization_source
    # Each mode's drawing resets to its own mode's defaults (PR-1: one drawing
    # per mode, so no profile swaps values on a mode switch): its settings
    # slice installs the defaults of the drawing's mode.
    assert "adv: createDefaultAdv(drawingMode)" in state_source
    assert "SETTINGS_SLICE.reset(drawing.slices.settings)" in reset_source
    assert "modeProfileStateManager" not in reset_source
    assert "modeProfileStateManager" not in state_source

    # Each mode resolves its thresholds with its own defaults (X-02: one
    # resolver on the generated domains; Generate keeps the draft).
    mode_profiles_source = (WEB_ROOT / "js" / "mode-profiles.js").read_text(encoding="utf-8")
    resolver = mode_profiles_source.split("export const resolveComparisonThresholds", 1)[1]
    assert "comparisonFiltersForMode(mode)" in resolver.split("export const", 1)[0]
    assert "resolveComparisonThresholds(drawing.adv, 'circular')" in run_source
    assert "resolveComparisonThresholds(drawing.adv, 'linear')" in run_source
    assert "normalizeBlastThreshold" not in run_source
    assert "resolveComparisonThresholds(drawing.adv, mode)" in request_source
    assert "comparisonFiltersForMode('linear')" in run_source
    assert not (WEB_ROOT / "js" / "app" / "cli-args.js").exists()
    assert "effectiveLinearAxisColor({" in request_source
    # The Linear axis color follows the ruler while it is the mode default.
    assert "isModeProfileDefault('linear', 'axis_stroke_color', adv.axis_stroke_color)" in request_source
    identity_legend = pairwise_identity_legend_from_comparisons(
        SimpleNamespace(),
        None,
        additional_color_modes=("orientation",),
    )
    assert identity_legend is not None and identity_legend.hidden is True
    assert "shouldSuppressPairwiseIdentityLegend" not in run_source
    assert "suppressPairwiseIdentityLegend" not in candidate_source
    assert "PAIRWISE_LEGEND_SELECTOR" not in candidate_source


def test_mode_profiles_carry_the_region_drawing_vocabularies() -> None:
    from typing import get_args

    from gbdraw.api.region_drawing import CopyRefusalReason, NotCarriedKind, PasteNotCarriedKind, StartAfterEndReason
    from gbdraw.web_support.mode_profile_data import mode_profiles_payload

    region = mode_profiles_payload()["regionDrawing"]  # type: ignore[index]
    assert region == {
        "notCarriedKinds": list(get_args(NotCarriedKind)),
        "refusalReasons": list(get_args(StartAfterEndReason)),
        "pasteNotCarriedKinds": list(get_args(PasteNotCarriedKind)),
        "copyRefusalReasons": list(get_args(CopyRefusalReason)),
    }


def test_mode_profiles_carry_each_modes_track_renderers_in_python_order() -> None:
    """The Web's slot models, slot editors and slot validation read the renderer names from here (one list per
    mode, Python's ``*TrackRendererName``), so a renderer Python adds reaches the Web without a hand-kept copy."""

    from typing import get_args

    from gbdraw.tracks.circular import SUPPORTED_CIRCULAR_TRACK_RENDERERS, CircularTrackRendererName
    from gbdraw.tracks.linear import SUPPORTED_LINEAR_TRACK_RENDERERS, LinearTrackRendererName
    from gbdraw.web_support.mode_profile_data import mode_profiles_payload

    modes = mode_profiles_payload()["modes"]  # type: ignore[index]
    assert modes["circular"]["trackRenderers"] == list(get_args(CircularTrackRendererName))
    assert modes["linear"]["trackRenderers"] == list(get_args(LinearTrackRendererName))
    assert set(modes["circular"]["trackRenderers"]) == SUPPORTED_CIRCULAR_TRACK_RENDERERS
    assert set(modes["linear"]["trackRenderers"]) == SUPPORTED_LINEAR_TRACK_RENDERERS


def test_mode_profiles_carry_the_overview_preset_of_each_mode() -> None:
    """The Web's Overview action reads the preset from here: its config values, its feature density tracks as a
    Session writes them (the codec's encoder, keys as the payload's TypedDicts name them), and the GC content
    track's usual size and share, so the Web writes the size Python's Overview request draws."""

    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.toml import load_config_toml
    from gbdraw.api.overview import usual_gc_size
    from gbdraw.mode_profiles import ONE_CIRCLE_GC_WIDTH_SHARE, OVERVIEW_PRESETS
    from gbdraw.web_support.mode_profile_data import (
        EncodedFeatureDensityTrack,
        EncodedFeatureQuery,
        mode_profiles_payload,
    )

    packaged = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))
    presets = mode_profiles_payload()["overviewPresets"]  # type: ignore[index]
    assert set(presets) == set(OVERVIEW_PRESETS)
    for mode, preset in OVERVIEW_PRESETS.items():
        data = presets[mode]
        assert data["configOverrides"] == dict(preset.config_overrides)
        assert [track["id"] for track in data["featureDensityTracks"]] == [
            fields["id"] for fields in preset.feature_density_tracks
        ]
        for track in data["featureDensityTracks"]:
            assert set(track) == set(EncodedFeatureDensityTrack.__annotations__)
            assert set(track["query"]) == set(EncodedFeatureQuery.__annotations__)
        usual = usual_gc_size(mode, packaged)
        assert data["usualGcSize"] == {"value": usual.value, "unit": usual.unit}
        assert data["gcSizeShare"] == ONE_CIRCLE_GC_WIDTH_SHARE
