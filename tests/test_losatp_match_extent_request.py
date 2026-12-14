"""The request and Session field of the LOSATP Pairwise match extent (issue #2166).

``generatedProteinComparison.settings.proteinBlastpMatchExtent`` is written only for ``hsp`` (D-26): a ``cds``
request holds no key, so its bytes, digests and stored results stay as before, and an absent key reads as ``cds``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from gbdraw.analysis.protein_colinearity import OrthogroupResult
from gbdraw.api.options import LinearDiagramOptions, LosatSearchOptions
from gbdraw.api.requests import GenBankInputSource, LinearDiagramRequest, RecordInput
from gbdraw.exceptions import ValidationError
from gbdraw.linear import describe_protein_comparison_flags
from gbdraw.session_request_codec import (
    CanonicalRequestDecodingError,
    describe_canonical_request,
    decode_canonical_request,
    encode_canonical_request,
    stored_protein_setting,
)

KEY = "proteinBlastpMatchExtent"


def _encoded(tmp_path: Path, extent: str) -> Any:
    source = tmp_path / "source.gbk"
    source.write_text("source\n", encoding="utf-8")
    return encode_canonical_request(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        options=LinearDiagramOptions(
            losat_search=LosatSearchOptions(program="losatp", losatp_mode="pairwise", losatp_match_extent=extent),
        ),
    ))


def _settings(encoded: Any) -> dict[str, Any]:
    (marker,) = [item for item in encoded.payload["comparisons"] if item["kind"] == "generatedProteinComparison"]
    return marker["settings"]


def _decode(encoded: Any, tmp_path: Path) -> Any:
    paths = {resource.resource_id: resource.source_path for resource in encoded.resources}
    return decode_canonical_request(encoded.payload, resource_paths=paths, output_directory=tmp_path / "out")


def test_an_absent_extent_reads_as_cds(tmp_path: Path) -> None:
    # The round trip of both values is test_session_request_codec.test_the_losatp_match_extent_is_written_only_for_hsp.
    settings = _settings(_encoded(tmp_path, "cds"))
    assert KEY not in settings
    assert stored_protein_setting(settings, KEY) == "cds"


@pytest.mark.parametrize("value", ["whole", "HSP", None, 1])
def test_an_invalid_stored_extent_is_refused(tmp_path: Path, value: object) -> None:
    encoded = _encoded(tmp_path, "hsp")
    _settings(encoded)[KEY] = value
    with pytest.raises(CanonicalRequestDecodingError, match="losatp_match_extent must be one of: cds, hsp"):
        _decode(encoded, tmp_path)


def test_a_stored_hsp_with_another_mode_is_refused(tmp_path: Path) -> None:
    encoded = _encoded(tmp_path, "hsp")
    (marker,) = [item for item in encoded.payload["comparisons"] if item["kind"] == "generatedProteinComparison"]
    marker["mode"] = "collinear"
    marker["pairs"] = []
    with pytest.raises(CanonicalRequestDecodingError, match="match extent hsp applies only to --losatp_mode pairwise"):
        _decode(encoded, tmp_path)


_STORED_RESULTS = {
    "orthogroups": OrthogroupResult(orthogroups={}, member_by_protein_id={}),
    "collinearity_blocks": (),
}


@pytest.mark.parametrize(("stored", "mode"), [("orthogroups", "similarity_groups"), ("collinearity_blocks", "collinear")])
def test_hsp_on_a_marker_of_mode_none_is_refused_beside_results_of_another_mode(stored: str, mode: str) -> None:
    # OV-4298: mode none keeps the settings of the search whose results the request stores, so the results' mode
    # decides, as the Web's storedProteinResultMode reads it; the Python APIs reach the same refusal.
    marker = LosatSearchOptions(program="losatp", losatp_mode="none", losatp_match_extent="hsp")
    with pytest.raises(ValidationError, match=f"match extent hsp applies only to --losatp_mode pairwise .*not {mode}"):
        LinearDiagramOptions(losat_search=marker, **{stored: _STORED_RESULTS[stored]})
    cds = LosatSearchOptions(program="losatp", losatp_mode="none")
    LinearDiagramOptions(losat_search=cds, **{stored: _STORED_RESULTS[stored]})
    # Beside protein tables alone (a stored Pairwise result) or nothing, hsp is the stored search's setting.
    LinearDiagramOptions(losat_search=marker)


@pytest.mark.parametrize("mode", ["similarity_groups", "collinear"])
def test_hsp_with_a_searching_mode_other_than_pairwise_is_refused(mode: str) -> None:
    with pytest.raises(ValidationError, match=f"match extent hsp applies only to --losatp_mode pairwise .*not {mode}"):
        LosatSearchOptions(program="losatp", losatp_mode=mode, losatp_match_extent="hsp")  # type: ignore[arg-type]


def test_the_description_holds_the_optional_setting_with_its_absent_reading() -> None:
    (settings,) = [
        shape for name, shape in describe_canonical_request()["types"].items()
        if name.endswith("ProteinComparisonSettings")
    ]
    assert KEY in settings["fields"]
    assert KEY in settings["optional"]
    assert settings["defaults"][KEY] == "cds"
    assert settings["fields"][KEY]["values"] == ["cds", "hsp"]


def test_the_command_line_row_names_the_option_and_its_default() -> None:
    rows = [row for row in describe_protein_comparison_flags()["settings"] if row["setting"] == KEY]
    assert rows == [{"setting": KEY, "parameter": None, "flag": "--losatp_match_extent", "cliDefault": "cds"}]
