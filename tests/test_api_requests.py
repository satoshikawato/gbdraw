from __future__ import annotations

import ast
from dataclasses import fields
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.collinearity import LosslessCollinearityParameters
from gbdraw.api.options import (
    CircularDiagramOptions,
    DepthTrackInput,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    LinearDiagramOptions,
    LinearOutputOptions,
    LosatRuntimeOptions,
    LosatSearchOptions,
)
from gbdraw.api.requests import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordCollectionOptions,
    RecordInput,
    RecordPresentation,
    RenderOutputRequest,
)
from gbdraw.exceptions import ValidationError, stated_diagnostic
from gbdraw.io.filenames import given_file_name
from gbdraw.io.record_select import parse_record_selector
from gbdraw.io.regions import RecordWindow, parse_region_spec


def _record(
    name: str = "record.gbk",
    *,
    presentation: RecordPresentation | None = None,
) -> RecordInput:
    return RecordInput(
        source=GenBankInputSource(name),
        presentation=presentation or RecordPresentation(),
    )


def test_request_module_does_not_import_cli_or_session_owners() -> None:
    source_path = Path(__file__).parents[1] / "gbdraw" / "api" / "requests.py"
    tree = ast.parse(source_path.read_text(encoding="utf-8"))
    imported_modules = {
        node.module
        for node in ast.walk(tree)
        if isinstance(node, ast.ImportFrom) and node.module is not None
    }
    imported_modules.update(
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
    )

    forbidden_prefixes = (
        "gbdraw.circular",
        "gbdraw.linear",
        "gbdraw.session_io",
        "gbdraw.cli",
    )
    assert not any(
        module == prefix or module.startswith(f"{prefix}.")
        for module in imported_modules
        for prefix in forbidden_prefixes
    )


def test_record_sources_normalize_materialized_paths() -> None:
    gbk = GenBankInputSource("inputs/record.gbk")
    pair = GffFastaInputSource(Path("record.gff3"), "record.fna")

    assert gbk.path == Path("inputs/record.gbk")
    assert pair.gff_path == Path("record.gff3")
    assert pair.fasta_path == Path("record.fna")


def test_record_source_accepts_an_in_memory_seqrecord() -> None:
    record = SeqRecord(Seq("ATGC"), id="record-a")

    assert InMemoryRecordSource(record).record is record


def test_new_request_fields_preserve_released_positional_arguments() -> None:
    selector = parse_record_selector("#1")
    presentation = RecordPresentation(label="Shown")
    record = RecordInput(
        GenBankInputSource("record.gbk"),
        selector,
        None,
        presentation,
        "record-key",
    )

    assert record.selector is selector
    assert record.region is None
    assert record.presentation is presentation
    assert record.record_key == "record-key"
    assert record.cardinality.value == "exactly_one"

    output = RenderOutputRequest()
    request = CircularDiagramRequest(
        (record,),
        CircularDiagramOptions(),
        None,
        output,
        "single",
    )

    assert request.grouping == "single"
    assert request.record_options == RecordCollectionOptions()
    # Ring LOSAT fields (PR-4) follow the released fields, then origin_feature
    # and record_order in the order they were added.
    assert [item.name for item in fields(CircularDiagramOptions)][-6:] == [
        "conservation_table_file",
        "losat_search",
        "conservation_losat_gencodes",
        "conservation_search_results",
        "origin_feature",
        "record_order",
    ]
    assert [item.name for item in fields(LinearDiagramOptions)][-4:] == [
        "comparison_table_file", "wrap_defaults", "auto_orient", "anchor_feature",
    ]


def test_in_memory_record_source_rejects_other_objects() -> None:
    with pytest.raises(ValidationError, match="SeqRecord"):
        InMemoryRecordSource(object())


@pytest.mark.parametrize(
    "factory",
    [
        lambda: GenBankInputSource(""),
        lambda: GenBankInputSource("."),
        lambda: GffFastaInputSource("record.gff3", ""),
    ],
)
def test_record_sources_reject_missing_paths(factory) -> None:
    with pytest.raises(ValidationError, match="materialized file"):
        factory()


def test_record_input_rejects_duplicate_selector_owners() -> None:
    with pytest.raises(ValidationError, match="either on RecordInput or in its region"):
        RecordInput(
            source=GenBankInputSource("record.gbk"),
            selector=parse_record_selector("record-a"),
            region=parse_region_spec("record-a:1-10"),
        )


@pytest.mark.parametrize("source_record_ids", ["rec1", b"rec1", [""], [1]])
def test_record_input_refuses_source_record_ids_that_are_not_record_ids(source_record_ids: object) -> None:
    with pytest.raises(ValidationError, match="source_record_ids") as caught:
        RecordInput(source=GenBankInputSource("three.gb"), source_record_ids=source_record_ids)  # type: ignore[arg-type]
    assert caught.value.diagnostic == {"code": "INPUT_INVALID"}


def test_record_input_refuses_a_bad_selector_before_it_names_the_record() -> None:
    with pytest.raises(ValidationError, match="selector has an unsupported type"):
        RecordInput(
            source=GenBankInputSource("three.gb"),
            selector="rec2",  # type: ignore[arg-type]
            source_record_ids=[""],
        )


def test_record_input_rejects_duplicate_reverse_complement() -> None:
    with pytest.raises(ValidationError, match="both the region and record presentation"):
        RecordInput(
            source=GenBankInputSource("record.gbk"),
            region=parse_region_spec("1-10:rc"),
            presentation=RecordPresentation(reverse_complement=True),
        )


@pytest.mark.parametrize(
    "presentation",
    [
        RecordPresentation(grid_row=1, grid_column=2),
        RecordPresentation(label="record A", subtitle="subtitle", reverse_complement=True),
    ],
)
def test_record_presentation_accepts_typed_values(presentation: RecordPresentation) -> None:
    assert isinstance(presentation, RecordPresentation)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"grid_row": 0},
        {"grid_row": True},
        {"grid_column": 1},
        {"reverse_complement": "yes"},
    ],
)
def test_record_presentation_rejects_invalid_values(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValidationError):
        RecordPresentation(**kwargs)


def test_circular_request_normalizes_records_and_default_multi_layout() -> None:
    request = CircularDiagramRequest(records=[_record("a.gbk"), _record("b.gbk")])

    assert request.records == (_record("a.gbk"), _record("b.gbk"))
    assert request.grouping == "grid"
    assert request.layout == CircularMultiRecordOptions()


def test_circular_request_allows_explicit_one_record_grid() -> None:
    request = CircularDiagramRequest(
        records=(_record("a.gbk"),),
        grouping="grid",
    )

    assert request.grouping == "grid"
    assert request.layout == CircularMultiRecordOptions()


def test_circular_batch_requires_one_unique_output_per_record() -> None:
    records = (_record("a.gbk"), _record("b.gbk"))
    outputs = (
        RenderOutputRequest(output_prefix="a"),
        RenderOutputRequest(output_prefix="b"),
    )

    request = CircularBatchRequest(records=records, outputs=outputs)

    assert request.grouping == "batch"
    assert request.outputs == outputs
    with pytest.raises(ValidationError, match="one resolved output"):
        CircularBatchRequest(records=records, outputs=outputs[:1])
    with pytest.raises(ValidationError, match="must be unique"):
        CircularBatchRequest(records=records, outputs=(outputs[0], outputs[0]))


def test_circular_request_accepts_unique_record_grid() -> None:
    request = CircularDiagramRequest(
        records=(
            _record("a.gbk", presentation=RecordPresentation(grid_row=1, grid_column=1)),
            _record("b.gbk", presentation=RecordPresentation(grid_row=1, grid_column=2)),
        )
    )

    assert request.layout is not None


def test_circular_request_rejects_partial_or_duplicate_grid() -> None:
    partial = (
        _record("a.gbk", presentation=RecordPresentation(grid_row=1)),
        _record("b.gbk"),
    )
    with pytest.raises(ValidationError, match="every record"):
        CircularDiagramRequest(records=partial)

    duplicate = (
        _record("a.gbk", presentation=RecordPresentation(grid_row=1, grid_column=1)),
        _record("b.gbk", presentation=RecordPresentation(grid_row=1, grid_column=1)),
    )
    with pytest.raises(ValidationError, match="must be unique"):
        CircularDiagramRequest(records=duplicate)


def test_circular_request_rejects_two_placement_sources() -> None:
    with pytest.raises(ValidationError, match="or layout, not both"):
        CircularDiagramRequest(
            records=(
                _record("a.gbk", presentation=RecordPresentation(grid_row=1)),
                _record("b.gbk", presentation=RecordPresentation(grid_row=2)),
            ),
            layout=CircularMultiRecordOptions(multi_record_positions=("#1@1", "#2@2")),
        )


def test_linear_request_rejects_circular_grid_placement() -> None:
    with pytest.raises(ValidationError, match="only by circular"):
        LinearDiagramRequest(
            records=(_record(presentation=RecordPresentation(grid_row=1)),)
        )


@pytest.mark.parametrize(
    ("bad", "message"),
    [
        ({"selector": "#2"}, "Record selector has an unsupported type."),
        ({"source": "two.gb"}, "Record source must be GenBank"),
    ],
    ids=["selector", "source"],
)
def test_a_record_input_of_a_bad_type_with_a_region_and_windows_is_refused_by_its_type(
    bad: dict[str, object], message: str
) -> None:
    """OV-4630: a selector or source of the wrong type, given with a region and windows, is refused by its type, with
    a code, before the region-and-windows conflict names the record by its selector."""

    arguments: dict[str, object] = {
        "source": GenBankInputSource("two.gb"),
        "region": parse_region_spec("1-5"),
        "windows": (RecordWindow(1, 9),),
        **bad,
    }
    with pytest.raises(ValidationError, match=message) as refusal:
        RecordInput(**arguments)  # type: ignore[arg-type]
    assert stated_diagnostic(refusal.value) == {"code": "INPUT_INVALID"}


def test_requests_reject_empty_record_sequences() -> None:
    with pytest.raises(ValidationError, match="at least one"):
        CircularDiagramRequest(records=())
    with pytest.raises(ValidationError, match="at least one"):
        LinearDiagramRequest(records=())


def test_requests_require_mode_specific_diagram_options() -> None:
    with pytest.raises(ValidationError, match="CircularDiagramOptions"):
        CircularDiagramRequest(
            records=(_record(),),
            options=LinearDiagramOptions(),  # type: ignore[arg-type]
        )
    with pytest.raises(ValidationError, match="LinearDiagramOptions"):
        LinearDiagramRequest(
            records=(_record(),),
            options=CircularDiagramOptions(),  # type: ignore[arg-type]
        )


def test_mode_specific_option_fields_do_not_overlap_other_mode_features() -> None:
    circular_fields = {item.name for item in fields(CircularDiagramOptions)}
    linear_fields = {item.name for item in fields(LinearDiagramOptions)}

    assert {"blast_files", "linear_comparisons"}.isdisjoint(circular_fields)
    # LOSAT search intent is shared: Linear edges and Circular rings (design 3.4).
    assert "losat_search" in circular_fields and "losat_search" in linear_fields
    assert {
        "conservation_blast_files",
        "conservation_sequence_files",
        "conservation_reference",
    }.isdisjoint(linear_fields)


def test_mode_specific_output_options_reject_other_mode_title_positions() -> None:
    with pytest.raises(ValidationError, match="Circular"):
        CircularOutputOptions(plot_title_position="center")
    with pytest.raises(ValidationError, match="Linear"):
        LinearOutputOptions(plot_title_position="none")


@pytest.mark.parametrize(
    ("options_type", "path", "value"),
    [
        (CircularDiagramOptions, "canvas.circular.track_type", "middle"),
        (LinearDiagramOptions, "canvas.linear.track_layout", "above"),
    ],
)
def test_mode_specific_options_accept_owned_config_override_paths(
    options_type,
    path: str,
    value: object,
) -> None:
    options = options_type(config_overrides={path: value})

    assert options.config_overrides == {path: value}


@pytest.mark.parametrize(
    "options_type",
    [CircularDiagramOptions, LinearDiagramOptions],
)
def test_both_modes_accept_shared_scale_visibility_override(options_type) -> None:
    options = options_type(
        config_overrides={"objects.scale.show": False},
    )

    assert options.config_overrides["objects.scale.show"] is False


@pytest.mark.parametrize(
    ("options_type", "path", "value", "other_mode"),
    [
        (
            CircularDiagramOptions,
            "canvas.linear.track_layout",
            "above",
            "Linear",
        ),
        (
            CircularDiagramOptions,
            "objects.axis.linear.stroke_color",
            "black",
            "Linear",
        ),
        (
            LinearDiagramOptions,
            "canvas.circular.track_type",
            "middle",
            "Circular",
        ),
    ],
)
def test_mode_specific_options_reject_other_mode_config_override_paths(
    options_type,
    path: str,
    value: object,
    other_mode: str,
) -> None:
    with pytest.raises(
        ValidationError,
        match=rf"cannot target {other_mode} settings: {path}",
    ):
        options_type(config_overrides={path: value})


@pytest.mark.parametrize(
    "kwargs",
    [
        {"conservation_reference": "invalid"},
        {"conservation_ring_width": 0},
        {"conservation_ring_gap": float("inf")},
    ],
)
def test_circular_options_reject_invalid_mode_values(
    kwargs: dict[str, object],
) -> None:
    with pytest.raises(ValidationError):
        CircularDiagramOptions(**kwargs)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"losat_search": "invalid"},
        {"pairwise_match_style": "invalid"},
        {"collinearity_unit_mode": "invalid"},
        {"collinearity_anchor_mode": "invalid"},
        {"collinearity_search_scope": "invalid"},
        {"collinearity_color_mode": "invalid"},
        {"orthogroup_membership_mode": "invalid"},
    ],
)
def test_linear_options_reject_invalid_mode_values(
    kwargs: dict[str, object],
) -> None:
    with pytest.raises(ValidationError):
        LinearDiagramOptions(**kwargs)


@pytest.mark.parametrize(
    ("search_kwargs", "runtime_kwargs"),
    [
        ({"losatp_mode": "invalid"}, {}),
        ({"losatp_max_hits": 0}, {}),
        ({}, {"threads": 0}),
    ],
)
def test_linear_losat_search_rejects_invalid_values(
    search_kwargs: dict[str, object],
    runtime_kwargs: dict[str, object],
) -> None:
    with pytest.raises(ValidationError):
        LinearDiagramOptions(
            losat_search=LosatSearchOptions(
                program="losatp",
                **{"losatp_mode": "similarity_groups", **search_kwargs},
                runtime=LosatRuntimeOptions(**runtime_kwargs),
            )
        )


def test_linear_options_normalize_supported_mode_aliases() -> None:
    options = LinearDiagramOptions(
        collinearity_anchor_mode="raw",
        collinearity_color_mode="identity",
        orthogroup_membership_mode="rbh",
    )

    assert options.collinearity_anchor_mode == "all"
    assert options.collinearity_color_mode == "average_identity"
    assert options.orthogroup_membership_mode == "anchor_core_v1"


def test_linear_protein_option_defaults_match_explicit_typed_values() -> None:
    omitted = LinearDiagramOptions()
    explicit = LinearDiagramOptions(
        losat_search=None,
        collinearity_unit_mode="auto",
        collinearity_anchor_mode="rbh",
        collinearity_search_scope="adjacent",
        collinearity_color_mode="orientation",
        orthogroup_membership_mode="anchor_core_v1",
        collinear_max_paralog_links_per_orthogroup=2,
    )

    assert omitted == explicit
    assert LosatSearchOptions(
        program="losatp",
        losatp_mode="similarity_groups",
    ) == LosatSearchOptions(
        program="losatp",
        pairs=None,
        losatp_mode="similarity_groups",
        losatp_max_hits=5,
        losatp_max_target_seqs=None,
        losatp_member_max_hits=None,
        runtime=LosatRuntimeOptions(
            losat_executable="losat",
            ncbi_blast_executable=None,
            threads=None,
        ),
    )
    assert LosslessCollinearityParameters() == LosslessCollinearityParameters(
        min_anchors=1,
        max_unit_gap=0,
        max_diagonal_drift=0,
        max_conflicts=1,
        merge_orientation="strand",
    )


def test_render_output_request_normalizes_formats_and_paths() -> None:
    request = RenderOutputRequest(
        output_prefix="diagram",
        output_directory="results",
        formats="svg,interactive-svg,svg",
        overwrite=True,
        interactive_metadata_policy="required",
    )

    assert request.output_prefix == "diagram"
    assert request.output_directory == Path("results")
    assert request.formats == ("svg", "interactive_svg")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"output_prefix": ""},
        {"output_prefix": "nested/diagram"},
        {"output_prefix": r"nested\diagram"},
        {"output_prefix": "diagram\x00hidden"},
        {"output_prefix": "diagram\nhidden"},
        {"output_prefix": "NUL"},
        {"output_prefix": "CON.txt"},
        {"output_prefix": "COM¹"},
        {"output_prefix": "diagram:stream"},
        {"output_prefix": "diagram?draft"},
        {"output_directory": "results\x00hidden"},
        {"formats": ()},
        {"formats": ("unknown",)},
        {"overwrite": 1},
        {"interactive_metadata_policy": "sometimes"},
        {"formats": ("svg",), "interactive_metadata_policy": "required"},
    ],
)
def test_render_output_request_rejects_invalid_values(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValidationError):
        RenderOutputRequest(**kwargs)


def test_circular_batch_output_policy_rejects_control_characters() -> None:
    with pytest.raises(ValidationError):
        CircularBatchOutputPolicy(output_prefix="diagram\x00hidden")


# The ``file_names`` a request (and a depth track) takes: by source path, the name the file was given as. A name is
# kept as given (D-72: a folder, a control character, spaces), except an empty one, which names no file and is refused
# where the map enters, not later when a Session is written.
_FILE_NAME_EDGES = (
    # (case, file_names, the name hits.tsv is given as, or the refusal)
    ("empty", {"hits.tsv": ""}, None, "must not be empty"),
    ("spaces only", {"hits.tsv": "   "}, "   ", None),
    ("a folder", {"hits.tsv": "dir/ring.tsv"}, "dir/ring.tsv", None),
    ("a control character", {"hits.tsv": "ring\x07.tsv"}, "ring\x07.tsv", None),
    ("a path the request does not read", {"other.tsv": "x.tsv"}, "hits.tsv", None),
    ("one file under two keys, one name", {"hits.tsv": "x.tsv", "./hits.tsv": "x.tsv"}, "x.tsv", None),
    ("one file under two keys, two names", {"hits.tsv": "x.tsv", "./hits.tsv": "y.tsv"}, None, "two names"),
    ("a key that is no text", {Path("hits.tsv"): "x.tsv"}, None, "must map source paths"),
    ("a name that is no text", {"hits.tsv": 5}, None, "must map source paths"),
)


@pytest.mark.parametrize(("given", "name", "refused"), [edge[1:] for edge in _FILE_NAME_EDGES],
                         ids=[edge[0] for edge in _FILE_NAME_EDGES])
def test_file_names_keep_each_given_name_and_refuse_one_that_names_no_file(
    given: dict[object, object], name: str | None, refused: str | None
) -> None:
    makers = (
        ("LinearDiagramRequest.file_names", lambda: LinearDiagramRequest(
            records=(_record("a.gbk"), _record("b.gbk")), options=LinearDiagramOptions(blast_files=("hits.tsv",)),
            file_names=given)),
        ("CircularDiagramRequest.file_names", lambda: CircularDiagramRequest(records=(_record(),), file_names=given)),
        ("CircularBatchRequest.file_names", lambda: CircularBatchRequest(
            records=(_record(),), outputs=(RenderOutputRequest(output_prefix="a"),), file_names=given)),
        ("DepthTrackInput.file_names", lambda: DepthTrackInput(source="hits.tsv", file_names=given)),
    )
    for where, make in makers:
        if refused is None:
            made = make()
            assert made.file_names is not None
            assert given_file_name(made.file_names, Path("hits.tsv")) == name, where
        else:
            with pytest.raises(ValidationError, match=refused) as caught:
                make()
            assert where in str(caught.value)
