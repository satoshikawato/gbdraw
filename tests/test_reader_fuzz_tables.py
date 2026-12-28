"""TSV table reader fuzz: mutated tables through the call the CLI or the Web Worker makes for each.

Each reader of ``docs/REFERENCE/input-formats-and-tsv-schemas.md`` has one test
that gives mutated copies of real or schema-shaped tables to the function a
render reaches for that table (the ``read`` of its entry in ``READERS``):

- the styling and label tables, through the readers that
  ``_resolve_request_option_tables`` (``gbdraw.api.request_render``) calls for
  the CLI, the Python API and the Worker's Generate;
- the annotation table, through ``read_annotation_options`` in the mode that
  reads its columns;
- a depth file, through ``parse_depth_tsv`` (the Worker's decoded-resource read;
  the CLI's cached read parses with the same function) in each format;
- BLAST outfmt 6/7 tables, through ``read_comparison_resource``, and LOSATP raw
  output, through ``parse_losatp_outfmt6`` on text decoded as an upload is;
- the manifest tables, through the CLI's own steps: the records table through
  ``record_input_manifest_from_table`` (which also parses its ``region``
  column), the comparisons table through ``resolve_linear_options`` against
  loaded records, the conservation table through ``resolve_circular_options``,
  and the track table through ``read_circular_track_table`` and then
  ``parse_circular_track_slots``;
- the feature placement and feature override tables, through
  ``resolve_request`` (the CLI), and the override table also through
  ``read_request_feature_override_table`` (the Web's Load Feature Edits);
- a region spec, through ``record_input_manifest_from_paths`` (the CLI's
  ``--region``) and ``parse_region_specs`` (the Worker's helpers).

A reader with variants (an annotation mode, a depth format, the conservation
table with LOSAT) draws one per example. A saved failing input lives under
``tests/fixtures/reader_fuzz/tables/<reader id>/``; a variant other than the
first is the second suffix of its name (``ov-<id>-<slug>.linear.tsv``).
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import NamedTuple

import pytest
from Bio import SeqIO
from hypothesis import given
from hypothesis import strategies as st

from gbdraw.analysis.depth import parse_depth_tsv
from gbdraw.analysis.protein_colinearity import parse_losatp_outfmt6
from gbdraw.annotations import AnnotationOptions, read_annotation_options
from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    LinearDiagramOptions,
    LinearDiagramRequest,
    LosatSearchOptions,
    RecordInput,
)
from gbdraw.api.record_planning import (
    record_input_manifest_from_paths,
    record_input_manifest_from_table,
    resolve_circular_options,
    resolve_linear_options,
)
from gbdraw.api.request_render import read_request_feature_override_table, resolve_request
from gbdraw.api.requests import GenBankInputSource, RecordCardinality
from gbdraw.features.visibility import read_feature_visibility_file
from gbdraw.io.cli_tables import read_circular_track_table
from gbdraw.io.colors import read_color_table, read_default_color_overrides
from gbdraw.io.comparisons import read_comparison_resource
from gbdraw.io.regions import parse_region_specs
from gbdraw.labels.filtering import read_filter_list_file, read_label_override_file, read_qualifier_priority_file
from gbdraw.tracks.circular import parse_circular_track_slots
from tests.utils.reader_fuzz import (
    READER_FUZZ,
    REPO_ROOT,
    TEST_TIMEOUT_SECONDS,
    assert_reader_passes,
    input_files,
    mutated,
    read_fixture,
    saved_inputs,
)

CROSS_SURFACE = "fixtures/cli_session_cross_surface/"
# The record of the tables that name one: LOCTEST, 1200 bp, CDS LOC_0001..LOC_0003.
RECORD = read_fixture("fixtures/feature_location_search.gb")
# Three records (MULTI001.1..MULTI003.1) for the comparisons table's endpoints.
MULTI_RECORDS = REPO_ROOT / "tests" / "fixtures" / "input_variants" / "cgview7_multi_record.gbff"
HITS = read_fixture(CROSS_SURFACE + "blast.tsv")
COMPARISON_FASTA = b">comparison\nACGTACGTACGTACGTACGT\n"


def _example(relative: str) -> bytes:
    return (REPO_ROOT / "examples" / relative).read_bytes()


def _head(data: bytes, lines: int) -> bytes:
    return b"".join(data.splitlines(keepends=True)[:lines])


def _text(path: Path) -> str:
    """The file as text, decoded as an uploaded table is: undecodable bytes become U+FFFD."""

    return path.read_bytes().decode("utf-8", errors="replace")


def _cli_argument(path: Path) -> str:
    """The file as one command-line argument: Python decodes argv with surrogate escapes."""

    return path.read_bytes().decode("utf-8", errors="surrogateescape")


def _record(table: Path) -> str:
    """The companion ``seq.gb`` written beside ``table``."""

    return str(table.parent / "seq.gb")


def _request(table: Path, mode: str, **options: object) -> CircularDiagramRequest | LinearDiagramRequest:
    """A request of the record beside ``table`` in ``mode`` with ``options``."""

    records = (RecordInput(GenBankInputSource(_record(table))),)
    if mode == "linear":
        return LinearDiagramRequest(records=records, options=LinearDiagramOptions(**options))
    return CircularDiagramRequest(records=records, options=CircularDiagramOptions(**options))


def _read_depth(path: Path, variant: str) -> None:
    parse_depth_tsv(str(path), "auto" if variant == "auto-bed-name" else variant)


def _read_comparisons(path: Path, variant: str) -> None:
    records = list(SeqIO.parse(str(MULTI_RECORDS), "genbank"))
    resolve_linear_options(LinearDiagramOptions(comparison_table_file=str(path)), records=records, layout=None)


def _read_conservation(path: Path, variant: str) -> None:
    search = LosatSearchOptions(program="tlosatx") if variant == "losat" else None
    resolve_circular_options(CircularDiagramOptions(conservation_table_file=str(path), losat_search=search))


def _read_tracks(path: Path, variant: str) -> None:
    table = read_circular_track_table(str(path))
    parse_circular_track_slots(table.slot_specs)


def _read_override_web(path: Path, variant: str) -> None:
    read_request_feature_override_table(_request(path, "circular"), str(path), unmatched=[])


class Reader(NamedTuple):
    """One table reader: its seeds, how a render reads a file of it, and the variants it reads in."""

    seeds: tuple[bytes, ...]
    read: Callable[[Path, str], object]
    variants: tuple[str, ...] = ("",)
    # The name the table has on disk, and the variants that name it otherwise.
    name: str = "table.tsv"
    renamed: Mapping[str, str] = {}
    # Files the table names, written beside it.
    companions: Mapping[str, bytes] = {}

    def name_for(self, variant: str) -> str:
        return self.renamed.get(variant, self.name)


DEPTH_SEEDS = (
    b"1\t5\n2\t7\n3\t0\n10\t2.5\n",
    b"LOCTEST\t1\t5\nLOCTEST\t2\t6\nLOCTEST\t5\t-1.5\n",
    b"#CHROM\tPOS\tS1\tS2\nLOCTEST\t1\t5\t3\nLOCTEST\t2\t6\t4\n",
    b"track type=bedGraph\nLOCTEST\t0\t100\t3.5\nLOCTEST\t100\t250\t1\n",
    b"LOCTEST\t10\t20\tsite1\t5\nLOCTEST\t15\t30\tsite2\t.\n",
    b"LOCTEST\t40\t41\nLOCTEST\t50\t60\n",
)

READERS: dict[str, Reader] = {
    "default-colors": Reader(
        (read_fixture(CROSS_SURFACE + "default_colors.tsv"), read_fixture("test_inputs/default_colors.tsv")),
        lambda path, variant: read_default_color_overrides(str(path)),
    ),
    "color-table": Reader(
        (read_fixture(CROSS_SURFACE + "colors.tsv"), read_fixture("test_inputs/majani_custom_color_table.tsv")),
        lambda path, variant: read_color_table(str(path)),
    ),
    "qualifier-priority": Reader(
        (read_fixture(CROSS_SURFACE + "priority.tsv"), _example("qualifier_priority.tsv")),
        lambda path, variant: read_qualifier_priority_file(str(path)),
    ),
    "label-filter": Reader(
        (read_fixture(CROSS_SURFACE + "whitelist.tsv"),),
        lambda path, variant: read_filter_list_file(str(path)),
    ),
    "label-overrides": Reader(
        (read_fixture(CROSS_SURFACE + "labels.tsv"), read_fixture("test_inputs/label_override.tsv")),
        lambda path, variant: read_label_override_file(str(path)),
    ),
    "feature-visibility": Reader(
        (read_fixture(CROSS_SURFACE + "visibility.tsv"),),
        lambda path, variant: read_feature_visibility_file(str(path)),
    ),
    "annotations": Reader(
        (read_fixture("test_inputs/lambda_wrap_regions.tsv"), _example("nicotiana-tabacum-regions.tsv")),
        lambda path, variant: read_annotation_options(AnnotationOptions(table_file=str(path)), mode=variant),
        variants=("circular", "linear"),
    ),
    "depth": Reader(
        DEPTH_SEEDS,
        _read_depth,
        variants=("auto", "auto-bed-name", "position_value", "samtools", "bedgraph", "bed"),
        name="depth.tsv",
        renamed={"auto-bed-name": "depth.bed"},
    ),
    "blast": Reader(
        (
            read_fixture(CROSS_SURFACE + "blast.tsv"),
            read_fixture("fixtures/input_variants/blast_rows_below_identity.tsv"),
            _head(read_fixture("test_inputs/AP027131_AP027133.tblastx.out"), 10),
        ),
        lambda path, variant: read_comparison_resource(path),
    ),
    "losatp": Reader(
        (_head((REPO_ROOT / "docs" / "images" / "h-cli-06" / "losatp.raw.tsv").read_bytes(), 10),),
        lambda path, variant: parse_losatp_outfmt6(_text(path)),
    ),
    "records-table": Reader(
        (
            b"gbk\ttopology\tdisplay_start\nseq.gb\tcircular\t500\n",
            b"gbk\trecord_label\ttopology\tdisplay_start\tregion\n"
            b"seq.gb\tFirst\tcircular\t500\t\nseq.gb\tSecond\t\t\t100-900:rc\n",
            b"gbk\trecord_id\tregion\trecord_group\trow\tcolumn\n"
            b"seq.gb\tLOCTEST\t1-400\tg\t1\t1\nseq.gb\tLOCTEST\t1100-200:origin\tg\t1\t2\n",
        ),
        lambda path, variant: record_input_manifest_from_table(str(path)),
        companions={"seq.gb": RECORD},
    ),
    "comparisons-table": Reader(
        (
            b"query\tsubject\tblast\n#1\t#2\thits.tsv\nMULTI002.1\tMULTI003.1\thits.tsv\n",
            b"query\tsubject\tblast\tsource\n#1\t#2\thits.tsv\ttable\n#2\t#3\t\tlosat\n",
        ),
        _read_comparisons,
        companions={"hits.tsv": HITS},
    ),
    "conservation-table": Reader(
        (
            b"blast\tlabel\tcolor\nhits.tsv\tReference A\t#E15759\n",
            b"blast\tlabel\tcolor\tcomparison_sequence\nhits.tsv\tReference A\t#E15759\tcomparison.fna\n",
            b"comparison_sequence\tlabel\tlosat_gencode\ncomparison.fna\tReference A\t11\n",
        ),
        _read_conservation,
        variants=("", "losat"),
        companions={"hits.tsv": HITS, "comparison.fna": COMPARISON_FASTA},
    ),
    "circular-tracks": Reader(
        (
            b"id\trenderer\tside\tw\tparams\nfeatures\tfeatures\t\t\t\n"
            b"gc_content\tdinucleotide_content\tinside\t0.1\tnt=GC\n",
            b"id\trenderer\tside\tr\tw\tinner_gap_px\touter_gap_px\tz\tparams\n"
            b"features\tfeatures\taxis\t\t\t\t\t\t\nskew\tdinucleotide_skew\tinside\t0.6\t0.08\t2\t2\t1\tnt=GC\n",
        ),
        _read_tracks,
    ),
    "feature-placement": Reader(
        (
            b"record\tfeature_selector\tplacement\tlevel\nLOCTEST\tlocus_tag=LOC_0001\toutward\t1\n"
            b"#1\tlocus_tag=LOC_0003\tinward\t\n",
            b"feature_selector\tplacement\nlocus_tag=LOC_0002\tabove\ngene=CYTB\tmain\n",
            b"record\tfeature_selector\tplacement\n#1\tlocus_tag=LOC_0002\tauto\nLOCTEST\tgene=CYTB\tmain\n",
        ),
        lambda path, variant: resolve_request(_request(path, variant, feature_placement_table_file=str(path))),
        variants=("circular", "linear"),
        companions={"seq.gb": RECORD},
    ),
    "feature-override": Reader(
        (
            b"record\tfeature_selector\tfeature_visibility\tlabel_visibility\tlabel_text\n"
            b"LOCTEST\tlocus_tag=LOC_0001\toff\ton\tFirst gene\n#1\tgene=CYTB\t\t\"on\"\t\"Cyt \"\"b\"\"\"\n",
            b"feature_selector\tlabel_text\nlocus_tag=LOC_0002\t  spaced  \n",
        ),
        lambda path, variant: resolve_request(_request(path, variant, feature_override_table_file=str(path))),
        variants=("circular", "linear"),
        companions={"seq.gb": RECORD},
    ),
    "feature-override-web": Reader(
        (
            b"record\tfeature_selector\tfeature_visibility\tlabel_visibility\tlabel_text\n"
            b"LOCTEST\tlocus_tag=LOC_0001\toff\ton\tFirst gene\n#1\tgene=CYTB\t\t\"on\"\t\"Cyt \"\"b\"\"\"\n",
            b"feature_selector\tlabel_text\nlocus_tag=LOC_0002\t  spaced  \n",
        ),
        _read_override_web,
        companions={"seq.gb": RECORD},
    ),
    "region-spec": Reader(
        (b"LOCTEST:100-900", b"#1:900-100:rc", b"seq.gb:LOCTEST:1100-200:origin", b"300-600"),
        lambda path, variant: record_input_manifest_from_paths(
            gbk_paths=[_record(path)],
            cardinalities=RecordCardinality.ALL,
            regions=[_cli_argument(path)],
        ),
        name="region.txt",
        companions={"seq.gb": RECORD},
    ),
    "region-spec-web": Reader(
        (b"LOCTEST:100-900", b"#1:900-100:rc", b"seq.gb:LOCTEST:1100-200:origin", b"300-600"),
        lambda path, variant: parse_region_specs([_text(path)]),
        name="region.txt",
    ),
}


def _check(reader_id: str, data: bytes, variant: str) -> None:
    reader = READERS[reader_id]
    name = reader.name_for(variant)
    with input_files({**reader.companions, name: data}) as folder:
        assert_reader_passes(lambda: reader.read(folder / name, variant))


def _examples(reader_id: str) -> st.SearchStrategy[tuple[bytes, str]]:
    reader = READERS[reader_id]
    return st.tuples(mutated(reader.seeds), st.sampled_from(reader.variants))


def _fuzz(reader_id: str) -> Callable[[], None]:
    """The fuzz test of one reader (each module-level name below is one test function)."""

    @pytest.mark.timeout(TEST_TIMEOUT_SECONDS)
    @READER_FUZZ
    @given(example=_examples(reader_id))
    def test(example: tuple[bytes, str]) -> None:
        _check(reader_id, *example)

    test.__name__ = f"test_{reader_id.replace('-', '_')}_table_meets_the_pass_rule"
    return test


test_default_colors_table_meets_the_pass_rule = _fuzz("default-colors")
test_color_table_table_meets_the_pass_rule = _fuzz("color-table")
test_qualifier_priority_table_meets_the_pass_rule = _fuzz("qualifier-priority")
test_label_filter_table_meets_the_pass_rule = _fuzz("label-filter")
test_label_overrides_table_meets_the_pass_rule = _fuzz("label-overrides")
test_feature_visibility_table_meets_the_pass_rule = _fuzz("feature-visibility")
test_annotations_table_meets_the_pass_rule = _fuzz("annotations")
test_depth_table_meets_the_pass_rule = _fuzz("depth")
test_blast_table_meets_the_pass_rule = _fuzz("blast")
test_losatp_table_meets_the_pass_rule = _fuzz("losatp")
test_records_table_table_meets_the_pass_rule = _fuzz("records-table")
test_comparisons_table_table_meets_the_pass_rule = _fuzz("comparisons-table")
test_conservation_table_table_meets_the_pass_rule = _fuzz("conservation-table")
test_circular_tracks_table_meets_the_pass_rule = _fuzz("circular-tracks")
test_feature_placement_table_meets_the_pass_rule = _fuzz("feature-placement")
test_feature_override_table_meets_the_pass_rule = _fuzz("feature-override")
test_feature_override_web_table_meets_the_pass_rule = _fuzz("feature-override-web")
test_region_spec_table_meets_the_pass_rule = _fuzz("region-spec")
test_region_spec_web_table_meets_the_pass_rule = _fuzz("region-spec-web")


def _saved_variant(path: Path, reader: Reader) -> str:
    suffixes = path.name.split(".")[1:-1]
    variant = suffixes[0] if suffixes else reader.variants[0]
    assert variant in reader.variants, f"{path.name}: {variant!r} is not a variant of this reader"
    return variant


@pytest.mark.parametrize(
    "path", saved_inputs("tables"), ids=lambda path: f"{path.parent.name}/{path.name}"
)
def test_saved_table_inputs_meet_the_pass_rule(path: Path) -> None:
    reader = READERS[path.parent.name]
    _check(path.parent.name, path.read_bytes(), _saved_variant(path, reader))
