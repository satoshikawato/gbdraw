"""Biopython feature objects are built in one place, and the code that reads them only shrinks.

:mod:`gbdraw.io.feature_table` reads the features of a GenBank or EMBL file into
a table and builds the ``SeqFeature`` of a row from it. Every other place that
builds feature objects or reads them from a record is a site that later steps
move to the table. This guard finds, outside that module and ``gbdraw/web/``:

- ``SeqIO.parse`` or ``SeqIO.read`` of a format other than a literal ``"fasta"``
  (they build the features of a GenBank or EMBL text again);
- ``GFF.parse`` (BCBio's GFF3 reader);
- ``SeqFeature(`` construction;
- every use of ``.sub_features`` (BCBio's GFF3 feature hierarchy);
- reads of ``.features`` on a record: a parameter annotated with
  ``SeqRecord``, or a name ``rec``, ``crop``, ``recut`` or ``source``, or one
  that ends in ``record`` or ``records`` (an attribute, an item of it or a
  call's result) unless it is a parameter annotated with another type.

It compares them with ``SITES``. A new site fails: read the feature from the
table instead. A site that is gone fails too, until its entry is lowered or
removed here.
"""

from __future__ import annotations

import ast
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "gbdraw"
OWNER = PACKAGE / "io" / "feature_table.py"
RECORD_NAMES = {"rec", "crop", "recut", "source"}

# file::function::kind -> number of sites. Today's sites; each later change that reads
# those features from the table lowers or removes its entry.
SITES: dict[str, int] = {
    "gbdraw/analysis/feature_density.py::_feature_parts::record.features": 1,
    "gbdraw/analysis/protein_colinearity.py::_iter_record_features::record.features": 2,
    "gbdraw/analysis/windows.py::keep_window_source::record.features": 1,
    "gbdraw/api/input_summary.py::_record_feature_tallies::record.features": 1,
    "gbdraw/api/record_planning.py::_detached_record::record.features": 1,
    "gbdraw/api/record_planning.py::comparison_record_binding::record.features": 2,
    "gbdraw/api/record_planning.py::resolve_record_inputs::record.features": 2,
    "gbdraw/comparisons/locate.py::locate_target::record.features": 1,
    "gbdraw/core/record_metadata.py::RecordContent.__init__::record.features": 1,
    "gbdraw/core/sequence.py::check_feature_presence::record.features": 1,
    "gbdraw/crop_genbank.py::crop_and_shift_features::.sub_features": 1,
    "gbdraw/crop_genbank.py::crop_and_shift_features::SeqFeature()": 1,
    "gbdraw/crop_genbank.py::main::record.features": 1,
    "gbdraw/diagrams/linear/orthogroup_alignment.py::_features_by_source_index::record.features": 2,
    "gbdraw/features/colors.py::precompute_used_color_rules::record.features": 1,
    "gbdraw/features/factory.py::_build_feature_layers::record.features": 2,
    "gbdraw/features/ids.py::feature_instances::record.features": 1,
    "gbdraw/features/ids.py::shared_source_feature_hashes::record.features": 1,
    "gbdraw/features/placement.py::resolve_record_feature_inputs::record.features": 1,
    "gbdraw/features/source.py::capture_source_features::record.features": 2,
    "gbdraw/features/source.py::drawn_source_features::record.features": 2,
    "gbdraw/io/comparison_sequences.py::read_comparison_sequence_file::SeqIO.parse": 1,
    "gbdraw/io/genome.py::_normalize_gff3_feature_list::.sub_features": 2,
    "gbdraw/io/genome.py::_normalize_gff3_multipart_features::record.features": 1,
    "gbdraw/io/genome.py::_state_gff3_topology::record.features": 1,
    "gbdraw/io/genome.py::filter_features_by_type::record.features": 1,
    "gbdraw/io/genome.py::load_gff_fasta::record.features": 1,
    "gbdraw/io/genome.py::parse_gff_fasta::GFF.parse": 1,
    "gbdraw/io/genome.py::parse_gff_fasta::record.features": 1,
    "gbdraw/io/genome.py::scan_features_recursive::.sub_features": 2,
    "gbdraw/io/genome.py::scan_features_recursive::SeqFeature()": 1,
    "gbdraw/io/record_fit.py::_fit_crop::record.features": 3,
    "gbdraw/io/record_fit.py::_fit_record.carried::.sub_features": 2,
    "gbdraw/io/record_fit.py::_fit_record::record.features": 3,
    "gbdraw/io/record_fit.py::_source_fit::record.features": 3,
    "gbdraw/io/record_select.py::edited_crop_draw_order::record.features": 2,
    "gbdraw/io/record_select.py::reverse_records.reverse_feature::.sub_features": 1,
    "gbdraw/io/record_select.py::reverse_records::record.features": 3,
    "gbdraw/io/regions.py::_crop_record_to_region::record.features": 1,
    "gbdraw/io/regions.py::_origin_crossing_view::SeqFeature()": 1,
    "gbdraw/io/regions.py::_origin_crossing_view::record.features": 2,
    "gbdraw/io/regions.py::five_prime_cut_of_feature::record.features": 2,
    "gbdraw/legend/row_facts.py::producible_legend_rows::record.features": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits.in_source::record.features": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits::SeqFeature()": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits::record.features": 4,
    "gbdraw/web_support/feature_metadata.py::extract_features_from_records_payload::record.features": 2,
}


def _terminal(node: ast.AST) -> str:
    """The last name of an expression: ``a.b[0]`` -> ``b``, ``f(x)[0]`` -> ``f``."""
    while isinstance(node, (ast.Subscript, ast.Call)):
        node = node.value if isinstance(node, ast.Subscript) else node.func
    if isinstance(node, ast.Attribute):
        return node.attr
    return node.id if isinstance(node, ast.Name) else ""


def _is_record(node: ast.AST, annotated: dict[str, bool]) -> bool:
    name = _terminal(node)
    if isinstance(node, ast.Name) and name in annotated:
        return annotated[name]
    return name in RECORD_NAMES or name.endswith(("record", "records"))


class _Finder(ast.NodeVisitor):
    def __init__(self, path: str) -> None:
        self.path = path
        self.scope: list[str] = []
        # Per scope, the annotated parameters: whether their type is a SeqRecord.
        self.annotated: list[dict[str, bool]] = [{}]
        self.sites: Counter[str] = Counter()

    def _add(self, kind: str) -> None:
        self.sites[f"{self.path}::{'.'.join(self.scope) or '<module>'}::{kind}"] += 1

    def _scoped(self, node: ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef) -> None:
        annotated = dict(self.annotated[-1])
        if not isinstance(node, ast.ClassDef):
            arguments = node.args
            for arg in (*arguments.posonlyargs, *arguments.args, *arguments.kwonlyargs):
                annotated.pop(arg.arg, None)
                if arg.annotation is not None:
                    annotated[arg.arg] = "SeqRecord" in ast.unparse(arg.annotation)
        self.scope.append(node.name)
        self.annotated.append(annotated)
        self.generic_visit(node)
        self.annotated.pop()
        self.scope.pop()

    visit_FunctionDef = _scoped
    visit_AsyncFunctionDef = _scoped
    visit_ClassDef = _scoped

    def visit_Call(self, node: ast.Call) -> None:
        func = node.func
        if isinstance(func, ast.Attribute) and isinstance(func.value, ast.Name):
            fmt = node.args[1] if len(node.args) > 1 else None
            fasta = isinstance(fmt, ast.Constant) and fmt.value == "fasta"
            if func.value.id == "SeqIO" and func.attr in ("parse", "read") and not fasta:
                self._add(f"SeqIO.{func.attr}")
            if func.value.id == "GFF" and func.attr == "parse":
                self._add("GFF.parse")
        if _terminal(func) == "SeqFeature":
            self._add("SeqFeature()")
        self.generic_visit(node)

    def visit_Attribute(self, node: ast.Attribute) -> None:
        if node.attr == "sub_features":
            self._add(".sub_features")
        if node.attr == "features" and isinstance(node.ctx, ast.Load) and _is_record(node.value, self.annotated[-1]):
            self._add("record.features")
        self.generic_visit(node)


def _sites() -> Counter[str]:
    sites: Counter[str] = Counter()
    for path in sorted(PACKAGE.rglob("*.py")):
        if path == OWNER or "web" in path.relative_to(PACKAGE).parts[:1]:
            continue
        finder = _Finder(path.relative_to(ROOT).as_posix())
        finder.visit(ast.parse(path.read_text(encoding="utf-8"), filename=str(path)))
        sites.update(finder.sites)
    return sites


def test_feature_object_sites_only_shrink() -> None:
    found = _sites()
    new = {site: count for site, count in found.items() if count > SITES.get(site, 0)}
    assert not new, (
        "New places that build or read Biopython feature objects (read them from gbdraw.io.feature_table instead): "
        + ", ".join(sorted(new))
    )
    gone = {site: count for site, count in SITES.items() if found.get(site, 0) < count}
    assert not gone, "Feature object sites that are gone; lower or remove their SITES entries: " + ", ".join(sorted(gone))


def test_the_detector_finds_each_kind_of_site() -> None:
    finder = _Finder("example.py")
    finder.visit(ast.parse(
        "def f(record, records, crop, summary: RecordSummary, kept: SeqRecord, cfg, sources):\n"
        "    a = record.features\n"
        "    b = records[0].features\n"
        "    c = reverse_records(records)[0].features\n"
        "    d = crop.features + kept.features\n"
        "    e = summary.features\n"
        "    g = cfg.objects.features\n"
        "    h = sources.features\n"
        "    record.features = []\n"
        "    i = [part.sub_features for part in record.features]\n"
        "    j = SeqFeature(None, type='CDS')\n"
        "    k = Bio.SeqFeature.SeqFeature()\n"
        "    m = list(SeqIO.parse(handle, 'genbank')) + list(SeqIO.parse(handle, 'fasta'))\n"
        "    n = SeqIO.read(handle, file_format)\n"
        "    o = list(GFF.parse(handle))\n"
        "\n"
        "def g(summary):\n"
        "    return summary.features, [record.features for record in summary.records]\n"
    ))
    assert finder.sites == Counter({
        "example.py::f::record.features": 6, "example.py::f::.sub_features": 1, "example.py::f::SeqFeature()": 2,
        "example.py::f::SeqIO.parse": 1, "example.py::f::SeqIO.read": 1, "example.py::f::GFF.parse": 1,
        "example.py::g::record.features": 1,
    })
