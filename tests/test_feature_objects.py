"""Biopython feature objects are built in one place, and the code that reads them only shrinks.

:mod:`gbdraw.io.feature_table` reads the features of a GenBank or EMBL file into
a table and builds the ``SeqFeature`` of a row from it. Every other place that
builds feature objects or reads them from a record is a site that later steps
move to the table. This guard finds, outside that module and ``gbdraw/web/``:

- ``SeqIO.parse`` or ``SeqIO.read`` of a format other than a literal ``"fasta"``
  (they build the features of a GenBank or EMBL text again), by any attribute
  path that ends in ``SeqIO``, a name the module binds to ``Bio.SeqIO``, or a
  name imported from it;
- ``parse``, ``parse_records`` or ``feed`` of a Biopython flat-file scanner: the
  receiver constructs a class imported from ``Bio.GenBank.Scanner`` (or one of
  its scanner classes, or a class of the module derived from one), or is a name
  the module assigns such a construction;
- ``_flip`` or ``_shift`` called on a name that ends in ``feature`` or
  ``features`` (a ``SeqFeature`` method that builds a new feature; the same
  methods of a location build none);
- ``GFF.parse`` (BCBio's GFF3 reader, which ``gbdraw.io.gff3_records`` replaces);
- ``SeqFeature(`` construction;
- every use of ``.sub_features`` (the GFF3 feature hierarchy);
- reads of ``.features`` on a record: a parameter annotated with
  ``SeqRecord``, or a name ``rec``, ``crop``, ``recut`` or ``source``, or one
  that ends in ``record`` or ``records`` (an attribute, an item of it or a
  call's result) unless it is a parameter annotated with another type; and
  ``getattr(<such a record>, "features", ...)``, whatever a parameter of that
  name is annotated with (the spelling is used where the type does not say).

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
SEQIO = "Bio.SeqIO"
SCANNER_MODULE = "Bio.GenBank.Scanner"
SCANNER_CLASSES = {"InsdcScanner", "GenBankScanner", "EmblScanner", "_ImgtScanner"}
SCANNER_METHODS = {"parse", "parse_records", "feed"}

# file::function::kind -> number of sites. Today's sites; each later change that reads
# those features from the table lowers or removes its entry.
SITES: dict[str, int] = {
    "gbdraw/analysis/feature_density.py::_feature_parts::record.features": 1,
    "gbdraw/analysis/protein_colinearity.py::_iter_record_features::record.features": 2,
    "gbdraw/analysis/protein_colinearity.py::_source_read_parts::SeqFeature()": 1,
    "gbdraw/analysis/windows.py::keep_window_source::record.features": 1,
    "gbdraw/annotations/resolve.py::_feature_segments::record.features": 1,
    "gbdraw/api/input_summary.py::_record_feature_tallies::record.features": 1,
    "gbdraw/api/prepared.py::_owner_mismatch::record.features": 1,
    "gbdraw/api/prepared.py::_record_head::record.features": 1,
    "gbdraw/api/prepared.py::_record_stamp::record.features": 1,
    "gbdraw/api/prepared.py::_retained_bytes::record.features": 1,
    "gbdraw/api/record_planning.py::_detached_record::record.features": 1,
    "gbdraw/api/record_planning.py::_pending_records::record.features": 2,
    "gbdraw/api/record_planning.py::comparison_record_binding::record.features": 2,
    "gbdraw/comparisons/locate.py::locate_target::record.features": 1,
    "gbdraw/core/record_metadata.py::RecordContent.__init__::record.features": 1,
    "gbdraw/core/record_metadata.py::infer_record_source_metadata::record.features": 1,
    "gbdraw/core/sequence.py::check_feature_presence::record.features": 1,
    "gbdraw/crop_genbank.py::crop_and_shift_features::.sub_features": 1,
    "gbdraw/crop_genbank.py::crop_and_shift_features::SeqFeature()": 1,
    "gbdraw/crop_genbank.py::main::record.features": 1,
    "gbdraw/diagrams/linear/orthogroup_alignment.py::_features_by_source_index::record.features": 2,
    "gbdraw/features/colors.py::precompute_used_color_rules::record.features": 1,
    "gbdraw/features/factory.py::_build_feature_layers::record.features": 2,
    "gbdraw/features/ids.py::biological_feature_ids::record.features": 1,
    "gbdraw/features/ids.py::hash_source_features::record.features": 2,
    "gbdraw/features/ids.py::shared_source_feature_hashes::record.features": 1,
    "gbdraw/features/overrides.py::feature_override_lookup::record.features": 1,
    "gbdraw/features/placement.py::resolve_record_feature_inputs::record.features": 1,
    "gbdraw/features/source.py::SourceFeatureCatalog.stamp_copy::record.features": 2,
    "gbdraw/features/source.py::capture_source_features::record.features": 1,
    "gbdraw/features/source.py::drawn_source_features::record.features": 2,
    "gbdraw/io/comparison_sequences.py::read_comparison_sequence_file::SeqIO.parse": 1,
    "gbdraw/io/genome.py::_normalize_gff3_feature_list::.sub_features": 2,
    "gbdraw/io/genome.py::_normalize_gff3_multipart_features::record.features": 1,
    "gbdraw/io/genome.py::_state_gff3_topology::record.features": 1,
    "gbdraw/io/genome.py::filter_features_by_type::record.features": 1,
    "gbdraw/io/genome.py::load_gff_fasta::record.features": 1,
    "gbdraw/io/genome.py::parse_gff_fasta::GFF.parse": 1,
    "gbdraw/io/genome.py::parse_gff_fasta::record.features": 1,
    "gbdraw/io/genome.py::read_flat_file_records.parse::SeqIO.parse": 1,
    "gbdraw/io/genome.py::read_flat_file_records::record.features": 1,
    "gbdraw/io/genome.py::scan_features_recursive::.sub_features": 2,
    "gbdraw/io/genome.py::scan_features_recursive::SeqFeature()": 1,
    "gbdraw/io/record_fit.py::_fit_crop::record.features": 3,
    "gbdraw/io/record_fit.py::_fit_record.carried::.sub_features": 2,
    "gbdraw/io/record_fit.py::_fit_record::record.features": 3,
    "gbdraw/io/record_fit.py::_source_fit::record.features": 3,
    "gbdraw/io/record_select.py::edited_crop_draw_order::record.features": 2,
    "gbdraw/io/record_select.py::reverse_complemented_records.reverse_feature::.sub_features": 1,
    "gbdraw/io/record_select.py::reverse_complemented_records.reverse_feature::feature._flip()": 1,
    "gbdraw/io/record_select.py::reverse_complemented_records::record.features": 3,
    "gbdraw/io/regions.py::_crop_record_to_region::record.features": 1,
    "gbdraw/io/regions.py::_origin_crossing_view::SeqFeature()": 1,
    "gbdraw/io/regions.py::_origin_crossing_view::record.features": 2,
    "gbdraw/io/regions.py::five_prime_cut_of_feature::record.features": 2,
    "gbdraw/legend/row_facts.py::producible_legend_rows::record.features": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits.in_source::feature._shift()": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits.in_source::record.features": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits::SeqFeature()": 1,
    "gbdraw/session_request_codec.py::_with_crop_edits::record.features": 4,
    "gbdraw/web_support/catalog_sequences.py::_rule_rows::record.features": 1,
    "gbdraw/web_support/feature_metadata.py::_get_record_organism::record.features": 1,
    "gbdraw/web_support/feature_metadata.py::extract_features_from_records_payload::record.features": 2,
}


def _terminal(node: ast.AST) -> str:
    """The last name of an expression: ``a.b[0]`` -> ``b``, ``f(x)[0]`` -> ``f``."""
    while isinstance(node, (ast.Subscript, ast.Call)):
        node = node.value if isinstance(node, ast.Subscript) else node.func
    if isinstance(node, ast.Attribute):
        return node.attr
    return node.id if isinstance(node, ast.Name) else ""


def _named_record(node: ast.AST) -> bool:
    name = _terminal(node)
    return name in RECORD_NAMES or name.endswith(("record", "records"))


def _is_record(node: ast.AST, annotated: dict[str, bool]) -> bool:
    name = _terminal(node)
    if isinstance(node, ast.Name) and name in annotated:
        return annotated[name]
    return _named_record(node)


def _is_scanner_class(node: ast.AST, classes: set[str]) -> bool:
    return any((isinstance(part, ast.Name) and part.id in classes)
               or (isinstance(part, ast.Attribute) and part.attr in SCANNER_CLASSES) for part in ast.walk(node))


class _Finder(ast.NodeVisitor):
    def __init__(self, path: str) -> None:
        self.path = path
        self.scope: list[str] = []
        # Per scope, the annotated parameters: whether their type is a SeqRecord.
        self.annotated: list[dict[str, bool]] = [{}]
        self.sites: Counter[str] = Counter()
        # Per module: the names bound to Bio.SeqIO, the names of its functions, scanner classes and scanners.
        self.seqio_modules = {"SeqIO"}
        self.seqio_functions: dict[str, str] = {}
        self.scanner_classes: set[str] = set()
        self.scanners: set[str] = set()

    def visit_Module(self, node: ast.Module) -> None:
        for found in ast.walk(node):
            if isinstance(found, ast.Import):
                self.seqio_modules.update(alias.asname for alias in found.names if alias.name == SEQIO and alias.asname)
            if isinstance(found, ast.ImportFrom) and found.level == 0:
                for alias in found.names:
                    local = alias.asname or alias.name
                    if found.module == "Bio" and alias.name == "SeqIO":
                        self.seqio_modules.add(local)
                    if found.module == SEQIO and alias.name in ("parse", "read"):
                        self.seqio_functions[local] = alias.name
                    if found.module == SCANNER_MODULE:
                        self.scanner_classes.add(local)
            if isinstance(found, ast.ClassDef) and any(_is_scanner_class(base, self.scanner_classes) for base in found.bases):
                self.scanner_classes.add(found.name)
        for found in ast.walk(node):
            if isinstance(found, (ast.Assign, ast.AnnAssign, ast.NamedExpr)) and self._constructs_scanner(found.value):
                targets = found.targets if isinstance(found, ast.Assign) else [found.target]
                self.scanners.update(target.id for target in targets if isinstance(target, ast.Name))
        self.generic_visit(node)

    def _constructs_scanner(self, node: ast.AST | None) -> bool:
        return isinstance(node, ast.Call) and _is_scanner_class(node.func, self.scanner_classes)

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
        fmt = node.args[1] if len(node.args) > 1 else None
        fasta = isinstance(fmt, ast.Constant) and fmt.value == "fasta"
        seqio = (func.attr if isinstance(func, ast.Attribute) and func.attr in ("parse", "read")
                 and _terminal(func.value) in self.seqio_modules
                 else self.seqio_functions.get(func.id) if isinstance(func, ast.Name) else None)
        if seqio and not fasta:
            self._add(f"SeqIO.{seqio}")
        if isinstance(func, ast.Attribute):
            receiver = func.value
            if isinstance(receiver, ast.Name) and receiver.id == "GFF" and func.attr == "parse":
                self._add("GFF.parse")
            if func.attr in SCANNER_METHODS and (
                self._constructs_scanner(receiver) or (isinstance(receiver, ast.Name) and receiver.id in self.scanners)
            ):
                self._add(f"scanner.{func.attr}")
            if func.attr in ("_flip", "_shift") and _terminal(receiver).endswith(("feature", "features")):
                self._add(f"feature.{func.attr}()")
        if _terminal(func) == "SeqFeature":
            self._add("SeqFeature()")
        if (isinstance(func, ast.Name) and func.id == "getattr" and len(node.args) > 1
                and isinstance(node.args[1], ast.Constant) and node.args[1].value == "features"
                and (_named_record(node.args[0]) or _is_record(node.args[0], self.annotated[-1]))):
            self._add("record.features")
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
        "    p = getattr(record, 'features', ()), getattr(kept, 'features', None), getattr(cfg, 'features')\n"
        "    q = getattr(summary, 'features', ()), getattr(record, 'seq', None), getattr(record, name, ())\n"
        "\n"
        "def g(summary):\n"
        "    return summary.features, [record.features for record in summary.records]\n"
        "\n"
        "def h(record: Any, summary: Any):\n"
        "    return getattr(record, 'features', []), record.features, getattr(summary, 'features', [])\n"
    ))
    assert finder.sites == Counter({
        "example.py::f::record.features": 8, "example.py::f::.sub_features": 1, "example.py::f::SeqFeature()": 2,
        "example.py::f::SeqIO.parse": 1, "example.py::f::SeqIO.read": 1, "example.py::f::GFF.parse": 1,
        "example.py::g::record.features": 1, "example.py::h::record.features": 1,
    })


def test_the_detector_finds_scanner_parses_seqio_by_any_path_and_feature_flips() -> None:
    finder = _Finder("example.py")
    finder.visit(ast.parse(
        "import Bio.SeqIO\n"
        "import Bio.SeqIO as sio\n"
        "from Bio import SeqIO as seqio\n"
        "from Bio.SeqIO import parse, read as read_one\n"
        "from Bio.SeqIO.InsdcIO import _insdc_location_string\n"
        "from Bio.GenBank import Scanner\n"
        "from Bio.GenBank.Scanner import GenBankScanner, EmblScanner as Embl\n"
        "\n"
        "class Headers(GenBankScanner):\n"
        "    pass\n"
        "\n"
        "def f(handle, fmt, feature, source_feature, part, record, parser, text):\n"
        "    a = list(GenBankScanner().parse_records(handle))\n"
        "    scanner = (Headers if fmt == 'genbank' else Embl)(debug=0)\n"
        "    b = list(scanner.parse(handle)) + list(scanner.parse_records(handle))\n"
        "    scanner.feed(handle, consumer)\n"
        "    c = Scanner.EmblScanner().parse_records(handle)\n"
        "    d = list(Bio.SeqIO.parse(handle, 'genbank')) + [sio.read(handle, 'embl'), seqio.parse(handle, fmt)]\n"
        "    e = list(parse(handle, 'genbank')) + [read_one(handle, fmt)]\n"
        "    g = feature._flip(100), source_feature._shift(5)\n"
        "    # Not feature objects: other parsers, FASTA reads, location flips, scanner constants.\n"
        "    h = ScalarSpec.parse(text), parser.feed(text), json.parse(text), _insdc_location_string(part, 10)\n"
        "    i = list(Bio.SeqIO.parse(handle, 'fasta')), part._shift(3), record.location._flip(9)\n"
        "    j = _flat_scanner(fmt).HEADER_WIDTH, GenBankScanner.RECORD_START\n"
    ))
    assert finder.sites == Counter({
        "example.py::f::scanner.parse_records": 3, "example.py::f::scanner.parse": 1, "example.py::f::scanner.feed": 1,
        "example.py::f::SeqIO.parse": 3, "example.py::f::SeqIO.read": 2,
        "example.py::f::feature._flip()": 1, "example.py::f::feature._shift()": 1,
    })
