"""The whole text of a LOSAT FASTA is built only where a reply needs a string, and that list only shrinks.

:class:`gbdraw.comparisons.losat_fasta.LosatFasta` writes its bytes to a file and
hashes them a span at a time, so a search never holds a whole record sequence as
text. :meth:`LosatFasta.text` builds that whole text. This guard finds every
``.text()`` call (no arguments) in ``gbdraw/`` and in the Worker's Python helpers
(``PYTHON_HELPERS`` in ``gbdraw/web/js/app/python-helpers.js``) and compares the
calls per function with ``CALLERS``. A new caller fails: write the FASTA with
``write`` or hash it with ``digest`` instead. A caller that is gone fails too,
until its entry is removed here.
"""

from __future__ import annotations

import ast
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "gbdraw"
PYTHON_HELPERS = PACKAGE / "web" / "js" / "app" / "python-helpers.js"

# file::function -> number of .text() calls. Each is a reply that hands the FASTA on as a string.
CALLERS: dict[str, int] = {
    # Legacy raw-cache promotion compares a saved FASTA text.
    "gbdraw/analysis/protein_colinearity.py::proteins_to_fasta": 1,
    # An injected runner (the Web's LOSAT Wasm module) takes each side as text.
    "gbdraw/analysis/protein_colinearity.py::_search_losatp_record_pairs": 2,
    # JSON replies to the Web page, which passes the FASTA to the LOSAT Wasm module.
    "gbdraw/web_support/comparison_sequences.py::read_comparison_sequence_json": 1,
    "gbdraw/web_support/locate.py::locate_web_search_plan": 2,
    "gbdraw/web_support/record_spans.py::read_record_span_sequences": 1,
    "gbdraw/web_support/sequence_search.py::read_search_queries": 1,
    # The Worker's protein extraction reply, which the page passes to the LOSAT Wasm module.
    "gbdraw/web/js/app/python-helpers.js::extract_cds_protein_fasta": 1,
}


class _Finder(ast.NodeVisitor):
    def __init__(self, path: str) -> None:
        self.path = path
        self.scope: list[str] = []
        self.calls: Counter[str] = Counter()

    def _scoped(self, node: ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef) -> None:
        self.scope.append(node.name)
        self.generic_visit(node)
        self.scope.pop()

    visit_FunctionDef = _scoped
    visit_AsyncFunctionDef = _scoped
    visit_ClassDef = _scoped

    def visit_Call(self, node: ast.Call) -> None:
        if isinstance(node.func, ast.Attribute) and node.func.attr == "text" and not node.args and not node.keywords:
            self.calls[f"{self.path}::{'.'.join(self.scope) or '<module>'}"] += 1
        self.generic_visit(node)


def _sources() -> list[tuple[Path, str]]:
    sources = [(path, path.read_text(encoding="utf-8")) for path in sorted(PACKAGE.rglob("*.py"))]
    helpers = PYTHON_HELPERS.read_text(encoding="utf-8")
    sources.append((PYTHON_HELPERS, helpers.split("export const PYTHON_HELPERS = `", 1)[1].rsplit("\n`;", 1)[0]))
    return sources


def _calls() -> Counter[str]:
    calls: Counter[str] = Counter()
    for path, source in _sources():
        finder = _Finder(path.relative_to(ROOT).as_posix())
        finder.visit(ast.parse(source, filename=str(path)))
        calls.update(finder.calls)
    return calls


def test_losat_fasta_text_callers_only_shrink() -> None:
    found = _calls()
    new = {caller: count for caller, count in found.items() if count > CALLERS.get(caller, 0)}
    assert not new, (
        "New callers of LosatFasta.text() (write the FASTA with write() or hash it with digest() instead): "
        + ", ".join(sorted(new))
    )
    gone = {caller: count for caller, count in CALLERS.items() if found.get(caller, 0) < count}
    assert not gone, "Callers of LosatFasta.text() that are gone; lower or remove their CALLERS entries: " + ", ".join(
        sorted(gone))


def test_the_detector_counts_text_calls_per_function() -> None:
    finder = _Finder("example.py")
    finder.visit(ast.parse(
        "def f(fasta, node):\n"
        "    a = fasta.text()\n"
        "    b = node.text\n"
        "    c = fasta.text(1)\n"
        "    def g():\n"
        "        return fasta.text()\n"
    ))
    assert finder.calls == Counter({"example.py::f": 1, "example.py::f.g": 1})
