"""The records of a GFF3 file: gbdraw's reader of GFF3 lines, which fills one ``FeatureTable`` per record.

The rules are BCBio-GFF 0.7.1's (``BCBio/GFF/GFFParser.py``), ported so that
the records, their features and the errors (type and message) are the ones
``GFF.parse`` gives, quirks included: the line map (``_gff_line_map``: columns,
"." as no value, attribute split with ``_split_keyvals`` and
``_merge_keyvals``, GFF2 nesting with ``_nest_gff2_features``), the assembly
(``_results_to_features``: annotations, flat features, parents and children
with the duplicate-ID remap of ``_MultiIDRemapper``, orphans and inferred
parents, the ``##FASTA`` records, directives) and the record order (sorted by
id). gbdraw's own rules on top: the repair of attribute columns that mix
``;`` and `` ;`` separators (on the lines before ``##FASTA``), the INSDC spelling
of feature types (``canonical_feature_type``), the join of the rows that
share a type and an ID into one feature of several parts (multipart
normalization; a group met under two parents is joined once), the reading of
three kinds of row that make BCBio refuse the whole file: a "." attribute
column has no attributes, a child outside each row of its parent's shared ID
goes to the first of them, and a row whose start is past its end is left out
and kept on its record (``Gff3RowLeftOut``), which exists for it, so the input
summary names it; and IDs resolved within a sequence: a Parent names the
feature of that ID on the child's sequence (the record its column 1 goes to, so
"gi|9626243|ref|NC_001416.1|" and "NC_001416.1" are one), as a GFF3 Parent
shares its child's seqid, and an ID found only on another sequence is a missing
parent there, so that IDs repeated on two sequences (per-contig gene predictions
concatenated) stay apart, the duplicate-ID remap counts the rows of one
sequence, and children of a missing parent get it per sequence (BCBio resolves
IDs over the whole file), on the earliest-made of their records where one
sequence is two (BCBio chooses one by string hash); and a row is placed once
under each parent it names, and top-level once when none holds it (BCBio places
it once per Parent value, and once more for each missing parent).

bcbio-gff 0.7.1, whose GFF3 parsing rules this module ports, is distributed
under the Biopython License Agreement; its text is in ``LICENSE_BCBIO_GFF.txt``.

The read has two layers. ``gff3_nodes`` reads the lines into assembled nodes
and each record's table, building no ``SeqFeature`` and no qualifier dict for
an ordinary GFF3 row (it keeps the row's attribute column). ``build_features``
builds the ``SeqFeature`` tree from the nodes: each node's qualifiers once, and
one feature per node, so that a node under two parents is one object, as in
BCBio's tree.
"""

from __future__ import annotations

import collections
import itertools
import logging
import operator
import re
import urllib.parse
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from typing import NamedTuple, cast

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.io.feature_table import (
    GFF3_ROWS_LEFT_OUT_ANNOTATION,
    FeatureColumns,
    FeatureTable,
    Gff3RowLeftOut,
    Gff3RowOfParentElsewhere,
)
from gbdraw.io.input_text import canonical_feature_type
from gbdraw.io.record_sequences import fasta_header_records

__all__ = ["Gff3Node", "Gff3Nodes", "Gff3Record", "build_features", "gff3_nodes", "read_gff3_records"]

logger = logging.getLogger(__name__)

Qualifiers = dict[str, list[str]]
Part = tuple[int, int, int | None]  # start (0-based), end, strand
DirectiveValue = str | tuple[str | int, ...]

_GFF3_KEY = re.compile(r"\w+=")
_STRANDS: dict[str | None, int | None] = {"+": 1, "-": -1, "?": None, None: None}
_EXTRA_KEYS = ("source", "score", "phase")
_LOCATING_KEYS = frozenset(("ID", "Parent"))  # the qualifiers layer one reads from an ordinary row
_KEY_SPLIT = operator.methodcaller("split", "=")
_GFF2_CHILD_TYPES = ("intron", "exon", "three_prime_UTR", "coding_exon", "five_prime_UTR", "CDS", "stop_codon",
                     "start_codon")


# --- Qualifier sources: what a node's qualifiers are built from ---------------------------------------------------


@dataclass(eq=False, slots=True)
class _LineQualifiers:
    """The qualifiers of an ordinary GFF3 row, built when its feature is: from its attribute column."""

    attributes: str | None  # column 9; None: the row has 8 columns
    extra: tuple[str | None, str | None, str | None]  # columns 2, 6 and 8: source, score, phase
    drop_id: bool  # the row names itself as its parent: BCBio deletes its ID
    parents: list[str] | None  # the Parent values, remapped in place (a child row)


# An ordinary row's qualifiers, built when its feature is; qualifiers built while reading (a GFF2 row, an inferred
# parent); or a multipart feature's members' sources, merged when it is built.
QualifierSource = _LineQualifiers | Qualifiers | tuple["QualifierSource", ...]


@dataclass(eq=False, slots=True)
class Gff3Node:
    """One feature of the tree while it is assembled (BCBio's ``SeqFeature``), mutated as BCBio mutates it."""

    type: str  # canonical
    id: str  # the feature's id
    qualifier_id: str | None  # the first value of its ID qualifier, None without one
    parts: list[Part]
    joined: bool  # several parts, joined
    qualifiers: QualifierSource
    children: list[Gff3Node]


class Gff3Nodes(NamedTuple):
    """A record read into nodes: the record without features, its top-level nodes, its table, and its rows of parents
    elsewhere (``Gff3Record.parents_elsewhere``)."""

    record: SeqRecord
    nodes: list[Gff3Node]
    table: FeatureTable
    parents_elsewhere: tuple[Gff3RowOfParentElsewhere, ...] = ()


class Gff3Record(NamedTuple):
    """A record of a GFF3 file and its feature table (rows in preorder, a node under two parents twice).

    ``parents_elsewhere``: for a record the reader made only for rows whose Parent is on another record, each such row
    with that record (empty for any other record). It is not on the record itself, which reads as BCBio's: when the
    FASTA file has no sequence for the record, the merge (``merge_gff_fasta_records``) leaves the rows out on their
    parents' records instead of refusing the file."""

    record: SeqRecord
    table: FeatureTable
    parents_elsewhere: tuple[Gff3RowOfParentElsewhere, ...] = ()


# --- Lines: gbdraw's repair, then BCBio's line stream ---------------------------------------------------------------


def _repaired_attributes(column: str) -> str:
    if " ;" not in column or "=" not in column.split(";", 1)[0]:
        return column
    return ";".join(part.strip() for part in column.split(";"))


def _repaired(pieces: Iterator[str]) -> Iterator[str]:
    """gbdraw's repair of attribute columns that mix separators, on the pieces before a ``##FASTA`` piece."""

    for piece in pieces:
        if piece.startswith("##FASTA"):
            yield piece
            yield from pieces
            return
        if " ;" in piece and not piece.startswith("#") and piece.count("\t") >= 8:
            columns = piece.rstrip("\r\n").split("\t")
            attributes = _repaired_attributes(columns[8])
            if attributes != columns[8]:
                columns[8] = attributes
                piece = "\t".join(columns) + "\n"
        yield piece


# --- The line map: BCBio's _gff_line_map and _split_keyvals ---------------------------------------------------------


@dataclass(eq=False, slots=True)
class _Located:
    """A line with a location: BCBio's feature dict."""

    rec_id: str | None
    start: int
    end: int
    strand: int | None
    type: str  # canonical
    id: str  # remapped in place when the ID is a duplicate
    qualifier_id: str | None
    parents: list[str] | None
    qualifiers: QualifierSource


class _Annotation(NamedTuple):
    rec_id: str | None
    qualifiers: Qualifiers


@dataclass(slots=True)
class _MappedLines:
    annotations: list[_Annotation] = field(default_factory=list)
    features: list[_Located] = field(default_factory=list)
    parents: list[_Located] = field(default_factory=list)
    children: list[_Located] = field(default_factory=list)
    directives: list[str] = field(default_factory=list)
    types: dict[str | None, str] = field(default_factory=dict)  # the canonical type of each type as written
    names: dict[str | None, str | None] = field(default_factory=dict)  # one object per sequence id and per source
    left_out: list[tuple[str | None, Gff3RowLeftOut]] = field(default_factory=list)  # each row's sequence id and row


def _merge_keyvals(parts: list[list[str]]) -> list[list[str]]:
    out: list[list[str]] = []
    for i, p in enumerate(parts):
        if i > 0 and len(p) == 1 and p[0].endswith('"') and not p[0].startswith('"'):
            if out[-1][-1].startswith('"'):
                prev_p = out.pop(-1)
                prev_p[-1] = "%s; %s" % (prev_p[-1], p[0])
                out.append(prev_p)
        else:
            out.append(p)
    return out


def _gff3_pairs(items: list[list[str]]) -> list[tuple[str, str]]:
    return [(item[0], item[1]) if len(item) == 2 else _lone_key(item) for item in items]


def _lone_key(item: list[str]) -> tuple[str, str]:
    assert len(item) == 1, item
    return item[0], ""


def _attribute_items(column: str | None) -> tuple[list[tuple[str, str]], bool]:
    """The (key, value) items of an attribute column and whether it is GFF2, as ``_split_keyvals`` splits them.

    A column of "." (None) has no items, as the GFF3 specification writes an empty column, and as a row without
    column 9 reads; BCBio refuses the file there (``_split_keyvals(None)`` returns one value where two are unpacked).
    """

    if column is None:
        return [], False
    if column[-1] == ";":
        column = column[:-1]
    parts = column.split(" ; ") if " ; " in column else list(map(str.strip, column.split(";")))
    if _GFF3_KEY.match(parts[0]):
        items = list(map(_KEY_SPLIT, parts))
        return _gff3_pairs(_merge_keyvals(items) if '"' in column else items), False
    pieces = [(p[1:] if p and p[0] == ";" else p).strip().split(" ") for p in parts]
    return [(p[0], " ".join(p[1:])) for p in pieces], True


def _qualifiers(pairs: Sequence[tuple[str, str]]) -> Qualifiers:
    """The qualifiers of items, as ``_split_keyvals`` builds them: quotes, commas, "true", unquoting."""

    quals: Qualifiers = {}
    unquote = urllib.parse.unquote
    for key, val in pairs:
        if len(val) > 0 and val[0] == '"' and val[-1] == '"':
            val = val[1:-1]
            values = [val]
        else:
            values = [v for v in val.split(",") if v] if "," in val else [val]
        if not val:
            values = ["true"]
        elif "%" in val:  # unquote returns a value without "%" as it is
            values = [unquote(v) for v in values]
        known = quals.get(key)
        if known is None:
            quals[key] = values
        else:
            known.extend(values)
    return quals


def _full_qualifiers(pairs: Sequence[tuple[str, str]], extra: tuple[str | None, str | None, str | None]) -> Qualifiers:
    quals = _qualifiers(pairs)
    for key, value in zip(_EXTRA_KEYS, extra):
        if value:
            quals.setdefault(key, []).append(value)
    return quals


def _line_qualifiers(source: _LineQualifiers) -> Qualifiers:
    pairs = _attribute_items(source.attributes)[0]
    quals = _full_qualifiers(pairs, source.extra)
    if source.drop_id:
        del quals["ID"]
    if source.parents is not None:
        quals["Parent"] = source.parents
    return quals


def _gff2_nested_id(raw_type: str | None, line_id: str, quals: Qualifiers) -> str:
    """``_nest_gff2_features``: Parent from a transcript or protein id, WormBase's Transcript and CDS."""

    for transcript_id in ("transcript_id", "transcriptId", "proteinId"):
        if transcript_id in quals:
            quals["Parent"] = quals[transcript_id]
            break
    for flat_name in ("Transcript", "CDS"):
        if flat_name in quals:
            if raw_type == flat_name:
                if not line_id:
                    line_id = quals[flat_name][0]
                    quals["ID"] = [line_id]
            elif raw_type in _GFF2_CHILD_TYPES:
                quals["Parent"] = quals[flat_name]
            break
    return line_id


def _self_parent(parents: list[str] | None, line_id: str) -> bool:
    return parents is not None and line_id in parents


def _gff3_located(columns: list[str | None], pairs: list[tuple[str, str]], start: int, end: int,
                  feature_type: str) -> _Located:
    located = _qualifiers([pair for pair in pairs if pair[0] in _LOCATING_KEYS])
    ids = located.get("ID")
    line_id = (ids if ids is not None else [""])[0]
    parents = located.get("Parent")
    drop_id = _self_parent(parents, line_id)
    if drop_id:
        line_id = ""
    extra = (columns[1], columns[5], columns[7])
    source = _LineQualifiers(columns[8] if len(columns) > 8 else None, extra, drop_id, parents)
    qualifier_id = None if drop_id or not ids else ids[0]
    return _Located(columns[0], start, end, _STRANDS.get(columns[6]), feature_type, line_id, qualifier_id, parents,
                    source)


def _gff2_located(columns: list[str | None], pairs: list[tuple[str, str]], start: int, end: int,
                  feature_type: str) -> _Located:
    quals = _full_qualifiers(pairs, (columns[1], columns[5], columns[7]))
    line_id = quals.get("ID", [""])[0]
    strand = _STRANDS.get(columns[6])
    line_id = _gff2_nested_id(columns[2], line_id, quals)
    if _self_parent(quals.get("Parent"), line_id):
        line_id = ""
        del quals["ID"]
    first_ids = quals.get("ID")
    return _Located(columns[0], start, end, strand, feature_type, line_id, first_ids[0] if first_ids else None,
                    quals.get("Parent"), quals)


def _map_columns(line: str, mapped: _MappedLines) -> None:
    parts = line.split("\t")
    assert len(parts) >= 8, line
    columns: list[str | None] = [None if p == "." else p for p in parts]
    names = mapped.names
    columns[0] = names.setdefault(columns[0], columns[0])
    columns[1] = names.setdefault(columns[1], columns[1])
    pairs, is_gff2 = _attribute_items(columns[8]) if len(parts) > 8 else ([], False)
    first, last = columns[3], columns[4]
    if not (first and last):
        mapped.annotations.append(_Annotation(columns[0], _full_qualifiers(pairs, (columns[1], columns[5], columns[7]))))
        return
    feature_type = mapped.types.get(columns[2])
    if feature_type is None:
        feature_type = mapped.types[columns[2]] = canonical_feature_type(str(columns[2]))
    located = (_gff2_located if is_gff2 else _gff3_located)(columns, pairs, int(first) - 1, int(last), feature_type)
    if located.start > located.end:
        # No location holds the row (Biopython's SimpleLocation refuses it, and BCBio the whole file with it); its
        # record keeps it, and its children are children of a missing parent.
        mapped.left_out.append((columns[0], Gff3RowLeftOut(feature_type, parts[3], parts[4], located.qualifier_id)))
        return
    if located.parents is not None:
        mapped.children.append(located)
    elif located.id:
        mapped.parents.append(located)
    else:
        mapped.features.append(located)


def _map_line(line: str, mapped: _MappedLines) -> bool:
    """Map one line into ``mapped``; True at the ``##FASTA`` directive, where BCBio stops reading lines."""

    line = line.strip()
    if line[:2] == "##":
        mapped.directives.append(line[2:])
        return line[2:] == "FASTA"
    if line and line[0] != "#":
        _map_columns(line, mapped)
    return False


# --- Assembly: BCBio's _results_to_features onto nodes --------------------------------------------------------------


@dataclass(eq=False, slots=True)
class _Rec:
    record: SeqRecord
    length: int  # the length of its unknown sequence (a ##FASTA record's, its own)
    nodes: list[Gff3Node]
    left_out: list[Gff3RowLeftOut] = field(default_factory=list)
    # the rows of a record made only for rows whose Parent is on another record, each with that record
    # (``_mark_rows_of_parents_elsewhere``); empty for another record
    parents_elsewhere: list[Gff3RowOfParentElsewhere] = field(default_factory=list)


def _name_parts(name: str) -> list[str]:
    """The parts of a piped name ("gi|9626243|ref|NC_001416.1|") after the first, stripped, the empty ones left out."""

    return [part for part in (x.strip() for x in name.split("|")[1:]) if part]


def _piped(name: str | None) -> bool:
    return bool(name) and cast(str, name).find("|") > 0


@dataclass(slots=True)
class _Names:
    """The ids of the records made so far, and which of them name one sequence: the one place that decides it.

    ``match`` is BCBio's ``_get_matching_record_id``: an id itself; for a piped id, the first of its parts that is an
    id; for another, the first piped id that has it as a part, from an index of the parts (part -> the first id that
    has it) instead of BCBio's scan of every id, which made a file of many sequences read in quadratic time. BCBio's
    scan stops with an AttributeError at a record without an id before the match; ``met_no_id`` notes it, and the
    read raises it unless that record is one dev never made (``_check_no_id_met``). ``sequence`` is the sequence a record is on for the Parent lookup: piped ids that
    share their accession (the last part: "gi|9626243|ref|NC_001416.1|" and "ref|NC_001416.1|"), which BCBio makes
    two records of, are one sequence, the first of them; "gi|1|ref|A|" and "gi|2|ref|B|" share only a tag.
    """

    ids: dict[str | None, int] = field(default_factory=dict)  # each id: its place in the order
    by_part: dict[str, str] = field(default_factory=dict)
    by_accession: dict[str, str] = field(default_factory=dict)
    met_no_id: bool = False

    def add(self, rec_id: str | None) -> None:
        self.ids.setdefault(rec_id, len(self.ids))
        if _piped(rec_id) and (parts := _name_parts(cast(str, rec_id))):
            for part in parts:
                self.by_part.setdefault(part, cast(str, rec_id))
            self.by_accession.setdefault(parts[-1], cast(str, rec_id))

    def match(self, find_id: str | None) -> str | None:
        if find_id in self.ids:
            return find_id
        if _piped(find_id):
            return next((part for part in _name_parts(cast(str, find_id)) if part in self.ids), None)
        match_id = self.by_part.get(find_id) if find_id else None
        no_id = self.ids.get(None)
        if no_id is not None and (match_id is None or self.ids[match_id] > no_id):
            self.met_no_id = True
        return match_id

    def place(self, rec_id: str | None) -> int | None:
        """The place in the order of the record ``rec_id`` goes to (``_get_rec``'s match), None before it is made;
        ``match`` without noting ``met_no_id``: the record is compared, not got."""

        met_no_id = self.met_no_id
        match_id = self.match(rec_id)
        self.met_no_id = met_no_id
        return self.ids[match_id] if match_id else None

    def sequence(self, rec_id: str | None) -> str | None:
        parts = _name_parts(cast(str, rec_id)) if _piped(rec_id) else []
        return self.by_accession.get(parts[-1], rec_id) if parts else rec_id

    def copy(self) -> _Names:
        return _Names(dict(self.ids), dict(self.by_part), dict(self.by_accession))


@dataclass(slots=True)
class _Base:
    """The records of the file by id, in the order they are made, and their ids."""

    recs: dict[str | None, _Rec] = field(default_factory=dict)
    names: _Names = field(default_factory=_Names)

    def add(self, rec_id: str | None, rec: _Rec) -> None:
        self.recs[rec_id] = rec
        self.names.add(rec_id)
_Key = tuple[str | None, str]  # a sequence (``_record_ids``) and an ID on it
_Children = dict[_Key, list[Gff3Node]]  # the rows that name each parent, on the parent's record
_TopLevel = dict[_Key, list[_Located]]  # the top-level rows of each ID on each sequence


def _get_rec(base: _Base, rec_id: str | None, max_loc: int) -> _Rec:
    match_id = base.names.match(rec_id)
    if match_id:
        rec = base.recs[match_id]
        rec.length = max([max_loc, rec.length])
        return rec
    rec = _Rec(SeqRecord(Seq(None, length=max_loc), rec_id), max_loc, [])
    base.add(rec_id, rec)
    return rec


def _add_ann_to_rec(record: SeqRecord, key: str, vals: list[str] | list[DirectiveValue]) -> None:
    annotations = record.annotations
    if key in annotations:
        annotations[key].extend(vals)
    else:
        annotations[key] = vals


def _get_feature(line: _Located) -> Gff3Node:
    return Gff3Node(line.type, line.id, line.qualifier_id,
                    [(line.start, line.end, line.strand)], False, line.qualifiers, [])


def _add_toplevel_feature(base: _Base, line: _Located) -> Gff3Node:
    node = _get_feature(line)
    _get_rec(base, line.rec_id, line.end).nodes.append(node)
    return node


def _holding(parents: list[_Located], line: _Located) -> int:
    """The index of the first of ``parents``, the top-level rows of one ID, whose span holds ``line``; 0 when none
    does, as with one parent: the rows that share an ID are one feature in GFF3, such as a trans-spliced gene whose
    child spans its rows or the origin, and the multipart normalization joins rows of one type into it. BCBio refuses
    the file there ("Did not find remapped ID location")."""

    return next((index for index, parent in enumerate(parents)
                 if line.start >= parent.start and line.end <= parent.end), 0)


def _remap_id(base_id: str, parents: list[_Located], line: _Located) -> str:
    """``_MultiIDRemapper.remap_id``: the id of the row ``_holding`` chooses among ``parents``, the top-level rows of
    the base id on one sequence (BCBio counts the rows of the whole file)."""

    index = _holding(parents, line)
    return "%s_%s" % (base_id, index + 1) if index > 0 else base_id


def _record_ids(base: _Base, lines: Iterable[_Located]) -> dict[str | None, str | None]:
    """The sequence each sequence id of ``lines`` is on for the Parent lookup: of the record it goes to
    (``_get_rec``'s match, as the records are made in the order of ``lines`` after those of ``base``: one sequence
    spelled two ways that BCBio matches is one record), ``_Names.sequence``. A row without a Parent value makes no
    record (BCBio drops it)."""

    known = base.names.copy()
    record_ids: dict[str | None, str | None] = {}
    for line in lines:
        if line.rec_id not in record_ids and line.parents != []:
            match_id = known.match(line.rec_id)
            if not match_id:
                known.add(line.rec_id)
            record_ids[line.rec_id] = known.sequence(match_id or line.rec_id)
    return record_ids


def _top_level(parents: list[_Located], record_ids: dict[str | None, str | None]) -> _TopLevel:
    """The top-level rows of each ID on each sequence before the remap (BCBio's ``_identify_dup_ids``, per
    sequence)."""

    top_level: _TopLevel = collections.defaultdict(list)
    for parent in parents:
        top_level[(record_ids[parent.rec_id], parent.id)].append(parent)
    return dict(top_level)


@dataclass(slots=True)
class _DotParents:
    """Where the Parent of a child row with "." in column 1 is, for a file that has such a row: "." names no sequence,
    so the row is on its parent's, as BCBio placed it (it looks a Parent up over the whole file). The parent's sequence
    is that of the row of its ID: a top-level row (the one ``_holding`` chooses among them), else a child row (for a
    "." row, its own parent's, nested "." rows too); None for a missing parent (the row is on the "." record, as in
    BCBio, which refuses the file then: a record without an id sorts with the others)."""

    record_ids: dict[str | None, str | None]
    top_level: dict[str, list[_Located]] = field(default_factory=dict)  # each ID: its top-level rows, in file order
    rows: dict[str, tuple[str | None, tuple[str, ...], _Located]] = field(default_factory=dict)  # each child ID: the
    # first child row of it, with its sequence id and its Parent values before the remap

    @classmethod
    def of(cls, parents: list[_Located], children: list[_Located],
           record_ids: dict[str | None, str | None]) -> _DotParents | None:
        if all(line.rec_id is not None for line in children):
            return None
        dots = cls(record_ids)
        for line in parents:
            dots.top_level.setdefault(line.id, []).append(line)
        for line in children:
            if line.id and line.parents:  # a row without a Parent value is dropped (``_record_ids``)
                dots.rows.setdefault(line.id, (line.rec_id, tuple(line.parents), line))
        return dots

    def sequence(self, parent_id: str, line: _Located, seen: frozenset[str] = frozenset()) -> str | None:
        rows = self.top_level.get(parent_id)
        if rows:
            return self.record_ids[rows[_holding(rows, line)].rec_id]
        if parent_id not in self.rows:
            return None
        rec_id, grandparents, row = self.rows[parent_id]
        if rec_id is not None or parent_id in seen:
            return self.record_ids[rec_id]
        return next((sequence for grandparent in grandparents
                     if (sequence := self.sequence(grandparent, row, seen | {parent_id})) is not None), None)


def _parent_key(top_level: _TopLevel, parent_id: str, line: _Located, record_id: str | None,
                dots: _DotParents | None) -> _Key:
    """The feature a child's Parent value names: the one of that ID on the child's sequence, ``record_id`` (a GFF3
    Parent shares its child's seqid; an ID only on another sequence is a missing parent on this one), or for a child
    with "." in column 1, on its parent's (``_DotParents``); among the top-level rows of the ID there, the one
    ``_remap_id`` chooses."""

    if line.rec_id is None and dots is not None:
        record_id = dots.sequence(parent_id, line)
    same_id = top_level.get((record_id, parent_id))
    return record_id, parent_id if same_id is None else _remap_id(parent_id, same_id, line)


@dataclass(slots=True)
class _Placing:
    """The rows still to place, by the parent each names, and the rows placed so far; and the path being placed (the
    nodes whose children are being put), which a cycle of Parent values meets again."""

    children: _Children
    rec_ids: dict[Gff3Node, str | None]  # each child's sequence id (column 1)
    placed: set[Gff3Node] = field(default_factory=set)
    path: set[Gff3Node] = field(default_factory=set)
    orphans: dict[Gff3Node, str] = field(default_factory=dict)  # each node top-level for a missing parent: its ID
    inferred: set[Gff3Node] = field(default_factory=set)  # the inferred parents


def _add_children_to_parent(record_id: str | None, node: Gff3Node, placing: _Placing) -> None:
    """Put under ``node``, a feature on sequence ``record_id``, the children that name it (each once: BCBio deletes
    an ID's children when they are used), each with its own children; ``placing.placed`` gains each child put.

    A cycle of Parent values is cut where it meets the path again (BCBio nests it without end): a child that is a
    node above is not put again, and the children of a key being put are taken before, so a row of that ID below
    gets none.
    """

    children = placing.children.pop((record_id, node.id), None)
    if children is not None:
        placing.path.add(node)
        ready: list[Gff3Node] = []
        for child in children:
            if child not in placing.path:
                _add_children_to_parent(record_id, child, placing)
                ready.append(child)
        node.children.extend(ready)
        placing.placed.update(ready)
        placing.path.remove(node)


def _prepared_children(lines: list[_Located], top_level: _TopLevel, record_ids: dict[str | None, str | None],
                       dots: _DotParents | None) -> _Placing:
    children_prep: _Children = collections.defaultdict(list)
    rec_ids: dict[Gff3Node, str | None] = {}
    for line in lines:
        node = _get_feature(line)
        rec_ids[node] = line.rec_id
        parents = cast(list[str], line.parents)
        for pindex, pid in enumerate(parents):
            key = _parent_key(top_level, pid, line, record_ids[line.rec_id], dots)
            parents[pindex] = key[1]  # the remapped ID, as BCBio writes it into the Parent qualifier
            siblings = children_prep[key]
            if not siblings or siblings[-1] is not node:  # a parent named twice holds the row once
                siblings.append(node)
    return _Placing(dict(children_prep), rec_ids)


def _add_missing_parent(base: _Base, key: _Key, cur_children: list[Gff3Node],
                        rec_ids: dict[Gff3Node, str | None]) -> Gff3Node:
    """The inferred parent ``key`` of children, on the earliest-made of their records (``rec_ids``: each child's
    sequence id; those not made yet after the others, by their first child). They differ only where one sequence is two
    records; BCBio takes one by string hash, the same for every inferred parent of the file, so this is one of its
    answers and the same on every run."""

    children_rec_ids = list(dict.fromkeys(rec_ids[c] for c in cur_children))
    places = {child_rec_id: base.names.place(child_rec_id) for child_rec_id in children_rec_ids}
    rec_id = min(children_rec_ids, key=lambda child_rec_id: (places[child_rec_id] is None, places[child_rec_id] or 0))
    child_strands = list(set(c.parts[0][2] for c in cur_children))
    inferred_strand = child_strands[0] if len(child_strands) == 1 else None
    start = min([c.parts[0][0] for c in cur_children])
    end = max([c.parts[0][1] for c in cur_children])
    parent_id = key[1]
    line = _Located(rec_id, start, end, inferred_strand, canonical_feature_type("inferred_parent"),
                    parent_id, parent_id, None, {"ID": [parent_id]})
    return _add_toplevel_feature(base, line)


def _add_orphans(base: _Base, placing: _Placing) -> None:
    """Children whose parent is not on their sequence: one is a top-level feature on its record, several get an
    inferred parent; ``placing.orphans`` gains each.

    A child alone under a missing ID becomes top-level only when nothing else holds it (a feature of the file, an
    inferred parent, or a row under either: ``placing.placed`` holds those placed so far, and gains the children of the
    inferred parents to come) and only once: BCBio placed it once per missing parent it names.
    """

    children, placed = placing.children, placing.placed
    placed.update(child for cur_children in children.values() if len(cur_children) > 1 for child in cur_children)
    while len(children) > 0:
        key, cur_children = next(itertools.islice(children.items(), 1))
        if len(cur_children) == 1:
            child = cur_children[0]
            if child not in placed:
                placed.add(child)
                _get_rec(base, placing.rec_ids[child], child.parts[0][1]).nodes.append(child)
                placing.orphans[child] = key[1]
            del children[key]
        else:
            node = _add_missing_parent(base, key, cur_children, placing.rec_ids)
            placing.orphans[node] = key[1]
            placing.inferred.add(node)
            _add_children_to_parent(key[0], node, placing)


def _add_parent_child_features(base: _Base, parents: list[_Located], children_lines: list[_Located]) -> _Placing:
    record_ids = _record_ids(base, itertools.chain(parents, children_lines))
    top_level = _top_level(parents, record_ids)
    placing = _prepared_children(children_lines, top_level, record_ids,
                                 _DotParents.of(parents, children_lines, record_ids))
    for line in parents:
        record_id = record_ids[line.rec_id]
        line.id = _remap_id(line.id, top_level[(record_id, line.id)], line)
        _add_children_to_parent(record_id, _add_toplevel_feature(base, line), placing)
    if placing.children:
        _add_orphans(base, placing)
    return placing


def _preorder(nodes: list[Gff3Node]) -> Iterator[Gff3Node]:
    for node in nodes:
        yield node
        yield from _preorder(node.children)


def _mark_rows_of_parents_elsewhere(base: _Base, placing: _Placing, named: set[str | None]) -> None:
    """Give ``_Rec.parents_elsewhere`` to each record made only for rows whose Parent is on another record: each
    top-level node is there for a missing parent whose ID a row of another record has (OV-4867: the row stays on its
    own sequence, where dev drew it under that row), and no row of the record's own named it (``named``: annotation
    rows, rows left out). The FASTA merge leaves such a record's rows out when it has no sequence data; dev never made
    the record."""

    holders: dict[str, dict[str | None, None]] = {}  # each ID: the records whose rows have it, in record order
    for rec_id, rec in base.recs.items():
        for node in _preorder(rec.nodes):
            if node not in placing.inferred:
                holders.setdefault(node.id, {})[rec_id] = None
    for rec_id, rec in base.recs.items():
        held = [holders.get(parent_id, {}) if (parent_id := placing.orphans.get(node)) is not None else {}
                for node in rec.nodes]
        if rec_id in named or not rec.nodes or not all(held) or any(rec_id in records for records in held):
            continue
        sequence = "." if rec_id is None else rec_id
        for node, records in zip(rec.nodes, held):
            rows = dict.fromkeys(row for row in _preorder([node]) if row not in placing.inferred)
            rec.parents_elsewhere.extend(
                Gff3RowOfParentElsewhere(next(iter(records)), Gff3RowLeftOut(
                    row.type, str(row.parts[0][0] + 1), str(row.parts[0][1]), row.qualifier_id, sequence))
                for row in rows)


def _add_seqs(base: _Base, fasta: list[SeqRecord]) -> None:
    for rec in base.recs.values():  # BCBio raised the length in place; the seq setter's len() refuses one beyond int64
        rec.record = SeqRecord(Seq(None, length=rec.length), rec.record.id, annotations=rec.record.annotations)
    for fasta_record in fasta:
        match_id = base.names.match(fasta_record.id)
        if match_id:
            base.recs[match_id].record.seq = fasta_record.seq
        else:
            base.add(fasta_record.id, _Rec(fasta_record, len(fasta_record.seq), []))


def _check_no_id_met(base: _Base) -> None:
    """BCBio's error where its scan of the record ids met the record without an id (``_Names.match``), unless that
    record holds only rows whose parents are elsewhere: dev placed them under those parents and made no such record."""

    no_id = base.recs.get(None)
    if base.names.met_no_id and not (no_id is not None and no_id.parents_elsewhere):
        raise AttributeError("'NoneType' object has no attribute 'find'")


def _add_directives(base: _Base, directives: list[str]) -> None:
    dir_keyvals: dict[str, list[DirectiveValue]] = collections.defaultdict(list)
    for directive in directives:
        parts = directive.split()
        if len(parts) > 1:
            key = parts[0]
            val: DirectiveValue = parts[1] if len(parts) == 2 else tuple(parts[1:])
            if key == "sequence-region":  # 0-based; ``val`` may be a string here, as in BCBio
                if len(val) == 2:
                    val = (int(val[0]) - 1, int(val[1]))
                elif len(val) == 3:
                    val = (val[0], int(val[1]) - 1, int(val[2]))
            dir_keyvals[key].append(val)
    for key, vals in dir_keyvals.items():
        for rec in base.recs.values():
            _add_ann_to_rec(rec.record, key, vals)


def _assembled(mapped: _MappedLines, fasta: list[SeqRecord]) -> list[_Rec]:
    base = _Base()
    named: set[str | None] = set()  # the records that rows of their own name without a feature
    for annotation in mapped.annotations:
        rec = _get_rec(base, annotation.rec_id, 1)
        named.add(rec.record.id)
        for key, vals in annotation.qualifiers.items():
            _add_ann_to_rec(rec.record, key, vals)
    for line in mapped.features:
        _add_toplevel_feature(base, line)
    placing = _add_parent_child_features(base, mapped.parents, mapped.children)
    for rec_id, row in mapped.left_out:  # a sequence whose rows are all left out is still a record
        rec = _get_rec(base, rec_id, 1)
        named.add(rec.record.id)
        rec.left_out.append(row)
    _mark_rows_of_parents_elsewhere(base, placing, named)
    _add_seqs(base, fasta)
    _check_no_id_met(base)
    _add_directives(base, mapped.directives)
    for rec in base.recs.values():
        if rec.left_out:
            rec.record.annotations[GFF3_ROWS_LEFT_OUT_ANNOTATION] = tuple(rec.left_out)
    # A record id of None among others fails as in BCBio, unless its rows' parents are elsewhere (dev made no such
    # record): it sorts last.
    last = [None] if None in base.recs and base.recs[None].parents_elsewhere else []
    all_ids = [rec_id for rec_id in base.recs if rec_id is not None or not last]
    cast(list[str], all_ids).sort()
    return [base.recs[rec_id] for rec_id in all_ids + last]


# --- gbdraw's multipart normalization ------------------------------------------------------------------------------


def _feature_id(node: Gff3Node) -> str | None:
    return (node.qualifier_id or "").strip() or None


def _ordered_group(group: list[Gff3Node]) -> list[Gff3Node]:
    if len(group) == 1:
        return group
    strands = {part[2] for node in group for part in node.parts}
    if strands not in ({1}, {-1}):
        return group
    return sorted(group, key=lambda node: (min(part[0] for part in node.parts), max(part[1] for part in node.parts)),
                  reverse=strands == {-1})


def _grouped(nodes: list[Gff3Node]) -> list[list[Gff3Node]]:
    groups: list[list[Gff3Node]] = []
    group_indexes: dict[tuple[str, str], int] = {}
    for node in nodes:
        feature_id = _feature_id(node)
        if feature_id is None:
            groups.append([node])
            continue
        group_index = group_indexes.setdefault((node.type, feature_id), len(groups))
        if group_index == len(groups):
            groups.append([node])
        else:
            groups[group_index].append(node)
    return groups


_Joins = dict[frozenset[Gff3Node], Gff3Node]  # the feature joined from each group of nodes, by the nodes' identity


def _join(group: list[Gff3Node]) -> Gff3Node:
    """The feature of all the group's parts, a new node: a member stays as read for another parent that names it."""

    first = group[0]
    return Gff3Node(first.type, _feature_id(first) or first.id, first.qualifier_id,
                    [part for member in group for part in member.parts], True,
                    tuple(member.qualifiers for member in group),
                    [child for member in group for child in member.children])


def _normalized(nodes: list[Gff3Node], joins: _Joins) -> tuple[list[Gff3Node], int]:
    """Rows of one type and ID among siblings joined into one feature at every level; a group whose members are
    under two parents is joined once, and the one feature goes under each of them."""

    normalized: list[Gff3Node] = []
    merged_count = 0
    for group in _grouped(nodes):
        group = _ordered_group(group)
        node = group[0]
        if len(group) > 1:
            members = frozenset(group)
            joined = joins.get(members)
            if joined is None:
                joined = joins[members] = _join(group)
                merged_count += 1
            node = joined
        if node.children:
            node.children, child_merge_count = _normalized(node.children, joins)
            merged_count += child_merge_count
        normalized.append(node)
    return normalized, merged_count


# --- Tables and the two layers -------------------------------------------------------------------------------------


def _write_rows(columns: FeatureColumns, nodes: list[Gff3Node]) -> None:
    for node in nodes:
        columns.add_parts(node.type, node.parts, node.joined)
        if node.children:
            _write_rows(columns, node.children)


def _table(nodes: list[Gff3Node]) -> FeatureTable:
    columns = FeatureColumns()
    _write_rows(columns, nodes)
    return columns.finish(ids=None, qualifiers=None, fmt=None, source=None)


def gff3_nodes(lines: Iterator[str]) -> list[Gff3Nodes]:
    """Layer one: the records of GFF3 lines (the lines ``read_gff3_text`` hands its reader) as nodes and tables,
    normalized; no ``SeqFeature`` yet."""

    mapped = _MappedLines()
    stream = _repaired(lines)
    found_seqs = any(_map_line(line, mapped) for line in stream)
    fasta = fasta_header_records(stream) if found_seqs else []
    records = _assembled(mapped, fasta)
    for rec in records:  # a node's parents are on its own sequence: the joins of a record are its own
        rec.nodes, merged_count = _normalized(rec.nodes, {})
        if merged_count:
            logger.info("Normalized %d multipart GFF3 feature(s) for record %s.", merged_count, rec.record.id)
    return [Gff3Nodes(rec.record, rec.nodes, _table(rec.nodes), tuple(rec.parents_elsewhere)) for rec in records]


def _merged_qualifiers(members: list[Qualifiers]) -> Qualifiers:
    merged: Qualifiers = {}
    for quals in members:
        for key, values in quals.items():
            target_values = merged.setdefault(key, [])
            for value in values:
                if key == "phase" or value not in target_values:
                    target_values.append(value)
    return merged


def _built_qualifiers(source: QualifierSource) -> Qualifiers:
    if isinstance(source, _LineQualifiers):
        return _line_qualifiers(source)
    if isinstance(source, dict):
        return source
    return _merged_qualifiers([_built_qualifiers(member) for member in source])


def _location(node: Gff3Node) -> SimpleLocation | CompoundLocation:
    parts = [SimpleLocation(start, end, strand) for start, end, strand in node.parts]
    return CompoundLocation(parts, operator="join") if node.joined else parts[0]


def _feature(node: Gff3Node, built: dict[Gff3Node, SeqFeature]) -> SeqFeature:
    feature = built.get(node)  # by identity: nodes compare as objects
    if feature is None:
        feature = built[node] = SeqFeature(_location(node), node.type, id=node.id)
        feature.qualifiers = _built_qualifiers(node.qualifiers)
        feature.sub_features = [_feature(child, built) for child in node.children]  # BCBio's hierarchy
    return feature


def build_features(records: list[Gff3Nodes]) -> list[Gff3Record]:
    """Layer two: each record's ``SeqFeature`` tree from its nodes, one feature per node across the file."""

    built: dict[Gff3Node, SeqFeature] = {}
    for read in records:
        read.record.features = [_feature(node, built) for node in read.nodes]
    return [Gff3Record(read.record, read.table, read.parents_elsewhere) for read in records]


def read_gff3_records(lines: Iterator[str]) -> list[Gff3Record]:
    """The records of GFF3 lines, as BCBio-GFF 0.7.1 and gbdraw's normalization read them, with their tables."""

    return build_features(gff3_nodes(lines))
