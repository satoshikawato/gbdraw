[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](README.md) | [FAQ](../FAQ.md)

# Python API reference

Use gbdraw in Python to read annotated sequences, draw circular and linear genome diagrams, and return or save them. This page lists the public functions, option types, and defaults.

The package-root API is the stable, beginner-facing interface. Integrations that need explicit input cardinality, planning, output preflight, current analysis artifacts, or Session conversion use the typed [`gbdraw.api` request interface](typed-requests.md).

## Public functions

```text
read_genbank(paths: str | PathLike[str] | Sequence[str | PathLike[str]]) -> list[SeqRecord]
read_gff(gff_paths: str | PathLike[str] | Sequence[str | PathLike[str]], fasta_paths: str | PathLike[str] | Sequence[str | PathLike[str]], *, features: Sequence[str] | None = None) -> list[SeqRecord]
read_fasta(paths: str | PathLike[str] | Sequence[str | PathLike[str]]) -> list[SeqRecord]
draw_circular(records: RecordCollection, *, options: CircularOptions | None = None, layout: CircularLayout | None = None, record_displays: Sequence[RecordDisplayOptions] | None = None) -> Diagram
draw_linear(records: RecordCollection, *, options: LinearOptions | None = None, layout: LinearLayout | None = None, record_displays: Sequence[RecordDisplayOptions] | None = None) -> Diagram
```

`read_genbank()` returns every record from every supplied file. Each record the three readers return keeps the IDs of the other records of its file, so a record drawn without them reads a depth file as the command line reads it for the same file: a depth file that names only another record of the file draws no Depth track on it. A copy of the record keeps this, and so does a record whose features, qualifiers or annotations you edit; a record whose ID, name, description or sequence you edit counts as its own input. The records hold what was read: rewriting or deleting the file afterwards changes neither their figures nor a Session saved of them. `read_gff()` requires equally sized GFF3 and FASTA path lists and matching sequence IDs. `read_fasta()` reads every record of one or more FASTA files given without GFF3, as records with their sequence and no features; it refuses an empty record or one that holds a character that is not an IUPAC nucleotide code, and names the record. A path may name a gzip-compressed file. Each drawing function accepts one Biopython `SeqRecord` or a sequence of records. Both reject an empty record collection, non-`SeqRecord` members, and option or layout objects for the wrong mode.

The reader helpers accept filesystem paths, not open file handles. If another
library has already parsed an upload or in-memory stream, pass its Biopython
`SeqRecord` values directly to `draw_circular()` or `draw_linear()`.

## Package-root exports

The `gbdraw` package exports the four functions above, `__version__`, and these public types:

| Area | Types |
|---|---|
| Result | `Diagram` |
| Record display / placement | `RecordDisplayOptions`, `FeaturePlacementOverride`, `FeaturePlacementTarget` |
| Shared presentation | `FeatureOptions`, `LabelOptions`, `TitleOptions`, `Thresholds`, `DepthTrackOptions` |
| Circular | `CircularOptions`, `CircularLayout`, `CircularTrackOptions`, `ComparisonRingOptions`, `ComparisonRingTrackOptions` |
| Linear | `LinearOptions`, `LinearLayout`, `LinearTrackOptions`, `LinearComparisonOptions`, `SimilarityAlignmentReference` |
| Compatibility aliases | `ConservationOptions`, `ConservationTrackOptions` |

`ConservationOptions` and `ConservationTrackOptions` are identity aliases for `ComparisonRingOptions` and `ComparisonRingTrackOptions`. New code should use the comparison-ring names.

## Shared option defaults

| Type and field | Type | Default |
|---|---|---|
| `FeatureOptions.types` | sequence of feature names or `None` | `CDS`, `rRNA`, `tRNA`, `tmRNA`, `ncRNA`, `misc_RNA`, `repeat_region` |
| `FeatureOptions.color_table` | path, `builtin:<name>` (a [built-in table](palettes-feature-rules-labels-shapes-and-tracks.md#built-in-color-tables)), or `DataFrame` | `None` |
| `FeatureOptions.default_colors` | path or `DataFrame` | `None` |
| `FeatureOptions.palette` | string | `default` |
| `FeatureOptions.visibility` | path or `DataFrame` | `None` |
| `FeatureOptions.shapes` | mapping | `None` |
| `FeatureOptions.placements` | TSV path, DataFrame, exact override sequence, or `None` | `None` |
| `LabelOptions.whitelist` | path or `DataFrame` | `None` |
| `LabelOptions.qualifier_priority` | path or `DataFrame` | `None` |
| `LabelOptions.overrides` | path or `DataFrame` | `None` |
| `LabelOptions.show` (keyword only) | `True` (Circular `outer`, Linear `all`, matching `--labels` and `--show_labels` without a value), `False` (no labels), a Circular name (`none`, `outer`, `both`), a Linear name (`none`, `all`, `first`, `orthogroup_top`), or `None` (uses `config` and `config_overrides`; no labels by default). Any value other than `None` wins over `labels.circular.scope` and `labels.linear.scope` in `config_overrides`. | `None` |
| `TitleOptions.text` | string or `None` | `None` |
| `TitleOptions.position` | `none`, `center`, `top`, `bottom`, or `None` | `None` |
| `TitleOptions.font_size` | positive number or `None` | `None` |
| `CircularOptions.legend`, `LinearOptions.legend` | legend position token | `right` |
| `CircularOptions.dinucleotide`, `LinearOptions.dinucleotide` | two letters from `A`, `C`, `G`, `T`, and `U` in any case; `U` counts as `T` | `GC` |
| `window`, `step`, `depth_window`, `depth_step` | positive integer or `None` | `None` |
| `annotations`, `config`, `config_overrides` | mode-appropriate value or `None` | `None` |
| `depth_tracks` | sequence of `DepthTrackOptions` | empty |
| `figure_width`, `figure_height` (keyword only) | length with a unit (`"180mm"`, `"7in"`) or `None` (auto), for Linear and Circular figures; see [Figure size](output-formats-and-export.md#figure-size-and-png-dpi) | `None` |
| `preset` (keyword only) | `"overview"` or `None`; see [Chromosome-scale overview](#chromosome-scale-overview) | `None` |

Unset `Thresholds` values resolve through the mode profile:

| Mode | E-value | Bitscore | Identity | Alignment length | GC / skew on a fresh request |
|---|---:|---:|---:|---:|---|
| Circular | `1e-5` | `50` | `70` | `0` | on / on |
| Linear | `1e-2` | `50` | `0` | `0` | off / off |

E-value, bitscore, and identity must be finite and non-negative; identity is limited to `0`–`100`. Alignment length must be a non-negative integer.

In `config` and `config_overrides`, font sizes must be greater than zero, stroke widths zero or greater, and `objects.scale.interval` a positive integer or `None` (automatic; a Session that stores 0 or less draws the automatic interval); offsets, spacing, `track_axis_gap`, and label rotation keep their current ranges. When `config_overrides` sets `objects.definition.circular.font_size` without `objects.definition.circular.interval`, the interval becomes the font size plus 2, truncated to an integer, as with the command-line `--definition_font_size`. An invalid value raises `ValidationError` before rendering.

## Layout and track options

`CircularLayout` defaults to `size="auto"`, `min_radius_ratio=0.55`, `column_gap_ratio=0.10`, `row_gap_ratio=0.05`, and automatic positions. `size` accepts `linear`, `auto`, or `equal`.

`LinearLayout` defaults to `record_gap=None` and automatic positions. `None` draws the Auto gap: 24 px, narrowed in a row whose gaps would take more than 25% of its width; a number you set is drawn as set, and a row that cannot hold it is refused. Position strings identify a displayed record and its grid row, for example `#1@1`.

`CircularTrackOptions` and `LinearTrackOptions` accept an ordered `slots` sequence and a zero-based `axis_index`. Circular tracks also accept `center_reserved_radius`. An explicit slot sequence is used as given; the axis index must agree with the selected mode and slot types.

Package-root `CircularTrackOptions.slots` contains
`gbdraw.api.CircularTrackSlot` values. This cross-namespace type is part of the
public track API.

Each `DepthTrackOptions` represents one logical series. `source` is one path or `DataFrame` for one displayed record, or one path, `DataFrame`, or `None` per record. `label`, `color`, tick intervals, and tick font size default to `None`. `height` is supported only by Linear diagrams; Circular options reject it.

## Circular options

`CircularOptions.tracks` defaults to an empty `CircularTrackOptions`. `comparison_rings` defaults to an empty `ComparisonRingOptions`; `species` and `strain` default to `None`; `keep_full_definition_with_title` defaults to `False`. Circular title position accepts `None`, `none`, `top`, or `bottom`.

`ComparisonRingOptions` defaults to no tracks, `reference="auto"`, automatic ring width and gap, and `identity_scale=None`. `reference` accepts `query`, `subject`, or `auto`. Without `losat`, every `ComparisonRingTrackOptions` requires `source`, a BLAST/LOSAT table path or `DataFrame`; its label, color, and comparison sequence source (FASTA, GenBank, or DDBJ) are optional. A track without a label is labelled with the table's file name without the last extension, or `Conservation N` for a `DataFrame`. All tracks in one diagram must use the same source kind. If any ring has a label or color, every ring must provide that field.

`ComparisonRingOptions(losat="losatn" | "tlosatx")` runs the ring searches: each track leaves `source` unset and names its comparison genome with `comparison_sequence_source`, one file path or a sequence of paths (a genome split over several files, read file after file as one genome), which is the query; the subject is the whole reference file (every record that has a sequence, uncropped, also records that are not drawn; for GFF3, every FASTA entry; records passed in memory, as given), and `reference` must stay `auto` or `subject`. `losatn_task` (default `megablast`) applies to LOSATN; `reference_gencode` and each track's `losat_gencode` (default 1) apply to TLOSATX. A track without `label` is labelled like the CLI ring: a GenBank or DDBJ file's DEFINITION (or organism), otherwise the file name without the last extension. `losat_executable`, `ncbi_blast_executable`, and `threads` choose the runtime. The typed equivalent is `CircularDiagramOptions.losat_search` (`LosatSearchOptions` with `program` `losatn` or `tlosatx`; `losatp`, `pairs`, and the LOSATP fields are rejected), `conservation_sequence_files`, and `conservation_losat_gencodes`. `conservation_sequence_files` takes, per ring, one path, a sequence of paths (a genome split over several files, read file after file as one genome, labelled after its first file), or `None` for a ring without a comparison genome; the options keep one tuple of paths per ring (`conservation_genome_files`); the planner replaces them with `conservation_search_results` (`ConservationSearchResult` name and rows), which a Session stores as `conservationBlastFiles`. The search reports positions on the whole reference file, and the planner puts the rows in the search frame of the drawn records, as every ring table is; the raw-cache entries keep the search output.

`CircularOptions.comparison_rings` is the current field name. The `conservation` constructor and attribute alias remains available for compatible code, but passing both names is an error.

`CircularOptions.origin_feature` (default `None`) takes a `"key=value"` feature
selector, such as `"gene=psbA"`, and rotates each record so that the feature's
start as drawn (its 5' base when it reads clockwise as drawn, else its 3' base)
sits at 12 o'clock, like the CLI `--origin_feature`
(see [Rotate a record to a feature](command-line.md#rotate-a-record-to-a-feature)
for the rules). The typed `CircularDiagramOptions.origin_feature` accepts the
same string or a `FeatureSelector`. The planner writes the start into each
matched record's `RecordDisplayOptions.start_coordinate` and clears the
option, so the planned request, and a Session saved from it, carries the start.
`encode_canonical_request()` refuses an unplanned request that still sets it.
It cannot be combined with a `start_coordinate` of its own, a crop, or a record
drawn linear, and it refuses a feature without one strand and exact parts.

## Linear options

`LinearOptions.tracks` defaults to an empty `LinearTrackOptions`; `comparisons` defaults to `LinearComparisonOptions()`. Linear title position accepts `None`, `center`, `top`, or `bottom`.

`LinearOptions.anchor_feature` (default `None`) takes a `"key=value"` feature
selector, such as `"gene=COX1"`, and aligns the records at that feature's first
drawn base, like the CLI `--anchor_feature` (see [Record selection and
layout](command-line.md#record-selection-and-layout) for the rules): a complete
circular record is rotated so that the feature starts at its left end, and a
linear or cropped one moves sideways. The typed
`LinearDiagramOptions.anchor_feature` accepts the same string or a
`FeatureSelector`. It cannot be combined with `similarity_alignment`.
`resolve_request()` draws the request once, writes each rotated record's start
into `RecordDisplayOptions.start_coordinate` (replacing its own) and each
record's translation into `LinearMultiRecordOptions.record_translations`, and
clears the option, so the resolved request, and a Session saved from it,
carries the starts and translations. `encode_canonical_request()` refuses a
request that still sets it. For each record it rotates or moves, its x replaces
the record's own x, including an explicit
`LinearMultiRecordOptions.record_translations` entry, as Similarity alignment
does; the y is kept. `plan_linear_request()` returns the decision as
`LinearRequestPlan.feature_anchor`: each record's status (`rotated`, `aligned`,
`reference`, `unmatched`) and the reference record.

Important `LinearComparisonOptions` defaults are:

| Field | Default |
|---|---|
| `losat` | `None` |
| `losatp_mode` | `similarity_groups` (used when `losat="losatp"`) |
| `losatn_task` | `megablast` (used when `losat="losatn"`) |
| `gencodes` | `None` (runtime default, 1; used when `losat="tlosatx"`) |
| `pairs` | `None` (records in adjacent rows are compared) |
| `match_style` | `ribbon` |
| `identity_scale` | `None` (colours from the identity threshold to 100%) |
| `auto_orient` | `False` (see [Automatic Linear orientation](comparison-programs-thresholds-and-results.md#automatic-linear-orientation)) |
| `collinearity_unit` | `auto` |
| `collinearity_anchor` | `rbh` |
| `collinearity_scope` | `adjacent` |
| `collinearity_color` | `orientation` |
| `collinearity_infer_orthogroups` | `False` (Collinear blocks without within-record searches or similarity groups) |
| `losat_executable` | `None` |
| `ncbi_blast_executable` | `None` |
| `threads` | `None` |
| `max_hits` | `5` |
| `match_extent` | `cds` (used when `losatp_mode="pairwise"`) |
| `max_target_seqs` | `None` |
| `orthogroup_membership` | `anchor_core_v1` |
| `member_max_hits` | `None` (unbounded) |
| `max_paralog_links` | `2` |

`identity_scale` (`LinearComparisonOptions` and `ComparisonRingOptions`) takes `(MIN, MAX)` with 0 <= MIN < MAX <= 100 and fixes the identity colour scale of the matches or rings and their Legend, like the CLI `--identity_scale`; any other value raises `ValidationError`. See [Identity colour scale](comparison-programs-thresholds-and-results.md#identity-colour-scale).

`losat` takes `"losatn"`, `"tlosatx"`, or `"losatp"` and runs that search; `losat=None` runs no search. `gencodes` is one translation table for every record or one per record. `pairs` lists explicit `(query, subject)` record indexes for any program (LOSATP: Pairwise only). `losatp_mode` accepts `similarity_groups`, `collinear`, or `pairwise`. With `losatp_mode="pairwise"`, `match_extent="hsp"` draws each aligned region (HSP) over the codons it aligns instead of across both whole CDSs, like the CLI `--losatp_match_extent hsp`; drawing with `"hsp"` and another `losatp_mode` raises `ValidationError` (see [LOSATP Pairwise match extent](comparison-programs-thresholds-and-results.md#losatp-pairwise-match-extent)). With `losatp_mode="collinear"`, `collinearity_anchor` takes `rbh` or `all`, and `collinearity_infer_orthogroups=True` adds within-record searches and builds similarity groups before blocks, like the CLI `--collinear_infer_orthogroups on`. `similarity_groups` means gbdraw Similarity groups; it does not claim phylogenetic orthology. `losat_executable` and `ncbi_blast_executable` are mutually exclusive; `None` selects the runtime automatically.

`similarity_alignment` defaults to `None`. With `losat="losatp"` and `losatp_mode="similarity_groups"`,
`SimilarityAlignmentReference(feature_id="CAG38695.1")` aligns the records on
the Similarity group of that exact protein ID or feature SVG ID, like the CLI
`--similarity_alignment_feature`; a resolved `SimilarityAlignmentPlan` is also
accepted. See [Typed Linear Similarity Group
alignment](#typed-linear-similarity-group-alignment).

`LinearComparisonOptions(blast_files=...)` reads prepared comparison TSV
files. Supplying those files does not start a nucleotide or protein search.
`blast_files` and `protein_comparisons` are ordered: table *n* joins records
*n* and *n + 1*. A table past the last record pair stops the render with a
`ValidationError`; it is not dropped.

## Chromosome-scale overview

`CircularOptions(preset="overview")` and `LinearOptions(preset="overview")`
draw each record as the command-line `--preset overview` draws it (see
[Chromosome-scale overview](command-line.md#chromosome-scale-overview)):
coordinate ticks (Linear: a ruler on each record's axis), the feature density
tracks `genes` and `repeats`, and GC content at half its usual width (Linear:
height), with no features drawn one by one, no labels, and no GC skew. The
`repeats` track is left out of a figure whose records have no `repeat_region`
feature. A value `config_overrides`, `figure_width` or `figure_height` gives
wins over the preset's, and a Linear GC height that `config_overrides` gives
(`canvas.linear.default_gc_height`) is the GC content row's height. The
preset's values are written over a `config` you pass, whose GC content size
sets the half-size track. The preset writes the track stack, so options that
also set `tracks.slots` raise `ValidationError`.

```python
import gbdraw

records = gbdraw.read_genbank("genome.gb")
diagram = gbdraw.draw_circular(records, options=gbdraw.CircularOptions(preset="overview"))
diagram.save("overview.svg")
```

In the typed API, `gbdraw.api.overview_options(options)` takes
`CircularDiagramOptions` or `LinearDiagramOptions` and returns them with the
preset's config values (under the options' own `config_overrides`), its track
stack, and its feature density tracks; a feature density track the options give
with the id `genes` or `repeats` replaces the preset's track, and one with
another id is added after them. Options that already list
`circular_track_slots` or `linear_track_slots` raise `ValidationError`. The
returned options hold the tracks and slots, not the preset's name, so a Session
saved from the request replays without the preset.

## Label override paths

`config_overrides` uses dotted leaf paths:

| Path | Accepted values |
|---|---|
| `labels.circular.scope` | `none`, `outer`, `both` |
| `labels.circular.placement` | `horizontal`, `radial` |
| `labels.linear.scope` | `none`, `all`, `first`, `orthogroup_top` |
| `labels.linear.placement` | `auto`, `above_feature` |
| `labels.linear.rotation` | finite degrees |
| `labels.rendering` | `auto`, `embedded_only`, `external_only` |

New requests use these dotted paths. Retired flat label names and
`canvas.*show_labels` paths are not accepted.

## `Diagram` output

`Diagram.mode` is `circular` or `linear`, and `Diagram.records` is the rendered record tuple. `Diagram.save()`, `Diagram.to_svg()`, and `Diagram.to_bytes()` provide four output forms:

| Method | Result |
|---|---|
| `to_svg()` | static SVG text |
| `to_svg(interactive=True)` | interactive SVG text with supported metadata |
| `to_bytes(format="svg")` | SVG, interactive SVG, PNG, PDF, EPS, or PS bytes |
| `save(path, *, format=None, overwrite=False, embed_fonts=True, dpi=None)` | writes exactly one file and returns its `Path` |

`dpi` on `to_bytes()` and `save()` scales a PNG to `dpi / 96` pixels per SVG pixel and is the DPI in its pHYs chunk (default: 300, as in the web app; `dpi=96` draws one pixel per SVG pixel).

For static SVG, `to_svg()` equals
`to_bytes("svg").decode("utf-8")`. `save(..., format="svg")` writes that same
UTF-8 payload.

Set the diagram font with `config_overrides={"objects.text.font_family": "'DejaVu Serif', serif"}`. SVG and interactive SVG embed the characters they draw of a font that is not bundled with gbdraw; `embed_fonts=False` on `to_svg()`, `to_bytes()`, `save()`, or `RenderOutputRequest` keeps only the font name. See [Fonts](output-formats-and-export.md#fonts).

PNG, PDF, EPS, and PS require CairoSVG. `save()` infers a known format from the path unless `format` is explicit and refuses to replace an existing file unless `overwrite=True`.

## Errors

Catch `gbdraw.exceptions.GbdrawError` for expected gbdraw failures and `ValidationError` for invalid records, paths, options, or mode combinations. `draw_circular()` and `draw_linear()` still return a `Diagram` when part of the input is not drawn (a record with no feature to draw, a comparison table whose rows the thresholds all leave out, or a Region Annotation set that the track slots leave out); they log the reason as a warning on the `gbdraw.api.input_summary` logger, with the words of the command line's `WARNING:` lines ([Input summary](command-line.md#input-summary)). Pin a gbdraw version and compare representative outputs after upgrading; stable Python calls do not imply byte-identical SVG geometry.

## Related

- [Draw your first genome diagram from Python](../TUTORIALS/first-circular-genome-diagram.md#in-python)
- [Tutorials](../TUTORIALS/README.md)
- [Typed request reference](typed-requests.md)
- [Session and request compatibility](session-and-request-compatibility.md)
- [Output format and export reference](output-formats-and-export.md)

## Requested feature placement

`FeatureOptions.placements` accepts a TSV path, a pandas DataFrame, or a sequence
of `FeaturePlacementOverride` values. The package root and `gbdraw.api` export the
same `FeaturePlacementOverride` and `FeaturePlacementTarget` types. Tables are
resolved once into exact source identities by the shared request planner.

For example, `FeatureOptions(placements="placements.tsv")` can be combined with
`record_displays=[RecordDisplayOptions(start_coordinate=71)]` on either drawing
function. Set tolerance through the existing options' `config_overrides`, using
`{"canvas.feature_overlap_tolerance_bp": 1}`; booleans and negative values fail.

The table columns are `record`, `feature_selector`, `placement`, and `level`.
`main` and `auto` have no level; a supported directional target uses level 1.
Auto removes the exact override. Ambiguous selectors, duplicate resolved
identities and unsupported target directions fail explicitly. An exact
placement whose feature the source does not have, or that a crop removes, does
not fail: `Diagram.feature_identity_notices` lists it.

## Record display start

Both drawing functions accept `record_displays`, with exactly one
`RecordDisplayOptions(is_circular=None, start_coordinate=None)` per input record.
`None` adds no shift; explicit `1` anchors source base 1, including after reverse
complementation. `is_circular=None` uses detected topology; `True` or `False`
overrides it. An explicit start requires a complete effectively circular record,
an integer in `1..L`, and no crop. Source sequence and feature locations remain
unchanged. Circular places that base at 12 o'clock; Linear places it at the left
edge and wraps the complete record. See the [combined executable
example](command-line.md#rotate-a-plastome-and-place-a-multipart-feature) and the
[placement rules](palettes-feature-rules-labels-shapes-and-tracks.md#manual-feature-placement).

## Typed Linear Similarity Group alignment

`gbdraw.api.LinearDiagramRequest.similarity_alignment` and
`LinearComparisonOptions.similarity_alignment` accept one of two typed values.
A string, including a group ID, is rejected.

`SimilarityAlignmentReference(feature_id=...)` names one exact protein ID or
feature SVG ID. It requires `LosatSearchOptions(program="losatp", losatp_mode="similarity_groups")`
on `LinearDiagramOptions.losat_search` (`losat="losatp"` with
`losatp_mode="similarity_groups"` in `LinearComparisonOptions`). The planner runs
that analysis once, resolves the reference with the resolver that
`--similarity_alignment_feature` uses, and
renders the resolved request with the analysis result as precomputed
comparisons, so nothing searches twice. The resolved request and every saved
Session store the plan, never the reference. A record without a candidate
keeps its position. A Similarity Group ID, an ID that matches no member or
several members, or a record left with several candidates raises
`ValidationError`; an ambiguous record is named with its exact candidate IDs,
and nothing prompts. Records without `record_key` take the planner's keys
(`record-1`, ...). `render_request()` and `build_request_diagram()` also keep
the analysis's LOSATP artifacts in their result.

To inspect the plan first, build a `LinearRequestPlan` that requests the
orthogroup analysis with `build_request_plan_diagram()`, then call
`resolve_similarity_alignment_plan(plan, prepared.linear_metadata.orthogroups,
reference)` and pass the returned plan.

A complete `SimilarityAlignmentPlan` is the second value;
`LinearMultiRecordOptions.record_translations` supplies
one finite base X/Y translation for each stable record key. The typed API rejects
an incomplete plan. The shared Python resolver applies
explicit choice → sole usable member → sole distinct direct RBH → Select/Skip.
When multiple candidates remain, it returns a transient recommendation: the
unique representative, or candidate 1 in stable identity order. A recommendation
is a convenience heuristic, not biological proof; callers still submit an
explicit Select or Skip. Selection never uses score, support count, viewport
position, or multi-hop paths. A plan stores anchors and Select/Skip rationale.
Orientation comes from record presentation or region settings. Callers can inspect each
review candidate's `strand_relation` (`same`, `opposite`, or `unknown`) before
changing a record's presentation. Collinear alignment controls, anchor TSV,
scored inference, support-count ranking, and multi-hop automatic selection are
unsupported.

This example runs in memory and writes no file.
In an integration, use actual group membership, current crop/display centers,
displayed strands, and direct ortholog links; the two synthetic candidates here only
show how the typed request and resolver fit together. Source feature identities
come from the planned records, so they remain stable across record reorder.
Save the block as `typed_similarity_alignment.py` and run
`python typed_similarity_alignment.py` from an empty directory with gbdraw
installed. It prints `only_usable_candidate opposite True`.

<!-- executable:S07-PY-01:start -->
```python
from dataclasses import replace
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from gbdraw.api import (
    AlignmentAnchorIdentity, InMemoryRecordSource, LinearDiagramRequest,
    LinearMultiRecordOptions, LinearRecordTranslation, RecordInput,
    RecordPresentation, build_request_diagram, plan_request,
)
from gbdraw.layout.similarity_alignment import (
    AlignmentStrandRelation, SimilarityAlignmentCandidate,
    resolve_similarity_alignment,
)


def record(name, start, strand=1):
    item = SeqRecord(Seq('A' * 100), id=name, description=name)
    item.annotations['topology'] = 'linear'
    item.features = [SeqFeature(SimpleLocation(start, start + 12, strand=strand),
                                type='CDS', qualifiers={'gene': [name]})]
    return item

base = LinearDiagramRequest(records=(
    RecordInput(InMemoryRecordSource(record('alpha', 10)), record_key='alpha'),
    RecordInput(InMemoryRecordSource(record('beta', 40, -1)), record_key='beta'),
))
provenance = plan_request(base).provenance
anchors = []
for key, item in zip(('alpha', 'beta'), provenance, strict=True):
    feature = item.source_feature_catalog[0]
    anchors.append(AlignmentAnchorIdentity(
        key, feature.biological_feature_id, feature.source_feature_index,
        feature.stable_feature_id,
    ))
candidates = (
    SimilarityAlignmentCandidate('example-group', anchors[0], 1, True, 16),
    SimilarityAlignmentCandidate('example-group', anchors[1], -1, True, 46),
)
resolution = resolve_similarity_alignment(
    record_keys=('alpha', 'beta'), group_id='example-group',
    reference=anchors[0], candidates=candidates,
)
relation = resolution.review_rows[1].candidates[0].strand_relation
assert relation is AlignmentStrandRelation.OPPOSITE
plan = resolution.require_plan()
request = replace(
    base,
    records=(
        base.records[0],
        replace(base.records[1], presentation=RecordPresentation(
            reverse_complement=relation is AlignmentStrandRelation.OPPOSITE
        )),
    ),
    layout=LinearMultiRecordOptions(record_translations=(
        LinearRecordTranslation('alpha'), LinearRecordTranslation('beta'),
    )),
    similarity_alignment=plan,
)
prepared = build_request_diagram(request)
assert prepared.drawing.tostring().startswith('<svg')
print(plan.records[1].rationale.value, relation.value,
      request.records[1].presentation.reverse_complement)
```
<!-- executable:S07-PY-01:end -->

Current Session round trips preserve the exact plan and rationale, record
orientation, and base translations. An active plan survives ordinary
regeneration; Web **Reset alignment…** uses the immediate pre-align base and
can also restore the directions actually changed by that Align.
Supported old Sessions are only read, and they save only the current typed
representation. See [Session and request compatibility](session-and-request-compatibility.md#similarity-alignment-in-requests-and-sessions).

## Combined rotation and placement example

Use a new directory containing the three inputs obtained in the
[CLI example](command-line.md#rotate-a-plastome-and-place-a-multipart-feature).
This program constructs the placement table in memory; it does not need
`tables/placements.tsv`. Save it as `rotated_placed_chloroplast.py` and run
`python rotated_placed_chloroplast.py`. It prints
`Saved rotated_placed_chloroplast.svg` and produces the same diagram as the CLI.

<!-- executable:H-PY-06:start -->
```python
from pathlib import Path
from pandas import DataFrame

from gbdraw import (
    CircularOptions,
    RecordDisplayOptions,
    CircularTrackOptions,
    Diagram,
    FeatureOptions,
    LabelOptions,
    draw_circular,
    read_genbank,
)
from gbdraw.api import AnnotationOptions, CircularTrackSlot, ScalarSpec


record = read_genbank(Path("NC_001879.gbk"))[0]
assert (record.id, len(record), record.annotations.get("topology")) == (
    "NC_001879.2",
    155_943,
    "circular",
)

track_slots = (
    CircularTrackSlot(
        id="features",
        renderer="features",
        side="overlay",
        params={"lane_direction": "split"},
    ),
    CircularTrackSlot(
        id="plastome_regions",
        renderer="annotations",
        side="inside",
        radius=ScalarSpec(0.65),
        width=ScalarSpec(20, "px"),
        params={
            "set_id": "plastome_regions",
            "show_labels": True,
            "padding_px": 1,
            "overflow": "compress",
        },
        inner_gap_px=1,
        outer_gap_px=1,
    ),
    CircularTrackSlot(
        id="gc_content",
        renderer="dinucleotide_content",
        side="inside",
        radius=ScalarSpec(0.56),
        width=ScalarSpec(0.08),
        params={"nt": "GC", "legend_label": "GC content"},
    ),
)

options = CircularOptions(
    features=FeatureOptions(
        types=(
            "CDS",
            "rRNA",
            "tRNA",
            "tmRNA",
            "ncRNA",
            "misc_RNA",
            "rep_origin",
        ),
        color_table="builtin:plastid",
        placements=DataFrame([{
            "record": "NC_001879.2",
            "feature_selector": "protein_id=NP_054479.1",
            "placement": "outward", "level": 1,
        }]),
    ),
    labels=LabelOptions(
        qualifier_priority=Path("qualifier_priority.tsv"),
    ),
    annotations=AnnotationOptions(
        table_file="nicotiana-tabacum-regions.tsv",
    ),
    tracks=CircularTrackOptions(slots=track_slots),
    species="<i>Nicotiana tabacum</i>",
    legend="upper_left",
    config_overrides={
        "canvas.strandedness": False,
        "canvas.resolve_overlaps": True,
        "canvas.feature_overlap_tolerance_bp": 1,
        "canvas.circular.track_type": "tuckin",
        "labels.circular.scope": "both",
        "labels.circular.placement": "radial",
        "labels.unified_adjustment.outer_labels.x_radius_offset": 0.9,
        "labels.unified_adjustment.outer_labels.y_radius_offset": 0.9,
        "labels.unified_adjustment.inner_labels.x_radius_offset": 0.975,
        "labels.unified_adjustment.inner_labels.y_radius_offset": 0.975,
        "objects.definition.circular.font_size": 28,
        "objects.definition.circular.interval": 30,
        "objects.features.block_stroke_color": "black",
        "objects.features.block_stroke_width.long": 1,
        "objects.features.line_stroke_width.long": 2,
        "objects.axis.circular.stroke_width.long": 3,
    },
)

chloroplast_diagram = draw_circular(
    record, options=options,
    record_displays=[RecordDisplayOptions(start_coordinate=5500)],
)
chloroplast_svg = chloroplast_diagram.to_svg()
chloroplast_bytes = chloroplast_diagram.to_bytes("svg")
chloroplast_path = chloroplast_diagram.save(
    Path("rotated_placed_chloroplast.svg")
)

assert isinstance(chloroplast_diagram, Diagram)
assert chloroplast_diagram.mode == "circular"
assert chloroplast_svg.encode("utf-8") == chloroplast_bytes
assert chloroplast_path.read_bytes() == chloroplast_bytes
print(f"Saved {chloroplast_path}")
```
<!-- executable:H-PY-06:end -->
