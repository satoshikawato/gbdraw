[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)

# Feature rendering and TSV manifest inputs

This page holds feature rendering (`--feature_shape`, arrow head and shaft,
underlays) for [`gbdraw circular`](./circular.md) and
[`gbdraw linear`](./linear.md), and TSV manifest inputs used by one or both
commands. See [Generated option inventory](../CLI_Reference.md) for the main
command, other commands, and notes for both modes.

## Feature rendering

`--feature_shape TYPE=SHAPE` accepts three rendering policies and may be repeated:

- `arrow` draws a strand-aware glyph whose head length and shaft width are set globally.
- `rectangle` draws a non-directional foreground glyph.
- `underlay` removes the feature from overlap lanes and feature labels, then highlights the full feature-track band behind foreground features.

Fresh configurations render `CDS`, `rRNA`, `tRNA`, `tmRNA`, `ncRNA`, and `misc_RNA` as arrows, `repeat_region` as an underlay, and other feature types as rectangles. Restore the earlier repeat appearance with `--feature_shape repeat_region=rectangle`. Underlays keep the feature's resolved palette or specific-rule color and remain in the feature legend, interactive metadata, and protein-matching inputs.

Use `--arrow_head_length_ratio auto` for a head that starts from the existing
mode-specific length and grows by the thickness removed from a narrowed shaft.
In Circular mode that starting length is at most half the full feature
thickness, so a short record gets short arrow tips.
A positive finite ratio sets an explicit head length relative to the full
rendered feature thickness and does not depend on shaft width.
`--arrow_shaft_width_ratio` accepts a finite value in `(0, 1]` and applies to
every feature type rendered as `arrow`. Its default is `1.0`, which preserves
the full-width legacy outline; values below `1.0` produce a narrower centered
shaft and visible head shoulders. An arrow whose head uses the entire terminal
block is drawn as a triangle. Multipart arrows use the configured shaft width
for nonterminal blocks and keep connector lines centered.

For example, this draws CDS features with a head as long as the full rendered
feature thickness and a half-width shaft:

```bash
gbdraw circular \
  --gbk genome.gb \
  -k CDS \
  --feature_shape CDS=arrow \
  --arrow_head_length_ratio 1 \
  --arrow_shaft_width_ratio 0.5 \
  -o narrow-arrow-example
```

A rendering assignment does not make a feature visible. The selected feature list, specific color rules, and feature visibility table retain their existing precedence; `off` still hides the feature, while a matching `show` or specific color rule can reveal an otherwise unselected type and use its assigned rendering.

Automatic feature underlays are derived at render time and are not annotation rows. An underlay is drawn behind the custom track stack's one enabled `features` slot, anchored to that slot's actual ID. A stack without an enabled `features` slot draws no feature one by one, underlays included. A stack with two or more enabled `features` slots is refused when a record has a feature drawn as an underlay: keep one `features` slot, or draw the type as `arrow` or `rectangle` with `--feature_shape`. Manual annotation `highlight` rows remain independently editable and may intentionally overlap an automatic underlay.

## TSV manifest inputs

### Region annotations

Both modes accept `--annotation_table PATH` (alias `--annotation-table`). The table requires `set_id`, `id`, and `mark`; `mark` is `line`, `bracket`, `band`, or `highlight`. Each row must provide exactly one target:

- coordinate: `start` and `end`, with optional `record`, `coordinate_space`, `wraps_origin`, and `out_of_bounds`;
- feature: `feature_selector`, with optional `record`, `envelope`, and `circular_path`.

Coordinates are 1-based and inclusive. Separate multiple feature selectors with semicolons. Optional display columns are `label`, `lane`, `legend_label`, `stroke`, `stroke_width`, `stroke_dasharray`, `line_cap`, `fill`, `fill_opacity`, `hatch_angle`, `hatch_spacing`, `hatch_color`, `hatch_width`, `hatch_cross`, `label_color`, `label_font_size`, `label_orientation`, `label_position`, and `label_offset`. A label without `label_font_size` takes the font size of the feature labels of the same drawing (`--label_font_size`, or the automatic feature label size); in Linear that is one size for the whole diagram, set by the longest record in label scope as for feature labels. An explicit size (table column, set or slot style) wins. `label_offset` (default 4) is the gap between the painted edge of a region's mark (its stroke and a bracket's end caps included) and the painted letters of its label. A region label first stands at the middle of its region, measured along the region's segments. In Linear, `label_position` `start` puts it at the region's first base and `end` at its last base instead; Circular draws every region label at the middle. A region across the origin of a circular record runs from its segment that ends at the record's end, over the origin, into its segment that starts at 0, and then through its other segments in ascending order; its first base, last base, middle and gradient fill follow that order. Where the drawing cuts through one of the region's segments (in Linear at the ends of the bar, at a display start, or at the end of a wrapped row), a label at the middle stands at the middle of the region's longest drawn part instead. Of two equal parts it takes the part where the region starts when only the ends of the bar cut the region (the part at the bar's right end, or on the last row); otherwise the part on the earlier row, then the one further left. Where a label's letters, as drawn at its place, would cross a mark in another lane on its side (the next lane or one further on), or the letters of a label of that lane, the gap just before the lane of that mark widens by the room the label takes (its letters, and `label_offset` on each side of them: beside the painted edge of its own mark and before the painted edge of the mark it would cross), less the lanes and room already between the label's mark and that lane. The label stands beside its own mark, and the lanes between keep their spacing beside it; the slot grows by the largest room that a record, or a row of a wrapped record, takes (in Linear taller, in Circular wider). Lanes of the records and rows that need less room keep their spacing and their places beside the axis, and the rest of the room stays empty on their labels' side. A slot whose `h` (Linear) or `w` (Circular) you set with `overflow=error` or `compress` adds the room to what it needs, and that setting decides as when lanes are added. With `overflow=clip` it adds no room that would carry its lanes past that size: a gap takes the largest of its labels' rooms that still fits, and a later room that still fits is added. Every mark is drawn. The labels left without room are not drawn, nor are the labels whose letters the edge of that size would cut or whose own mark lies wholly past that size, where the clip hides it, and gbdraw warns with their count (`N region labels left out in clipped slots`). A Circular `inside` slot without `w`, or with `overflow=clip` and a `w` that reaches past the centre, adds the rooms gap by gap from its outer edge and leaves out each label's room that would carry its lanes past the centre of the circle: a gap takes the largest of its labels' rooms that still fits, and a later room that still fits is added. The labels left without room are not drawn; their marks are drawn, and gbdraw warns with their count (`N region labels left out for want of room before the centre`); see [Labels that do not fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). A `to_slot` or `cover_anchor` span (below) gets no such room: its lanes keep their spacing, and its labels can cross a mark in another lane. In Circular the gap is measured to the nearest point of the label's letters (their ink box at the label's turn) for every `label_orientation`, outward or, on an `inside` slot, inward; letters that would meet the axis circle keep the same gap beyond its stroke instead. In Circular, `label_orientation` `auto` (the default) and `arc` draw the label along its circle, centred on its place: clockwise in the upper half and anticlockwise in the lower half, so it reads upright. `tangent` draws it straight, along the circle's tangent at its place, `radial` along the radius, and `horizontal` level. A curved label longer than its circle allows (just under a whole turn, less 1 em at each end) is cut: it keeps its start followed by `…`, centred on the same place, and gbdraw warns with the count of cut region labels. A label for which not even its first letter fits before `…` is not drawn (its mark is) and takes no room between lanes, and gbdraw warns with the count of such labels (`N region labels left out: no letter fits their circles`); see [Labels that do not fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). A Circular annotation slot reserves the room its labels take on their side, `label_offset` beyond the letters included, so rings placed automatically keep that gap from the letters. Past the outermost ring the figure reaches only as far as the labels are drawn, so a long horizontal label at 3 o'clock widens the figure on that side and adds no margin above, below, or on the left. A `to_slot` or `cover_anchor` span reserves that room past the outermost slot it covers; an `overlay` slot that covers no other slot reserves none. A ring placed at an explicit `r` keeps its radius. An `inside` GC content, GC skew, depth, or conservation ring placed at `r` with an automatic width narrows to keep the gap; any other ring placed at `r` can meet the labels. Where the rings on one side of the axis cannot make the room at all, the labels on that side can meet them, without a warning (OV-1208). In Linear, the letters also keep that gap beyond them from the axis line, the next slot, or the record edge. In both modes, for a `to_slot` or `cover_anchor` span (below), the gap is measured from the span's outer edge, or from the mark's painted edge where it passes the span's edge, so the label stays outside every slot the span covers whatever its mark. In Linear, with a lane height `h` (the span's height less twice `padding_px`, divided by its lanes), the paint passes the edge when `stroke_width` is more than twice `padding_px` for a `highlight`, twice `padding_px` plus 0.16 `h` for a `band`, and `h` plus twice `padding_px` for a `bracket` or `line`; a bracket's `arrow` end cap passes it when the cap (0.35 `h`, at most 5 px) plus half of `stroke_width` times the square root of 0.5 (about 0.354 `stroke_width`) is more than 0.5 `h` plus `padding_px`. In both modes, a label whose place would cross a feature label, a leader line, or an earlier annotation label (in Linear, also the record's name or definition text) moves along its region, its centre over one of the region's marks, to the nearest clear place (in Circular, only to places whose letters stay within the room its slot reserves); when no place is clear it goes to the place with the fewest conflicts. In Circular it is drawn there, and gbdraw warns with the count of what its letters still meet (`N region label overlaps`); see [Labels that do not fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). In Linear, gbdraw then tries the empty area inside the region's filled box, moving the feature labels whose letters it meets to another row, and drawing it in front of its record's leader lines on a white box, and warns when a conflict remains; see [Labels that do not fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). In Linear, a moved label's letters may hang past either end of the record bar into empty space, and the figure grows to hold them; the record names and definition text, and the other records of the same row (their bars, labels, and leader lines), stop them there.

Bind a set to a custom slot with `set_id=<set_id>`. Without custom slots, `highlight` marks are automatically drawn as an underlay behind the feature track. Other marks receive an outside/above annotation slot while the normal default tracks remain present. Mixed sets are split automatically between those placements.

`lane` is the zero-based collision-avoidance row within an annotation track. Leave it blank for deterministic automatic packing. Use `0` for the first row, `1` for the second, and so on only when a fixed row is required. Highlights always cover the full feature band, so `lane` does not apply to them.

An annotation slot with `side=overlay` is drawn on another slot instead of taking a row of its own. It takes these parameters after `set_id`:

- `anchor_slot=<slot id>` (required): the slot it is drawn on. The slot must be enabled and have a band: a `spacer` slot, a Circular `ticks` slot, and another `annotations` slot are rejected.
- `layer=underlay|foreground` (default `foreground`): an underlay needs a `z` below its anchor's, a foreground overlay a `z` above it. An underlay also paints under, and a foreground overlay over, every other slot of its own `z` that it reaches (a slot its `to_slot` span covers, or one its own `w` or `h` reaches), in whichever order the slots are written.
- `cover_anchor=true|false` (default `false`): the overlay is centred on its anchor and as wide as its own `w` (Linear: as tall as its own `h`). With `true` it takes the anchor's band instead; Linear does this only for a `features` anchor, and there the overlay follows the span rules of `to_slot` below: it adds no space, and its labels keep room beyond the feature lanes. Where that `features` slot lies on the axis (`side=overlay`, as in the default Middle layout), the labels stand below the feature lanes on either `layer`, where feature labels do not stand. An overlay on a `features` anchor with neither `cover_anchor` nor `to_slot` keeps its labels off the feature glyphs too: in Linear on the side of its marks away from the feature lanes, and below lanes that lie on the axis; in Circular outside the feature lanes, where the labels of a `cover_anchor` overlay stand.
- `to_slot=<slot id>`: the overlay spans from the anchor slot to this second slot, from the innermost edge to the outermost edge of the two slots' bands in Circular and from the top edge to the bottom edge in Linear. It covers every slot between them, and the order of the two IDs does not matter. `to_slot` follows the rules of `anchor_slot`, and the `z` rule applies to both slots. It must name a slot other than `anchor_slot`. On a record where it covers something, `cover_anchor`, `overflow`, and the slot's own `w` or `h` are not read and the span adds no space between the slots it covers; see below for a record where it covers nothing. In Linear, a span with `show_labels=true` (the default) keeps room for its labels beyond its edge, above an underlay and below a foreground overlay (the label's letters with their `label_offset` gap on both sides: about 17 px for a 10 px label for every mark; it grows with the font size, which by default is the feature label size): the next slot or the axis line on that side moves out far enough to keep that room (by up to that much; less where a gap is already there), or the record grows by up to that much when the span ends at that edge of the record. Only regions with a label need the room. Use `show_labels=false` and name the regions in a second annotation slot to avoid it. In Circular a span adds no space between the slots it covers; the other tracks without a set radius (`r=`) keep clear of its labels' room beyond the outermost slot it covers ([Labels that do not fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit)).

`padding_px` (default `2`) shrinks the overlay at both edges. The band of a GC content, GC skew, or Depth slot is its plot. For a span, the band of a `features` slot is all of its feature lanes in Circular and Linear, including the extra lanes from `--resolve_overlaps`. `cover_anchor=true` without `to_slot` still covers the first lane of each strand in Circular and all lanes in Linear. A slot without data for a record (a Depth slot with no file there) has no band on that record, in Circular and Linear: a span with one end on it keeps to its other end, whichever of the two is `anchor_slot`, and is drawn there as the span anchored on that other slot. An overlay anchored on it without `to_slot`, or a span both of whose ends are such slots, has nothing to draw on, so it draws nothing and keeps no room on that record. A `features` slot on a record whose only features are drawn as underlays (such as `repeat_region`) keeps its nominal lanes as its band; on a record without any feature lanes, a Linear `cover_anchor=true` overlay keeps its own `h` beside the axis. So does a Linear `to_slot` span with nothing to cover on the record: neither of its slots has a band there, or one has no data there and the other has no band. On that record either one is drawn as an overlay that spans nothing: it takes its own `h` and the room for its labels beside its anchor (for a span that keeps to its other slot, beside that slot), so the next slot starts beyond its mark and labels, and its labels keep `label_offset` from its mark. Its anchor then counts as present on that record, so the anchor's spacing follows the mark.

```bash
gbdraw circular --gbk genome.gb --annotation_table regions.tsv -o regions_circular \
  --circular_track_slot "features:features" \
  --circular_track_slot "gc_content:dinucleotide_content" \
  --circular_track_slot "regions:annotations@set_id=regions,side=overlay,anchor_slot=features,to_slot=gc_content,layer=underlay,z=-1,padding_px=0,show_labels=false"

gbdraw linear --gbk genome.gb --annotation_table regions.tsv -o regions_linear \
  --linear_track_axis_index 0 \
  --linear_track_slot "features:features@side=overlay" \
  --linear_track_slot "gc_content:dinucleotide_content@side=below" \
  --linear_track_slot "gc_skew:dinucleotide_skew@side=below" \
  --linear_track_slot "regions:annotations@set_id=regions,side=overlay,anchor_slot=features,to_slot=gc_skew,layer=underlay,z=-1,padding_px=0,show_labels=false"
```

Both commands tint each `highlight` row of the set `regions` behind the tracks, from the feature track to the GC track named by `to_slot`.

The table options accept UTF-8, tab-separated files with a header row, with or without a UTF-8 byte order mark (BOM). Use real tab characters between cells. Blank lines are ignored, duplicate column names are rejected, and relative paths resolve against the table file. Unknown columns remain errors for records and track tables. For Annotation TSV only, import discards unknown columns and warns once per table with the ignored column names and their absence from Session and TSV re-export; warnings exclude cell contents. Missing required columns, duplicate headers after normalization, malformed rows, and invalid known values still reject the whole import. Header names are trimmed and a BOM is removed before required-column and duplicate checks. Misspelled optional names such as `fill_colour` are ignored with the same warning; they are not converted to known names.

### `--records_table`

Use `--records_table` in circular or linear mode when each displayed record needs its own input path, selector, crop, orientation, label, or circular grid placement. It is an alternative to `--gbk`, `--gff` plus `--fasta`, or `--fasta` alone, and cannot be combined with those input options. Rows of one table use one input kind: GenBank, GFF3/FASTA, or FASTA.

Allowed columns:

| Column | Required | Meaning |
| --- | --- | --- |
| `gbk` | required for GenBank rows | GenBank/GBFF path. |
| `gff` | required for GFF3/FASTA rows | GFF3 path. |
| `fasta` | required for GFF3/FASTA and FASTA rows | FASTA path: the sequences of `gff`, or, in a row without `gff`, a FASTA whose nucleotide entries are records without features. |
| `record_label` | optional | Linear record label, equivalent to one repeated `--record_label` value. |
| `record_subtitle` | optional | Linear subtitle line, equivalent to one repeated `--record_subtitle` value. |
| `record_id` | optional | Record selector for this row, such as a record ID or `#1`. Required when the source file would otherwise load more than one displayed record. |
| `region` | optional | Row-scoped crop such as `1000-9000`, `1000..9000`, or `1000-9000:rc`. Do not include a record ID, record index, or file selector; the crop always applies to the record selected by this row. |
| `reverse_complement` | optional | Row-scoped reverse-complement flag. True values include `1`, `true`, `yes`, `y`, `on`; false values include blank, `0`, `false`, `no`, `n`, `off`, `none`, `null`, `-`. |
| `order` | optional | Positive integer used to sort rows before loading. Explicit values sort first in numeric order; blank values follow in table row order. Equal explicit values preserve table row order. |
| `row` | optional | Positive multi-record row. In Circular mode it requires `--multi_record_canvas`; in Linear mode it enables multi-record row layout. |
| `column` | optional | Positive integer used to order records from left to right within a multi-record row. |
| `record_group` | optional | Linear: rows that share a value are the windows of one record (see below). |

One table row represents one displayed record, except that rows sharing a `record_group` value are the windows of one record: they are drawn side by side in that row, ordered by `column`, and leave out the interval between them. Rows of one `record_group` must name the same file, `record_id`, and `row`, and each needs a `region`; their regions may overlap. Each row's `region`, `reverse_complement`, and `column` belong to its window, and the record's `record_label`, `record_subtitle`, `topology`, and `losat_gencode` are the values its rows give; rows that give different non-empty values are refused. Rows without a `record_group` value stay separate records, even when they name the same record in the same `row`. A table must use either all GenBank rows or all GFF3/FASTA rows; do not mix `gbk` with `gff`/`fasta`. Put `row`/`column` placement in the table instead of using `--multi_record_position`. In linear mode, put per-record labels, subtitles, selectors, crops, and orientation in the table instead of combining `--records_table` with `--record_label`, `--record_subtitle`, `--record_id`, `--region`, or `--reverse_complement`.

A `:rc` suffix and `reverse_complement` draw the same window. `region=1000-9000:rc` and `region=1000-9000` with `reverse_complement=1` both crop 1000..9000 of the record as stored in the file, then reverse-complement the crop. `--region` and `--reverse_complement` follow the same order.

For Linear input without a records table, repeat `--multi_record_position SELECTOR@ROW` once for every loaded record. `SELECTOR` uses the usual record selector syntax, including `#1`; quote values containing `#` in a shell. Records assigned to one row share one bp/px scale and are ordered by input order. `--linear_record_gap` sets the gap between them, and the figure keeps it; a row that cannot hold the gaps is refused. Without it the gap is 24 px, narrowed in a row whose gaps would take more than 25% of its width, so a row of many records (the contigs of a draft assembly) still draws. Multi-record rows cannot be combined with `--normalize_length`.

Minimal GenBank records table:

```tsv
gbk	record_label	record_subtitle	record_id	region	reverse_complement	order	row	column
a.gbk	Strain A		#1		0	1	1	1
b.gbk	Strain B		#1		0	2	1	2
c.gbk	Strain C		#1	1000-9000	1	3	2	1
```

Minimal GFF3 plus FASTA records table:

```tsv
gff	fasta	record_label	record_subtitle	record_id	region	reverse_complement	order	row	column
a.gff3	a.fna	Strain A		chr1	1000-9000	0	1	1	1
b.gff3	b.fna	Strain B		chr1		0	2	1	2
```

Gallery linear example: the BGC Gallery session uses five GenBank files, custom record labels, subtitles, and a reverse-complemented fifth record. Put those row-specific settings in `bgc_records.tsv`:

```tsv
gbk	record_label	record_subtitle	reverse_complement	order
BGC0000708.gbk	<i>Streptomyces lividus</i> CBS 844.73	Lividomycin biosynthetic gene cluster	0	1
BGC0000709.gbk	<i>Streptomyces fradiae</i> ATCC 10745	Neomycin biosynthetic gene cluster	0	2
BGC0000711.gbk	<i>Streptomyces fradiae</i> MCIMB 8233	Neomycin biosynthetic gene cluster	0	3
BGC0000712.gbk	<i>Streptomyces rimosus</i> subsp. <i>paromomycinus</i> NRRL 2455	Paromomycin biosynthetic gene cluster	0	4
BGC0000713.gbk	<i>Streptomyces ribosidificus</i> ATCC 21294	Ribostamycin biosynthetic gene	1	5
```

Then keep the other Gallery options, but replace `--gbk ...`, repeated `--record_label`, repeated `--record_subtitle`, and repeated `--reverse_complement` with:

```bash
gbdraw linear \
  --records_table bgc_records.tsv \
  --losat losatp --losatp_mode similarity_groups \
  --show_labels first \
  --pairwise_match_style curve \
  -o BGC0000708-BGC0000713 \
  -f interactive_svg
```

Gallery circular multi-record example: the `Vnig_TUMSAT-TG-2018` entry places six records from one GBFF file on two rows. Repeat the file path and select each record by `record_id`:

```tsv
gbk	record_id	order	row	column
GCF_015097735.1_ASM1509773v1_genomic.gbff	#1	1	1	1
GCF_015097735.1_ASM1509773v1_genomic.gbff	#2	2	1	2
GCF_015097735.1_ASM1509773v1_genomic.gbff	#3	3	2	1
GCF_015097735.1_ASM1509773v1_genomic.gbff	#4	4	2	2
GCF_015097735.1_ASM1509773v1_genomic.gbff	#5	5	2	3
GCF_015097735.1_ASM1509773v1_genomic.gbff	#6	6	2	4
```

Use it with `--multi_record_canvas`; do not also pass `--multi_record_position`:

```bash
gbdraw circular \
  --records_table vnig_records.tsv \
  --multi_record_canvas \
  --multi_record_size_mode auto \
  --multi_record_min_radius_ratio 0.55 \
  --multi_record_column_gap_ratio 0.1 \
  --multi_record_row_gap_ratio 0.05 \
  -p orchid \
  --track_type tuckin \
  -o Vnig_TUMSAT-TG-2018 \
  -f interactive_svg
```

### `--comparisons_table`

Use `--comparisons_table` in Linear mode when comparison endpoints are not implied by adjacent input order. The UTF-8 TSV has exactly three required columns:

| Column | Required | Meaning |
| --- | --- | --- |
| `blast` | yes | BLAST outfmt 6 or 7 path, resolved relative to the table. |
| `query` | yes | Displayed query record selector, such as `#1` or a unique record ID; a `source=losat` row may name one window of a record drawn in several windows, such as `NC_009725.2:1911335-1989004`. |
| `subject` | yes | Displayed subject record selector. |

Endpoints must be different records in adjacent rows. Any number of selected pairs may connect the same two rows, and repeated rows for the same pair are merged after the shared filters are applied. With `--losat`, an optional `source` column marks each row `table` (draw its `blast` file) or `losat` (compare the pair with LOSAT; leave `blast` empty), so one table can draw BLAST files beside searched pairs. With `--losat losatp`, a record pair that both a `table` row and a `losat` row name stops the run. The table cannot be combined with legacy `-b/--blast`. Legacy BLAST arguments remain adjacency-based and are rejected when a Linear row contains more than one record. The `n`th `-b` file belongs to loaded records `n` and `n + 1`, so more `-b` files than adjacent record pairs stop the run before drawing. With `-b` and two or more input files, or with GFF3 input, each file contributes one record: the first, or the first that matches `--record_id`.

Both `--comparisons_table` and `-b/--blast` read the first 12 outfmt 6 columns and ignore extra columns. Coordinates refer to the selected and cropped record on its source strand; `--reverse_complement` and reversed regions do not change how a table is read, and a row outside the record stops the run. See [Comparison and numeric tables](../REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables). A missing, unreadable, or malformed BLAST file stops the run with a non-zero exit status; `-b` no longer skips it. A table whose `qseqid` or `sseqid` names the other endpoint or another displayed record is rejected. See [Comparison and numeric tables](../REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables).

```tsv
blast	query	subject
MjeNMV.MelaMJNV.tblastx.out	#1	#3
PemoMJNVA.PeseMJNV.tblastx.out	#2	#4
```

### `--conservation_table`

Use `--conservation_table` in circular mode to keep BLAST paths, optional comparison sequence paths, ring labels, and colors together. It cannot be combined with `--conservation_blast`, `--conservation_sequence`, `--conservation_genome`, `--conservation_labels`, `--conservation_colors`, or `--conservation_losat_gencode`.

Allowed columns:

| Column | Required | Meaning |
| --- | --- | --- |
| `blast` | yes; rejected with `--losat` | Path to a precomputed BLAST outfmt 6 or 7 file. |
| `comparison_sequence` | optional; required with `--losat` | Comparison genome (FASTA, GenBank, or DDBJ): the ring query with `--losat`, otherwise used only for interactive comparison-span export. The files of a genome split over several files go in one cell, separated by `;` (`chromosome.gb;plasmid.gb`); each path is resolved relative to the table, and an empty path between separators is rejected. |
| `losat_gencode` | optional | TLOSATX genetic code of the ring with `--losat tlosatx` (empty cells use 1); rejected with `--losat losatn`, unused without `--losat`. |
| `label` | optional | Similarity ring label. If the column is present, row order supplies the label list. |
| `color` | optional | SVG color name or `#RRGGBB`. If the column is present, row order supplies the color list; an empty cell takes the `--conservation_color_scheme` color. |

The row order defines the ring order. Thresholds and geometry still stay on the CLI, for example `--conservation_reference`, `--bitscore`, `--evalue`, `--identity`, `--alignment_length`, `--conservation_ring_width`, and `--conservation_ring_gap`.

Without `--losat`, `comparison_sequence` does not change static ring geometry or filtering. Omit it when only the reference span should be available in an interactive SVG. The retired `comparison_fasta` column is rejected with a message naming `comparison_sequence`.

```tsv
blast	label	color
ref_a.blast.tsv	Reference A	#E15759
ref_b.blast.tsv	Reference B	#4E79A7
```

### `--feature_density_table`

A feature density track shows, in each window along a record, how many features of a kind lie there (`count`) or what percentage of the window they cover (`coverage`). Use it in either mode, as a band of colored cells (`heatmap`) or as a histogram. Give each track with `--feature_density_track` as `key=value` words, or give them all in a TSV file with `--feature_density_table`, whose first line names the columns; both may be given, the table's tracks first.

| Column | Required | Meaning |
| --- | --- | --- |
| `id` | yes | The track's name, without spaces or any of `, @ : = ;`. A track slot names it: `density:feature_density@track=<id>`. |
| `type` | yes | The feature type to read, or `*` for every type. `source` features are never read. |
| `qualifier` | optional | A qualifier the features must carry (any case), or `hash`, `location`, `record_location` as in the feature visibility table. |
| `value` | optional; needs `qualifier` | A regular expression searched in the qualifier's values, ignoring case. |
| `min_length`, `max_length` | optional | Bounds in bp on the bases a feature covers (the sum of its parts), inclusive. |
| `metric` | optional | `count` (default): the features in the window, a feature of several parts counted once. `coverage`: the percentage of the window's bases inside the features. |
| `style` | optional | `heatmap` (default) or `histogram`. |
| `window`, `step` | optional | Window and step in bp. Empty cells take `--window` and `--step`, or, when those are not given, the automatic window and step of the longest record in the figure (with `--one_circle`, of all the bases the circle draws), so that the records of one figure share one window. |
| `color` | optional | SVG color name or `#RRGGBB`: the heatmap's top color or the histogram's fill (default: the depth fill color). |
| `caption` | optional | The Legend row's text; by default it states the query and the window, for example `gene per 20 kbp`. |
| `empty` | optional | `draw` (default): the track is drawn even when no feature matches it. `omit`: a figure in which no feature of the drawn records (or of the selected region) matches the track leaves it out, with its slot and its Legend row, and the run writes one INFO line for that figure. When one record of a figure matches, the track is drawn on every record of that figure; records drawn as separate figures decide one by one. An annotation slot whose `anchor_slot` or `to_slot` names an `omit` track's slot is refused. |

Windows wrap round the origin of a circular record and stop at the ends of a linear record or a crop. The tracks of one figure share one scale per track. Without `--circular_track_slot` or `--linear_track_slot`, each track is drawn next to the features as slot `density_<id>`; with explicit slots, only the tracks a slot names are drawn.

```tsv
id	type	qualifier	value	metric	style	window	step
genes	gene				heatmap	20000	5000
ltr	repeat_region	rpt_type	long_terminal_repeat	coverage	histogram	50000	10000
```

### `--legend_rows`

Use `--legend_rows` in either mode to rename, hide, or order Legend rows. The
UTF-8 TSV has the header `key	name	hidden	position` and one line per row. A
quote is part of the cell it is in:

| Column | Meaning |
| --- | --- |
| `key` | The row's key, as the SVG writes it in `data-legend-key`, such as `CDS` or `GC content`. Spaces around it are ignored. Each key on one line. |
| `name` | The row's new name; blank keeps its name. |
| `hidden` | `true` hides the row; `false` or blank shows it. |
| `position` | The row's place, from 1, on every shown line or on none; a hidden row may leave it blank. Rows the table does not list follow the listed ones in their order. |

Any Legend name (a name here, a color table's legend name, a similarity-ring
label, a gradient title) can set words in italics with `<i>...</i>`, as
`--species` does: `<i>Danio rerio</i> (zebrafish)`. The name is read as markup
only when its `<i>` and `</i>` tags are lower case, paired, not nested, and not
empty, and it has no other `<`, `>`, or `&`; any other name is drawn as
written. The Legend is as wide as the drawn italic words.

A key the Legend does not draw is ignored. Two shown rows with one name and
one swatch are drawn as one row; with different swatches their names are
numbered, `Genes (1)` and `Genes (2)`. A hidden row stays in the SVG with
`display="none"` and takes no room, even when every row is hidden. Hidden rows and the attributes that record
the drawn values (`data-gbdraw-base-*`) stay in the SVG so that a Session's
Result can be edited in the Web app; viewers do not draw them. The edits reach the feature rows and the
GC rows, not the similarity-ring or identity block. The config keys are
`objects.legends.row_names` (`[key, name]` pairs), `objects.legends.hidden_rows`,
and `objects.legends.row_order` (lists of keys); `--save_session` keeps them
and `gbdraw render --session` draws them.

```tsv
key	name	hidden	position
rRNA			1
CDS	Protein-coding genes		2
tRNA		true	3
```

A line that names a feature type's own row, such as `CDS`, renames that row
and keeps its default color, as renaming the row in the Web app's Legend
editor does:

```tsv
key	name	hidden	position
CDS	Coding
```

While a color rule with a Legend name takes some of the type's features, the
type's name names its "other" row (`other proteins` for `CDS`), unless the
table gives that row a name of its own.

`--canvas_padding TOP,RIGHT,BOTTOM,LEFT` adds room in px around the figure
(config key `canvas.padding`); see
[Figure size and PNG DPI](../REFERENCE/output-formats-and-export.md#figure-size-and-png-dpi).

### Similarity-ring colors and legend

`--conservation_color_scheme` colors every ring without a color of its own,
by its position among the drawn rings counted from the outermost ring:

| Value | Ring colors |
| --- | --- |
| `same` (default) | Every ring `#8b9cc1`, the configured default (`objects.conservation.max_color`). |
| `ten` | `#81a5cc #e5a972 #8fc4c0 #d38282 #c6bebb #7cb075 #be92b2 #ead487 #ae8e7c #ffafb7`, repeating from ring 11. |
| `per_five` | One color per five rings: `#8b9cc1 #c88890 #62ad9a #bf89ab #7caa7e #bc9464`, repeating from ring 31. |

A color given with `--conservation_colors` or in the `color` column of
`--conservation_table` wins under every scheme. Write `auto` in
`--conservation_colors` (an empty cell in the table) for a ring that takes the
scheme color. A ring with a color draws its identity from a light tint of that
color to the color; a ring without one (`same`) draws the default gradient
(`objects.conservation.min_color` to `max_color`). The config key is
`objects.conservation.color_scheme`.

When every drawn ring has one color, the legend lists the rings by name from
`outer` to `inner`, then one band, the outermost ring's gradient, with one
scale line under it (the minimum identity, `identity`, and `100%`). When the drawn rings are not all one
color, each name has its ring's own identity ramp beside it, and one scale line
(the minimum identity, `identity`, and `100%`) stands under the last ramp;
`outer` and `inner` stand above and below the names only when two or more
rings share a color. A ring without a color counts as
`objects.conservation.max_color`.

The single-track geometry options `--feature_width`, `--depth_width`,
`--gc_content_width`, `--gc_content_radius`, `--gc_skew_width`, and
`--gc_skew_radius` are supported CLI and Web shortcuts. The CLI converts each
value to `w` or `r` on the matching built-in slot. These options may accompany
`--circular_track_order`, but they cannot be combined with
`--circular_track_slot` or `--circular_track_table`. Put the geometry directly
on each explicit slot in those forms.

### `--circular_track_table`

Use `--circular_track_table` in circular mode to describe slot order and axis placement. It cannot be combined with `--circular_track_order`, `--circular_track_slot`, or `--circular_track_axis_index`.

Allowed columns:

| Column | Required | Meaning |
| --- | --- | --- |
| `id` | yes | Unique slot ID, for example `features`, `gc_content`, or `a_skew_2`. |
| `renderer` | yes | Renderer name. Supported values are `features`, `ticks`, `dinucleotide_content`, `dinucleotide_skew`, `depth`, `sequence_conservation`, and `spacer`; aliases such as `gc_content`, `gc_skew`, `skew`, and `conservation` are accepted. |
| `side` | optional | `outside`, `axis`, or `inside`. If omitted, rows default to `inside`, except the first `features` row may become `axis` when no explicit axis row exists. |
| `r` | optional | Slot radius scalar. Values may be ratios such as `0.8`, percentages such as `80%`, or pixels such as `200px`. |
| `w` | optional | Slot width scalar, using the same scalar syntax as `r`. |
| `inner_gap_px` | optional | Finite nonnegative inner gap in pixels. The approved text grammar accepts decimal/exponent values with optional case-insensitive `px`; blank means auto (runtime implementation pending). |
| `outer_gap_px` | optional | Finite nonnegative outer gap in pixels. The approved text grammar accepts decimal/exponent values with optional case-insensitive `px`; blank means auto (runtime implementation pending). |
| `z` | optional | Integer SVG layering order: slots paint from the lowest `z` up. Within one `z`, underlay annotation overlays paint first and foreground overlays last, each in the order the rows are written. |
| `params` | optional | Comma-separated renderer-specific parameters in `key=value` form, for example `nt=AT,legend_label=AT skew`. Structural settings belong in their dedicated columns and cannot be repeated here. |

The approved pure pixel text grammar is limited to Circular `inner_gap_px`/`outer_gap_px` and Linear `height`/`spacing`; height must be positive, while gaps and spacing may be zero. It does not change Circular `r`/`w` ratio or percent semantics, numeric-only typed JSON gaps, or the existing Linear `ScalarSpec` representation. See [the approved issue #600 outcome](../internal/issue-600-implementation-20260926/APPROVED_PRODUCT_DECISIONS.md#trackspixel-text-input-domain); static authority integration and runtime implementation are pending.

Only one row may use `side=axis`, and it must use `renderer=features`. That row defines the circular axis boundary and is converted internally to a split feature slot. Rows with `side=outside` are placed before the axis boundary, and rows with `side=inside` are placed after it. Relative row order is preserved within each side group.

Do not put slot identity, renderer, placement, geometry, layering, or generic state keys in `params`. Reserved keys and aliases include `id`, `renderer`, `type`, `side`, `r`, `radius`, `w`, `width`, `inner_gap_px`, `outer_gap_px`, `z`, `z_index`, `zindex`, `enabled`, `show`, and `visible`. Retired Circular keys `spacing`, `strict`, `compress`, and `reserve` are rejected whether supplied as slot fields or parameters. Feature rows also reserve `lane_direction` and `lanes`; use the table's `side` column and Axis row to select the feature lane. Renderer-specific keys such as `nt`, `positive_color`, `negative_color`, `legend_label`, and `tick_label_layout` remain valid; a key the row's renderer does not take is an error, as for `--circular_track_slot`.

```tsv
id	renderer	side	r	w	params
features	features	axis
gc_content	dinucleotide_content	inside		0.1	nt=GC
gc_skew	dinucleotide_skew	inside		0.1	nt=GC
ticks	ticks	inside			tick_label_layout=label_in_tick_out
```

Gallery HmmtDNA AT skew example: the `HmmtDNA_ATskew` entry adds an AT skew ring to the standard GC content, GC skew, feature, and tick slots. The equivalent `hmmt_tracks.tsv` is:

```tsv
id	renderer	side	r	w	params
features	features	axis
gc_content	dinucleotide_content	inside		0.1	nt=GC
gc_skew	dinucleotide_skew	inside		0.1	nt=GC
a_skew_2	dinucleotide_skew	inside		0.1	nt=AT,positive_color=#deaf6e,negative_color=#7294e3,legend_label=AT skew
ticks	ticks	inside			tick_label_layout=label_in_tick_out
```

Use it like this:

```bash
gbdraw circular \
  --gbk HmmtDNA.gbk \
  --circular_track_table hmmt_tracks.tsv \
  --track_type middle \
  --window 500 \
  --step 50 \
  --species '<i>Homo sapiens</i>' \
  --labels out \
  -l left \
  -o HmmtDNA_ATskew \
  -f interactive_svg
```

Depth tracks use repeatable `--depth_track` groups. Each group is one logical
track; provide one file to reuse it for every record, or one file per record.
Each `--depth_track_*` option takes one value for every track or one value per
track, in the order of the `--depth_track` groups. The file forms and how each
is read are in [Comparison and numeric tables](../REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables).
Semantic SVG track hooks identify the renderer and logical slot; internal ID
spelling is deterministic but is not a cross-version selector contract.

For the exact-reference and non-interactive ambiguity behavior of
`--similarity_alignment_feature`, see [Strict Similarity Group
alignment](../REFERENCE/command-line.md#strict-similarity-group-alignment).

[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)
