[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | **Recipes** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)

# Recipes

Start from gbdraw command-line templates to draw circular and linear genome
diagrams. Find examples for comparing genomes, customizing colors and labels,
and exporting figures.

Supply the required inputs from one working directory and check record
identifiers before adapting a template. For version-pinned, clean-directory
workflows, use the [Tutorials](./TUTORIALS/README.md). The [command-line
technical documentation](./REFERENCE/command-line.md) describes exact option
behavior.

## Contents

- [Circular diagrams](#circular-diagrams)
- [Linear diagrams](#linear-diagrams)
- [Chromosome-scale overview](#chromosome-scale-overview)
- [Comparative genomics](#comparative-genomics)
- [Color and label tables](#color-and-label-tables)
- [GFF3 input](#gff3-input)
- [Output formats](#output-formats)

## Circular diagrams

### Basic circular genome diagram

```bash
gbdraw circular --gbk genome.gb -o output -f svg
```

### Separate forward and reverse strands

```bash
gbdraw circular --gbk genome.gb -o output -f svg --separate_strands
```

### Use a built-in palette

```bash
gbdraw circular --gbk genome.gb -o output -f svg --separate_strands -p orchid
```

See [color_palette_examples.md](../examples/color_palette_examples.md) for the available palettes.

### Add a center label

```bash
gbdraw circular \
  --gbk genome.gb \
  -o output \
  -f svg \
  --species "<i>Escherichia coli</i>" \
  --strain "K-12"
```

### Add a top or bottom plot title

```bash
gbdraw circular \
  --gbk genome.gb \
  -o output \
  -f svg \
  --plot_title "Comparison overview" \
  --plot_title_position top
```

### Show labels

```bash
gbdraw circular --gbk genome.gb -o output -f svg --track_type middle --labels
```

`--track_type` selects a circular preset. Custom track slots can reorder tracks while inheriting omitted geometry from that preset; the circular axis stays fixed and is not configurable as a slot.

### Reorder circular tracks without calculating radii

```bash
gbdraw circular \
  --gbk genome.gb \
  -o output \
  -f svg \
  --track_type middle \
  --circular_track_order features,ticks,gc_skew,gc_content
```

The order list above swaps GC skew and GC content while keeping the record-specific `middle` preset radii, widths, spacing, and tick defaults unless a slot explicitly overrides them.

### Show outer and inner labels

```bash
gbdraw circular --gbk genome.gb -o output -f svg --track_type middle --labels both
```

### Hide GC, skew, and legend

```bash
gbdraw circular --gbk genome.gb -o output -f svg --no-gc --no-skew --legend none
```

### Hide coordinate ticks but keep the circular axis

```bash
gbdraw circular --gbk genome.gb -o output -f svg --hide_scale
```

This hides the primary coordinate ticks and labels in an implicit Circular
layout. An explicit `--circular_track_order`, `--circular_track_slot`, or
`--circular_track_table` remains authoritative: omit or disable its `ticks`
slot to hide that scale.

### Resolve overlapping features

```bash
gbdraw circular --gbk plasmid.gb -o output -f svg --resolve_overlaps
```

### Render feature types behind the feature track

New diagrams render `repeat_region` as an underlay by default. Underlays use each feature's resolved color, cover the full feature band, and do not consume overlap lanes or produce feature labels.

```bash
gbdraw circular \
  --gbk genome.gb \
  --feature_shape misc_feature=underlay \
  -k CDS,rRNA,tRNA,repeat_region,misc_feature \
  -o feature_underlays \
  -f interactive_svg
```

Use `--feature_shape repeat_region=rectangle` to restore the older foreground repeat blocks, or `repeat_region=arrow` for strand-aware repeat glyphs. Rendering does not change visibility: an unselected feature remains hidden unless a specific color rule or feature visibility `show` rule reveals it.

Automatic feature underlays remain feature metadata, not region-annotation rows. With custom track slots, provide exactly one enabled feature slot; the underlay follows that slot even when its ID is not `features`.

### Draw narrower arrows

```bash
gbdraw circular \
  --gbk genome.gb \
  --arrow_head_length_ratio auto \
  --arrow_shaft_width_ratio 0.75 \
  -o narrow-arrows \
  -f svg
```

This writes `narrow-arrows.svg`. Auto extends the mode-specific head length by
the thickness removed from the shaft. The settings apply to every feature type
rendered as `arrow`. Ratios must be positive and finite; the shaft ratio must
not exceed `1` and defaults to `1.0`.

See [feature presentation](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#feature-presentation)
for exact visibility, shape, stroke, and overlap behavior.

### Place multiple records on one shared canvas

```bash
gbdraw circular \
  --gbk file_with_multiple_records.gb \
  -o output \
  -f svg \
  --multi_record_canvas \
  --multi_record_size_mode auto
```

## Linear diagrams

### Basic linear genome diagram

```bash
gbdraw linear --gbk genome.gb -o output -f svg
```

### Show labels for all records

```bash
gbdraw linear --gbk genome.gb -o output -f svg --show_labels all
```

### Show labels only on the first record

```bash
gbdraw linear --gbk genome1.gb genome2.gb -o output -f svg --show_labels first
```

If the run stops with "Linear labels do not fit", run it again with an option the message lists; see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit).

### Put tracks below the axis

```bash
gbdraw linear --gbk genome.gb -o output -f svg --track_layout below
```

### Use a ruler on the axis

```bash
gbdraw linear \
  --gbk genome.gb \
  -o output \
  -f svg \
  --track_layout below \
  --scale_style ruler \
  --ruler_on_axis
```

### Hide the coordinate scale but keep record axes

```bash
gbdraw linear \
  --gbk genome.gb \
  -o output \
  -f svg \
  --hide_scale
```

This removes the bottom bar or ruler and any coordinate ticks and labels on
record axes. Each record's main axis line remains visible.

### Crop a region

```bash
gbdraw linear \
  --gbk genome.gb \
  --region Record1:101-300 \
  -o output \
  -f svg
```

### Reverse-complement selected inputs

```bash
gbdraw linear \
  --gbk genome1.gb genome2.gb \
  --reverse_complement false \
  --reverse_complement true \
  -o output \
  -f svg
```

### Use a records table for row-specific inputs

Create `records.tsv`:

```tsv
gbk	record_label	record_id	region	reverse_complement	order
genome1.gb	Genome 1	#1		0	1
genome2.gb	Genome 2	#1	101-20000	1	2
```

Then run:

```bash
gbdraw linear \
  --records_table records.tsv \
  -o output \
  -f svg
```

See [input formats and TSV schemas](./REFERENCE/input-formats-and-tsv-schemas.md)
for record, comparison, conservation, annotation, and track table fields.

### Highlight named regions

Create `annotations.tsv`:

```tsv
set_id	id	mark	start	end	label	fill	fill_opacity	legend_label
review	window	band	1000	5000	Review window	#f59e0b	0.25	Review region
```

```bash
gbdraw circular \
  --gbk genome.gb \
  --annotation_table annotations.tsv \
  --circular_track_slot review:annotations@set_id=review,side=outside,w=28px \
  --circular_track_slot features:features@side=overlay \
  --circular_track_slot ticks:ticks@side=inside \
  -o annotated \
  -f svg
```

For a Linear row, replace the circular slots with `--linear_track_slot review:annotations@set_id=review,side=above,h=28px` and a feature slot.

## Chromosome-scale overview

### Draw a whole genome on one circle

```bash
gbdraw circular --gbk genome.gb -o output -f svg --preset overview --one_circle
```

This writes `output.svg` with every record on its own arc of one circle:
coordinate ticks, a feature density track of genes, a feature density track of
`repeat_region` coverage, and GC content in percent, with no features drawn
one by one and no labels.

### Draw each chromosome as a linear row

```bash
gbdraw linear --gbk genome.gb -o output -f svg --preset overview
```

This writes `output.svg` with one row per record: a ruler on the record's
axis, then the same two feature density tracks and GC content.

### Add a setting to an overview

```bash
gbdraw circular --gbk genome.gb -o output -f svg --preset overview --one_circle --skew
```

An option you type wins over the preset: `--skew` adds a GC skew ring inside
GC content. Options that write the track stack, such as
`--circular_track_order`, are refused with `--preset overview`; see
[Chromosome-scale overview](./REFERENCE/command-line.md#chromosome-scale-overview)
for each combination.

## Comparative genomics

### Two-genome comparison

```bash
blastn -query genome1.fasta -subject genome2.fasta -outfmt 7 -out blast.out

gbdraw linear \
  --gbk genome1.gb genome2.gb \
  -b blast.out \
  --align_center \
  --separate_strands \
  -o comparison \
  -f svg
```

### Two-genome comparison with LOSATN

```bash
gbdraw linear \
  --gbk genome1.gb genome2.gb \
  --losat losatn \
  --align_center \
  --separate_strands \
  -o losatn_comparison \
  -f svg
```

gbdraw runs the nucleotide search itself with native LOSAT or NCBI `blastn`; do not combine `--losat` with `-b/--blast`. Use `--losat tlosatx` for translated comparisons. See [Install native LOSAT](./REFERENCE/command-line.md#install-native-losat).

### Multi-genome comparison

```bash
gbdraw linear \
  --gbk A.gb B.gb C.gb \
  -b A_vs_B.blast.out B_vs_C.blast.out \
  --align_center \
  --separate_strands \
  -o multi_comparison \
  -f svg
```

### Selected comparisons across multi-record rows

This template uses the example tables of a source checkout. Run
`python tools/test_data.py fetch` there first: the comparison results they
list are large inputs kept outside git.

```bash
gbdraw linear \
  --records_table examples/linear_multi_records.tsv \
  --comparisons_table examples/linear_multi_comparisons.tsv \
  --linear_record_gap 28 \
  --identity 97 \
  --alignment_length 500 \
  --scale_style ruler \
  --ruler_on_axis \
  -o linear_multi_record \
  -f svg
```

The records table assigns `row` and `column`; the comparisons table declares `blast`, `query`, and `subject`. Use this form whenever a row contains more than one record. `-b/--blast` remains the shorter adjacency-based form for one-record-per-row layouts.

### Run a protein comparison from CDS annotations

```bash
gbdraw linear \
  --gbk genome1.gb genome2.gb genome3.gb \
  --losat losatp --losatp_mode similarity_groups \
  --show_labels orthogroup_top \
  --pairwise_match_style curve \
  -o protein_orthogroup \
  -f svg
```

If the run stops with "Linear labels do not fit", run it again with an option the message lists; see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit).

Use `--losatp_mode pairwise`, `similarity_groups`, or `collinear`. The
`similarity_groups` mode creates gbdraw similarity groups for visualization; it does
not infer phylogeny-based orthogroups. Do not combine `--losat` with
`-b/--blast`. The [comparison technical
documentation](./REFERENCE/comparison-programs-thresholds-and-results.md)
defines all three modes. Complete projects cover [Similarity
groups](./TUTORIALS/compare-proteins-losatp.md#on-the-command-line) and [Collinear
blocks](./TUTORIALS/compare-proteins-losatp-collinear.md#on-the-command-line).

### Filter BLAST ribbons

```bash
gbdraw linear \
  --gbk genome1.gb genome2.gb \
  -b blast.out \
  --evalue 1e-99 \
  --bitscore 5000 \
  --identity 90 \
  --alignment_length 1000 \
  -o filtered \
  -f svg
```

### Circular BLAST similarity rings

```bash
blastn -query comparison.fasta -subject reference.fasta -outfmt 7 -out comparison_vs_reference.blast.out

gbdraw circular \
  --gbk reference.gb \
  --conservation_blast comparison_vs_reference.blast.out \
  --conservation_reference subject \
  --conservation_labels "Comparison" \
  --identity 75 \
  --alignment_length 500 \
  -o circular_conservation \
  -f svg
```

Pass more `--conservation_blast` files to add rings. Each ring shows raw BLAST HSP spans, not an inferred measure of evolutionary conservation. Reverse-coordinate BLAST rows are drawn as reverse hits rather than circular wraparound hits.

To let gbdraw run the nucleotide search for the ring, give the comparison genome instead of a BLAST file:

```bash
gbdraw circular \
  --gbk reference.gb \
  --losat losatn \
  --conservation_sequence comparison.fasta \
  -o circular_losatn_ring \
  -f svg
```

For a standalone interactive SVG with both matched spans available, add one comparison genome (FASTA, GenBank, or DDBJ) per BLAST source:

```bash
gbdraw circular \
  --gbk reference.gbk \
  --conservation_blast comparison_vs_reference.blast.out \
  --conservation_sequence comparison.fna \
  --conservation_reference subject \
  -f interactive_svg \
  -o circular_comparison
```

## Color and label tables

### Override default feature colors

Create `modified_colors.tsv`:

```tsv
CDS	#d3d3d3
```

Then:

```bash
gbdraw circular --gbk genome.gb -d modified_colors.tsv -o output -f svg
```

### Highlight specific genes

Create `highlight.tsv`:

```tsv
CDS	product	polymerase	red	Polymerase
CDS	product	helicase	blue	Helicase
```

Then:

```bash
gbdraw circular --gbk genome.gb -t highlight.tsv -o output -f svg
```

### Prefer gene names over product labels

Pass `--qualifier_priority CDS=gene,product` to take each CDS label from `gene` when present and from `product` otherwise, with no separate file. Repeat `--qualifier_priority` for other feature types; a TSV file still works. For a linear diagram, use `--show_labels` in place of `--labels`.

```bash
gbdraw circular --gbk genome.gb --labels --qualifier_priority CDS=gene,product -o output -f svg
```

### Label only named genes with their gene names

Create `genes.tsv` to keep labels only for the genes you list:

```tsv
CDS	gene	^(dnaA|recA)$
```

Then draw the diagram with `--qualifier_priority CDS=gene` so each CDS takes its label from `gene` instead of checking `product` first:

```bash
gbdraw circular --gbk genome.gb --labels --label_whitelist genes.tsv --qualifier_priority CDS=gene -o output -f svg
```

Replace `dnaA|recA` with your own gene names separated by `|`, keeping `^` and `$` so a short name like `recA` does not also match `recAB`. For a linear diagram, use `--show_labels` in place of `--labels`.

### Override label text after filtering

Create `label_override.tsv`:

```tsv
*	*	label	^hypothetical protein$	HP
```

Then:

```bash
gbdraw circular --gbk genome.gb --labels --label_table label_override.tsv -o output -f svg
```

## GFF3 input

### Circular plot from GFF3 + FASTA

```bash
gbdraw circular --gff annotations.gff --fasta sequence.fasta -o output -f svg
```

### Linear plot from GFF3 + FASTA

```bash
gbdraw linear --gff annotations.gff --fasta sequence.fasta -o output -f svg
```

## Output formats

### Set the font

```bash
gbdraw linear --gbk genome.gb --font_family "DejaVu Serif" -o serif -f svg
```

`--font_family` applies to all diagram text. To use a font file that is not installed, add `--font_file PATH`. See [Fonts](./REFERENCE/output-formats-and-export.md#fonts).

### Export to multiple formats

```bash
gbdraw circular --gbk genome.gb -o output -f svg,png,pdf
```

PNG, PDF, EPS, and PS require CairoSVG to be installed.

### Export standalone interactive SVG

```bash
gbdraw circular --gbk genome.gb -o output -f interactive_svg
gbdraw linear --gbk genome1.gb genome2.gb -o output -f svg,interactive_svg
```

`interactive_svg` writes the normal `output.svg` plus `output.interactive.svg`. The older spelling `interactive-svg` remains accepted as a compatibility alias.
It does not require CairoSVG, Node.js, Playwright, Chromium, or a web build step.
Open the interactive file in a browser; some desktop SVG viewers block embedded scripts.

[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | **Recipes** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)
