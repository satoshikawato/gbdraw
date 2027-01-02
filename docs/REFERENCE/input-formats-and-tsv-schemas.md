[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](README.md) | [Command line](command-line.md) | [FAQ](../FAQ.md)

# Input formats and TSV schemas

gbdraw reads GenBank, DDBJ, EMBL, paired GFF3 and FASTA, or FASTA alone for
genome diagrams. See how it parses records and how to format TSV files for
BLAST hits, depth tracks, or colors and labels.

## Sequence and annotation files

GenBank and GBFF files may contain one or more biological records. DDBJ records
are read in GenBank flat-file format. EMBL flat files are read through the same
`--gbk` option and Web file input: a file whose first non-blank line starts with
`ID` and three spaces is EMBL, any other is GenBank. gbdraw preserves the parsed
record ID, description, topology, sequence, feature locations, strand, and
qualifiers. The reader does not split one biological sequence into artificial
records.

Any input file may be gzip-compressed, as NCBI and ENA distribute them
(`.gbff.gz`, `.fna.gz`, `.gff.gz`): a flat file, GFF3, FASTA, a TSV table, a
depth file, or a Session. gbdraw tells a gzip file by its first two bytes, not
its name, and reads it as the plain file it holds, in the command line, the
Python API, and the Web app alike. A Session saved from a gzip upload holds the
gzip file as it is, under the uploaded name. bzip2, xz, and zstd files are not read.
A gzip input file expands to at most 2 GiB (2,048 MiB, 2,147,483,648 bytes):
a larger one is refused with its name, because a small gzip file can expand to
many gigabytes. Decompress it and give the plain file, which has no size limit. A
Session file keeps its own limits.

A flat file, GFF3, or FASTA file, a comparison genome included, is read as
UTF-8. A file that is not UTF-8 is read again in the computer's locale
encoding, so a file that a Windows editor saved in its code page (for example
cp1252 or cp932) still reads there. Where the locale is UTF-8, as on Linux,
macOS, and in the Web app, such a file stops with an error.

Before parsing, the reader repairs two layouts that other tools write: a
`LOCUS` name that contains spaces (Geneious) is read with each run of spaces
as one `_`, and tabs that indent a feature-table line, or separate a feature
key from its location, are read as the standard column layout. A tab inside a
qualifier value is kept. Feature keys are matched to the INSDC spelling
regardless of case, so a GFF3 type `cds` or `trna` is read as `CDS` or `tRNA`.
A file without any record stops with an error that says whether it is empty,
FASTA, or neither flat-file format. A record without a sequence (a `CONTIG`
line or no `ORIGIN` sequence, as in NCBI's default GenBank download of a
scaffold) stops both diagram modes with an error that names the record; download
it as "GenBank (full)" (`rettype=gbwithparts`), or give the sequence as GFF3
and FASTA.

GFF3 must be paired with FASTA from the same biological source. GFF3 column 1
and the first token of the matching FASTA header must agree exactly. The
records are the FASTA sequences that have GFF3 rows, including a row that only
declares a `region`; a FASTA sequence with no GFF3 row is not a record, in the
command line and the Web app alike. A FASTA file must not repeat the ID of a
sequence that a GFF3 record names; such a repeat is an error that names the
file and the ID. Repeats among sequences without GFF3 rows are ignored.
Sequence letters may be upper or lower case; the [GC content and skew
formulas](./palettes-feature-rules-labels-shapes-and-tracks.md#gc-content-and-skew-formulas)
say which letters GC content, GC skew, and the GC percent of a circular
definition count.

A FASTA given without GFF3 (`--fasta` alone, a records-table row with only
`fasta`, `read_fasta()` or `FastaInputSource` in Python, or the **FASTA** input
type in the Web app) draws each entry as a record with its sequence and no
features. The record ID is the first token of the header. Each entry must hold
at least one letter, and every letter must be an IUPAC nucleotide code
(`ACGTURYSWKMBDHVN`, either case); otherwise the file is refused with an error
that names the record, so a protein FASTA is not drawn. A repeated ID is
drawn and warned about, as for GenBank. FASTA makes no topology claim, so
its records have unknown topology: a setting that needs a complete circular
record, such as a display start, needs **Circular record** in the Web app or
`--record_topology circular`.

Coordinates are 1-based and inclusive; strand is `+` or `-`; CDS phase is `0`,
`1`, or `2`. `ID` values should be unique, and `Parent` should preserve the
source annotation model. Rows that share an `ID` form one multipart feature;
rows without an `ID` are separate features. A row may name several parents
(`Parent=t1,t2`, an exon shared by two isoforms): when every row of an `ID`
names the same parents, the rows form one feature, drawn once; when they
differ, each parent gets one feature made of its own rows, and parents with
the same rows share one feature. Rows whose parents are missing from the file
(a file cut to its CDS rows) form the same features as with the parents
present. Spaces around the
`;` between attributes are ignored (exonerate writes ` ; `).

CDS protein sequences use the GenBank `/translation` qualifier or the GFF3
`translation` attribute when present. Otherwise gbdraw translates the CDS
nucleotides with `transl_table` (default 1). The reading frame starts at
`codon_start` or, for GFF3, at the phase of the 5'-most CDS part. As in INSDC
`/translation`, the first residue is `M` when the 5' end is complete, the frame
starts at the first base, and the first codon is a start codon of that table;
for example, `GTG` and `TTG` become `M` in table 11. A 5' end is incomplete when
its position is fuzzy (`<` on the plus strand, `>` on the minus strand) or GFF3
has `start_range` (plus strand) or `end_range` (minus strand). Such a CDS, one
read from frame 2 or 3, and a `pseudo` or `pseudogene` CDS translate the first
codon literally. `transl_except` is not applied. Feature popups and Interactive SVG
metadata do not translate a `pseudo`, `pseudogene`, or fuzzy-location CDS.

When one source contains several records, select the intended record by ID or
index, or explicitly expand all records. Use Circular presentation for a
complete record whose biological topology is circular. Cropping a region or
splitting a sequence does not make it circular.

A Circular comparison genome (`--conservation_sequence`, the
`comparison_sequence` table column, or `comparison_sequence_source` in Python)
is read by content: a file whose first line starts with `>` is FASTA, and one
that starts with `LOCUS` is a GenBank or DDBJ flat file. One file is one
genome; all of its records form the LOSAT query. A genome split over several
files (`--conservation_genome`, a `;`-separated `comparison_sequence` cell, or a
list of paths in `conservation_sequence_files`) reads every file whole, in the
given order, as one genome; two of its files must not share a record ID. Only record IDs and sequences
are used, so the same sequence gives the same ring in any of the three formats.
A flat-file record without sequence (an empty `ORIGIN` or `CONTIG` only) stops
the run with `INPUT_UNREADABLE` (`SEQUENCE_MISSING`). The TLOSATX genetic code
comes from `--conservation_losat_gencode` (default 1), never from
`/transl_table`.

## Comparison and numeric tables

BLAST-compatible input is tab-separated UTF-8 text. gbdraw reads the first 12
outfmt 6 columns by position: `qseqid`, `sseqid`, `pident`, `length`,
`mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`, `evalue`, and
`bitscore`. Extra columns, such as those from `-outfmt "6 std qlen slen"`, are
ignored and reported in an INFO log. A line whose first non-blank character is
`#` is an outfmt 7 comment; a `#` or quote inside a field is part of the value.
An empty table or a table with only comment lines has no rows. The IDs must be
non-empty, `length`, `mismatch`, `gapopen`, and the four coordinates must be
integers, and the other values must be finite numbers. The command line, Python
API, web app, and Circular similarity rings apply the same rule. For a Linear
comparison, a row with fewer than 12 columns, a value of the wrong type, or a
missing or unreadable file stops the run; the error names the line of a
malformed row. In the web app, Generate reports a comparison-input error whose
details give that line. A Circular similarity ring whose table is rejected is
skipped with a warning and keeps its ring position.

Coordinates use the search frame: the selected and cropped record, 1-based,
on the source strand, as a search of that record reports them. A crop shifts
coordinates to the cropped record. Reverse complementation does not change the
table: gbdraw maps a row onto a reverse-complemented record when it draws it,
so the same table draws the same homologous region in either orientation, on
the command line, in the Python API, and in the web app. A row outside
1..record length stops the run with a comparison-input error. Tables made for
the full record do not match a crop of it. **Save Raw LOSAT TSV** writes this
frame, so its file can be uploaded again.

Circular similarity ring tables use the same search frame: the drawn record
after its crop, on its source strand, 1-based. This covers uploaded tables,
`--conservation_table`, `conservation.tsv`, and a Session's ring tables. A ring
row outside the drawn record is skipped with a warning. A ring LOSAT search
reports positions on the whole reference file, and gbdraw converts its rows to
this frame before the ring is drawn or saved. A row that crosses a crop edge
keeps its part inside the crop; only its subject positions change, so its
query columns, alignment length, and identity are those of the whole HSP. The
raw rows of the search (the raw LOSAT cache, **Save Raw LOSAT TSV**) stay in the
whole-file positions. Ring rows find their
record by ID: records that share an ID in several reference files share their
hits, so give them distinct IDs. A ring search that draws one ID with two
different crops or orientations stops with a comparison-input error.

Query and subject direction must match the displayed endpoint mapping. For a
Linear comparison, a row whose `qseqid` or `sseqid` names the other endpoint or
another displayed record stops the run; in the web app, Generate reports a
comparison-endpoint error and keeps the previous Result. IDs are compared with
the record ID and name. A version suffix difference, such as `NC_000913` and `NC_000913.3`, is
accepted. IDs that match no displayed record keep the positional assignment;
the command line logs a warning, and the web app shows **Comparison table rows
were placed by position.** beside the Result. A Session file stores that notice
as `runMetadata.comparisonWarnings` and restores it on Load. The SVG record-ID
metadata always names the endpoint records.

A depth file (a numeric series) is a tab-separated table in one of five
formats. Each depth track names its format (`--depth_track_format`, the Python
`format` field); the default, `auto`, reads a file whose name ends in `.bed` or
`.bed.gz` (in any case) as `bed`, and tells the other three apart by the number
of columns in the first row:

| Format | `auto` reads it at | Fields |
|---|---|---|
| `position_value` | 2 columns | a 1-based positive `position` and a value (`depth`) |
| `samtools` | 3 columns | `reference_name`, a 1-based positive `position`, and a value (`depth`); further value columns (more samples) are ignored |
| `bedgraph` | 4 or more columns | `reference_name`, a 0-based `start`, an `end` after it, and a value (`depth`); later columns are ignored |
| `bed` | a name ending in `.bed` or `.bed.gz` | `reference_name`, a 0-based `start`, an `end` after it, then an optional `name` and `score`; later columns are ignored |

A three-column BED file has the columns of a `samtools depth` file, so `auto`
reads one named otherwise (for example `sites.txt`) as samtools depth: give it
the format `bed`. The name rule is the same everywhere: on the command line, in
the Python `gbdraw.DepthTrackOptions` and `gbdraw.api.DepthTrackInput`, in the
web app, and when a saved Session or request is drawn again, which reads the
name each file had when it was saved, not the name of the copy it reads. In a series of several files the first name that
states a format decides. Giving `auto` is the same as giving no format; to read
a file whose name ends in `.bed` by its columns, give its format. In the web app the series'
**Format** stays at **Auto** when such a file is attached, and the figure is
the BED one.

A bedGraph row gives its value to the positions `start + 1` to `end`, as
`bedtools genomecov -bg` or `-bga` writes them. The rows of a reference come
in increasing order and do not overlap (`sort -k1,1 -k2,2n` sorts a file).
A BED row is a feature: it adds its score (column 5; 1 when the row has no
score column or its score is `.`) to every position from `start + 1` to `end`.
BED rows may overlap and come in any order, so the rows covering a position add
up: a BED file of one-base sites without a score column (`cut -f1-3` keeps the
first three), read with `--depth_track_agg sum`, draws how many fall in each
window. With a score column the scores are summed instead, such as the
qualities of a BED file made from a VCF.

Values are finite numbers and may be negative, for example a log2 ratio; only
a log-scaled track (`--depth_log_scale`) refuses a negative value. Files are
normally headerless. Lines that start with `#`, `track`, or `browser` before
the rows are skipped unless they read as a row, and one header line is accepted
when a number field of the first row is nonnumeric. A tab at the end of a line
starts an empty column. A position named by several rows of a `position_value`
or `samtools` file takes the mean of their values; a position no row names
reads as zero. A `position_value` file names no reference: every record that
reads it takes its values, as with a file of one reference that the record's
ID does not match.

A `samtools depth` file of several samples draws its first sample. Read with
`auto`, it does so only when it starts with the header line `samtools depth -H`
writes (`#CHROM`, `POS`, then the samples); without that line it has four or
more columns and reads as bedGraph, whose rows it does not hold. Name the format
`samtools` to read such a file, or keep the reference, position, and one
sample's column (`cut -f1-3`).

Each window of a track takes one value from the positions it reads
(`--depth_track_agg`, the Python `agg` field): `mean` (the default) is their
mean, `max` their largest value, and `sum` their sum. A position between the
first and last position a file names for the record that no row names reads
as zero, also for `max`. Each file is one measured series for the named
record; a missing series is not equivalent to zero depth. Positions are source
coordinates of the named record, as in the input file. A crop keeps only the
positions inside it, and a reverse complement flips them with the record, so
the same file draws the same coverage for any region or orientation. The
automatic value range runs from the smallest drawn value (0 when no value is
below 0) to the largest; `--depth_min`, `--depth_max`, and a track's own
`--depth_track_min` and `--depth_track_max` set it.

## Manifest tables

Manifest files are UTF-8 TSV with real tab characters. A UTF-8 BOM is accepted.
Unknown columns are rejected. Relative file paths resolve from the directory
containing the table.

| Table | Required columns | Optional columns |
|---|---|---|
| Records | One of `gbk`, both `gff` and `fasta`, or `fasta` alone | `record_label`, `record_subtitle`, `record_id`, `region`, `reverse_complement`, `topology`, `display_start`, `order`, `row`, `column`, `losat_gencode`, `record_group` |
| Linear comparisons | `query`, `subject`; `blast` for `source=table` rows | `source` |
| Circular conservation | `blast`; `comparison_sequence` with `--losat` (then `blast` is rejected) | `label`, `color`, `comparison_sequence`, `losat_gencode` |
| Circular tracks | `id`, `renderer` | `side`, `r`, `w`, `inner_gap_px`, `outer_gap_px`, `z`, `params` |
| Annotations | `set_id`, `id`, `mark` | Target and presentation fields listed below |

One records-table row represents one displayed record, except in Linear mode
rows that share a `record_group` value: they are the windows of one record,
drawn side by side in their common `row` and ordered by `column`. Such rows
name the same file, `record_id`, and `row`, each has a `region`, and they give
the record's `record_label`, `record_subtitle`, `topology`, and `losat_gencode`
at most once (rows that give different values are refused). A table uses either
GenBank rows, GFF3/FASTA rows, or FASTA rows; it cannot mix these forms. `record_id`
selects from a multi-record source. A row-scoped `region` contains coordinates
only and applies after selection. `reverse_complement` is a row-scoped boolean.
A region is always counted on the record as stored in the file:
`region=1000-9000:rc` and `region=1000-9000` with `reverse_complement=1` both
crop 1000..9000 and then reverse-complement the crop. `--region` and
`--reverse_complement` follow the same order. A `region` such as
`65000-4000:origin` is a window across the origin of a circular record, as on
the command line; without `:origin`, `65000-4000` is the reversed span.

`order`, `row`, and `column` are positive integers. Explicit `order` values
sort before blank values; equal values keep table order. When placement is
present, every row needs a `row`. `column` controls left-to-right order, and
duplicate row/column cells are rejected. Use table placement instead of
repeated surface-specific position options.

`losat_gencode` is a positive genetic code for `--losat tlosatx`; a blank cell
uses the runtime default (1). gbdraw does not infer it from `/transl_table`.
It cannot be combined with `--losat_gencode`, and another `--losat` program
rejects it.

Linear comparison `query` and `subject` values accept a displayed `#index` or
unique record ID. For a record drawn in several windows, a `losat` row may name
one window as the record and its span, as the records table's `region` column
writes it: `NC_009725.2:1911335-1989004`, `#2:9000-1000:origin`. A row that
names the record compares each of its windows. The endpoints must be different and in adjacent rows. A comparisons
table cannot be combined with the positional `--blast` form.

`source` is `table` (the default for a blank cell or a table without the
column) or `losat`. A `table` row reads its `blast` file. A `losat` row leaves
`blast` empty; `--losat losatn`, `--losat tlosatx`, or `--losat losatp`
searches that record or window pair (LOSATP compares the listed pairs, the
`pairwise` mode, unless `--losatp_mode` names another mode, which stops the
run). One table can mix both
sources; with `--losat losatp`, the run stops when a `table` row and a `losat` row (or a protein search) name
the same record pair. A `losat` row without `--losat`, or `--losat` without a `losat` row,
is an error. The `comparisons.tsv` that `--losat_output_dir` writes uses this
format.

Circular track-table row order is slot order. A row with `side=axis` must use
the `features` renderer and establishes the track-axis boundary. Structural
values belong in their columns; `params` contains renderer settings such as
`nt`, `set_id`, or `legend_label`.

## Annotation table fields

Each annotation row defines exactly one coordinate target or one feature
target. `mark` accepts `line`, `bracket`, `band`, or `highlight`.

- A coordinate target uses `record`, `start`, `end`, `coordinate_space`,
  `wraps_origin`, and `out_of_bounds`.
- A feature target uses `record`, `feature_selector`, `envelope`, and
  `circular_path`.
- Presentation fields are `label`, `lane`, `legend_label`, `stroke`,
  `stroke_width`, `stroke_dasharray`, `line_cap`, `fill`, `fill_opacity`,
  `hatch_angle`, `hatch_spacing`, `hatch_color`, `hatch_width`, `hatch_cross`,
  `label_color`, `label_font_size`, `label_orientation`, `label_position`, and
  `label_offset`.
- A label without `label_font_size` takes `--label_font_size` when it is set.
  Otherwise, in Linear it takes the automatic feature label size (one size for
  the whole diagram, set by the longest record in label scope as for feature
  labels). In Circular it uses 14 px when the record (or the longest record on
  a multi-record canvas) is shorter than 75 kb, and 8 px at 75 kb or longer,
  even when feature labels are drawn at 14 px. An explicit size (table column,
  set or slot style) wins.
- A `label` can set words in italics with `<i>...</i>`, as a Legend name can
  ([`--legend_rows`](../CLI_Reference/feature-rendering-and-tsv-manifests.md#--legend_rows)):
  `<i>stx2</i> phage`. The words are measured in italics when the label is
  placed, and a label cut to fit its circle keeps them. A label with other
  markup, or with `<`, `>`, or `&` elsewhere, is drawn as written.

Coordinate targets are 1-based and inclusive. `wraps_origin=true` is
Circular-only; split an origin-crossing Linear range into two rows. A feature
selector uses qualifier expressions, with multiple conditions separated by
semicolons. Explicit `lane` values are zero-based. The renderer selects rows by
`set_id`, so one table can hold independently placed annotation sets.

In the Web app, **Region Annotations → Download TSV** saves the current editor
draft as `annotations.tsv`, including edits made since the last Generate.
It works offline and is disabled until the draft contains an annotation row.
The file can be loaded with **Import TSV**, Python's `read_annotation_table()`,
or the CLI's `--annotation_table` option.

The download preserves effective row targets and styles, including explicit
no-fill, unique record IDs, and one-based `#N` record references. The table has
no selector for a source record, so an annotation made from **Selected
features** is written with the record position the current Result draws:
`record=#<position>` and `feature_selector=hash=<hash>`, the feature's hash in
its source record. That row names the same feature after a crop or reverse
complement, but only while the record order stays as drawn, and the download
says so.
If the current Result does not draw the feature, the annotation is not written
and the download says how many. A blank `fill`
cell in a styled row means no fill; omitting the column keeps the Web import
default. A blank cell in any other style column, `stroke` included, takes that
column's default: a blank `stroke` draws the default `#404040` outline or line,
not none. TSV does not keep empty sets, metadata, or the distinction between
an inherited set style and a row override. Tabs and line breaks within cells
are replaced with spaces.

The table is not CSV: a `"` is part of the cell value and never quotes a field,
so a `label` of `"quoted"` keeps its quotes and `"lead` is a valid label. The
Web download and import and `read_annotation_table()` read cells the same way.
A line whose first non-blank character is `#` is a comment and is skipped, also
before the header; a `#` after other text is part of the cell value.

## Styling tables

Most styling tables are headerless TSV. Label-override and visibility readers
also accept their documented header row.

| Table | Columns in order |
|---|---|
| Default colors | `feature_type`, `color` |
| Specific colors | `feature_type`, `qualifier_key`, `value`, `color`, optional `caption` |
| Qualifier priority | `feature_type`, `priorities` |
| Label whitelist or blacklist | `feature_type`, `qualifier`, `keyword` |
| Label overrides | `record_id`, `feature_type`, `qualifier`, `value`, `label_text` |
| Feature visibility | `record_id`, `feature_type`, `qualifier`, `value`, `action` |

In every table in the list above, a line whose first non-blank character is `#`
is a comment, and a line of only tabs and spaces is blank; both are skipped, and
error messages count every line of the file. A `#` after other text is
part of the cell value, so `foo#bar` and `Gene #1` are read as written.

These tables are not CSV: a `"` is part of the cell value and never quotes a
field, so `"quoted"` is read with its quotes and `"lead` is a valid value. A
cell cannot contain a tab or a line break. A row with more cells than the table's columns is an
error that names the file and line; a missing cell is reported as a missing
value. The [feature override
table](#feature-override-table) is different: it quotes a `label_text` that
contains `"`.

A Label whitelist `keyword` is a case-insensitive regular expression searched
in the values of the row's qualifier. An empty `keyword` cell, as in
`CDS<TAB>product<TAB>`, matches every value of that qualifier, so every CDS
with a `product` keeps its label. A row without the third cell, or with an
empty `feature_type` or `qualifier`, is reported as a missing value. In this
table, cells such as `NA` and `null` are values, not blanks.

A Specific-colors `qualifier_key` works in any letter case and with spaces
around it: `Hash`, `HASH`, and `hash` between spaces name a feature as `hash`
does, and `Product` reads the `/product` qualifier.

A Specific-colors `color` is `none` (no fill), `palette` (the feature's type
color: its palette color or Default colors entry when the figure is drawn), an
SVG color name, all in any letter case, `#RGB`, or `#RRGGBB`. A Default colors
`color` cannot be `palette`. Other values, including hex colors with
alpha and names that only a browser knows, such as `currentColor` and system
colors, are rejected with their line number. The Web app converts a color name to hex when
it reads the table. In this table, cells such as `None`, `NA`, and `null` are
values, not blanks.

A Default colors `color` of a feature type, a Specific-colors `color` without
captions, and a color in a configuration override also accept `transparent`,
`#RGBA`, `#RRGGBBAA`, and `rgb()`, `rgba()`, `hsl()`, and `hsla()`, which
browsers read; the comparison gradient colors of the Default colors table take
a color name, `#RGB`, or `#RRGGBB`, and the conservation colors a color name or
`#RRGGBB`.
Any other value, including `currentColor`, `inherit`, a paint reference such as
`url(#id)`, and names that only a browser knows, such as system colors, is
rejected on every surface: the Web app names the line of the Default colors
table, and the CLI and Python API name the feature type or the setting. A blank
Default colors cell keeps the built-in color; an empty configuration color is
rejected. A feature type listed on more than one Default colors row takes its
last row that has a color, with or without a comparison; every row is checked.
A Default colors `rgb()`, `rgba()`, `hsl()`, or `hsla()` value is
accepted when a browser or the PNG and PDF export draws it, and rejected when
neither does, for example `hsl(0, 0, 50)` without `%` signs. A value that only
the PNG and PDF export reads as written, such as `rgb(50%, 128, 128)`, is
written into the SVG as the same color in a form a browser draws too, here
`rgb(127.5, 128, 128)`; this also holds for a Specific-colors `color` without
captions, a depth track color, a configuration color, and the default colors of
the Python API. The
spaces around a Default colors value are dropped when it is read.
The Web app converts a Default colors color name to hex when it reads the
table. PNG, PDF, EPS, and PS export draw `hsl()` and `hsla()`, the space syntax
`rgb(1 2 3 / 50%)`, and the alpha of `#RGBA` and `#RRGGBBAA` as a browser
does.

The comparison colors that gbdraw blends into a gradient (`pairwise_match_min`,
`pairwise_match_max`, and the `collinear_block_*` colors) must be a color name,
`#RGB`, or `#RRGGBB` when a comparison is drawn, whether they come from a file
or from a table of the Python API; other forms stop the render with an error
that names the feature type and the color as gbdraw writes it, for example
`rgb(127.5, 128, 128)` for `rgb(50%, 128, 128)`. Every other Default colors
value draws the same with or without a comparison.

`priorities` is a comma-separated qualifier list. Pattern `value` and `keyword`
fields use case-insensitive Python regular expressions. Specific-color and
Label-override patterns accept Python-only syntax such as `(?i)NADH`,
`(?P<enzyme>NADH)` and `NADH\Z`; Unicode matching follows Python behavior.
The Web app prepares Color rules and Label TSV patterns with that same Python
code before committing live changes. Invalid syntax is rejected even when the
feature catalog is empty or contains no matches. A table-structure error or
runtime preparation failure is distinct from invalid regex syntax.

Feature Search and search inside downloaded Interactive SVG use
case-insensitive JavaScript regex instead. Python and JavaScript patterns are
not translated between these surfaces. Existing Color pattern fields can hold
an unapplied display draft; it is not part of the accepted TSV rule or saved
Session. See [Color and Label patterns](web-app.md#color-and-label-patterns) for
Retry, Revert and Save/Generate/Export behavior.

Selector qualifiers may also use the documented synthetic keys `location`,
`record_location`, and `hash` where that surface supports exact feature identity.
`hash` is the feature's hash in its source record (its biological feature ID
without the `~<n>` suffix), so it names the same feature on a cropped or
reverse-complemented record; `location` and `record_location` are the drawn
coordinates.
In a specific color table, a `hash` value is searched in the feature's hash and
must match the whole of its feature instance `<feature id>@<record key>`: the
feature's biological feature ID (with its `~<n>` suffix) in the record with
that record key. So `f1a2b3c4d@record-2`, bare or as the exact pattern
`^f1a2b3c4d@record-2$`, names one feature instance, and it does not name
`f1a2b3c4d@record-20`. The Web app writes the exact pattern for a "This feature
only" color, so the same feature in another record with the same ID, or in the
same file drawn twice, keeps its color. The CLI record key of the n-th record
input is `record-<n>` (`record-<n>:<k>` for the k-th record that one input
expands to). The Run Info Source recipe writes the Web record keys in that
form, leaves out a row whose record the render does not draw (it colors
nothing), and is unavailable for another `hash` pattern with `@`, which matches
by the Web record keys. A `hash` value without `@` still colors every feature
whose hash it matches.
Visibility `action` is `show`, `off`,
or `exclude_matching`.

Table precedence and the meaning of those actions are documented in [Feature
presentation](palettes-feature-rules-labels-shapes-and-tracks.md#feature-presentation).

## Display and feature placement tables

Records-table `topology` accepts `auto`, `circular`, or `linear`; blank is auto.
`display_start` is an optional 1-based source base in `1..L`.
Blank means no override/no additional shift. Explicit start and crop cannot be
combined. Direct `--record_topology` and `--display_start_coordinate` flags target one
resolved record; use a records table for distinct per-record settings.

`--feature_placement_table` accepts UTF-8 TSV (including BOM):

| Column | Meaning |
|---|---|
| `record` | Optional unique record ID or displayed `#index`; omission must resolve to one record |
| `feature_selector` | Required exact selector, such as `protein_id=NP_054479.1`, `hash=<biologicalFeatureId>`, or a qualifier value |
| `placement` | Required `auto`, `main`, `outward`, `inward`, `above`, or `below` |
| `level` | Omit for Auto/Main; directional targets accept blank (lane 1) or `1` |

Selectors must match exactly one original-source feature. A gene qualifier may
match both a gene annotation and its CDS; a unique protein ID avoids that
ambiguity. Identical features in one record share a hash, so their biological
feature IDs add the original-source order (`<hash>~<n>`); `hash=<hash>~<n>`
names one of them, and `hash=<hash>` matches all of them. Run Info writes
placement rows in the `hash=<biologicalFeatureId>` form. Selectors that match
no feature, duplicate resolved targets, extra columns, wrong-mode sides and
unsupported resolved layouts are errors. An exact placement in a typed request
or Session whose identity the source does not have is not an error: the render
reports it as an `unresolved` feature identity notice. GFF duplicate
identities use complete original-source order, including features hidden by
loading or visibility rules. Changing visibility does not renumber them.

Auto removes an override. Source-known cropped-out, hidden or underlay features
keep their dormant override and reserve no foreground lane; restoring visibility or
the crop reactivates it. Persist exact record/biological-feature identities,
never an SVG fragment ID or a transient lane number.

## Feature override table

`--feature_override_table` sets the Feature visibility, Label visibility, and
label text of individual features. It accepts UTF-8 TSV (including BOM);
`feature_selector` is required and the other columns may be omitted:

| Column | Meaning |
|---|---|
| `record` | Optional unique record ID or displayed `#index`; omission must resolve to one record |
| `feature_selector` | Required exact selector, as in the feature placement table |
| `feature_visibility` | `on`, `off`, `exclude_matching`, or blank |
| `label_visibility` | `on`, `off`, or blank |
| `label_text` | One line of label text, or blank |

A blank cell sets nothing for that part, and each row must set at least one
part. Visibility values ignore case. `label_text` is kept exactly, including
leading and trailing spaces; a cell that contains `"` is quoted, with `""` for
each `"`. The values mean what the `feature_overrides` rows of a typed request
mean (see [Feature identity overrides](typed-requests.md#feature-identity-overrides)):
a row decides before the feature visibility and label tables, and text alone
never shows a label.

Each selector must match exactly one original-source feature, so a row keeps
naming its feature after crop and reverse complement. A selector that matches
no feature or several features, two rows for one feature, an unknown or
duplicate column, and an unsupported value are errors that name the table row.
Run Info writes one row per edited feature in the `#<index>` and
`hash=<biologicalFeatureId>` form. An edit or placement whose feature the
source does not have cannot be written as a table row, so a Result with one has
no Source recipe; **Exact replay** still reproduces it.

The web app's **Export Feature Edits TSV** writes the same rows, and **Load
Feature Edits TSV** reads a table with this reader against the records of the
current diagram. There, a row whose record or feature those records do not
have is counted and skipped instead of failing; every other error above still
rejects the table.
