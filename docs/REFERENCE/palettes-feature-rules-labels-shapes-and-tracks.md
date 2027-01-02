[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](README.md) | [Palette Explorer](https://gbdraw.app/gallery/palettes/) | [FAQ](../FAQ.md)

# Palettes, feature rules, labels, shapes, tracks, and layout

Customize a gbdraw genome diagram without editing your input files. Color
specific genes, choose which labels appear, arrange tracks, and fix labels that
overlap or do not fit.

## Diagram layout

The record axis is the coordinate reference. Moving a record, track, title, or
legend changes presentation, not genomic coordinates.

| Layout | Record behavior |
|---|---|
| Circular single record | One complete circular replicon and its radial tracks |
| Circular multi-record | Complete circular records placed in rows on one canvas; size can be automatic, length-scaled, or equal |
| Linear single row | Ordered records or selected regions on one shared bp-per-pixel scale |
| Linear multiple rows | Explicit row placement, with input order preserved within each row |

Circular layout accepts row positions such as `#1@1`; record IDs can replace
indices when order may change. Linear layout uses the same selector-and-row
form. Regions are 1-based and inclusive. Reverse-complement display changes
the shown orientation and endpoint mapping but leaves the source record
unchanged.

Simple controls assemble a track stack from enabled features, coordinate
ticks, GC content, skew, and depth. An explicit slot list overrides these simple controls.
Turning a custom stack off preserves it for later use; resetting settings
rebuilds the simple stack.

Circular slots can sit outside, on, or inside the feature axis. Linear slots
are ordered around an axis boundary, with above, below, and overlay placement
where the renderer supports it. Slot order controls placement. It does not
change which depth series, annotation set, or comparison results a renderer
uses.

Coordinate rulers belong to the genome axis. Numeric tracks draw their own axes
and ticks. Hiding the coordinate scale therefore leaves the record axis and
quantitative axes available. Plot titles, record definitions, and legends are
placed against visible diagram bounds after record-local layout; moving a
docked decoration does not alter features, tracks, or comparisons.

Outer composition uses the visible bounds of the primary diagram after
record-local layout. Docked placement leaves 24 px between primary content and
a legend, 20 px between primary content and a title, 20 px between a legend and
title on the same side, and 16 px around the final figure. These distances are
renderer defaults, not user settings. Titles center on the primary diagram.
Corner legends remain overlays and use 8 px of obstacle clearance. Current Web
SVGs store composition metadata as schema 1; the editor reapplies automatic
placement before a saved drag offset. The editor converts supported older SVGs when it opens them.

The exact surface controls are listed in the [Web app](web-app.md),
[command-line](command-line.md), and [Python API](python-api.md) pages.

## Tracks, axes, and annotations

| Renderer | Content | Main constraint |
|---|---|---|
| `features` | Genomic feature glyphs and labels | Provides the feature axis or overlay anchor. |
| `ticks` | Genome-coordinate ticks and labels | Follows mode and coordinate-scale settings. |
| `dinucleotide_content` | GC percentage, deviation from the mean, or the configured base-pair content | Can draw its own percentage axis and ticks. |
| `dinucleotide_skew` | Signed skew for the configured base pair | Requires record sequence. |
| `depth` | One logical numeric depth series | Requires a mapped source for each record that has data. |
| `feature_density` | One feature density track: features per window, or the share of each window they cover | Requires `track=<id>` naming a track defined with `--feature_density_track` or `--feature_density_table`. |
| `annotations` | One named annotation set | Requires `set_id`; an overlay also requires a drawable anchor. |

Circular slots use side, radius or width, gaps, z-order, and renderer
parameters. In the Web app, Width and Radius use numeric fields with px/×R
selectors; R is the base circle radius. A unit change preserves the number,
and blank means Auto. In a stack with only the preset's rows (in any order;
depth series and comparison rings count as the preset's), an inside
`gc_content`, `gc_skew`, or `depth` row with a blank Radius is placed as in the
default stack of the selected preset:
at the preset's radius for that row when it fits, otherwise packed below the
row above it, so a custom stack that repeats the default stack draws the same
figure. A stack that adds an inside row the preset does not have, such as an AT
skew row or an inside annotation slot, packs its inside rows from the feature
track toward the center. The Auto widths of such a stack follow the
full definition the record draws alone, so a record draws these rows in the
same place on a Multi-Record Canvas, where it shows only the record summary, or
with a plot title. A slot with a radius is drawn at that radius, and the
other rows on its side keep the stack order around it: rows before it are
placed farther from the center, rows after it closer. When the inside rows do
not fit, numeric rows with an Auto width are compressed together as in an Auto
stack, a row with a radius included (centred on it); an explicit width is kept. Two adjacent
rows on one side keep the larger of their facing gaps, the inner row's outer
gap (`outer_gap_px`) or the outer row's inner gap (`inner_gap_px`); a gap that
is not set may shrink with compressed rows, to no less than 1 px. See [Circular track Width and Radius](web-app.md#circular-track-width-and-radius)
for input, History, Session and Generate behavior. Linear slots use order,
side or overlay placement, reserved height,
spacing, and an axis boundary. A feature slot's reserved band and the feature
glyph height are different settings. Invalid anchor chains, missing logical
depth indices, and contradictory overlay order are rejected.

The GC content, GC skew and depth rows of the default track stack start right
under the tick labels. When the center definition of a Circular record reaches
the inside tracks, gbdraw first moves them outward, as far as the room under the
feature track allows, keeping their widths. If that does not clear the
definition, it narrows the inside tracks that have an Auto width, each to no
less than `canvas.circular.track_narrowing_min_px` (`--track_narrowing_min_px`,
default 30 px), but only when that clears the definition; otherwise the tracks
keep their widths. A width you set (`--gc_content_width`, `--gc_skew_width`,
`--depth_width`, `--conservation_ring_width`, `w=` on a track slot, or a
**Width** in the Web app) and a track already narrower than that floor are
never narrowed for the definition, though a track with a set width may move
outward. A track placed at an explicit radius keeps that radius; its width
narrows with the others when it is Auto. `--no_track_narrowing`
(`canvas.circular.track_narrowing = false`) turns the narrowing off; the tracks
still move outward. The definition's lines are never
wrapped: each line (an Auto organism name is drawn as a taxon line and a
strain line) stays one line at any `definition_font_size`, also for a typed
**Species** (`--species`). A line that still reaches the tracks is
drawn over them, and the figure warns when its text overlaps what a track
paints (see [Labels that do not fit](#labels-that-do-not-fit)). When the
definition font is not set (Auto, the default), a definition whose lines at
18 px would overlap what a track paints is drawn smaller instead: the tracks,
labels, and ticks stay as they are at 18 px, and the definition is drawn at the
largest size, in 0.5 px steps from 17.5 px down to 6 px, at which no line of
any record of the figure overlaps a track. Every record of the figure gets that
one size, and the definition line interval follows it unless you set one. The
request and the Session keep Auto, so a different figure size chooses again;
the Web app's **Default font size** field under **Record Labels** shows the
drawn size, for example `9.5 px (auto)`. Only when even 6 px overlaps is the
definition drawn at 18 px over the tracks with the warning. A size you set
(`--definition_font_size`, 18 included) is drawn as set. To keep a long
name clear of the tracks, type a shorter one in **Species**, for example the
abbreviation `MjeNMV` for "Marsupenaeus japonicus endogenous nimavirus". An
explicit **Center Reserved Radius** (`--center_reserved_radius`) reserves that
radius: the inside tracks are placed outside it and narrowed when needed, a
set width included, below `--track_narrowing_min_px` and also with
`--no_track_narrowing`. If they still do not fit, the error names the slot that
could not be placed and that radius; set a smaller radius or place tracks
outside. When GC content or GC
skew tracks lie inside the slot that could not be placed, the error also names
the room kept for the tracks inside it and offers turning the GC tracks off or
narrowing them (`--no-gc`, `--no-skew`, `--gc_content_width`,
`--gc_skew_width`; in the web app, **Hide GC Content**, **Hide GC Skew**,
**GC Content Width**, **GC Skew Width**, or the row widths when Custom Track
Slots is on). When a GC row is the slot that could not be placed, the error offers turning
that row off or narrowing it. When the scale ticks are the slot that could not
be placed, the error also offers hiding the scale (`--hide_scale`; with an
explicit track list, `--hide_scale` does not remove an enabled ticks slot, so
remove the ticks slot; in the web app, clear **Show Coordinate Scale**, or
remove the Ticks row when Custom Track Slots is on).

GC-content mode can show deviation from the mean or an absolute percentage.
Window and step control smoothing and sampling: larger values produce a
smoother, less local trace. The [GC content and skew
formulas](#gc-content-and-skew-formulas) give the counts and how each track
draws them. GC-content and depth axes and ticks are independent of the
genome-coordinate scale.

Each repeated depth input is one logical series. It can use one source for all
records or one source, `DataFrame`, or `None` per displayed record. A missing
entry is not converted to zero and does not borrow another record's data. In a
Linear layout it reserves no painted track space for that record, while the
series identity remains stable where data exists. On a Circular multi-record
canvas the record keeps an empty depth slot; without any depth input no depth
slot is reserved. A logarithmic depth axis requires a positive minimum.

A feature density track counts, in each window along a record, the features
that a query selects (a type, optionally a qualifier and a pattern searched for in its
value, and a length range), or gives the percentage of the window they
cover. A feature split into parts counts once. Windows go round the origin of a
circular record and stop at the ends of a linear one. A track that sets no
window and step of its own takes the figure's window and step when they are
set, else the automatic window and step of the longest record in the figure
(on one circle, of all the bases the circle draws), so that the records of one
figure share one window. A `heatmap` track
is one band of colored cells with a gradient row in the Legend; a `histogram`
track draws like a depth series. With no track list, each track gets a row after
the features; a track list draws only the tracks its `feature_density` slots
name. A track with `empty=omit` (Web: **Leave out when no feature matches**)
is left out of a figure in which no feature of the drawn records matches it,
with its slot and its Legend row; when one record of the figure matches, the
track is drawn on every record of the figure. See [`--feature_density_table`](../CLI_Reference/feature-rendering-and-tsv-manifests.md#--feature_density_table)
for the track words and columns.

An annotation renderer draws one named `set_id`, not every row in an annotation
table. Coordinate targets and feature targets are mutually exclusive.
Coordinate positions are 1-based and inclusive; only Circular annotations can
cross the origin. Explicit lanes are zero-based. Separate slots allow sets to
use different placement or dimensions, and overlay annotations require a
compatible enabled anchor. See [Input formats and TSV
schemas](input-formats-and-tsv-schemas.md#annotation-table-fields) for the
table fields and mark types.

The default `overflow=error` rejects a track that needs more than its reserved
extent. For line, bracket, and band slots, it also rejects explicit-lane
collisions. A highlight-only slot ignores explicit lanes, flattens its marks
into lane 0, and keeps overlaps during lane assignment. `overflow=compress`
permits explicit-lane collisions and, only for an overfull multi-lane track,
reduces the gaps between lanes; it still fails when the fixed lane bands,
padding, and label room cannot fit. A track needs room before a lane where a
label would cross a mark in that lane, the next one on the label's side or one
further on. An `inside` Circular slot without a width, or clipped with a width
that reaches past the centre, adds no room past the centre of the circle; it
leaves out the labels that needed it and warns. `overflow=clip` permits explicit-lane collisions and clips
an overfull track; a lane clipped past the centre of the circle stops there. A
clipped slot whose `h` (Linear) or `w` (Circular) you set adds no room that
would carry its lanes past that size: it draws every mark, leaves out the
labels that needed that room, the labels whose letters that size would
cut, and the labels whose own mark lies wholly past it, and warns. The lanes alone can still pass it and be clipped. Increase the slot extent or reduce padding and label offset
when the content must remain fully visible.

### GC content and skew formulas

The `dinucleotide_content` and `dinucleotide_skew` tracks count each sample's
window as follows. The configured base pair is `GC` unless you choose another
(for example `AT`); the formulas below name its two letters first and second.

- **Window and step.** Samples lie every step bases from the start of the
  drawn record. If you set no window or step, gbdraw takes them from the size
  class of one length (`[objects.sliding_window]` in the configuration): a
  Circular record's own length; in a Linear figure, the longest record's, so
  that the records of one figure share one window; on one circle, all the
  bases the circle draws. The Auto window is at most a tenth of that length,
  and the Auto step at most a tenth of the Auto window, each at least 1 bp. A
  window or step you set replaces only that value: a window you set keeps the
  Auto step.
- **Where a window lies.** A window is centred on its sample. On a circular
  record it wraps round the origin. On a linear record it is clipped at the
  ends, so every window within half a window of an end reads fewer bases. A
  region reads the bases beyond its ends from the record it was cut from; only
  that record's own ends wrap or clip.
- **Known bases.** Only A, C, G, and T are counted, in upper or lower case;
  U counts as T. N, the other IUPAC codes, and gaps are unknown and count in
  nothing below.
- **Content** is the number of first and second bases in the window divided
  by the number of known bases in it. A pair of one letter (`GG`, or `TU`,
  where U counts as T) counts that letter once.
- **Skew** is (first - second) / (first + second). A window that has known
  bases but neither of the pair has skew 0, and so does every window with
  known bases of a pair of one letter.
- **No value.** A window with no known base has no content and no skew. A
  record of only unknown bases draws no GC track.
- **Drawing.** The skew track draws each window's distance from the mean skew
  of the windows with a value, in one colour above the mean and another below
  it; the window farthest from the mean reaches the edge of the track. The
  content track has one colour: it draws each window's distance from the
  mean content of the windows with a value, the farthest window at the edge
  of the track, or, in percent mode, the content in percent on its axis. A window with no value
  lies on the mean, or in percent mode on the axis minimum, so the trace
  breaks there. On one circle, the skew track and the content track drawn
  as distance from the mean take the mean and the farthest window over the
  windows of all the records the circle draws, so every record is drawn
  about one baseline and on one scale. A baseline you set
  (`--gc_skew_baseline`, `--gc_content_baseline`) is common to the circle
  too: a track drawn as distance from it puts the window farthest from it
  over all the records at its edge. In percent mode, the baseline `mean` is
  the mean content of the windows of all the records, so every record's
  area closes on one line.
  Records shorter than `--one_circle_min_length` are not drawn and not
  counted.
- **A track that draws nothing.** A track draws nothing in a figure when, in
  every record the figure draws, all its windows lie on the baseline and its
  line has no visible stroke, or, in percent mode, when no window has a value.
  Windows lie on the baseline when there is one window or the windows have one
  value, drawn about their mean (on one circle, the circle's mean) or about a
  baseline you set to that value; a baseline you set to another value draws
  the whole band. Its rows (GC content, GC skew (+), GC skew (-), or the
  pair's names) are left out of the Legend, and when the figure draws a Legend
  the command line and Python write one INFO line for each such track. Its
  ring keeps its place. When one record of the figure draws the track, its
  rows stay.
- **Other pairs.** `AT`, `CG`, and the other pairs follow the same formulas
  with their own letters. Reversing a pair reverses the sign of its skew and
  leaves its content unchanged.
- **GC percent in a Circular definition line.** It counts bases, not windows:
  100 x (G + C) / (known bases), rounded to two decimals, and 0 when there is
  no known base. It covers the drawn record, or a drawn region only; on one
  circle, the records the circle draws taken together (records shorter than
  `--one_circle_min_length`, in the web app **Minimum record length drawn
  (bp)**, are not drawn and not counted). It always counts G and C, whatever
  pair the tracks use.

## Feature presentation

Presentation rules do not edit the input annotation. Their order is:

1. The selected feature types establish the baseline set.
2. A matching specific-color rule or visibility `show` rule can reveal another
   feature; visibility `off` removes it.
3. A matching specific-color rule overrides the selected palette or default
   feature-type color.
4. Qualifier priority chooses candidate label text. Whitelist or blacklist
   filtering runs next, then ordinary label overrides replace selected text.
5. Shape, stroke, overlap, title, definition, and legend settings affect only
   the drawing.

When several specific-color rules match one feature, the first match wins.
Rules are tried by qualifier key, in the order the keys appear on the feature,
and then by row order within one key; the row order of rules with different
qualifier keys has no effect. The Web app's **Move rule up** and **Move rule
down** therefore change the result only between rules with the same qualifier
key, and the CLI orders the rules the same way.

A partial default-color table changes only the listed feature types. Omitted
feature types keep their values from the selected palette.

### Built-in color tables

gbdraw ships four specific-color tables in `gbdraw/data/color_tables/`. Name one
with `-t builtin:<name>` (CLI), `FeatureOptions(color_table="builtin:<name>")`
(Python), or the **Preset scheme** list in the Web app's **Colors** section,
which replaces the specific rules with the table's rows.

| Name | Colors | Reads |
|---|---|---|
| `cog` | The 26 NCBI COG categories, in hue families by COG group | Bakta's category letters: `db_xref` (`COG:L`), GFF3 `Dbxref`, or `note` with `--compliant`; the first of two letters |
| `phrog` | The PHROG categories and Pharokka's virulence factor and AMR hits | Pharokka's `function`, `phrog`, `vfdb_short_name`, and `AMR_Gene_Family` |
| `plastid` | Plastid gene classes after OGDRAW | CDS `gene` names (`psaA`, `rps12`, `ycf2`), unnamed `hypothetical protein` CDS, tRNA, rRNA, and `rep_origin` |
| `mitochondrion` | Animal and plant mitochondrial gene classes after OGDRAW | CDS `gene` names (`ND4L`, `nad4L`, `mt-Nd5`, `COX1`, `CYTB`, `atp9`, `ccmFn`, `matR`), tRNA, and rRNA |

A Session saves the rows a built-in table added, not its name, so a saved
figure keeps its colors when a later gbdraw changes a table. The Web app's
COG preset also sets the CDS default color to `#cccccc` and the Legend box and
font size to 12.

The generated feature legend reflects which specific color rules actually match
features in the diagram. Default-colored CDS are captioned `CDS` when no specific
CDS rule is used. When a specific CDS rule is used and default-colored CDS remain,
the legend contains the specific caption and `other proteins` for the remainder.
An unused rule does not change `CDS`; removing the used rule and regenerating
restores it. Other feature types use `other <feature type>s` for the same remainder
(for example, `other genes`). A rule counts as used for a feature type only when
features of that type take it, so a type that a rule colors none of keeps its own
caption, also when the table writes the same caption and color for several types.
A rule written for every feature type (`*`) reads as the same rule written for
each type: its caption is a legend row, each type it colors in part keeps its
remainder row, and each type it colors none of keeps its caption. The same rule
applies to Web regeneration after
a **This feature only** color edit creates a specific rule: the default caption
changes because its category now contains only the remaining members.
A rule whose color is `palette` (any letter case) draws the features it
matches in their type's color: the palette's color for the type, or your
Default colors entry for it, as the figure is drawn, so a later palette or
Default colors change reaches those features too. Without a caption, its
features count as features of no rule: while no other rule with a caption
colors a drawn feature of the type, they are in the plain caption's row
(`rRNA`), and once one does, in the remainder row (`other rRNAs`). With a
caption, the rule's row is drawn in the type's color; a `*` rule with a
caption draws a row in the color of each type it colors. In the Web app,
changing the legend color or name of one type's row of such a rule writes a
rule for that type alone, just before the `*` rule; the `*` rule and the rows
of the other types stay as they are. When the edit joins the row to another
legend row (a **Merge**, or that row's name and color), the new rule goes just
before that row's first rule instead, so the joined row keeps its place in the
legend.

**Reset fill color** in the Web app gives a feature its palette color back.
When another rule still colors that feature, the reset writes a rule for it
alone with the color `palette` and no caption. **This only + add legend
entry** writes the same rule with the feature's legend row name as its
caption. In the rule table, such a rule shows its type's color and the tag
**Palette color**; picking a color there gives the rule that color instead.
A Session saved by gbdraw 0.14.5 or earlier holds such a reset as a rule named
like the remainder row (`other proteins` for CDS, `other <feature type>s` for
other types) in the type's color, as the Session's palette had it then;
loading the Session in the Web app, or drawing it with
`gbdraw render --session`, reads it as a `palette` rule without a caption. A
color table file given with `-t` is read as written.

Legend rows that have one name follow one rule in the CLI, the Python API, and
the Web app:

- Rows with the same name and the same swatch (fill and line) are one legend
  row.
- When two or more rows with the same name and different swatches are drawn,
  every one of them is numbered in legend order, for example `Packaging (1)`
  and `Packaging (2)`. A name drawn once has no number.

The rule covers every row: specific rules that give one caption several
colors, a used specific rule whose caption equals a generated row (a feature
type such as `tRNA`, an `other <feature type>s` row, or a track row), and
track and region-annotation rows with one `legend_label`. Two depth tracks
labelled `Coverage` draw one row when their colors are equal, and
`Coverage (1)` and `Coverage (2)` when they differ. Release 0.13.0 drew
`Coverage` and `Coverage (2)` in both cases. Two GC content tracks always have
the palette's GC content color, so they draw one `GC content` row.

The numbers belong to the drawn legend only. They follow the legend order, so
they change when a row is added, removed, or moved, and a name left with one
row loses its number. gbdraw does not rewrite a rule's caption: the color
table, the Web app's rule list and popup, the downloaded color-table TSV, and
a saved Session keep it as written, and no legend name carries a color ID.
One compatibility reading applies when a color table file or a saved Session
is read: a caption that ends in its own rule's color ID, such as
`Packaging [#ffe700]` on a rule colored `#ffe700`, loses that ID, also when
you typed that name yourself. The ID is the form older builds saved: a space,
then the rule's color as lower-case `#rrggbb` (or `none`) in square brackets.
Another spelling of the color (`[#FFE700]`, a color name), the ID of another
color, and a caption that is only the ID stay as written. A caption typed in
the Web app is drawn as typed until its Session is saved and loaded, and a
color table passed to the Python API as a `DataFrame` is used as written.

Whitelist and blacklist label filters are mutually exclusive. An ordinary
label override cannot restore a label removed by the active filter. Exact-match
regular expressions should be anchored when a broader qualifier match would be
unsafe.

A per-feature override is a label-override row whose qualifier is `hash`. It
decides one feature's label before the label filters and the label display
scope (`--show_labels` or `--labels`, `labels.linear.scope`,
`labels.circular.scope`). Non-empty text shows the label, also on a record or
with a scope that otherwise draws no labels. Empty text hides it. No label
is drawn in three cases: the feature is hidden, the feature is drawn as
`underlay`, or, with `labels.rendering = "embedded_only"`, the label does not
fit inside its feature. Such a row shows a label only once one of these
changes. The Web
feature popup's **Label visibility** and label text are feature overrides, not
label-override rows; see [Feature override
table](input-formats-and-tsv-schemas.md#feature-override-table). **Export Feature
Edits TSV** writes them as `--feature_override_table` rows.

Feature visibility actions are `show`, `off`, and `exclude_matching`.
`exclude_matching` keeps the feature visible but removes it from protein-search
input; `off` removes the glyph, its label, and the search input. The first matching
visibility rule wins.

A [feature override table](input-formats-and-tsv-schemas.md#feature-override-table)
row (`--feature_override_table`, or typed `feature_overrides`) names one feature
by its source identity and decides its Feature visibility, Label visibility,
and label text before the visibility and label tables.

Supported feature renderings include directional `arrow`, nondirectional
`rectangle`, and full-band `underlay`. Underlays render behind foreground
glyphs on the band of the one enabled `features` slot. A track stack without
an enabled `features` slot draws no underlay, as it draws no other feature; a
stack with two or more is refused when a record has a feature drawn as an
underlay. Block strokes, connector strokes, fill, width, visibility, and
overlap resolution are separate controls.
A partial end is drawn open: no arrowhead and no block stroke on that edge, so
the feature reads as continuing past it. This covers ends written as partial in
the source location (`<1..1635`, `48045..>48169`, `complement(<1..242)`), ends
cut by a region crop, and a record's display-start seam. Only the outer ends of
a multi-part location can be partial.
Overlap resolution may add drawing lanes but does not crop a feature or change
comparison results. Separate-strand placement and overlap resolution can be enabled together in
both modes. Undefined-strand features share the nominal negative pool with
negative-strand features during automatic allocation.

Trans-introns are not currently visualized.

Web preview edits become exact qualifier rules when one safe rule represents
the chosen scope; otherwise they remain feature-specific rules. The full
editor behavior is in [Preview, search, and
editor](web-app.md#preview-search-and-editor).

The [Palette Explorer](https://gbdraw.app/gallery/palettes/) applies any
built-in palette to one fixed Circular diagram, so only the colors change. The
palette tokens and semantic colors come from
[`gbdraw/data/color_palettes.toml`](../../gbdraw/data/color_palettes.toml), and
the generated [color palette reference](../../examples/color_palette_examples.md)
lists every palette with representative Circular and Linear figures.

Palette names describe appearance, not a guaranteed accessibility grade. Check
contrast against the final background and at final print size. Do not rely on
color alone for a biological distinction; combine it with labels, order, track
position, feature shape, stroke, or another redundant cue.

The schemas for default-color, specific-color, qualifier-priority,
label-filter, label-override, and visibility tables are in [Input formats and
TSV schemas](input-formats-and-tsv-schemas.md#styling-tables).

### Automatic Circular label size

By default, Circular feature labels are 14 px under 75 kb: the sum of record
lengths decides on one circle (`--one_circle`), and the longest record on a
multi-record canvas (`--multi_record_canvas`). At 75 kb or longer, figures
without a set width or height get 14 px when labels have room, else 8 px; those
with one keep 8 px (6 pt on paper), as do `--label_rendering embedded_only` and
region labels without their own size.

Labels have room at 14 px when the drawn layout keeps feature order with no
overlaps, crossing leader lines, labels on centre text, or leaders through
another label's name (or their own label's name for horizontal labels):

- Horizontal (default): 14 px uses at most a quarter of the free height outside
  and inside each, and a quick first placement without overlap repair has no
  overlaps, crossing leaders, or labels on centre text. That check, never
  drawn, only decides whether normal placement runs. If it fails or normal
  placement moves a label out of its column to keep leaders clear of labels or
  each other (a neighbour's text under one text line away before stands one or
  more after, outside and inside separately), even a map clean or almost clean
  with `--label_font_size 14` gets 8 px. In normal placement with
  `--labels both`, no inside label's text box (no margin) may reach the inner
  edge of the features or the axis circle's stroke at any angle (even where no
  feature is drawn), or touch a scale number's letters.
- Radial (`--label_placement radial`): 14 px does not push the ring past the
  shortest leader lines.
- Neither a legend nor region labels cause conflicts, and no region label warns
  (such as one cut to fit its circle).

Feature labels share one size per figure (inside, outside, across records): if
one record lacks room, all get 8 px. No fixed count decides; maps with over 100
labels can get 14 px when room allows. At 14 px fewer names fit inside
features; names inside at 8 px can stand outside with leader lines.

Set `--label_font_size` to keep one size across figures (Python
`config_overrides`: `labels.font_size.short`, `labels.font_size.long`; Web:
**Label Font Size**).

## Labels that do not fit

After a figure is laid out, gbdraw checks every drawn label: Circular outer,
inner, and embedded labels in either placement, and Linear labels. Two
horizontal Circular labels overlap when their boxes come within 1 px
horizontally and 0.1 px vertically; radial, embedded, and Linear labels
overlap when their text areas intersect. Two leader lines cross when they
intersect; lines that only touch do not cross. A Circular label with a leader
covers the definition text in the centre when its box overlaps a line of that
text by more than 0.5 px in both directions. A Linear label covers the
definition text beside its record when its text area intersects that text's
box.

Before the check, gbdraw repairs small defects of horizontal Circular labels.
When a record has 1 to 100 overlapping label pairs, crossing leader pairs, and
labels over the definition text in total, counted over its outer, inner, and
embedded labels, gbdraw moves outer and inner labels by up to 24 px, bends
their leader lines by up to 12 px, and may move the point where a leader meets
its label; embedded labels do not move. One move can shift up to 24 following
labels of the same side, or a run of up to 12 neighbouring labels that reaches
4 labels beyond the defects. Labels keep their side and order. The repaired
layout is kept only if it leaves no defect; otherwise the record keeps its
layout and the rules below apply. Records without a defect, and records with
radial labels, are not changed.

After a successful repair, the labels around the repaired defects make room:
the labels of the defects and up to 12 neighbouring labels on each side of
them, on the same side of the circle, may move within the same limits toward
shorter, more radial leader lines, and labels next to a crowded run may move
away from it along the circle. Each leader in the window meets its label at the
point its direction of arrival selects. This step never adds a defect or a
leader line through another label's text; if it would, the repaired layout is
kept. It can enlarge the canvas by up to about 24 px and adds about 1 to 8 s to
the drawing of a repaired map. Records the repair does not change are not
affected.

If a record's horizontal Circular labels still overlap or have crossing leader
lines after the repair, gbdraw tries placing them again, packed along the
ellipse the labels are placed on and in genome order. It first keeps every
label on the half of the circle that holds its feature; if that does not fit,
it moves the run of labels at 12 or 6 o'clock to the other side. Of those
arrangements, built in order of how few labels they move, it tries the first
one with the fewest crossing leader lines. Two packed labels on one text line
stay at least one character apart (1 em of the largest label font on that
side), also after the later adjustments. The packed layout is drawn only if it
leaves no overlapping labels and no crossing leader lines; otherwise the record
keeps its first layout and the rules below apply. A record whose first layout
has no overlaps or crossings is never packed. With a set figure width or
height, gbdraw finds the size with the first layout and finds it again with
packing only if that figure does not fit, so such a figure can take about
twice as long to draw.

- If any labels overlap, or radial labels need more room than the circular
  tracks leave, nothing is drawn. The command line prints `ERROR:` with the
  message and exits with status 1. Python raises `LabelsDoNotFitError`, a
  `GbdrawError`.
- If leader lines cross, labels cover the definition text, region
  (annotation) labels of either mode overlap other labels or lines, Circular region labels
  are cut to fit their circle, lie on other tracks, or are left out for want of
  room before the centre or because no letter of them fits their circle, region labels of either mode are left out for want of
  room in a clipped slot, or the definition text
  in the centre of a Circular record overlaps a track, but no labels overlap,
  the figure is drawn as before. The command line prints the same
  message after `WARNING:` and exits with status 0. Python warns with
  `LabelLeadersCrossWarning`, a `UserWarning`.

The message counts the overlapping label pairs, crossing leader pairs,
labels over the definition text, region label overlaps, cut region labels,
region labels on other tracks, region labels left out for want of room before
the centre, region labels left out in clipped slots, and definition lines over a track
of each record
and side, and lists settings that make the labels fit. Each setting changes one thing and is checked by
drawing the whole figure again. The rows depend on which labels do not fit:

| Row | Change | Offered for |
|---|---|---|
| outward, both directions | `--outer_label_x_radius_offset` and `--outer_label_y_radius_offset` together, in steps of 0.025, up to 2 | outer labels |
| outward, vertical only | `--outer_label_y_radius_offset`, in steps of 0.025, up to 2 | outer labels |
| outward, horizontal only | `--outer_label_x_radius_offset`, in steps of 0.025, up to 2 | outer labels |
| smaller font | `--label_font_size`, in steps of 0.5 px, down to 6 px | all labels |
| tighter rows | `--circular_label_spacing`: 2.5, 2, 1.5, 1, 0.5, 0.25, or 0.1 px, below the current value | outer labels |
| combination | the font reduced by half the smaller-font change (at least 0.5 px), with the smallest Y offset that then fits | outer labels |
| all labels outside | `--labels out` | records with inner labels, in either placement |
| radial labels | `--label_placement radial` | inner and embedded labels |
| separate overlapping features | `--resolve_overlaps` | labels drawn on features that are drawn on top of each other, Circular and Linear |
| smaller definition font | `--definition_font_size`, in steps of 0.5 px, down to 6 px | the Circular definition text over a track, when the figure is drawn |
| narrow the inside tracks | `--center_reserved_radius`: the radius the definition needs on one line, rounded up to 0.01 px | the Circular definition text over a track whose band it enters, when the figure is drawn and no center reserved radius is set |

Each row gives the mildest value that fits, or says that none fits within its
limit. When nothing was drawn and a row has no value that fits, it gives the
mildest value that leaves no overlapping labels, if there is one, and says how
many leader pairs still cross or labels still cover the definition text, and
which region label warnings the figure is drawn with. Such a row comes after
the others; running again with it draws the figure with the warning. The label
rows answer for the labels they move: they leave out the region label warnings
each record of the figure already has, up to as many of each kind, and a value
that adds a region label warning to a record does not fit. When the figure of
a row's first value keeps a region label warning, the row goes on to its next
values, up to its limit, and the first whose whole figure fits is the row;
otherwise the first value is offered the same way as a row that leaves crossings and names
the region label warnings the figure is drawn with. The CLI lists such a row
after the rows that fit; the Web app's **Choose a fix** keeps the report's
order and first selects a row that fits, when there is one. With several
records, one value must fit every record. The outer-label rows do not move
inner, embedded, or radial labels. The combination halves the drop to the
font size the smaller-font row offers when that row fits without a note,
else the drop to 6 px. For inner, embedded, or radial labels,
the switches are tried first; the smaller font is then the first font size,
going down from the current one, at which the labels fit; when that size
keeps a region label warning, the row goes on down to the first size whose
whole figure fits, as above. A smaller size than the one offered may not fit.

When the figure is drawn anyway, gbdraw searches for 5 seconds, every row's
first value before any row's next values, and names the rows it did not
reach. A row whose search the 5 seconds cut keeps its first value with its
note, though a later value might fit. The combination waits until the
smaller-font row has gone on past a first size that keeps a region label
warning, since its font follows from that row. When nothing is drawn, every outer-label row is
searched; for inner, embedded, or radial labels the switches and then the font
search share 30 seconds. The first setting is always tried; each later one
is tried only if drawing the figure once more, as long as the last try took,
ends within that time. Linear feature labels get only the separate
overlapping features row, because the Linear layout keeps its other labels
apart. Region labels that overlap other labels or lines, and Circular region
labels that are cut, lie on other tracks, or are left out for want of room
before the centre or in a clipped slot, get no row.

The definition text in the centre of a Circular record (not a plot title)
overlaps a track when the box of one of its lines, as drawn (bold first line
included), reaches more than 0.5 px into what a track paints at the angles
the box covers: the GC content, GC skew, and depth areas with their axes, the
feature blocks, the conservation hits (the whole ring when its background
shows), the annotation marks and labels, the tick marks and labels, and the
axis circle. Text that enters a track's ring but stays clear of its paint does
not count. Each such line counts once (`1 line overlaps a track`), and the Web app
shows "The definition text overlaps a track (N lines)." with **Choose a fix**.
The smaller definition font is the first size, going down from the current
one, at which no definition line overlaps a track, checked by drawing the whole
figure again. A definition whose font is not set is already drawn smaller when
a size down to 6 px clears the tracks (see [Tracks, axes, and
annotations](#tracks-axes-and-annotations)), so the definition rows appear for
a font you set, or when even 6 px overlaps. Narrow the inside tracks reserves the room the definition needs
on one line, so the inside tracks are narrowed outside it; it is checked by
drawing the whole figure again, and when the text still overlaps a track the
row says so (`1 definition line still overlaps a track`) and draws with the
warning. Each row is checked for what it fixes: the label rows for the
labels and the definition rows for the definition text, and neither may stop the
figure. A font you set stays as it is: the row only suggests a value, and a
definition line interval you set is kept while the row is checked; one set in
`config_overrides` or the Web app is kept even when it equals the one the font
gives. The warning also suggests a shorter **Species** or **Strain**
(`--species`, `--strain`), for example an abbreviation: type `MjeNMV` in
**Species** for "Marsupenaeus japonicus endogenous nimavirus".

A Circular region label with `label_orientation` `auto` or `arc` is drawn
along its circle and can take just under a whole turn, less 1 em at each
end. A longer label keeps its start followed by `…`, centred on the same
place, and
each such label counts as one cut region label (`1 region label cut`). A label
so long for its circle that not even its first letter fits before `…` is not
drawn and takes no room between lanes; its mark is drawn, and it counts as a region label left out
(`1 region label left out: no letter fits its circle`). This
only warns: the Web app shows "Region labels are cut to fit their circle (N)."
or "Region labels are left out: no letter of them fits their circle (N)."
over the figure, with no **Choose a fix** button.

A Circular region label moves along its own region to keep clear of the
feature labels. Where its letters still meet a feature label's letters, the
feature labels make way for it, as in Linear: the feature labels it meets, and
the labels around them, move along their side of the circle in the same order,
each text by at most 24 px plus the region label's height. A move that would
add another overlap or a leader crossing is not made. Of the places along its
region where it meets the fewest labels, the region label tries, nearest the
middle of the region first, one place for each set of labels it meets, and
keeps the first where the feature labels make way and it meets nothing. The
figure can grow a little where the labels open up.

A Circular region label that still meets another label or a leader line where
it is drawn (for example a leader line that passes behind its letters, two
labels that explicit lanes with `overflow=compress` keep in one lane, or labels
crowded inside the axis) is drawn there. Each feature label or region label placed before it that its
letters meet counts as one region label overlap (`1 region label overlap`), as
in Linear; a feature label counts once whether the letters meet its own
letters, its leader line, or both. This only warns: the Web app shows "Region labels
overlap other labels or lines (N)." over the figure, with no **Choose a fix**
button. Other lanes, fewer or shorter labels, a smaller label font, or a slot
outside the axis make room. Region labels over the centre definition text count
as definition lines over a track (see above).

Circular keeps room for region labels beyond their annotation slot, or, for an
annotation slot with `side=overlay`, beyond the outermost slot it covers, and
places the other tracks outside that room. Of the slots it covers, an
`outside` slot lies outermost, then split feature lanes
(`lane_direction=split`), then `inside` slots in the order they are listed. An
overlay that spans nothing (no `to_slot`, `cover_anchor=false`) keeps the room
beyond its own mark when its anchor is an `inside` or `outside` slot or split
feature lanes. An overlay without labels (`show_labels=false`) keeps no room.
A track with a set radius (`r=`) keeps it, so where set radii leave no room
the labels are drawn on the track. Each
label whose letters reach more than 0.5 px into the band another track takes
(its drawing, with its tick or axis labels and its own labels' room) counts as
one region label on another track (`1 region label on another track`). This
only warns: the Web app shows "Region labels lie on other tracks: the set
track radii leave them no room (N)." over the figure, with no **Choose a fix**
button. Annotation overlays take no band. A span whose outer edge is another
overlay (other than split feature lanes), and an overlay that spans nothing on
a plot overlay (such as `ov:dinucleotide_skew@side=overlay,r=0.6,w=10px`),
keep no room, so their labels are not counted.

An `inside` annotation slot without a width (`w=`), or with `overflow=clip`
and a width that reaches past the centre, adds the room its labels
need between lanes gap by gap from its outer edge, and leaves out each
label's room that would carry its lanes past the centre of the circle: a gap
takes the largest of its labels' rooms that still fits, and a later room that
still fits is added. Each label that needed a room the slot did not add is
not drawn; its mark is drawn. It counts as one region label left out for want
of room before the centre (`1 region label left out for want of room before
the centre`). This only warns: the Web app shows "Region labels are left out:
there is no room for them before the centre (N)." over the figure, with no
**Choose a fix** button. When the slot's lanes
alone reach the centre, they share the space before it. Fewer labels or a slot
outside the axis (`side=outside`) make room.

A slot whose height `h` (Linear) or width `w` (Circular) you set, with
`overflow=clip`, adds the room the same way within that size: a gap takes the
largest of its labels' rooms that still fits, and a later room that still fits
is added. Every mark is drawn. Each label that needed a room the slot did not
add is not drawn, nor is a label whose letters the edge of that size would cut,
nor a label whose own mark lies wholly past that size, where the clip hides it;
each counts as one region label left out in clipped slots (`1 region label left
out in clipped slots`). This only warns: the Web app shows "Region labels are
left out: their clipped slots have no room for them, would cut their letters,
or hide their marks (N)." over the figure, with no **Choose a fix** button. A
larger `h` or `w`, fewer labels, or `overflow=error` or `compress` (which add
the room to what the slot needs) make room.

A Linear region label moves along its region to a place clear of the feature
labels, leader lines, record names and definition text, other records of its
row, and the region labels placed before it. When no place along its region
is clear, gbdraw tries, in this order:

1. the empty area inside the region's own filled box (a `highlight` or `band`
   with a solid fill), clear of feature glyphs, the axis, and other tracks by
   the label spacing;
2. at the label's place along its region, each feature label whose letters
   it meets moves to another row on its side: the nearest row first, then
   one new row beyond the others, for which the figure is drawn again;
3. a label that then meets only the leader lines of its record's feature
   labels is drawn in front of them on a white rounded box at 70% opacity,
   and a leader line behind the box does not count.

Steps 2 and 3 may combine. gbdraw uses a step only when it clears every
conflict of the label and makes no new overlap, checked by drawing the
figure; otherwise the label stays on one line along its region. The font
size and the number of lines never change. A figure in which every region
label has a clear place along its region is drawn as before. When a conflict
remains, each thing the label still overlaps counts as one region label
overlap (a feature label and its leader line count once). This only warns:
the Web app shows "Region labels overlap other labels or lines (N)." over
the figure, with no **Choose a fix** button. SVG, PNG, and PDF keep the box's
opacity and drawing order; EPS and PS keep them by rasterizing the area of
the box.

In the Web app, the rows appear in the **Labels do not fit** dialog. Generate
searches no row of a figure drawn anyway; the dialog computes each row that
Generate did not reach, one after another, with 30 seconds for each. Each
time, a row tries at least its next setting, even after a setting that took
30 seconds or more; it starts a further setting only if drawing the figure
once more, as long as the last try took, ends within the 30 seconds. A
setting that has started runs to its end, so a row can take longer than 30
seconds. A row that finds no value in that time shows "No value found within
30 seconds." The next time the dialog opens, that row is searched again in
the same way, continuing from where it stopped, so it can still find a value.
While a row is being computed, Apply and Cancel first wait for it to finish,
and the dialog shows "Finishing the choice being computed…". Over a drawn figure, Cancel reads **Keep as drawn**. When the
Circular definition text overlaps a track, the dialog also has **Edit Species /
Strain…** (one per record, followed by the record ID when there are several):
it closes the dialog without applying a row and shows the field that sets
that record's name lines.

### Labels that need much more room than the map has

Before it places horizontal Circular outer and inner labels, gbdraw estimates
how much room each side of each record needs, as a multiple of the room on the
ellipse the labels are placed on. Radial and embedded labels are not counted.
The estimate assumes every label sits on the ellipse; a label box is counted
with the same 1 px and 0.1 px margins as the check above.

- **Over 1.5 times, and no single fix makes room:** when even 6 px labels, both
  outer offsets at 2 (outer labels), or all labels outside (inner labels) would
  still need more than the room there is, gbdraw does not place the labels and
  searches no fix. Nothing is drawn: the command line prints `ERROR:` with the
  record, the number of labels, the font size, and about how many times the
  room they need, then the ways to make room (label fewer features with
  `--label_blacklist` or `--label_whitelist`, shorten the label text with
  `--qualifier_priority`, use a smaller `--label_font_size` unless the labels
  are already 6 px or smaller, or draw a Linear map), and exits with status 1.
  The other records of a multi-record figure are still placed and checked, and
  every record that does not fit is named. Python raises `LabelsDoNotFitError`
  with no rows (`report.rows` is empty, `row_search` is `None`); each record that
  was not placed has `capacity`, a `LabelCapacityRecord` with the label count,
  font size, `ratio`, and `remedies`. In the Web app the **Labels do not fit**
  dialog lists the records and the ways to make room, with **Close** only.
- **0.8 times or more otherwise:** gbdraw warns before it places the labels,
  because they may not fit and placing them can take minutes, then places them
  and checks them as described above. The command line prints the sentence
  after `WARNING:`; Python warns with `LabelsMayNotFitWarning`, a `UserWarning`
  with `record_id`, `label_kind`, and `capacity`; the Web app shows it in the
  progress screen while Generate runs.

When the labels of a Circular map are placed and searched and every row is
`not_found`, gbdraw names the same ways to make room for their outer and inner
labels (again without a smaller font at 6 px): the command line prints
`To make room:` and the ways after `No single change of the label settings
fits this map.`, and the **Labels do not fit** dialog lists them under the rows
once every row is computed. The rows, the search time, and the drawing do not
change. In Python, `LabelFitReport.room_remedies` holds the ways for a stop,
and for a report in which no row has a value (a row still `not_computed` may
fit, so the command line and the dialog wait for every row to be `not_found`).

The settings a row verifies are placed without this estimate, so the rows are
the same as without it.

With 50 or more outer labels, gbdraw packs the labels in rows with
`--circular_label_spacing` between them. If those rows do not fit, the labels
are packed 0.1 px apart, as in 0.13, so a map that fit in 0.13 still draws.

In Python, `LabelsDoNotFitError.report` and `LabelLeadersCrossWarning.report`
hold a `LabelFitReport`: the records that do not fit, by label kind
(`circular_outer`, `circular_inner`, `circular_embedded`, `linear`, or
`linear_region` for Linear region labels), with
their label counts, font sizes, and counts, and `refused` for radial labels
without room; and the rows. A row's `values` maps config paths to the values
that fit, and its `status` is `found`, `found_with_notice` (the figure then
draws with the warning; `remaining` holds what is left), `not_found`, or
`not_computed`. A `not_found` row says why in `reason`, as data rather than
a sentence: a `LimitReason` (the setting's `kind` and the `limit` it
reached), a `CombinationLimitReason` (the combination's `font_size` and Y
offset `limit`), an `UnfitReason` (the label counts the setting leaves), or a
`PlainReason` (a `kind` only). `gbdraw.api` exports these types.
`RequestRenderResult.label_fit_report` returns the report of a figure drawn
anyway.

## Manual feature placement

A placement belongs to a whole biological feature within its existing feature
slot. Every exon, connector and fragment created by rotation uses one assignment.
Glyphs, labels, leaders, reserved space and canvas bounds follow that assignment.
Feature-associated comparison ribbons attach to the corresponding endpoint
feature's paint with 4 SVG units of clearance; a record's other lanes do not
replace the endpoint identity.

| Resolved feature layout | Available requests |
|---|---|
| Circular split, combined or separate strands | Auto, Main, Outward lane 1, Inward lane 1 |
| Linear overlay, combined strands | Auto, Main, Above lane 1, Below lane 1 |
| One-sided, either mode; Linear separate strands | Auto, Main |

Main means the nominal lane in the feature's strand pool. In Circular split
layout, Outward/Inward lane 1 sits one lane beyond the nominal outer/inner lane
when strands are separate, or one lane from the shared Main lane when combined.
Moving one feature leaves the other features' nominal lanes in place.
Custom slots determine
availability from their final geometry; a preset name cannot override that
geometry. An unsupported direction fails with a reason that names the feature
and the lanes that accept it; Auto and Main are available in every slot.

| Request | Resolver off | Resolver on |
|---|---|---|
| Auto (no override) | Nominal lane; overlaps allowed | Allocated deterministically after fixed features |
| Main or supported lane 1 | Fixed placement | Fixed placement reserved first |

Two fixed features conflict when their envelope intersection on the same physical
lane exceeds `feature_overlap_tolerance_bp`. The tolerance is a non-negative
integer number of bases, default 0; touching intervals do not conflict. Circular
wrap intersections are summed. An intron remains inside its multipart parent's
collision envelope. Conflicts identify the features and lane; they do not silently
move either fixed feature.

In the Web Feature Editor choose **Feature placement**, or use **Selected feature
placements** for a selection. Auto deletes the override; Undo/Redo restores the
requested state. Apply rotation, placement or tolerance changes with **Generate
Diagram**. They are drafts until generation succeeds; the previous Result remains
available. A source replacement breaks its link to the old source. Known invisible
features can be dormant; an unknown or stale feature cannot. Placements stay
with the mode in which they were made: a Generate in the other mode ignores
them, and they apply again after you switch back.

Lane 2 and higher, arbitrary pixel dragging, per-exon placement, annotation-lane
placement and a general label-collision redesign are outside this feature.
