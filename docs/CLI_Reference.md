[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | [Command semantics](./REFERENCE/command-line.md) | **Generated option inventory** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)

# Generated command-line option inventory

Look up every gbdraw command-line option and its default for circular and linear
genome diagrams and saved Sessions. Check exact flag names and accepted values
before writing a command.

The option lists for `circular`, `linear`, `render`, and `locate` mirror the
current help from `python -m gbdraw.cli`, while the surrounding notes and
table-file sections are written by hand. For curated command behavior, input
boundaries, and error semantics, use the
[command-line reference](./REFERENCE/command-line.md), which documents current
CLI semantics.

Every diagram run writes a base `.svg` and any additional requested formats.
Both commands validate that complete target set before rendering and refuse to
replace an existing file by default. Pass `--overwrite` to replace existing
regular files selected by the current command. Directories, special files,
dangling symlinks, and invalid parents are rejected even with that flag. Each
diagram writes its formats all or nothing: when a conversion fails, no existing
file changes and no new file is left. A requested PNG, PDF, EPS, or PS that
CairoSVG cannot make, because CairoSVG is not installed or the cairo library
cannot be loaded, stops the run before any file is written: the error names
those formats and says which of the two it is and what to install; no file is
written, and the command exits with status 1. A Circular batch writes record by
record, so the records before a failing one stay written. Overwrite permission
applies only to the current invocation and is not restored from a saved
session.

The current boolean spelling is symmetric in both modes:
`--gc` / `--no-gc` and `--skew` / `--no-skew`. Depth files use repeatable
`--depth_track`. Current multiword long options otherwise use the underscore
spelling shown below.

`--label_blacklist` has no default in either mode: unless you pass keywords,
the CLI hides no labels by keyword. The Web app also hides none until you
choose **Blacklist**, whose keyword box starts as
`hypothetical, uncharacterized, putative, unknown`. The Python API applies
those keywords by default, from the packaged `config.toml`. Pass
`--label_blacklist "hypothetical,uncharacterized,putative,unknown"` to apply
them in the CLI.

For retired options, the two remaining aliases, and how saved Sessions are
rewritten, see [Retired inputs](./REFERENCE/session-and-request-compatibility.md#retired-inputs).

## Main command

```text
gbdraw v. 0.14.5: A diagram generator for small genomes

Usage:
  gbdraw <subcommand> [options]

Subcommands:
  circular  Generate a circular genome diagram
  linear    Generate a linear genome diagram
  render    Render the drawings of a saved Session
  locate    Find where a reference span lies in other genomes and write the windows to draw
  setup-losat  Install the pinned native LOSAT release
  gui       Launch the local web UI in your browser

For each subcommand, you can get additional help by running:
  gbdraw <subcommand> --help

Examples:
  gbdraw circular --gbk input.gb
  gbdraw circular --gff input.gff --fasta input.fna
  gbdraw linear --gbk input.gb
  gbdraw linear --gff input.gff --fasta input.fna
  gbdraw linear --gbk input1.gb input2.gb input3.gb -b input1_input2.blast.outfmt7.txt input2_input3.blast.outfmt7.txt
  gbdraw linear --gff input1.gff input2.gff input3.gff --fasta input1.fna input2.fna input3.fna -b input1_input2.blast.outfmt7.txt input2_input3.blast.outfmt7.txt
  gbdraw render --session project.gbdraw
  gbdraw locate --reference_gbk ref.gb --reference_region 1000-25000 --targets genome1.gb genome2.gb -o plan
  gbdraw gui

Options (examples):
  --gbk                Input GenBank file(s)
  --gff                Input GFF3 file(s) (requires --fasta; mutually exclusive with --gbk)
  --fasta              Input FASTA file(s) (with --gff, its sequences; alone, records without features; mutually exclusive with --gbk)
  -o, --output         Output file prefix (optional)
  --overwrite          Replace existing output files (default: refuse)
  -b, --blast          BLAST result file in tab-separated format (-outfmt 6 or 7) (optional; implemented for linear mode only)
  --records_table      TSV manifest for row-based input records
  --multi_record_position  Linear record placement as SELECTOR@ROW (repeatable)
  --linear_record_gap  Pixel gap between records in one Linear row (default: 24, narrowed in a long row)
  --comparisons_table  Linear BLAST manifest with explicit query/subject endpoints
  --conservation_blast BLAST result file(s) for circular similarity rings (-outfmt 6 or 7)
  --conservation_table TSV manifest for circular BLAST similarity rings
  --conservation_sequence Comparison genome FASTA, GenBank, or DDBJ file(s) for LOSAT rings or interactive span export
  --conservation_genome The files of one comparison genome, once per ring (a genome split over several files)
  --circular_track_table TSV manifest for circular track slots
  --annotation_table    TSV table for coordinate- or feature-targeted region annotations

Additional Information:
  - For full documentation, visit: https://github.com/satoshikawato/gbdraw/
  - For issues and source code, visit the GitHub repository: https://github.com/satoshikawato/gbdraw/
  - For support, contact: kawato[at]kaiyodai.ac.jp
```

`gbdraw gui` starts a local HTTP server at `http://localhost:24372`, or on a free port when another program uses that one, and opens the web UI in your browser. Streamlit is not required.

`gbdraw circular` and `gbdraw linear` print, on standard error, an `INFO:` summary of each drawn record and comparison table after the figure is written. A record with no feature to draw, or a comparison table whose rows the thresholds all leave out, adds a `WARNING:` line; the figure is still written and the exit status is 0. A file with no record stops the run with an `ERROR:` line and exit status 1. See [Input summary](REFERENCE/command-line.md#input-summary).

## Circular mode

<!-- BEGIN GENERATED CIRCULAR HELP -->

```text
usage: gbdraw circular [-h] [--feature_placement_table TSV]
              [--feature_override_table TSV]
              [--feature_overlap_tolerance_bp BP]
              [--record_topology {auto,linear,circular}]
              [--display_start_coordinate DISPLAY_START_COORDINATE]
              [--gbk [GBK_FILE ...]] [--gff [GFF3_FILE ...]]
              [--fasta [FASTA_FILE ...]] [--records_table TSV] [-o OUTPUT]
              [--overwrite] [-p PALETTE] [-t TABLE] [-d DEFAULT_COLORS]
              [-n NT] [-w WINDOW] [-s STEP] [--species SPECIES]
              [--strain STRAIN] [-k FEATURES] [--feature_shape TYPE=SHAPE]
              [--arrow_head_length_ratio ARROW_HEAD_LENGTH_RATIO]
              [--arrow_shaft_width_ratio ARROW_SHAFT_WIDTH_RATIO]
              [--block_stroke_color BLOCK_STROKE_COLOR]
              [--block_stroke_width BLOCK_STROKE_WIDTH]
              [--axis_stroke_color AXIS_STROKE_COLOR]
              [--axis_stroke_width AXIS_STROKE_WIDTH]
              [--line_stroke_color LINE_STROKE_COLOR]
              [--line_stroke_width LINE_STROKE_WIDTH]
              [--definition_font_size DEFINITION_FONT_SIZE]
              [--hide_definition] [--plot_title PLOT_TITLE]
              [--plot_title_font_size PLOT_TITLE_FONT_SIZE]
              [--keep_full_definition_with_plot_title]
              [--origin_feature KEY=VALUE]
              [--center_reserved_radius CENTER_RESERVED_RADIUS]
              [--no_track_narrowing]
              [--track_narrowing_min_px TRACK_NARROWING_MIN_PX]
              [--label_font_size LABEL_FONT_SIZE] [-f FORMAT]
              [--figure_width LENGTH|auto] [--figure_height LENGTH|auto]
              [--dpi DPI] [--canvas_padding TOP,RIGHT,BOTTOM,LEFT] [--gc |
              --no-gc] [--skew | --no-skew] [--depth_track DEPTH [DEPTH ...]]
              [--depth_track_label LABEL [LABEL ...]]
              [--depth_track_color COLOR [COLOR ...]]
              [--depth_track_format FORMAT [FORMAT ...]]
              [--depth_track_agg AGG [AGG ...]]
              [--depth_track_style STYLE [STYLE ...]]
              [--depth_track_negative_color COLOR [COLOR ...]]
              [--depth_track_baseline VALUE [VALUE ...]]
              [--depth_track_min VALUE [VALUE ...]]
              [--depth_track_max VALUE [VALUE ...]]
              [--depth_track_unit TEXT [TEXT ...]]
              [--depth_track_large_tick_interval VALUE [VALUE ...]]
              [--depth_track_small_tick_interval VALUE [VALUE ...]]
              [--depth_track_tick_font_size VALUE [VALUE ...]]
              [--feature_density_track KEY=VALUE [KEY=VALUE ...]]
              [--feature_density_table FEATURE_DENSITY_TABLE]
              [--preset {overview}] [--conservation_blast BLAST [BLAST ...]]
              [--conservation_table TSV]
              [--conservation_sequence FILE [FILE ...]]
              [--conservation_genome FILE [FILE ...]]
              [--conservation_reference {query,subject,auto}]
              [--conservation_labels LABEL [LABEL ...]]
              [--conservation_colors COLOR [COLOR ...]]
              [--conservation_color_scheme {same,ten,per_five}]
              [--conservation_ring_width CONSERVATION_RING_WIDTH]
              [--conservation_ring_gap CONSERVATION_RING_GAP]
              [--losat {losatn,tlosatx,losatp}]
              [--losatn_task {megablast,blastn,dc-megablast}]
              [--losat_gencode CODE]
              [--conservation_losat_gencode CODE [CODE ...]]
              [--losat_bin PATH | --ncbi_blast_bin PATH] [--losat_threads N]
              [--losat_output_dir DIR] [--evalue EVALUE] [--bitscore BITSCORE]
              [--identity IDENTITY] [--alignment_length ALIGNMENT_LENGTH]
              [--identity_scale MIN MAX] [--depth_color DEPTH_COLOR]
              [--depth_width DEPTH_WIDTH] [--depth_window DEPTH_WINDOW]
              [--depth_step DEPTH_STEP] [--share_depth_axis]
              [--depth_min DEPTH_MIN] [--depth_max DEPTH_MAX]
              [--depth_log_scale] [--no_depth_log_scale] [--show_depth_axis]
              [--hide_depth_axis] [--show_depth_ticks] [--hide_depth_ticks]
              [--depth_axis_labels {range,numbered}]
              [--depth_large_tick_interval DEPTH_LARGE_TICK_INTERVAL]
              [--depth_small_tick_interval DEPTH_SMALL_TICK_INTERVAL]
              [--depth_tick_font_size DEPTH_TICK_FONT_SIZE] [-l LEGEND]
              [--multi_record_canvas] [--one_circle]
              [--one_circle_gap_degrees ONE_CIRCLE_GAP_DEGREES]
              [--one_circle_min_length BP] [--one_circle_no_record_band]
              [--record_order {file,length,reference}]
              [--order_reference FILE [FILE ...]]
              [--order_reference_hits BLAST]
              [--multi_record_size_mode {auto,linear,equal}]
              [--multi_record_min_radius_ratio MULTI_RECORD_MIN_RADIUS_RATIO]
              [--multi_record_column_gap_ratio MULTI_RECORD_COLUMN_GAP_RATIO]
              [--multi_record_row_gap_ratio MULTI_RECORD_ROW_GAP_RATIO]
              [--multi_record_position MULTI_RECORD_POSITION]
              [--plot_title_position {none,top,bottom}] [--separate_strands]
              [--track_type {tuckin,middle,spreadout}] [--resolve_overlaps]
              [--labels [{none,out,both}]]
              [--label_rendering {auto,embedded_only,external_only}]
              [--label_line {none,under}] [--label_protection {none,halo,box}]
              [--label_placement {horizontal,radial}]
              [--label_whitelist LABEL_WHITELIST |
              --label_blacklist LABEL_BLACKLIST]
              [--qualifier_priority FILE|TYPE=QUALIFIERS]
              [--label_table LABEL_TABLE] [--italic_gene_labels]
              [--feature_visibility_table FEATURE_TABLE]
              [--annotation_table ANNOTATION_TABLE]
              [--outer_label_x_radius_offset OUTER_LABEL_X_RADIUS_OFFSET]
              [--outer_label_y_radius_offset OUTER_LABEL_Y_RADIUS_OFFSET]
              [--inner_label_x_radius_offset INNER_LABEL_X_RADIUS_OFFSET]
              [--inner_label_y_radius_offset INNER_LABEL_Y_RADIUS_OFFSET]
              [--scale_interval SCALE_INTERVAL] [--hide_scale]
              [--tick_label_font_size TICK_LABEL_FONT_SIZE]
              [--circular_label_spacing CIRCULAR_LABEL_SPACING]
              [--feature_width FEATURE_WIDTH]
              [--circular_track_order CIRCULAR_TRACK_ORDER]
              [--circular_track_slot CIRCULAR_TRACK_SLOT]
              [--circular_track_table TSV]
              [--circular_track_axis_index CIRCULAR_TRACK_AXIS_INDEX]
              [--gc_content_width GC_CONTENT_WIDTH]
              [--gc_content_radius GC_CONTENT_RADIUS]
              [--gc_content_mode {deviation,percent}]
              [--gc_content_min_percent GC_CONTENT_MIN_PERCENT]
              [--gc_content_max_percent GC_CONTENT_MAX_PERCENT]
              [--gc_content_tick_interval GC_CONTENT_TICK_INTERVAL]
              [--gc_content_large_tick_interval GC_CONTENT_LARGE_TICK_INTERVAL]
              [--gc_content_small_tick_interval GC_CONTENT_SMALL_TICK_INTERVAL]
              [--gc_content_tick_font_size GC_CONTENT_TICK_FONT_SIZE]
              [--show_gc_content_axis] [--hide_gc_content_axis]
              [--show_gc_content_ticks] [--hide_gc_content_ticks]
              [--gc_content_axis_labels {range,numbered}]
              [--gc_content_style STYLE] [--gc_content_negative_color COLOR]
              [--gc_content_baseline VALUE] [--gc_skew_style STYLE]
              [--gc_skew_baseline VALUE] [--gc_skew_width GC_SKEW_WIDTH]
              [--gc_skew_radius GC_SKEW_RADIUS] [--legend_rows FILE]
              [--legend_box_size LEGEND_BOX_SIZE]
              [--legend_font_size LEGEND_FONT_SIZE]
              [--font_family FONT_FAMILY] [--font_file PATH]
              [--no_font_embedding] [--session SESSION] [--drawing ID]
              [--save_session] [--session_output PATH]

Generate genome diagrams in PNG/PDF/SVG/PS/EPS. By default, diagrams for
multiple entries are saved separately. Use --multi_record_canvas to place
multiple records on one grid canvas.

options:
  -h, --help            show this help message and exit
  --feature_placement_table TSV
                        Feature placements: record, feature_selector,
                        placement, and optional level columns.
  --feature_override_table TSV
                        Per-feature edits: record, feature_selector, and
                        feature_visibility, label_visibility, or label_text
                        columns.
  --feature_overlap_tolerance_bp BP
                        Non-negative permitted feature overlap in base pairs
                        (default: 0).
  --record_topology {auto,linear,circular}
                        Topology override for exactly one direct-input record
                        (default: auto).
  --display_start_coordinate DISPLAY_START_COORDINATE
                        1-based source coordinate at the display start;
                        requires one complete circular record.
  --gbk [GBK_FILE ...]  GenBank, DDBJ, or EMBL flat file, plain or
                        gzip-compressed
  --gff [GFF3_FILE ...]
                        GFF3 file, plain or gzip-compressed (instead of --gbk;
                        requires --fasta)
  --fasta [FASTA_FILE ...]
                        FASTA file, plain or gzip-compressed: with --gff, its
                        sequences; alone (instead of --gbk), each nucleotide
                        entry is a record without features
  --records_table TSV   TSV manifest for row-based input records and circular
                        placement metadata.
  -o, --output OUTPUT   output file prefix (default: accession number of the
                        sequence)
  --overwrite           Replace existing output files (default: refuse to
                        overwrite).
  -p, --palette PALETTE
                        Palette name (default: default)
  -t, --table TABLE     Color chosen features using a TSV file or a built-in
                        table (builtin:cog, builtin:phrog, builtin:plastid,
                        builtin:mitochondrion). No header needed. Columns:
                        feature_type, qualifier_key, value (case-insensitive
                        regex), color, optional caption for the legend.
                        Example:
                        CDS<TAB>product<TAB>polymerase<TAB>red<TAB>Polymerase
  -d, --default_colors DEFAULT_COLORS
                        Set the default color of feature types, overriding the
                        palette for types you list. Use a TSV file with no
                        header and columns: feature_type, color. Example:
                        CDS<TAB>#d3d3d3
  -n, --nt NT           dinucleotide: two letters from A, C, G, T, and U;
                        case-insensitive, U counts as T (default: GC).
  -w, --window WINDOW   window size (optional; default: 1kb for genomes < 1Mb,
                        10kb for genomes <10Mb, 100kb for genomes <100Mb, 1Mb
                        for genomes >=100Mb, and at most a tenth of the drawn
                        length)
  -s, --step STEP       step size (optional; default: 100 bp for genomes <
                        1Mb, 1kb for genomes <10Mb, 10kb for genomes <100Mb,
                        100kb for genomes >=100Mb, and at most a tenth of the
                        Auto window)
  --species SPECIES     Species name (optional; e.g. "<i>Escherichia
                        coli</i>", "<i>Ca.</i> Hepatoplasma crinochetorum")
  --strain STRAIN       Strain/isolate name (optional; e.g. "K-12", "Av")
  -k, --features FEATURES
                        Comma-separated list of feature keys to draw (default:
                        CDS,rRNA,tRNA,tmRNA,ncRNA,misc_RNA,repeat_region)
  --feature_shape TYPE=SHAPE
                        Feature rendering override (repeatable): TYPE=SHAPE
                        where SHAPE is arrow, rectangle, or underlay.
  --arrow_head_length_ratio ARROW_HEAD_LENGTH_RATIO
                        Arrow head length divided by full feature thickness:
                        auto or a positive finite number (default: auto).
  --arrow_shaft_width_ratio ARROW_SHAFT_WIDTH_RATIO
                        Arrow shaft thickness divided by full head thickness:
                        a finite number in (0, 1] (default: 1.0).
  --block_stroke_color BLOCK_STROKE_COLOR
                        Block stroke color (str; default: "gray")
  --block_stroke_width BLOCK_STROKE_WIDTH
                        Block stroke width (optional; float; default: 2 px for
                        genomes shorter than the short/long boundary (75 kb
                        circular, 100 kb linear), 0 px otherwise)
  --axis_stroke_color AXIS_STROKE_COLOR
                        Axis stroke color (str; default: "gray")
  --axis_stroke_width AXIS_STROKE_WIDTH
                        Axis stroke width (optional; float; default: 3 px for
                        genomes < 75 kb, 1 px for genomes >= 75 kb)
  --line_stroke_color LINE_STROKE_COLOR
                        Line stroke color (str; default: "gray")
  --line_stroke_width LINE_STROKE_WIDTH
                        Line stroke width (optional; float; default: 5 px for
                        genomes < 75 kb, 1 px for genomes >= 75 kb)
  --definition_font_size DEFINITION_FONT_SIZE
                        Definition font size in px (optional; default: auto
                        (18, or the largest smaller size at which no line
                        touches a track))
  --hide_definition     Draw no center definition for any record (name,
                        strain, replicon, accession, length, GC); the inside
                        tracks keep no room for it. A plot title
                        (--plot_title_position) is still drawn.
  --plot_title PLOT_TITLE
                        Circular plot title shown when plot_title_position is
                        top or bottom (optional; defaults to species +
                        strain).
  --plot_title_font_size PLOT_TITLE_FONT_SIZE
                        Plot title font size in px for circular top/bottom
                        title layout (optional; default: 32).
  --keep_full_definition_with_plot_title
                        Keep the full species/strain center label when a
                        circular plot title is shown (default: False).
  --origin_feature KEY=VALUE
                        Rotate each record so that the feature this exact
                        selector names starts at 12 o'clock, for example
                        gene=dnaA or locus_tag=b0001 (the feature_selector
                        form of the placement and override tables): its start
                        as drawn (its 5' base when it reads clockwise, else
                        its 3' base) becomes the display start. A record
                        without the feature keeps its start and is reported.
                        Cannot be combined with --display_start_coordinate or
                        a crop (default: off).
  --center_reserved_radius CENTER_RESERVED_RADIUS
                        Override the center-label reserved radius for circular
                        track packing (in px; must be >= 0).
  --no_track_narrowing  Never narrow the inside tracks for the center
                        definition: when moving them outward does not clear
                        it, keep their widths and draw the definition over
                        them (default: narrow Auto widths down to
                        --track_narrowing_min_px).
  --track_narrowing_min_px TRACK_NARROWING_MIN_PX
                        The narrowest width (px; must be >= 0) an inside track
                        with an Auto width takes when it is narrowed for the
                        center definition (default: 30). A narrower track, or
                        a typed width, is not narrowed.
  --label_font_size LABEL_FONT_SIZE
                        Label font size in px (optional). Default: 14 for
                        genomes < 75 kb; for >= 75 kb, 14 when feature labels
                        have room, no figure size is set, and
                        --label_rendering is not embedded_only, else 8. Set it
                        to keep one size.
  -f, --format FORMAT   Output file formats, comma-separated: svg,
                        interactive_svg, png, pdf, eps, ps (default: svg).
                        PNG, PDF, EPS, and PS require CairoSVG; install with:
                        pip install "gbdraw[export]"
  --figure_width LENGTH|auto
                        Width of the whole figure, legend and title included,
                        with a unit: mm, cm, in, or px (for example 180mm).
                        The map is fitted (Linear sequence width or Circular
                        radius changes). Line widths, Linear text, and set
                        font sizes keep their size. In Circular, unless set,
                        feature labels (>= 75 kb) are 8 px, center text
                        shrinks to avoid tracks, and GC content or depth axis
                        numbers scale (5 to 8 px). Default: auto.
  --figure_height LENGTH|auto
                        Height of the whole figure, legend and title included,
                        with a unit: mm, cm, in, or px (for example 180mm).
                        The map is fitted (Linear sequence width or Circular
                        radius changes). Line widths, Linear text, and set
                        font sizes keep their size. In Circular, unless set,
                        feature labels (>= 75 kb) are 8 px, center text
                        shrinks to avoid tracks, and GC content or depth axis
                        numbers scale (5 to 8 px). Default: auto.
  --dpi DPI             PNG resolution in pixels per inch (positive integer;
                        default: 300, or with --session the PNG DPI the
                        Session saved; 96 draws one pixel per SVG pixel). PNG
                        only. The PNG also states it in its pHYs chunk.
  --canvas_padding TOP,RIGHT,BOTTOM,LEFT
                        Room around the figure, outside its edge padding, in
                        px: TOP,RIGHT,BOTTOM,LEFT (for example 0,40,0,0). With
                        --figure_width or --figure_height the figure fits
                        inside the requested size with the padding. Default:
                        0,0,0,0.
  --gc                  Show the GC content track. Drawn by default in
                        circular mode.
  --no-gc               Hide the GC content track.
  --skew                Show the GC skew track. Drawn by default in circular
                        mode, except with --one_circle or --preset overview.
  --no-skew             Hide the GC skew track.
  --depth_track DEPTH [DEPTH ...]
                        Repeatable numeric series (depth) track. Provide one
                        file for all records or one file per record. A file
                        may be samtools depth output, a bedGraph, a BED file
                        (each row adds its score, or 1, to the bases it
                        covers), or position-value rows, optionally
                        gzip-compressed; values may be negative.
                        --depth_track_format names the form when its columns
                        do not.
  --depth_track_label LABEL [LABEL ...]
                        Depth track label(s). Provide one label or one per
                        --depth_track.
  --depth_track_color COLOR [COLOR ...]
                        Depth track fill color(s). Provide one color or one
                        per --depth_track.
  --depth_track_format FORMAT [FORMAT ...]
                        How each depth track file is read: auto, samtools,
                        bedgraph, bed, or position_value. auto reads a file
                        named .bed or .bed.gz as bed and any other by its
                        columns, so a three-column BED file named otherwise
                        reads as samtools depth unless bed is given. samtools
                        reads the first sample of a file of several. Default:
                        auto. Provide one value or one per --depth_track.
  --depth_track_agg AGG [AGG ...]
                        The value of each window: mean, max (the largest base
                        value), or sum. Default: mean. Provide one value or
                        one per --depth_track.
  --depth_track_style STYLE [STYLE ...]
                        Draw each depth track as a filled area or as a line.
                        Default: area. Provide one value or one per
                        --depth_track.
  --depth_track_negative_color COLOR [COLOR ...]
                        Color of each depth track below its baseline. Default:
                        the track color. Provide one value or one per
                        --depth_track.
  --depth_track_baseline VALUE [VALUE ...]
                        The value each depth track is drawn from: auto (0, or
                        the bottom of the range when the range lies wholly
                        above or below 0), mean, or a number. Default: auto.
                        Provide one value or one per --depth_track.
  --depth_track_min VALUE [VALUE ...]
                        Bottom of each depth track's value range: a number, or
                        auto for its own smallest value; - for --depth_min.
                        Default: --depth_min. Provide one value or one per
                        --depth_track.
  --depth_track_max VALUE [VALUE ...]
                        Top of each depth track's value range: a number, or
                        auto for its own largest value; - for --depth_max.
                        Default: --depth_max. Provide one value or one per
                        --depth_track.
  --depth_track_unit TEXT [TEXT ...]
                        Text after the axis numbers of a depth track; "" for
                        none. Default: x. Provide one value or one per
                        --depth_track.
  --depth_track_large_tick_interval VALUE [VALUE ...]
                        Depth track large tick interval(s). Provide one value
                        or one per --depth_track.
  --depth_track_small_tick_interval VALUE [VALUE ...]
                        Depth track small tick interval(s). Provide one value
                        or one per --depth_track.
  --depth_track_tick_font_size VALUE [VALUE ...]
                        Depth track tick font size(s) in px. Provide one value
                        or one per --depth_track.
  --feature_density_track KEY=VALUE [KEY=VALUE ...]
                        A feature density track, as key=value words: id=<name>
                        type=<feature type, or * for every type>
                        [qualifier=<name> [value=<regex>]] [min_length=<bp>]
                        [max_length=<bp>] [metric=count|coverage]
                        [style=heatmap|histogram] [window=<bp>] [step=<bp>]
                        [color=<color>] [caption=<text>] [empty=draw|omit].
                        count: the features in each window; coverage: the
                        percentage of each window the features cover.
                        empty=omit leaves the track out of a figure in which
                        no feature of the drawn records matches it (default:
                        draw, an empty track). Window and step default to
                        --window and --step, else to the automatic window and
                        step of the longest record in the figure (with
                        --one_circle, of all the bases the circle draws).
                        Repeat the option for more tracks.
  --feature_density_table FEATURE_DENSITY_TABLE
                        Path to a TSV file of feature density tracks: a header
                        line naming the columns (id, type, qualifier, value,
                        min_length, max_length, metric, style, window, step,
                        color, caption, empty) and one track per line
                        (optional)
  --preset {overview}   overview: a whole-genome overview of each record: the
                        scale, a gene density track, a repeat_region coverage
                        track (left out of a figure whose records have no
                        repeat_region), and GC content in percent at half
                        width; no features, no labels, no GC skew. An option
                        you give wins over the value the preset sets. The
                        preset writes the track stack, so it cannot be
                        combined with the options that list or size its tracks
                        (optional)
  --conservation_blast BLAST [BLAST ...]
                        Precomputed BLAST outfmt 6/7 file(s) for circular
                        similarity rings.
  --conservation_table TSV
                        TSV manifest of the similarity rings: BLAST files,
                        comparison genomes (the files of one genome separated
                        by ";"), labels, and colors.
  --conservation_sequence FILE [FILE ...]
                        Comparison genome sequence file(s) (FASTA, GenBank, or
                        DDBJ; one file is one genome): the ring queries with
                        --losat, otherwise one per --conservation_blast for
                        interactive span export. For a genome in several files
                        use --conservation_genome.
  --conservation_genome FILE [FILE ...]
                        The files of one comparison genome (FASTA, GenBank, or
                        DDBJ), such as a chromosome and its plasmids; repeat
                        the option once per ring. The ring reads every file
                        whole, in the given order, as one genome. Labels,
                        colors, genetic codes, and --conservation_blast files
                        align by occurrence. Cannot be combined with
                        --conservation_sequence or --conservation_table.
  --conservation_reference {query,subject,auto}
                        BLAST side containing displayed circular reference
                        coordinates.
  --conservation_labels LABEL [LABEL ...]
                        Labels for similarity rings, aligned by logical source
                        index.
  --conservation_colors COLOR [COLOR ...]
                        Colors for similarity rings, aligned by logical source
                        index. Accepts SVG color names, #RRGGBB, or auto (the
                        ring takes the --conservation_color_scheme color of
                        its position).
  --conservation_color_scheme {same,ten,per_five}
                        Colors of the similarity rings without a color of
                        their own, by drawn position from the outermost ring:
                        same (every ring the default color), ten (ten colors,
                        repeating from ring 11), or per_five (one color per
                        five rings, repeating from ring 31) (default: same).
  --conservation_ring_width CONSERVATION_RING_WIDTH
                        Similarity ring width for circular mode (in px; must
                        be > 0).
  --conservation_ring_gap CONSERVATION_RING_GAP
                        Similarity ring gap for circular mode (in px; must be
                        > 0).
  --losat {losatn,tlosatx,losatp}
                        Build the similarity rings with LOSAT: losatn compares
                        nucleotide sequences (LOSAT blastn) and tlosatx their
                        translations (LOSAT tblastx). Each
                        --conservation_sequence or --conservation_genome
                        genome is the query and every record of the reference
                        file (uncropped, also records not drawn) is the
                        subject. Cannot be combined with --conservation_blast
                        (default: no LOSAT search).
  --losatn_task {megablast,blastn,dc-megablast}
                        Nucleotide search task with --losat losatn (default:
                        megablast): megablast for closely related genomes,
                        dc-megablast for cross-species sequences, or blastn
                        for a more sensitive search. If no match is found, try
                        --losat tlosatx to compare translations. A native
                        runtime that does not support the task stops before
                        searching.
  --losat_gencode CODE  TLOSATX genetic code of the reference file with
                        --losat tlosatx; LOSAT reads the NCBI tables 1–6,
                        9–16, 21–33 (default: 1).
  --conservation_losat_gencode CODE [CODE ...]
                        TLOSATX genetic code of each comparison genome with
                        --losat tlosatx: one for every ring or one per
                        comparison genome, in the same order; the
                        --conservation_table losat_gencode column sets it per
                        row. LOSAT reads the NCBI tables 1–6, 9–16, 21–33
                        (default: 1).
  --losat_bin PATH      Native LOSAT executable for --losat (default:
                        automatic runtime resolution).
  --ncbi_blast_bin PATH
                        NCBI BLAST+ executable of the selected --losat program
                        (blastn or tblastx) (default: automatic runtime
                        resolution).
  --losat_threads N     Threads passed to each LOSAT or NCBI BLAST+ job
                        (default: runtime default).
  --losat_output_dir DIR
                        Write the ring tables of the LOSAT search to DIR;
                        requires --losat. One TSV per ring, in the search
                        frame of the drawn records, and conservation.tsv,
                        which --conservation_table accepts unchanged.
  --evalue EVALUE       Maximum BLAST e-value retained for similarity rings
                        and --order_reference_hits (default: 1e-5).
  --bitscore BITSCORE   Minimum BLAST bitscore retained for similarity rings
                        and --order_reference_hits (default: 50).
  --identity IDENTITY   Minimum BLAST identity percentage retained for
                        similarity rings and --order_reference_hits (default:
                        70).
  --alignment_length ALIGNMENT_LENGTH
                        Minimum BLAST alignment length retained for similarity
                        rings and --order_reference_hits (default: 0).
  --identity_scale MIN MAX
                        Fix the identity colour scale of the similarity rings
                        and their Legend to MIN..MAX percent (0 <= MIN < MAX
                        <= 100), so figures with different --identity
                        thresholds share one scale (default: from --identity
                        to 100).
  --depth_color DEPTH_COLOR
                        Depth track fill color (optional; default: #4A90E2).
  --depth_width DEPTH_WIDTH
                        Depth track width for circular mode (in px; must be >
                        0).
  --depth_window DEPTH_WINDOW
                        Depth aggregation window size. Defaults to one tenth
                        of the GC/skew window, with a 100 bp minimum.
  --depth_step DEPTH_STEP
                        Depth aggregation step size. Defaults to one tenth of
                        the GC/skew step.
  --share_depth_axis    Use one depth y-axis scale across records.
  --depth_min DEPTH_MIN
                        Minimum depth for clipping/normalization (optional;
                        may be negative, except with --depth_log_scale).
  --depth_max DEPTH_MAX
                        Maximum depth for clipping/normalization (optional;
                        may be negative, except with --depth_log_scale).
  --depth_log_scale     Render depth coverage on a log10 scale (IGV-style).
  --no_depth_log_scale  Render depth coverage on a linear scale.
  --show_depth_axis     Show depth coverage axis line, ticks, and labels.
  --hide_depth_axis     Hide depth coverage axis line, ticks, and labels.
  --show_depth_ticks    Show depth coverage axis ticks and labels.
  --hide_depth_ticks    Hide depth coverage axis ticks and labels.
  --depth_axis_labels {range,numbered}
                        Depth coverage axis labels: range (one [min-max] label
                        for the axis; default) or numbered (a number on each
                        large tick).
  --depth_large_tick_interval DEPTH_LARGE_TICK_INTERVAL
                        Depth coverage large tick interval in x coverage units
                        (optional; must be > 0).
  --depth_small_tick_interval DEPTH_SMALL_TICK_INTERVAL
                        Depth coverage small tick interval in x coverage units
                        (optional; must be > 0; hidden by default).
  --depth_tick_font_size DEPTH_TICK_FONT_SIZE
                        Depth coverage tick label font size in px (optional;
                        must be > 0).
  -l, --legend LEGEND   Legend position (default: "right"; "left", "right",
                        "top", "bottom", "upper_left", "upper_right",
                        "lower_left", "lower_right", "none")
  --multi_record_canvas
                        Place multiple records on one shared canvas using
                        automatic grid layout (default: False).
  --one_circle          Draw all records one after another on one circle, each
                        on its own arc with its own ticks and GC content
                        (default: False). GC skew is off and GC content is
                        drawn in percent unless set.
  --one_circle_gap_degrees ONE_CIRCLE_GAP_DEGREES
                        Gap between records on one circle, in degrees (0 to
                        360; default: 1.0).
  --one_circle_min_length BP
                        Records shorter than this are left off the circle and
                        counted in the centre text, also with
                        --hide_definition (default: 1000).
  --one_circle_no_record_band
                        Leave out the band that names each record on one
                        circle.
  --record_order {file,length,reference}
                        Order of the records on one circle or on the
                        multi-record canvas: file (as read), length (longest
                        first, records of the same length as read) or
                        reference (by their place on --order_reference, read
                        from --order_reference_hits; a record with mostly
                        reverse hits is drawn reverse-complemented and records
                        without hits come last, as read). The Session stores
                        the order and orientation drawn (default: file).
  --order_reference FILE [FILE ...]
                        The files of the genome that --record_order reference
                        orders by (FASTA, GenBank, or DDBJ; one genome, such
                        as a chromosome and its plasmids).
  --order_reference_hits BLAST
                        BLAST outfmt 6/7 table of the drawn records against
                        --order_reference, for --record_order reference.
  --multi_record_size_mode {auto,linear,equal}
                        Size mode for multi-record circular canvas ("auto",
                        "linear", "equal"; default: "auto").
  --multi_record_min_radius_ratio MULTI_RECORD_MIN_RADIUS_RATIO
                        Minimum radius ratio for multi-record scaling (0 <
                        ratio <= 1; default: 0.55).
  --multi_record_column_gap_ratio MULTI_RECORD_COLUMN_GAP_RATIO
                        Additional horizontal gap ratio between visible
                        content bounds in each multi-record row (>= 0;
                        default: 0.10).
  --multi_record_row_gap_ratio MULTI_RECORD_ROW_GAP_RATIO
                        Additional gap ratio between multi-record row content
                        bounds (>= 0; default: 0.05).
  --multi_record_position MULTI_RECORD_POSITION
                        Record placement for multi-record canvas, or record
                        order on one circle (repeatable): <selector>@<row>
                        where selector is #index or record_id and row starts
                        at 1.
  --plot_title_position {none,top,bottom}
                        Plot title position in circular mode ("none", "top",
                        "bottom"; default: "none").
  --separate_strands    Separate strands (default: False).
  --track_type {tuckin,middle,spreadout}
                        Circular track preset. Custom track slots inherit
                        omitted geometry from this preset.
  --resolve_overlaps    Resolve overlapping features by placing them on
                        separate tracks (default: False). Useful for plasmid
                        visualization.
  --labels [{none,out,both}]
                        Label placement mode: no argument or "out" (outside),
                        "both" (outside+inside), or "none" (hidden). Default:
                        "none".
  --label_rendering {auto,embedded_only,external_only}
                        Label rendering policy: "auto" embeds fitting labels
                        and routes others externally; "embedded_only" drops
                        external labels; "external_only" forces labels outside
                        feature bodies. Default: "auto".
  --label_line {none,under}
                        Line under each horizontal feature label with a
                        leader: "under" draws one that continues the leader (a
                        turned label gets none); "none" draws none. Default:
                        "none".
  --label_protection {none,halo,box}
                        What keeps a leader passing behind a feature label off
                        its letters: "halo" (a white outline of the letters),
                        "box" (a white box), or "none". Default: "none".
  --label_placement {horizontal,radial}
                        External circular label placement: "horizontal" or
                        "radial". Default: "horizontal".
  --label_whitelist LABEL_WHITELIST
                        Keep labels only for features matching a TSV file;
                        pass --labels (circular) or --show_labels (linear) to
                        turn labels on. Mutually exclusive with
                        --label_blacklist. Columns (no header): feature_type,
                        qualifier, keyword (case-insensitive regex; use ^name$
                        for an exact match). Example:
                        CDS<TAB>gene<TAB>^(dnaA|recA)$
  --label_blacklist LABEL_BLACKLIST
                        Hide labels that contain any of these comma-separated
                        keywords (case-insensitive; not a file). None are
                        hidden by default. Mutually exclusive with
                        --label_whitelist. Example: --label_blacklist
                        "hypothetical,putative,unknown"
  --qualifier_priority FILE|TYPE=QUALIFIERS
                        Choose which qualifier gives each feature label, such
                        as gene names instead of product names; the first
                        qualifier present wins (by default, CDS uses product
                        before gene). Give a rule such as CDS=gene,product and
                        repeat the option for more feature types. Or give a
                        TSV file with no header and columns: feature_type,
                        priorities (comma-separated). A file and a rule cannot
                        be combined.
  --label_table LABEL_TABLE
                        Replace drawn label text with a TSV file (no header
                        needed). Columns: record_id, feature_type, qualifier,
                        value (case-insensitive regex), label_text. Use * for
                        any record or feature type; use qualifier label to
                        match current text. Example:
                        *<TAB>*<TAB>label<TAB>^hypothetical protein$<TAB>HP
  --italic_gene_labels  Draw each feature label that the qualifier priority
                        names from the gene qualifier in italics, also when
                        --label_table replaces its text; other labels stay
                        upright (default: off).
  --feature_visibility_table FEATURE_TABLE
                        Show or hide features with a TSV file (no header).
                        Columns: record_id, feature_type, qualifier, value
                        (case-insensitive regex), action (show draws, off
                        hides; exclude_matching leaves them drawn and out of
                        the protein search of gbdraw linear --losat losatp).
                        Use * for any record or feature type. Example:
                        *<TAB>CDS<TAB>product<TAB>transposase<TAB>off
  --annotation_table, --annotation-table ANNOTATION_TABLE
                        Mark genome regions as a band, bracket, line, or
                        highlight using a TSV file with a header line.
                        Required columns: set_id, id, mark, plus start and end
                        (1-based) or feature_selector; with two or more
                        records, each row also needs record (a record ID or
                        #1, #2, ...). Example (one record): header
                        set_id<TAB>id<TAB>mark<TAB>start<TAB>end<TAB>label and
                        row
                        regions<TAB>r1<TAB>band<TAB>1000<TAB>5000<TAB>Region 1
  --outer_label_x_radius_offset OUTER_LABEL_X_RADIUS_OFFSET
                        Outer label x-radius offset factor (float; default
                        from config)
  --outer_label_y_radius_offset OUTER_LABEL_Y_RADIUS_OFFSET
                        Outer label y-radius offset factor (float; default
                        from config)
  --inner_label_x_radius_offset INNER_LABEL_X_RADIUS_OFFSET
                        Inner label x-radius offset factor (float; default
                        from config)
  --inner_label_y_radius_offset INNER_LABEL_Y_RADIUS_OFFSET
                        Inner label y-radius offset factor (float; default
                        from config)
  --scale_interval SCALE_INTERVAL
                        Manual scale interval for circular mode (a length in
                        bp with an optional unit, for example 5000 or 5kb;
                        must be > 0). Overrides automatic calculation.
  --hide_scale          Hide the primary genome-coordinate scale while
                        retaining the circular axis.
  --tick_label_font_size TICK_LABEL_FONT_SIZE
                        Tick label font size for circular mode (optional;
                        float; default: 14 (px)).
  --circular_label_spacing CIRCULAR_LABEL_SPACING
                        Circular label-to-label vertical spacing in px
                        (optional; float; must be > 0).
  --feature_width FEATURE_WIDTH
                        Feature track width for circular mode (in px; must be
                        > 0).
  --circular_track_order CIRCULAR_TRACK_ORDER
                        Comma-separated circular slot order. Omitted built-in
                        slot geometry inherits --track_type.
  --circular_track_slot CIRCULAR_TRACK_SLOT
                        Circular track slot spec:
                        <slot_id>:<renderer>@key=value,key=value. Can be
                        repeated. Omitted built-in slot geometry inherits
                        --track_type; use r, w, inner_gap_px, outer_gap_px,
                        side, and z for explicit overrides. The annotations
                        renderer requires set_id from --annotation_table;
                        overlay annotations also require anchor_slot and
                        layer. Implicit inside numeric/depth slots
                        auto-compress and never move outside automatically.
  --circular_track_table TSV
                        TSV manifest for circular track slots and axis
                        placement.
  --circular_track_axis_index CIRCULAR_TRACK_AXIS_INDEX
                        Axis boundary index for --circular_track_slot order.
                        Slots before this index render outside; slots at or
                        after it render inside.
  --gc_content_width GC_CONTENT_WIDTH
                        GC content track width for circular mode (in px; must
                        be > 0).
  --gc_content_radius GC_CONTENT_RADIUS
                        GC content track center radius for circular mode (as a
                        ratio of base radius; must be > 0).
  --gc_content_mode {deviation,percent}
                        GC content display mode: deviation (current centered
                        behavior) or percent (absolute 0-100% area track).
  --gc_content_min_percent GC_CONTENT_MIN_PERCENT
                        Minimum GC percent for percent-mode clipping/axis
                        (optional; finite number).
  --gc_content_max_percent GC_CONTENT_MAX_PERCENT
                        Maximum GC percent for percent-mode clipping/axis
                        (optional; finite number).
  --gc_content_tick_interval GC_CONTENT_TICK_INTERVAL
                        GC content percent-mode large tick interval (optional;
                        must be > 0; alias for
                        --gc_content_large_tick_interval).
  --gc_content_large_tick_interval GC_CONTENT_LARGE_TICK_INTERVAL
                        GC content percent-mode large tick interval (optional;
                        must be > 0).
  --gc_content_small_tick_interval GC_CONTENT_SMALL_TICK_INTERVAL
                        GC content percent-mode small tick interval (optional;
                        must be > 0; hidden by default).
  --gc_content_tick_font_size GC_CONTENT_TICK_FONT_SIZE
                        GC content percent-mode tick label font size in px
                        (optional; must be > 0).
  --show_gc_content_axis
                        Show GC content percent-mode axis line, ticks, and
                        labels.
  --hide_gc_content_axis
                        Hide GC content percent-mode axis line, ticks, and
                        labels.
  --show_gc_content_ticks
                        Show GC content percent-mode axis ticks and labels.
  --hide_gc_content_ticks
                        Hide GC content percent-mode axis ticks and labels.
  --gc_content_axis_labels {range,numbered}
                        GC content percent-mode axis labels: range (one
                        [min-max] label for the axis; default) or numbered (a
                        number on each large tick).
  --gc_content_style STYLE
                        Draw the GC content track as a filled area or as a
                        line. Default: area.
  --gc_content_negative_color COLOR
                        Color of the GC content track below its baseline.
                        Default: the track color.
  --gc_content_baseline VALUE
                        The value the GC content track is drawn from: auto
                        (the mean GC content; in percent mode 0, or the bottom
                        of a range above 0), mean, or a GC percent from 0 to
                        100, such as 50. Default: auto.
  --gc_skew_style STYLE
                        Draw the GC skew track as a filled area or as a line.
                        Default: area.
  --gc_skew_baseline VALUE
                        The value the GC skew track is drawn from: auto (the
                        mean GC skew), mean, or a skew value from -1 to 1,
                        such as 0. Default: auto.
  --gc_skew_width GC_SKEW_WIDTH
                        GC skew track width for circular mode (in px; must be
                        > 0).
  --gc_skew_radius GC_SKEW_RADIUS
                        GC skew track center radius for circular mode (as a
                        ratio of base radius; must be > 0).
  --legend_rows FILE    Legend row edits: a TSV with the header "key name
                        hidden position", one line per Legend row by its key;
                        name renames the row (blank: keep its name), hidden
                        true hides it, position (1, 2, ...) on every shown row
                        or on none orders the rows. A key the Legend does not
                        draw is ignored.
  --legend_box_size LEGEND_BOX_SIZE
                        Legend box size (optional; float; default: 24 (pixels,
                        96 dpi) for genomes shorter than the short/long
                        boundary (75 kb circular, 100 kb linear), 20
                        otherwise).
  --legend_font_size LEGEND_FONT_SIZE
                        Legend font size (optional; float; default: 20 (px)
                        for genomes shorter than the short/long boundary (75
                        kb circular, 100 kb linear), 16 (px) otherwise).
  --font_family FONT_FAMILY
                        Font for all diagram text: one font family name (for
                        example "DejaVu Sans"), which gets its generic family
                        appended, or a CSS font-family list. Text is measured
                        with the font file of the first family that is a
                        --font_file font, a bundled Liberation font or alias,
                        that fontconfig (fc-match) finds, or, without
                        fontconfig, that is installed in the system font
                        folders. A family found nowhere is replaced with the
                        nearest Liberation font, with a warning. A Session
                        saves the font name, not the font file (optional;
                        default: 'Liberation Sans', 'Arial', 'Helvetica',
                        'Nimbus Sans L', sans-serif; with --font_file, the
                        family of the first file).
  --font_file PATH      A TrueType or OpenType font file (.ttf, .otf, .ttc,
                        .otc) whose family the diagram text can use
                        (--font_family, or the font a Session names); every
                        face of a collection is used. Repeatable. Works with
                        --session. A Session does not store the file
                        (optional).
  --no_font_embedding   Do not embed fonts in SVG and interactive SVG output.
                        By default, each font the SVG uses that gbdraw does
                        not bundle is embedded as a subset of the characters
                        it draws (the whole font when its license forbids
                        subsetting), unless its license (OS/2 fsType) forbids
                        embedding.
  --session SESSION     Regenerate a diagram from a gbdraw Session file
                        (.gbdraw, or an older .json or .json.gz).
  --drawing ID          With --session, the drawing to render, by ID or name
                        (default: the Session's only drawing of this mode).
  --save_session        Write one GUI-loadable .gbdraw Session file for this
                        run.
  --session_output PATH
                        Write the Session file to PATH (.gbdraw; not .json or
                        .json.gz); implies --save_session.
```

<!-- END GENERATED CIRCULAR HELP -->

`--hide_scale` omits primary coordinate ticks and their labels from an
implicit Circular layout. The circular genome axis remains visible, and
GC-content and Depth axes and ticks are unaffected. User-explicit
`--circular_track_order`, `--circular_track_slot`, and
`--circular_track_table` inputs are authoritative. An enabled `ticks` slot
remains visible and causes a warning when combined with `--hide_scale`; omit or
disable that slot to hide the scale.

`--hide_definition` draws no center definition for any record, on one map or
on a Multi-Record Canvas: no name, strain, replicon, accession, length, or GC
line. The inside tracks keep no room for it (a `--center_reserved_radius` you
set still applies), and no definition-fit warning is printed. A plot title (`--plot_title_position top` or `bottom`) is still
drawn, and `--keep_full_definition_with_plot_title` has no effect. The config
key is `objects.definition.circular.show` (default `true`).

A `--circular_track_slot` takes only the parameters its renderer reads:
`features` takes `lane_direction` (alias `lanes`) and `stack_preset` (alias
`preset`); `ticks` takes `tick_label_layout` and `preset` (alias
`track_preset`); `dinucleotide_content` takes `nt` (alias `dinucleotide`) and
`legend_label` (alias `label`); `dinucleotide_skew` takes those and
`positive_color` and `negative_color` (aliases `high_color`, `low_color`);
`depth` takes `track_index` and `legend_label` (alias `label`); `sequence_conservation` takes
`track_index` and `source_index`, and keeps the `managed` and `series_key`
that saved Sessions store; `spacer` takes none. Every slot also accepts
`legend_label`, `label`, and `color`, and ignores those its renderer does not
read; saved Sessions can hold them on any row. Sessions and Python slot objects
may also carry `fileName`, which is ignored; slot text lowercases keys, so
`fileName` cannot be given there. Any other parameter is
an error that names the slot and the parameter; `anchor_slot` and `to_slot`
belong to annotation slots only.

A `ticks` slot that names no `tick_label_layout` takes it from its place in
the list: before the first `features` slot (outside the feature track) it
draws `label_out_tick_in`, labels outside their ticks; after it,
`label_in_tick_out`, as the default stacks do. The Web app orients a scale row
the same way.

The Legend lists the rows of the slots in four groups: the GC content, GC
skew and Depth rows, then the similarity-ring rows (the outermost ring first),
then the feature density rows, then the annotation rows. Within the GC, Depth,
feature density and annotation groups the slots come in the order they lie from
the outer edge: the slots `outside` the Axis, then the slots on it, then the
slots `inside`, each side in the order the slots are written. An annotation
slot with `side=overlay` is listed right after its `anchor_slot`, and the
overlays on one anchor in their written order. So a stack lists the same Legend
whatever the order of its sides in the list.

Small label defects of horizontal Circular labels, up to 100 per record
(overlaps, crossing leader lines, and inner labels over the definition text),
are first repaired by moving outer and inner labels slightly.
If labels would still overlap, or radial labels need more room than the circular
tracks leave, `gbdraw circular` draws nothing, prints settings that fit (such
as `--outer_label_y_radius_offset`, `--label_font_size`, `--labels out`,
`--label_placement radial`, or `--resolve_overlaps`), and exits with status 1. If only leader lines
cross or labels cover the definition text, it draws the figure, prints the same
settings as a warning, and exits with status 0. `gbdraw linear` stops the same
way if its labels overlap. See [Labels that do not
fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit).

For fresh Circular input, output names are derived from record IDs when
`--output` is omitted. An ID used this way must be one filename component of
at most 200 bytes in UTF-8: directory separators, absolute paths, `.` or `..`,
ASCII control characters, and Windows-reserved device, stream, or wildcard names
are rejected. Pass an
explicit `--output` path or prefix for such records.
Session replay keeps its saved prefix unless an output override is supplied.

`--one_circle` draws no region tracks, depth tracks, or conservation rings. When
the command, a typed Python request (`gbdraw.api.render_request` with
`CircularMultiRecordOptions(record_layout="one_circle")`), or a replayed Session
also names region tables
(`--annotation_table`), depth tracks (`--depth_track`), or
comparisons (`--conservation_blast`, `--conservation_sequence`,
`--conservation_genome`, `--conservation_table`), it draws the figure without
them, runs no ring search, and writes one warning for each set or file it left
out, such as `cover.depth.tsv: Depth tracks are not drawn when several records
share one circle.` A Session saved from that command keeps them.

With `--one_circle` or `--multi_record_canvas`, records are drawn in file order
unless you choose another order. `--record_order length` draws the longest
record first (its drawn length, so a record cropped with `--region` counts its
crop); records of the same length keep their file order. On the canvas, each
row then holds as many records as the default grid gives it. To set the order
yourself, repeat `--multi_record_position SELECTOR@ROW` once for every record;
on one circle, records are drawn clockwise in the order the rows and then the
options give. `--record_order length` and `--record_order reference` cannot be
combined with `--multi_record_position` or with a records table that gives any
row an `order`, `row`, or `column` value, which already give the order; a
records table without those columns lists its records in table order, and the
chosen order reorders them. Several records also need one of the two layouts,
as records drawn as separate figures have no order to change. With one record
drawn and nothing else giving the order, `--record_order length` changes
nothing, and `--record_order reference` only reverse-complements the record
when its hits say so. A Session saved from the command stores the order drawn
as record positions, and each record `--record_order reference` turned as that
record's reverse complement, so its replay and the web app draw the same figure
without the reference files or the hits table.

`--record_order reference` orders and orients the records against a reference
genome, such as the contigs of a draft assembly against a finished genome of a
related strain. Give the reference with `--order_reference FILE [FILE ...]`
(FASTA, GenBank, or DDBJ; the files are one genome, such as a chromosome and its
plasmids) and a BLAST outfmt 6/7 table of the drawn records against it with
`--order_reference_hits`; gbdraw does not run this search itself. Each record
goes to the reference record with the most aligned bases of its hits, at the
median of its hits' midpoints there, each hit weighted by its alignment length.
Records are drawn in the order of the reference records in their files, and on
each reference record in the order of those places; records without hits come
last, in file order. A record whose reverse-strand hits on its reference record
weigh more than half of its aligned bases there is drawn reverse-complemented,
and on one circle the record band writes ` (−)` after its name. A reference
record is circular unless its GenBank or DDBJ file marks it linear (a FASTA
record is circular). The hits of a record that run across the origin of a
circular reference record are read as one run, so the record is placed by the
origin, not between its hits. The table is read as a ring table is: a row names
a drawn record and a reference record by ID (the first word of a FASTA header,
or a GenBank accession.version), the drawn records are in the query column or
in the subject column of every row (the column in which drawn record IDs
appear), and positions on the drawn record are in that record's search frame
(after its crop, on its source strand); a row wholly outside its drawn record
does not count, with a warning. A record you reverse-complemented yourself (a
records table's `reverse_complement`, or a `region` ending in `:rc`) keeps that
orientation and is only placed. Rows that fail `--evalue`, `--bitscore`,
`--identity`, or `--alignment_length` do not count. A table that names a record
that is neither drawn nor in the reference, or that names drawn records in both
columns, stops the run with the names. So when the reference and the drawn
records share record IDs (`chrI` in both), give the reference records other IDs
first. A reference record ID that names two records of one reference file is
warned about, and its hits are placed on the first of them.

Circular BLAST similarity rings use one ring per `--conservation_blast` source and a shared identity gradient legend. The rings display raw HSPs rather than an inferred measure of evolutionary conservation. Without `--conservation_labels`, a ring is labelled with its table's file name without the last extension (`danio-human.tlosatx.tsv` gives `danio-human.tlosatx`), as in the web app. BLAST tables must be outfmt 6 or 7. Coordinates on the selected reference side are in the search frame of the drawn record (after its crop, on its source strand, 1-based; a row outside it is skipped with a warning) and are normalized from BLAST 1-based inclusive coordinates to drawing spans; `start > end` marks reverse orientation and is not interpreted as a circular-origin-spanning hit.

To run the searches instead, use `--losat losatn` or `--losat tlosatx` with one `--conservation_sequence` file per ring (`losatp` is not available for rings). Each comparison genome file (FASTA, GenBank, or DDBJ; all records of one file are one genome) is the LOSAT query; for a genome split over several files, such as a chromosome and its plasmids downloaded separately, give `--conservation_genome FILE [FILE ...]` once per ring instead (see below). The subject is the whole reference file: every record that has a sequence (for GFF3 input, every entry of the FASTA file), uncropped, also records that are not drawn, and with several reference files each file whole, in input order. So every ring uses the reference genome as its E-value database, selecting records, a crop, or a reverse complement does not change ring E-values, the raw-cache keys equal the web app's, and `--conservation_reference` resolves to `subject` (`query` is rejected). The search reports positions on the whole reference file; gbdraw puts each row in the search frame of the record it draws (the record after its crop, on its source strand, 1-based), the frame of every ring table, and leaves out rows of records that are not drawn or wholly outside a crop. A row that crosses the crop edge keeps its part inside the crop; only its subject positions change, so its query columns, alignment length, and identity are those of the whole HSP. `--conservation_blast` cannot be combined with `--losat`. Ring order, labels, and colors follow `--conservation_sequence` (or the `--conservation_genome` occurrences); without `--conservation_labels`, a GenBank or DDBJ ring is labelled with its DEFINITION (or organism), and a FASTA ring, or a flat file with neither field, with its file name without the last extension (`genome.v2.fasta` gives `genome.v2`); a ring of several files takes the label of its first file. `--losatn_task` applies to LOSATN. For TLOSATX, `--losat_gencode` sets the reference genetic code and `--conservation_losat_gencode` one code for all rings or one per ring; both default to 1 and are never read from `/transl_table`. `--losat_bin`, `--ncbi_blast_bin`, and `--losat_threads` choose the runtime as in Linear mode. `--losat_output_dir DIR` writes one TSV per ring with these rows and `conservation.tsv`, which `--conservation_table` accepts unchanged. A saved Session stores these rows and ring labels, so it replays without LOSAT and keeps its labels. Thresholds, ring geometry, and `--circular_track_slot` work as for precomputed rings.

A genome in several files is one ring with `--conservation_genome FILE [FILE ...]`, repeated once per ring: `--conservation_genome chromosome.gb plasmid1.gb plasmid2.gb --conservation_genome other.gb` draws two rings. The ring reads every file whole, in the given order, with the records of all files concatenated, so it is the ring of one file that holds those records. Two files of one genome must not share a record ID (`INPUT_INVALID`, `UNIQUE_IDS`). Labels, colors, `--conservation_losat_gencode`, and `--conservation_blast` files align by occurrence. `--conservation_genome` cannot be combined with `--conservation_sequence` or `--conservation_table`; in a table, list the files of one genome in its `comparison_sequence` cell, separated by `;`. `--conservation_genome ''` alone is a ring without a comparison genome (a precomputed ring with no span export).

For `interactive_svg`, add one `--conservation_sequence` value (FASTA, GenBank, or DDBJ) per `--conservation_blast` value (or one `--conservation_genome` per ring) to enable Reference span, Comparison span, and Both spans FASTA actions in the HSP popup. Without it, the reference span remains available and the comparison action explains that no comparison sequence was supplied. These actions export ungapped genomic spans. A reversed coordinate pair is sliced from the lower to the higher coordinate and reverse-complemented.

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

Coordinates are 1-based and inclusive. Separate multiple feature selectors with semicolons. Optional display columns are `label`, `lane`, `legend_label`, `stroke`, `stroke_width`, `stroke_dasharray`, `line_cap`, `fill`, `fill_opacity`, `hatch_angle`, `hatch_spacing`, `hatch_color`, `hatch_width`, `hatch_cross`, `label_color`, `label_font_size`, `label_orientation`, `label_position`, and `label_offset`. A label without `label_font_size` takes the font size of the feature labels of the same drawing (`--label_font_size`, or the automatic feature label size); in Linear that is one size for the whole diagram, set by the longest record in label scope as for feature labels. An explicit size (table column, set or slot style) wins. `label_offset` (default 4) is the gap between the painted edge of a region's mark (its stroke and a bracket's end caps included) and the painted letters of its label. A region label first stands at the middle of its region, measured along the region's segments. In Linear, `label_position` `start` puts it at the region's first base and `end` at its last base instead; Circular draws every region label at the middle. A region across the origin of a circular record runs from its segment that ends at the record's end, over the origin, into its segment that starts at 0, and then through its other segments in ascending order; its first base, last base, middle and gradient fill follow that order. Where the drawing cuts through one of the region's segments (in Linear at the ends of the bar, at a display start, or at the end of a wrapped row), a label at the middle stands at the middle of the region's longest drawn part instead. Of two equal parts it takes the part where the region starts when only the ends of the bar cut the region (the part at the bar's right end, or on the last row); otherwise the part on the earlier row, then the one further left. Where a label's letters, as drawn at its place, would cross a mark in another lane on its side (the next lane or one further on), or the letters of a label of that lane, the gap just before the lane of that mark widens by the room the label takes (its letters, and `label_offset` on each side of them: beside the painted edge of its own mark and before the painted edge of the mark it would cross), less the lanes and room already between the label's mark and that lane. The label stands beside its own mark, and the lanes between keep their spacing beside it; the slot grows by the largest room that a record, or a row of a wrapped record, takes (in Linear taller, in Circular wider). Lanes of the records and rows that need less room keep their spacing and their places beside the axis, and the rest of the room stays empty on their labels' side. A slot whose `h` (Linear) or `w` (Circular) you set with `overflow=error` or `compress` adds the room to what it needs, and that setting decides as when lanes are added. With `overflow=clip` it adds no room that would carry its lanes past that size: a gap takes the largest of its labels' rooms that still fits, and a later room that still fits is added. Every mark is drawn. The labels left without room are not drawn, nor are the labels whose letters the edge of that size would cut or whose own mark lies wholly past that size, where the clip hides it, and gbdraw warns with their count (`N region labels left out in clipped slots`). A Circular `inside` slot without `w`, or with `overflow=clip` and a `w` that reaches past the centre, adds the rooms gap by gap from its outer edge and leaves out each label's room that would carry its lanes past the centre of the circle: a gap takes the largest of its labels' rooms that still fits, and a later room that still fits is added. The labels left without room are not drawn; their marks are drawn, and gbdraw warns with their count (`N region labels left out for want of room before the centre`); see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). A `to_slot` or `cover_anchor` span (below) gets no such room: its lanes keep their spacing, and its labels can cross a mark in another lane. In Circular the gap is measured to the nearest point of the label's letters (their ink box at the label's turn) for every `label_orientation`, outward or, on an `inside` slot, inward; letters that would meet the axis circle keep the same gap beyond its stroke instead. In Circular, `label_orientation` `auto` (the default) and `arc` draw the label along its circle, centred on its place: clockwise in the upper half and anticlockwise in the lower half, so it reads upright. `tangent` draws it straight, along the circle's tangent at its place, `radial` along the radius, and `horizontal` level. A curved label longer than its circle allows (just under a whole turn, less 1 em at each end) is cut: it keeps its start followed by `…`, centred on the same place, and gbdraw warns with the count of cut region labels. A label for which not even its first letter fits before `…` is not drawn (its mark is) and takes no room between lanes, and gbdraw warns with the count of such labels (`N region labels left out: no letter fits their circles`); see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). A Circular annotation slot reserves the room its labels take on their side, `label_offset` beyond the letters included, so rings placed automatically keep that gap from the letters. Past the outermost ring the figure reaches only as far as the labels are drawn, so a long horizontal label at 3 o'clock widens the figure on that side and adds no margin above, below, or on the left. A `to_slot` or `cover_anchor` span reserves that room past the outermost slot it covers; an `overlay` slot that covers no other slot reserves none. A ring placed at an explicit `r` keeps its radius. An `inside` GC content, GC skew, depth, or conservation ring placed at `r` with an automatic width narrows to keep the gap; any other ring placed at `r` can meet the labels. Where the rings on one side of the axis cannot make the room at all, the labels on that side can meet them, without a warning (OV-1208). In Linear, the letters also keep that gap beyond them from the axis line, the next slot, or the record edge. In both modes, for a `to_slot` or `cover_anchor` span (below), the gap is measured from the span's outer edge, or from the mark's painted edge where it passes the span's edge, so the label stays outside every slot the span covers whatever its mark. In Linear, with a lane height `h` (the span's height less twice `padding_px`, divided by its lanes), the paint passes the edge when `stroke_width` is more than twice `padding_px` for a `highlight`, twice `padding_px` plus 0.16 `h` for a `band`, and `h` plus twice `padding_px` for a `bracket` or `line`; a bracket's `arrow` end cap passes it when the cap (0.35 `h`, at most 5 px) plus half of `stroke_width` times the square root of 0.5 (about 0.354 `stroke_width`) is more than 0.5 `h` plus `padding_px`. In both modes, a label whose place would cross a feature label, a leader line, or an earlier annotation label (in Linear, also the record's name or definition text) moves along its region, its centre over one of the region's marks, to the nearest clear place (in Circular, only to places whose letters stay within the room its slot reserves); when no place is clear it goes to the place with the fewest conflicts. In Circular it is drawn there, and gbdraw warns with the count of what its letters still meet (`N region label overlaps`); see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). In Linear, gbdraw then tries the empty area inside the region's filled box, moving the feature labels whose letters it meets to another row, and drawing it in front of its record's leader lines on a white box, and warns when a conflict remains; see [Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit). In Linear, a moved label's letters may hang past either end of the record bar into empty space, and the figure grows to hold them; the record names and definition text, and the other records of the same row (their bars, labels, and leader lines), stop them there.

Bind a set to a custom slot with `set_id=<set_id>`. Without custom slots, `highlight` marks are automatically drawn as an underlay behind the feature track. Other marks receive an outside/above annotation slot while the normal default tracks remain present. Mixed sets are split automatically between those placements.

`lane` is the zero-based collision-avoidance row within an annotation track. Leave it blank for deterministic automatic packing. Use `0` for the first row, `1` for the second, and so on only when a fixed row is required. Highlights always cover the full feature band, so `lane` does not apply to them.

An annotation slot with `side=overlay` is drawn on another slot instead of taking a row of its own. It takes these parameters after `set_id`:

- `anchor_slot=<slot id>` (required): the slot it is drawn on. The slot must be enabled and have a band: a `spacer` slot, a Circular `ticks` slot, and another `annotations` slot are rejected.
- `layer=underlay|foreground` (default `foreground`): an underlay needs a `z` below its anchor's, a foreground overlay a `z` above it. An underlay also paints under, and a foreground overlay over, every other slot of its own `z` that it reaches (a slot its `to_slot` span covers, or one its own `w` or `h` reaches), in whichever order the slots are written.
- `cover_anchor=true|false` (default `false`): the overlay is centred on its anchor and as wide as its own `w` (Linear: as tall as its own `h`). With `true` it takes the anchor's band instead; Linear does this only for a `features` anchor, and there the overlay follows the span rules of `to_slot` below: it adds no space, and its labels keep room beyond the feature lanes. Where that `features` slot lies on the axis (`side=overlay`, as in the default Middle layout), the labels stand below the feature lanes on either `layer`, where feature labels do not stand. An overlay on a `features` anchor with neither `cover_anchor` nor `to_slot` keeps its labels off the feature glyphs too: in Linear on the side of its marks away from the feature lanes, and below lanes that lie on the axis; in Circular outside the feature lanes, where the labels of a `cover_anchor` overlay stand.
- `to_slot=<slot id>`: the overlay spans from the anchor slot to this second slot, from the innermost edge to the outermost edge of the two slots' bands in Circular and from the top edge to the bottom edge in Linear. It covers every slot between them, and the order of the two IDs does not matter. `to_slot` follows the rules of `anchor_slot`, and the `z` rule applies to both slots. It must name a slot other than `anchor_slot`. On a record where it covers something, `cover_anchor`, `overflow`, and the slot's own `w` or `h` are not read and the span adds no space between the slots it covers; see below for a record where it covers nothing. In Linear, a span with `show_labels=true` (the default) keeps room for its labels beyond its edge, above an underlay and below a foreground overlay (the label's letters with their `label_offset` gap on both sides: about 17 px for a 10 px label for every mark; it grows with the font size, which by default is the feature label size): the next slot or the axis line on that side moves out far enough to keep that room (by up to that much; less where a gap is already there), or the record grows by up to that much when the span ends at that edge of the record. Only regions with a label need the room. Use `show_labels=false` and name the regions in a second annotation slot to avoid it. In Circular a span adds no space between the slots it covers; the other tracks without a set radius (`r=`) keep clear of its labels' room beyond the outermost slot it covers ([Labels that do not fit](./REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit)).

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

Both `--comparisons_table` and `-b/--blast` read the first 12 outfmt 6 columns and ignore extra columns. Coordinates refer to the selected and cropped record on its source strand; `--reverse_complement` and reversed regions do not change how a table is read, and a row outside the record stops the run. See [Comparison and numeric tables](REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables). A missing, unreadable, or malformed BLAST file stops the run with a non-zero exit status; `-b` no longer skips it. A table whose `qseqid` or `sseqid` names the other endpoint or another displayed record is rejected. See [Comparison and numeric tables](REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables).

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
[Figure size and PNG DPI](REFERENCE/output-formats-and-export.md#figure-size-and-png-dpi).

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

The approved pure pixel text grammar is limited to Circular `inner_gap_px`/`outer_gap_px` and Linear `height`/`spacing`; height must be positive, while gaps and spacing may be zero. It does not change Circular `r`/`w` ratio or percent semantics, numeric-only typed JSON gaps, or the existing Linear `ScalarSpec` representation. See [the approved issue #600 outcome](internal/issue-600-implementation-20260926/APPROVED_PRODUCT_DECISIONS.md#trackspixel-text-input-domain); static authority integration and runtime implementation are pending.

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
is read are in [Comparison and numeric tables](./REFERENCE/input-formats-and-tsv-schemas.md#comparison-and-numeric-tables).
Semantic SVG track hooks identify the renderer and logical slot; internal ID
spelling is deterministic but is not a cross-version selector contract.

For the exact-reference and non-interactive ambiguity behavior of
`--similarity_alignment_feature`, see [Strict Similarity Group
alignment](./REFERENCE/command-line.md#strict-similarity-group-alignment).

## Linear mode

<!-- BEGIN GENERATED LINEAR HELP -->

```text
usage: gbdraw linear [-h] [--feature_placement_table TSV]
              [--feature_override_table TSV]
              [--feature_overlap_tolerance_bp BP]
              [--record_topology {auto,linear,circular}]
              [--display_start_coordinate DISPLAY_START_COORDINATE]
              [--gbk [GBK_FILE ...]] [--gff [GFF3_FILE ...]]
              [--fasta [FASTA_FILE ...]] [--records_table TSV]
              [--multi_record_position SELECTOR@ROW] [--linear_record_gap PX]
              [--comparisons_table TSV] [-b [BLAST ...]] [--auto_orient]
              [--losat {losatn,tlosatx,losatp}]
              [--losatp_mode {similarity_groups,collinear,pairwise}]
              [--losatn_task {megablast,blastn,dc-megablast}]
              [--losat_gencode CODE [CODE ...]] [--losat_bin PATH |
              --ncbi_blast_bin PATH] [--losat_threads N] [--losatp_max_hits N]
              [--losatp_match_extent {cds,hsp}] [--losatp_max_target_seqs N]
              [--losatp_member_max_hits N] [--losat_output_dir DIR]
              [--similarity_alignment_feature ID]
              [--collinear_unit_mode {auto,cds,locus}]
              [--collinear_search_scope {adjacent,all}]
              [--collinear_infer_orthogroups {on,off}]
              [--collinear_anchor_mode {all,rbh}]
              [--collinear_merge_orientation {strand,order}]
              [--collinear_min_anchors COLLINEAR_MIN_ANCHORS]
              [--collinear_max_unit_gap COLLINEAR_MAX_UNIT_GAP]
              [--collinear_max_diagonal_drift COLLINEAR_MAX_DIAGONAL_DRIFT]
              [--collinear_max_conflicts_in_merge_gap COLLINEAR_MAX_CONFLICTS_IN_MERGE_GAP]
              [--collinear_max_paralog_links_per_orthogroup COLLINEAR_MAX_PARALOG_LINKS_PER_ORTHOGROUP]
              [--collinear_color_mode {average_identity,orientation,orientation_identity}]
              [-t TABLE] [-p PALETTE] [-d DEFAULT_COLORS] [-o OUTPUT]
              [--overwrite] [-n NT] [-w WINDOW] [-s STEP] [--separate_strands]
              [--gc | --no-gc] [--skew | --no-skew]
              [--gc_content_mode {deviation,percent}]
              [--gc_content_min_percent GC_CONTENT_MIN_PERCENT]
              [--gc_content_max_percent GC_CONTENT_MAX_PERCENT]
              [--gc_content_tick_interval GC_CONTENT_TICK_INTERVAL]
              [--gc_content_large_tick_interval GC_CONTENT_LARGE_TICK_INTERVAL]
              [--gc_content_small_tick_interval GC_CONTENT_SMALL_TICK_INTERVAL]
              [--gc_content_tick_font_size GC_CONTENT_TICK_FONT_SIZE]
              [--show_gc_content_axis] [--hide_gc_content_axis]
              [--show_gc_content_ticks] [--hide_gc_content_ticks]
              [--gc_content_axis_labels {range,numbered}]
              [--gc_content_style STYLE] [--gc_content_negative_color COLOR]
              [--gc_content_baseline VALUE] [--gc_skew_style STYLE]
              [--gc_skew_baseline VALUE] [--depth_track DEPTH [DEPTH ...]]
              [--depth_track_label LABEL [LABEL ...]]
              [--depth_track_color COLOR [COLOR ...]]
              [--depth_track_format FORMAT [FORMAT ...]]
              [--depth_track_agg AGG [AGG ...]]
              [--depth_track_style STYLE [STYLE ...]]
              [--depth_track_negative_color COLOR [COLOR ...]]
              [--depth_track_baseline VALUE [VALUE ...]]
              [--depth_track_min VALUE [VALUE ...]]
              [--depth_track_max VALUE [VALUE ...]]
              [--depth_track_unit TEXT [TEXT ...]]
              [--depth_track_height PX [PX ...]]
              [--depth_track_large_tick_interval VALUE [VALUE ...]]
              [--depth_track_small_tick_interval VALUE [VALUE ...]]
              [--depth_track_tick_font_size VALUE [VALUE ...]]
              [--feature_density_track KEY=VALUE [KEY=VALUE ...]]
              [--feature_density_table FEATURE_DENSITY_TABLE]
              [--preset {overview}] [--depth_color DEPTH_COLOR]
              [--depth_height DEPTH_HEIGHT] [--depth_window DEPTH_WINDOW]
              [--depth_step DEPTH_STEP] [--share_depth_axis]
              [--depth_min DEPTH_MIN] [--depth_max DEPTH_MAX]
              [--depth_log_scale] [--no_depth_log_scale] [--show_depth_axis]
              [--hide_depth_axis] [--show_depth_ticks] [--hide_depth_ticks]
              [--depth_axis_labels {range,numbered}]
              [--depth_large_tick_interval DEPTH_LARGE_TICK_INTERVAL]
              [--depth_small_tick_interval DEPTH_SMALL_TICK_INTERVAL]
              [--depth_tick_font_size DEPTH_TICK_FONT_SIZE] [--align_center]
              [--anchor_feature KEY=VALUE] [--keep_definition_left_aligned]
              [--evalue EVALUE] [--bitscore BITSCORE] [--identity IDENTITY]
              [--alignment_length ALIGNMENT_LENGTH] [--identity_scale MIN MAX]
              [--pairwise_match_style {ribbon,curve}] [-k FEATURES]
              [--feature_shape TYPE=SHAPE]
              [--arrow_head_length_ratio ARROW_HEAD_LENGTH_RATIO]
              [--arrow_shaft_width_ratio ARROW_SHAFT_WIDTH_RATIO]
              [--block_stroke_color BLOCK_STROKE_COLOR]
              [--block_stroke_width BLOCK_STROKE_WIDTH]
              [--axis_stroke_color AXIS_STROKE_COLOR]
              [--axis_stroke_width AXIS_STROKE_WIDTH]
              [--line_stroke_color LINE_STROKE_COLOR]
              [--line_stroke_width LINE_STROKE_WIDTH]
              [--definition_font_size DEFINITION_FONT_SIZE]
              [--definition_line_style LINE:KEY=VALUE]
              [--plot_title PLOT_TITLE]
              [--plot_title_position {center,top,bottom}]
              [--plot_title_font_size PLOT_TITLE_FONT_SIZE]
              [--record_label RECORD_LABEL]
              [--record_subtitle RECORD_SUBTITLE] [--show_replicon]
              [--hide_accession] [--hide_length]
              [--label_font_size LABEL_FONT_SIZE]
              [--label_placement {auto,above_feature}]
              [--label_rendering {auto,embedded_only,external_only}]
              [--label_line {none,under}] [--label_protection {none,halo,box}]
              [--label_rotation LABEL_ROTATION]
              [--linear_label_spacing LINEAR_LABEL_SPACING]
              [--track_layout {above,middle,below}]
              [--wrap_length AUTO|LENGTH] [--track_axis_gap AUTO|PX]
              [--linear_track_order LINEAR_TRACK_ORDER]
              [--linear_track_slot SLOT]
              [--linear_track_axis_index LINEAR_TRACK_AXIS_INDEX]
              [--ruler_on_axis] [-f FORMAT] [--figure_width LENGTH|auto]
              [--figure_height LENGTH|auto] [--dpi DPI]
              [--canvas_padding TOP,RIGHT,BOTTOM,LEFT] [-l LEGEND]
              [--show_labels [{none,all,first,orthogroup_top}]]
              [--resolve_overlaps] [--label_whitelist LABEL_WHITELIST |
              --label_blacklist LABEL_BLACKLIST]
              [--qualifier_priority FILE|TYPE=QUALIFIERS]
              [--label_table LABEL_TABLE] [--italic_gene_labels]
              [--feature_visibility_table FEATURE_TABLE]
              [--annotation_table ANNOTATION_TABLE]
              [--feature_height FEATURE_HEIGHT] [--gc_height GC_HEIGHT]
              [--comparison_height COMPARISON_HEIGHT] [--hide_scale]
              [--scale_style {bar,ruler}]
              [--scale_stroke_color SCALE_STROKE_COLOR]
              [--scale_stroke_width SCALE_STROKE_WIDTH]
              [--scale_font_size SCALE_FONT_SIZE]
              [--ruler_label_font_size RULER_LABEL_FONT_SIZE]
              [--ruler_label_color RULER_LABEL_COLOR]
              [--scale_interval SCALE_INTERVAL] [--legend_rows FILE]
              [--legend_box_size LEGEND_BOX_SIZE]
              [--legend_font_size LEGEND_FONT_SIZE]
              [--font_family FONT_FAMILY] [--font_file PATH]
              [--no_font_embedding] [--normalize_length] [--region REGION]
              [--record_id RECORD_ID]
              [--reverse_complement REVERSE_COMPLEMENT] [--session SESSION]
              [--drawing ID] [--save_session] [--session_output PATH]

Generate plot in PNG/PDF/SVG/PS/EPS.

options:
  -h, --help            show this help message and exit
  --feature_placement_table TSV
                        Feature placements: record, feature_selector,
                        placement, and optional level columns.
  --feature_override_table TSV
                        Per-feature edits: record, feature_selector, and
                        feature_visibility, label_visibility, or label_text
                        columns.
  --feature_overlap_tolerance_bp BP
                        Non-negative permitted feature overlap in base pairs
                        (default: 0).
  --record_topology {auto,linear,circular}
                        Topology override for exactly one direct-input record
                        (default: auto).
  --display_start_coordinate DISPLAY_START_COORDINATE
                        1-based source coordinate at the display start;
                        requires one complete circular record.
  --gbk [GBK_FILE ...]  GenBank, DDBJ, or EMBL flat file, plain or
                        gzip-compressed
  --gff [GFF3_FILE ...]
                        GFF3 file, plain or gzip-compressed (instead of --gbk;
                        requires --fasta)
  --fasta [FASTA_FILE ...]
                        FASTA file, plain or gzip-compressed: with --gff, its
                        sequences; alone (instead of --gbk), each nucleotide
                        entry is a record without features
  --records_table TSV   TSV manifest for row-based input records and
                        per-record options.
  --multi_record_position SELECTOR@ROW
                        Place a record in a Linear row; repeat once for every
                        loaded record.
  --linear_record_gap PX
                        Gap in pixels between records in the same Linear row.
                        A gap you set is kept, and a row it does not fit is
                        refused (default: 24 px, narrowed in a row whose gaps
                        would take more than 25% of its width).
  --comparisons_table TSV
                        TSV manifest with blast, query, and subject columns.
  -b, --blast [BLAST ...]
                        input BLAST result file in tab-separated format
                        (-outfmt 6 or 7) (optional)
  --auto_orient         Reverse-complement a record when its reverse-strand
                        nucleotide hits against the row above, as that row is
                        drawn, weigh more than half of its hits (sum of
                        alignment lengths, after the match thresholds). Reads
                        -b/--blast, --comparisons_table, and losatn/tlosatx
                        results, not protein comparisons; --reverse_complement
                        1 keeps its record reversed (default: off).
  --losat {losatn,tlosatx,losatp}
                        Run a LOSAT comparison between the records: losatn
                        compares the nucleotide sequences (LOSAT blastn),
                        tlosatx compares their translations (LOSAT tblastx),
                        and losatp compares the CDS proteins (LOSAT blastp).
                        Records in adjacent rows are compared unless
                        --comparisons_table lists source=losat rows. Cannot be
                        combined with -b/--blast (default: no LOSAT
                        comparison).
  --losatp_mode {similarity_groups,collinear,pairwise}
                        LOSATP display with --losat losatp: similarity_groups
                        (Similarity groups across all records), collinear
                        (Collinear blocks), or pairwise (links between records
                        in adjacent rows, or the pairs that the source=losat
                        rows of --comparisons_table list) (default: pairwise
                        with --comparisons_table, else similarity_groups).
  --losatn_task {megablast,blastn,dc-megablast}
                        Nucleotide search task with --losat losatn (default:
                        megablast): megablast for closely related genomes,
                        dc-megablast for cross-species sequences, or blastn
                        for a more sensitive search. If no match is found, try
                        --losat tlosatx to compare translations. A native
                        runtime that does not support the task stops before
                        searching.
  --losat_gencode CODE [CODE ...]
                        TLOSATX genetic code with --losat tlosatx: one for
                        every record or one per record input; the records
                        table losat_gencode column sets it per row. LOSAT
                        reads the NCBI tables 1–6, 9–16, 21–33 (default: the
                        runtime default, 1).
  --losat_bin PATH      Native LOSAT executable for --losat (default:
                        automatic runtime resolution).
  --ncbi_blast_bin PATH
                        NCBI BLAST+ executable of the selected --losat program
                        (blastn, tblastx, or blastp) (default: automatic
                        runtime resolution).
  --losat_threads N     Threads passed to each LOSAT or NCBI BLAST+ job
                        (default: runtime default).
  --losatp_max_hits N   Maximum distinct subject proteins per query protein in
                        --losatp_mode pairwise links (default: 5).
  --losatp_match_extent {cds,hsp}
                        Match extent of --losatp_mode pairwise links: cds
                        draws each link over both whole CDSs; hsp runs the
                        search for every HSP (local alignment) of a protein
                        pair and draws each over the CDS bases of its aligned
                        residues (default: cds).
  --losatp_max_target_seqs N
                        LOSATP -max_target_seqs per query; 'none' for no cap
                        (default: none). In a within-record search the
                        protein's hit to itself takes one of these slots.
  --losatp_member_max_hits N
                        Maximum distinct subject proteins, not counting the
                        protein itself, kept per query protein in each
                        directed record-pair search for Similarity group and
                        Collinear membership; 'none' for no cap (default:
                        none).
  --losat_output_dir DIR
                        Write the raw LOSAT evidence to DIR; requires --losat.
                        LOSATN and TLOSATX: one TSV per compared record pair
                        and comparisons.tsv, which --comparisons_table accepts
                        unchanged. LOSATP: losatp.raw.tsv with user-visible
                        protein IDs.
  --similarity_alignment_feature ID
                        Align linear records using this exact feature SVG hash
                        or protein ID; Similarity Group IDs are not accepted.
                        Requires --losat losatp with --losatp_mode
                        similarity_groups.
  --collinear_unit_mode {auto,cds,locus}
                        Units that order Collinear anchors: auto (the CDSs
                        that share a locus ID form one unit; any other CDS is
                        a unit of its own), cds (one unit per CDS), or locus
                        (one unit per locus ID; every CDS needs one) (default:
                        auto).
  --collinear_search_scope {adjacent,all}
                        Record pairs whose protein searches supply Collinear
                        similarity-group evidence: adjacent (records in
                        neighboring rows) or all (every record pair). It
                        changes the group evidence only, never the blocks,
                        which always connect adjacent rows, so it has an
                        effect only with --collinear_infer_orthogroups on
                        (default: adjacent).
  --collinear_infer_orthogroups {on,off}
                        Add within-record protein searches and group proteins,
                        paralogs included, into Similarity groups before
                        Collinear blocks are built (default: off).
  --collinear_anchor_mode {all,rbh}
                        Between-record hits that become Collinear anchors: rbh
                        (reciprocal best hits; with
                        --collinear_infer_orthogroups on, the links of the
                        Similarity groups) or all (every hit that passes the
                        filters) (default: rbh).
  --collinear_merge_orientation {strand,order}
                        How neighboring anchors of a Collinear block must
                        agree: strand (the anchor strands follow the block
                        orientation and the gene order) or order (the gene
                        order only) (default: strand).
  --collinear_min_anchors COLLINEAR_MIN_ANCHORS
                        Minimum anchors/genes required for a rendered
                        Collinear block; 1 allows singleton links (default:
                        1).
  --collinear_max_unit_gap COLLINEAR_MAX_UNIT_GAP
                        Maximum number of units (see --collinear_unit_mode)
                        between two neighboring anchors of a Collinear block,
                        on both records; 0 joins adjacent units only. With
                        --collinear_max_diagonal_drift 0, a gap is bridged
                        only when both records skip the same number of units
                        (default: 0).
  --collinear_max_diagonal_drift COLLINEAR_MAX_DIAGONAL_DRIFT
                        Maximum difference between the unit gaps on the two
                        records for two neighboring anchors of a Collinear
                        block. It needs --collinear_max_unit_gap 1 or more; a
                        value above that gap acts as the gap (default: 0).
  --collinear_max_conflicts_in_merge_gap COLLINEAR_MAX_CONFLICTS_IN_MERGE_GAP
                        Maximum other anchors that may lie strictly inside the
                        gap between two neighboring anchors of a Collinear
                        block, on both records; those anchors stay in blocks
                        of their own. It needs --collinear_max_unit_gap 1 or
                        more (default: 1).
  --collinear_max_paralog_links_per_orthogroup COLLINEAR_MAX_PARALOG_LINKS_PER_ORTHOGROUP
                        Maximum paralog links kept for each Similarity group,
                        in --losatp_mode similarity_groups and with
                        --collinear_infer_orthogroups on; it does not change
                        Collinear blocks (default: 2).
  --collinear_color_mode {average_identity,orientation,orientation_identity}
                        Collinear ribbon color mode: average_identity,
                        orientation, or orientation_identity (default:
                        orientation).
  -t, --table TABLE     Color chosen features using a TSV file or a built-in
                        table (builtin:cog, builtin:phrog, builtin:plastid,
                        builtin:mitochondrion). No header needed. Columns:
                        feature_type, qualifier_key, value (case-insensitive
                        regex), color, optional caption for the legend.
                        Example:
                        CDS<TAB>product<TAB>polymerase<TAB>red<TAB>Polymerase
  -p, --palette PALETTE
                        Palette name (default: default)
  -d, --default_colors DEFAULT_COLORS
                        Set the default color of feature types, overriding the
                        palette for types you list. Use a TSV file with no
                        header and columns: feature_type, color. Example:
                        CDS<TAB>#d3d3d3
  -o, --output OUTPUT   output file prefix (default: out)
  --overwrite           Replace existing output files (default: refuse to
                        overwrite).
  -n, --nt NT           dinucleotide skew: two letters from A, C, G, T, and U;
                        case-insensitive, U counts as T (default: GC).
  -w, --window WINDOW   window size (optional; default: 1kb for genomes < 1Mb,
                        10kb for genomes <10Mb, 100kb for genomes <100Mb, 1Mb
                        for genomes >=100Mb, and at most a tenth of the drawn
                        length)
  -s, --step STEP       step size (optional; default: 100 bp for genomes <
                        1Mb, 1kb for genomes <10Mb, 10kb for genomes <100Mb,
                        100kb for genomes >=100Mb, and at most a tenth of the
                        Auto window)
  --separate_strands    separate forward and reverse strands (default: False).
                        Features of undefined strands are shown on the forward
                        strand.
  --gc                  Show the GC content track. Not drawn by default in
                        linear mode, except with --preset overview.
  --no-gc               Hide the GC content track.
  --skew                Show the GC skew track. Not drawn by default in linear
                        mode.
  --no-skew             Hide the GC skew track.
  --gc_content_mode {deviation,percent}
                        GC content display mode: deviation (current centered
                        behavior) or percent (absolute 0-100% area track).
  --gc_content_min_percent GC_CONTENT_MIN_PERCENT
                        Minimum GC percent for percent-mode clipping/axis
                        (optional; finite number).
  --gc_content_max_percent GC_CONTENT_MAX_PERCENT
                        Maximum GC percent for percent-mode clipping/axis
                        (optional; finite number).
  --gc_content_tick_interval GC_CONTENT_TICK_INTERVAL
                        GC content percent-mode large tick interval (optional;
                        must be > 0; alias for
                        --gc_content_large_tick_interval).
  --gc_content_large_tick_interval GC_CONTENT_LARGE_TICK_INTERVAL
                        GC content percent-mode large tick interval (optional;
                        must be > 0).
  --gc_content_small_tick_interval GC_CONTENT_SMALL_TICK_INTERVAL
                        GC content percent-mode small tick interval (optional;
                        must be > 0; hidden by default).
  --gc_content_tick_font_size GC_CONTENT_TICK_FONT_SIZE
                        GC content percent-mode tick label font size in px
                        (optional; must be > 0).
  --show_gc_content_axis
                        Show GC content percent-mode axis line, ticks, and
                        labels.
  --hide_gc_content_axis
                        Hide GC content percent-mode axis line, ticks, and
                        labels.
  --show_gc_content_ticks
                        Show GC content percent-mode axis ticks and labels.
  --hide_gc_content_ticks
                        Hide GC content percent-mode axis ticks and labels.
  --gc_content_axis_labels {range,numbered}
                        GC content percent-mode axis labels: range (one
                        [min-max] label for the axis; default) or numbered (a
                        number on each large tick).
  --gc_content_style STYLE
                        Draw the GC content track as a filled area or as a
                        line. Default: area.
  --gc_content_negative_color COLOR
                        Color of the GC content track below its baseline.
                        Default: the track color.
  --gc_content_baseline VALUE
                        The value the GC content track is drawn from: auto
                        (the mean GC content; in percent mode 0, or the bottom
                        of a range above 0), mean, or a GC percent from 0 to
                        100, such as 50. Default: auto.
  --gc_skew_style STYLE
                        Draw the GC skew track as a filled area or as a line.
                        Default: area.
  --gc_skew_baseline VALUE
                        The value the GC skew track is drawn from: auto (the
                        mean GC skew), mean, or a skew value from -1 to 1,
                        such as 0. Default: auto.
  --depth_track DEPTH [DEPTH ...]
                        Repeatable numeric series (depth) track. Provide one
                        file for all records or one file per input record. A
                        file may be samtools depth output, a bedGraph, a BED
                        file (each row adds its score, or 1, to the bases it
                        covers), or position-value rows, optionally
                        gzip-compressed; values may be negative.
                        --depth_track_format names the form when its columns
                        do not.
  --depth_track_label LABEL [LABEL ...]
                        Depth track label(s). Provide one label or one per
                        --depth_track.
  --depth_track_color COLOR [COLOR ...]
                        Depth track fill color(s). Provide one color or one
                        per --depth_track.
  --depth_track_format FORMAT [FORMAT ...]
                        How each depth track file is read: auto, samtools,
                        bedgraph, bed, or position_value. auto reads a file
                        named .bed or .bed.gz as bed and any other by its
                        columns, so a three-column BED file named otherwise
                        reads as samtools depth unless bed is given. samtools
                        reads the first sample of a file of several. Default:
                        auto. Provide one value or one per --depth_track.
  --depth_track_agg AGG [AGG ...]
                        The value of each window: mean, max (the largest base
                        value), or sum. Default: mean. Provide one value or
                        one per --depth_track.
  --depth_track_style STYLE [STYLE ...]
                        Draw each depth track as a filled area or as a line.
                        Default: area. Provide one value or one per
                        --depth_track.
  --depth_track_negative_color COLOR [COLOR ...]
                        Color of each depth track below its baseline. Default:
                        the track color. Provide one value or one per
                        --depth_track.
  --depth_track_baseline VALUE [VALUE ...]
                        The value each depth track is drawn from: auto (0, or
                        the bottom of the range when the range lies wholly
                        above or below 0), mean, or a number. Default: auto.
                        Provide one value or one per --depth_track.
  --depth_track_min VALUE [VALUE ...]
                        Bottom of each depth track's value range: a number, or
                        auto for its own smallest value; - for --depth_min.
                        Default: --depth_min. Provide one value or one per
                        --depth_track.
  --depth_track_max VALUE [VALUE ...]
                        Top of each depth track's value range: a number, or
                        auto for its own largest value; - for --depth_max.
                        Default: --depth_max. Provide one value or one per
                        --depth_track.
  --depth_track_unit TEXT [TEXT ...]
                        Text after the axis numbers of a depth track; "" for
                        none. Default: x. Provide one value or one per
                        --depth_track.
  --depth_track_height PX [PX ...]
                        Linear depth track height(s) in px. Provide one value
                        or one per --depth_track.
  --depth_track_large_tick_interval VALUE [VALUE ...]
                        Depth track large tick interval(s). Provide one value
                        or one per --depth_track.
  --depth_track_small_tick_interval VALUE [VALUE ...]
                        Depth track small tick interval(s). Provide one value
                        or one per --depth_track.
  --depth_track_tick_font_size VALUE [VALUE ...]
                        Depth track tick font size(s) in px. Provide one value
                        or one per --depth_track.
  --feature_density_track KEY=VALUE [KEY=VALUE ...]
                        A feature density track, as key=value words: id=<name>
                        type=<feature type, or * for every type>
                        [qualifier=<name> [value=<regex>]] [min_length=<bp>]
                        [max_length=<bp>] [metric=count|coverage]
                        [style=heatmap|histogram] [window=<bp>] [step=<bp>]
                        [color=<color>] [caption=<text>] [empty=draw|omit].
                        count: the features in each window; coverage: the
                        percentage of each window the features cover.
                        empty=omit leaves the track out of a figure in which
                        no feature of the drawn records matches it (default:
                        draw, an empty track). Window and step default to
                        --window and --step, else to the automatic window and
                        step of the longest record in the figure (with
                        --one_circle, of all the bases the circle draws).
                        Repeat the option for more tracks.
  --feature_density_table FEATURE_DENSITY_TABLE
                        Path to a TSV file of feature density tracks: a header
                        line naming the columns (id, type, qualifier, value,
                        min_length, max_length, metric, style, window, step,
                        color, caption, empty) and one track per line
                        (optional)
  --preset {overview}   overview: a whole-genome overview of each record: the
                        scale, a gene density track, a repeat_region coverage
                        track (left out of a figure whose records have no
                        repeat_region), and GC content in percent at half
                        width; no features, no labels, no GC skew. An option
                        you give wins over the value the preset sets. The
                        preset writes the track stack, so it cannot be
                        combined with the options that list or size its tracks
                        (optional)
  --depth_color DEPTH_COLOR
                        Depth track fill color (optional; default: #4A90E2).
  --depth_height DEPTH_HEIGHT
                        Depth track height for linear mode (in px; must be >
                        0).
  --depth_window DEPTH_WINDOW
                        Depth aggregation window size. Defaults to one tenth
                        of the GC/skew window, with a 100 bp minimum.
  --depth_step DEPTH_STEP
                        Depth aggregation step size. Defaults to one tenth of
                        the GC/skew step.
  --share_depth_axis    Use one depth y-axis scale across records.
  --depth_min DEPTH_MIN
                        Minimum depth for clipping/normalization (optional;
                        may be negative, except with --depth_log_scale).
  --depth_max DEPTH_MAX
                        Maximum depth for clipping/normalization (optional;
                        may be negative, except with --depth_log_scale).
  --depth_log_scale     Render depth coverage on a log10 scale (IGV-style).
  --no_depth_log_scale  Render depth coverage on a linear scale.
  --show_depth_axis     Show depth coverage axis line, ticks, and labels.
  --hide_depth_axis     Hide depth coverage axis line, ticks, and labels.
  --show_depth_ticks    Show depth coverage axis ticks and labels.
  --hide_depth_ticks    Hide depth coverage axis ticks and labels.
  --depth_axis_labels {range,numbered}
                        Depth coverage axis labels: range (one [min-max] label
                        for the axis; default) or numbered (a number on each
                        large tick).
  --depth_large_tick_interval DEPTH_LARGE_TICK_INTERVAL
                        Depth coverage large tick interval in x coverage units
                        (optional; must be > 0).
  --depth_small_tick_interval DEPTH_SMALL_TICK_INTERVAL
                        Depth coverage small tick interval in x coverage units
                        (optional; must be > 0; hidden by default).
  --depth_tick_font_size DEPTH_TICK_FONT_SIZE
                        Depth coverage tick label font size in px (optional;
                        must be > 0).
  --align_center        Align genomes to the center (default: False).
  --anchor_feature KEY=VALUE
                        Align the records at the start as drawn (its 5' base
                        when it reads rightward, else its 3' base) of the
                        feature this exact selector names in each record, for
                        example gene=dnaA or locus_tag=b0001 (the
                        feature_selector form of the placement and override
                        tables). A complete circular record is rotated so that
                        the feature starts at its left end, replacing its
                        display start; a linear or cropped record moves
                        sideways to that place (to the first record's feature
                        when none is rotated). A record without the feature
                        keeps its place and start and is reported. Wins over
                        --align_center for the records it moves (default:
                        off).
  --keep_definition_left_aligned
                        Keep linear record definitions in the left column. In
                        a multi-record row, a label or subtitle that no record
                        of the row contradicts becomes a row definition drawn
                        once beside the row, and text that varies within the
                        row stays above its own record; this flag aligns those
                        row definitions in a shared left column. By default,
                        definitions are centered within a shared column width
                        and follow their row offset (default: False).
  --evalue EVALUE       evalue threshold (default=1e-2)
  --bitscore BITSCORE   bitscore threshold (default=50)
  --identity IDENTITY   identity threshold (default=0)
  --alignment_length ALIGNMENT_LENGTH
                        minimum BLAST alignment length threshold (default=0)
  --identity_scale MIN MAX
                        Fix the identity colour scale of the pairwise matches
                        and their Legend to MIN..MAX percent (0 <= MIN < MAX
                        <= 100), so figures with different --identity
                        thresholds share one scale (default: from --identity
                        to 100).
  --pairwise_match_style {ribbon,curve}
                        Pairwise comparison link style: ribbon keeps straight
                        filled ribbons; curve draws curved filled ribbons that
                        preserve alignment spans.
  -k, --features FEATURES
                        Comma-separated list of feature keys to draw (default:
                        CDS,rRNA,tRNA,tmRNA,ncRNA,misc_RNA,repeat_region)
  --feature_shape TYPE=SHAPE
                        Feature rendering override (repeatable): TYPE=SHAPE
                        where SHAPE is arrow, rectangle, or underlay.
  --arrow_head_length_ratio ARROW_HEAD_LENGTH_RATIO
                        Arrow head length divided by full feature thickness:
                        auto or a positive finite number (default: auto).
  --arrow_shaft_width_ratio ARROW_SHAFT_WIDTH_RATIO
                        Arrow shaft thickness divided by full head thickness:
                        a finite number in (0, 1] (default: 1.0).
  --block_stroke_color BLOCK_STROKE_COLOR
                        Block stroke color (str; default: "gray")
  --block_stroke_width BLOCK_STROKE_WIDTH
                        Block stroke width (optional; float; default: 2 px for
                        genomes shorter than the short/long boundary (75 kb
                        circular, 100 kb linear), 0 px otherwise)
  --axis_stroke_color AXIS_STROKE_COLOR
                        Axis stroke color (str; default: auto: "lightgray", or
                        "dimgray" with --ruler_on_axis)
  --axis_stroke_width AXIS_STROKE_WIDTH
                        Axis stroke width (optional; float; default: 5 px for
                        genomes < 100 kb, 2 px for genomes >= 100 kb)
  --line_stroke_color LINE_STROKE_COLOR
                        Line stroke color (optional; str; default:
                        "lightgray")
  --line_stroke_width LINE_STROKE_WIDTH
                        Line stroke width (optional; float; default: 5 px for
                        genomes < 100 kb, 1 px for genomes >= 100 kb)
  --definition_font_size DEFINITION_FONT_SIZE
                        Definition font size (optional; float; default: 24 px
                        for genomes < 100 kb, 10 px for genomes >= 100 kb)
  --definition_line_style LINE:KEY=VALUE
                        Definition line style override (repeatable):
                        LINE:weight=bold,color=#000000,size=12. Lines:
                        name/species/record_label, subtitle/record_subtitle,
                        replicon, accession, length/coordinates.
  --plot_title PLOT_TITLE
                        Shared plot title text (optional).
  --plot_title_position {center,top,bottom}
                        Shared plot title position ("center", "top", "bottom";
                        default: "bottom").
  --plot_title_font_size PLOT_TITLE_FONT_SIZE
                        Shared plot title font size in px (optional; float;
                        default: 32).
  --record_label RECORD_LABEL
                        Optional top record-label line (for example
                        organism/strain; repeatable; order matches input
                        records)
  --record_subtitle RECORD_SUBTITLE
                        Optional second record-label line (repeatable; order
                        matches input records)
  --show_replicon       Show one automatic name per record, using chromosome,
                        plasmid, then organelle source qualifiers in that
                        order. Explicit subtitles are independent (default:
                        False).
  --hide_accession      Hide accession labels in linear record-label blocks
                        (default: False).
  --hide_length         Hide length/coordinate labels in linear record-label
                        blocks (default: False).
  --label_font_size LABEL_FONT_SIZE
                        Label font size (optional; default: 24 px for genomes
                        < 100 kb, 5 px for genomes >= 100 kb)
  --label_placement {auto,above_feature}
                        Linear label placement mode ("auto" or
                        "above_feature"; default: "auto"). "above_feature"
                        draws each label over its own feature (below
                        negative-strand features when --separate_strands is
                        used): a horizontal label starts one row off its
                        feature with a leader, as in "auto"; a turned label
                        (--label_rotation) sits on its feature.
  --label_rendering {auto,embedded_only,external_only}
                        Label rendering policy: "auto" embeds fitting labels
                        and routes others externally; "embedded_only" drops
                        external labels; "external_only" forces labels outside
                        feature bodies. Cannot be combined with
                        --label_placement above_feature except as "auto".
                        Default: "auto".
  --label_line {none,under}
                        Line under each horizontal feature label with a
                        leader: "under" draws one that continues the leader (a
                        turned label gets none); "none" draws none. Default:
                        "under".
  --label_protection {none,halo,box}
                        What keeps a leader passing behind a feature label off
                        its letters: "halo" (a white outline of the letters),
                        "box" (a white box), or "none". Default: "box".
  --label_rotation LABEL_ROTATION
                        Linear label rotation in degrees (optional; float;
                        default: 0). In above_feature mode, rotated labels
                        start from the feature midpoint.
  --linear_label_spacing LINEAR_LABEL_SPACING
                        Linear label-to-label vertical spacing in px
                        (optional; float; must be > 0).
  --track_layout {above,middle,below}
                        Linear track layout mode ("above", "middle", or
                        "below"; default: "middle", or "above" when
                        --wrap_length cuts a record).
  --wrap_length AUTO|LENGTH
                        Draw each record over several rows of this length: a
                        length in bp with an optional unit (for example 50000,
                        50kb, 0.5Mb), or "auto" (at most 50 kb per row, by the
                        longest record). With no record longer than one row,
                        the option has no effect. Default: no wrapping.
  --track_axis_gap AUTO|PX
                        Gap between axis and nearest feature edge in pixels
                        for above/below layouts. Use 'auto' to derive it from
                        feature height.
  --linear_track_order LINEAR_TRACK_ORDER
                        Linear custom track shortcut order, for example
                        features,depth,gc_content,gc_skew.
  --linear_track_slot SLOT
                        Linear custom track slot:
                        <slot_id>:<renderer>@key=value,key=value. Repeat to
                        add slots. The annotations renderer requires set_id
                        from --annotation_table; overlay annotations also
                        require anchor_slot and layer.
  --linear_track_axis_index LINEAR_TRACK_AXIS_INDEX
                        Axis boundary index for linear custom track slots.
  --ruler_on_axis       Use each record axis as the ruler in linear mode.
                        Effective only with a visible scale, --scale_style
                        ruler, and --track_layout above|below.
  -f, --format FORMAT   Output file formats, comma-separated: svg,
                        interactive_svg, png, pdf, eps, ps (default: svg).
                        PNG, PDF, EPS, and PS require CairoSVG; install with:
                        pip install "gbdraw[export]"
  --figure_width LENGTH|auto
                        Width of the whole figure, legend and title included,
                        with a unit: mm, cm, in, or px (for example 180mm).
                        The map is fitted (Linear sequence width or Circular
                        radius changes). Line widths, Linear text, and set
                        font sizes keep their size. In Circular, unless set,
                        feature labels (>= 75 kb) are 8 px, center text
                        shrinks to avoid tracks, and GC content or depth axis
                        numbers scale (5 to 8 px). Default: auto.
  --figure_height LENGTH|auto
                        Height of the whole figure, legend and title included,
                        with a unit: mm, cm, in, or px (for example 180mm).
                        The map is fitted (Linear sequence width or Circular
                        radius changes). Line widths, Linear text, and set
                        font sizes keep their size. In Circular, unless set,
                        feature labels (>= 75 kb) are 8 px, center text
                        shrinks to avoid tracks, and GC content or depth axis
                        numbers scale (5 to 8 px). Default: auto.
  --dpi DPI             PNG resolution in pixels per inch (positive integer;
                        default: 300, or with --session the PNG DPI the
                        Session saved; 96 draws one pixel per SVG pixel). PNG
                        only. The PNG also states it in its pHYs chunk.
  --canvas_padding TOP,RIGHT,BOTTOM,LEFT
                        Room around the figure, outside its edge padding, in
                        px: TOP,RIGHT,BOTTOM,LEFT (for example 0,40,0,0). With
                        --figure_width or --figure_height the figure fits
                        inside the requested size with the padding. Default:
                        0,0,0,0.
  -l, --legend LEGEND   Legend position (default: "right"; "right", "left",
                        "top", "bottom", "none")
  --show_labels [{none,all,first,orthogroup_top}]
                        Show labels: no argument or 'all' (all records),
                        'first' (first record only), 'orthogroup_top' (topmost
                        record containing each gbdraw similarity group),
                        'none' (no labels). Default: 'none'
  --resolve_overlaps    Resolve overlaps (experimental; default: False).
  --label_whitelist LABEL_WHITELIST
                        Keep labels only for features matching a TSV file;
                        pass --labels (circular) or --show_labels (linear) to
                        turn labels on. Mutually exclusive with
                        --label_blacklist. Columns (no header): feature_type,
                        qualifier, keyword (case-insensitive regex; use ^name$
                        for an exact match). Example:
                        CDS<TAB>gene<TAB>^(dnaA|recA)$
  --label_blacklist LABEL_BLACKLIST
                        Hide labels that contain any of these comma-separated
                        keywords (case-insensitive; not a file). None are
                        hidden by default. Mutually exclusive with
                        --label_whitelist. Example: --label_blacklist
                        "hypothetical,putative,unknown"
  --qualifier_priority FILE|TYPE=QUALIFIERS
                        Choose which qualifier gives each feature label, such
                        as gene names instead of product names; the first
                        qualifier present wins (by default, CDS uses product
                        before gene). Give a rule such as CDS=gene,product and
                        repeat the option for more feature types. Or give a
                        TSV file with no header and columns: feature_type,
                        priorities (comma-separated). A file and a rule cannot
                        be combined.
  --label_table LABEL_TABLE
                        Replace drawn label text with a TSV file (no header
                        needed). Columns: record_id, feature_type, qualifier,
                        value (case-insensitive regex), label_text. Use * for
                        any record or feature type; use qualifier label to
                        match current text. Example:
                        *<TAB>*<TAB>label<TAB>^hypothetical protein$<TAB>HP
  --italic_gene_labels  Draw each feature label that the qualifier priority
                        names from the gene qualifier in italics, also when
                        --label_table replaces its text; other labels stay
                        upright (default: off).
  --feature_visibility_table FEATURE_TABLE
                        Show or hide features with a TSV file (no header).
                        Columns: record_id, feature_type, qualifier, value
                        (case-insensitive regex), action (show draws, off
                        hides; exclude_matching leaves them drawn and out of
                        the protein search of gbdraw linear --losat losatp).
                        Use * for any record or feature type. Example:
                        *<TAB>CDS<TAB>product<TAB>transposase<TAB>off
  --annotation_table, --annotation-table ANNOTATION_TABLE
                        Mark genome regions as a band, bracket, line, or
                        highlight using a TSV file with a header line.
                        Required columns: set_id, id, mark, plus start and end
                        (1-based) or feature_selector; with two or more
                        records, each row also needs record (a record ID or
                        #1, #2, ...). Example (one record): header
                        set_id<TAB>id<TAB>mark<TAB>start<TAB>end<TAB>label and
                        row
                        regions<TAB>r1<TAB>band<TAB>1000<TAB>5000<TAB>Region 1
  --feature_height FEATURE_HEIGHT
                        Feature vertical width (optional; float; default: 80
                        (pixels, 96 dpi) for genomes < 100 kb, 20 for genomes
                        >= 100 kb)
  --gc_height GC_HEIGHT
                        GC content/skew vertical width (optional; float;
                        default: 20 (pixels, 96 dpi))
  --comparison_height COMPARISON_HEIGHT
                        Comparison block height (optional; float; optional;
                        default: 60 (pixels, 96 dpi))
  --hide_scale          Hide the coordinate scale while retaining each record
                        axis (default: False).
  --scale_style {bar,ruler}
                        Style for the length scale ("bar", "ruler"; default:
                        "bar", or "ruler" when --wrap_length cuts a record)
  --scale_stroke_color SCALE_STROKE_COLOR
                        Scale bar/ruler stroke color (optional; str; default:
                        "black")
  --scale_stroke_width SCALE_STROKE_WIDTH
                        Scale bar/ruler stroke width (optional; float;
                        default: 3 (px))
  --scale_font_size SCALE_FONT_SIZE
                        Scale bar/ruler font size (optional; float; default:
                        24 (px) for genomes < 100 kb, 16 (px) for genomes >=
                        100 kb).
  --ruler_label_font_size RULER_LABEL_FONT_SIZE
                        Ruler label font size in px (optional; float).
                        Overrides --scale_font_size when both are set.
  --ruler_label_color RULER_LABEL_COLOR
                        Ruler label color (optional; str; default follows axis
                        color when --ruler_on_axis is active, otherwise
                        black).
  --scale_interval SCALE_INTERVAL
                        Manual tick interval for "ruler" scale style (a length
                        in bp with an optional unit, for example 5000 or 5kb;
                        must be > 0). Overrides automatic calculation;
                        optional
  --legend_rows FILE    Legend row edits: a TSV with the header "key name
                        hidden position", one line per Legend row by its key;
                        name renames the row (blank: keep its name), hidden
                        true hides it, position (1, 2, ...) on every shown row
                        or on none orders the rows. A key the Legend does not
                        draw is ignored.
  --legend_box_size LEGEND_BOX_SIZE
                        Legend box size (optional; float; default: 24 (pixels,
                        96 dpi) for genomes shorter than the short/long
                        boundary (75 kb circular, 100 kb linear), 20
                        otherwise).
  --legend_font_size LEGEND_FONT_SIZE
                        Legend font size (optional; float; default: 20 (px)
                        for genomes shorter than the short/long boundary (75
                        kb circular, 100 kb linear), 16 (px) otherwise).
  --font_family FONT_FAMILY
                        Font for all diagram text: one font family name (for
                        example "DejaVu Sans"), which gets its generic family
                        appended, or a CSS font-family list. Text is measured
                        with the font file of the first family that is a
                        --font_file font, a bundled Liberation font or alias,
                        that fontconfig (fc-match) finds, or, without
                        fontconfig, that is installed in the system font
                        folders. A family found nowhere is replaced with the
                        nearest Liberation font, with a warning. A Session
                        saves the font name, not the font file (optional;
                        default: 'Liberation Sans', 'Arial', 'Helvetica',
                        'Nimbus Sans L', sans-serif; with --font_file, the
                        family of the first file).
  --font_file PATH      A TrueType or OpenType font file (.ttf, .otf, .ttc,
                        .otc) whose family the diagram text can use
                        (--font_family, or the font a Session names); every
                        face of a collection is used. Repeatable. Works with
                        --session. A Session does not store the file
                        (optional).
  --no_font_embedding   Do not embed fonts in SVG and interactive SVG output.
                        By default, each font the SVG uses that gbdraw does
                        not bundle is embedded as a subset of the characters
                        it draws (the whole font when its license forbids
                        subsetting), unless its license (OS/2 fsType) forbids
                        embedding.
  --normalize_length    Normalize record length (experimental; default:
                        False).
  --region REGION       Crop a region (repeatable). Format:
                        record_id:start-end[:origin][:rc],
                        #index:start-end[:origin][:rc], or
                        file:record_selector:start-end[:origin][:rc].
                        Coordinates are 1-based inclusive. A start greater
                        than the end without :origin is the reversed span;
                        with :origin it is a window across the origin of a
                        circular record, from start through the origin to end.
                        For multiple records without selectors, provide one
                        spec per record in input order (file order, then
                        record order within each file). Repeat --region for
                        one record to draw several windows of it side by side
                        in one row; windows may overlap.
  --record_id RECORD_ID
                        Select a record by ID or #index per input file
                        (repeatable; order matches input files). Use an empty
                        value to skip selection for a file.
  --reverse_complement REVERSE_COMPLEMENT
                        Reverse complement record per input file (repeatable;
                        order matches input files). Accepted values: 1/0,
                        true/false, yes/no.
  --session SESSION     Regenerate a diagram from a gbdraw Session file
                        (.gbdraw, or an older .json or .json.gz).
  --drawing ID          With --session, the drawing to render, by ID or name
                        (default: the Session's only drawing of this mode).
  --save_session        Write one GUI-loadable .gbdraw Session file for this
                        run.
  --session_output PATH
                        Write the Session file to PATH (.gbdraw; not .json or
                        .json.gz); implies --save_session.
```

<!-- END GENERATED LINEAR HELP -->

`--hide_scale` omits the bottom bar or ruler and suppresses ruler ticks and
coordinate labels on record axes without removing those axes or reserving a
blank scale band. `--ruler_on_axis` is ignored with a warning when the scale is
hidden. GC-content and Depth axes remain independent, as does the definition
line controlled by `--hide_length`.

`--resolve_overlaps` assigns overlapping genomic features to additional lanes.
Linear layout measures those lanes and their labels per record, then repacks
non-overlay tracks around the resulting occupied band.

For a feature `--linear_track_slot`, `h` is a minimum reserved height. The
effective reservation is the larger of the measured feature-and-label band and
the configured value; use `--feature_height` to change feature glyph thickness.
Feature-slot `spacing` is the clearance to the adjacent track farther from the
axis. With `h` omitted, the measured reservation and resulting track positions
are record-specific.

For a Depth slot, `track_index` is the zero-based non-negative integer identity
of a logical `--depth_track` series. Negative, fractional, nonnumeric, and
globally out-of-range values are rejected. Slot order changes placement, not
source binding. When a custom stack is active, enabled Depth slots are
authoritative for the legend: entries follow the slots' Legend order (the
rows `above` the Axis, then on it, then `below`, as in Circular), `legend_label`
overrides the series title, and series without an enabled slot are omitted.

A `--linear_track_slot` takes only the parameters its renderer reads:
`dinucleotide_content` takes `nt` (alias `dinucleotide`) and `legend_label`
(alias `label`); `dinucleotide_skew` takes those and `positive_color` and
`negative_color` (aliases `high_color`, `low_color`); `depth` takes
`track_index` and `legend_label` (alias `label`); `features` and `spacer` take
none. Every slot also accepts `legend_label`, `label`, and `color`, and ignores
those its renderer does not read; saved Sessions can hold them on any row.
Sessions and Python slot objects may also carry `fileName`, which is ignored;
slot text lowercases keys, so `fileName` cannot be given there. Any other parameter is an error that names the slot and the parameter;
`anchor_slot` and `to_slot` belong to annotation slots only. Each enabled content and skew slot
draws its own legend rows, named by its `legend_label` or else by its
dinucleotide (for example `AT content`), as in Circular. The Legend lists the
content rows, then the Depth rows, then the skew rows, then the feature density
rows, then the annotation rows; within each, the slots `above` the Axis come
first, then the slots on it, then the slots `below`, each side in the order the
slots are written, and an annotation slot with `side=overlay` right after its
`anchor_slot`.

An overlay annotation's `anchor_slot` and `to_slot` must each resolve to an
enabled drawable, non-annotation slot in the complete stack. Unknown IDs,
non-drawing slots, and annotation-to-annotation anchor chains are rejected.
See [Region annotations](#region-annotations) for the overlay parameters.

`--comparison_height` sets the minimum clear corridor between neighboring
records. Comparison endpoints follow the painted feature lanes and other tracks,
with a 4 px clearance. Feature labels reserve row space but do not shorten the
links. Taller occupancy moves record axes apart; other row or definition
constraints can make the corridor larger than the configured minimum.

When a logical depth track has no file for one displayed record, keep that
record's position with `''`, `-`, `none`, or `null`. The group must still
contain at least one file. For example, these two logical tracks cover one
record each:

```bash
gbdraw linear \
  --gbk record-a.gb record-b.gb \
  --depth_track record-a.depth.tsv '' \
  --depth_track '' record-b.depth.tsv \
  -o sparse-depth \
  -f svg
```

The placeholder is a missing value, not a zero-coverage table. gbdraw omits
the Depth group and quantitative axis for that record while preserving the
logical index used by labels, colors, shared axes, and custom track slots. In
Linear mode the missing cell reserves no vertical geometry, so later numeric
tracks compact without renumbering the logical series. An `overlay` annotation
slot anchored on that empty Depth slot draws nothing on that record, nor does a
`to_slot` span between two such empty Depth slots. A `to_slot` span with one
end on it keeps to its other slot and is drawn there as the span anchored on
that slot (see [Region annotations](#region-annotations)).

`gbdraw linear --losat {losatn,tlosatx,losatp}` runs the comparison before
drawing: LOSATN (`blastn`) and TLOSATX (`tblastx`) compare the records in
adjacent rows, or the `source=losat` rows of `--comparisons_table`; LOSATP
(`blastp`) compares CDS proteins. `--losatn_task` selects the LOSATN task and
`--losat_gencode` (or the records table `losat_gencode` column) sets the
TLOSATX genetic codes. A native runtime that does not list the requested
LOSATN task (released LOSAT 0.1.0 has no `dc-megablast`) stops before
searching. `--losat_output_dir DIR` writes one raw TSV per compared record pair
and a `comparisons.tsv` that `--comparisons_table` accepts unchanged.

gbdraw uses a native LOSAT executable when one is available. The PyPI package
does not bundle native LOSAT: install the pinned release with
`gbdraw setup-losat`, or place `losat` on `PATH`. The resolution order is in
[Command-line reference](./REFERENCE/command-line.md). If no native LOSAT
executable is available, install NCBI BLAST+ and make the program executable
(`blastn`, `tblastx`, or `blastp`) available on `PATH`, or pass it explicitly
with `--ncbi_blast_bin`. You can force a native LOSAT executable on any
platform with `--losat_bin`. NCBI BLAST+ fallback produces compatible outfmt 6
comparisons, but its hit set is not guaranteed to be identical to LOSAT.

## Render mode

<!-- BEGIN GENERATED RENDER HELP -->

```text
usage: gbdraw render [-h] --session FILE [--drawing ID [ID ...]]
                     [--list_drawings] [-o OUTPUT] [-f FORMAT] [--overwrite]
                     [--save_session | --session_output PATH] [--dpi DPI]
                     [--font_file PATH] [--no_font_embedding]

Render the drawings of a plain or gzip-compressed gbdraw Session file. Without
--drawing, every drawing with a committed render is rendered and the others
are skipped with a notice.

options:
  -h, --help            show this help message and exit
  --session FILE        The gbdraw Session file (.gbdraw, or an older .json or
                        .json.gz).
  --drawing ID [ID ...]
                        Render only these drawings, by ID or name; repeatable.
                        Naming a drawing without a committed render is an
                        error.
  --list_drawings       Print one tab-separated line per drawing (ID, mode,
                        name, and yes or no for a committed render) and exit.
  -o, --output OUTPUT   Output path prefix (default: each drawing's saved
                        prefix). With several drawings, each name ends in
                        _<ID>.
  -f, --format FORMAT   Output file formats, comma-separated: svg,
                        interactive_svg, png, pdf, eps, ps (default: the saved
                        formats). PNG, PDF, EPS, and PS require CairoSVG;
                        install with: pip install "gbdraw[export]"
  --overwrite           Replace existing output files (default: refuse to
                        overwrite).
  --save_session        Write the Session again with the rendered drawings
                        replaced, next to the diagrams; several drawings need
                        -o.
  --session_output PATH
                        Write the Session again with the rendered drawings
                        replaced to PATH (.gbdraw; not .json or .json.gz).
  --dpi DPI             PNG resolution in pixels per inch (positive integer;
                        default: 300, or with --session the PNG DPI the
                        Session saved; 96 draws one pixel per SVG pixel). PNG
                        only. The PNG also states it in its pHYs chunk.
  --font_file PATH      A TrueType or OpenType font file (.ttf, .otf, .ttc,
                        .otc) whose family the diagram text can use
                        (--font_family, or the font a Session names); every
                        face of a collection is used. Repeatable. Works with
                        --session. A Session does not store the file
                        (optional).
  --no_font_embedding   Do not embed fonts in SVG and interactive SVG output.
                        By default, each font the SVG uses that gbdraw does
                        not bundle is embedded as a subset of the characters
                        it draws (the whole font when its license forbids
                        subsetting), unless its license (OS/2 fsType) forbids
                        embedding.
```

<!-- END GENERATED RENDER HELP -->

`gbdraw render` renders the drawings of a saved Session. Drawing selection,
output names, and the Session re-save are described in
[Sessions and output](./REFERENCE/command-line.md#sessions-and-output).

## Locate mode

<!-- BEGIN GENERATED LOCATE HELP -->

```text
usage: gbdraw locate [-h] [--reference_gbk GBK] [--reference_gff GFF]
                     [--reference_fasta FASTA] [--reference_record ID]
                     [--reference_region START-END[:origin][:rc]]
                     [--targets GBK [GBK ...]] [--target_gffs GFF [GFF ...]]
                     [--target_fastas FASTA [FASTA ...]] [-o PREFIX]
                     [--overwrite] [--losat {tlosatn,losatn}]
                     [--losat_bin PATH] [--ncbi_blast_bin PATH]
                     [--losat_threads N] [--evalue EVALUE]
                     [--bitscore BITSCORE] [--identity IDENTITY]
                     [--alignment_length ALIGNMENT_LENGTH]
                     [--losat_output_dir DIR] [--flank BP]
                     [--merge_distance BP] [--max_windows N]

Find where the genes of a reference span lie in other genomes and write the
windows to draw: PREFIX.records.tsv and PREFIX.comparisons.tsv for gbdraw
linear, and PREFIX.plan.json.

options:
  -h, --help            show this help message and exit
  -o, --output PREFIX   Output prefix (default: locate).
  --overwrite           Replace existing output files (default: refuse).

reference:
  --reference_gbk GBK   Reference GenBank file.
  --reference_gff GFF   Reference GFF3 file (requires --reference_fasta).
  --reference_fasta FASTA
                        Reference FASTA file.
  --reference_record ID
                        The reference record (record ID or #index); required
                        when the reference file holds several records.
  --reference_region START-END[:origin][:rc]
                        One reference window, 1-based and inclusive; repeat it
                        once per window, in column order. :origin marks a
                        window across the origin of a circular record, :rc
                        draws it reversed (default: the whole record).

targets:
  --targets GBK [GBK ...]
                        Target GenBank files, one genome each.
  --target_gffs GFF [GFF ...]
                        Target GFF3 files (with --target_fastas).
  --target_fastas FASTA [FASTA ...]
                        Target FASTA files.

search:
  --losat {tlosatn,losatn}
                        tlosatn searches each gene's protein (tblastn); losatn
                        its nucleotide sequence (blastn) (default: tlosatn).
  --losat_bin PATH      Native LOSAT executable (default: automatic runtime
                        resolution).
  --ncbi_blast_bin PATH
                        NCBI BLAST+ executable of the --losat program (tblastn
                        or blastn) (default: automatic runtime resolution).
  --losat_threads N     Threads passed to each search (default: runtime
                        default).
  --evalue EVALUE       Maximum e-value (default: 0.01).
  --bitscore BITSCORE   Minimum bitscore (default: 50).
  --identity IDENTITY   Minimum identity percentage (default: 0).
  --alignment_length ALIGNMENT_LENGTH
                        Minimum alignment length (default: 0).
  --losat_output_dir DIR
                        Write the raw rows of each target File to DIR.

windows:
  --flank BP            Bases kept on each side of the genes (default: 1000).
  --merge_distance BP   Hits of one record at most this many bases apart are
                        one window (default: 10000).
  --max_windows N       Most windows selected per File (default: 8).
```

<!-- END GENERATED LOCATE HELP -->

`gbdraw locate` finds where the genes of a reference span lie in other genomes
and writes the windows to draw them, for review and editing before
`gbdraw linear` draws them:

```bash
gbdraw locate --reference_gbk FZB42.gbff --reference_record NC_009725.2 \
  --reference_region 373165-373839 --reference_region 1911335-1989004 \
  --targets CBMB205.gbff SK19.001.gbff -o fengycin
gbdraw linear --records_table fengycin.records.tsv \
  --comparisons_table fengycin.comparisons.tsv \
  --losat losatp -o fengycin
```

- The reference is the record of `--reference_gbk` (or `--reference_gff` with
  `--reference_fasta`) that `--reference_record` names; it is required when the
  file holds several records. Each `--reference_region` is one window, in
  column order; without it the whole record is the reference. A window across
  the origin of a circular record ends in `:origin`, as in the records table.
- The CDS that lie wholly inside a window are the queries. A CDS cut by a
  window edge is not searched, and the report names it.
- Each target file is one genome, and every record of it is searched:
  `--targets` (GenBank), or `--target_gffs` with `--target_fastas`, or
  `--target_fastas` alone (without annotation, a window may cut a gene).
- `--losat tlosatn` (the default) searches the protein of each gene in the
  six-frame translation of every record (tblastn); `--losat losatn` searches
  its nucleotide sequence (blastn, close relatives only). The thresholds start
  at the `gbdraw linear` defaults. tblastn needs a LOSAT that has it: the
  native LOSAT that `gbdraw setup-losat` installs has none, so pass a newer
  LOSAT with `--losat_bin`, NCBI BLAST+ `tblastn` with `--ncbi_blast_bin`, or
  choose `--losat losatn`; gbdraw never searches with blastn instead.
- A window holds the matching genes whole and `--flank` bases on each side, or
  runs to the end of the record when less remains. Hits of one record at most
  `--merge_distance` bases apart are one window; farther apart they are two
  windows of that record. A window is reverse-complemented when most of its
  genes lie on the opposite strand. A window is selected when it adds genes
  the windows selected before it do not cover (at least 5 % of the genes of
  its reference window, and at least two genes, or all of them in a smaller
  window), at most `--max_windows` per file; the others are listed in the
  plan as candidates.

Outputs (an existing file stops the command unless `--overwrite` is given):

| File | Contents |
| --- | --- |
| `PREFIX.records.tsv` | A [records table](#--records_table): row 1 holds the reference windows, and each target file with a window has one further row, one table row per selected window. The rows of one record share a `record_group` value such as `1:NC_009725.2`; a window that covers a whole record leaves `region` empty. The first window of each row is labelled with its file name. |
| `PREFIX.comparisons.tsv` | A [comparisons table](#--comparisons_table) of `source=losat` rows: the windows of adjacent rows that share a reference gene. A window of a record drawn in several windows is named by the record and its span, such as `NC_009725.2:1911335-1989004`. |
| `PREFIX.plan.json` | The whole plan: the reference genes, the selected windows and the candidates with their genes, gene coverage per file, the threshold tally, warnings, the options and the runtime. |
| `DIR/N.FILE.PROGRAM.tsv` | With `--losat_output_dir DIR`: the raw outfmt 6 rows of the search of target file `N`, with its record IDs. |

The report on standard error lists, for each target file, its windows in
drawing order (record, span, `(−)` when reversed, genes, and `contig start` or
`contig end` where a window reaches the end of a record), the genes found in
part or not at all, and warnings. The command exits with status 1 and an
`ERROR:` line for an unknown reference record, a window outside the record, two
overlapping windows, a window without a whole CDS, a target that is the
reference file, a LOSAT without tblastn, `--ncbi_blast_bin` together with
`--losat_bin`, and when no target file has a window. A file without a window,
more windows than `--max_windows`, a target without annotation, and genes
found in part or not at all are `WARNING:` lines with exit status 0.

## Related documentation

- [Quickstart](./QUICKSTART.md)
- [Recipes](./RECIPES.md)
- [Tutorials](./TUTORIALS/README.md)
- [LOSATP modes and comparison semantics](./REFERENCE/comparison-programs-thresholds-and-results.md)
- [Similarity group Tutorial](./TUTORIALS/compare-proteins-losatp.md#on-the-command-line)
- [Collinear block Tutorial](./TUTORIALS/compare-proteins-losatp-collinear.md#on-the-command-line)
- [Input formats and TSV schemas](./REFERENCE/input-formats-and-tsv-schemas.md)

[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | **CLI Reference (generated)** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)
