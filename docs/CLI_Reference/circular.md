[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)

# `gbdraw circular` options

This page lists `gbdraw circular --help` options and defaults, followed by
Circular-mode notes. See [Generated option inventory](../CLI_Reference.md) for
the main command, other commands, and notes for both diagram modes
(`--overwrite`, boolean spellings, `--label_blacklist`); also see [Feature
rendering and TSV manifest inputs](./feature-rendering-and-tsv-manifests.md).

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
fit](../REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#labels-that-do-not-fit).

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

[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)
