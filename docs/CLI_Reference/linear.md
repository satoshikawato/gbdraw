[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)

# `gbdraw linear` options

This page lists `gbdraw linear --help` options and defaults, followed by
Linear-mode notes. See [Generated option inventory](../CLI_Reference.md) for
the main command, other commands, and notes for both diagram modes
(`--overwrite`, boolean spellings, `--label_blacklist`); also see [Feature
rendering and TSV manifest inputs](./feature-rendering-and-tsv-manifests.md).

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
See [Region annotations](./feature-rendering-and-tsv-manifests.md#region-annotations) for the overlay parameters.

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
that slot (see [Region annotations](./feature-rendering-and-tsv-manifests.md#region-annotations)).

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
[Command-line reference](../REFERENCE/command-line.md). If no native LOSAT
executable is available, install NCBI BLAST+ and make the program executable
(`blastn`, `tblastx`, or `blastp`) available on `PATH`, or pass it explicitly
with `--ncbi_blast_bin`. You can force a native LOSAT executable on any
platform with `--losat_bin`. NCBI BLAST+ fallback produces compatible outfmt 6
comparisons, but its hit set is not guaranteed to be identical to LOSAT.

[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)
