[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | [Command semantics](./REFERENCE/command-line.md) | **Generated option inventory** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)

# Generated command-line option inventory

Look up exact flag names, accepted values, and defaults before writing a gbdraw
command. This index links to the command pages for drawing circular and linear
genome diagrams, rendering saved Sessions, and finding the genes of a reference
span in other genomes.

The main command block below and the option lists on the `gbdraw circular`,
`gbdraw linear`, `gbdraw render`, and `gbdraw locate` pages mirror the current
`--help` output from `python -m gbdraw.cli`. The surrounding notes here and on
those pages are written by hand, as is a fifth page, "Feature rendering and TSV
manifest inputs", which holds options and table files for `circular` and
`linear`. For command behavior, input boundaries, and error semantics, use the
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

<!-- BEGIN GENERATED MAIN HELP -->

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
  gbdraw linear --gbk input1.gb input2.gb --losat losatp --losatp_mode pairwise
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
  --losat losatp       Run a LOSATP protein comparison for linear diagrams
  --losatp_mode {similarity_groups,collinear,pairwise}  LOSATP display (default: similarity_groups)
  --losat_threads N    Pass thread count to each LOSAT job

Additional Information:
  - For full documentation, visit: https://github.com/satoshikawato/gbdraw/
  - For ready command recipes (tables, labels, comparisons), visit: https://github.com/satoshikawato/gbdraw/blob/main/docs/RECIPES.md
  - For issues and source code, visit the GitHub repository: https://github.com/satoshikawato/gbdraw/
  - For support, contact: kawato[at]kaiyodai.ac.jp
```

<!-- END GENERATED MAIN HELP -->

`gbdraw gui` starts a local HTTP server at `http://localhost:24372`, or on a free port when another program uses that one, and opens the web UI in your browser. Streamlit is not required.

`gbdraw circular` and `gbdraw linear` print, on standard error, an `INFO:` summary of each drawn record and comparison table after the figure is written. A record with no feature to draw, or a comparison table whose rows the thresholds all leave out, adds a `WARNING:` line; the figure is still written and the exit status is 0. A file with no record stops the run with an `ERROR:` line and exit status 1. See [Input summary](REFERENCE/command-line.md#input-summary).

## Circular mode

[`gbdraw circular` options](./CLI_Reference/circular.md) lists every `--help`
option and default, followed by Circular-mode notes.

## Linear mode

[`gbdraw linear` options](./CLI_Reference/linear.md) lists every `--help`
option and default, followed by Linear-mode notes.

## Render mode

[`gbdraw render` options](./CLI_Reference/render.md) lists every `--help`
option and default for rendering the drawings of a saved Session.

## Locate mode

[`gbdraw locate` options](./CLI_Reference/locate.md) lists every `--help`
option and default, plus notes on finding reference spans and writing windows.

## Feature rendering and TSV manifest inputs

[Feature rendering](./CLI_Reference/feature-rendering-and-tsv-manifests.md#feature-rendering)
(`--feature_shape`, arrow head and shaft, underlays; Circular and Linear) and
these TSV manifest subsections are on [Feature rendering and TSV manifest
inputs](./CLI_Reference/feature-rendering-and-tsv-manifests.md):

- [Region annotations](./CLI_Reference/feature-rendering-and-tsv-manifests.md#region-annotations)
  (Circular and Linear)
- [`--records_table`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--records_table)
  (Circular and Linear)
- [`--comparisons_table`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--comparisons_table)
  (Linear)
- [`--conservation_table`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--conservation_table)
  (Circular)
- [`--feature_density_table`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--feature_density_table)
  (Circular and Linear)
- [`--legend_rows`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--legend_rows)
  (Circular and Linear)
- [Similarity-ring colors and legend](./CLI_Reference/feature-rendering-and-tsv-manifests.md#similarity-ring-colors-and-legend)
  (Circular)
- [`--circular_track_table`](./CLI_Reference/feature-rendering-and-tsv-manifests.md#--circular_track_table)
  (Circular)

## Related documentation

- [Quickstart](./QUICKSTART.md)
- [Recipes](./RECIPES.md)
- [Tutorials](./TUTORIALS/README.md)
- [LOSATP modes and comparison semantics](./REFERENCE/comparison-programs-thresholds-and-results.md)
- [Similarity group Tutorial](./TUTORIALS/compare-proteins-losatp.md#on-the-command-line)
- [Collinear block Tutorial](./TUTORIALS/compare-proteins-losatp-collinear.md#on-the-command-line)
- [Input formats and TSV schemas](./REFERENCE/input-formats-and-tsv-schemas.md)

[Documentation home](./DOCS.md) | [Tutorials](./TUTORIALS/README.md) | [Technical documentation](./REFERENCE/README.md) | **CLI Reference (generated)** | [FAQ](./FAQ.md) | [Gallery](./GALLERY.md) | [About](./ABOUT.md)
