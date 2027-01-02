[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)

# `gbdraw render` options

This page lists `gbdraw render --help` options and defaults for rendering the
drawings of a saved Session. See [Generated option
inventory](../CLI_Reference.md) for the main command, other commands, and notes
for Circular and Linear modes.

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
[Sessions and output](../REFERENCE/command-line.md#sessions-and-output).

[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](../REFERENCE/README.md) | [Command semantics](../REFERENCE/command-line.md) | [Generated option inventory](../CLI_Reference.md) | [FAQ](../FAQ.md) | [Gallery](../GALLERY.md) | [About](../ABOUT.md)
