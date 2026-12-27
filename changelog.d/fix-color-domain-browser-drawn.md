- Fixed: A Default colors `rgb()` or `hsl()` value that no output draws, such as
  `hsl(0, 0, 50)` without `%` signs, is now rejected with its line in the Web app and
  with its feature type in the CLI, instead of drawing the inherited color. The Web
  app and the CLI read the spaces around a Default colors value alike, so a value
  with a U+FEFF around it is rejected on both.
- Fixed: In the Legend popup, picking black, or another translucent color, for a row
  drawn in a translucent color now changes the row; before, the pick was taken as the
  color the row already had.
- Fixed: A Default colors `rgb()` or `rgba()` value that only the PNG and PDF export
  read as written, such as `rgb(50%, 128, 128)` or `rgb(128., 128, 128)`, now draws
  in the SVG and in the Web app: gbdraw writes it as the same color in a form a
  browser draws too. The same holds for a Specific-colors color without captions, a
  depth track color, a configuration color (from a config file or a config
  override), and the default colors of the Python API. In the Web app, a live
  edit to such a color draws at once, and a feature in such a color keeps it when
  another color is edited. A Session saved with a figure drawn in such a color by an
  older gbdraw now shows that color when loaded in the Web app, without Generate,
  also when the stored color has spaces or a line break around or inside it.
- Fixed: PNG, PDF, EPS, and PS export draw `hsl()` and `hsla()` colors, the
  `rgb(1 2 3 / 50%)` syntax, and the alpha of `#RGBA` and `#RRGGBBAA` colors as the
  SVG does; before, `hsl()` drew black, the alpha was dropped, and the
  `rgb(1 2 3 / 50%)` syntax stopped the export.
- Fixed: With a comparison (`-b`, a comparisons table, or a search), a Default colors
  value other than a color name or a hex code, such as `rgb(128, 128, 128)` or
  `transparent` for `CDS`, now draws; before, the CLI stopped with "Unknown color
  name".
- Fixed: A Default colors table given to the Python API now takes a color name for a
  comparison gradient color, such as `pairwise_match_min` `red`, as a `-d` file does;
  before, the render stopped with "Invalid color 'red'".
- Fixed: A Default colors `rgb()` value written with the digits of a script other
  than ASCII, such as Arabic-Indic, Garay or Kawi, is now read alike by the Web app
  and by the CLI on every supported Python version; before, the Web app refused such
  a value, while whether the CLI took it depended on the Unicode version of its Python.
- Fixed: A feature type listed on more than one row of a Default colors file or of a
  Python API Default colors table now takes its last row that has a color in every
  mode, as in the Web app. Before, a file used with a comparison (`-b`, a
  comparisons table, or a search) drew every repeated type in its first row's color,
  and a later row with an invalid color was not rejected; without a comparison, the
  GC content and GC skew tracks drew the first `gc_content`, `skew_high`, or
  `skew_low` row, so such figures change too.
- Fixed: The Web app loads a Session whose figure has a no-break space in a text,
  such as a label, also when Load updates the figure or the Session is of an older
  format; before, Load stopped with "The diagram engine returned malformed SVG
  content."
- Fixed: A Legend row color or a stroke color with spaces around it in a hand-edited
  Session is read alike by the Web app and Python: Load keeps a Legend row color with
  `U+0085` or `U+001C` to `U+001F` around it, and a stroke color such as `none` with a
  `U+0085` around it draws no stroke; before, the Web app dropped both.
- Fixed: The CLI draws a hand-edited older Session whose feature type color or
  Specific colors color has a `U+FEFF` character around it, as the Web app draws it;
  before, the CLI stopped with "Invalid color". The CLI also reads an empty or false
  color in such a Session as the Web app does: a feature type keeps its palette color,
  and a Specific colors rule draws black; before, the CLI stopped or drew no rule.
- Fixed: The Web app reads a Specific colors file, and the Specific colors table a
  Session stores, as the CLI does: a color with `U+0085` or `U+001C` to `U+001F`
  around it is taken, and a color with a `U+FEFF` character around it is refused, as
  the CLI always refused it; before, the Web app refused the first (a Session that
  stored it stopped at Load) and took the second.
- Fixed: The Web app ends a Specific colors line at a carriage return, as the CLI
  does, skips a line of spaces such as `U+0085`, and reads a line that starts with
  `#` after such spaces as a comment; before, it read such a file differently from
  the CLI or refused it.
- Fixed: Web Generate of an older Session whose feature type color has a line break
  inside it now refuses that color, as the CLI and the live preview do; before, it
  drew the color before the line break and read the text after it as another row. A
  rule color made only of spaces such as `U+0085` now draws no rule, as in the CLI;
  before, Generate stopped.
