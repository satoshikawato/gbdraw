- Fixed: The Web app reads the lines of a Default colors, Qualifier priority, Label
  whitelist, Feature visibility, Label override, or annotation table as the CLI reads
  them: a line can end with a lone carriage return, a line of only spaces or byte order
  marks is blank, and byte order marks at the start of the file are dropped. Before, such
  a file drew differently in the Web app, or stopped there, while the CLI drew it.
- Fixed: In a Default colors table loaded in the Web app, a line without a tab keeps the
  palette color and a type that starts with `[` is read as a type, as in the CLI; before,
  the first stopped the import and the second was skipped.
- Fixed: The CLI reads a type, qualifier, or value cell of a Default colors, Specific
  colors, Qualifier priority, Label whitelist, Feature visibility, Label override, or
  annotation table without the spaces and byte order marks around it, as the Web app
  does; before, such a rule matched no feature in the CLI. The CLI also skips a
  `feature_type<TAB>qualifier_key<TAB>value` header line in a Specific colors table, as
  the Web app does.
- Fixed: An error in a Feature visibility, Label override, or Label whitelist table names
  the line of the file in the CLI, counting comment and blank lines; before, it counted
  only the rows.
- Fixed: The CLI reads a cell `NA`, `None`, `null`, `nan`, or `N/A` of a Default colors
  or Qualifier priority table as text, as the Web app does: the color `None` is the color
  none, the color `NA` stops with the line of the file, and such a type or priority is
  read as written. Before, the CLI read these cells as empty: it kept the palette color,
  read the type `NA` as `nan`, or stopped on a priority `NA`.
- Fixed: The Web app stops, naming the line, on a Qualifier priority row with an empty
  type or priorities cell and on a Label whitelist row with an empty type or qualifier
  cell, as the CLI stops; before, the Web app read such a row. An empty keyword cell of a
  Label whitelist is still the pattern that matches every value.
- Fixed: The Web app leaves out a Label whitelist row whose type or qualifier holds only
  spaces or byte order marks, as the CLI does; before, the Web app listed such a row,
  which matched no feature.
- Fixed: The CLI reads an annotation table that is empty or holds only comments and blank
  lines as no annotations, as the Web app does; before, the CLI stopped on missing
  columns.
- Fixed: In the Default colors table of a Session 31-39, a line that starts with `[` is
  read and repaired as any other row by the CLI and the Web app; before, Web Load
  skipped it while the CLI read it without the repair.
