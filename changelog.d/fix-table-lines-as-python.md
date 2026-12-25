- Fixed: The CLI and the Web app read the lines of a Default colors, Qualifier priority,
  Label whitelist, Feature visibility, Label override, or annotation table alike: a line
  can end with a lone carriage return, a line of only spaces or byte order marks is blank,
  a line of byte order marks and then `#` is a comment, and byte order marks at the start
  of the file or around an annotation header cell are dropped. Before, such a file drew
  differently in the Web app or stopped there, and the CLI stopped on a line of only byte
  order marks, on a comment after a byte order mark, and on an annotation header cell
  that ends with one. The CLI reads the lines of a Feature density table by the same rule.
- Fixed: In a Default colors table loaded in the Web app, a line without a tab keeps the
  palette color and a type that starts with `[` is read as a type, as in the CLI; before,
  the first stopped the import and the second was skipped. A row whose type starts with
  `[` and whose color is not a color now stops the import, naming the line, as in the CLI.
- Fixed: The CLI reads a type, qualifier, or value cell of a Default colors, Specific
  colors, Qualifier priority, Label whitelist, Feature visibility, Label override, or
  annotation table without the spaces and byte order marks around it, as the Web app
  does; before, such a rule matched no feature in the CLI. The CLI also skips a
  `feature_type<TAB>qualifier_key<TAB>value` header line in a Specific colors table, as
  the Web app does.
- Changed: The CLI stops, naming the line, on a type, qualifier, or value cell of a
  Specific colors table, a record, type, qualifier, or value cell of a Feature visibility
  or Label override table, or a set id of an annotation table that holds only spaces or
  byte order marks, as the Web app stops; before, the CLI read such a cell as written. To
  match a value of spaces, write the regex `[ ]` or `\x20`.
- Fixed: An error in a Default colors, Feature visibility, Label override, or Label
  whitelist table names the line of the file in the CLI, counting comment and blank lines; before, it counted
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
- Fixed: The Web app stops, naming the line, on a Default colors row whose type is empty
  or holds only spaces or byte order marks and whose color is not a color, as the CLI
  stops; before, the Web app skipped such a row.
- Fixed: The Web app leaves out a Label whitelist row whose type or qualifier holds only
  spaces or byte order marks, as the CLI does; before, the Web app listed such a row,
  which matched no feature.
- Fixed: The CLI reads an annotation table that is empty or holds only comments and blank
  lines as no annotations, as the Web app does; before, the CLI stopped on missing
  columns.
- Fixed: In the Default colors table of a Session 31-39, a line that starts with `[` is
  read and repaired as any other row by the CLI and the Web app; before, Web Load
  skipped it while the CLI read it without the repair.
- Fixed: A Label whitelist file whose keyword is a regular expression the CLI cannot read
  is refused when you load it in the Web app, naming its line, as the CLI refuses it.
  Before, the Web app took the file and only Generate failed.
- Fixed: A Specific colors table whose value is a regular expression the CLI cannot read
  is refused naming the line of the file, in the CLI and when you load it in the Web app.
  Before, the CLI stopped with a Python traceback (`re.error`; `re.PatternError` from
  Python 3.13), and the Web app's refusal named no line. The Python API now raises
  `ParseError`, a `GbdrawError`, where it raised `re.error`.
- Fixed: When a Label whitelist row in the Web app has an empty type or qualifier, an
  error in a later row names the same row at Generate as in the editor, the row the
  table shows; before, Generate counted only the complete rows.
- Fixed: In the Web app, an error in a Label override file's regular expression names the
  line of the file, as the CLI does; before, it counted only the rows.
- Fixed: The Feature visibility rule editor checks a value the CLI cannot read as a
  regular expression also while no feature is loaded; before, only Generate refused it.
- Fixed: A Label whitelist row you type or edit in the Web app is checked as the CLI reads
  it, and an error names its row at once; a row whose type starts with `#` is a comment,
  as Generate reads it. Before, no error showed until Generate failed.
- Fixed: In the Web app, a Feature visibility rule whose record ID starts with `#`, or a
  Specific colors rule whose type starts with `#`, is a comment to the editor, as Generate
  reads it: the editor shows no error for its value and applies no rule from it. Before,
  the editor refused a value the CLI cannot read as a regular expression, or applied the
  rule, while Generate ignored the row.
- Fixed: When a Feature visibility table in the Web app has an incomplete row above a row
  whose value is a regular expression the CLI cannot read, the editor and Generate name
  the row the table shows; before, both counted only the complete rows.
- Fixed: In the Web app, a Specific colors rule whose type is `feature_type` and whose
  qualifier is `qualifier_key` is no rule to the editor, as Generate skips its line as the
  header: the editor shows no error for its value and applies no rule from it. Before,
  the editor refused a value the CLI cannot read as a regular expression while Generate
  ignored the row.
- Fixed: A Default colors, Specific colors, Qualifier priority, Label whitelist, Feature
  visibility, Label override, or annotation table with errors on two lines is refused at
  the same line by the CLI and the Web app. Each line, in file order, is checked for its
  number of cells, then its empty cells, then its other values (a color, an action, an
  annotation mark or coordinate, an annotation id already used in its set), and the first
  line that fails is refused; the regular expressions are checked only once every line
  has passed, so an invalid regular expression above another error is refused once that
  error is fixed. Before, the CLI checked each of these over the whole table before the
  next, so it could name another line than the Web app (a later one, or an earlier one
  when a regular expression came first), and it refused a repeated annotation id only
  after every row, without its line. The annotation table reader's refusal of a repeated
  annotation id (in the CLI, and in `read_annotation_table` and
  `annotation_sets_from_dataframe` of the Python API) now begins
  `Annotation table row N:`, as its other row refusals do; `AnnotationSet` keeps its
  message. In the Python API, `read_label_override_table` refuses a row with an empty
  record, type, qualifier or value when it reads the table; before, when the diagram was
  drawn.
- Fixed: In the Web app, the Specific colors rule editor and a new color given to a
  feature judge a rule whose type, qualifier, or value holds a tab as Generate reads it,
  with a space for the tab: a pattern `NA<TAB>DH` colors a feature whose product is
  `NA DH` in the editor, as in the figure. Before, the editor found that the rule colored
  nothing and asked whether to add it anyway, and a new color given to such a feature
  could leave it in the rule's color in the figure.
