- Fixed: A depth file, or a color, default colors, qualifier priority, label filter, label override, feature
  visibility, annotation, feature density, records, comparisons, conservation or circular track table, that is not
  UTF-8 text is now refused as unreadable with one error line that names the file. The feature visibility, label
  override, feature density and the four CLI manifest tables stopped with a Python traceback, and a depth file
  sometimes did. A cell longer than 131,072 characters in a records, comparisons, conservation, circular track or
  annotation table, or a path cell holding a NUL character, is refused as an invalid table, and an empty bedGraph
  file reads as a file without references instead of stopping with an `IndexError`.
- Fixed: `gbdraw linear --region` with a region that does not parse (empty, not `START-END`, a coordinate below 1,
  a bad `#index` or file selector, or `:origin` with the start not after the end) prints one `ERROR:` line instead
  of a Python traceback.
- Fixed: A feature visibility or color table row with an empty required cell prints one error line naming the row,
  not two.
- Fixed: Annotation table errors name the file line of the bad row when comment or blank lines come before it, in
  the CLI and in the Web app, and say "an integer" instead of "a integer".
- Fixed: A styling, label, visibility, annotation or feature density table saved with two or more byte order marks
  at its start reads like a table with one; a file holding only the marks reads like an empty file.
- Fixed: The Web app names the reason of these refusals (unreadable file, invalid table with its line, column and
  reason, invalid region, LOSATP output that is not outfmt 6) instead of showing an unclassified error.
