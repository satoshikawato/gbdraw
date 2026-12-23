- Fixed: A figure whose names hold a control character, such as the manual line
  break a word processor writes, now opens in a browser and in the Web app.
  gbdraw draws, measures and writes each character an SVG file cannot hold as a
  space, so a product name or a color table caption copied from a document no
  longer leaves a figure that the browser refuses to show. An interactive SVG
  keeps such a value exact in its feature data and opens too. A Legend caption
  holding one draws its `<i>...</i>` part in italics, a Legend edit of its row
  applies, two captions that draw the same text share one row, and a caption
  made only of such characters adds no Legend row, as an empty caption. A
  species, record name or plot title written with `<i>...</i>` draws in italics
  when it holds such a character. In the Web app, a feature label edited to
  hold one, a color rule's Legend row, and an Interactive SVG export no longer
  write a file the browser refuses to show. A label table row that names a
  label by its text, and a label blacklist keyword, match such a label when
  written as the label appears on screen, with a space, on the command line and
  in the Web app alike; a row or keyword written with the character itself
  still matches, the Web app's label table import too.
- Fixed: A Circular species line written with two italic words, such as
  `<i>Hydra</i> <i>magnipapillata</i>`, keeps the space between them. Before,
  the words were drawn together.
- Fixed: The command line and the Web app now read Legend captions alike. A
  caption made only of characters that draw nothing, such as a next-line
  character (U+0085), a zero-width space (U+200B) or a zero-width no-break space
  (U+FEFF), adds no Legend row, as an empty caption, in a rule edited in the Web
  app and in a color table file. Before, such a caption could draw a swatch
  with no visible name, on the command line, in the Web app, or on both. A
  caption written with spaces around it, such as ` Alpha`, now names the same
  row on both.
- Fixed: In the Web app, renaming a Legend row, or naming a row added in the
  Legend editor, with text that holds a control character, such as the manual
  line break a word processor writes, now names the row with a space there, as
  Generate draws it. Before, the character was written into the figure as it
  was typed, so a saved Session or an SVG export of that figure did not open in
  a browser, and the row's name did not match the row Generate drew.
- Fixed: The Web app's color and Legend editors now treat a name made only of
  control characters or of characters that draw nothing, such as a zero-width
  space (U+200B), as no name, as the Legend does. Before, the editors took such
  a name as filled in, so a color edit or a Legend rename named a row that the
  Legend did not draw.
