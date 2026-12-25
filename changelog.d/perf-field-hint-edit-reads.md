- Performance: in the Web app, editing a feature label, hiding a label, and
  Undo or Redo take less time: the settings fields beside the drawing are no
  longer measured again while nothing about them changed. On two large figures,
  each such edit read the fields' text style 90 to 363 times before and does
  not read it now; every field shows the same hint as before. A field still
  takes its new width at once when the language, the text style or the text
  size changes.
