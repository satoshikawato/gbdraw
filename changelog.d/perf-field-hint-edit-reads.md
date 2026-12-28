- Performance: in the Web app, editing or hiding a feature label, and the Undo
  and Redo of either, no longer read the text style of the settings fields
  again (90 to 363 reads for each such edit on two large figures before, none
  now). Every field shows the same hint as before, and takes its new width at
  once when the UI language changes.
