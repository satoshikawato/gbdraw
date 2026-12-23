- Fixed: Loading a Session 40-50 file, or a drawing of a Session 51 file,
  that holds comparison values the app never writes there (such as a list of
  adopted comparison files outside a drawing, or an older BLAST source
  setting) no longer stops with an unexplained error; Load leaves each value
  out and says so. When a comparison
  ring's BLAST table cannot be read in a Session 31-44 file saved without draft
  settings, or in a Session 31-39 file, the ring is now named at the file's own
  table entry under Details, by its own label, and the other rings keep their
  labels and colours in the figure.
