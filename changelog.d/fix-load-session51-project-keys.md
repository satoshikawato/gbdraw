- Fixed: Loading a Session 51 file whose project settings hold a value the app
  never writes there (such as a BLAST source setting or a drawing's record
  details) no longer stops with an unexplained error or keeps the value
  silently; Load leaves the value out and says so.
- Fixed: Loading a Session 51 file in which a drawing's settings or file
  details hold a value the app never writes there (such as the diagram mode
  in a drawing's view settings, or a Linear drawing's record details in a
  Circular drawing) no longer keeps the value silently, replaces a project
  setting with it, or makes the next Save fail; Load leaves the value out, says
  so, and loads the rest of the drawing.
- Fixed: When Load drops a saved comparison of a Linear drawing whose table
  file is missing from the Session, the Load dialog now counts it as one saved
  entry, not two.
- Fixed: Loading a Session 40 or older file whose input list is in a format
  that version never wrote no longer stops with an unexplained error; Load
  leaves the list out and says so.
