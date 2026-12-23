- Fixed: Loading a Session 51 file whose project settings hold a value the app
  never writes there (such as a BLAST source setting or a drawing's record
  details) no longer stops with an unexplained error or keeps the value
  silently; Load leaves the value out and says so.
