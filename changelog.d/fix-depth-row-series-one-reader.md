- Fixed: In the Web app, a Circular custom-stack row switched to Depth in the stack's renderer menu drew another Depth
  series at Generate than the editor showed: its position among the turned-on Depth rows, which could be a second
  file's series or, with one Depth file, a series that does not exist, so Generate stopped with an error. It now draws
  the first series, as the editor, the Legend and the command line read it. A comparison ring row switched to Depth no longer keeps its ring number as a Depth series either.
- Fixed: A Session that the command line or the Python API saved with a `depth_<n>` row that stores no track index
  (`--circular_track_slot depth_2:depth`) is now redrawn by the Web app with the first Depth series, as the command
  drew it, instead of series n-1.
