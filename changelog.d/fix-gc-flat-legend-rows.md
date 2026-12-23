- Fixed: When a figure's GC content or GC skew track draws nothing, because each record it draws has one window (a
  window at least as long as the record) or windows of one value, the Legend no longer lists its rows (GC content,
  GC skew (+), GC skew (-)); when the figure draws a Legend, the command line and Python write one INFO line for
  each such track. A flat track whose line is drawn with a visible stroke color and width keeps its rows. On one
  circle the records share one baseline, the mean of all their windows, so a record whose windows are of one value
  draws nothing only when that value is the circle's mean. When another record of the same figure draws the track
  (One circle, Multi-Record Canvas, a Linear figure), its rows stay. The ring keeps its place, so the circle and the
  other tracks are drawn as before; the Legend is shorter, so the canvas can be narrower.
