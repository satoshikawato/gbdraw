- Fixed: `gbdraw circular` now draws Circular tracks given by
  `--circular_track_slot` without `side=` as the Web app draws the same tracks,
  in two cases where it drew them otherwise. On a canvas of several records
  (`--multi_record_canvas`) with an annotations track, the GC content and
  GC skew rings of the later records take the room that is there instead of
  being drawn squeezed; without `--circular_track_axis_index`, an annotations
  track without `side=` is drawn as with `side=outside`. With a second
  GC content, GC skew or depth track (such as `at_skew:gc_skew@nt=AT`), the
  GC content, GC skew and depth tracks can move or change width by a few
  pixels, up to about 12 px in a stack with several extra tracks.
  `draw_circular` in Python, and a Session that `gbdraw circular` saved before
  this fix, draw the new figure too.
