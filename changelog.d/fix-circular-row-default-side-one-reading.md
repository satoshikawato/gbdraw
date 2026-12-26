- Fixed: a dense Circular stack with a second GC content, GC skew or depth
  track (such as `at_skew:gc_skew@nt=AT`) now keeps the tracks inside the
  features track clear of the centre text, and is drawn where it was refused
  with a message that a tick label does not fit; this happened in the Web app
  and in commands that state `side=`. `gbdraw circular` now also draws Circular
  tracks given by `--circular_track_slot` without `side=` as the Web app draws
  the same tracks, in two cases where it drew them otherwise. On a canvas of
  several records (`--multi_record_canvas`) with an annotations track, the
  GC content and GC skew rings of the smaller records take the room that is
  there instead of being drawn squeezed; without
  `--circular_track_axis_index`, an annotations track without `side=` is drawn
  as with `side=outside`. With a second GC content, GC skew or depth track, the
  tracks inside the features track can move or change width, more in a stack
  of many tracks. With radial labels on both sides, which enlarge the
  circle, `gbdraw circular` with no `--circular_track_slot` now draws the
  GC content and GC skew tracks as wide as the Web app draws them for the
  larger circle, so the tracks inside the features track can shift by a
  pixel or two. With radial labels on both sides, a features track given
  without `side=` is now moved outside the circle as `side=inside` is,
  instead of staying inside a larger circle.
  `draw_circular` in Python, and a Session that
  `gbdraw circular` saved before this fix, draw the new figure too.
