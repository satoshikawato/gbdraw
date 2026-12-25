- Fixed: In a `gbdraw circular` figure of several records on one canvas
  (`--multi_record_canvas`) with an annotations track given by
  `--circular_track_slot` without `side=`, the GC content and GC skew rings of
  the later records now take the room that is there instead of being drawn
  squeezed, as the Web app draws the same tracks. The command draws an
  annotations track without `side=` as it draws the track with `side=outside`.
- Fixed: A Session saved by `gbdraw circular` with `--circular_track_slot` now
  records the side of every track, including an annotations track and a second
  track of a kind such as `at_skew:gc_skew@nt=AT`, so `gbdraw render` and the
  Web app draw the command's figure from it. Such a second GC content, GC skew,
  depth, feature density or conservation track without `side=` moves by less
  than a pixel.
