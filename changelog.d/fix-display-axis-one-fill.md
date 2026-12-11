- Fixed: In a Circular diagram drawn from a display start
  (`--display_start_coordinate`), a feature that runs over the 12 o'clock
  position where the display starts, such as `41..60` from display start 50 on
  a 100 bp record, is now drawn as one block, as in the whole view. It was
  drawn as two blocks with open ends meeting there, and a faint light line
  showed between them in PNG and PDF output. The same holds for a connector
  line between two parts and for a feature joined over the origin. A
  connector line over the record's origin, between the two parts of a join
  such as `join(91..95,6..10)` on a 100 bp record, is now one line in the
  whole view and from every display start instead of two pieces meeting at
  the origin. A zero-length part (a between position such as `500^501`) no
  longer vanishes from a display start or at a Linear row break: it is drawn
  with its label as in the whole view, a 0 bp stroke. On one circle shared
  with other records, a record's own display start still cuts its features at
  the two ends of its arc.
