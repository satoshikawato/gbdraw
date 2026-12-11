- Fixed: A feature whose two parts reach both ends of a circular record, such as
  `join(1..300,2701..3000)` on a 3,000 bp record or the same gene written as two
  sorted GFF3 rows, is now drawn as one block over the origin from a display
  start too. A Circular diagram with `--display_start_coordinate` drew a
  connector line all round the ring between the two parts.
- Fixed: From a display start, a feature drawn over the origin of a circular
  record, such as a mitochondrial D-loop written `join(16024..16569,1..576)`,
  is now drawn as one block across the origin. A Circular diagram with
  `--display_start_coordinate` drew a stroked seam across it at the origin.
- Fixed: A join whose two parts touch at both ends and so cover the whole
  circular record, such as `join(51..100,1..50)` on a 100 bp record or
  `complement(join(51..100,1..50))`, is now drawn as one block round the
  circle, in the whole view and from every display start, with its label inside
  the block and its arrowhead at the feature's last base as written. Both views
  drew a seam where the parts meet at the origin, and the label stood outside
  the circle. Touching parts are joined only where the feature's own order
  crosses the origin: a join written in order, such as `join(1..50,51..100)`,
  is drawn as before, as two blocks.
- Fixed: In a Circular diagram, the label of a join written in order whose
  parts touch and cover the whole circular record, such as `join(1..50,51..100)`
  on a 100 bp record, now stands inside one of its two blocks at its middle, as
  for any join drawn as two blocks. It stood outside the circle at the origin,
  or across the place where the two parts meet.
- Fixed: In a Circular diagram with several records on one circle, the label
  of a feature in a record drawn from its own display start no longer stands
  past the end of the record's arc. When the display start splits the block
  under a label at the record's ends, the label stands at the middle of the
  longest piece, inside it when it fits and outside the circle with a leader
  when it does not. A long label was drawn inside, its first letters over the
  gap to the next record.
- Fixed: A join over the origin that leaves base 1 out, such as
  `join(2901..3000,2..100)`, now shows its 1-base gap and connector line in the
  whole Circular view as it does from a display start, and its label stands on
  its longest part. The whole view joined the two parts over base 1.
- Fixed: With `--resolve_overlaps`, a feature that lies under the connector line
  of a join written in order over both ends of a record
  (`join(1..300,2701..3000)` with a feature at 1201..1800) now takes its own
  lane in Linear diagrams, and in Circular diagrams where the join is drawn as
  written. It shared the join's lane and sat on its connector line, where it
  read as a third part of the join.
- Changed: In a Circular diagram of a linear record, a join of parts at both
  ends of the record is drawn as written, with its connector line, since a
  linear record has no origin to join over; and two parts on different strands
  at both ends of a circular record are drawn as two blocks, each with its own
  strand, in the whole view as from a display start. From a display start, the
  label of a two-part join that covers both ends of a circular record with
  parts that overlap each other stands on the middle of its longer part.
- Changed: From a display start, the label of a feature with a part over the
  whole circular record stands inside its block, as in the whole view. Two such
  features in one lane now stop with the message that their labels overlap, as
  the whole view did; add `--resolve_overlaps` to draw them in their own lanes.
