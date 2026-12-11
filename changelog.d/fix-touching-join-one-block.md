- Fixed: Parts of a join that meet end to start, such as
  `join(201..500,501..900)`, are now drawn as one block without a seam in
  Circular and Linear diagrams, in the whole view and from a display start.
  The seam looked like an exon boundary or a frameshift that the sequence does
  not have. The label is centred on the whole block and the arrowhead stays at
  the written 3' end. Where such parts meet exactly at a Linear row break or
  at the display cut (for a feature over the origin of a circular record, the
  ends of the Linear axis), both sides are drawn open there, as one part that
  runs across the same place is. Parts that overlap or leave a gap stay two
  blocks. The
  translucent underlay of a feature type such as `repeat_region` now covers
  the region the feature covers in every view: one fill for a join over the
  origin and for touching parts from a display start, with the same area as
  before.
