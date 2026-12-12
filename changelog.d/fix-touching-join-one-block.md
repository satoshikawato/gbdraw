- Fixed: Parts of a join that meet end to start, such as
  `join(201..500,501..900)`, are now drawn as one block without a seam in
  Circular and Linear diagrams, in the whole view and from a display start. This
  also applies to a join over the origin of a circular record drawn Linear (for
  example the human mtDNA D-loop) and to joins over the origin with three or
  more parts in Circular. The label is centred on the whole block and the
  arrowhead stays at the written 3' end. Where such parts meet at a Linear row
  break, a display cut, an end of the axis of a circular record, or the cut of
  the arc of a record drawn on one circle (alone with `--one_circle` or with
  other records), the block is open there, as one part across the same place
  is, and the label stands on the longest drawn block whether the cut splits
  one part or falls where two parts touch. Parts that overlap or leave a gap
  stay two blocks. The translucent underlay of a feature type such as
  `repeat_region` now covers the region the feature covers in every view, with
  the same area as before.
