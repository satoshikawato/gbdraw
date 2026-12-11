- Fixed: Circular outer feature labels and their leader elbows stand past
  every plot ring drawn outside the features (a GC content ring placed
  outside them, for example), as they stand past a scale there; before, they
  stood on the ring. Region annotation labels still share the space of the
  outer labels.
- Fixed: The outline of a feature with an open end (a partial feature or a
  display seam) no longer ends with a space in the SVG, so the command line
  and the Web write the same path.
