- Fixed: when two embedded labels of a Circular record overlap, gbdraw still
  packs the record's outer and inner labels, with or without a requested
  figure size. Its "Labels do not fit" message then names only the embedded
  labels that cannot fit and offers only fixes that help, instead of
  leader-line crossings that the packing removes and label moves that cannot
  fit the map. The figure that is drawn, or the size gbdraw refuses, does not
  change.
