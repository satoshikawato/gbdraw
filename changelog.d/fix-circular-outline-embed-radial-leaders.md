- Fixed: Circular labels inside a feature: a label is drawn inside its feature exactly when its letters fit inside the
  feature's drawn shape, clear of its outline. A label near the end of its feature no longer runs into the arrowhead or
  touches its outline: it slides along its feature until its letters clear the arrowhead, and goes outside only when no
  position fits (for example ndhD, psbC and rpoC1 in the tobacco plastome of the Gallery slide inside their features), and
  a label whose letters fit is drawn inside even when its laid-out box with its spacing is longer than the feature (for
  example ND4L, and "NADH dehydrogenase subunit 4" in the human mitochondrial genome).
- Fixed: Circular radial labels: a leader ends on the edge of its feature's outline that faces the label, at the nearest
  point from which it passes the neighbouring features of its lane, and its slanted part runs outside the feature band, so
  features no longer hide it (M16-5 with radial labels on both sides: 529.7 px of hidden leader gone). Leaders of
  overlapping arrowheads end in the order of their labels and no longer cross. In a crowded cluster the inner labels keep
  enough room for their leaders to rise clear of the band; when the circle does not have that room, the figure grows
  instead of refusing the labels (lambda with two-slot radial labels at 9 to 16 pt now draws).
- Fixed: Circular radial labels: when the features of another lane cover the whole edge of a labelled feature that faces
  its label, the label moves along the circle just far enough for its leader to pass them (for example NitaCp079 in the
  rotated tobacco plastome of the command-line reference).
- Fixed: Circular labels drawn from `--display_start_coordinate` (or a cropped record) kept clear of feature blocks read
  where the record's coordinates put them, not where the blocks are drawn. One owner now gives the parts a feature is
  drawn with to drawing and to label placement.
- Fixed: Circular labels that do not fit: the search for a font that fits ends in the report with its advice, and the
  advice names a font that draws (NC_005859.1, radial labels on both sides, tuckin, 10.5 pt: "6.5 pt" instead of the false
  "A smaller font does not fit this map").
