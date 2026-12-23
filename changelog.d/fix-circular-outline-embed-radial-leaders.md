- Fixed: Circular labels inside a feature: a label is drawn inside its feature exactly when its letters fit inside the
  feature's drawn shape, clear of its outline. A label near the end of its feature no longer runs into the arrowhead or
  touches its outline: it slides along its feature until its letters clear the arrowhead, and goes outside only when no
  position fits (for example psbC and rpoC1 in the tobacco plastome of the Gallery now go inside their features, and ndhD
  slides off its arrowhead), and a label whose letters fit is drawn inside even when its laid-out box with its spacing is
  longer than the feature (for example "NADH dehydrogenase subunit 4" in the human mitochondrial genome of the Gallery).
- Fixed: Circular labels drawn from `--display_start_coordinate` (or a cropped record) kept clear of feature blocks read
  where the record's coordinates put them, not where the blocks are drawn. One owner now gives the parts a feature is
  drawn with to drawing and to label placement.
