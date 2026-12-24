- Fixed: In the Web app, on a Circular record with a feature joined over the
  origin (for example `join(1..300,2701..3000)` on a 3,000 bp record), a
  Shift+click range that crosses the origin now selects that feature, which is
  drawn there as one block, and a range through the record's middle no longer
  does (OV-3865).
- Fixed: In the Web app, on a Circular record whose ends may not be crossed
  (a linear record, a record read from a FASTA file alone, or a region of a
  record), a Shift+click range from a feature near the end to one near the
  start now selects the features between them, as a drag over the record does,
  instead of the features at its two ends (OV-4228).
