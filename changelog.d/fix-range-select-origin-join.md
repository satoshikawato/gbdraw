- Fixed: In the Web app, on a Circular record with a feature joined over the
  origin (for example `join(1..300,2701..3000)` on a 3,000 bp record), a
  Shift+click range that crosses the origin now selects that feature, which is
  drawn there as one block, and a range through the record's middle no longer
  does (OV-3865).
