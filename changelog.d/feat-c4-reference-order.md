- Added: `gbdraw circular --record_order reference` orders and orients the
  records of one circle or of the multi-record canvas against a reference
  genome, such as the contigs of a draft assembly against a finished genome:
  give the reference with `--order_reference FILE [FILE ...]` and a BLAST
  outfmt 6/7 table of the drawn records against it with
  `--order_reference_hits`. Each record is placed where most of its aligned
  bases lie on the reference and is drawn reverse-complemented when its
  reverse hits there weigh more than half; records without hits come last, in
  file order. The Session stores the order and orientation drawn, so it
  replays without the reference. The Python API takes
  `CircularRecordOrderOptions(by="reference", reference=..., reference_hits=...)`.
  See [Circular mode](./docs/CLI_Reference.md#circular-mode).
- Added: on one circle, the record band writes ` (−)` after the name of a
  record drawn reverse-complemented, as `gbdraw locate` and the Linear window
  list write it after a reversed window.
- Fixed: a Session saved from a Circular figure on one circle, on the
  multi-record canvas, or as separate figures stored a reverse-complemented
  record as a copy of the drawn record with Reverse off, so its replay
  numbered that record's ticks forward from its new start and changed its
  feature IDs. So did a Session the Python API saved of a reverse-complemented
  record given in memory, in either mode. It now stores the record as it was
  read, from its file where the figure can read it there, with Reverse on, and
  the replay draws the same figure.
- Fixed: after loading a Session saved by the command or the Python API, the
  web app lost the display start of every record after the first of a
  multi-record file, on one circle, on the Circular multi-record canvas and in
  separate figures, at the next Generate; it now draws each record's start as
  the command did.
- Fixed: saving a Session through the Python API logged "Reverse complemented
  1 record(s)." for a crop of a reverse-complemented record given in memory,
  although the Save draws nothing; a Save now logs no reverse complement.
