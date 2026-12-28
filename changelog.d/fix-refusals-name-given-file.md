- Fixed: when `gbdraw circular --session` or `gbdraw linear --session`
  refuses an input file of the Session it replays (an empty or damaged
  GenBank, FASTA or GFF3 file, a depth file, a color, label or visibility
  table, an annotation table, a records, conservation or comparisons table,
  or a BLAST file one of them names), the message names the file as you gave it, not the temporary
  copy gbdraw read (`arg1-records.tsv` in a `gbdraw-session-...` folder). A
  depth file's refusal now also names the file by the path you gave on the
  command line, not by its resolved path. The two warnings such a replay
  logs about a table (a Default colors row without a color, and a row of an
  older Session, version 31 to 39, read as gbdraw writes it now) and the
  lines it prints while loading each file (`Loading GenBank file ...`,
  `Successfully loaded filter list from ...`) name the file the same way.
- Changed: the help of a numeric series Baseline in the Web app and of
  `--depth_track_baseline` says what Auto does: 0, or the bottom of the range
  when the range lies wholly above or below 0. The Web app's Format help says
  that Auto reads a file whose name ends in `.bed` or `.bed.gz` as BED. The
  Log Scale error no longer names a Depth section, the reference mismatch
  error names the numeric series file, and the Undo step for clearing a
  File's numeric series reads more plainly.
