- Fixed: A GC content track set to a pair of one letter (`GG`, or `TU`, where
  U counts as T) counted that letter twice, so its content read up to twice the
  letter's share (0.8 for a window of 40 % G, 1.2 for 60 %). It now reads the
  letter's share of the known bases, at most 100 %, with skew 0. The [GC
  content and skew formulas](./docs/REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#gc-content-and-skew-formulas)
  state how each track counts and draws its windows.
