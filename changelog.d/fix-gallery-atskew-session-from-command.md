- Fixed: A Session saved by `gbdraw circular` with `--circular_track_slot` and
  `--circular_track_axis_index` now records the side of each track, the lane of
  its features track, and the tick label layout as the drawing uses them, as a
  Session saved by the Web app does. The figure is unchanged.
- Fixed: In the Web app Gallery, the "Strand composition of the human
  mitochondrial genome (AT skew)" example names its qualifier priority file
  `HmmtDNA_qualifier_priority.tsv`, the file its command reads, instead of
  `qualifier-priority-table.tsv`.
