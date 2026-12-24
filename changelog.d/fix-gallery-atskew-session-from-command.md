- Fixed: A Session saved by `gbdraw circular` with `--circular_track_slot` and
  `--circular_track_axis_index` now records the side of each track, the lane of
  its features track, and the tick label layout as the drawing uses them, as a
  Session saved by the Web app does. The figure is unchanged.
- Fixed: A Session saved by `gbdraw circular` with `--circular_track_slot` and
  no `--circular_track_axis_index` now records the lane of its features track
  and the side of its other tracks as the drawing uses them (for example the
  split lane of the Middle track type), so the Web app opens it with the tracks
  where the command drew them. An annotations track with no `side=`, and a
  GC content, GC skew, depth, feature density or conservation track whose id is
  not `gc_content`, `gc_skew` or `depth` (such as `at_skew:gc_skew@nt=AT`) with
  no `side=`, are still saved without a side. The figure is
  unchanged.
- Fixed: A Session saved from the Python API with Circular tracks given as text
  (for example `"features:features"`) records the side and lane of each track
  as a Session saved by `gbdraw circular` does.
- Fixed: `gbdraw circular` with `--circular_track_axis_index` accepts a features
  track at the Axis index that states `side=overlay` without
  `lane_direction=split`, and draws it as with `lane_direction=split`.
- Fixed: In the Web app Gallery, the "Strand composition of the human
  mitochondrial genome (AT skew)" example names its qualifier priority file
  `HmmtDNA_qualifier_priority.tsv`, the file its command reads, instead of
  `qualifier-priority-table.tsv`.
