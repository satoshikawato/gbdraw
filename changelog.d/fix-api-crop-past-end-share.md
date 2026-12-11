- Fixed: Python API: a crop by `apply_region_specs()` draws what a window of its record draws in the CLI records
  table and in a `RecordInput` window. For a feature part that runs past a linear record's end (`81..110` on a
  100 bp record), Circular draws the crop's share of the feature, read as running over the origin, and Linear leaves
  the feature out with the warning that names it. Before, a crop that held the part up to the end drew the feature cut at the end
  with no warning, in both modes, and a crop that held the share past the end left it out with no warning. Set the
  record's topology to circular to draw such a feature over the origin in Linear too.
- Changed: Python API: a crop by `apply_region_specs()` keeps its share of a feature part that runs past the
  record's end, as a feature at the start of the crop, and, as before, its share of a feature longer than the
  record, in a linear or a circular record, so code that reads the crop's features sees them. Only the drawing
  leaves out a feature that does not fit in the record, with the warning.
- Fixed: Circular: the warning that a record's annotation says it is linear is written once per source record, not
  once per window of it, in the Python API and the CLI records table.
