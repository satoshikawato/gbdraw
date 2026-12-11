- Fixed: Python API: a crop by `apply_region_specs()` draws what a window of its record draws in the CLI records
  table and in a `RecordInput` window. Circular draws the share of a feature part that runs past a linear record's
  end over the origin (it left the feature out with a warning before); Linear leaves that feature out with the
  warning, as before.
- Fixed: Circular: the warning that a record's annotation says it is linear is written once per source record, not
  once per window of it, in the Python API and the CLI records table.
