- Added: `--preset overview` on `gbdraw circular` and `gbdraw linear`, and
  `preset="overview"` on `CircularOptions` and `LinearOptions`, draw each
  record as a chromosome-scale overview: coordinate ticks, a feature density
  track of genes, a feature density track of repeats (left out of a figure
  without `repeat_region` features), and GC content at half its usual width,
  with no features drawn one by one and no labels. Options you give win over
  the preset's values; options that write the track stack are refused. A
  Session saved from such a run holds the tracks and settings, so it replays
  without the preset. `gbdraw.api.overview_options()` applies the preset to
  typed options. See
  [Chromosome-scale overview](./docs/REFERENCE/command-line.md#chromosome-scale-overview).
- Added: In the Web app, an Overview button beside Track Preset (Circular)
  and Track Layout (Linear) writes the same tracks and settings into the shown
  drawing as one step that Undo reverses; Generate draws them. When the track
  stack holds rows you changed, the button asks before it replaces them.
- Changed: The warning that a linear record is drawn as circular appears only
  for a figure that draws features, and records drawn without a features track
  share one INFO line for the run instead of one line each.
- Changed: In the Web app, the Feature density editor adds a row after Ticks
  when a Circular custom stack has no Features row, where Python places it (it
  went to the top).
