- Added: A feature density track can be left out of a figure in which no
  feature matches it: `empty=omit` on `--feature_density_track`, an `empty`
  column in `--feature_density_table`, `FeatureDensityTrack(empty="omit")` in
  Python, and the track's **Leave out when no feature matches** checkbox on the
  Web. Such a figure draws neither the track nor its Legend row, and the
  command line writes one INFO line for it. When one record of a figure
  matches, the track is drawn on every record of that figure. Tracks without
  the setting are drawn as before. See
  [`--feature_density_table`](./docs/CLI_Reference/feature-rendering-and-tsv-manifests.md#--feature_density_table).
