- Changed: When the Circular definition font size is not set, a definition
  whose lines at 18 px would overlap a track is now drawn at the largest size,
  in 0.5 px steps down to 6 px, at which no line of any record overlaps one,
  instead of at 18 px over the tracks with a warning. The tracks, labels, and
  ticks stay as they are at 18 px; every record of the figure gets the same
  size. A size you set, 18 included, is drawn as before. For example, the human
  mitochondrial genome at `--figure_width 130mm` draws its definition at 9.5 px
  and MERS-CoV at the default size at 14.5 px, with no warning. The request and
  the Session keep Auto, the `--definition_font_size` help says
  `default: auto`, and the Web app's **Default font size** field shows the
  drawn size, for example `9.5 px (auto)`. See
  [Tracks, axes, and annotations](./docs/REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md#tracks-axes-and-annotations).
