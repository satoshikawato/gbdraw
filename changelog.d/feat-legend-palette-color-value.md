- Added: a Specific-colors `color` can be `palette` (any letter case): the
  rule draws its features in their type's color as the figure is drawn, so a
  palette or Default colors change reaches them. Without a caption, its
  features are in their type's legend row. In the Web app, changing the
  legend color or name of one type's row of such a rule for every type (`*`)
  with a caption writes a rule for that type alone just before the `*` rule
  (or, when the row joins another legend row, just before that row's first
  rule, so the joined row keeps its place), so the other types' rows stay. A legend **Merge**, or a legend name picked in the feature
  popup, that moves a feature into a row drawn in its type's palette color
  keeps that feature on the palette color. See
  [Palettes and feature rules](./docs/REFERENCE/palettes-feature-rules-labels-shapes-and-tracks.md).
- Fixed: in the Web app, a feature given its palette color back with
  **Reset fill color** kept the old color after a palette or Default colors
  change, and its legend row split in two; the reset now writes a `palette`
  rule without a caption, which the rule table shows with the tag
  **Palette color**. A Session saved by 0.14.5 reads its reset rules so, in
  the Web app and with `gbdraw render --session`.
- Fixed: a rule a user named `other rRNAs` (or `other proteins`) in the
  type's palette color was drawn in the type's own legend row; it draws its
  own row again, as in 0.14.5.
