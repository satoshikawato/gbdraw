- Fixed: In the Web app, a color rule named like a feature type row of the palette
  (for example `tRNA`) and drawn in another color has its own Legend row
  (`tRNA [#ff0000]`). When a rule change makes Generate draw that rule in the
  type row itself (the rule is recolored to the type row's color, or another
  rule takes the type row's features), the live Legend now drops the old row
  at once, as Generate does; before, it stayed beside the type row until the
  automatic redraw finished.
