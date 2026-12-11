- Fixed: In the Web app, a color rule named like a feature type row of the palette
  (for example `tRNA`) and drawn in another color has its own Legend row
  (`tRNA [#ff0000]`). Recoloring that rule to the palette row's color now removes
  that row from the live Legend, as Generate does; before, the old row
  stayed in the live Legend beside the palette row.
