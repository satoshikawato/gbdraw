- Fixed: In Linear diagrams, a region annotation label that moves feature
  labels to a new row and stays over one of their leader lines now also makes
  room for the white backing drawn behind it there: the feature labels that
  backing meets move too, so the label can be drawn clear instead of over the
  leader line with a warning. Where that backing would meet another region
  annotation label, the label can move past that label instead. The figure
  can grow by the rows those moves add.
- Fixed: In Linear diagrams, a region annotation label drawn over feature
  leader lines keeps its white backing when that backing meets only the
  backing of another region annotation label; before, it was drawn without a
  backing over the leader lines and warned as an overlap. Two region
  annotation labels now overlap only when the letters or the backing of one
  meet the letters of the other, so they also move and make room only for
  that.
- Fixed: In Linear diagrams, when the moves that make room for region
  annotation labels are tried again, a kept try is drawn only when no earlier
  try that could be drawn in its place (it fits a set figure height and has
  no more of any other overlap or crossing than the figure without the
  moves) has fewer region annotation label overlaps; otherwise the earlier
  try with the fewest is drawn, and the figure warns about the overlaps that
  remain.
