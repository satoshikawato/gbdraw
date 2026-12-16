- Fixed: In Linear diagrams, a region annotation label that moves feature
  labels to a new row and stays over one of their leader lines now also makes
  room for the white backing drawn behind it there: the feature labels that
  backing meets move too, so the label is drawn clear instead of over the
  leader line with a warning. Where that backing would meet another region
  label, the label can move past that label instead. The figure can grow by
  the rows those moves add.
