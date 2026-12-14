- Fixed: In Linear diagrams, a labelled highlight or band whose region has a
  strand (a Sequence search hit) on a feature track that separates the
  strands no longer moves its label into the other strand's lane: a label
  placed inside its mark now sits on that mark.
- Fixed: In Linear diagrams, the label of a highlight or band whose letters
  meet another highlight or band label's letters, with no feature label able
  to make way, now moves away from its own mark past those letters, and the
  figure makes room for it. A move is kept only when it clears that label,
  adds no other overlap or crossing, and fits a set figure height; otherwise
  it is left out and the other labels are tried again without it. When no try
  is kept, the figure is drawn with the try that has the fewest highlight or
  band label overlaps, fits a set figure height, and has no more of any other
  overlap or crossing than the figure without the moves (that figure when no
  try has fewer), and it warns about the overlaps that remain.
