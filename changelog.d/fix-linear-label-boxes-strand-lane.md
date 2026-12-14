- Fixed: In Linear diagrams, a labelled highlight or band whose region has a
  strand (a Sequence search hit) on a feature track that separates the
  strands no longer moves its label into the other strand's lane: a label
  placed inside its mark now sits on that mark.
- Fixed: In Linear diagrams, the label of a highlight or band that meets the
  label of another highlight or band, with no feature label able to make
  way, now moves away from its own mark past that label, and the figure
  makes room for it. The moves are kept only when every label they make room
  for clears, they add no other overlap or crossing, and the figure fits a
  set figure height; otherwise, for each overlap that remains, one move is
  left out (the move of the label in that overlap, or, when that label did
  not move, the last placed of the moves involving a label it meets) and the
  other labels are tried again without the moves left out. When no try is
  kept, the figure is drawn with the try that has the fewest highlight or
  band label overlaps, fits a set figure height, and has no more of any
  other overlap or crossing than the figure without the moves (that figure
  when no try has fewer), and it warns about the overlaps that remain.
