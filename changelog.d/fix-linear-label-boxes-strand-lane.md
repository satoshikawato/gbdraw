- Fixed: In Linear diagrams, a labelled highlight or band whose region has a
  strand (a Sequence search hit) on a feature track that separates the
  strands no longer moves its label into the other strand's lane: a label
  placed inside its mark now sits on that mark.
- Fixed: In Linear diagrams, the label of a highlight or band whose letters
  meet another highlight or band label's letters, with no feature label able
  to make way, now moves away from its own mark past those letters, and the
  figure makes room for it. A move is kept only when it clears that label and
  adds no other overlap or crossing; otherwise it is left out, the other
  labels are tried again without it, and the figure warns about the overlaps
  that remain, as before.
