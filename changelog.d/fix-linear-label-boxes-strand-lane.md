- Fixed: In Linear diagrams, a labelled highlight or band whose region has a
  strand (a Sequence search hit) on a feature track that separates the
  strands no longer moves its label into the other strand's lane: a label
  placed inside its mark now sits on that mark.
- Fixed: In Linear diagrams, the labels of two labelled highlights or bands
  no longer draw over each other when moving one clears them: a label whose
  letters meet another region label's letters, with no feature label able to
  make way, moves away from its own mark past those letters, and the figure
  makes room for it. When the move would leave an overlap or add another one,
  the figure is drawn without it and warns as before.
