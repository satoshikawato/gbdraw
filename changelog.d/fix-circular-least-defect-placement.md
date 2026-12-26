- Changed: when no placement of a Circular record's feature labels fits,
  gbdraw draws the placement with the fewest label defects (overlapping
  labels, crossing leaders and labels over the definition text) instead of
  the first one it tried, except that a placement with overlapping labels
  never replaces one without: overlapping labels stop the figure, the other
  defects only warn. The warning, or the "Labels do not fit" message, counts
  the defects of the placement drawn.
