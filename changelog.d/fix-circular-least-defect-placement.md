- Changed: when no placement of a Circular record's feature labels fits,
  gbdraw draws the placement with the fewest label defects instead of the
  first one it tried: one without overlapping labels before one with them,
  then the fewest overlaps, crossing leaders and labels over the definition
  text in all. A record whose first placement has overlapping labels is now
  drawn, with a warning, when another placement has none. The warning, or
  the "Labels do not fit" message, counts the defects of the placement drawn.
