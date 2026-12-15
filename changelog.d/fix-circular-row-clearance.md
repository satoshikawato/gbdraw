- Fixed: On a Circular diagram, tick labels of a row outside the axis no longer sit on the axis line: the row
  keeps the same gap from the axis that rows inside it keep.
- Fixed: On a Circular diagram, a ticks or other row no longer overlaps an annotation row whose labels stay
  inside it, and the labels of a region row drawn over other rows no longer run under the tick marks when
  they end inside that row.
- Fixed: On a Circular diagram, a region label whose region is too short to move along is no longer drawn
  over the label of another region of the same track when that other label has room to move aside along its
  own region: the other label now moves.
- Fixed: On a Circular diagram, a region label that stands over another region of its track no longer sits on
  that region's band or line, or inside its outline: the label moves out past the other region's mark, as it
  does past the axis, unless that move would put it over another region label.
- Fixed: On a Circular diagram, two region labels on one ring no longer stand end to end closer than one em
  of their font, where they read as one phrase: a label takes a place clear of its neighbours when one is as
  clear of other labels and marks, and keeps off the stroke at the ends of a filled band.
- Fixed: On a Circular diagram, where the region labels of a track cannot all be cleared of each other, a
  label now takes, among the places that overlap as many labels and marks, the one where the least of its
  letters lies under other labels, so less of the overlapping text is hidden.
