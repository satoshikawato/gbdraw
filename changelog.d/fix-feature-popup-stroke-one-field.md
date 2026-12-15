- Fixed: In the Web app, changing a feature's stroke color or stroke width in its popup changes only that field: the other
  field keeps the value Python drew (a stroke width of 0 on long records included) or its Legend row's stroke, and setting
  the color back to the one Python drew leaves the feature as Python drew it.
- Fixed: In the Web app, a feature that the strokes of two Legend rows reach shows in its popup the stroke the diagram
  draws; the popup showed the stroke of only one of the rows.
- Changed: In the Web app, a feature's own stroke edit and its Legend row's stroke combine field by field: the row's
  stroke color or width applies to the field the feature's own edit leaves unset.
