- Fixed: Web app: a Legend or feature color, stroke color, or stroke width
  changed and then changed back no longer leaves a record of the original value
  in the saved Result: the Result is the same as one saved before the change
  (OV-4038).
- Fixed: Web app: a color written as `rgb()`, `hsl()` or `#RRGGBBAA` in Default
  colors (full alpha, in a form the browser draws) now shows as itself in the
  Legend popup and Default colors color inputs, not as the palette's color
  (OV-4170).
