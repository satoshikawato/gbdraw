- Fixed: Highlighting a similarity group in a Linear diagram no longer
  changes the figure itself. Before, the blue highlight was written into the
  figure, so a figure exported while a group was highlighted kept the blue
  outlines, a Session saved then could keep them too, and a block stroke
  changed during the highlight was undone when the highlight was cleared. The
  highlight looks the same on screen, exports show the figure without it, and
  Sessions saved by gbdraw 0.12.0 to 0.14.5 while a group was highlighted open
  with their original outlines (OV-4840).
