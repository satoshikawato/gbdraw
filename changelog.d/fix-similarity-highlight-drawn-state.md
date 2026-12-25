- Fixed: Highlighting a similarity group in a Linear diagram no longer
  changes the figure itself. Before, the blue highlight was written into the
  figure, so a figure exported or a Session saved while a group was
  highlighted kept the blue outlines, and a block stroke changed during the
  highlight was undone when the highlight was cleared. The highlight now looks
  the same on screen, exports show the figure without it, and Sessions saved
  by earlier versions while a group was highlighted open with their original
  outlines (OV-4840).
