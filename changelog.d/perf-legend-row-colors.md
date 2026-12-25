- Performance: After a label edit, Undo, or Redo that leaves the Legend, the
  palette, the color rules, and the features unchanged, the Web app no longer
  works out the colors the Legend tab shows again. Before, it did so five or
  six times per such edit with Auto Reflow on, and once with Auto Reflow off
  (OV-3738).
- Fixed: While a similarity group was highlighted in a Linear diagram, a
  Legend row drawn by a color rule could be taken for an ordinary row, so
  changing its color in the Legend tab set a Legend color instead of changing
  the rule's color. The highlight no longer changes how the Legend rows are
  read (OV-4304).
