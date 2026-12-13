- Fixed: in the Web app, after you delete a feature type's Legend row, adding a
  color rule that takes every feature of that type no longer hides another
  rule's Legend row that Generate now draws under the type's name. A rule's row
  that you deleted stays deleted when a rule change gives it a new name, unless
  the change joins it with a row you did not delete; the joined row then stays
  in the Legend.
- Fixed: in the Web app, when a Legend rename chooses Keep both or Merge and
  the change is refused, the Legend Name Conflict dialog now closes and the
  reason shows in the color rule error message. After a feature type's color
  is changed from the Legend, the dialog names the rows as they will be drawn:
  its message names "tRNA (1)" and its Keep both button "tRNA (2)".
- Fixed: in the Web app, changing a Legend item's color now recolors every
  feature that item stands for. When the item also stands for features of
  another type, or for a color rule of the same name and color, those features
  take the new color too, and the Legend keeps one item in that color. Undo
  restores every color in one step. The Legend item popup and the Change Scope
  dialog name each feature type whose default color the change sets or
  replaces, also beside the item's color rules.
- Fixed: in the Web app, editing a color rule whose Legend item it shares with
  a feature type (the rule has the type's name and color) no longer removes
  that item from the Legend.
- Fixed: in the Web app, when a choice in a Legend dialog (Color or Stroke
  Change Scope, Legend Name Scope or Conflict, Reset Fill Color) fails and the
  dialog stays open to try again, the dialog now shows the error under its
  choices, with Details and Copy diagnostics.
