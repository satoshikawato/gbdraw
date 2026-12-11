- Fixed: in the Web app, after you delete a feature type's Legend row, adding a
  color rule that takes every feature of that type no longer hides another
  rule's Legend row that Generate now draws under the type's name. A rule's row
  that you deleted stays deleted when the commit gives it a new name.
- Fixed: in the Web app, when a Legend rename chooses Keep both or Merge and
  the change is refused, the Legend Name Conflict dialog now closes and the
  reason shows in the color rule error message. After a feature type's color
  is changed from the Legend, the dialog's Keep both button names the rows as
  they will be drawn, for example "tRNA (1)" and "tRNA (2)".
