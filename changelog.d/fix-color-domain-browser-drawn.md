- Fixed: A Default colors `rgb()` or `hsl()` value that no output draws, such as
  `hsl(0, 0, 50)` without `%` signs, is now rejected with its line in the Web app and
  with its feature type in the CLI, instead of drawing the inherited color. The Web
  app and the CLI read the spaces around a Default colors value alike, so a value
  with a U+FEFF around it is rejected on both.
- Fixed: In the Legend popup, picking black, or another translucent color, for a row
  drawn in a translucent color now changes the row; before, the pick was taken as the
  color the row already had.
