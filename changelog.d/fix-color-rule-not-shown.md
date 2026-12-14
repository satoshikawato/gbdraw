- Fixed: in the Web app, adding a color rule that would color no feature of
  the shown figure, or editing or moving one that colors none so that it still
  colors none, now asks first and says why: the features have their own
  color, another rule colors them first, or nothing drawn matches. **Reset
  their own colors** lets the rule color them, in one Undo step. After a
  **Specific rules file** or a **Preset scheme**, one notice lists the rules
  that color nothing. See
  [Color and Label patterns](./docs/REFERENCE/web-app.md#color-and-label-patterns).
- Fixed: in the Web app, a notice above the Result with many lines, such as
  the color rules of a preset or the font warnings of **Save Session**, no
  longer pushes the figure out of view. It shows its first three lines and a
  line such as **and 23 more**, which opens the rest.
