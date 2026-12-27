- Fixed: The Similarity drawer writes a group member's location as the
  feature popup's member table, the member popup and the Interactive SVG
  viewer do, in the GenBank location form without digit grouping
  (`29241..33308`, not `29,241..33,308`).
- Fixed: Naming the Session in the Save dialog is one History step, as a
  rename is: Undo in either drawing takes the name back, and an Undo of a
  later drawing edit leaves the name. Like any new step, it empties Redo in
  every drawing. If a Session load starts while the Save dialog is open, the
  name is not taken and nothing is saved.
