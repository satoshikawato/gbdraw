- Fixed: In the Web app, an Undo made while the diagram was being updated after an edit no longer leaves the
  updated figure drawn from what the Undo took back; the update runs again from the current edits, so the figure
  matches what Generate draws. Examples: a Feature visibility rule edit, where the Legend kept the undone rules'
  order, and a label text edit with Auto Reflow on, where the label kept the undone text.
- Fixed: In the Web app, a label edit made while a Feature visibility rule value was invalid (Auto Reflow on) is
  now drawn once the value is valid again, and the update's error notice goes away; before, the edit stayed
  undrawn until the next Generate.
