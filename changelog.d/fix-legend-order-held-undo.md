- Fixed: In the Web app, an Undo made while the diagram was being updated after an edit no longer leaves the
  updated figure drawn from what the Undo took back; the update runs again from the current edits, so the figure
  matches what Generate draws. Examples: a Feature visibility rule edit, where the Legend kept the undone rules'
  order, and a label text edit with Auto Reflow on, where the label kept the undone text.
