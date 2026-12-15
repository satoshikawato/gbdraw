- Fixed: Web app: a dialog taller than the window, such as the Load Session dialog
  listing many values it cannot restore, no longer runs off the screen with its
  buttons out of reach. The dialog stays inside the window and scrolls, and the
  control it focuses first is scrolled into view; the Load dialog keeps its
  title and buttons in view while its text scrolls.
- Fixed: Web app: a question that replaces an open one in the app's dialog now
  takes the focus as a newly opened dialog does, so Escape and Tab work in it
  and closing it returns the focus to where it was before.
