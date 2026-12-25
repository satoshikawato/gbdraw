- Fixed: Web app: loading a Session now checks each drawing's saved Results the way the drawing shows them. A saved
  diagram that a drawing could not show (a Result without its layout data, or one that holds a Legend row twice) is
  left out and listed in the Load dialog, instead of loading silently and failing with a Generation Error, or showing
  the Legend without its saved edits, once the drawing is opened.
