- Fixed: Web app: loading a Session now checks each drawing's saved Results the way the drawing shows them. A saved
  diagram that a drawing could not show (a Result without its layout data, or one that holds a Legend row twice) is
  left out and listed in the Load dialog, instead of loading silently and failing with a Generation Error, or showing
  the Legend without its saved edits, once the drawing is opened.
- Fixed: Web app: when Load leaves out the saved Results of a drawing other than the one it shows (for example
  because their feature list could not be read), that drawing now keeps its input files and the settings of its saved
  diagram, so Generate there draws the diagram again. Before, the drawing lost its GenBank file and those settings.
