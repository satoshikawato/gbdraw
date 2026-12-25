- Fixed: Web app: loading a Session now checks each drawing's saved Results the way the drawing shows them. A saved
  diagram that a drawing could not show (a Result without the layout data of its Legend and title, one that holds a
  Legend row twice, or one whose canvas cannot be fitted) is left out and listed in the Load dialog by the drawing's
  name, instead of loading silently and failing with a Generation Error, or showing the Legend without its saved
  edits, once the drawing is opened.
- Fixed: Web app: when Load leaves out the saved Results of a drawing other than the one it shows (for example
  because their feature list could not be read), that drawing now keeps its input files and the settings of its saved
  diagram, so Generate there draws the diagram again. Before, the drawing lost its GenBank file and those settings.
- Fixed: Web app: a Session in which a drawing holds a saved request of the other diagram mode (for example a Linear
  drawing whose request says Circular) no longer loads without notice or ends with an error message about something
  else. Load now lists the drawing in the Load dialog by its name, leaves out its saved diagram, Results, feature list and run
  metadata, and keeps the drawing with its settings; the other drawings load unchanged. When the file saves no input
  files for that drawing (as the command line and the Python API write it), the row says that the input files are left
  out too and asks you to choose them again.
- Fixed: a Session 51 file in which a drawing's saved request names a mode that is a list or an object now stops the command line
  and the Python API with a Session-format error instead of a Python `TypeError`.
- Fixed: Web app: a Session whose drawings share a name, or in which a drawing has no name, no longer loads with those
  names kept without notice. Load keeps the first drawing's name, gives each later drawing of the same name a free
  name such as "Plot copy", and a drawing with no name a name of its own, and lists each in the Load dialog, so a
  Session saved afterwards is one that the command line and the Python API read. They still refuse the original file.
- Fixed: Web app: when Load leaves out a drawing's saved Results and the feature information of that drawing cannot be
  read either, the Load dialog no longer adds the row "Features: ... the SVG preview stays, and the next Generate
  restores it." Before, it said so although no preview stayed; it now lists the left-out Results only.
- Fixed: Web app: the drawing bar's rename now refuses, and Load renames, every drawing name that the command line and
  the Python API refuse. A name of only invisible separators (U+001C to U+001F or U+0085) counts as no name, and names
  that are equal after case folding, such as "Straẞe" (with a capital sharp s) and "Strasse", count as one name. Before,
  the rename admitted them and Save wrote a Session that the command line and the Python API refuse. Load words a name
  that counts as none with the no-name row, and its rows quote a drawing's name as the drawing bar shows it.
- Fixed: Web app: in a language other than English, the Copy to another drawing dialog now names an existing drawing
  as the drawing bar does. A drawing with its default name, such as "Linear", was listed and named in the dialog's
  sentences in English (for example "Linear" where the bar shows "直鎖状" in Japanese); a renamed drawing is named as
  before.
