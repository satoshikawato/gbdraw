- Changed: in the Web app, a Linear diagram now adds files in an **Add files**
  zone below the File list, as a Circular diagram does. Choose several files at
  once, or drop files or a folder on the zone: each file becomes a File card,
  a GFF3 file and the FASTA file of the same name make one card, and a dropped
  folder adds its files of the chosen input type in name order, with a line
  that says what it skipped. Every Linear File card now has a **Remove**
  button in its header (the only blank File 1 has none); it replaces the
  **Add sequence** and **Remove last sequence** buttons. In a Circular diagram,
  a dropped folder now adds its files instead of making a card named after the
  folder, **Files in this Session** is offered also while File cards show, the
  GFF3 + FASTA picker leaves out protein FASTA (`.faa`), and the zone says
  *Choose several, or drop files or a folder here.* In both modes, a folded File
  keeps the end of a long file name, with digits of equal width so that similar
  names are cut at the same place, and on a narrow sidebar its buttons move to a
  second line. See
  [Web app reference](./docs/REFERENCE/web-app.md).
