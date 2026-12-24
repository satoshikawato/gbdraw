- Fixed: When several records share one circle (Circular `--one_circle`, or the one-circle layout in the Web app),
  the GC skew track, and the GC content track in deviation mode, draw every record about one baseline and on one
  scale, read from the windows of all the drawn records. Before, each record was centred on its own mean, so a
  contig whose skew lay wholly on one side looked half positive and half negative. Figures of one record, a grid
  of circles and Linear diagrams are unchanged.
