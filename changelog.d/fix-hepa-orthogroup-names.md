- Fixed (Gallery): the Hepatoplasmataceae similarity-group example now names
  each genome by species and strain (for example *Ca.* Hepatoplasma vulgare
  Av-JP) above its accession and length, as the collinear example of the same
  five genomes does. Its Session now holds the record files that its tutorial
  offers for download, including the pinned NZ_CP006932.1 revision, so the
  products in its popups match a reader's run.
- Fixed (Gallery): the human mitochondrion, phage lambda, and majanivirus
  Sessions now hold the same record files and color tables that their
  tutorials offer for download. Their figures look the same as before.
- Fixed (Gallery tooling): refreshing a stored Gallery Session after its
  stored protein comparisons were reopened stopped with an invalid-input
  error, because the Web file bindings still named the removed comparison
  files.
- Fixed (Gallery): the majanivirus and the collinear Hepatoplasmataceae card
  commands and tutorials now carry the limit of 5 hits per protein for
  similarity groups that their Sessions draw with, so a reader's run gives the
  published group paths.
- Fixed (Web): the Execution setting's Auto now shows the mode Generate runs,
  and Threads per run and Parallel runs show that mode's plan. Before the
  first comparison search on a page that can run threaded LOSAT it read
  "Auto (serial)"; where Auto runs serial, Threads per run still offered a
  thread count that the serial run does not use.
