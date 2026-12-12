- Fixed: the Hepatoplasmataceae similarity-group Gallery example now names
  each genome by species and strain (for example *Ca.* Hepatoplasma vulgare
  Av-JP) above its accession and length, as the collinear example of the same
  five genomes does. Its Session now holds the record files that its tutorial
  offers for download, including the pinned NZ_CP006932.1 revision, so the
  products in its popups match a reader's run.
- Fixed: the human mitochondrion, phage lambda, and majanivirus Gallery
  Sessions now hold the same record files and color tables that their
  tutorials offer for download. Their figures look the same as before.
- Fixed: refreshing a stored Gallery Session after its stored protein
  comparisons were reopened stopped with an invalid-input error, because the
  Web file bindings still named the removed comparison files.
- Fixed: the card commands and tutorials of the majanivirus and both
  Hepatoplasmataceae Gallery examples now carry the limit of 5 hits per
  protein for similarity groups that their Sessions draw with, so a reader's
  run gives the published group paths.
- Fixed: in the Web app, the Auto option of the LOSAT Execution setting now
  names the mode Auto runs, whichever mode is selected, and Parallel runs and
  Threads per run show the plan of the mode that runs. Before the first
  comparison search on a page that can run threaded LOSAT it read "Auto
  (serial)". Where Auto runs serial, Threads per run showed a thread count that
  the serial run does not use; it now shows "(1 effective)" beside the chosen
  count and stays editable.
