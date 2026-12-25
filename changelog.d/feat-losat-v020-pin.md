- Changed: `gbdraw setup-losat` now installs LOSAT v0.2.0, the published release, in place of v0.1.0, and command-line
  comparisons use it. Run `gbdraw setup-losat` once more after the update; the v0.1.0 it installed before is no longer used.
- Added: `gbdraw setup-losat` installs LOSAT on Linux arm64 (aarch64) as well.
- Changed: the Web app's comparison searches run LOSAT v0.2.0 (tag `v0.2.0`), the same release the command line
  installs, in Serial and Threaded execution alike.
- Changed: TLOSATX searches no longer accept genetic code 32. NCBI BLAST+ and LOSAT do not read it, so a command-line
  search with it stopped inside LOSAT. gbdraw now refuses it before any search, with the codes it reads (1–6, 9–16,
  21–31, 33), on the command line and in the Web app; Generate names the field of a saved Session that holds it.
- Fixed: a Linear Session saved by the gbdraw 0.12 or 0.13 Web (Sessions 27–30) that compared its records with LOSATN
  or TLOSATX now redraws its comparisons under `gbdraw linear --session` and `gbdraw render --session`, which search
  again; before, the replay drew no comparison and gave no warning.
- Fixed: the replay of such a Linear Session draws every record of a file that holds several records, with none
  chosen, side by side in its row and compares each with the next row, as the Web app does; before, it dropped the
  file's other records and their comparisons without a warning. As in the Web app, the sequence's crop and windows
  apply to its first record and its reverse complement to every record, and its uploaded comparison table compares its
  first record with the first record of the next sequence. It leaves out an added sequence that holds no file, and
  refuses a GFF3 sequence that holds only its GFF3 file or only its FASTA file, naming the sequence, as the Web app's
  Generate does.
- Fixed: in the replay of such a Linear Session, a comparison table uploaded on any sequence compares that sequence
  with the next one, as in the Web app. Before, a table on a sequence that followed one without a table compared the
  wrong pair of sequences. A table on the last sequence has no next sequence and is not drawn, as in the Web app. A
  table on a sequence followed by one that holds no file is not drawn either.
- Fixed: such a Linear Session saved with "Run LOSAT" selected and an uploaded comparison table left on a sequence now
  replays as the Web app draws it: the search runs and the leftover table is not drawn.
- Fixed: such a Linear Session with LOSATP selected and a single record now replays from the command line as the Web
  app draws it, the record with no comparison, instead of stopping with an error.
- Fixed: in the Web app, when a Linear card holds a file of several records with none chosen and Generate gives
  each record its own card, the records keep the card's reverse complement on every record and its crop on the first
  record, whether a loaded Session set them or they were typed in the card. Before, Generate dropped both without a
  word. A file uploaded into a card still starts its records with no crop and no reverse complement.
- Fixed: in the Web app, Generate after Clear comparison on a loaded Session's saved Linear comparison gives each
  record of a card that draws a file of several records, with none chosen, its own card, as Generate does for a
  comparison set in the controls, so a crop set on that card goes to its first record. Before, Generate refused the
  crop and asked to choose a record.
- Fixed: in the Web app, a Generate that is cancelled or fails no longer leaves a Linear card that draws all of a
  file's records split into one card per record; the card is whole again, as it was before Generate. A Generate that
  stops to ask for missing BLAST tables keeps the record cards, so a table chosen there stays with its pair.
- Changed: the precomputed TLOSATX tables of the metazoan mitochondrial examples (zebrafish, fruit fly and nematode
  against human mtDNA) are now what LOSAT v0.2.0 writes, and the figures drawn from them in the Circular
  comparison-ring tutorial and the conservation-ring guides show slightly different rings: the filters still keep
  106 hits, but the zebrafish ring has 66 arcs instead of 68, the fruit fly ring 25 instead of 24 and the nematode
  ring 15 instead of 14, so a few short arcs appear, disappear or move.
