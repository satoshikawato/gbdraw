- Changed: `gbdraw setup-losat` now installs LOSAT v0.2.0, the published release, in place of v0.1.0, and command-line
  comparisons use it. Run `gbdraw setup-losat` once more after the update; the v0.1.0 it installed before is no longer used.
- Added: `gbdraw setup-losat` installs LOSAT on Linux arm64 (aarch64) as well.
- Changed: the Web app's comparison searches run LOSAT v0.2.0 (tag `v0.2.0`), the same release the command line
  installs, in Serial and Threaded execution alike.
- Changed: TLOSATX searches no longer accept genetic code 32. NCBI BLAST+ and LOSAT do not read it, so a command-line
  search with it stopped inside LOSAT. gbdraw now refuses it before any search, with the codes it reads (1–6, 9–16,
  21–31, 33), on the command line and in the Web app; Generate names the field of a saved Session that holds it.
- Fixed: a Linear Session saved by gbdraw 0.14.x Web that compared its records with LOSATN or TLOSATX now redraws its
  comparisons under `gbdraw linear --session` and `gbdraw render --session`, which search again; before, the replay
  drew no comparison and gave no warning.
- Changed: the precomputed TLOSATX tables of the metazoan mitochondrial examples (zebrafish, fruit fly and nematode
  against human mtDNA) are now what LOSAT v0.2.0 writes, and the figures drawn from them in the Circular
  comparison-ring tutorial and the conservation-ring guides show slightly different rings: the filters still keep
  106 hits, but the zebrafish ring has 66 arcs instead of 68, the fruit fly ring 25 instead of 24 and the nematode
  ring 15 instead of 14, so a few short arcs appear, disappear or move.
