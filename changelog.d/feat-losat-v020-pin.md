- Changed: `gbdraw setup-losat` now installs LOSAT v0.2.0, the published release, in place of v0.1.0, and command-line
  comparisons use it. Run `gbdraw setup-losat` once more after the update; the v0.1.0 it installed before is no longer used.
- Added: `gbdraw setup-losat` installs LOSAT on Linux arm64 (aarch64) as well.
- Changed: TLOSATX searches no longer accept genetic code 32. NCBI BLAST+ and LOSAT do not read it, so a command-line
  search with it stopped inside LOSAT. gbdraw now refuses it before any search, with the codes it reads (1–6, 9–16,
  21–31, 33), on the command line and in the Web app; Generate names the field of a saved Session that holds it.
- Fixed: a Linear Session saved by gbdraw 0.14.x Web that compared its records with LOSATN or TLOSATX now redraws its
  comparisons under `gbdraw linear --session` and `gbdraw render --session`, which search again; before, the replay
  drew no comparison and gave no warning.
