- Added: LOSATP Pairwise matches can be drawn over only the parts of two
  proteins that align. **Match extent** **Aligned regions (HSP)** in the Web
  app's LOSATP Settings (command line `--losatp_match_extent hsp`, Python
  `LinearComparisonOptions(match_extent="hsp")` or
  `LosatSearchOptions(losatp_match_extent="hsp")`) draws every aligned region
  (HSP) of a protein pair over the codons it aligns, so a shared domain shows as
  a band over that domain instead of a band across both whole CDSs. A band
  that crosses an intron or the origin of a circular record is split there,
  and one that a crop cuts ends at the same aligned position on both proteins,
  both by the alignment. Thresholds apply to
  each HSP, and Pairwise display max hits still counts partner proteins. This
  runs a LOSATP search of its own, whose raw rows (Save Raw LOSAT TSV,
  `--losat_output_dir`) carry each alignment as a 13th column, BTOP. A CDS
  whose location does not hold its protein codon for codon is drawn whole, with
  an INFO line. **Whole CDS** (`cds`) stays the default and draws as before.
  See [LOSATP Pairwise match extent](./docs/REFERENCE/comparison-programs-thresholds-and-results.md#losatp-pairwise-match-extent).
