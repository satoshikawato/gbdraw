- Changed: the Web app writes the LOSAT FASTA of a record window across the
  origin, and of a file its browser reader cannot read, as `gbdraw` on the
  command line writes it (`>` and the record ID, sequence in upper case), so
  a Session saved by the command line for such a window reuses its saved
  LOSAT results in the Web app. A Session saved by the Web app before this
  change that holds a nucleotide LOSAT result for such a window runs that
  search once more at its next Generate, with the same rows.
