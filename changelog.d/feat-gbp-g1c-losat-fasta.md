- Performance: On the command line and in Python, nucleotide and translated LOSAT and BLAST+ searches (LOSATN and
  TLOSATX, BLASTN and TBLASTX) of `gbdraw circular` and `gbdraw linear` use less memory on large genomes: the FASTA
  given to the search is written a part at a time. A genome that several searches in a row compare, such as the
  reference of every comparison ring, is written once. The search results and the search results saved in a Session
  stay the same.
