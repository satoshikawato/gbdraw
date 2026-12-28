- Fixed: a GenBank or EMBL file whose feature table Biopython's parser stops
  on (for example an unquoted continuation line before a feature's first
  qualifier) is refused as unreadable with a message naming the problem,
  instead of an empty "Unexpected error" (OV-4075).
- Fixed: an empty line inside a GenBank feature table no longer drops the
  tab-indented features after it (OV-4076).
- Changed: when a record selector picks one record of a GenBank or EMBL
  file, an error in the feature lines of the other records no longer stops
  the read, and an invalid selector is reported before an unreadable file. A
  Linear LOSATP comparison still reads the proteins of every record of each
  compared file (to size its search), so an unreadable record there still
  stops that comparison.
- Changed: accented letters and other non-ASCII text in a record's features
  read the same whatever the feature lines of the other records of its file
  hold, with or without a record selector: on a system whose locale encoding
  is not UTF-8 (such as Windows), a UTF-8 record keeps its text when the
  feature lines of another record of the file were saved in that locale
  encoding.
- Changed: gbdraw keeps the features of GenBank and EMBL files in an
  internal feature table as it reads them, parsing each feature once; the
  features and every figure are the same.
- Changed: gbdraw reads GFF3 files with its own reader and no longer needs
  bcbio-gff to run, on the command line or in the Web app; GFF3 files read
  the same features as before, except as the Fixed entries below say.
- Changed: the Web app's open source notices list bcbio-gff for the GFF3
  parsing rules gbdraw's reader ports, no longer as a bundled wheel, and now
  show its license text, the Biopython License Agreement, which the Biopython
  row links too; the gbdraw wheel, source archive and conda package carry
  that text as `LICENSE_BCBIO_GFF.txt`.
- Fixed: three kinds of GFF3 row no longer make gbdraw refuse the whole
  file: a "." attributes column reads as no attributes (OV-4785); a child
  outside each of the rows that share its parent's ID (a trans-spliced gene,
  such as NCBI writes in plant organelles) goes to the feature of those rows;
  and a row whose start is past its end is left out, and the input summary
  says so once per record, naming the first three such rows, on the command
  line, in Python and in the Web app; a sequence whose rows are all left out
  is still drawn, without features. The Arabidopsis thaliana TAIR10.1 genome
  from NCBI now loads (OV-4098).
- Fixed: a GFF3 Parent names a feature on its row's own sequence. Gene IDs that
  repeat on two sequences (per-contig gene predictions concatenated) no
  longer draw one sequence's CDS on the other and lose features there
  (OV-4793); children of one missing parent on two sequences stay on their
  own sequences instead of a sequence chosen anew on each run, and children
  on two names of one sequence (such as `gi|9626243|ref|NC_001416.1|` and
  `ref|NC_001416.1|`) get it under the same name on each run (OV-4791); and
  a multipart feature whose rows name two parents is joined once, with each
  part once and in order, under each parent (OV-4794). A row whose parent
  ID is only on another sequence stays on its own sequence instead of being
  drawn on the other one (OV-4867); when the FASTA file has no sequence of
  its own, the row is left out and the warning of left-out GFF3 rows names
  it.
- Fixed: a GFF3 row that names a parent missing from the file beside another
  parent, or names one parent twice, is drawn once: such files (for example
  a prediction filtered to mRNA and CDS rows) were refused by `gbdraw linear`
  or drew a CDS joined to itself (OV-4866). A file whose Parent values form a
  cycle loads, each row once, instead of failing with a recursion error
  (OV-4869).
