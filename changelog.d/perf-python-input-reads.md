- Fixed: in the Web app, Cancel while a long FASTA input is read now stops at the next 1 MiB it reads, so the
  diagram engine stays ready, instead of restarting the engine when the reading takes more than 3 seconds. A
  GenBank, EMBL or GFF3 record with many features can still take longer to stop.
