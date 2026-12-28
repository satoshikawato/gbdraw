- Performance: gbdraw reads a gzip input's compressed bytes 8 MiB at a time instead of 64 KiB, in the command
  line and the Web app alike: a 75 MB `chr1.fa.gz` is read in 11 calls instead of 1,155. In the Web app each call is
  one read from the browser's file, so fewer calls leave less work for the gzip inputs the browser reads in place.
- Fixed: in the Web app, Cancel during the reading of a long input now stops it at the next 1 MiB block, so the
  diagram engine stays ready, instead of waiting for the whole file and then restarting the engine.
- Fixed: in the Web app, the sequence of an input larger than 2 GiB can be read at any position; before, a read
  past 2 GiB failed with an `OverflowError`.
