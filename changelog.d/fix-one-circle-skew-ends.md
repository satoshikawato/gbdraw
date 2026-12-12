- Fixed: a record shorter than a track's window (not a region of a longer
  record; the mitochondrion on one circle with a eukaryote's chromosomes, or
  any record drawn with a longer `--window`) now draws its GC content, GC
  skew, depth and feature density as one value over the whole record. GC content and GC skew drawn as deviation
  from their mean then lie flat on their baseline. Before, the record's windows
  read some of its bases twice, or only part of the record, and the GC skew of
  the mitochondrion on one circle showed as thin full-height spikes; a series
  of one value could also be drawn out to the track's edge.
