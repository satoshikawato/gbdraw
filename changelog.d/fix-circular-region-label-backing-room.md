- Fixed: Circular feature labels that make way for a region label now keep clear
  of the label's backing as well as its letters. Where the backing reached past
  the 3 px label spacing, a region label the feature labels had made way for could
  still be drawn unbacked over leader lines and warned of overlaps.
