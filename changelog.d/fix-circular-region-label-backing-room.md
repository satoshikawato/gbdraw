- Fixed: Circular feature labels that make way for a region label now keep clear
  of the label's backing as well as its letters. Where the backing reached past
  the label spacing (3 px by default), a region label the feature labels had made
  way for could still be drawn unbacked over leader lines and warned of overlaps.
- Fixed: a Circular region label that moves along its region now keeps the room of
  its backing where leader lines run behind its letters. Where the backing reached
  past the label spacing (3 px by default), it could stop where feature letters
  stood within its backing, so it was drawn unbacked over the leader lines and
  warned of overlaps. Labels with no leader lines behind them are placed as before.
