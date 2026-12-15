- Fixed: Circular feature labels that make way for a region label now keep clear
  of the label's backing as well as its letters. Where the backing reached past
  the label spacing (3 px by default), a region label the feature labels had made
  way for could still be drawn unbacked over leader lines and warned of overlaps.
- Fixed: a Circular region label that moves along its region now takes a place
  where it is drawn on its backing in front of the leader lines behind its letters
  before a place where another label's letters keep the backing off. It could
  stop where feature letters stood within its backing, or over fewer leader lines
  where other letters kept its backing off, and was then drawn unbacked across the
  leader lines and warned of overlaps. Labels with no leader lines behind them
  are placed as before.
