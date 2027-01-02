- Fixed: Circular feature labels that make way for a region label now keep clear
  of the label's backing as well as its letters. Where the backing reached past
  the label spacing (3 px by default), a region label the feature labels had made
  way for could still be drawn unbacked over leader lines and warned of overlaps.
- Fixed: a Circular region label that moves along its region now ranks its
  places first by what would stay drawn over its letters: another region label's
  letters (or backing), feature labels' letters where those cannot make way for
  it (a record with radial or turned feature labels), and each leader line it is
  drawn across without its backing (where it meets letters that stay, or where
  the letters or backing of a label that does not make way for it meet its
  backing). Leader lines it is drawn in front of on its backing, and feature
  labels that make way for it, count only after those. It could stop where
  feature letters stood within its backing, over fewer leader lines where other
  letters kept its backing off, or over feature letters where, once those made
  way, another region label kept its backing off, and was then drawn unbacked
  across the leader lines and warned of overlaps; or it took a place over another
  region label's letters before one in front of two leader lines.
- Fixed: the backing of a Circular region label in radial or tangent straight
  text keeps its full padding on every side but the one toward its mark. At many
  angles, where the label stood close to its mark, one side along the radius (a
  long side of radial text, an end of tangent text) was padded only as far as the
  gap to the mark.
