- Fixed: Two different features that share a feature hash keep their own
  feature IDs after a crop or Linear windows separate them, so a hash color
  rule colors the feature it names and the Sequence tab of the Web app opens
  for it; before, the drawing, the Features list and the source catalog could
  name the feature differently, and the rule colored nothing.
- Fixed: In the Web app, color, visibility and label rules on a qualifier
  without a value, such as `/pseudo`, match in the preview as Generate matches
  them; before, the preview matched no feature.
- Changed: The Web app matches color, visibility and label rules, and writes
  the color rules of a group color edit, over the features Generate drew
  from, so a `location` or `record_location` rule is answered for a cropped,
  reverse-complemented or rotated record, and a Label TSV load with such a row
  applies instead of being declined.
- Fixed: In the Web app, a Session saved with its figure but without the
  settings it was drawn from still takes color edits, Legend row joins, Label
  TSV loads and color and visibility rules on the features it shows, as
  before this release; they are matched over the features the Session stores.
  A Feature visibility rule on `location` or `record_location` now applies to
  such a Session instead of being declined.
- Changed: When two features of one record share a feature hash and a crop
  keeps only one of them, the kept feature keeps the ID the whole record gives
  it (`<hash>~<n>`) instead of the bare hash. A `hash` color rule saved from
  such a crop as `^<hash>@record-1$`, in a color table or a Session, no longer
  colors it; the Web app shows the feature's current ID to enter instead. A
  rule saved from the whole record now colors the feature in the crop too.
  Two features of one record share a hash rarely: in about one genome of 340
  with 5,000 features.
