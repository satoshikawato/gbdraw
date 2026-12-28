- Fixed: on a Circular figure whose scale stands between the features and the
  inner labels (for example `--separate_strands --track_type spreadout
  --labels both`), inner feature labels are no longer drawn over the scale's
  numbers. The inner labels move just inside the numbers when that adds no
  overlap, crossing leader, leader through another label's letters or
  region-label warning; with the default `auto`
  protection also when that puts them on GC content, GC skew, depth,
  conservation ring or annotation paint, where they get a box. With
  `--label_protection none`, `halo` or `box` they move only when that puts no
  inner label on track paint it was not on. Otherwise they are placed as
  before.
- Changed: Circular `--label_protection` has a new default, `auto` (web app
  **Label Protection** **Auto**): a white box, as `box` draws it, behind each
  inner label whose letters lie on a data track (GC content, GC or AT skew,
  depth, feature density, a conservation ring, the outline or line of an
  annotation mark, or the lines of a hatched band or highlight), so the letters
  stay readable there. A label that lies only on the plain fill of an
  annotation band or highlight gets no box. No other label
  gets a box, the boxes move
  no label or track, and a box leaves a hole where a region label or a scale
  number lies under it. `--label_protection none` draws no box. A Session or
  request saved before this release, which does not state the protection,
  replays with `none` as it was drawn, its inner labels kept off paint they
  were not on.
- Fixed: a Session or request that stores its whole configuration keeps the
  label protection (`box`, `halo`) and the GC content and depth axis label
  style it was drawn with after one more setting is changed in the web app,
  after a re-save, and when a v0.14.5 Session drawn with
  `--definition_font_size` is replayed. These styles were read as the old
  defaults (no box, numbered ticks) before.
