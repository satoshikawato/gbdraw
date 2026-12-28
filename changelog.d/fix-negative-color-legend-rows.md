- Fixed: A GC content or Depth track with a negative colour now shows two Legend
  rows, `<name> (+)` and `<name> (-)`, when it draws below its baseline, so the
  negative colour is named like GC skew's. A track that stays above its baseline,
  or whose negative colour paints nothing (`none`, `transparent`, alpha 0), keeps
  one row.
- Fixed: in the web app, a Legend edit of a GC skew, GC content or Depth row
  no longer makes Generate refuse the figure when the track changes between
  one row and its `(+)` and `(-)` rows (for instance a GC skew track whose two
  colours become equal), also when the track shares its name with another row
  (OV-4817).
- Fixed: a GC content, GC skew or Depth track whose negative colour is its own
  colour in another spelling, such as `rgb(161, 161, 161)` or `#a1a1a1ff` for
  `#a1a1a1`, is shown as one colour, with one Legend row, as the web app does.
- Fixed: a GC skew track whose low colour paints nothing (`skew_low` `none` in
  a default colours file) now shows one Legend row instead of a second row with
  no swatch.
- Fixed: in the web app, a GC content or GC skew colour set to `none` and then
  to a colour is drawn at once, instead of staying undrawn until Generate.
- Fixed: in the web app, a palette change paints GC skew in every row of a
  wrapped Linear figure, not only in the first row.
