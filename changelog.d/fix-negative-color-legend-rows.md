- Fixed: A GC content or Depth track with a negative colour now shows two Legend
  rows, `<name> (+)` and `<name> (-)`, when it draws below its baseline, so the
  negative colour is named like GC skew's. A track that stays above its baseline
  keeps one row.
- Fixed: in the web app, a Legend edit of a GC skew, GC content or Depth row
  no longer makes Generate refuse the figure when the track changes between
  one row and its `(+)` and `(-)` rows (for instance a GC skew track whose two
  colours become equal), also when the track shares its name with another row
  (OV-4817).
- Fixed: a GC content, GC skew or Depth track whose negative colour is its own
  colour in another spelling, such as `rgb(161, 161, 161)` or `#a1a1a1ff` for
  `#a1a1a1`, draws one path and one Legend row, as the web app does.
