- Added: A one-circle figure is drawn without the region annotation sets,
  depth tracks and comparisons that one circle does not draw, and each one is
  named. `gbdraw circular --one_circle`, a typed Python request
  (`gbdraw.api.render_request` with
  `CircularMultiRecordOptions(record_layout="one_circle")`) and Session replay
  (the command or `gbdraw.session.render_session`) write one warning per set or
  file (for example `cover.depth.tsv: Depth tracks are not drawn when several
  records share one circle.`) and run no ring search. In the Web app, Generate names them above the Result and in the
  **Region Annotations**, **Numeric series tracks** and **Pairwise Comparisons**
  sections; they stay in the drawing, can be edited and removed, and are
  drawn again when **One circle** is off. While it is on, the buttons that
  would add a set, a numeric series or a comparison, **Run LOSAT**, **Show Depth**
  and **Show Comparison Rings** are unavailable and say why (the two switches
  keep their values), and a **Sequence search** started before it still adds
  its set.
