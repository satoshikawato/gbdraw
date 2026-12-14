- Fixed: A typed scale interval too small for the figure no longer draws its scale marks so close together that
  they merge into a solid band. Circular rings and both Linear rulers (`--scale_style ruler`, with or without
  `--ruler_on_axis`) draw the marks at the first of 1, 2, 5, 10, 20, 50, ... times the typed interval whose marks
  keep a gap of at least one mark width, and a WARNING (input summary code `scale_marks_thinned`, also shown on the
  Web) names the record and the interval drawn. The typed value stays as typed in the request and the Session.
  Automatic intervals draw as before. Where the marks are drawn wider apart, the numbers follow the marks drawn: on a
  4.6 Mbp Circular map at `--scale_interval 5000`, for example, they move from every 0.25 Mbp to every 0.2 Mbp.
- Fixed: On a Circular ring that closes, the last scale mark is left out when it would stand within one mark width
  of the mark at the origin, and the Linear scale ruler leaves out its end mark when it would stand within one mark
  width of the mark before it.
- Fixed: The Linear ruler on the record axis (`--ruler_on_axis`) no longer writes a number at every scale mark where
  the numbers would run into each other. Like the ruler under the records, it numbers every 1st, 2nd, 5th, 10th,
  ... mark counted from 0, the first step whose numbers keep apart in each wrap row; every mark keeps its line. The
  figure leaves room only for the numbers the ruler writes, so a dense typed interval no longer widens the figure or
  takes minutes to lay out.
