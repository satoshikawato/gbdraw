- Fixed: In the Python API, windows of a Linear record that
  `resolve_request()` gives back, given again unchanged in a new request each
  under a key of its own, now take a Similarity alignment plan or alignment
  reference for the record they were cut from, as record translations for that
  record already did. Such a request was refused, also when the windows were
  given to `draw_linear()`.
- Fixed: In the Python API, a window of a Linear record that was edited before
  it was given again, or that is given again with a window of its own, is
  drawn as a record of its own and takes a record translation under its own
  key. A request that gave it one was refused. A request that gives it none,
  only a translation for the record it was cut from, is still refused, and the
  message names the missing key.
- Fixed: A Session saved from a Linear request that gives back windows of a
  record taken from earlier requests now draws the figure of the request, or
  saving it is refused with a message. Such a Session could draw two windows
  from separate requests in two rows where the request drew them side by side
  as one record, draw windows given in rows of their own as one row, or color
  features other than those a color table row colored in the request. It could
  also caption a row of windows with another record's label, or draw windows
  of a record set to different topologies (circular or linear) with other
  window edges or GC and Depth plots than the request drew. It could fail to
  draw when one window was given back with record translations for its record,
  when a feature edit or feature placement named a window read from a file, or
  when a window across the origin of a circular record was drawn linear, and
  fail to open when a region annotation named the record by its ID or as the
  only record. A region annotation that named a record by its number (`#2`)
  could land on another record or on none. This holds also for windows of a
  record that was reverse-complemented or cropped more than once before it
  was given back.
- Changed: When a Session cannot hold such a drawing, saving it is refused
  with a message instead of writing a Session that draws another figure or
  cannot be drawn. Examples are two windows of a record drawn side by side
  with a different label each, a region annotation that covers windows of a
  record written as two records, and windows given around another record with
  a comparison or a per-record Depth track that names records by their place.
  Saving a crop made in memory whose bases were changed after it was cut is
  refused too, with the diagnostic code `INPUT_INVALID`: its Session drew the
  crop without the coordinates of the record it was cut from.
- Fixed: In the Python API, a region of a record cut from a larger one (a
  window that `resolve_request()` gives back, a crop made by
  `apply_region_specs()`, or a record reverse-complemented in memory) is read
  in the coordinates of the record it was cut from when a drawing is derived
  from the request or the region is pasted into another drawing, as the
  record's axis shows them and as the documentation says. This holds for a
  region chosen by coordinates (`RegionSelection`) and for one chosen by
  feature (`FeatureRegionSelection`), and the feature edits, annotations and
  colors that come along are those of the features the region draws. Region
  6001-9000 of a window that draws 5001-15000 drew bases 11001-14000, and the
  feature at 12001-13000 of that window was refused as outside it. A feature
  that such a record draws only in part gives the part it draws, also on a
  crop that starts at base 1, where a feature across the origin of the record
  it was cut from now gives the part the crop draws; it was refused. A region
  outside the bases such a record draws is refused when it is chosen.
- Fixed: In the Python API, pasting a window that `resolve_request()` gives
  back into another drawing, or deriving a part of it, keeps the colors that
  color table rows give its features by feature hash, and leaves the colors of
  the drawing it is pasted into as they were. They were dropped.
- Fixed: A window that runs past the end of its record, which is drawn cut at
  the record end with a warning, is now captioned as drawn. Window 50001-70000
  of a 60 kb record was captioned 50,001-70,000. Beside a window at 5001-15000
  of a circular record, the 35.0 kb gap between the two had no label, and on a
  linear record the row ended with the mark of a record that goes on instead
  of the mark at the record end. A comparisons table row can name such a
  window as requested or as drawn (`50001-60000`); the drawn span was refused.
- Fixed: In the Python API, the windows of a record cropped in memory, for
  example by `apply_region_specs()`, are captioned in the coordinates its axis
  shows, those of the record it was cut from, both in the drawing and in its
  saved Session. Window 5001-15000 of a crop that starts at base 20001 was
  captioned 5,001-15,000 in the drawing, under an axis that read 25,001 to
  35,000, and 25,001-35,000 in its saved Session.
- Fixed: In the Python API, saving a Session of a Linear request whose
  comparisons cannot be drawn on its rows, such as a comparison between two
  records drawn in one row, is refused with the message the drawing gives.
  Such a Session was written and could not be drawn.
- Fixed: In the Python API, windows of two different records that were planned
  in separate requests under the same key, or under no key, are drawn in a
  Linear drawing as two records when given back together, and a Session saved
  from them draws the same figure. The windows of each record are still drawn
  together as that record, and the windows of the second record take a new
  key when another record is already drawn under theirs. They were all drawn
  as windows of one record in one row. A record translation or Similarity
  alignment plan that names that key for both records is refused with a
  message. On a Circular canvas and in separate Circular diagrams each window
  is drawn as before, with the colors its record's rows give it.
- Fixed: In the Python API, a record given beside windows that were cut from
  another record under the key that record is drawn with is drawn as a record
  of its own, and those windows are drawn as the other record. They were all
  drawn as windows of one record in one row. This holds also for each record
  of a file input that draws several records, under the key each of them is
  drawn with, and for a record that `resolve_request()` gave back and that was
  edited before it was given again. Windows cut from the record itself stay
  its windows in its row, whatever their order in the request, also when the
  record is given from a copy of its file, under another spelling of its
  path, or as read into memory, when the windows ran past its end, and when
  they were cut from a crop of the record made in memory. A color row that
  colors a feature of the windows now drawn apart only under that key, whether
  it names the feature or matches it with a pattern, given in the request or
  in a color table file, is refused with a message, also when an edit made
  after the request was built draws the windows apart; a row that colors
  features of the record drawn under the key colors them as before.
- Fixed: In the Python API, a record cropped in memory to one window of
  another record, for example by `apply_region_specs()`, and drawn in a Linear
  row with other records is drawn as the same region read from a file is
  drawn there: with the numbered window marks, the row caption with the
  window's coordinates, and the cut ends. A Session saved from it draws the
  same figure. It was drawn as a whole record of its own, and its Session drew
  another figure.
- Fixed: In the Python API, a whole record drawn reverse-complemented that
  `resolve_request()` gives back and that was then edited, for example by
  adding a feature, now draws its features in the same order as a Session
  replays them. An added feature was drawn last in the figure of the request
  but in position order after the replay, so overlapping features could stack
  differently.
- Fixed: In the Python API, a window that `resolve_request()` gives back can be
  pasted whole into a Circular drawing, and more whole records can be pasted
  into that drawing afterwards. The paste was refused.
- Changed: The refusal of a comparison that pairs records by their order
  (`-b/--blast` files, or ordered protein comparison tables) when a Linear row
  holds more than one record now carries the diagnostic code
  `COMPARISON_INPUT`, so a program can tell it from other refusals.
- Changed: The refusal of a record row position (`multi_record_positions`,
  such as `#3@1`) that cannot be read or names no record of the request now
  carries the diagnostic code `INPUT_INVALID`, as other refusals of the
  request do.
- Changed: The refusal of a region annotation whose target names no one drawn
  record (no record selector while several records are drawn, or an ID or
  number that names none or several) now carries the diagnostic code
  `ANNOTATION_TARGET`, so the Web app shows it as an annotation target error.
