- Added: `gbdraw circular --record_order length` draws the records of one
  circle or of the multi-record canvas longest first, records of the same
  length in file order (default `file`). The order is decided once and saved
  as record positions, so the Session replays it and the web app opens it as
  drawn. The Python API takes
  `CircularDiagramOptions(record_order=CircularRecordOrderOptions(by="length"))`.
  `--multi_record_position` now also orders the records on one circle;
  `--record_order length` is refused beside it, beside a records table that
  gives any row an `order`, `row`, or `column` value, and for several records
  drawn as separate figures; with one record drawn and nothing else giving
  the order it changes nothing.
