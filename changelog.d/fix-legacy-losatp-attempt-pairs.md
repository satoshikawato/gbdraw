- Fixed: When the CLI or the Python API replays an older Session whose Linear drawing places records in rows
  out of record order, it now reuses the saved LOSATP protein results of the record pairs its run searches
  (Pairwise and Collinear), as the Web app does, instead of searching those pairs again.
