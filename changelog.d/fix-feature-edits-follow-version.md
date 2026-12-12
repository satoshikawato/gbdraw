- Fixed: Web: after you replace a file in a Circular or Linear File card with a
  new version of the same record (the same accession, for example
  `NC_000913.3` with `NC_000913.4`), the next Generate keeps your feature edits
  (label text, color, visibility, stroke, placement) on the matching features
  of the new version instead of dropping them all. An edit is dropped only when
  its feature is gone or shares its type, location, and strand with another
  one.
