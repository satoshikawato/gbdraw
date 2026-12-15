- Fixed: a GenBank or EMBL file whose feature table Biopython's parser stops
  on (for example an unquoted continuation line before a feature's first
  qualifier) is refused as unreadable with a message naming the problem,
  instead of an empty "Unexpected error" (OV-4075).
- Fixed: an empty line inside a GenBank feature table no longer drops the
  tab-indented features after it (OV-4076).
- Changed: when a record selector picks one record of a GenBank or EMBL
  file, the feature tables of the other records are no longer parsed: an
  error or a non-UTF-8 byte in their feature lines no longer stops the read
  or switches the whole file to the locale encoding, and an invalid selector
  is reported before an unreadable file.
- Changed: gbdraw keeps the features of GenBank and EMBL files in an
  internal feature table as it reads them, parsing each feature once; the
  features and every figure are the same.
