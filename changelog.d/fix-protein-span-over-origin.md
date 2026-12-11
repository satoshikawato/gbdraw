- Fixed: A Linear protein comparison (LOSATP collinear, pairwise, or Similarity groups) over a circular
  record whose CDS is written as GFF3 writes a span over the origin (one part past the record's end,
  `68680..69018` on a 68,848 bp record) no longer stops with "Comparison source feature index conflicts
  with its view feature ID". The CDS reads as the join over the origin it is, as a GenBank file writes
  it, so its matches cover its two parts at both ends of the record, in the Python API, the CLI and the
  Web app. `gbdraw locate` and the Web app's Locate read such a reference CDS as that join too: the gene
  runs over the origin (`35..6` on a 40 bp record, no longer `35..46`), and a nucleotide search queries
  the whole CDS instead of its part before the origin.
- Fixed: Circular: a records-table crop of a linear record now draws its share of a feature part that runs past the record's end over the origin, as the whole record does; before, the crop cut the feature at the end or left the share out with no warning. The Web app's feature list of such a crop lists the same parts, and a Session of an edited crop that holds such a share replays the live figure. The Python API's `apply_region_specs()` leaves a part past a linear record's end out with the warning instead of cutting it at the end; set the record's topology to circular to draw it over the origin.
- Fixed: The warning that a record has no feature to draw agrees in number with what it counts ("its 1 source feature is of a type not drawn", no longer "its 1 source features are of types not drawn"), and a window of a record whose left-out feature it does not touch gives the reason a window of the record without that feature gives, not that its feature does not fit.
