- Removed: `gbdraw.api.CurrentRequestArtifacts.protein_source_mode`. It no
  longer changed anything: the mode of stored protein results comes from the
  results themselves (collinear blocks or similarity groups), and a LOSATP
  search sets its own mode. Passing the field now raises `TypeError`.
