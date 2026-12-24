- Fixed: A Session replayed with the Python API (`render_session_drawings`) now
  gets the derived protein entry (`losatDerivedCache`) of the Similarity groups
  or collinear blocks it draws. A Session that `gbdraw linear --losat losatp
  --losatp_mode collinear --session_output` saved got none, and a Web Session
  whose LOSATP mode was changed after Generate got an entry in the new mode, or
  none. The figure did not change.
- Removed: `gbdraw.api.CurrentRequestArtifacts.protein_source_mode`. The mode of
  stored protein results now comes from the results themselves (collinear
  blocks or similarity groups), and a LOSATP search sets its own mode, so the
  field is no longer needed. Passing it raises `TypeError`.
