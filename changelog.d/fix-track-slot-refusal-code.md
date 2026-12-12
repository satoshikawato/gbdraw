- Fixed: A Python or Session request whose track slots or Axis index gbdraw refuses (for example a Circular slot
  with `side=inside` that the Axis index places outside) is now refused as a track setting error with a code, as
  other refusals are, instead of an error without one; the Web app names it as invalid track settings.
