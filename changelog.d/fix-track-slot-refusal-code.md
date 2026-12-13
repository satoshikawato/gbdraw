- Fixed: A Python or Session request whose track slots or Axis index gbdraw refuses (for example a Circular slot
  with `side=inside` that the Axis index places outside) now fails with a track setting error code instead of an
  error without one, and the Web app names it as invalid track settings. A refusal that already named the setting
  at fault, such as a Dinucleotide that is not two letters or a negative annotation lane gap, still names it.
