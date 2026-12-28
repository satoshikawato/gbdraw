- Performance: in the Web app, the diagram engine reads each chosen input
  where it lies, a range at a time, instead of copying the whole file into
  its own memory first. Large inputs no longer hold a full copy in memory
  while a figure is drawn, and Generate starts reading
  without waiting for the copy. Figures do not change.
