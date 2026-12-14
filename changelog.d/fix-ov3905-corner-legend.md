- Changed: A Circular corner Legend (`upper_left`, `upper_right`, `lower_left`,
  `lower_right`) now always stays at its corner's height: its top lines up with
  the top of the circle and its labels at an upper corner, and its bottom with
  their bottom at a lower corner. When the corner is taken, the Legend first
  slides sideways into free room on its side, and otherwise moves out only as
  far as it must to clear what lies at that height, so the canvas grows
  sideways instead of upward or downward. The CLI, the Python API, and the Web
  app place it the same way.
