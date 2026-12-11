- Fixed: A Circular corner Legend (`upper_left`, `upper_right`, `lower_left`,
  `lower_right`) that does not fit beside the circle and its labels now moves
  out only as far as it must to clear them, so the canvas grows by that much
  instead of by a whole Legend-wide column with an empty area beside it. The
  same placement is used by the CLI, the Python API, and the Web app.
