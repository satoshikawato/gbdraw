- Fixed: In a Linear row of windows (two or more units, at least one a window), when definitions are not locked to a left-aligned
  column (**Lock Definition Column** off, the default of the CLI and the Python API), the row's name and its list of
  windows now keep the definition gap from the mark at the first window's left edge. Before, a dashed mark could touch
  the list at the default feature height, and a bar left only a short gap.
