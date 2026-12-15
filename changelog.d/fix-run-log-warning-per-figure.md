- Fixed: a warning that a record has no feature to draw, or that a comparison
  table draws no match, now names which drawn record (`Record #2 ...`) or table
  (`Comparison table #2 ...`) it is for when another line of the same name
  would read the same or be about another record or table, for example one file
  on two rows of a records table or two tables of one file name. Before, such
  lines could read the same and not say which was which. A file given twice
  whose lines read the same still warns once.
