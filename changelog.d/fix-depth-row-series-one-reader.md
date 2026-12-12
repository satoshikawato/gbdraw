- Fixed: Every part of the Web app now reads a custom-stack Depth row that stores no track index (the one-series row
  that Reset writes) as the first Depth series, as the editor shows it and the command line draws it. Generate could
  instead give such a row its position among the Depth rows, and Add Depth track could treat it as using no series,
  in a stack where the row had not yet been given its series.
