- Fixed: A specific color rule whose qualifier key is written in another
  letter case or with spaces around it, such as `Hash`, `HASH`, or `Product`,
  now colors its features and adds its Legend row, in the command line and in
  the Web app, as `hash` and `product` do. Before, such a rule colored nothing
  and gave no warning. A feature whose keys differ only in case, such as a
  GFF3 `Note` and `note`, is read as one key with the values of both, so the
  Web rule editor shows a match exactly when Generate colors the feature. A
  table that writes one key two ways (`Product` and `product`) now applies
  its rows in table order, so the earlier row can color a feature that the
  later one colored before. The built-in COG and Plastid tables' `note` rows
  now also read a GFF3 `Note` attribute, so a GFF3 file is colored as its
  GenBank form is.
