- Fixed: A specific color rule whose qualifier key is written in another
  letter case or with spaces around it, such as `Hash`, `HASH`, or `Product`,
  now colors its features and adds its Legend row, in the command line and in
  the Web app, as `hash` and `product` do. Before, such a rule colored nothing
  and gave no warning. The built-in COG and Plastid tables' `note` rows now
  also read a GFF3 `Note` attribute, so a GFF3 file is colored as its GenBank
  form is.
