- Changed: Circular maps of genomes 75 kb or longer without a set figure width,
  height, or label size now draw feature labels at 14 px when they have room,
  else 8 px (`--label_rendering embedded_only` and region labels without their
  own size keep 8 px). Earlier Sessions without a set size show their saved
  figure; the next Generate can draw 14 px. Pass `--label_font_size 8` to keep
  8 px.
