- Fixed: Linear collinear blocks with `--collinear_anchor_mode all` (Web:
  anchor mode "All hits") now read the protein hits of both search directions
  of a record pair, keeping each gene pair's strongest hit. Before, only the
  hits of the upper record against the lower one counted, so a hit found only
  from the lower record was lost and the blocks changed with the record order.
