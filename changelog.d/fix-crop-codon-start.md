- Fixed: A region crop that cuts the 5' end of a CDS now moves its reading
  frame (`/codon_start`, or the GFF3 phase) with the cut. Before, a cut CDS
  without `/translation` was translated in the wrong frame for a protein
  comparison, or left out when its first codon read as a stop. Feature popups
  and the cropped GenBank file show the moved `/codon_start`.
