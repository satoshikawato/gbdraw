- Fixed: Circular labels moved off a corner Legend no longer cross their
  leaders. The labels that make room for a Legend in a corner move only where
  their leaders stay clear and no label overlaps another; where no such place
  exists they stay where they were placed and the Legend is placed clear of
  them. This happened, for example, with outer labels and a lower-left Legend
  on a mitochondrial genome, in the command line and the web app alike.
