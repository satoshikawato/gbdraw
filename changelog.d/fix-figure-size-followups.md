- Fixed: when a Circular figure with a requested size has a map just under that size that leaves its labels out,
  gbdraw now tries slightly larger maps before it stops because labels were not placed, and uses one that places
  them when it fits the size.
- Fixed: Web app: in a batch of Circular diagrams, a Legend row that only one diagram of the batch draws now keeps its place
  (where you moved it, if you did) when you click Generate while another diagram is shown. Before, the Generate drew
  that row below the rows of the shown diagram's Legend.
- Fixed: Web app: the first change after Generate made by importing or removing a colors, rules, label list or
  priority file (or retrying its failed import), by a color rule or Legend rename that adds, removes or moves a
  Legend row, or by a Legend rename that renames a whole palette row or brings back a deleted row, no longer counts the Legend rows and record order
  that Generate itself set as changed, so it no longer redraws the Result, or refits a figure drawn to a set size,
  for them.
