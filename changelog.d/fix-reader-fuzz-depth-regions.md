- Fixed: A depth file with a position far past the record, such as a row at position 2,147,483,648 or a bedGraph row
  ending there, no longer makes gbdraw allocate gigabytes of memory before it draws: the memory a depth file takes now
  follows its rows, not its largest position. A position, start or end that is not a whole number from
  -9,223,372,036,854,775,808 to 9,223,372,036,854,775,807 is refused with one error line that names the file and each
  column that holds such a value, instead of a Python traceback or a refusal that named one column by its number, and
  a position that is not a whole number no longer prints a numpy warning beside its refusal. A position covered by
  4,294,967,296 or more rows of a file whose rows go back or overlap now reads its true depth instead of a wrong mean
  or 0. Drawn depth values of other files are unchanged.
- Fixed: In the Web app, a comparisons table row whose query and subject cannot be joined (the same record, two
  records of one Linear row, or rows that are not next to each other), and `-b/--blast` files beside a Linear row of
  several records, now show the comparison input error with its message instead of an unknown error. The CLI message is
  unchanged.
- Performance: A BED depth file of overlapping rows reads three to five times faster (20,000 rows of 4 to 50 kb over
  6 Mbp: 52-79 s to 16 s).
- Performance: A depth track that shows the largest depth of each window (`--depth_track_agg max`) of a large
  per-base depth file takes less memory: peak memory of reading a 113 Mbp `samtools depth -a` file and binning it
  falls from 595-596 MiB to 492-499 MiB, and at 30 Mbp from 288-298 MiB to 271-279 MiB.
