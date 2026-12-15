- Fixed: A depth file with a position far past the record, such as a row at position 2,147,483,648 or a bedGraph row
  ending there, no longer makes gbdraw allocate gigabytes of memory before it draws: the memory a depth file takes now
  follows its rows, not its largest position. A position past 9,223,372,036,854,775,807 is
  refused with one error line that names the file and the column, instead of a Python traceback, and a position that
  is not a whole number no longer prints a numpy warning beside its refusal.
- Performance: Reading a large `samtools depth -a` file takes less peak memory (a 113 Mbp file: 808 MiB to 714 MiB).
