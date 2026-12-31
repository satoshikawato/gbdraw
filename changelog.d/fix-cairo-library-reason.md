- Fixed: when CairoSVG is installed but the cairo system library cannot be
  loaded, PNG, PDF, EPS, and PS export now reports that the library could not
  be loaded, with conda-forge and Debian/Ubuntu install instructions, instead
  of saying CairoSVG is not installed.
- Changed: `--help` now gives TSV columns and examples for styling and
  annotation table options, defaults for `--gc` and `--skew`, the install
  command for `-f`, and task choices for `--losatn_task`; `gbdraw --help` and
  `README.md` link to `docs/RECIPES.md`, which adds a recipe for labeling named
  genes.
