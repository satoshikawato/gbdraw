- Changed: in the Web app, the **Load this file?** dialog says what Load
  cannot use in plain words, without places in the file. Saved values that
  cannot be used are grouped into one line for each kind of value and what
  Load does with them, with the count, or with the stored value when there
  is one ("Feature stroke colors: 16 saved values cannot be used; the
  defaults are used instead."); a setting is named as the Settings panel
  names it. The places in the file, for a bug report, are under a closed
  **Details** below the list.
- Changed: error messages name three settings as the Settings panel shows
  them: **Minimum Identity** (was "Identity"), **Minimum Length** (was
  "Alignment length"), and **LOSATN task** (was `losatn_task`).
- Fixed: Web error messages no longer show an internal key such as
  `losatp_mode`, `start`, or `legend` where they name what to change.
  Each such part names the control or panel as the page shows it
  (**LOSATP mode**, **Start**, **Legend**, **Reference gencode**,
  **Query FASTA**, **Normalize Record Lengths**, ...); a part about a value
  that nothing on the page sets is left out.
