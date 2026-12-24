- Fixed: Web UI: numbers in texts are grouped in every UI language, as the language writes them ("1,234 rows",
  "1,500 bp (auto)", "#1,000"), in the similarity and match popups, their hover rows and the exported
  interactive viewer, and in sizes, counts, durations and ordinals that were shown ungrouped before.
- Fixed: Web UI: lists of shown items, label and value lines, capped lists, Load repair notes and sentences
  that were assembled from pieces are written by the UI language as whole sentences, so a translation can
  order and inflect them; the comparison filter summary no longer shows "Identity ≥ unset%".
- Fixed: Web UI: the Marks row of a track slot names each mark by its word in the UI language (Line, Bracket,
  Band, Highlight) instead of its upper-case identifier.
- Fixed: Web UI: controls whose spoken name lacked what they show (the comparison filters and identity
  scale fields, record name and row fields, Min block genes, the Plot Title text, a record label's Show
  checkbox, the PNG DPI select, the Select region button, the BLAST TSV and Raw LOSAT TSV buttons of a
  comparison pair, the annotation Name field, the color rule patterns, the short section names of the
  settings rail and others) are named by their caption, their own text, the caption of their row or, for a
  field with no caption, its placeholder, so speech input reaches them by what they show.
- Fixed: Web UI: a file, record or typed name in a sentence moves to the next line whole when it fits there,
  instead of breaking after the first word; a choice dialog taller than a phone screen starts at its title and
  scrolls to its buttons, and a long name in it breaks inside its box.
- Fixed: Web UI: the Legend name field of the selected-features toolbar is as wide as its hint in every UI
  language (the Thai hint was cut at a phone width); where the row has no room, Apply moves to the line's end.
- Fixed: Web UI: the Depth track index error and other texts that showed English in every UI language are
  translated.
- Changed: Ring names and the Label filtering Blacklist take the Arabic comma ، between items, in the Web UI and
  in the `--label_blacklist` option of the command line, which reads the same list. `--label_blacklist` now
  also starts a new keyword at a line break, as the Web UI does, and takes a byte order mark (U+FEFF), U+0085
  and U+001C-U+001F off a keyword's ends, as it already did with spaces.
- Performance: Web UI: a record header value, a table cell or a typed list with a long run of spaces inside it
  is read at once; 100,000 spaces took about 11 seconds.
