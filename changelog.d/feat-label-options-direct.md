- Added: `--qualifier_priority` in `gbdraw circular` and `gbdraw linear` now
  also accepts direct rules such as `CDS=gene,product`, repeatable per feature
  type; TSV files still work (not combined with rules), and saved Sessions keep
  the rules.
- Added: in Python, `LabelOptions(show=True)` draws labels in Circular and
  Linear diagrams (`show` is keyword-only). `False` draws none; a scope name
  such as Circular `"both"` or Linear `"first"` picks which labels appear.
  `labels.circular.scope` and `labels.linear.scope` in `config_overrides` still
  work when `show` is `None` (the default).
