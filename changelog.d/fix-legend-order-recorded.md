- Changed: A Session saved by the Web app now records, for each drawing,
  whether you put the Legend rows in an order of your own with Move or Sort,
  or with Keep both, which lists the new row right after the row whose name
  you gave a feature (`editorState.legend.orderEdited`); Default order clears
  the record, and
  Undo and Redo keep it with the rows. A Session without it loads as before,
  and the command line and the Python API load Sessions that hold it
  ([Session and request compatibility](./docs/REFERENCE/session-and-request-compatibility.md)).
- Fixed: In the Web app, a color rule that adds a Legend row now keeps the
  order you set with Move or Sort: the added row goes last, and the redraw and
  Generate keep it there; before, they could lose your order. In a Legend
  whose order you have not changed, the added row appears where Generate
  draws it; before, a rule added again after Clear All could be listed after
  the GC content rows.
