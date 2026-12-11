- Changed: A Session saved by the Web app now records, for each drawing,
  whether you put the Legend rows in an order of your own with Move or Sort
  (`editorState.legend.orderEdited`); Default order clears the record, and
  Undo and Redo keep it with the rows. A Session without it loads as before,
  and the command line and the Python API load Sessions that hold it
  ([Session and request compatibility](./docs/REFERENCE/session-and-request-compatibility.md)).
