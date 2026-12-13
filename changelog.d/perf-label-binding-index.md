- Performance: in the Web app, a label edit on a large Circular figure binds
  the labels to their features without measuring each label again for every
  comparison: a figure with 409 labels scanned the whole drawing about 14,000
  times for each binding, and now scans it 10 times whatever the label count.
  Each shown figure holds its drawing's text in memory once, where it held it
  twice, and the preview no longer keeps a figure it has stopped showing.
