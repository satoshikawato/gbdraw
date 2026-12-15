- Performance: in the Web app, a label edit on a large figure no longer waits
  for Python's garbage collector to walk the whole drawn figure. After each
  reply, the Worker sets aside what it keeps, so the collections inside the
  next edit cover only that edit's own objects. On a Circular figure with 409
  labels, collection took about 12 % of an edit's time, with single pauses of
  up to 0.8 s. It now takes about 2 %, and no single collection inside an edit
  takes more than about 15 ms. The walk over everything the Worker keeps,
  which frees what reference counting cannot, now runs after a reply, about
  once every 10 edits on that figure (0.3-0.4 s).
