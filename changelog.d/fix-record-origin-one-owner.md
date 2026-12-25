- Fixed: In the Python API, the windows of a Linear record given again to a new
  request unchanged, each under a key of its own, are still drawn as windows of
  that record: record translations and a Similarity alignment plan that name
  the record now cover them, as they cover the windows when first planned. Such
  a request was refused for missing translation keys. A window that was edited
  before it was given again is a record of its own: it takes a translation
  under its own key, and a request that has a translation only for the record
  it was cut from is refused when it is built, with the missing key named.
- Fixed: A Session saved from a Linear request that gives one window of a
  record again, with record translations or a Similarity alignment plan for
  that record, now opens and draws the figure of the request. The Session
  wrote the window as a record of its own but kept the record's key in the
  translations and the plan, so it could not be opened.
- Fixed: A Session saved from a Linear request that gives back two windows of
  one record, each taken from a separate request that planned that record, now
  draws the record once with both windows, as the request does. The Session wrote each
  window as a record of its own, so it drew two rows, and with record
  translations or a Similarity alignment plan it could not be saved.
