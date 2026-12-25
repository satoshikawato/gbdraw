- Fixed: In the Python API, a Similarity alignment plan that names a Linear
  record now applies to the windows of that record given again unchanged in a
  new request, each under a key of its own, as record translations for that
  record already did. Such a request was refused.
- Fixed: In the Python API, a window of a Linear record that was edited before
  it was given again, or that is given again with a window of its own, is
  drawn as a record of its own and takes a record translation under its own
  key. A request that gave it one was refused. A request that gives it none,
  only a translation for the record it was cut from, is still refused, and the
  message names the missing key.
- Fixed: A Session saved from a Linear request that gives back windows of a
  record taken from earlier requests now draws the figure of the request.
  Such a Session could draw two windows from separate requests in two rows
  where the request drew them side by side as one record, or draw windows
  given in rows of their own as one row. It could fail to open or draw when
  one window was given back with record translations for its record, when
  windows in rows of their own had a comparison between them, or when a
  region annotation named the record by its ID or as the only record. A
  region annotation that named a record by its number (`#2`) could land on
  another record or on none.
- Changed: When a Session cannot hold such a drawing, for example two windows
  of a record drawn side by side with a different label each, or a region
  annotation that covers both windows of a record written as two records,
  saving it is refused with a message, instead of writing a Session that draws
  another figure.
