- Fixed: In the Web app, a gzip input file that ends early, such as an incomplete download, is now refused with the
  file's name and the reason: "The gzip file ends early or is damaged: it may be an incomplete download. Download it
  again and choose the new file." It was refused with the text of an unknown error. The page refuses it right after it
  is chosen, and Generate refuses it the same way; Load Session refuses a cut gzip JSON Session with the same text.
- Fixed: In the Web app, a whole gzip input file of more than one gzip member is no longer refused: a `bgzip` (BGZF)
  file is read in the page, and a file of several members or with zero bytes after its end is read by gbdraw's Python
  reader, as the command line reads it. A field the page reads alone (Query FASTA, annotation and label tables, the
  color and other option tables) and Load Session say "Decompress the gzip file and choose the plain file: the browser
  could not read it. This happens, for example, with several gzip files joined into one." instead of an unknown error.
- Fixed: In the Web app, Load Session now says why it cannot read a JSON Session file whose bytes are not UTF-8 text
  ("This file is not a gbdraw Session: it is not UTF-8 text."). It showed "An input could not be read. Replace or
  reselect it."
