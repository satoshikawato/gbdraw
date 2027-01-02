- Fixed: In an Interactive SVG, the zoom controls and Search no longer cover a
  legend drawn near the top of the figure. The legend moves down just below
  them, at every zoom and window size and while Search is open; a legend they
  do not reach stays where it was. This holds for Interactive SVGs saved from
  the Web app, for CLI output with `-f interactive_svg`, and for the Gallery
  figures.
