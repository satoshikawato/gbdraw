- Fixed: In an Interactive SVG, a legend at the top of the window could lie
  under the zoom buttons (+, -, Original), the Search button, or the open
  search bar. In a narrow window (under about 550 px wide, such as on a phone),
  the open search bar also covered the zoom buttons so they could not be
  pressed until the bar was closed. Where there is room, the legend now moves
  up or down just far enough to clear the zoom buttons and Search, including
  while the search bar is open or dragged over the legend, and moves back when
  the bar closes or moves away. A legend that nothing covers stays where it
  was. In a narrow window, the search bar now opens just below the zoom buttons
  so they stay usable, and the legend moves below both when room allows. The
  legend moves only up or down, never sideways, so a legend too tall to fit in
  the window below the controls can still be partly covered. This applies to
  new Interactive SVGs saved from the web app or made on the command line with
  `-f interactive_svg`, and to the Gallery figures on gbdraw.app. No settings
  are needed, though files exported earlier keep the viewer they were saved
  with and must be exported again to get these fixes.
