- Fixed: In an Interactive SVG, a legend at the top of the window could lie
  under the zoom buttons (+, -, Original), the Search button, or the open
  search bar. The search bar could also be dragged out of sight, and in a
  narrow window the open bar could cover some or all of the zoom buttons. The
  legend now moves up or down to clear the zoom buttons and Search, including
  while the search bar is open or dragged over it, and moves back when the bar
  closes or moves away. A legend too tall for the space clear of those
  controls is drawn smaller, just enough to fit, and returns to full size when
  there is room again. A legend that fits keeps its size and stays where it
  was if nothing covers it. Dragging the search bar now keeps part of it
  inside the window. In a narrow window, the search bar opens just below the
  zoom buttons so they stay usable. This applies to new Interactive SVGs from
  the web app or command line (`-f interactive_svg`), and to the Gallery
  figures on gbdraw.app. No settings are needed; files exported earlier keep
  the viewer they were saved with and must be exported again.
