- Fixed: On one circle (`--one_circle`, or One circle in the Web app), a record that is not drawn circular and has
  a feature part past its end no longer stops the drawing with "Source interval end must be an integer". Each
  record is an arc of the circle, so such a feature is left out with the warning that names it, as in Linear; a
  record drawn circular still draws the part as a span over its own origin.
