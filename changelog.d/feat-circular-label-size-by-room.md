- Changed: Circular maps (>= 75 kb) without set figure or label sizes now draw
  14 px feature labels when room allows, else 8 px
  (`--label_rendering embedded_only` and region labels without their own size
  keep 8 px). Fewer names fit inside features at 14 px; some stand outside with
  leader lines. Earlier Sessions without a label size open as saved in the web
  app until Generate; `gbdraw render --session` and `gbdraw circular --session`
  always redraw and can use 14 px; stored sizes stay. Pass
  `--label_font_size 8` to keep 8 px.
