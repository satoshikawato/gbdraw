- Fixed: in the Web app, the Figure size Width and Height captions, the color rules ADD KEY caption, the Custom Track Slots
  toggle and the header's "Untitled session" title now show their whole text in every interface language; where they
  need more room, their row wraps instead of cutting or overlapping the text.
- Fixed: in the Web app, a Session title too long for the header's button, or a list showing a value wider than the list,
  now shows its whole text in a tooltip on pointer and on keyboard focus. A file name, record ID, query, feature,
  drawing or group name, or other text from your files or Session that ends with an ellipsis in a panel, list or dialog
  now shows whole in the same tooltip on pointer and on keyboard focus: of its row or tab, or of the checkbox, radio
  button, field or button in its row or its section's heading, which screen readers now read together with the name.
  A preview item's or a pairwise match's popup heading, and the product under a feature popup's title, wrap to show
  their whole text instead of stopping after two lines.
  The tooltip takes more width for a long name, without leaving the window, and a name with no space or hyphen that is
  still too long wraps inside the tooltip instead of running past its edge.
- Fixed: in the Web app, the Preset scheme, Record size mode, title Position, Label rendering and color mode menus show
  their chosen option whole in every interface language; a row that cannot hold it wraps instead of cutting the text.
  The stroke Width field of a Legend entry shows its hint whole, in English too, and the Editor drawer's Legend,
  Features and Similarity groups tabs show their names whole. A feature density track's Feature Type, Qualifier and
  Value regex captions and its qualifier and value regex hints, and a feature visibility rule's captions and qualifier
  hint, show whole, wrapping the row where needed.
- Fixed: in the Web app, an empty field's automatic value (by length (auto), by record length (auto), 14 px (auto)
  and the like) is no longer cut, in English or any other interface language: the field takes the width of its value,
  and a row that cannot hold it wraps instead. These fields no longer show up and down arrows; the Up and Down arrow keys
  still step their value. The Circular plot title's automatic value, made from your species and strain, keeps to its
  field's width: a long one ends with an ellipsis and shows whole in a tooltip on pointer and on keyboard focus.
- Fixed: in the Web app's Custom Track Slots, a Linear features slot's h field shows the height the drawing reserves for
  the feature band (it showed 0 px), and its spacing no longer says it varies by record. The automatic h, spacing and
  gap values of the track slots are no longer cut: the field takes the width of its value and its row wraps where
  needed; a value longer than the whole row ends with an ellipsis and shows whole in a tooltip on pointer.
- Fixed: in the Web app's Custom Track Slots, each row's track type list, the list of the track to add, the Auto
  hint of a Circular Width or Radius field, the Inherited + and Inherited - labels of a skew track, the dinucleotide
  and legend label captions, and a feature density slot's legend label hint show their whole text, in English and
  every other interface language; a row that cannot hold them wraps instead of cutting the text.
- Changed: in the Web app's Custom Track Slots, a Circular ticks slot chooses its tick label layout from a group of
  four options (Labels outside / ticks inside, Labels inside / ticks outside, Ticks only, Labels only) instead of a
  list, so each option shows whole, wrapping at its words, in every interface language. The automatic value of a track
  slot that varies by record reads shorter in German, Spanish, French, Italian, Thai and Vietnamese.
- Fixed: in the Web app's Linear settings, the Accession and Length / Coordinates visibility lists show their chosen
  option whole in every interface language: the name wraps at its words first, and the list moves under it only where
  the row cannot hold both. A record name in the record rows that ends with an ellipsis shows whole in the tooltip on
  pointer and on keyboard focus.
- Fixed: in the Web app's Depth series settings (Circular and Linear), a series' Negative color shows Default or Custom
  whole, on a line of its own where needed, and a series' name that ends with an ellipsis shows whole in the tooltip on
  pointer and on keyboard focus.
- Changed: in the Web app's Linear settings, the record list's automatic option reads Auto instead of "Automatic (no
  explicit selector)", so it shows whole in every interface language.
