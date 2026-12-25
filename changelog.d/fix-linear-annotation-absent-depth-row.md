- Fixed: In a Linear figure where some records have no depth data, an overlay annotation slot drawn on the Depth
  slot (`anchor_slot` alone), or a span between two Depth slots, no longer draws its regions, or keeps room for
  them, where that record's Depth track would be. The other records draw as before, and the Legend lists a region
  only when some record draws it. A span between the Depth slot and another slot keeps to that other slot on such
  a record, whichever of the two is `anchor_slot`, and is drawn there as the span anchored on that other slot: a
  span anchored on the Depth slot is no longer left out in Circular, nor in a Linear figure none of whose records
  has depth data.
- Fixed: A Linear annotation slot with an automatic height, no regions and `padding_px=0` no longer stops
  the figure; it keeps no room.
