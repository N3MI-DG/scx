Whether a span of a loft along one or two rails keeps its side planes throughout
(`scx_make::loft` rails, `Railed::keeps`, row PF5455): the sizes the rails ask (the chord's
parts along the kept planes, positive and finite, keeping every plane, one rail carrying the
whole span) are read at every station the guide loop builds halving the span evenly to its
wire cap and where a guided point crosses a wall boundary, not bounded between them. SolidCraft
#29456 (after the pin, which has no kept planes; `side_planes::kept_map`) decides per station, so its stations switch from
kept to turned part-way across a span and the skin folds; scx decides once per span and turns
the whole span where any read station cannot keep. A size with a pole between two read
stations is not seen; a station the loop builds there is refused by name
(`loft_kept_planes_lost`), never switched. Owed: the guided chord's parts and the rails'
chord bounded over pieces of the span (enclosures of the plain loft along each guided point's
line in its parameters, of the rail's crossing with the moving station plane and of the
loft's heading), subdivided until each size is proved positive and finite and every plane
kept, or a piece is proved unable to keep it.
