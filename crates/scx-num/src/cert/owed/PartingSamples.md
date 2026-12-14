Whether a thickened sheet's edge between two patches that agree in their normals at its ends
and middle is smooth or a near-G1 crease (row `PF4188`, after `PF4144`): `scx_offset`'s
`stations::parting` reads the faces' moves (the natural normals times the layer's height) at
the edge's breaks (its knots, its pcurves' and the faces' knot lines crossed) and at the
middles of the spans between them, and takes the edge smooth where the moves part by no more
than the zone there, a crease met on both offsets where they part by more. The parting is
sampled: a bump of the normals' difference that peaks between two reads, antisymmetric about
the middle so that it vanishes at the ends and the middle, is not seen, and the edge reads
smooth. The pin has no such read: its offset executive decides an edge's kind from its own
tolerance test, not from a parting.
Owed: a certified enclosure of the difference of the two faces' normals over each span between
breaks (interval enclosures of both normals over the pcurve's box, taken as the Bernstein form
of the partials is in `scx_offset`'s `least_speeds`, row `PF3975` option A), so an edge is
smooth only where the enclosure's top is within the zone, and a crease wherever it is not.
