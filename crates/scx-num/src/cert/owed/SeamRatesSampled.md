The G3 and G4 drops across an edge with a face read through its use (a NURBS face, a blend
on its placed net; row PF4603, `scx_bodyq::continuity`, `scx_bodyq::seam_stations`). At each of
the stations spread evenly along the edge, each side's normal section across the edge (the
plane of its normal and the direction square to the edge) has its curvature's first two
arc-length rates read from the surface's exact partials to order four (the net's
`NurbsSurface::jet`, or a field's height series): the pin's SolidCraft `continuity::station`
over `normal_section`. G3 and G4 are judged on the largest jump among the stations, as the
pin's `highest_met` does, and the drops are the jumps there, exact up to rounding.
No Prove arm yet (row PF4643), so every mode runs this and the result is marked
`Basis::Sampled` (`Continuity::basis`). A jump between stations is missed, so an edge whose
rates part only between stations may be reported G3 or G4.
Owed: certified G3 and G4 along the whole edge, from Taylor-model enclosures of the rates on
the use's pieces, as G2's bend is proved (row PF4643).
