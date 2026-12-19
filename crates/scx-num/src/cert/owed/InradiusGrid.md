The radius of the largest circle inside a loop or region, found by a grid search (row
`PF5068`, SolidCraft's `cad_geom::profile::max_clearance` at 22d4cd3e4c, behind
`Loop2Geom::inradius` and `Region2Geom::inradius`; used by `scx_planar::Region::inradius` and
`Loop::inradius`): the clearance of the loops' polylines is read on a 33 by 33 grid over
their box, then refined round the best point by halving steps. The answer is a clearance
reached, so at most the polylines' inradius, but nothing bounds how far below it lies (a
narrow channel between grid points can be missed). Owed: an enclosure of the maximum, for
one by branch and bound over boxes, the clearance being 1-Lipschitz.
