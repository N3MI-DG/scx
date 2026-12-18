Whether two faces of a body bound one wall, and how thick it is (row `PF4587`, the pin's
`query::offset_wall::read_wall`, `scx_bodyq::read_wall`): each face is read at the centres
of a 17 x 17 grid over its uv box and at points along its edges, and at each one the ball
that touches both faces is found. The faces "meet everywhere", the thickness range and the
draft come from those points alone. Owed: a proof that the verdict holds over the whole of
both faces, so that no stretch between grid points fails to meet the other face, and that
the wall's thickness stays within the range read there. The closed-form thickness of an
analytic wall (`offset_relation`) is proved and owes nothing.
