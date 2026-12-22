Where the rails of a setback corner's rounds cross on a face that is neither a plane nor a
quadric (a NURBS face, a torus, or a quadric beside an edge left sharp; row PF6266,
`scx_blend::corner::curved::general`): the crossing of two rails on a face, and each round's
end section at its setback, are found by Newton in the parameters of the ball's feet on the
faces, from the vertex's (or the estimated centre's) certified nearest points. Each answer is
checked (feet on their trimmed faces, a rail's meeting with a sharp edge between the edge's
ends, both faces of a ball at its radius from its centre and no nearer, its station on its
edge, the ball's path along its edge at the section), but Newton finds the crossing on the
branch it starts on, so that no other crossing lies nearer the vertex is not proved, and the
rounding the checks allow for is an estimate. The pin refuses these corners
(`CornerUnsupported`), so there is no pin method; Prove is pending and takes the same solve.
Owed: an enclosure of the six crossing equations over the box of parameters between the vertex's
feet and the crossing found (an interval Newton or Krawczyk test) proving one root in it and
none nearer the vertex, with the evaluations' rounding enclosed.
