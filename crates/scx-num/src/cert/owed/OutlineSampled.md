An edge of a face with no closed form (a NURBS face that is no quadric within the recognition
accuracy, a procedural face) placed on a body's outline (row `PF4680`, the pin's
`eval::outline::stretches`, `scx_hlr::outline::sampled`): its faces are asked which way they
face the viewer at 32 even samples of the edge's parameter, and each change of state between two
samples is bisected 60 times on the edge. A face that turns toward the viewer and away again
between two samples is missed (`bug:hidden-line-sliver-missed`). Owed: every zero of `n · v`
along the edge on such a face, certified complete (as the splitting planes give them for a
quadric), so that one point decides each stretch between two. The Prove arm is PF4691.
