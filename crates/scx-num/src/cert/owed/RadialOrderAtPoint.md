Whether the faces round an edge keep their radial order along the whole edge, in a per-feature
check (`Scope::Feature`) under `Proofs::Defer` or `Proofs::Sample` (row PF4440, coordinator
12-15; a bound site taken in both modes, as `CrossPairs`): the pin's model check reads an edge's
fin order at one point only, `0.456` of its interval (`SmEdge::AssertValid` tests 9 and 10, its
`radial_order`), where scx's radial pass certifies it over the whole interval
(`scx_check::radial`). The sampled arm (`scx_check::sampled::radial_order_at_point`) reads the
consecutive pairs' angles at that point as the middle's are read (each face's leaving direction
`sigma N x T`) and holds them to one turn about the edge, with the middle's reading: a pair whose
sign there differs from the middle's, both outside its spread, the shorter way between the two
through zero, is a crossing between the two readings and a finding (a sign change through pi,
two faces leaving nearly opposite along a smooth edge, is none); any other edge is taken as
kept. Between and past the readings nothing
is proved, so two faces that pass through each other and back elsewhere along the edge are
missed. Every edge so read is listed in `Findings::unchecked` with this kind; the check records
nothing on the body. Under `Proofs::Prove`, and at every other scope, the whole-edge certificate
runs as before (the Prove arm), so a check at `Scope::Full` under Prove settles it in place.
Twin: scx-check::check_feature::the_radial_order_is_read_at_one_point_in_a_feature_check_that_defers
Owed: the whole-edge radial certificate (`scx_check::radial`'s `Edgewise::certify`) on each
listed edge.
