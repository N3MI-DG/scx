A round whose ball is as wide as a NURBS face it rolls on, where the face is not proved a
cylinder or torus over its box (pin #2652, `ball_zone_open_at_an_end` and
`ball_on_face_along_arc`). The face is read as wide as the ball by its larger principal
curvature toward the ball at the pin's 17 stations along the edge (`fillet_exact.rs`
`edge_match`, `bending_toward_ball`, `focal_offset`). Where it matches at every station,
the face is read as the cylinder of the ball's radius about its focal curve's tangent line
at the edge's middle, and the ball's great circle between the edge's ends is checked on
the face at the pin's 16 steps (`ball_on_face_along_arc`). Where it matches at some only,
the round is refused naming the least radius found. Where the edge's points find the zone
open, each station is read again at the ball's section's contact on the face (pin #31740,
`contact_uv`, `ball_contacts_along_edge`: Newton's section, unproved), and that reading only
lifts the refusal. Owed: an enclosure of the face's
larger principal curvature along the edge, and an enclosure of the face's distance from
the ball's great circle along the contact arc.
