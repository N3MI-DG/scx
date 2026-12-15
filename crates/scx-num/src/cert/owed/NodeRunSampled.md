A vertex of a replaced edge that ends inside the ball about a crossing node of a traced section,
where the node run's reach (the vertex's distance from the node, plus the ball's radius, plus the
crossing's bound by its node-side spans) is past the ratio limit, `MAX_ACCURACY_RATIO` times
the zone (row PF3905, ruled 12-15: a shell's offset cabin walls at the weak saddle where two
rear rounds meet, whose arms certify only to about 1e-2 near the node). The pin's sampled
traces carry no such limit: its trace ends on the junction and the vertex takes the tolerance
its edges need. Under Defer and Sample the vertex takes the measured gap of its edges' ends
(each edge's curve as the replacement builds it, at its end at the vertex) as its accuracy,
the bound deferred in place (the cabin: about 7e-5 and 1.5e-4 against reaches of 2e-2 to
4e-2); under Prove it is refused (`NodeRunPastLimit`), and its proved arm is row PF4367.
Owed: that the crossing's true points beside the node lie within the vertex's accuracy of it,
so the edges' ends, measured there, meet the true junction within it (the measured gap shows
only that the built ends meet the vertex).
Twin: scx-difftest::t_rig::rig_26766_cabin_node_run_vertices_take_their_end_gap_under_defer_only
