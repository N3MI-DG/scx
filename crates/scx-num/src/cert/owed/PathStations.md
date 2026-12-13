The stations a free-form path's swept skin is lofted through (row `PF3626`), decided under
`Proofs::Sample` by the pin's station rule (`scx_paths::pin_stations`, the pin's
`nurbs::srf_adv::p6::sweep_scale` and its `MAXPTS` loop): the path's spans flattened to the
pin's polyline at its tolerance, each run of the pin skinned on its own, the skin creased (or a
run closing on its own corner split) where the pin's runs meet (PF3665).
Arms prove+sample: the turn rule's stations (`Walk::stations` with its even stations along each
run, refined by the skin's own check) are the Prove arm and run under `Proofs::Prove` and
`Proofs::Defer`. A decision site (class `decision`): the stations shape every face of the
tube, so the decision is recorded `Basis::Decided` on the whole body (its first edge that owes
nothing).
Owed: the skin through the pin's stations is not shown within the zone of the
exact sweep between stations; the face counts differ from Prove's where the pin's runs meet.
The pin's own retry of its `MAXPTS` loop is recorded apart (`Owed::PinRetry`, RD90).
Twin: scx-paths::pin_stations_sample::the_pins_stations_are_a_decision_marked_on_the_body.
