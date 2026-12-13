Which side of a closed stitched sheet is material (row `PF3500`), decided under
`Proofs::Sample` by the pin's ray fire in place of the certified volume sign: rays from the
pin's start (the shell's box's high corner moved out by half its diagonal, then the low corner
moved out the same way), aimed at points of the shell's faces nearest that start, and the
region on the start's side of the nearest clean hit is the outside
(`scx_bodyq::outside_of_shell`). The pin's `topology::brep::p9::find_infinite_region`
(`SmBrep::FindInfiniteRegion`, reached from `heal::stitch::p2::stitch_into_solid`), which
aims at points of the shell's edges; scx aims at face points, since its ray reads an edge
near the ray as unclean. The pin's plain sweep decides no side at all (its tube is outward by
construction, solidcore-ops `a_plain_sweep_decides_no_volume_sign`).
Arms prove+sample: `scx_mass::solid_sign` (the certified enclosure, refined until it excludes
zero, with PF2313's thin test) is the Prove arm and runs under `Proofs::Prove` and
`Proofs::Defer`. A decision site (class `decision`): the side picked labels every face, so it
is recorded `Basis::Decided` on the first edge of each unit's least face: the shell holding
that edge is the face set decided, and its orientation as built is the side taken.
`scx_check::contract`'s outward test (the certified volume sign of every shell,
`Breach::NotOutward` when it is wrong) proves or refutes it, as a re-run under Prove does.
Owed: the thin test (a closed sheet proved within the zone of no volume, `NoVolume`) is not
run, so a sheet closed on itself that one ray still crosses cleanly is built; and the side is
read from one ray's nearest hit on this shell alone. The hit is the certified curve-surface
search's, so the side is proved for a shell that does not cross itself; what is owed is that
the shell bounds a volume at least the zone thick, which only the enclosure's thin test proves.
Twin: scx-stitch::orient::the_sampled_side_is_the_certified_one_and_is_marked.
