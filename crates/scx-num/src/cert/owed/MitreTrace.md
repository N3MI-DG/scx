The rib of a turn mitre of two nets taken from the general intersector's branch where the
branch's certificate is wider than the resolution's approximation tolerance (row PF3747;
`turn::traced_mitre`, row PF2539): under `Proofs::Sample` the branch is taken on the pin's
sampled check (each pcurve within the tolerance of the curve at every station,
`geom::sampled_gap`), as the pin takes its intersector's spans with "Certify geometry" off
(`FilletIntersector::test_span_accuracy`); under `Proofs::Prove` and `Proofs::Defer` it is
refused as before, and the march is tried (RD48). Under Sample the nets the branch is traced
on are the pin's sampled fits (`TurnNet`), whose section the certificate does not hold to the
tolerance (solidcraft#20980's four rim rounds across a crease, refused before this site). A
decision site (class `decision`): the rib decides the two faces' trims, recorded
`Basis::Decided` on the rib, settled only by a re-run of the feature under Prove.
Twin: scx-difftest::t_fillets::a_net_mitre_s_uncertified_branch_is_a_sampled_decision_under_sample_only
Owed: the certified branch (the intersector's certificate to the tolerance), which scx has
under Prove; a re-run under `Proofs::Prove` replaces the rib.
