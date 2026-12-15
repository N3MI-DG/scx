Which side of a STEP solid's shell is material, where the file's faces are written consistently
(row PF4357; `scx_step::assemble::Assembler::finish_draft`): under `Proofs::Sample` the shell
keeps the sides it is read with when an estimate of its volume (`scx_mass::shell_estimate`, the
faces' integrals with no bound) is positive by at least a sixteenth of its faces' summed |flux|;
otherwise its certified sign decides, and a sign the enclosure leaves undecided keeps the sides
as read. This is the pin's route (`solid_faces_out` and `shell_volume_positive_at_its_place`:
the estimate keeps a file's sides, never turns them, and a shell whose sign is not certified is
left as read). A shell whose faces parity had to turn is not forked: its side is certified, as
the pin's `reoriented` shells are. Under `Proofs::Prove` and `Proofs::Defer` every shell's sign
is certified (`scx_mass::volume_sign`), and a sign left undecided (an edge gap as large as the
body, a spline tube whose seam vertex stands 0.7 mm off a 0.25 mm radius) refuses the build. A
decision site (class `decision`): the side kept is recorded `Basis::Decided` on the shell's
first face.
Twin: scx-step::seam_vertex_off::a_shell_kept_by_its_estimate_is_the_side_its_sign_proves
Owed: the certified sign (`scx_mass::volume_sign`), which scx has under Prove; where it is
undecided, an enclosure whose gap terms do not hold zero (PF4363).
