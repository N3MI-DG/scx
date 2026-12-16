# 106: Code-move audit: what a pin-logic move would gain and lose (12-16)

Question (Brett, 12-16): should the port restart as "code moves" (pin logic moved module by module into scx's architecture) for the areas where scx has its own design, and is there value in keeping scx's own design for pieces already done?

Four read-only audits, sections A to D below. Inputs: the SolidCraft failing list at gate 928 (217 tests), the pin function ledger (88-data), docs/12, docs/13, the perf census and pin-cost survey, PF rows and the coordinator log. Counts are measured; anything marked judgement is judgement.

## Verdict

**Don't restart. Move pin logic as units in five named places, and keep scx's design everywhere else.**

1. **A code move fixes few of today's SolidCraft failures.** Only 30 of 217 (14%) are pin logic missing from code scx designed itself, plus 4 more that were never ported. 22 of those 34 already have a targeted fix built. The rest are:
   - 18 are pin logic that was ported but lost a branch or tolerance;
   - 92 (42%) need only SolidCraft-side work (adapter changes, or test expectations where scx differs by design);
   - 73 (34%) are undiagnosed, 30 of them in 13 groups never staffed.

   Extrapolating, about 17 more of the undiagnosed may turn out to be missing pin logic (section A).
2. **The count stalled for other reasons.** The failing count went 223 → 217 between 12-13 and 12-15 despite about 570 merges. Staffing only started from the failing list at 12-15 21:40. Many fixes that are built wait on SolidCraft-side changes, so they don't show in the count yet (A, D).
3. **scx's own design carries real correctness wins that a line-for-line move would undo:**
   - in blend and offset, scx builds the correct result in about 49 of the 64 docs/12 pin-bug cases and refuses by name in about 10 more (B);
   - about 20 boolean cases where the pin builds the wrong solid (C);
   - at least 19 SolidCraft failures where scx is the more correct of the two (A);
   - the certified Prove arm: 375 sampled sites in blend and offset sit beside proved code, and the pin has no proved arm.
4. **Where scx's design costs us:**
   - blend speed: median 2.1× the pin on 20 random fillet cases, and 44 of the 76 docs/13 slower-than-pin entries;
   - certified check and SSI speed, 150–500× and 9–44× on carried figures;
   - places where SolidCraft's tests assert the pin's exact behaviour: drawing (HLR), sketch projection, display mesh, naming.
5. **Piecemeal pin-rule ports are already a third of the work** (32% of a random 40 merges, D). Rows that port one named pin rule are quick: median 1.4–2.5 h (B, C). A full move of the decision logic in the top failure areas would be about 76k pin lines (52–98k) and 50–150 builder-days, the least certain figure here (D).

### Per-area calls

| Area | Call | Why |
|---|---|---|
| HLR visibility | **Move as a unit** (cover, refine, per-surface-kind grazing, omitted edges) | SolidCraft asserts the pin's drawing; already 64% ported; keep one documented difference: stated coverage instead of the pin's 1e-4-of-scene constant |
| Sketch projection | **Move** the pin's outline pieces and conic recognition | 19 SolidCraft failures by name pattern |
| Tess, display mesh | **Move** the pin's placement and facet planning for display and reference meshes; keep the certified mesher for export and mass | The most class-a failures of any area (7) |
| Blend solvers (fillet solver, standard solver, intersector, ~16k pin lines) | **Move as the Sample arm**, keeping the Prove arm | Speed (median 2.1×) and parity; already allowed (12-12, 12-15 rulings), precedent rib_march |
| Blend fillet_executive, corners, setback | **Keep the scx shell, move the decision functions** (pin setback, mitre and crease routing) after auditing which lines are rules | Mixed |
| Blend fillet_geom, fillet_exact, crease, keep-features, run-out | **Keep** | Exact rounds; the docs/12 wins live here |
| Boolean edge lineage | Lean move | Naming failures depend on pin provenance |
| Boolean faceface/classify, SSI analytic, SSI certified, check | **Keep**; port single pin rules where scx refuses and the pin builds; port the pin's sampled march as the SSI fast path (PF3803) | Correctness wins; the check's crossing test has no pin counterpart |
| Offset | **Keep**; port the unmapped construction/ (6.2k) either way | scx faster in 12/12 cases (median 0.11×) |

### What this means for staffing (judgement)

- Staff the 13 never-staffed failure groups and the 20 open tests inside staffed groups first; most of the 73 undiagnosed sit there.
- Make sure the SolidCraft session applies the SolidCraft-side items (92 tests' worth): they are cheap and the largest block.
- Run the five moves above as unit moves, each bringing the pin's tests with it, since ports also lose logic (the 18 class-b failures).
- A pin-faithful move anywhere in "Keep" would trade known-correct answers for the pin's, against the 12-16 rule for our own cases.

---

## Section A


## Method and sources (measured facts)

- Input: `drop/solidcraft/failing-928.tsv`, 217 tests. 213 of them are also in the gate-911 list that
  `coord/notes/sc-failing-911-triage.md` split into groups G1..G35 plus an App list and a Test-expectation list.
  Diff of the two lists by name: 911 had 4 tests that 928 no longer has (the two kernel `chamfer_by_a_wall_runs_on_past_the_tops_end`
  tests of G1, `a_chamfer_whose_band_overlaps_a_chain_chamfer...` of G5, `display_plan_tests::the_sampled_display...`
  of Test-expectation); 928 has 4 new ones (classified separately, bottom of the appendix).
- Per-test cause: the 37 `coord/notes/area-sc911-*-handoff.md` hand-offs, the "sc-911 Gn" sections of
  `coord/swap-time-solidcraft.md`, the PF rows PF4599..PF4713 in `coord/pin-fix-rows.md`, the
  `area-refuse-kind-{2,3}` hand-offs (G5), `drop/solidcraft/coincide-928/README.md` (new timeout) and the triage note.
- Class a vs b was decided against the pin function ledger *as it stood before the sc-911 work*
  (`docs/research/88-data/pin_fn_ledger.tsv` at scx main `1de85ead1f`, the last commit before 12-15 12:00, read
  with `git show`): if the pin function the fix ported was `replaced` / `not-needed` (scx's own design) the failure is
  **a**; if it was `ported` (or `partial`) and the port lacked a branch, a tolerance or a route, it is **b**.
  Where the pin function was `not-ported` / `unmapped` (no scx counterpart at all) I use a sixth label **f**
  (pin logic never ported; a code move would also fix it, but it is not "replaced" code).
- Confidence column in the appendix: **M** = builder ran it (SolidCraft test or scx reproduction) and the cause/fix
  was confirmed; **R** = builder's reading or derivation, or scx-side probe only, not run on SolidCraft;
  **J** = my judgement from the message and neighbouring evidence; **-** = no diagnosis (class e).
- Areas are those of the brief, plus three I needed: `planar` (scx-planar 2D regions: sheet-metal and profile
  reading), `mesh` (scx-mesh reconstruction/levels), `nurbs/forms` (scx-nurbs/scx-forms). For class c the area is
  `test-expectation-only` unless the change is in the adapter (`adapter-only`).

## Overall totals (measured count over the appendix)

| class | meaning | tests | share |
|---|---|---|---|
| a | pin logic missing in code scx replaced with its own design | 30 | 14% |
| b | pin logic ported, but wrong or incomplete | 18 | 8% |
| c | deliberate scx design difference / scx equally or more correct: test or adapter change | 43 | 20% |
| d | adapter / SolidCraft side only | 49 | 23% |
| e | undiagnosed | 73 | 34% |
| f | pin logic never ported (ledger not-ported/unmapped) | 4 | 2% |
| | total | 217 | |

## Counts by area and class

| area | a | b | c | d | e | f | total |
|---|---|---|---|---|---|---|---|
| blend | 5 | . | . | . | 9 | . | 14 |
| boolean | 3 | 2 | . | . | 2 | . | 7 |
| planar | 2 | 3 | . | . | 4 | . | 9 |
| make | 3 | 4 | . | . | 3 | . | 10 |
| hlr | 2 | 4 | . | . | 1 | . | 7 |
| sketch/projection | 2 | 1 | 1 | . | . | . | 4 |
| tess | 7 | . | . | . | 1 | . | 8 |
| mesh | 2 | . | . | . | 1 | . | 3 |
| measure/bodyq | 4 | 2 | . | . | . | 1 | 7 |
| offset | . | 1 | . | . | 2 | . | 3 |
| nurbs/forms | . | 1 | . | . | . | 3 | 4 |
| check | . | . | . | . | 2 | . | 2 |
| unknown | . | . | . | . | 48 | . | 48 |
| adapter-only | . | . | 2 | 49 | . | . | 51 |
| test-expectation-only | . | . | 40 | . | . | . | 40 |
| **total** | 30 | 18 | 43 | 49 | 73 | 4 | 217 |

## The key number: class a by area

**30 of 217 failures (14%) are class a.** With the 4 class-f tests (pin code never ported) 34 are what a code move of pin logic would most directly fix.

| area | class a | of which M / R / J | pin logic that was missing (ledger state before the fix) | fix built? |
|---|---|---|---|---|
| tess | 7 | 2 / 5 / 0 | display-mesh edge counts (bisect_at dyadic count, Prove arm own), pole plan (plan_poles: replaced), Revolved eval form (eval_surface: replaced), facet planning on cylinders, pole-edge convention, sphere seam sample at the cap tip | 2 of 7 (31, 188 built; 125/189/207/209/211 open) |
| blend | 5 | 3 / 0 / 2 | profile_on_knots (replaced by embed) + walled net under Sample (wall_and_plane_round partial); typed refusal judgement (off_judge, J only) | 3 of 5 (48/50/135 built; 112/114 open) |
| measure/bodyq | 4 | 3 / 1 / 0 | normal_section sampled G3/G4 rates (replaced), query::normal::certify (replaced), pin per-axis vertex band | 4 of 4 (34/54/150 built and run; 76 built, SC run pending) |
| boolean | 3 | 0 / 2 / 1 | copy_and_add_analytics (replaced: "net stays a net"), IIREdgeBrep edge classification at a touch, exact-certification cost (J) | 2 of 3 (129, 68 built, not run on SolidCraft; thicken timeout open) |
| make | 3 | 3 / 0 / 0 | extrude edge direction as drawn (create_linear_sweep replaced/partial); boundary-network refusal order (fit_direction replaced) | 3 of 3 |
| planar | 2 | 2 / 0 / 0 | loose profile reader region_loops_with_data (replaced) and short_runs (replaced) | 2 of 2 |
| hlr | 2 | 2 / 0 / 0 | sampled outline of NURBS faces (eval::outline::stretches, ledger said ported but scx built an exact-only design) | 2 of 2 |
| sketch/projection | 2 | 2 / 0 / 0 | conic_spans (ledger not-needed: "scx images are exact") | 2 of 2 |
| mesh | 2 | 1 / 1 / 0 | Quadric::best placement (not-needed "by design") + collapse_to (replaced); parts sliver rule (own design, no pin rule to port) | 2 of 2 |
| **total** | **30** | 18 / 9 / 3 | | 22 built on a branch or main, 8 open |

Measured facts behind the table:
- 22 of the 30 class-a failures already have an scx fix written on a branch or merged (the sc-911 builders ported
  the one pin function each needed). 15 of those 22 were confirmed green on a SolidCraft build; the other 7 (48, 50, 135, 68, 76, 129, 179) are
  confirmed scx-side only (the SolidCraft-on-scx engine build OOMed or timed out in several hand-offs).
- 9 of the 30 also need an adapter change in SolidCraft before they pass (136, 137, 140, 141, 146, 148, 37, 44, 189).
- 1 of the 30 ([179] mesh-fit) is an scx own-design bug with no pin rule that maps onto scx's pieces
  (mesh-1 hand-off); a code move would not have fixed it. 3 are J only: [112]/[114] (blend refusal wording) and the
  new 928 thicken timeout (scx exact lens-overlap certification, 87% of a 300 s run).
- Class b (18) all sit on pin functions the ledger called `ported`: the port lacked a tolerance
  (planar_faces_on, point_on_face), a branch (Rev::silhouette square-to-axis, collapsed-edge pick, tensor::point
  domain check, full-ellipse TAU), a lineage step (OffsetFacesExecutive::restore step 6), a scale (planar boolean
  read at caller tol), a route (path_as_arc not used by sweep_joined, join_circle_runs not used by extrude) or a
  numeric refinement (hlr refine, Nurbs::ray root acceptance). One ledger `ported` row ([136]/[137],
  eval::outline::stretches) was really an own exact-only design and is counted a.

## What is not class a (measured counts, my reading of what a code move does to them labelled)

- **c = 43, d = 49 (92, 42%)** need SolidCraft-side work only: test expectations or the adapter. A code move in scx
  does nothing for the 49 d. For c, a pin-faithful code move would make some pass by reproducing the pin's answer,
  but (judgement) at least 19 of the 43 are cases where the hand-offs report scx as more correct or the pin's answer
  as a quiet cap or pin bug: G1's 11 rounds/chamfers the pin refuses but which exist at a closed-form volume,
  [85] (pin Bad CurveCusp), [101]/[182] (pin overlapping faces / refused sliver), [180]/[181] (pin quiet work caps),
  [83] (self-crossing SVG the pin builds), [171] (pinned value off), [191] (scx surface has no crease). Moving the
  pin's code there would regress those to the pin's answers.
- **e = 73 (34%)** are undiagnosed: 21 in the G35 probe row, 30 in 13 groups whose rows were never staffed or
  have no hand-off (G20, G22, G23, G25-G34), 20 left open inside staffed groups (G5 5, G3/G6/G8/G12 2-3 each, five singles)
  and 2 new at 928. The triage
  readings hint at own-design causes for some (G20 variable-fillet end edge NURBS where the pin makes an arc;
  G33 scx_paths span limit the pin applies only to edge paths; G5 fit sizes) but nobody ran them, so they stay e.
  If e splits like the diagnosed 144 (30 a + 4 f of 144 = 24%), about 17 more would be a/f (judgement, a simple
  extrapolation).

## Judgement (labelled)

- The diagnosed share that a pin code move fixes directly is small: 34 of 144 diagnosed (24%), 34 of 217 overall
  (16%). The fixes for 22 of them are already built as targeted single-function ports, which is a code move at
  function grain; a module-grain move would add little for these failures.
- Class a clusters in **tess** (7: display mesh density, poles, eval forms) and **measure/bodyq** (4) more than in
  blend/boolean, though blend 42% and boolean 57% "replaced" in the ledger suggested otherwise. Blend's SolidCraft
  failures are mostly c (scx builds what the pin refuses) and e (G5, G20).
- Class b (18 failures on rows the ledger called `ported`, against 30 on `replaced`/`not-needed` rows) shows that a
  port does not by itself carry all the pin's logic: tolerances, branches and routes were lost in ports too, so a
  code move needs the pin's tests moved with it to be worth more than the current targeted ports.

## Appendix: all 217 failures

Columns: test (last path segments), crate, row in the gate-911 tsv (0-based data row, as the triage numbers them),
triage group, area, class, confidence, evidence. "h/o" = `coord/notes/area-sc911-<name>-handoff.md`;
"swap-time Gn" = `coord/swap-time-solidcraft.md` section "sc-911 Gn".

| test | crate | 911 row | group | area | class | conf | evidence |
|---|---|---|---|---|---|---|---|
| `tests::a_too_large_fillet_names_the_fit_size_and_asks_whether_to_use_it` | ui-egui | [196] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `cost_tests::eval_cut_join_and_certified_retry_stay_identical_without_quadratic_body_scans` | doc | [115] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `cost_tests::feature_error_codes_do_not_describe_recovered_kernel_failures` | doc | [116] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `largest_fit_tests::a_two_distance_chamfer_failed_inside_the_blend_is_refused_with_the_scale_that_fits` | doc | [117] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `tests::a_round_whose_contact_line_misses_the_seam_it_joins_across_names_the_radius_that_fits` | engine | [153] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `blend_fit::a_round_past_a_full_round_is_refused_naming_the_largest_that_fits_and_its_edge` | engine | [155] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `blend_fit::blends_crossing_each_other_are_refused_naming_the_largest_that_fits` | engine | [156] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `blend_fit::crease_round_too_large_for_a_narrow_round_names_the_fit` | engine | [157] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `blend_fit::shallow_circle_boss_refuses_a_round_above_its_height` | engine | [158] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `tests::fillet_fit_reduce_uses_the_largest_radius_that_fits` | engine | [159] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `robustness::fillet_that_would_open_the_surface_is_refused` | engine | [63] | G1 | test-expectation-only | c | R | blendfit-1 h/o: scx builds a valid body at a closed-form volume where the pin refuses (rule B, docs/12 equal-crossing-rounds-built-a-and-b) |
| `tests::an_overall_size_reads_to_the_tangent_of_a_spherical_cap` | engine | [125] | G2 | tess | a | R | extents-2 h/o, PF4684: pin hits the tip via its sphere seam edge; scx has no seam (design) and own staggered lattice; not fixed |
| `tests::a_hole_seen_end_on_is_its_exact_circle` | engine | [24] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter must honour span.cover as the pin shown_as did |
| `tests::a_rim_cut_where_its_visibility_changes_is_exact` | engine | [25] | G2 | hlr | b | M | drawing-1 h/o: crossing cuts not refined as pin hlr refine (ledger: ported); flat-split edges not drawn |
| `tests::a_rounds_tangent_edges_are_left_out_when_the_view_hides_them` | engine | [26] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter must honour span.cover as the pin shown_as did |
| `tests::a_views_lines_are_the_blocks_outline` | engine | [27] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter must honour span.cover as the pin shown_as did |
| `tests::an_iso_views_back_edges_are_hidden_end_to_end` | engine | [28] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter merges spans shown alike |
| `tests::seeded_views_of_the_sample_stay_in_bounds_and_apart` | engine | [29] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter must honour span.cover as the pin shown_as did |
| `tests::tangent_edges_are_drawn_only_when_the_view_shows_them` | engine | [30] | G2 | hlr | b | R | drawing-2 h/o: Nurbs::ray root acceptance and omit_edges rim silhouette (both ledger: ported) + adapter omit(); SC run not finished |
| `tests::the_assembly_sheets_views_keep_what_they_show_through_the_model` | engine | [31] | G2 | tess | a | M | extents-1 h/o: Prove arm used own least-uniform conic count; pin bisect_at dyadic count; green with fix |
| `tests::two_touching_blocks_draw_their_shared_side_once` | engine | [32] | G2 | adapter-only | d | M | swap-time G2 (drawing-1): adapter must honour span.cover as the pin shown_as did |
| `tests::exact_lines_draw_the_edges_the_mesh_draws` | engine | [60] | G2 | hlr | b | M | drawing-1 h/o: crossing cuts not refined as pin hlr refine (ledger: ported); flat-split edges not drawn |
| `projection_cache_tests::a_body_left_to_the_mesh_for_a_traced_freeform_silhouette_has_no_edge_stretches_traced` | doc | [122] | G2 | hlr | e | - | PF4712: exact_silhouette_traced returns None; kernel vs adapter not found |
| `tests::a_tube_fitted_at_an_angle_to_an_earlier_tube_is_not_built_on` | engine | [93] | G3 | adapter-only | d | J | names-1 h/o: suspected face-order mismatch in adapter index naming; not confirmed |
| `tests::a_tube_meeting_only_an_earlier_box_tube_beside_an_i_beam_is_not_built_on` | engine | [94] | G3 | adapter-only | d | J | names-1 h/o: suspected face-order mismatch in adapter index naming; not confirmed |
| `tests::a_reference_saved_under_a_numbered_piece_of_a_folded_round_cap_finds_that_piece` | engine | [96] | G3 | unknown | e | - | names-1 h/o: fold_cap_roles gets no role; kernel vs adapter undecided |
| `tests::a_folded_sheet_cap_piece_answers_only_to_its_own_names_after_a_later_sheet_feature` | doc | [86] | G3 | unknown | e | - | names-1 h/o: fold_cap_roles gets no role; kernel vs adapter undecided |
| `tests::old_sphere_numbers_require_their_saved_face_edge_or_vertex_picks` | doc | [87] | G3 | test-expectation-only | c | J | names-1 h/o (likely, not run): scx sphere seam does not split the rim as the pin does |
| `named_projection_tests::a_face_saved_with_a_neighbour_since_named_by_index_is_found_at_its_pick` | doc | [88] | G3 | test-expectation-only | c | J | names-1 h/o (likely, not run): scx provenance leaves no index-named neighbour to recover from |
| `tests::a_revolved_spline_is_one_face_named_by_its_curve` | doc | [89] | G3 | adapter-only | d | R | swap-time G3: adapter drops free-form joins with JoinArcs |
| `tests::asymmetric_profile_and_old_designs_preserve_face_names` | doc | [90] | G3 | test-expectation-only | c | M | swap-time G3: same names, other order |
| `naming_history_tests::a_reference_told_apart_by_a_face_a_blend_replaced_still_finds_its_face` | engine::integration | [99] | G3 | offset | b | R | names-2 h/o: pin OffsetFacesExecutive::restore step 6 (ledger: ported to blends::follow) missing; not run on SC |
| `naming_history_tests::a_round_saved_on_a_start_offset_caps_edge_stays_on_the_edge_it_was_picked_on` | engine::integration | [171] | G3 | test-expectation-only | c | M | swap-time G3: scx gives the exact arc centroid; pinned value is off |
| `tests::a_broken_spline_piece_keeps_no_joint_it_does_not_need` | engine | [133] | G4 | adapter-only | d | M | sketch-2 h/o: adapter join_bezier_pieces on unit widths |
| `tests::a_projected_spline_shows_its_ends_but_not_its_control_points` | engine | [136] | G4 | hlr | a | M | outline-1 h/o, PF4680: scx exact outline refuses NURBS faces; pin sampled stretches ported as Sample arm (ledger had said ported) + adapter |
| `tests::a_revolved_fit_spline_projects_its_outline_as_one_lean_spline_per_side` | engine | [137] | G4 | hlr | a | M | outline-1 h/o, PF4680: scx exact outline refuses NURBS faces; pin sampled stretches ported as Sample arm (ledger had said ported) + adapter |
| `tests::a_revolved_spline_projects_its_outline_as_two_splines` | engine | [138] | G4 | hlr | b | M | sketch-1 h/o: Rev::silhouette square-to-axis arm missing (ledger: ported) + adapter Spline arm |
| `tests::a_saved_offset_of_a_shelled_major_arc_reopens_with_its_sources` | engine | [139] | G4 | make | a | M | sketch-3 h/o: scx Assembly::line ran edges low id to high; pin create_linear_sweep keeps the profile curve direction (ledger: replaced/partial) + test change |
| `tests::a_saved_traced_whole_body_profile_rebuilds_with_the_exact_projection` | engine | [140] | G4 | sketch/projection | a | M | sketch-1 h/o: conic_spans was ledger not-needed ("scx images are exact"); ported + adapter |
| `tests::a_tilted_whole_body_projection_is_the_exact_outline` | engine | [141] | G4 | sketch/projection | a | M | sketch-1 h/o: conic_spans was ledger not-needed ("scx images are exact"); ported + adapter |
| `tests::whole_body_project_of_a_chamfered_hook_keeps_its_arcs` | engine | [143] | G4 | adapter-only | d | M | sketch-2 h/o: adapter outline_drawn_once (pin drop_coincident) |
| `named_projection_tests::a_drafted_face_projects_its_edge_as_one_ellipse` | doc | [121] | G4 | sketch/projection | b | M | sketch-2 h/o: project_full_ellipse (ledger: ported) missed TAU within 2 ulps |
| `chamfer_no_size_builds::a_chamfer_no_size_of_which_builds_says_why_not_too_large` | engine::integration | [163] | G5 | blend | e | - | triage G5: fit size or wording differs; no per-test diagnosis |
| `tests::setback_shows_its_default_keeps_a_typed_value_and_flags_one_too_small` | ui-egui | [197] | G5 | blend | e | - | triage G5: fit size or wording differs; no per-test diagnosis |
| `cost_tests::a_refused_round_that_names_no_radius_to_try_does_not_search_for_one` | doc | [112] | G5 | blend | a | J | triage G5 + refuse-kind-2/3 h/o: refusal kind/wording differs; the fix route so far ports pin off_judge into scx overflow (own design); not checked on these tests |
| `cost_tests::a_round_refused_into_a_hollow_searches_for_the_largest_radius_that_fits` | doc | [113] | G5 | blend | e | - | triage G5: fit size or wording differs; no per-test diagnosis |
| `cost_tests::a_round_too_large_is_refused_once_with_certify_geometry_off` | doc | [114] | G5 | blend | a | J | triage G5 + refuse-kind-2/3 h/o: refusal kind/wording differs; the fix route so far ports pin off_judge into scx overflow (own design); not checked on these tests |
| `blend_fit::a_huge_round_whose_corner_fails_is_reduced_to_one_that_builds` | engine | [154] | G5 | blend | e | - | triage G5: fit size or wording differs; no per-test diagnosis |
| `blend_fit::crease_round_too_large_for_a_narrow_round_reduces_to_fit` | engine | [61] | G5 | blend | e | - | triage G5: fit size or wording differs; no per-test diagnosis |
| `tests::a_rim_clicked_once_is_one_item_not_its_pieces` | ui-egui | [192] | G6 | make | b | M | ks57-1..3 h/o: join_circle_runs ported but no joined extrude entry; pin joins before extrude; + adapter call |
| `tests::a_pick_where_a_seam_splits_a_rim_is_on_that_rim_on_a_large_body` | engine | [92] | G6 | test-expectation-only | c | R | swap-time G6: test picks the seam first on scx |
| `chain_tests::a_blend_without_tangent_propagation_says_which_smooth_continuations_it_left_sharp` | doc | [111] | G6 | test-expectation-only | c | R | swap-time G6: seam position changes piece count; both correct |
| `naming_history_tests::a_round_saved_on_a_whole_closed_edge_builds_again_where_a_seam_split_it` | engine::integration | [100] | G6 | test-expectation-only | c | M | ks57-3 h/o: scx circle is one whole edge, lookup finds it exactly |
| `appearance_tests::vertex_markers_leave_out_where_a_seam_splits_a_rim` | ui-egui | [104] | G6 | adapter-only | c | M | ks57-3 h/o: scx sphere keeps collapsed pole edges (design); adapter leaves them out |
| `tests::circular_items_measure_as_whole_rims_and_surfaces` | ui-egui | [105] | G6 | make | b | M | ks57-1..3 h/o: join_circle_runs ported but no joined extrude entry; pin joins before extrude; + adapter call |
| `tests::circular_rim_hover_click_and_dialog_pick_take_the_whole_rim` | ui-egui | [106] | G6 | unknown | e | - | ks57-3 h/o: still fails on highlight mesh density vs mesh(); suspected adapter, unconfirmed |
| `tests::curved_face_hover_selection_and_dialogs_cross_the_seam` | ui-egui | [107] | G6 | unknown | e | - | ks57-3 h/o: still fails on highlight mesh density vs mesh(); suspected adapter, unconfirmed |
| `tests::a_loft_meets_the_extrusion_below_its_face_with_the_continuity_asked` | engine | [34] | G7 | measure/bodyq | a | M | loft-1 h/o: G3/G4 rates across a face missing; pin normal_section (ledger: replaced by enclose) ported as sampled |
| `tests::loft_intersect_that_trims_one_edge_changes_the_body` | engine | [129] | G7 | boolean | a | R | loft-2 h/o, PF4669: pin copy_and_add_analytics (ledger: replaced, net stays a net) ported; SC not run |
| `tests::a_surface_loft_meets_the_extrusion_of_its_section_with_the_continuity_asked` | engine | [54] | G7 | measure/bodyq | a | M | loft-1 h/o: G3/G4 rates across a face missing; pin normal_section (ledger: replaced by enclose) ported as sampled |
| `tests::surface_loft_through_3d_sketch_curves` | engine | [56] | G7 | make | b | M | loft-1 h/o: loft/space rail refusal kind (pin rail_curve_hit) + adapter closed-section check |
| `tests::surface_loft_through_3d_sketch_curves_with_guide_rails` | engine | [57] | G7 | adapter-only | d | M | swap-time G7: adapter rail-count and closed-section checks |
| `loft_rails_tests::sections_alike_within_a_millionth_share_their_knots_and_build` | kernel | [191] | G7 | test-expectation-only | c | M | swap-time G7; docs/12 loft-share-creases-simple-knots |
| `loft_rails_tests::a_hull_through_one_spline_a_section_is_one_face` | engine::integration | [71] | G7 | make | e | - | loft-1/2 h/o: loft feature fails, error not read |
| `loft_rails_tests::a_loft_to_a_point_follows_three_or_four_rails` | engine::integration | [72] | G7 | adapter-only | d | M | swap-time G7: adapter rail-count and closed-section checks |
| `tests::reblend_preserves_earlier_turn_choice_and_history` | kernel | [102] | G8 | test-expectation-only | c | R | counts-1 h/o: fork test predates pin 7b734a1394b; scx matches pin |
| `tests::three_rounds_at_a_corner` | kernel | [103] | G8 | test-expectation-only | c | R | counts-1 h/o: fork test predates pin 7b734a1394b; scx matches pin |
| `corner_tests::rim_rounds_mitre_at_inside_and_outside_corners_by_default` | engine | [91] | G8 | test-expectation-only | c | M | counts-2 h/o, PF4667: one cylinder per side, volumes agree 1e-12 (ruled) |
| `manage_tests::a_dry_run_of_that_delete_changes_nothing_and_the_delete_keeps_the_link` | engine | [97] | G8 | unknown | e | - | counts-1/2 h/o: linked hole not refreshed; naming vs adapter not found |
| `manage_tests::a_resized_hole_is_deleted_and_the_link_stays` | engine | [98] | G8 | unknown | e | - | counts-1/2 h/o: linked hole not refreshed; naming vs adapter not found |
| `tests::end_plate_apply_to_the_lit_ends_and_remove_from_all_but_the_first` | ui-egui | [204] | G8 | unknown | e | - | counts-2 h/o: not looked at |
| `free_form_faces_are_nurbs_patches_their_mesh_lies_on` | exchange::topology | [175] | G8 | test-expectation-only | c | R | swap-time G8: scx seam is an exact Line |
| `convert_tests::a_hole_reaching_into_a_bend_is_refused_and_a_deep_pocket_kept` | engine | [37] | G9 | planar | a | M | touching-1 h/o: pin loose reader region_loops_with_data (ledger: replaced by new_collapsing) ported as from_loose_drawn + adapter |
| `cuts::a_cut_out_with_a_corner_on_the_sheets_edge_at_a_bend_folds_with_the_sheet` | engine | [39] | G9 | planar | b | M | touching-2 h/o: arrange_boolean (ledger: ported) refused an answer pinched at a point |
| `cuts::holes_in_a_folded_spline_sheet_with_a_notch_a_hair_from_its_seam_are_cut` | engine | [43] | G9 | planar | e | - | touching-2 h/o: third cause, undiagnosed |
| `recognize::a_plate_widened_by_a_strip_a_hair_off_its_faces_keeps_the_strip` | engine | [44] | G9 | planar | a | M | touching-2 h/o: short_runs (ledger: replaced by without_short) + pin two-scale read + adapter |
| `tests::fold_past_zone_material_one_side_holds` | engine | [46] | G9 | planar | b | M | touching-2 h/o: arrange_boolean (ledger: ported) refused an answer pinched at a point |
| `tests::imported_cubic_outlines_extrude_to_valid_solids` | io | [83] | G9 | test-expectation-only | c | R | swap-time G9: path h crosses itself; scx refusal correct (PF4670) |
| `tests::quarter_tube_checks_both_walls_and_measures_the_overhang_in_each_direction` | feature-fabrication | [176] | G10 | test-expectation-only | c | R | swap-time G10: same overhang area, one face not two |
| `tests::the_footprint_on_p_is_the_faces_lying_in_it_facing_down` | feature-fabrication | [177] | G10 | boolean | b | M | fit-1 h/o: planar_faces_on (ledger: ported) ignored caller tolerance + adapter |
| `tests::touch_within_tol_on_records_with_tolerances` | feature-fabrication | [178] | G10 | boolean | b | M | fit-1 h/o: planar_faces_on (ledger: ported) ignored caller tolerance + adapter |
| `midsurface_samples_tests::the_sheet_metal_brackets_midsurface_is_its_volume_over_its_thickness` | engine::integration | [170] | G10 | measure/bodyq | b | M | fit-3 h/o: point_on_face ledger-mapped to face_uv, no edge class; ported + adapter |
| `tests::overhang_report_checks_a_countersink_at_its_angle_limit` | engine::integration | [172] | G10 | measure/bodyq | f | M | fit-1 h/o: ConeNormalCircle::interval was unmapped (new at repin4); ported |
| `tests::the_acceptance_stiffened_panel_pairs_its_drafted_walls_and_reports_its_lofts` | engine::integration | [173] | G10 | planar | b | R | fit-2 + touching-2 h/o: planar boolean read at caller tol, pin two scales; scx probe only |
| `tests::hostile_spline_input_is_refused` | geom | [185] | G11 | nurbs/forms | b | M | geom-1 h/o: tensor::point (ledger: ported) lacked the domain check |
| `tests::a_crown_fills_out_to_the_side_the_neighbours_face` | geom | [80] | G11 | adapter-only | d | M | swap-time G11: fork-adapted test builds its arcs unlike the pin test |
| `tests::a_sphere_comes_down_to_each_target_within_its_error` | geom | [186] | G11 | mesh | a | M | geom-2 h/o: Quadric::best ledger not-needed "by design", collapse_to replaced; pin placement ported |
| `tests::hostile_spaces_are_refused` | geom | [187] | G11 | adapter-only | d | M | swap-time G11: adapter calls Confluent::lowest / check_continuous |
| `tests::interpolation_meets_values_and_derivatives` | geom | [81] | G11 | adapter-only | d | M | swap-time G11: adapter calls Confluent::lowest / check_continuous |
| `tests::spline_interpolation_with_end_derivatives` | geom | [82] | G11 | adapter-only | d | M | swap-time G11: adapter calls Confluent::lowest / check_continuous |
| `tests::a_loft_end_above_g0_on_a_face_follows_square_and_drafted_walls` | engine | [33] | G12 | test-expectation-only | c | R | bool-1 h/o: Prove-only gap (builds under Sample); 12-15 ruling tier L; test runs Certified |
| `shell_regressions::a_shell_of_two_sweeps_from_one_circle_meets_past_their_tangent_point` | engine::integration | [65] | G12 | boolean | e | - | bool-1 h/o, PF4674: 600 s timeout, operands pass alone; runaway call not found |
| `boolean_regression_tests::a_box_filling_a_trough_that_touches_the_bottom_cuts_and_intersects` | engine::integration | [66] | G12 | boolean | e | - | bool-1/2 h/o, PF4675: two bodies vs one; not started |
| `boolean_regression_tests::a_whole_turn_revolve_cut_from_a_whole_turn_revolve_body_builds` | engine::integration | [67] | G12 | unknown | e | - | bool-1 + names-2 h/o: lost history names on whole-turn revolve; not diagnosed |
| `boolean_regression_tests::cutting_revolved_band_with_debossed_pocket_chamfer_meeting_rim` | engine::integration | [68] | G12 | boolean | a | R | bool-2 h/o: pin IIREdgeBrep edge classification absent from scx stage-3 contacts; SC test not run |
| `tests::a_design_saved_with_the_rim_in_two_pieces_keeps_them` | engine | [48] | G13 | blend | a | M | knots-1 h/o: profile_on_knots (ledger: replaced by embed) + walled net under Sample (wall_and_plane_round partial) |
| `tests::a_filleted_spline_walls_rim_is_the_profiles_offset_as_one_compact_spline` | engine | [135] | G13 | blend | a | M | knots-1 h/o: profile_on_knots (ledger: replaced by embed) + walled net under Sample (wall_and_plane_round partial) |
| `tests::a_free_form_edge_projects_as_one_spline_with_its_own_knots` | engine | [49] | G13 | sketch/projection | c | M | knots-2 h/o: scx edge is exact rational deg 7; SolidCraft chorded it; scx now hands a certified cubic |
| `tests::a_sketch_on_a_filleted_spline_walls_top_face_gets_the_rim_as_one_spline` | engine | [50] | G13 | blend | a | M | knots-1 h/o: profile_on_knots (ledger: replaced by embed) + walled net under Sample (wall_and_plane_round partial) |
| `tests::projected_curve_pieces_keep_no_joint_they_run_through_smoothly` | engine | [142] | G13 | test-expectation-only | c | M | swap-time G13: neither kernel is exact on a sphere; variant passes on both |
| `tests::a_fitted_hole_that_crosses_a_near_wall_keeps_its_source_facets` | feature-mesh-fit | [179] | G14 | mesh | a | R | mesh-1 h/o: scx-mesh parts (own design) dropped a sliver; fixed by own rule, no pin rule maps; 20 vs 18 faces left (PF4704) |
| `tests::an_analytic_cap_budget_keeps_the_original_closed_facets` | feature-mesh-fit | [180] | G14 | test-expectation-only | c | R | mesh-1 h/o: scx more exact / budget not quiet cap (docs/12 mesh-fold-keeps-overlapping-faces) |
| `tests::coplanar_triangles_facing_opposite_ways_stay_separate_faces` | feature-mesh-fit | [101] | G14 | test-expectation-only | c | R | mesh-1 h/o: scx more exact / budget not quiet cap (docs/12 mesh-fold-keeps-overlapping-faces) |
| `tests::many_holes_keep_the_source_facets_when_analytic_work_is_bounded` | feature-mesh-fit | [181] | G14 | test-expectation-only | c | R | mesh-1 h/o: scx more exact / budget not quiet cap (docs/12 mesh-fold-keeps-overlapping-faces) |
| `tests::a_folded_sliver_refusal_names_the_failed_check` | feature-mesh-fit | [182] | G14 | test-expectation-only | c | R | mesh-1 h/o: scx more exact / budget not quiet cap (docs/12 mesh-fold-keeps-overlapping-faces) |
| `tests::fillet_edges_meeting_at_the_front_corner_of_the_arc` | engine | [36] | G15 | test-expectation-only | c | M | blendmisc-1 h/o: exact volumes agree 1e-9; test compares mesh volume |
| `run_strict::grazing_cut_names_the_original_selectable_face` | cli::integration | [85] | G15 | test-expectation-only | c | M | blendmisc-1 h/o: pin Bad CurveCusp at 15.10, scx valid (PF4683) |
| `robustness::a_boundary_found_across_a_seam_is_not_used` | engine | [62] | G15 | measure/bodyq | b | M | blendmisc-1 h/o: pick::edges (ledger: ported) took a collapsed apex edge |
| `tests::counterbores_that_run_together_or_break_out_are_not_whole_holes` | engine::integration | [167] | G15 | adapter-only | d | M | swap-time G15: hole_callout ray side choice |
| `tests::countersinks_that_run_together_or_break_out_are_not_whole_holes` | engine::integration | [168] | G15 | adapter-only | d | M | swap-time G15: hole_callout ray side choice |
| `sweep_options_tests::a_circle_wider_than_a_rims_tightest_bend_cuts_round_it` | engine::integration | [73] | G16 | adapter-only | d | R | sweep-1 h/o: adapter refuses folds; scx has the pin route (combine_folded); diff unverified |
| `sweep_options_tests::a_join_that_keeps_a_swept_fold_is_refused_naming_the_fold` | engine::integration | [74] | G16 | adapter-only | d | R | sweep-1 h/o: adapter refuses folds; scx has the pin route (combine_folded); diff unverified |
| `sweep_options_tests::a_sweep_along_each_edge_of_a_coil_is_its_closed_form_or_refused` | engine::integration | [165] | G16 | test-expectation-only | c | R | swap-time G16: pick equidistant from two edges |
| `sweep_options_tests::a_sweep_round_a_circle_edge_begun_at_a_joint_of_its_pieces_builds` | engine::integration | [166] | G16 | make | b | R | sweep-1/2 h/o: path_as_arc ported but sweep_joined did not route coaxial arcs (sweep_placed partial) + test change (4,6,4) |
| `hole_direction_ui_tests::a_hole_picked_on_a_round_bar_drills_to_its_axis_as_its_arrow_shows` | ui-egui | [207] | G17 | tess | a | R | pick-1 h/o, PF4710: scx-tess own facet planning (30 even) vs pin 56 uneven; not fixed |
| `hole_place_ui_tests::several_holes_on_a_round_face_are_one_per_pick` | ui-egui | [209] | G17 | tess | a | R | pick-1 h/o, PF4710: scx-tess own facet planning (30 even) vs pin 56 uneven; not fixed |
| `tests::classify_points_handles_hollow_tube_boundary_grid_and_tolerance_band` | engine | [150] | G17 | measure/bodyq | a | M | pick-1 h/o: pin per-axis vertex band ported (pin bug, PF4709) over scx own band |
| `hole_face_tests::a_hole_at_a_cone_apex_beside_another_bodys_face_is_accepted` | engine::integration | [76] | G17 | measure/bodyq | a | R | pick-1 h/o: query::normal::certify (ledger: replaced by enclose) ported; SC confirm pending |
| `tests::a_level_of_a_smooth_mesh_is_lit_smoothly` | ui-egui | [210] | G18 | mesh | e | - | tess-1 h/o, PF4708: unverified |
| `tests::a_moved_sphere_shows_in_wireframe` | ui-egui | [211] | G18 | tess | a | R | tess-1 h/o, PF4707: scx sphere mesh carries collapsed pole edges; pin planner has none |
| `tests::a_cones_apex_has_each_triangles_normal_on_the_gpu` | gpu | [188] | G18 | tess | a | M | tess-1 h/o: plan_poles (ledger: replaced) pin rule ported |
| `tests::rational_sphere_pole_normals_follow_rigid_placements_on_cpu_and_gpu` | gpu | [189] | G18 | tess | a | R | tess-1 h/o, PF4705: pin eval_surface Revolved form (ledger: replaced by to_nurbs); + adapter GPU packing |
| `network_tests::a_curve_with_a_corner_is_refused_naming_the_corner` | engine | [146] | G19 | make | a | M | surfb-1 h/o: boundary network (fit_direction ledger: replaced) lacked pin refusals Miss/PointInside/Corner + adapter wording |
| `network_tests::a_g3_blend_at_a_curved_sheet_corner_keeps_both_seams` | engine | [147] | G19 | unknown | e | - | swap-time G19: passes with a later scx main; the fixing change is not recorded |
| `network_tests::a_tangent_strength_is_built_saved_and_reloaded` | engine | [59] | G19 | adapter-only | d | M | swap-time G19: adapter wording only |
| `network_tests::hostile_networks_are_refused` | engine | [148] | G19 | make | a | M | surfb-1 h/o: boundary network (fit_direction ledger: replaced) lacked pin refusals Miss/PointInside/Corner + adapter wording |
| `tests::dimension_tool_dimensions_the_end_of_a_variable_fillet` | ui-egui | [202] | G20 | blend | e | - | PF4616 staffed, no hand-off; triage reading: end edge NURBS where pin gives an arc |
| `tests::dimension_tool_dimensions_the_radius_where_two_fillets_meet` | ui-egui | [203] | G20 | blend | e | - | PF4616 staffed, no hand-off; triage reading: end edge NURBS where pin gives an arc |
| `drawing_dimension_tests::a_variable_fillets_end_arcs_read_their_radius_face_on` | engine::integration | [169] | G20 | blend | e | - | PF4616 staffed, no hand-off; triage reading: end edge NURBS where pin gives an arc |
| `preselect_tests::thread_size_suggestion_reopens_without_changing_saved_thread_parameters` | ui-egui | [214] | G21 | adapter-only | d | M | thread-1 h/o: restored_thread_pick roundoff bound |
| `thread_tests::a_saved_segmented_thread_flank_pick_does_not_select_a_different_face` | engine | [162] | G21 | adapter-only | c | M | thread-1 h/o: scx screw one layout by design (PF1713); lookup fallback in adapter |
| `tests::a_g2_rounds_boundaries_above_a_thread_are_drawn_and_picked` | ui-egui | [216] | G21 | adapter-only | d | M | thread-1 h/o: adapter one_kind port + test counts pin half-turn pieces |
| `weld_tests::a_built_weld_s_bead_is_shown_measured_and_exported` | engine | [161] | G22 | unknown | e | - | PF4618 not staffed |
| `tests::a_seam_near_a_tube_s_end_is_refused_or_drawn_without_its_edge_zone` | feature-weld | [184] | G22 | unknown | e | - | PF4618 not staffed |
| `tests::welding_all_found_joints_round_a_flush_tab_gives_its_slot_one_weld` | doc | [124] | G22 | unknown | e | - | PF4618 not staffed |
| `tests::the_silhouette_of_conic_rounds_closes` | engine | [52] | G23 | unknown | e | - | PF4619 not staffed |
| `tests::closed_sweeps_and_offsets_stay_surfaces` | engine | [55] | G23 | unknown | e | - | PF4619 not staffed |
| `tests::a_shaft_a_bore_and_a_bore_the_layer_closes` | doc | [123] | G23 | unknown | e | - | PF4619 not staffed |
| `tests::a_clean_net_checks_with_no_findings` | engine::integration | [69] | G24 | nurbs/forms | f | R | PF2084: pin net_check ledger not-ported |
| `tests::two_points_0_02_apart_are_found_with_stable_ids` | engine::integration | [70] | G24 | nurbs/forms | f | R | PF2084: pin net_check ledger not-ported |
| `tests::control_net_commands_reply_with_their_schemas` | engine::integration | [79] | G24 | nurbs/forms | f | R | PF2084: pin net_check ledger not-ported |
| `thread_tests::a_modelled_thread_in_a_hole_that_runs_into_a_bore_builds` | engine | [64] | G25 | unknown | e | - | PF4072: merge that adds the warning not found |
| `hole_face_tests::countersunk_hole_on_plane_tangent_to_cylinder_succeeds_across_tolerance_band` | engine::integration | [77] | G25 | unknown | e | - | PF4072: merge that adds the warning not found |
| `hole_face_tests::countersunk_hole_on_plane_tangent_to_cylinder_with_flip_succeeds_across_tolerance_band` | engine::integration | [78] | G25 | unknown | e | - | PF4072: merge that adds the warning not found |
| `cuts::a_corner_round_tangent_a_hair_inside_the_edge_cuts_and_takes_a_later_hole` | engine | [38] | G26 | planar | e | - | PF4620 not staffed (45 has the G9 planar-undecided message) |
| `cuts::a_round_hole_touching_a_walls_end_at_a_closed_corner_stays_a_hole_of_the_wall` | engine | [42] | G26 | planar | e | - | PF4620 not staffed (45 has the G9 planar-undecided message) |
| `tests::an_elliptical_cut_out_crosses_a_fold_across_slanted_edges` | engine | [45] | G26 | planar | e | - | PF4620 not staffed (45 has the G9 planar-undecided message) |
| `action_matrix_sample` | cli::action_matrix | [0] | G27 | unknown | e | - | PF4621; at 928 the action matrix fails on face.draft_neutral, not shell |
| `corpus_designs_name_alike_every_build_and_fail_where_a_reference_is_gone` | cli::naming_corpus | [109] | G27 | unknown | e | - | PF4621; at 928 the action matrix fails on face.draft_neutral, not shell |
| `tests::a_surface_thickened_past_its_bends_radius_is_refused_naming_the_radius` | engine | [35] | G28 | offset | e | - | PF4622 not staffed |
| `tests::thicken_a_saved_sculpted_refined_form_keeps_source_and_requires_a_valid_solid` | engine | [58] | G28 | offset | e | - | PF4622 not staffed |
| `tests::surface_loft_walls_face_out_and_older_designs_keep_theirs` | engine | [144] | G29 | make | e | - | PF4623 not staffed |
| `tests::surface_revolve_faces_follow_the_profile_and_older_designs_keep_theirs` | engine | [145] | G29 | make | e | - | PF4623 not staffed |
| `tests::exact_region_queries_at_ui_default_tolerance_qualify_all_eight_families_and_the_complete_filter_union` | ui-egui | [205] | G30 | unknown | e | - | PF4624 not staffed |
| `tests::tight_region_queries_qualify_all_eight_native_primitives_and_filter_union` | ui-egui | [206] | G30 | unknown | e | - | PF4624 not staffed |
| `repair_mesh_tests::a_repair_cancelled_while_it_runs_is_a_cancelled_kernel_step_not_an_invalid_mesh` | doc | [120] | G31 | check | e | - | PF4625 not staffed |
| `drag_tests::a_folding_loft_preview_left_behind_stops_inside_its_check` | ui-egui | [15] | G31 | check | e | - | PF4625 not staffed |
| `convert_tests::converted_plate_side_accepts_an_exact_face_sketch_attachment` | engine | [95] | G32 | unknown | e | - | PF4626 not staffed |
| `tests::every_flat_face_of_a_folded_round_sheet_takes_an_attached_sketch` | engine | [132] | G32 | unknown | e | - | PF4626 not staffed |
| `tests::project_to_surface_along_the_curves_sketch` | engine | [51] | G33 | unknown | e | - | PF4627 not staffed; triage reading: scx_paths span limit the pin applies only to edge paths |
| `corner_ui_tests::corner_candidates_agree_with_engine_spatial_curve_filter` | ui-egui | [84] | G33 | unknown | e | - | PF4627 not staffed; triage reading: scx_paths span limit the pin applies only to edge paths |
| `tests::the_silhouette_of_small_conic_rounds_far_out_closes` | engine | [53] | G34 | blend | e | - | PF2842: seam-dependent knife-tip loop; cause not found |
| `blend_arrow_tests::chamfer_arrow_on_a_hole_rim_points_at_the_upper_edge` | ui-egui | [193] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `corner_tests::a_tube_saved_with_the_old_auto_turn_keeps_its_swept_corners` | engine | [127] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::align_refuses_a_curved_face_and_still_takes_a_mesh_bodys_facet` | engine | [128] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::fastener_refuses_ambiguous_at_and_resolves_structured_picks` | engine | [130] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `dxf_tests::a_round_notch_over_a_junctions_far_edge_ends_the_cut_on_the_arc` | engine | [131] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_design_saved_with_two_projected_coil_rims_keeps_its_picked_profiles` | engine | [134] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `all_tests::editing_a_coil_in_a_moved_component_uses_the_picked_world_plane` | ui-egui | [194] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_face_pick_leaves_out_the_edges_a_round_already_meets` | ui-egui | [195] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `fillet_chain_pick_tests::fillet_and_chamfer_dialogs_accept_tangent_chain_through_a_small_chamfer_fillet_arc` | ui-egui | [198] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_ghosted_members_vertex_and_centreline_end_can_be_picked` | ui-egui | [199] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::rotate_member_edit_works_parallel_to_out_with_another_component_active` | ui-egui | [200] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::pipe_forms_size_the_face_with_one_start_turning_one_way` | ui-egui | [201] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_free_edge_across_the_contour_is_refused_with_its_cause` | doc | [110] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `kept_side_by_side::side_by_side_ends_as_in_order_at_the_edges` | doc | [118] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `kept_side_by_side::side_by_side_ends_as_in_order_on_random_bodies` | doc | [119] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `preselect_tests::failed_convert_mesh_submissions_keep_the_dialog_and_original_mesh` | ui-egui | [212] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `preselect_tests::patch_dialog_fills_a_loop_of_edges_that_is_not_planar` | ui-egui | [213] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_draft_that_would_cut_through_a_hole_near_the_side_is_refused_naming_it` | engine | [152] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `basics::a_checked_spline_gives_exactly_the_points_bspline_point_gives` | feature-shaft-spline | [183] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::an_extruded_cubic_reads_its_net_counts_knots_and_points` | engine::integration | [164] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::a_disabled_part_lets_clicks_through_its_faces_but_not_its_edges` | ui-egui | [215] | G35 | unknown | e | - | PF4628 probe row, not staffed |
| `tests::the_workspace_has_no_new_app_geometry` | xtask::bin/xtask | [20] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::a_sheets_views_prepare_each_body_once` | engine | [126] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::step_content_cache_reuses_bodies_bounds_and_mass_across_designs_links_and_sessions` | engine | [5] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::sheet_fill_dots_are_checked_on_every_paper_writers_grid` | engine | [149] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::the_viewport_crate_reads_no_variable_of_the_apps` | gpu | [8] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `cost_tests::counterbored_hole_pattern_with_distant_cylindrical_lugs_skips_run_on_intersects` | doc | [1] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `cost_tests::ok_takes_its_previews_round_and_only_checks_it` | doc | [2] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::a_saved_result_keeps_the_families_it_used_with_their_numbers` | doc | [3] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `export_snapshot::export_snapshot_writes_the_design_at_the_values_given` | cli::integration | [108] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `hole_place_ui_tests::holes_made_together_share_a_closed_folder_when_preferences_say_so` | ui-egui | [208] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::unnamed_pen_mirrors_match_before_recovery_with_integer_touch_coordinates` | ui-egui | [12] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::a_result_number_failure_fails_the_verdict_whatever_is_accepted` | xtask::bin/xtask | [21] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::a_result_that_changes_needs_a_raised_number` | xtask::bin/xtask | [22] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::the_result_number_check_alone_times_nothing_and_runs_nothing_again` | xtask::bin/xtask | [23] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::a_step_file_that_may_need_more_memory_than_there_is_is_warned_about` | io | [190] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::canvas_trace_modifier_wheel_normalises_notches_and_keeps_other_events` | ui-egui | [13] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::tap_discovery_keeps_waiting_then_offers_descriptor_choices` | ui-egui | [14] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::long_radial_labels_wrap_without_losing_the_action_name` | ui-kit | [18] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::wheel_backgrounds_do_not_cover_previous_wedge_labels` | ui-kit | [19] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `tests::fillet_replies_match_its_output_schema` | engine | [6] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `blend_fit::chamfer_and_fillet_explain_how_to_blend_an_open_rim` | engine | [7] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `large_step_import::a_step_file_too_large_for_the_memory_opens_with_a_warning` | engine | [160] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `overlays_tests::analysis_status_escape_owner_survives_egui_layout_repasses` | ui-egui | [16] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `overlays_tests::section_only_status_modal_owners_take_first_escape_across_real_layout_repasses` | ui-egui | [17] | APP | adapter-only | d | R | triage App list / swap-time sc-911 App: no kernel result differs |
| `cuts::a_drill_through_a_bend_is_cut_as_its_shadow` | engine | [40] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `cuts::a_hole_at_a_slant_in_a_plate_over_a_metre_long_is_cut_as_its_shadow` | engine | [41] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `tests::rounded_enclosure_shell_side_and_floor_attach_through_width_wall_and_reopen` | engine | [47] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `mass_size_shells_and_failures_come_when_asked` | exchange::contract | [174] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `tests::reconstructed_mesh_roles_keep_the_versioned_binary_identity` | doc | [4] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `thin_extrude_tests::a_thin_groove_with_spline_corner_walls_chamfers_past_its_rim` | engine::integration | [75] | TE | test-expectation-only | c | R | triage Test-expectation list: 1e-8..1e-6 relative or byte identity |
| `file_load_ui_tests::an_opened_design_shows_its_bodies_as_they_are_meshed` | ui-egui | - | new | unknown | e | - | new at 928: Option unwrap on None; no diagnosis |
| `scx_offset_ops::a_closed_shell_of_crossing_bosses_says_it_does_not_close_into_a_solid` | kernel | - | new | adapter-only | d | J | new at 928: scx now refuses BossInsetsPart, the pin kind (area-shell-1 h/o, PF4420); fork test asserts the older answer |
| `naming_history_tests::saved_symmetric_thicken_skin_names_survive_a_copy_and_reopen` | engine::integration | - | new | boolean | a | J | new at 928: drop coincide-928 README: 300 s timeout, 87% in scx exact lens-overlap certification (Rational arithmetic); passed at 911 |
| `navigation_cache_tests::a_body_whose_sampled_display_takes_past_its_budget_is_drawn_proved` | ui-egui | - | new | tess | e | - | new at 928: "it is drawn proved"; no diagnosis |

## Section B

## B. Blend and offset: what a code move would gain and lose

Sources: scx main at `48d313e3e0` (12-16). Pin source at `a10f65bfd5`. The ledger is `docs/research/88-data/pin_fn_ledger.tsv`: the area is column 6, the state column 7, the pin lines column 5. Task rows come from the scx-coord store (`tasks.jsonl`, `events.jsonl`). Costs come from `coord/pin-cost-survey-1213.tsv`. "Judgement" marks opinion; everything else is counted.

### B.1 Size

**Pin lines by ledger state** (function lines, column 5):

| state | blend | % | offset | % |
|---|---:|---:|---:|---:|
| replaced | 70,549 | 42.0 | 24,033 | 36.7 |
| ported | 51,536 | 30.7 | 15,128 | 23.1 |
| partial | 23,042 | 13.7 | 5,441 | 8.3 |
| unmapped | 8,883 | 5.3 | 13,831 | 21.1 |
| not-ported | 86 | 0.1 | 443 | 0.7 |
| not-needed + duplicate + whole | 13,696 | 8.2 | 6,693 | 10.2 |
| total | 167,792 | | 65,569 | |

**How firm "replaced" is.** In blend, 45,697 of the 70,549 replaced lines (65%) have no function-level target (column 8 empty). They were marked replaced by the bulk rule `PI-blend` (53,333 lines), and 46,731 lines are basis `JUDGED`. In offset, 12,080 of the 24,033 replaced lines (50%) have no target, under `PI-offset`. So about two thirds of blend's "replaced" was judged module by module from the rule text. Nobody mapped it function by function.

**Largest replaced pin modules** (lines replaced, from the ledger's file path), and the scx code that replaces them according to the ledger's target and rule notes:

| pin module | replaced | scx replacement (ledger target / rule note) |
|---|---:|---|
| blend `fillet_executive/` (session.rs, session/, p1-p3) | 19,390 | `plan`, `classify`, `faces`, `insert`, `blend_with` over one `Draft` (14,738 lines rule-only) |
| blend `fillet_geom/` (p1-p6, surface_plane_curve) | 15,408 | corner events "in closed or certified form" in `geom`, `insert`, `trace`, `rib_march` (12,128 rule-only) |
| blend `fillet_solver/` | 9,607 | certified march `trace` over `scx_surface::blend::station` (7,098 rule-only) |
| blend `blend_corner/` (separate_ends, rollover) | 5,804 | `free_cap` (2,536), `corner`, `rollover`, `scx_ssi::general` |
| blend `fillet_corner/` | 4,749 | `classify`, `plan`, `corner`, `insert` (2,093 rule-only) |
| blend `fillet_standard_solver/` | 4,154 | `station`, a single certified solve (3,393 rule-only) |
| blend `fillet_intersector.rs` | 2,322 | certified march (no halving) |
| blend `blend_setback*`, `fillet_exact*` | 1,977 + 2,000 | `setback_fill`/`planar_fill`; `closed`, the `Blend::exact()` predicate |
| offset `offset_executive/` | 14,916 | `scx_local::replace` (`replace_faces`) 2,556, `scx_offset::terms`, `shell` (5,229 rule-only) |
| offset `offset_geometry_creation.rs` | 6,653 | certified/procedural offset surfaces (6,010 rule-only) |
| offset `curve_on_surfaces`, `shell_seams` | 803 + 544 | `scx_brep::seam` |

Offset's largest gap is unmapped, not replaced. `offset/construction` has 6,158 unmapped lines and nothing replaced.

**Code size on both sides** (non-test lines: lines after `#[cfg(test)]` are excluded; "code" also excludes comment and blank lines):

| | non-test | code |
|---|---:|---:|
| scx-blend `src` | 172,760 | 132,550 |
| pin solidcore-blend `src` + kernel `blend/` | 254,057 | 192,157 |
| scx-offset `src` | 36,901 | 27,765 |
| pin solidcore-offset `src` + kernel `offset/` | 66,811 | 52,776 |

scx-blend's largest modules (lines, tests included): `insert.rs` 22,405; `trace.rs` + `trace/` 18,739; `corner.rs` + `corner/` 13,010; `geom.rs` 9,353; `mixed` 10,087; `crease*` about 11,500; `planar_fill/` 6,727; `plan.rs` 6,699; `turn.rs` 6,399; `rib_march.rs` 3,637. scx-blend also leans on `scx_surface::blend` (24,249 lines). scx-offset's largest are `thicken` 3,224, `planar` 2,612, `shell` 2,517, `stations` 2,148 and `regions` 2,132; it also leans on `scx_local::replace`.

scx-blend's code is already about 69% the size of the pin's. This is not a small design that a port would grow into.

### B.2 What scx's design gives that the pin does not

**Exact surfaces where the pin fits.**
- `Blend::exact()` (04, 11-29 BL4) keeps a plane, cylinder, cone, sphere or torus for every round that has one. It costs about 0.2 µs against 23 µs for one station, and replaces the pin's `c3_try_analytic` chain and its flag.
- Every other round is a procedural `Definition::Blend` with a certified net bound (04, 11-26, 11-30 BL8b).
- Two entries in 12 show the fitted pin surface being wrong where scx is exact: `round-fit-inside-rolling-ball` (the pin is up to 3.7e-5 inside the rolling ball; scx is within 5e-9) and `constant-law-corner-coons-patch` (the pin gives a Coons patch; scx gives the corner ball).
- The pin's own G2 setback fill is carried as is (`g2-fill-bulges-past-planes`, "recorded and accepted for parity"). There is no gain there.

**Cases where the pin is wrong or refuses and scx is right.** Method: entries in `docs/12-solidcore-bugs.md` under Wrong solids, Curves and surfaces, and Differences by choice whose title names round, fillet, chamfer, blend, setback, shell, offset, thicken or hollow. That gives 64 entries; each entry's `- scx:` line was then classified.
- About 49 scx builds to the truth or closed form where the pin is wrong or refuses: 28 wrong-solid entries, 12 differences by choice and 3 in curves and surfaces, plus about 6 more classified by hand.
- About 10 scx refuses by name where the pin builds a wrong solid. Examples: `shell-of-hollow-body-fills-its-void`, `boss-on-chamfered-corner-dropped`, `blend-end-through-a-hollow-crosses-itself`.
- 3 are the same as the pin: `equal-radius-round-end-groin`, `thicken-refuses-far-side-of-creased-cut`, `g2-fill-bulges-past-planes`.
- About 2 are off-area keyword hits.

Almost all of the scx-correct entries are in scx-blend's own code: keep_features, crease, runout, law_ball, fit, turned_back, narrow_end. A line-for-line move of the pin modules behind them would bring these pin answers back, unless each one is carried again as a documented deviation.

**Tier X and "beyond the pin" rows.** 83 tier X rows match blend or offset: 79 open, 1 staffed, 3 done. 21 rows are tagged "beyond pin" or "scx-better" (17 open). These are mostly future scope, not something scx's design has already delivered. A code move leaves them where they are.

**Prove arm.** scx-blend has 280 `Owed::` sites and scx-offset 95 (grep of `src`). Each is a sampled arm next to a certified one. The certified arm exists because scx built its own route. The pin's routes are sampled only, so a pure line-for-line move would land only on the Sample side. Owner rulings 12-12 and 12-15 already allow pin logic as the Sample arm of a named fork.

**Speed** (from `coord/pin-cost-survey-1213.tsv`: op-only, instructions, Sample proofs, measured 12-13):

| set | n | median scx/pin | geometric mean | > 2x | worst |
|---|---:|---:|---:|---:|---:|
| fillets, random draw ("new") | 20 | 2.10 | 2.61 | 10 | 334 (22186 free caps) |
| fillets, earlier fixed list ("old") | 13 | 0.96 | 1.01 | 6 | 13.5 |
| offset (fixed list, not random) | 12 | 0.11 | 0.13 | 0 | 0.47 |

- The worst fillet ratios are `22186-free-caps-on-a-through-opening` 334x, `pt-580e872f8f129860` 175x, `every-pocket-rim-edges-r2` 32x, `cov-fillet-exact-oblique-plane-cone-rim` 13.5x, and 14755 / 1207 / report-peg-step at 7-8x.
- Of the 76 entries in `docs/13-slower-than-solidcore.md`, 44 are blend, 6 offset and 26 other (classified by heading keyword).
- So, measured: blend is typically about 2x slower than the pin, with a long tail. Offset is about 9x faster on the 12 cases measured.

### B.3 What it costs

Window: 12-09 to 12-16. Rows are PF rows created in the window whose title names blend, round, chamfer, setback, shell, offset, thicken, hollow, scx-blend or scx-offset, or whose area is blend or offset.

- **Volume:** 794 rows, 35% of the 2,254 PF rows created in the window. Of these, 571 are tier S or P.
- **Pin-route rows:** 148 match "port the pin's rule/route/logic/order/test" (65 rows) or "pin builds … scx refuses" (83 rows). 93 are done, 57 open and 8 staffed (counts from the task store at the time of reading).
- **Time per row** (first staffed/wip/owner event to the done close, from `events.jsonl`):

  | rows | n | median | p25 | p75 | p90 | summed row-hours |
  |---|---:|---:|---:|---:|---:|---:|
  | pin-route rows | 89 | 2.5 h | 1.6 h | 4.3 h | 10.5 h | 491 |
  | all blend/offset rows | 426 | 2.4 h | 1.4 h | 4.1 h | 7.0 h | 2,189 |
  | all PF rows | 1,184 | | | | | 6,251 |

  Row-hours overstate builder-hours, because a builder often holds several rows at once.
- **Pin-route rows are not cheaper.** They take the same median time as other blend/offset rows, and have a fatter tail (p90 10.5 h against 7.0 h).
- **SolidCraft impact:** of the 217 failures in `failing-928.tsv`, 63 name a fillet, round, chamfer or blend and 13 name a shell, offset or thicken (keyword match on test name and message).
- **Recurring themes** among the 571 S/P rows (keyword counts; a row can match several):

  | theme | rows |
  |---|---:|
  | refusals | 278 |
  | Sample/Prove/certify | 137 |
  | SolidCraft-origin | 141 |
  | Full check / invalid | 99 |
  | wrong volume or faces | 74 |
  | slow | 72 |

  The most frequent named causes are `TopologyChanges` 26, `TooLarge` 24, `SsiRefused` 16, `Unrolled` 16, `CurveShape` 12, `TrimShape` 9, `LoopsCross` 9 and `PcurveOffEdge` 9. Together they make one pattern: scx's certified march or trim declines, or reads the topology differently, where the pin's sampled route builds (for example PF2602: "#851 plate r 9-20: scx refuses Unrolled; the pin builds").

### B.4 Per module: keep or move

What a move does to each gain from B.2 (judgement, based on the counts above):
- **Exact surfaces and bug fixes:** lost wherever the module moved is the one that makes them. They return only as recorded deviations from the moved code.
- **Prove arm:** kept if the move becomes the Sample arm of a fork. Lost if it replaces the certified code.
- **Speed:** blend gains, because the slow paths are the certified march and trim. Offset loses.

| pin module (replaced lines) | recommendation | reason (judgement) |
|---|---|---|
| `fillet_solver/` + `fillet_standard_solver/` + `fillet_intersector.rs` (16.1k) | **Move, as the Sample arm** | The ~2x median slowdown and the Unrolled / Uncertified / RibTrace refusals come from the certified march. The pin's stepping solver as Sample (already done once in `rib_march`) gains speed and parity, and keeps Prove. |
| `fillet_executive/` (19.4k) | **Keep scx's shape; move the decision functions** | One `Draft` and `&Brep` in is the scx architecture, and moving SMLib live-store orchestration gains nothing. The end, cap and overflow routing rules are where "pin builds, scx refuses" rows come from. 14.7k of these lines are rule-only, so audit them function by function first. |
| `fillet_geom/` (15.4k) | **Keep the closed forms; audit the 12.1k rule-only lines** | The exact rounds and the certified rails are where the bug-12 wins are. Unmapped branches in this module are a likely source of parity gaps. Move the branches, not the module. |
| `fillet_corner/` + `blend_corner/` (10.6k) | **Mixed** | Keep the corner ball and law corners (beats the pin's Coons patch and stretched law). Move the pin's setback, mitre and crease routing for non-mirror turns: rows like PF4376 already ask for that route. |
| `blend_setback*` (2.0k) | **Move (near neutral)** | scx already carries the pin's hole boundary and fill (`g2-fill-bulges-past-planes`, parity), so a move loses nothing measured. |
| `fillet_exact*` (2.0k + 1.1k rational) | **Keep scx** | The `exact()` predicate is O(1) (0.2 µs against 23 µs) and is the source of exactness. The pin's rational and conic classes can be added as extra predicate arms. |
| blend crease, keep-features and run-out code (the modules named in bug 12) | **Keep scx** | About 49 truth-building cases sit here. A move would bring back known wrong solids. |
| offset `offset_executive/` (14.9k) | **Keep scx** | Offset measured 0.11x the pin's cost (12 of 12 faster), and `replace_faces` is shared with local ops. Move only individual rules where a parity row names one. |
| offset `offset_geometry_creation.rs` (6.7k) | **Keep; port definitions case by case** | Certified offset surfaces. Parity items such as PF4397 (the pin's fitted degree-1 thread wall) are single definitions, not a module move. |
| offset `construction/` (6.2k unmapped) | **Port** (not a replaced module) | Nothing replaces it, so it is port work whichever way the code-move question goes. |

**Overall judgement.** For blend, do a code move only into the Sample arms of the solver, intersector and march, and into the corner and executive decision functions. Keep scx's surfaces, its exact-round predicate, and the modules that carry about 49 truth wins, so those fixes are not lost. For offset, keep scx's design: it is measured faster, and its gap is unmapped `construction`, not a design choice.

The cost of keeping scx's design is real: 148 pin-route rows and about 491 row-hours in 7 days. A line-for-line move of blend's 70k replaced lines would cost more than that. It would also reopen the bug-12 cases and give up the Prove arm unless forked.

## Section C

## C. Boolean, SSI, check, tess, HLR, sketch projection

Scope: scx-boolean, scx-ssi, scx-check, scx-tess, scx-hlr, and sketch projection (scx-planar `sketch_projection.rs`, with the silhouette side in scx-hlr). Repo state: solidcorex main 48d313e3e0 (12-16). "Measured" means counted from the named file. "Judgement" is labelled.

### C1. Size

**Pin lines by ledger state.** Source: `docs/research/88-data/pin_fn_ledger.tsv`, summing `loc` by `area` and `state`.

| area | pin loc | replaced | ported | partial | unmapped | not-needed + dup |
|---|---|---|---|---|---|---|
| boolean | 45,384 | 25,882 (57%) | 9,025 (20%) | 3,524 (8%) | 3,695 (8%) | 3,258 (7%) |
| ssi | 27,378 | 14,207 (52%) | 7,282 (27%) | 1,400 (5%) | 3,105 (11%) | 1,384 (5%) |
| check | 8,722 | 6,236 (71%) | 2,037 (23%) | 0 | 291 (3%) | 158 (2%) |
| tess | 15,968 | 6,305 (39%) | 5,739 (36%) | 1,262 (8%) | 2,029 (13%) | 633 (4%) |
| hlr | 11,372 | 3,596 (32%) | 7,263 (64%) | 0 | 49 | 464 (4%) |
| sketch projection (pin `*/fit_projection.rs`, `spline_projection.rs`, `conic_projection.rs`, all areas) | 3,217 | 543 (17%) | 2,464 (77%) | – | – | 210 (7%) |

The ledger's own `sketch` area (429 lines) is the constraint solver, not projection, so it is left out here.

**The largest replaced pin files** (replaced loc / total loc, and the scx target the ledger names):

- boolean:
  - `topology/proto_topology/p1.rs, p2.rs, p3.rs` (8,430 / 9,889) → `scx_boolean::faceface` (stretch, spread_end, on_rim) and `classify::strips`
  - `boolean/merge/p4*.rs` (arena_pair, kernel_adapter, p4; 4,945 / 6,687) → `classify::classify`, `BooleanDefect`
  - `boolean/topology_intersector/p1.rs, p2.rs` (2,642 / 7,710) → faceface stages 4 and 5
  - `boolean/edge_history.rs` (1,204 / 1,213) → planar edge lineage
  - `intersect/curve_class/p7.rs` (1,082) → `faceface::sections`
- ssi:
  - `intersect/surface_intersector/p1.rs to p5.rs` plus `singular_splits` (7,316 / 10,374) → `scx_ssi::general` (march, certified tracing, tangent trace)
  - `adv_surface_intersector.rs` (1,425)
  - `curves.rs` (1,144)
  - `patches/taylor.rs` and `surface3.rs` (1,363)
- check:
  - `validation/pointers.rs` (2,091 / 2,705) → `scx_check::tube`
  - `assert_valid/edge.rs` (902) → `gaps`
  - `assert_valid/brep.rs` and `assert_valid.rs` (1,259) → `findings`
- tess:
  - `mesher/mod.rs` (1,640 / 4,221) → `grid::Grid::lattice`
  - `query/tess.rs` (736)
  - `simplify.rs` (716) → scx-mesh
  - `mesher/cdt.rs` (357 / 1,511) → `guided`
- hlr:
  - `blend/hcr.rs` (1,455) → `visibility::Scene::hidden_lines`
  - `intersect/surface_silhouette.rs` (942, a forwarder)
  - `hlr.rs` (593 replaced, 2,981 ported)

**scx code that does the work.** Measured with `wc` over `crates/<c>/src`. Test lines are `*test*` files plus everything after the first `#[cfg(test)]` in each file.

| crate | non-test | test | largest modules (lines including inline tests) | pin loc / scx non-test |
|---|---|---|---|---|
| scx-boolean | 59,153 | 18,514 | faceface 12,725; build 8,836; imprint 6,729; contact 3,773; guard 3,140; classify 2,631 | 0.77 |
| scx-ssi | 63,086 | 30,146 | general 64,880; analytic 26,663; two_point 1,144 | 0.43 |
| scx-check | 25,408 | 20,073 | cross 28,051; radial 4,560; loops 2,694; findings 2,016; gaps 1,908 | 0.34 |
| scx-tess | 19,773 | 7,647 | grid 5,905; curved 5,902; edge 3,276; face 2,683; shape 2,494; sampled 1,715 | 0.81 |
| scx-hlr | 10,601 | 1,158 | visibility 3,839; freeform 1,972; contour 1,189; outline 1,133; silhouette 1,086 | 1.07 |
| sketch_projection.rs (scx-planar) | 2,100 | 34 | – | ~1.5 |

What the table shows (measured): two scx designs are far larger than the pin code they replace.

- scx-check is 2.9x the pin's validation code. `cross` alone (28k lines, the face-pair crossing test) has no pin counterpart: the PF4322 row text says "the pin's check asks no face pair".
- scx-ssi is 2.3x the pin's.

Boolean, tess and HLR are close to the pin's size.

### C2. What scx's own design gives beyond the pin

**Correctness. Source: `docs/12-solidcore-bugs.md`, its index lines (17-294) classified by keyword and read by hand.**

- **Boolean.** I count 20 boolean "Wrong solids" entries where the pin is wrong and scx builds to a closed-form truth or names a refusal. Examples:
  - `rod-sliver-over-top-dropped`: 15 cases measured to the closed form
  - `cone-rod-touch-cut-drops-the-cone`
  - `near-parallel-boxes-union-and-intersection-swapped`
  - `thin-lens-intersection-empty`
  - `hair-apart-balls-whole-ball`
  - `dipping-corner-*`
  - `pole-touch-union-drops-a-ball`
  - `body-minus-itself-is-invalid-empty`

  Nearly all are near-tangent or near-resolution cases. scx handles them with certified merged points and the sub-resolution rule (04 rows of 11-27; ruling "sub-resolution is gone"). One case is only half done: `ball-on-torus-sliver-subtract-empty` at d = 1.2e-5 is still refused under PF3555.
- **SSI and queries.** The "Wrong intersections, projections and sections" group has 18 entries, mostly SSI or the analytic layer. Examples: `coaxial-surfaces-misclassified`, `boundary-range-ratio-drops-shared-edge`, `flat-contact-misread`, `rim-graze-point-dropped`, `antiparallel-planes-called-coincident`, `plane-saddle-node-extra-curves`.
- **Check.**
  - Eight index entries are pin results that fail the pin's own check.
  - Five are pin results that pass the pin's check while wrong: `check-passes-non-manifold-vertex`, where scx names the vertex, and four self-crossing loft, sweep or profile bodies.
  - The pin's check samples, and it has no face-pair crossing test.
- **Tess.** Six "Meshes" entries: `display-mesh-folds` (2,835 folds), `dimple-near-pole-mesh-fold`, `grid-thinned-chord-not-held`, `loft-display-mesh-misses-chord-and-angle` (0.109 off at chord 0.1), `ball-strip-meshed-onto-box-corner`, `mesh-fold-keeps-overlapping-faces`. scx's Prove meshes hold a certified chord error.
- **HLR.** One entry (`hidden-line-sliver-missed`) and one suspected (`rotating-sweep-silhouette`). Separately, PF2497 records the pin's 1e-4-of-scene coverage constant as a probable pin fault (research 74). scx states or certifies coverage instead.
- **Sketch projection.** No docs/12 entry. In area-sc911-sketch-3 test [139], scx projects an inner rim as an exact arc where the pin gives a spline fit (`coord/notes/area-sc911-sketch-3-handoff.md`).

**Parity table** (`coord/parity/table-721f28e92.tsv`, 12-06, an old build):

- booleans: 199 SAME and 88 NOT-COMPARED, with no GAP rows.
- Of the 199 SAME, 164 are certified or at truth, 24 sampled and 11 match the pin only.
- tessellation: 10 SAME.

**Tier X and beyond-pin rows open** (`scx-coord areas`): boolean 5, check 3, ssi 1, tess 0, hlr 0.

**Speed against the pin.** The `coord/case-cost-*.log` files compare scx base with scx head, not with the pin, so they say nothing here. Pin ratios come from `coord/notes/perf-census-1215.md` (main e9bb526ccc against pin 22ba5d37ce, op only, instructions:u).

- **Boolean corpus.** Table 2 has 103 re-measured `booleans*` calls (threads, sweeps, ladder and pin tests included):
  - median 1.02x
  - 48 calls faster than the pin
  - 9 over 2x; worst 5.77x (`20780-clipped-sphere-bore-opens-at-the-rim`), then 793 coil cut 4.86x and threaded blocks 2.5-3.1x

  Caveat: these calls were chosen because they back SD rows, so the set leans slow.
- **Earlier survey.** `coord/pin-cost-survey-1213.tsv` gives median 0.67x (n=24, booleans) and 0.76x (n=10, booleans_pin_tests). Its outliers (58x, 17x) were partly the harness's Full check, which perf-census later removed.
- **SSI.** Carried ratios, not re-measured:
  - PF3623 plane×NURBS: 43x
  - SD301 slot march: 44x
  - SD126: 12.7x
  - SD128: 9.5x
  - PF3702: 9-10x
- **Check.** Carried ratios, scx's certified Full check against the pin's sampled check:
  - SD266: 500x
  - SD40: 450x
  - SD364: 151x
  - SD394: 40x
  - SD347: up to 61x
- **Tess.**
  - Carried: SD12 ~1480x the triangles; SD146 45x; SD286 75x; SD342 59x.
  - Measured since, area-tess-parity-3 (12-15) on the 71-body corpus: Sample 87,056 triangles and 2,541M instructions, against the pin's 90,126 triangles and 3,748M. That is scx at 68% of the pin's cost.

**Prove and Sample arms.** Ports of pin logic now sit as Sample arms beside scx's certified (Prove) path at these sites:

- check: `cross::run_pairs`, owed under PF4322; the gap measure, PF3509
- boolean: classify through the pin's ray-fire, PF3821
- ssi: zero cells, PF3803
- tess: display mesh (PF2598, PF2607, PF4335, PF4407); the uv grid of Newton starts, PF3493

`Owed::` mentions in source: boolean 82 (19 kinds), ssi 116 (22), check 34 (11), tess 39 (9), hlr 12 (3).

### C3. What it costs

**Row volume per pin line.** Source: `scx-coord areas`, unfinished plus finished rows.

| area | rows (open + done) | rows per 1k pin lines |
|---|---|---|
| boolean | 97 + 180 = 277 | 6.1 |
| ssi | 62 + 138 = 200 | 7.3 |
| check | 90 + 145 = 235 | 27 |
| tess | 43 + 69 = 112 | 7.0 |
| hlr | 8 + 16 = 24 | 2.1 |

Check is the outlier: about 4x the row density of any other area here.

**Rows closed since 12-09** (scx-coord `tasks.jsonl`): boolean 65, check 96, ssi 53, tess 27, hlr 6.

**Builder time per row.** Measured from `events.jsonl`, first owner set to close. This counts queue time as well as work, so it is rough. Medians:

| area | rows | median | p75 | total |
|---|---|---|---|---|
| boolean | 54 | 2.8 h | 5.5 h | 397 h |
| check | 80 | 2.2 h | 4.9 h | 791 h |
| ssi | 44 | 3.0 h | 4.5 h | 380 h |
| tess | 21 | 1.5 h | 2.6 h | 291 h |
| hlr | 3 | 1.1 h | – | – |

Rows whose text says they port a named pin rule had a median of 1.4 h (n=8: PF2435, PF2963, PF2497, PF2598, PF2633, PF3493, PF1101, PF2607). All other rows had a median of 2.3 h (n=194). The sample is small.

**Rows that port one pin rule into scx's replaced code.** Found by grepping `coord/pin-fix-rows.md`: boolean 9 of 188 rows that name the crate, ssi 4 of 158, check 2 of 172, tess 8 of 69, hlr 2 of 20. Examples:

- boolean:
  - PF854: the pin's `speck_on_vertex` hull test
  - PF1853: `squeezed_into_balls`
  - PF1942: the pole end of a merged seam
  - PF2435: the `planes_part` plane-pair decision
  - PF2963, PF2978, PF4267: the pin's fitter route where scx refuses `NeedsFitter` or `DoesNotCut` and the pin builds
- tess:
  - PF1805: anisotropic grid spacing
  - PF2607, PF2633: display sizing and the face_size cap
  - PF4647: grid spacing with no crease pass
  - PF4710: facet planning for picks
- hlr:
  - PF2497: the `cover` step
  - PF4600: the Newton `refine` of cuts
  - PF4651: the ray root acceptance and grazing test
- check: PF3429, where the pin's Middles cap value thrashes

**Recurring themes** (judgement, from the row titles listed above):

1. **Near-tangent and coincidence-zone stalls.** The certified SSI or check cannot settle a pair, giving `Unresolved` or undecided findings. Examples: PF2652, PF2706, PF3438, PF3446, PF2836, PF3007. This is the largest group among check rows, where the pin simply samples.
2. **Perf of the certified path.** Full check timeouts and costs: PF3162, PF3426, PF3625, PF3765, PF3774, PF4073, PF4333. Display mesh under Prove: PF4336, 25 s against the pin's 0.32 s. Each of these was answered by adding a sampled arm.
3. **Capability refusals where the pin builds**:
   - SolidCraft group G12 (boolean-unsup): 5 tests
   - `NeedsFitter` and `RoundOverlap`
   - `DoesNotCut`
4. **Semantics differences that are not bugs.**
   - The pin's grazing test is per surface kind. scx's `Contact::Tangent` is not the same predicate, so a port needs a per-kind flag (area-sc911-drawing-2 hand-back).
   - Straight rim edge direction differs from the pin (area-sc911-sketch-3).

**What SolidCraft sees.** Source: `drop/solidcraft/failing-928.tsv`, 217 tests; test-name patterns, and some tests fall in more than one group.

- drawing (hlr): 17
- sketch projection: 19
- mesh: 14 (some of these are SolidCraft's own mesh reconstruction)
- boolean regression: 3 to 5
- Full check (cancel and Stop, gate-911 triage G31): 2

The 911 triage (`coord/notes/sc-failing-911-triage.md`) puts G2 drawing-exact at 12 tests and G4 sketch-curves at 9. So HLR and projection fail far more SolidCraft tests per pin line than the boolean does.

### C4. Per module: keep, move or neutral (judgement)

**scx-boolean faceface + classify** (replace the pin's proto_topology p1-p3, curve_class and merge/p4, about 15k pin lines): **keep the scx design.**

- Why: this is where the 20 docs/12 wrong-solid wins come from (near-tangent, sub-resolution, merged points). Corpus speed is at parity (median 1.02x, 48 of 103 calls faster), and there are 0 parity GAP rows in the 12-06 table.
- Lost by moving: those 20 correct results, the closed-form-tested near-touch families, and the certified merged-point accuracy that 04 builds on.
- Pin logic to adopt anyway: individual rules where scx refuses and the pin builds, ported as named rules (PF2963, PF4267 fitter route). This already runs at about 1.4 h per rule.

**scx-boolean edge lineage and provenance** (replaces `edge_history.rs`, 1.2k lines): **neutral, leaning move.**

- Why: SolidCraft's naming failures (911 G3, 10 tests) depend on provenance that matches the pin, and scx's own lineage adds no correctness.
- Lost by moving: little measured.

**scx-ssi general** (marching and certified tracing; replaces surface_intersector p1-p5, about 7.3k pin lines, with 65k scx lines): **keep Prove, and move the pin's sampled march in as the Sample arm** (PF3803 started this).

- Why:
  - The certified path holds most of the 18 docs/12 intersection wins.
  - Its perf rows run 9-44x.
  - Its "cannot settle" stalls feed the check and boolean rows.
- Lost by a full move: the certificates the check and boolean rely on, and the near-tangent correctness.

**scx-ssi analytic** (26.7k lines): **keep.** These are closed forms with no perf rows above 2x in the census. Lost by moving: the analytic docs/12 fixes (coaxial, antiparallel planes, plane-cone).

**scx-check cross, radial and tube** (replace `pointers.rs` and assert_valid; 6.2k pin lines replaced, 25k scx lines): **keep for Prove; Sample should owe, not check.** PF4322 did this for crossings, as in the pin, whose check asks no face pair.

- Why: this area costs the most rows per pin line (27 per 1k) and has the worst ratios (150-500x). But a code move would mean deleting the crossing test, not porting one.
- Lost by moving: detection of non-manifold vertices and self-crossing bodies (five docs/12 entries the pin's check passes) and the certified result contract.
- Suggestion: keep the cost out of SolidCraft's path by mode, which is already ruled.

**scx-tess grid and curved** (replace `mesher/mod.rs` and cdt; 6.3k pin lines replaced): **move pin logic for display and reference meshes, keep the certified mesher for export and mass.** The display and reference half is effectively done: PF4335, PF4407, Sample at 68% of the pin's cost.

- Why: SolidCraft reads mesh point placement (picks PF4710, naming, reference mesh), and parity is the requirement there.
- Lost by moving the Prove mesher too: the held chord and angle bounds (six docs/12 mesh entries).

**scx-hlr visibility** (replaces `blend/hcr.rs`, 1.5k lines; HLR is already 64% ported): **move.** Port the rest of the pin's visibility rules (cover, refine, per-kind grazing, omitted edges) as a unit rather than one row at a time.

- Why: 17 failing SolidCraft drawing tests, against only one docs/12 HLR entry. The rows so far are all pin rules, ported in about 1.1 h each.
- Lost by moving: the stated or certified coverage in place of the pin's 1e-4-of-scene constant. Keep that one difference, documented.

**Sketch projection** (pin projection 77% ported; scx-planar `sketch_projection.rs` 2.1k lines, plus the HLR silhouette turn): **move.** Port the pin's outline pieces and conic recognition (`conic_spans`, `Rev::silhouette`) wholesale.

- Why: SolidCraft expects the pin's curve kinds (19 failing tests). The open Q-row candidate in the area-sc911-sketch-3 hand-off is the sphere fit's control points, 712 against the pin's 144.
- Lost by moving: exact arcs where the pin fits a spline ([139]). That gain is small, and it is kept where it agrees with "correct over app".

**Overall (judgement).** For boolean, SSI and check, scx's design is the reason scx is more correct than the pin, and boolean is not slower on the corpus. Moving those modules would mainly lose correctness and buy back speed that Sample arms already buy. For HLR, sketch projection and display tessellation, the pin's choices are what SolidCraft tests assert, scx's own design gains little, and each fix so far has been a pin rule. A module-level code move there would likely be faster than row-by-row ports.

## Section D

## D. Throughput history and the whole-kernel ledger

Sources: `coord/state-1202.md` (coordinator log), `coord/swap-time-solidcraft.md`, `coord/notes/sc-failing-911-triage.md`, `drop/solidcraft/failing-911.tsv` and `failing-928.tsv`, scx `main` at 48d313e3e0 (12-16 05:53) with its git history, `docs/research/88-data/pin_fn_ledger.tsv` at that commit and at the last commit of each day since 12-02, and the scx-coord event log (`scx-coord/data/events.jsonl`). Gate dates come from the commit date of the SHA each gate pushed. State-file lines carry only a clock time, so I took dates from git, not from the log's position.

### D1. SolidCraft failing count, by gate

| date (scx commit) | gate / SHA | SolidCraft tests run | failing | timeouts | source |
|---|---|---|---|---|---|
| 12-09 | 699 (99b27f5f1), prototype branch | 31,914 | 208 | - | swap-time-solidcraft.md l.1055 (peer status) |
| 12-09 | 699, scx-on-main branch (untriaged) | 35,185 | 366 | - | same line |
| 12-09 | 698 (89adeb914) | 31,914 | 209 | 10 | state l.5359 ("no new failures vs 694") |
| 12-10 05:37 | dc995a33ac | ~35.2k | 309 | 6 | state l.6201 ("was ...") |
| 12-10 16:53 | 727 (2ae83d65d8) | 35,208 | 258 | 5 | state l.6201 (58 fixed, 6 new) |
| 12-13 06:37 | 784 (3442b61951), round 10 | - | 223 | 0 | state l.7919 (3 new kernel regressions vs 782) |
| 12-15 14:34 | 911 (1ff0fde00e), round 21 | - | 217 | - | failing-911.tsv (217 rows); state l.9426 |
| 12-15 21:03 | 928 (23018ce899), round 22 | - | 217 | - | failing-928.tsv (217 rows) |

Measured. On the full on-main suite the count went 366 → 309 → 258 (12-09 to 12-10: -108 in about a day), then 258 → 223 over 2.5 days, then 223 → 217 over 2.4 days. Between 911 and 928 the list is 213 tests the same, 4 gone and 4 new (my `comm` over test+crate: the gone ones are 3 chamfer/blend tests and 1 sampled-display test; the new ones are 2 ui-egui tests, 1 offset and 1 naming). In failing-911, 206 of 217 pass on the pin, 4 fail there too and 7 are n/a (the `pin` column). The `class` column in 928 reads 108 unknown, 62 kernel, 24 app and 23 topology.

Judgement: since 12-13 the count has been flat (223 → 217) while about 570 merges landed on main (D2). Most of the work in that window did not reach the failing SolidCraft tests. Staffing from the failing list only started at 12-15 21:40 (state l.9426), so 928 is the first gate after that switch and is too early to judge it.

### D2. Fix throughput, 12-09 to 12-16 05:53

**Merges per day** (first-parent `Merge` commits on main; each one adds a single row to docs/04):

| 12-09 | 12-10 | 12-11 | 12-12 | 12-13 | 12-14 | 12-15 | 12-16 (to 05:53) |
|---|---|---|---|---|---|---|---|
| 202 | 197 | 140 | 209 | 146 | 146 | 224 | 42 |

1,306 merges in total, or 1,264 over the 7 full days: about 180 a day.

**Rows closed per day** (scx-coord `close` events plus status→done; this includes rows closed as already built, duplicate or folded): 12-09 645, 12-10 383, 12-11 330, 12-12 477, 12-13 385, 12-14 384, 12-15 529. That is about 450 a day. Rows created over the same days: 485, 292, 223, 666, 321, 332, 385, about 390 a day. Net closure is about 60 rows a day.

**Builders running:** the roster counts in the state file between l.4597 and l.9102 run from 18 to 29, mostly 23 to 26 (`grep 'roster N'`).

**Time per merge:**
- From the first commit on a branch to its merge (author date of the earliest commit in `M^1..M^2`, against the merge's commit date; n=1,306): p25 27 min, median 49 min, p75 112 min, p90 209 min. This leaves out the reading and probing a builder does before its first commit, so it is a lower bound.
- Roster capacity: about 24 builders × 24 h × 7 days ≈ 4,000 builder-hours for 1,264 merges, about 3.2 builder-hours per merge. This is an upper bound: builders idle, and the 5-hour limit was hit on 12-13 (state l.7757).

Spawn and merge times sit on different lines of the log under different names, so I did not pair them line by line.

**Classification of merged fixes.** I hand-labelled a random sample of 40 docs/04 rows added since 12-09 (seed 7). The 95% intervals are Wilson intervals:

| class | sample | share (95% CI) | ≈ of 1,318 rows |
|---|---|---|---|
| pin rule put into scx's own ("replaced") code | 13 | 32% (20-48%) | ~430 |
| scx-only design work (own route, beyond-pin fixes, scx concepts) | 15 | 38% (24-53%) | ~490 |
| perf | 5 | 12% (5-26%) | ~165 |
| tests / tooling / docs only | 4 | 10% (4-23%) | ~130 |
| fresh port of not-ported pin code (e.g. PF4463/4493 coincidence Stage 0-2, BR11-1 pin convex N×N) | 3 | 8% (3-20%) | ~100 |

Five of the 13 "pin rule" rows also existed for perf: a Sample arm that copies the pin's cheaper reading (sag::refine, curve_points, find_boundary_start_points). A keyword classifier over all 1,318 rows (scratch `cls.py`) gives pin-rule 47%, perf 20%, scx-only 20%, tests 9% and fresh port 3%. It is cruder (any mention of "pin" counts as pin-rule), but it agrees on the order: putting pin rules into scx's own code is already the largest kind of work, and fresh ports are the smallest.

### D3. Ledger, by area (pin LOC, ledger at 48d313e3e0)

| area | total | replaced | ported | partial | not-ported | unmapped | not-needed | dup |
|---|---|---|---|---|---|---|---|---|
| surface | 208,091 | 63,334 | 96,018 | 17,763 | 425 | 13,511 | 13,999 | 2,849 |
| blend | 167,792 | 70,549 | 51,536 | 23,042 | 86 | 8,883 | 12,387 | 1,099 |
| brep | 90,892 | 56,605 | 13,082 | 5,539 | 85 | 8,939 | 5,893 | 699 |
| offset | 65,569 | 24,033 | 15,128 | 5,441 | 443 | 13,831 | 6,448 | 245 |
| bodyq | 64,974 | 39,969 | 15,094 | 682 | 0 | 5,506 | 3,370 | 353 |
| ops | 62,694 | 25,991 | 17,306 | 2,839 | 1,054 | 6,167 | 8,567 | 770 |
| curve | 52,818 | 39,165 | 10,269 | 1,264 | 0 | 712 | 953 | 455 |
| boolean | 45,384 | 25,882 | 9,025 | 3,524 | 0 | 3,695 | 2,718 | 540 |
| make | 40,573 | 12,321 | 18,630 | 3,866 | 415 | 1,750 | 3,330 | 261 |
| io | 33,687 | 10,593 | 15,299 | 2,347 | 0 | 777 | 3,705 | 966 |
| nurbs | 27,893 | 10,586 | 14,696 | 364 | 511 | 809 | 345 | 582 |
| ssi | 27,378 | 14,207 | 7,282 | 1,400 | 0 | 3,105 | 1,154 | 230 |
| core | 25,539 | 19,911 | 1,225 | 75 | 0 | 1,506 | 1,454 | 1,368 |
| num | 22,846 | 5,755 | 14,502 | 64 | 273 | 1,467 | 450 | 335 |
| ? (no area) | 16,262 | 1,092 | 1,940 | 0 | 0 | 13,144 | 86 | 0 |
| nurbs-surface | 16,109 | 1,749 | 12,896 | 513 | 0 | 327 | 505 | 119 |
| tess | 15,968 | 6,305 | 5,739 | 1,262 | 0 | 2,029 | 598 | 35 |
| planar | 14,996 | 6,502 | 7,722 | 0 | 0 | 74 | 698 | 0 |
| stitch | 12,409 | 4,341 | 3,183 | 1,818 | 0 | 808 | 2,172 | 87 |
| hlr | 11,372 | 3,596 | 7,263 | 0 | 0 | 49 | 438 | 26 |
| others (algo, sheetmetal, local, mass, check, teeth, mesh, repair, weld, record, taper, frames, sketch, query) | 74,799 | 25,500 | 35,972 | 4,302 | 0 | 5,005 | 3,437 | 583 |
| **all** | **1,098,045** | **467,986 (43%)** | **373,807 (34%)** | **76,105** | **3,292** | **92,094** | **72,707** | **11,602** |

How the ledger moved (daily snapshots, same awk). Ported LOC went from 244k (12-02) to 398k (12-07), 414k (12-09) and 418k (12-13). The 12-14 re-pin added 94k pin LOC to the total and dropped ported to 372k: changed bodies became partial or unmapped. From 12-09 to 12-13 the pin was the same and ported grew by only +3.2k LOC while about 900 merges landed. The ledger works at function level, so a pin rule added inside a function marked "replaced" does not move it. The ledger therefore does not see the dominant kind of work in D2.

**What a "replaced" function holds.** I drew 40 functions from the "replaced" set with probability proportional to LOC (seed 20261216), read each one's ledger rule and note, and checked the pin source where the note was unclear. With LOC-weighted draws, the share of draws in a class estimates that class's share of LOC.

| class | draws | LOC share (95% CI) | examples |
|---|---|---|---|
| geometric decision logic (what to build, how to classify, when to snap or merge, which arm) | 19 | 48% (33-63%) | do_extended_offset 683, make_faces_with_curves 595, mate_lamina_edge_to_surface 413, contacts_seen_through_tolerance 370, glue_edges_general_searching 350, find_interval_inner 270, collect_fillet_topology 227, classify_other_region_split 92 |
| architecture and plumbing (data model, errors, containers, topology linking, forwarders) | 11 | 28% (16-43%) | Error Display 331, FaceProps healer stages 342, insert_manifold_edge_end 83, box_faces 44, conic transform, object_of, SweepStore::mark |
| numeric method whose answer can be checked against truth (solvers, enclosures, evaluation) | 10 | 25% (14-40%) | SrfInVolume::evaluate 207, Collapser-style evaluators, bspline_evaluate 138, mass add_piece_curve 144, lst_sq_solve, n_w_direct |

Three borderline draws I counted as decision logic: an edge-use domain check (248), make_faces_with_curves (595) and the mesh Collapser (172). Moved to the other classes, they would bring decision logic down to about 40%.

Extrapolated over 468k replaced LOC: **decision logic ≈ 225k pin LOC (155k-295k)**, plumbing ≈ 130k, checkable numerics ≈ 115k. Judgement: plumbing is where keeping scx's own design is natural, because typed errors and a Draft with known topology are the point of scx. Numerics can stay scx's own as long as they are tested against closed forms. Decision logic is where pin behaviour shows up in SolidCraft tests.

### D4. Size of a decision-logic code move in the top failure areas (judgement)

The kernel-candidate tests in the 911 triage (181 tests in G1-G35; G35's 21 have no common cause), grouped by area:

| area | tests (groups) | replaced LOC | decision-logic estimate 48% (33-63%) | partial + not-ported + unmapped |
|---|---|---|---|---|
| blend | 40 (G1, G5, G8, G15, G20, G25, G34) | 70,549 | 34k (23k-44k) | 32,011 |
| drawing / projection (hlr; the projection parts of surface and curve) | 26 (G2, G4, G13) | 3,596 hlr (+ part of surface 63k / curve 39k) | 1.7k hlr + an unknown slice of 49k | 49 (hlr) |
| bodyq (edges, queries, fit checks) | 18 (G6, G10, G17) | 39,969 | 19k (13k-25k) | 6,188 |
| names / provenance | 15 (G3, G21, G32) | record 315 (scx record has its own design) | n/a: format and app contract, not pin logic | 1,415 |
| make (loft, patch, orientation) | 14 (G7, G19, G29) | 12,321 | 6k (4k-8k) | 6,031 |
| planar | 9 (G9, G26) | 6,502 | 3k (2k-4k) | 74 |
| boolean | 5 (G12) | 25,882 | 12k (9k-16k) | 7,219 |

For blend, bodyq, make, planar, boolean and hlr together (about 102 of the 181 tests), the decision logic is **about 76k pin LOC (52k-98k)**. A further about 52k of partial/not-ported/unmapped LOC in the same areas is owed under any approach.

Historical rate:
- The ledger's fastest stretch, 12-02 to 12-07, added 277k ported+replaced pin LOC in 5 days with roughly 18-24 builders. That is about 2.3-3k pin LOC per builder-day. It is inflated, because much of it was mapping scx code that already existed (895k Rust lines already in `crates/` at 12-02).
- In steady state, 12-09 to 12-13, ported LOC grew by 0.8k a day across the whole roster, because the builders were adding rules, not porting functions.

No clean rate exists. If a line-for-line logic port runs at 1-3k pin LOC per builder-day before verification, 76k is about 25-75 builder-days. Judgement: verification against the pin and the scx gates (review rounds, CI, pin-number checks; each merge now takes about 3 roster-hours) at least doubles that, to **about 50-150 builder-days**, or roughly 2-7 calendar days at 24 builders if the merge queue keeps up. Blend alone is about 23-60 builder-days. This estimate is the least certain number in the section: the error bar on the decision-logic share (±15pp) and the rate (×3) multiply.

### Facts vs judgement, summarised
- Measured: the failing counts and dates; merges per day; rows closed and created per day; roster size; branch age; ledger LOC by area and day; the two labelled samples (by-hand labels, so subjective per item but recorded in scratch `rules-sample.tsv` and `repl-sample.tsv`).
- Judgement: what the flat 223 → 217 means; plumbing versus decision logic as the place where keeping scx's design is natural; the builder-day estimate and the verification multiplier.


## Update 12-16: SolidCraft round 23 (gate 938)

Failing: 190 (187 failed, 3 timed out), down from 217 at gates 911/928. Pin column: 182 pass, 1 fail, 7 n/a. The class split above was taken at 911; the 938 list is coord-side (not re-classed here).

## Update 12-16: blend solvers re-scoped by measurement (PF4724)

The "median 2.1x" behind the blend solvers' move (Per-area calls, row 1) came from a survey that counted the harness's
Full check. Op only (perf-scan-2, 705 fillet groups, instructions:u), scx's Sample arm takes 0.78e12 and the pin
2.97e12 in all; scx's Prove arm 1.66e12. Only 3 blend-trace cases are over 2x the pin under Sample. The move is therefore
no wholesale port of the solvers. PF4724 keeps two kinds of work, each a port of the pin's route at the one site
concerned, never layered on scx's: (a) those 3 cases; (b) the cases the opt-in Sample census (PF4740, CI job
`sample-census`) finds refused or worse under Sample where the pin builds. The first such bucket found by a sweep, a
convex turn whose shallower round stands on a torus wall (PF4741), was a missing side-face kind in `turn::runs_on`:
the pin marches every side face, and scx now does too.
