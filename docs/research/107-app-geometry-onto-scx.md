# 107. App geometry onto scx maths: the plan (PF4995)

Status: plan, 12-16 (row `PF4995`, tier S). Pin: SolidCraft main 22d4cd3e4c (solidcore's
`cad-geom` at that commit). Builds on research 95 (the value-type map, `PF1590`) and its (b)
list (`PF1591`, built). Owner's direction (12-16, SolidCraft handover): "we should do that":
app geometry calls scx's maths, not copies, so that a fix lands once, in scx, and a repin needs
no hand porting in the SolidCraft port.

## 1. What there is

Three layers of app geometry, measured on 12-16.

1. **Main's `cad-geom`** (`solidcore/crates/cad-geom` at the pin): 57 modules, 23,553 lines
   with tests. It is SolidCraft's app maths moved into the solidcore tree (main's own
   `crates/math` is now only re-exports of it), plus a few pieces moved out of solidcore
   (`mass`, `ray_frame`, `cage_symmetry`, `eigen`, `forms`). It depends on `cad-values`,
   `cad-mesh`, `solidcore-numerics` (its one `next_up`/`next_down`) and `libm`.
2. **The port's copies.** The SolidCraft port dropped `cad-geom` and carries copies:
   - `crates/math` on fork branch `r988-integ` (e6887c4929): `aabb2`, `chain`, `det`,
     `interval`, `planar`, `plane`, `profile`, `rigid`, `sketch`, `tangent_chain`,
     `unit_vec3`, `vec`, `vector`;
   - the catch-up merge of main 22d4cd3e4c (local to the build machine, not pushed) adds 18
     more to `crates/math`: `affine`, `ellipse_distance`, `path`, `view_orientation`,
     `annotation`, `chord_step`, `circle_points`, `cylinder`, `dimension`, `exact`,
     `loop_corner`, `loop_flatten`, `mass`, `placed_copy`, `placement3`, `plane_geom`,
     `plate_samples`, `torus_view`, and extends `vec`, `vector`, `sketch`, `interval`;
   - private copies in feature crates: `feature-cam/src/rolling_circle.rs`,
     `feature-drawing` (`radial_through`, the sight maths of `view_orientation`),
     `feature-route/src/lean_wall.rs`, `feature-frames/src/plate_layout.rs` (882 lines),
     `feature-forms/src/{mirror_plane,cage_symmetry}.rs`, `feature-weld` run maths
     (`chain::gap_probe`, `chain::stretches`), `feature-plastic/src/emboss.rs` (`cylinder::
     {region_half_width, ring_pad, hull_round_axis}`), `crates/sketch/src/wire_dual.rs`
     (`constraint`'s 3D residuals), `crates/kernel/src/route/affine.rs` (`eased_pose`,
     `turn_between`);
   - `crates/geom/src/simplify.rs` is already scx's: a 32-line wrapper over
     `solidcraft_kernel_services::mesh_levels`, which calls `scx_mesh::levels`.

   The handover's table (`cad-geom-vs-port-copies.txt`) gives the size of each copy's
   difference from main: 29 modules copied, 35 not. The differences are almost all main's
   changes since the port's base (c596e69212, 12-10), which the catch-up hand-ports.
3. **The app-geometry ledger** (`xtask/app-geometry.txt`, SolidCraft's gate on maths in app
   crates): 2,786 sites on the port against 2,686 on main; 420 function keys are the port's own,
   261 of them in `crates/kernel` (the scx adapter), 44 in `crates/math`, 37 in `crates/doc`,
   18 in `crates/geom`, 16 in `crates/engine`. Port decision 61 freezes the count: a round may
   not add a site.

**What the move removes.** Every repin of SolidCraft main that touches `cad-geom` today costs
the port a hand port into its copies (the catch-up of 22d4cd3e4c hand-ported 25 `cad-geom`
fixes). Once a module's maths is scx's, the repin goes through scx's normal repin cycle (the
pin's change is ported into its scx home under the row the repin files), and the port only
bumps scx.

## 2. Rules every slice keeps

1. **scx types, scx idiom.** The homes take scx's value types (research 95 §2): `Point2`/`Vec2`,
   `Point3`/`Vec3` (points and vectors apart), `UnitVec3`, `Frame`, `Extent2d`/`Hull2d` (an
   empty box is `None`, not an inverted box), loose `scx_profile::{Seg2, Loop2, Region2,
   SketchPlane}` for data and checked `scx_planar::{Segment, Loop, Region}` for measures.
   Typed errors per crate in place of `cad_geom::Refused`, NaN results and failing defaults;
   no setters or out-params; no serde and no `Display` on value types (07 §11).
2. **`det` is `scx_num::fmath`** (port decision 19; open decision D42, going ahead with (a)).
   One maths library for the kernel and the app. Last-bit differences from the pin are
   accepted; a SolidCraft test that fails only on them is an exact-value test (decision
   "tests prove geometry", 12-16), unless pinned on purpose.
3. **No solidcore dependencies.** `solidcore-numerics` (`next_up`/`next_down`) is
   `scx_num::interval`'s own; `cad-mesh` is `scx_mesh` / `scx_tess_model`; `cad-values` is
   `scx_num` / `scx_profile`; `libm` is `fmath`. No scx crate gains a dependency outside the
   workspace (`layers.txt` `[external]` stays empty for libraries).
4. **No new crate** (§5 decision 1). Every module has a home in an existing crate:
   - generic maths in a base or low-layer crate, so a non-scx backend can link it (research 95,
     requirement 3);
   - feature maths in its family crate (07 §10 rule 5: "plain-value maths the family owns is
     allowed in its crate").
5. **Parity: the pin's behaviour at 22d4cd3e4c**, with scx's existing route where one is
   already built. research 95 / `PF1591` built exact or enclosed forms of several pin measures
   that the pin samples (B15 bounds, B18 closest point, B19 chord counts, B22 lengths); those
   stay scx's route (more correct first, route-choice rule 12-16). Where the pin samples and
   scx has nothing, the pin's method ports as the Sample arm of a named site with an `Owed`
   tag. The pin's own constants (`CONTAINS_TOL = 1e-3`, `MIN_SPLIT = 1e-9`, `APART_BUDGET`)
   port with a comment naming them.
6. **Ledger.** The `cad_geom::*` keys in `pin_fn_ledger.tsv` were marked `not-needed` ("APP:
   SolidCraft app maths moved into the pin; no solidcore crate imports this module",
   ledger-recent-1, 12-16). `PF4995` reverses that: each slice sets its module's keys to
   `ported`/`replaced` with the scx home as target, so a repin's ledger audit shows a changed
   key as work. Keys not yet sliced stay as they are until their slice.
7. **The SolidCraft side is the SolidCraft session's.** scx builds the home and ports main's
   tests. The port's `crates/math` then becomes what main's `crates/math` already is: a thin
   layer naming another crate's items (§4). Each slice lists its call sites for the session
   (§6, and `107-data/call-sites-main-22d4cd3e4c.tsv`).

## 3. The modules and their homes

Churn is the number of main commits touching the module between the port's base (c596e69212,
12-10) and the pin (22d4cd3e4c, 12-16), and the lines changed. "Sites" is the number of
SolidCraft files on main naming the module (or its re-exported items), from the data file. "95"
marks a module research 95 already mapped item by item, with the `PF1591` items built.

| module | lines | churn | sites | port copy | scx home | today |
|---|---:|---|---:|---|---|---|
| `plane_geom` | 887 | 28 / 792 | 37 | math/plane.rs (r988), plane_geom.rs (catch-up) | `scx_profile::SketchPlane` (data) + `scx_num::frame::Frame` (maps, B9) | 95: `PlaneGeom` mapped; catch-up's new fns (`matches_oriented_face`, `turned`, 12-10..16 sketch-plane work) not |
| `sketch` | 1436 | 16 / 666 | 13 | math/sketch.rs | segment ends/points/tangents/reversal/polyline/hull: `scx_profile`/`scx_planar` (as `profile`); plane maps: `Frame`; line, circle and gap maths (`line_meets_circle`, `loop_ends_onto_line`, `circle_edge_gap*`, `far_edge_from_point`, `closed_arc_circle`...): new `scx_planar::sketch_geom` | not ported (ledger: APP) |
| `affine` | 728 | 10 / 340 | 4 | math/affine.rs | `scx_num::math::Affine`, `transform::Transform`, `frame` | ledger: 10 ported, 16 replaced |
| `loop_corner` | 502 | 8 / 502 | 1 | math/loop_corner.rs | `scx_planar::loop_offset` (moved carriers' corner) | new at pin (#32786) |
| `profile` | 2373 | 8 / 252 | 49 | math/profile.rs | data ops on loose `scx_profile::Seg2`; measures on checked `scx_planar::Segment/Loop/Region`; `Similarity2`/`ArcMap` in `scx_num::motion2` | 95 + B12-B22 built; left: `inradius`, `regions_apart`, `triangulate`, `PreparedRegion2`, `cubic_cleanup_chord`, `boundary_area_and_probes`, `coordinates`/`bezier` checks, far-from-origin areas (#29898) |
| `cylinder` | 241 | 8 / 156 | 3 | math/cylinder.rs; emboss.rs privates | points on a wall: `scx_surface::cylinder`; `region_half_width`, `ring_pad`, `hull_round_axis`: `scx_plastic::emboss` | not ported |
| `drawing_break` | 683+331 | 7 / 449 | 1 | (none: app's crates/geom/drawing_break) | `scx_drawing` (paper breaks, beside `paper_gaps`) | ledger: APP |
| `vec_geom` | 611 | 6 / 208 | 101 | math/vec.rs | `scx_num::vector2d`/`vector3d` methods; `polyline_outside_rect`, `reading_way`, `end_directions`, `off_unrolled_chord`: `scx_num::polygon` / `scx_algo::geom::polyline` | 95: mapped, B1-B6 built; catch-up's four new fns not |
| `det` (+`det/atan2`) | 724 | 6 / 235 | 774 | math/det.rs (fmath) | `scx_num::fmath`; add `asinh`, `acosh`, `atanh`, `exp_m1`, `ln_1p`, `log(x, base)` | ledger: 22 replaced, 63 APP; the six functions missing |
| `constraint` | 1048 | 5 / 561 | 4 | sketch/wire_dual.rs | `scx_sketch::{residual, grad, operand}` | row `PF4954` (open) |
| `placement3` | 382 | 4 / 382 | 1 | math/placement3.rs | `scx_dxf::place` (OCS, units, wireframe placement) | ledger: APP |
| `path` | 804 | 4 / 163 | 5 | math/path.rs | `scx_paths::space_path::PathSeg` (the pin's `PathSpan`); `DashPhase`: `scx_drawing::line_family` | `SpaceBezier`/`PathSeg` exist; `PathSpan` sketch-curve span, `carried`, `DashPhase` not |
| `lean_geom` | 150 | 4 / 150 | 1 | feature-route/lean_wall.rs | `scx_paths` (a cable path leaning on walls) | ledger: APP |
| `chain` (+`tangent_chain`) | 257 | 3 / 92 | 3 | math/chain.rs, tangent_chain.rs; weld run maths | `scx_algo::geom::chain` (tangent runs from ends, `stretches`, `gap_probe`) | ledger: 3 ported to `scx_weld::joints` (a family crate: move down) |
| `chord_step` | 343 | 3 / 343 | 1 | math/chord_step.rs | `scx_paths` (copies along a path by a chord) | ledger: APP |
| `loop_flatten` | 294 | 3 / 294 | 1 | math/loop_flatten.rs | `scx_algo::geom::fit` (plane fit) + new `scx_algo::geom::loop_flatten` | ledger: APP |
| `rolling_circle` | 292 | 3 / 292 | 1 | feature-cam/rolling_circle.rs | `scx_planar::offset` (a closed path's offset and where it crosses itself) | ledger: APP |
| `vector` | 589 | 3 / 288 | 9 | math/vector.rs | `scx_num::vector3d`; `Reach`, `reach_along`, `arc_reach_along`, `box_far_distance`: `scx_num::extent3d` | 95: mapped; catch-up's new fns not |
| `plate_samples` | 208 | 3 / 208 | 1 | math/plate_samples.rs | `scx_frames` (end plate wall scan, with `PF4941`) | ledger: 1 not-ported |
| `emboss_patch` | 175 | 3 / 175 | 0 | (pin kernel only) | `scx_plastic::emboss` | row `PF4953` (open) |
| `ellipse_distance` | 1003 | 3 / 1003 | 2 | math/ellipse_distance.rs | `scx_curve::invert::Ellipse` | row `PF4952` (open) |
| `interval` (+`rounded`, `box3`) | 304+1112+64 | 3 / 354 | 8 | math/interval.rs | `scx_num::interval::Ivl`; ray `Interval`/`ray_bounds`: `scx_num::extent3d::{meets_ray, ray_entry}` | ledger: 43 replaced, 21 ported; main's 183babe244e (rounding near zero) to check |
| `annotation` | 522 | 2 / 522 | 1 | math/annotation.rs | `scx_drawing` (text box and table lines on a paper frame) | ledger: APP |
| `forms` | 1032 | 2 / 272 | 3 | (kernel-services) | `scx_curve::nurbs_form`, `scx_surface` | ledger: 33 replaced |
| `circle_points` | 217 | 2 / 217 | 3 | math/circle_points.rs; feature-drawing private | circle through three points: `scx_curve` (`Circle2`); radial lines and pitch circle: `scx_drawing` | ledger: APP |
| `placed_copy` | 211 | 2 / 211 | 2 | math/placed_copy.rs | `scx_mesh` (one mesh as another moved) | ledger: APP |
| `simplify` (+`nearest`) | 1041+233 | 2 / 248 | 1 | geom/simplify.rs = scx already | `scx_mesh::levels` | built; main's two fixes since 12-10 to check (S2) |
| `view_orientation` | 160 | 2 / 160 | 2 | math/view_orientation.rs; feature-drawing private | `scx_drawing` (a view's sight and paper turn) | ledger: APP |
| `symmetry`, `cage_symmetry` (+`pairing`, `settling`) | 125+176+571+127 | 2 / 125, 1 / 571 | 3+2 | feature-forms private | `scx_forms_model` (the cage is its data) | row `PF4951` (open) |
| `dimension` | 105 | 2 / 105 | 1 | math/dimension.rs | `scx_drawing` | ledger: APP |
| `plate_layout` (+tests) | 882+491 | 1 / 882 | 1 | feature-frames/plate_layout.rs | `scx_frames::gusset` | ledger: APP |
| `numbered` | 450 | 1 / 4 | 6 | (kernel's own) | `scx_make::loft::section` | ledger: 2 ported |
| `mass` | 208 | 1 / 67 | 1 | math/mass.rs | `scx_mesh` (closed triangle mesh volume, centre, inertia) | ledger: replaced (`scx_interchange::mesh`, `scx_mass` via a faceted body): give the mesh form one home |
| `polyline` | 91 | 1 / 91 | 0 | (none) | `scx_algo::geom::polyline` | ledger: APP |
| `torus_view` | 124 | 1 / 124 | 2 | math/torus_view.rs | `scx_drawing` | ledger: APP |
| `extrude`, `frame`, `eigen`, `hash`, `exact`, `endpoint_incidence`, `ray_frame`, `values`, `box2`, `aabb2`, `rigid`, `planar`, `ring`, `bezier` | small | 0-5 | | math/* | scx-num, scx-algo, scx-forms, scx-paths, scx-nurbs | ledger and 95: replaced or ported; check only |
| `blend_groups` | 188 | 1 | 1 (pin kernel) | (none) | `scx_blend` (groups apart, from face boxes) | ledger: replaced/APP |
| `surf` | 366 | 0 | 4 | (kernel-services) | `scx_surface` (a face's surface with its outward side) | ledger: APP |
| `run` | 295 | 0 | 1 | feature-weld | `scx_weld::run` | ledger: APP |
| `arc_fit` | 222 | 0 | 2 | (none) | `scx_paths` (tangent arcs and biarcs as path spans) | ledger: APP |
| `mesh_qualification`, `retained_triangle` | 437+176 | 0 | 3+4 | (gpu crate) | `scx_mesh` | render-pipeline maths (`crates/gpu`); last (S13) |

## 4. How the switch works on the SolidCraft side

- Main's `crates/math` is a list of re-exports of `cad-geom`. The port's `crates/math` becomes
  the same over scx: once a module's home exists, its copy is replaced by re-exports or thin
  forwarders, and the copy's maths is deleted.
- While `solidcraft-values` is still `cad_values` (DC-1), a forwarder converts at its boundary,
  as `crates/geom/src/scx_values.rs` already does: one conversion module, no maths. Once
  `solidcraft-values` takes scx's types (research 95, swap-time work), the forwarders become
  re-exports.
- An extension trait on a `cad_values` type (`Seg2Geom`, `Loop2Geom`, `PlaneGeom`,
  `Vec3Geom`) can't be implemented in scx. Until the value switch it stays a trait in the port,
  each method a forwarder to the scx function.
- The app-geometry gate counts fewer sites as forwarders replace maths. The 261 adapter sites
  in `crates/kernel` are a separate phase (§6, P2).

## 5. Decisions

1. **No new crate.** Options: (a) existing crates, generic maths low and feature maths in its
   family; (b) one new generic crate holding all app maths, as `cad-geom` does.
   - For (b): one crate mirrors one pin crate, so a repin's `cad-geom` diff maps to one place.
   - Against (b): it is a second maths library beside scx-num/scx-planar/scx-algo, the very
     duplication the move removes. Its pieces repeat what those crates do (`Aabb2` vs
     `Extent2d`, `Ivl` twice, `Rigid2` twice), and 07 §10 rule 6 forbids generic crate names.
   - For (a): one implementation per job; the ledger carries the pin-key-to-home map, so a
     repin diff still finds its home.
   - Against (a): about 15 crates take app maths, and a reader has to look the home up.
   - (a) survives. The ledger and §3 give the lookup.
2. **Loose data, checked measures** (research 95's split, kept). Options: (a) data operations on
   loose `scx_profile` types, measures on checked `scx_planar` types after one loose-to-checked
   call; (b) the pin's infallible traits copied onto the loose types.
   - Against (a): an app call that measured bad data and got a number now gets a typed refusal.
   - Against (b): it measures what scx refuses to build, and it gives two measures of one
     segment (loose and checked).
   - (a) survives: 07 §11 rule 2, and it is already built (`PF1591`).
3. **Order by measured churn, not by the row's list.** The row names profile, simplify, sketch,
   path, interval, chain first. Measured since the port's base: `plane_geom` 28 commits,
   `sketch` 16, `affine` 10, `profile` 8, `loop_corner` 8. `simplify` is already scx's (2
   commits to check). So `plane_geom` joins `sketch` in S3; `profile` stays first, because
   `sketch` and `plane_geom` call it.

## 6. Slices

Each slice: port main's maths at 22d4cd3e4c into the home in scx idiom, with main's unit tests;
set the module's ledger keys; list the call sites for the SolidCraft session. Sizes are pin
lines to read. They are judgement, not measurement.

| # | slice | homes | pin lines | SolidCraft sites (files, main) |
|---|---|---|---:|---|
| S1 | `profile` leftovers (§3 row) | `scx_planar` (`Loop`/`Region`: `inradius`, `regions_apart`, `triangulate` via `scx_algo::cdt`, prepared containment, `boundary_area_and_probes`); `scx_profile` (`coordinates`/`bezier` checks, `cubic_cleanup_chord`) | ~900 | 49: engine 13, geom 7, doc 6, ui-egui 5, sketch 4, kernel 4, feature-contact 3, feature-plastic 2, feature-drawing 2, other 3 |
| S2 | `simplify`: main's 9b76fbdac93 (a triangle that went nowhere never overflows the fan lookup) and ee69ef8a306 (a level that leaves out part of a mesh reports how far) against `scx_mesh::levels`; port what applies | `scx_mesh::levels` | ~250 | 1: ui-egui `mesh_lod.rs` |
| S3 | `sketch` + `plane_geom` | `scx_profile` / `scx_planar` / `Frame`, new `scx_planar::sketch_geom` | ~2,300 | 13 + 37: sketch 6, engine, io `svg.rs`, ui-egui drawing and sketch tools |
| S4 | `path` + `arc_fit` + `chord_step` + `lean_geom` | `scx_paths::space_path`, `DashPhase` in `scx_drawing` | ~1,500 | 5 + 2 + 1 + 1: engine `drawing_view_lines.rs`, feature-route, kernel-api `sweep.rs` |
| S5 | `interval` (+`rounded`, `box3`): check main's 183babe244e (rounding near zero) against `scx_num::interval`; ray bounds onto `Extent3d` | `scx_num` | ~500 | 8: feature-shaft-spline 7, geom `mesh.rs` |
| S6 | `chain` + `tangent_chain` + weld `run` maths | `scx_algo::geom::chain`, `scx_weld::run` | ~550 | 3 + 1: doc `construct.rs`, feature-weld |
| S7 | the vocabulary: `affine`, `vec_geom`, `vector`, `rigid`, `planar`, `aabb2`/`box2`, `values`, `det` (six functions into fmath) | `scx_num` | ~1,200 | det 774, values 222, aabb2 104, vec_geom 101, rigid 23, box2 19, vector 9, affine 4 |
| S8 | `loop_corner`, `loop_flatten`, `rolling_circle`, `cylinder`, `circle_points` (three points) | `scx_planar`, `scx_algo::geom`, `scx_surface`, `scx_curve` | ~1,300 | 1 + 1 + 1 + 3 + 3 |
| S9 | drawing: `drawing_break`, `annotation`, `dimension`, `view_orientation`, `torus_view`, `circle_points` (radial) | `scx_drawing` | ~2,000 | 1-2 each: doc drawing, feature-drawing, engine |
| S10 | frames: `plate_layout`, `plate_samples` | `scx_frames` | ~1,600 | 1 + 1: feature-frames |
| S11 | `placement3` | `scx_dxf::place` | ~380 | 1: io `dxf3d.rs` |
| S12 | mesh: `mass`, `placed_copy`, `polyline` | `scx_mesh`, `scx_algo::geom::polyline` | ~500 | 1 + 2: geom `mesh.rs`, engine `file.rs`, io `design.rs` |
| S13 | render: `mesh_qualification`, `retained_triangle` | `scx_mesh` | ~600 | 3 + 4: gpu wavefront |
| rows | `constraint` (`PF4954`), `ellipse_distance` (`PF4952`), `emboss_patch` + emboss `cylinder` fns (`PF4953`), `symmetry`/`cage_symmetry` (`PF4951`), `numbered`, `blend_groups`, `surf`, `forms` | as §3 | | already rows or replaced: check, then list sites |
| P2 | the port's own app-geometry sites: 420 keys not on main (adapter `crates/kernel` 261) | scx helpers, grouped by adapter file (`build.rs` 24, `body.rs` 14, `surface_kind.rs` 11, `meshbody.rs` 11, `sew.rs` 10...) | | inventory first, as its own row |

Each slice is about one to three builder sessions; S1, S3 and S7 are the largest. S2, S5 and S11
are check-and-port slices.

## 7. Repins after the move

- A repin's `cad-geom` diff is read through the ledger: each changed `cad_geom::module::fn` key
  names its scx home. The repin's PM builder files the port row as for any pin change.
- The port then needs only an scx bump. A module still unsliced is hand-ported as today, until
  its slice lands.
- `xtask/app-geometry.txt` on the port loses each forwarded site as it goes. Decision 61's
  baseline is lowered by the session per round.
