// Written for solidcorex. Apache-2.0.
//! Both rims of a V-groove slit across a torus's tube chamfered (the rod's case below joins it
//! with row PF1992; rows
//! PF6268, PF6270, PF6109; the case lab's `groove_tip_in_sphere` with `host cylinder` and
//! `host torus`): the two walls' rims close in a tip at each end of the root, where the groove
//! is narrower than the chamfer. Option F (ruling D95): each wall's chamfer is its rim's whole
//! chamfer on the host cut by that wall alone, kept on its own side of the walls' bisector
//! (`groove_tip::host`). Below `s*` the two meet on the bisector; past it (1.5 here) each
//! runs on round the host and closes on itself.
//!
//! Truth: the D59 sections swept along each whole rim and trimmed on the mirror plane, by the
//! normal-plane sweep of the case lab's `tests/data/chamfer_wrap/wrap_truth.py` (t2 checked
//! it at 1024/24, 2048/48 and 4096/96; the torus's to 1e-5). The pin removes 0.15 more at
//! s 0.3 and about half F's cut at 1.2 (docs/12 `pin-groove-rim-chamfer-short-of-option-f`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{frame, mm, sound, vol, with_cx};

/// The rod (radius 10 along x, 80 long, its seam at +y) or the torus (tube 10 about z
/// through (0, -35, 0), so its tube runs along x at the origin like the rod), less the V-groove
/// whose root runs along y at height `z_a`, each wall leaning `half` degrees from vertical, cut
/// under `proofs`.
fn grooved(torus: bool, z_a: f64, half: f64, proofs: Proofs) -> Brep {
    let host = with_cx(|cx| {
        if torus {
            let f = frame([0.0, -35.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
            scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body
        } else {
            let f = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            scx_make::cylinder(&f, mm(10.0), mm(80.0), cx).unwrap().body
        }
    });
    let (sn, c) = fmath::sin_cos(half.to_radians());
    let wall = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        with_cx(|cx| {
            scx_make::block(&frame(o, z, x), [mm(40.0), mm(30.0), mm(40.0)], cx)
                .unwrap()
                .body
        })
    };
    let wa = wall(
        [-40.0 * c, -15.0, z_a + 40.0 * sn],
        [sn, 0.0, c],
        [c, 0.0, -sn],
    );
    let wb = wall([0.0, -15.0, z_a], [-sn, 0.0, c], [c, 0.0, sn]);
    let wedge = boolean_under(&wa, &wb, BooleanOp::Intersect, proofs);
    boolean_under(&host, &wedge, BooleanOp::Subtract, proofs)
}

/// `op` of `a` and `b` under `proofs`.
fn boolean_under(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The groove's rim edges: those between the host's face and a wall.
fn rims(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let kinds: Vec<bool> = e
                .fins()
                .map(|fi| matches!(body.face(fi.face).unwrap().surface(), Surface::Plane(_)))
                .collect();
            kinds.contains(&true) && kinds.contains(&false)
        })
        .filter(|e| {
            // not the rod's end discs (x = +-40)
            let b = e.bounding_box().unwrap();
            b.max_length() < 60.0
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The equal chamfer `s` of `edges` under `proofs`.
fn chamfer_under(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    blend(body, &[ask], &mut cx).map(|b| b.done.body)
}

/// Both rims of the torus slit chamfered at `s` under `proofs`: a sound body of option F's
/// volume `want`, the slit cut under either mode. (Cut under Prove and chamfered under Sample,
/// 1.2 and 1.5 were refused where the slit cut under Sample built: its rims end in a span of
/// 0.003 mm, and the chamfer's spine was bent within it, `blend::spine`'s `tangent_end`.)
fn torus_at_option_f(z_a: f64, half: f64, s: f64, proofs: Proofs, want: f64) {
    for cut in [Proofs::Prove, Proofs::Sample] {
        torus_cut_under(cut, (z_a, half), s, proofs, want);
    }
}

/// [`torus_at_option_f`] with the slit cut under `cut`.
fn torus_cut_under(cut: Proofs, (z_a, half): (f64, f64), s: f64, proofs: Proofs, want: f64) {
    let what = format!("torus zA {z_a} half {half} s {s} {proofs:?}, cut under {cut:?}");
    let body = grooved(true, z_a, half, cut);
    let rim = rims(&body);
    assert!(rim.len() >= 2, "{what}: rims {rim:?}");
    let out = chamfer_under(&body, &rim, s, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    sound(&what, &out);
    // each rail lies within the zone (1e-5) of its exact curve, which moves a section of
    // legs s by at most s * 1e-5 of area, along two rims each no longer than the host's
    // section, 2 pi R / cos(half); the torus's truth is good to 1e-5 besides
    let tol = 4.0 * PI * 10.0 * s * 1e-5 / fmath::cos(half.to_radians()) + 1e-5;
    let got = vol(&out);
    assert!(
        (got - want).abs() < tol,
        "{what}: {got}, option F {want} (within {tol})"
    );
}

/// At s 1.2 and 1.5 only Sample is asserted here: Prove refuses both (row `PF6332`,
/// [`a_slit_torus_is_chamfered_at_option_f_under_prove`]).
///
/// The rod's truths (25105.411001 at s 0.3, 25082.417393 at 1.2, 25055.554355 at 1.5) join
/// with row `PF1992`: its whole rim's chamfer keeps one offset until then, and the rod stays
/// the blend's.
#[test]
fn a_slit_torus_has_both_rims_chamfered_at_option_f() {
    torus_at_option_f(8.0, 45.0, 0.3, Proofs::Prove, 69059.89578);
    torus_at_option_f(6.15, 5.0, 1.2, Proofs::Sample, 69036.95441);
    torus_at_option_f(6.15, 5.0, 1.5, Proofs::Sample, 69010.15243);
}

/// Prove refuses a wall's whole-rim chamfer at s 1.2 (a rib ends at no rail's end) and at 1.5
/// (an edge ends off its vertex), where Sample builds option F.
#[test]
#[ignore = "owed: PF6332 (Prove refuses the torus slit's chamfers at s 1.2 and 1.5)"]
fn a_slit_torus_is_chamfered_at_option_f_under_prove() {
    torus_at_option_f(6.15, 5.0, 1.2, Proofs::Prove, 69036.95441);
    torus_at_option_f(6.15, 5.0, 1.5, Proofs::Prove, 69010.15243);
}
