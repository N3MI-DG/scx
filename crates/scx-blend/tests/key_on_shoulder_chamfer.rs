// Written for solidcorex. Apache-2.0.
//! Row `PF5564`, the case `20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2`: a
//! key joined on a shaft ends on the shaft's shoulder chamfer (a cone), and its two outer
//! upright edges are chamfered 1.2. The collar R20 (z -10..0) and shaft R10 (z 0..40) are
//! joined and the shoulder chamfered 2 (the cone `z = 12 - rho` over `10 <= rho <= 12`); the
//! key [-1.5, 1.5] x [9, 13] x [0, 30] is joined on, so its outer corners stand on the collar's
//! top (rho > 12) and its chamfers' inner rails reach over the cone.
//!
//! Under the owner's ruling d7, kept by D69 A (coordinator ruling 12-18 on review 1218zz35),
//! a chamfer is built as if the walls beside its edge went on below the face it ends on, here
//! the cone too: each chamfer takes its whole triangular prism, legs 1.2 along the key's 30,
//! `1.2^2 / 2 * 30` = 21.6, with the two tips of the prism that lie in the cone's ring near
//! z = 0 (about 0.000224 each). The case's own figure keeps those tips (its 25490.949376675
//! for both edges is 0.000447961 more); the pin refuses both calls (status 1001).
//!
//! Row PF5612 (Brett D69, t2's 1218zzAE (2)): that whole prism is the chamfer cut under the
//! walls' feet ([`scx_blend::WallFoot::CutUnder`]). By default (stop) the band is judged to
//! reach the foot on the cone by the geometry alone, and the round into the walls has no
//! construction on a cone's foot yet, so the judgement's refusal is the answer (t2's Stop
//! truths 25490.949376675 / 25512.549152695, keeping the tips, owed to that construction).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use crate::sc::{
    Where, block, chamfer, chamfer_cut_under, classify, cylinder, edge_at, refused, sound, union,
    vol,
};

#[test]
fn a_key_ending_on_a_shoulder_cone_takes_its_whole_chamfer_prism() {
    let z = [0.0, 0.0, 1.0];
    let shaft = union(
        &cylinder([0.0, 0.0, -10.0], z, 20.0, 10.0),
        &cylinder([0.0; 3], z, 10.0, 40.0),
    );
    let shoulder = edge_at(&shaft, [10.0, 0.0, 0.0]);
    let shaft = chamfer(&shaft, &[shoulder], 2.0).unwrap();
    let body = union(&shaft, &block([-1.5, 9.0, 0.0], [3.0, 4.0, 30.0]));
    let before = vol(&body);
    // in the key and in the right prism's tip (x + y >= 13.3), also under the cone (rho 11.924,
    // 12 - rho = 0.076): kept only by a chamfer trimmed on the cone
    let tip = [1.49, 11.83, 0.02];
    assert_eq!(classify(&body, tip), Where::Inside, "the tip is in the key");
    let right = edge_at(&body, [1.5, 13.0, 15.0]);
    let left = edge_at(&body, [-1.5, 13.0, 15.0]);
    for (edges, taken) in [(vec![right, left], 43.2), (vec![right], 21.6)] {
        let n = edges.len();
        let stop = refused(chamfer(&body, &edges, 1.2));
        assert!(
            matches!(stop, scx_blend::InsertError::IntoMaterial { .. }),
            "{n} edges stop: {stop:?}"
        );
        let got =
            chamfer_cut_under(&body, &edges, 1.2).unwrap_or_else(|e| panic!("{n} edges: {e:?}"));
        sound(&format!("{n} edges"), &got);
        let removed = before - vol(&got);
        assert!(
            (removed - taken).abs() < 1e-6,
            "{n} edges: took {removed}, the whole prisms {taken}"
        );
        assert_eq!(
            classify(&got, tip),
            Where::Outside,
            "{n} edges: the tip is kept"
        );
    }
}
