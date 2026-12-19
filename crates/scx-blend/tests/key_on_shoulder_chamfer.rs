// Written for solidcorex. Apache-2.0.
//! Row `PF5564`, the case `20516-chamfer-key-top-edges-ending-on-a-shoulder-chamfer-d1-2`: a
//! key joined on a shaft ends on the shaft's shoulder chamfer (a cone), and its two outer
//! upright edges are chamfered 1.2. The collar R20 (z -10..0) and shaft R10 (z 0..40) are
//! joined and the shoulder chamfered 2 (the cone `z = 12 - rho` over `10 <= rho <= 12`); the
//! key [-1.5, 1.5] x [9, 13] x [0, 30] is joined on, so its outer corners stand on the collar's
//! top (rho > 12) and its chamfers' inner rails reach over the cone.
//!
//! Stopped at the wall's foot (the default, row PF5612, Brett D69; the coordinator's ruling of
//! 12-19: the cone carried on as its own solid within the band's box), each chamfer takes its
//! triangular prism, legs 1.2 along the key's 30 (`1.2^2 / 2 * 30` = 21.6), less its tip under
//! the cone `z = 12 - rho` near z = 0 (about 0.000224): t2's truths 25490.949376675 for both
//! edges and 25512.549152695 for one (1218zz91). Cut under (the owner's ruling d7), each takes
//! its whole prism, tip and all: 25490.948928714 / 25512.548928714. The pin refuses both calls
//! (status 1001).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use crate::sc::{
    Where, block, chamfer, chamfer_cut_under, classify, cut, cylinder, edge_at, sound, union, vol,
};

#[test]
fn a_key_ending_on_a_shoulder_cone_stops_its_chamfer_on_the_cone() {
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
    assert!((before - 25534.148928714).abs() < 1e-6, "before {before}");
    let mirror = [-tip[0], tip[1], tip[2]];
    for (edges, stopped, under) in [
        (vec![right, left], 25490.949376675, 25490.948928714),
        (vec![right], 25512.549152695, 25512.548928714),
    ] {
        let n = edges.len();
        let got = chamfer(&body, &edges, 1.2).unwrap_or_else(|e| panic!("{n} edges: {e:?}"));
        sound(&format!("{n} edges"), &got);
        let v = vol(&got);
        assert!(
            (v - stopped).abs() < 1e-8,
            "{n} edges: {v} against {stopped}"
        );
        assert_eq!(
            classify(&got, tip),
            Where::Inside,
            "{n} edges: the tip is kept"
        );
        assert_eq!(
            classify(&got, mirror),
            Where::Inside,
            "{n} edges: the left tip is kept"
        );
        let got = chamfer_cut_under(&body, &edges, 1.2)
            .unwrap_or_else(|e| panic!("{n} edges cut under: {e:?}"));
        sound(&format!("{n} edges cut under"), &got);
        let v = vol(&got);
        assert!(
            (v - under).abs() < 1e-8,
            "{n} edges cut under: {v} against {under}"
        );
        assert_eq!(
            classify(&got, tip),
            Where::Outside,
            "{n} edges cut under: the tip is taken"
        );
    }
}

/// t2's 1218zzCP: the same key turned by (x, y, z) -> (z, x, y), both cylinders along +x: the
/// column's frame then has its x along the cone's axis, which no frame across the axis can
/// take as its x (the cone's frame is built toward the column's x, else its y). Volumes as
/// above, the tip kept.
#[test]
fn the_key_turned_onto_the_x_axis_stops_its_chamfer_on_the_cone() {
    let x = [1.0, 0.0, 0.0];
    let shaft = union(
        &cylinder([-10.0, 0.0, 0.0], x, 20.0, 10.0),
        &cylinder([0.0; 3], x, 10.0, 40.0),
    );
    let shoulder = edge_at(&shaft, [0.0, 10.0, 0.0]);
    let shaft = chamfer(&shaft, &[shoulder], 2.0).unwrap();
    let body = union(&shaft, &block([0.0, -1.5, 9.0], [30.0, 3.0, 4.0]));
    let tip = [0.02, 1.49, 11.83];
    let right = edge_at(&body, [15.0, 1.5, 13.0]);
    let left = edge_at(&body, [15.0, -1.5, 13.0]);
    for (edges, stopped, under) in [
        (vec![right], 25512.549152694464, 25512.548928714),
        (vec![right, left], 25490.949376675, 25490.948928714),
    ] {
        let n = edges.len();
        let got = chamfer(&body, &edges, 1.2).unwrap_or_else(|e| panic!("{n} edges: {e:?}"));
        sound(&format!("{n} edges"), &got);
        let v = vol(&got);
        assert!(
            (v - stopped).abs() < 1e-8,
            "{n} edges: {v} against {stopped}"
        );
        assert_eq!(
            classify(&got, tip),
            Where::Inside,
            "{n} edges: the tip is kept"
        );
        let got = chamfer_cut_under(&body, &edges, 1.2)
            .unwrap_or_else(|e| panic!("{n} edges cut under: {e:?}"));
        sound(&format!("{n} edges cut under"), &got);
        let v = vol(&got);
        assert!(
            (v - under).abs() < 1e-8,
            "{n} edges cut under: {v} against {under}"
        );
    }
}

/// t2's 1218zzCP: the cone's material outside it. A cup (radius 20 over z = -10 ... 40, a
/// bore of radius 10 over 0 ... 42), the bore's bottom rim chamfered 2 (a cone from radius 8
/// at z = 0 to 10 at z = 2, the material outside), and a key [-1.5, 1.5] x [6.9, 11] x
/// [0, 30] joined in the bore; its upright edges at y = 6.9 chamfered 1.2 reach the cone at
/// the bore's floor. Stopped, each keeps `int max(rho - 8, 0)` over the triangle 0.3 <= x <=
/// 1.5, 6.9 <= y <= 6.6 + x under the cone, 0.001959382993: it removes 21.598040617013, two
/// 43.196081234018; cut under, the whole prisms, 21.6 and 43.2. (1.49, 8.05, 0.02) lies in
/// the kept part.
#[test]
fn a_key_in_a_blind_bore_stops_its_chamfer_on_the_floor_s_cone() {
    let z = [0.0, 0.0, 1.0];
    let cup = cut(
        &cylinder([0.0, 0.0, -10.0], z, 20.0, 50.0),
        &cylinder([0.0; 3], z, 10.0, 42.0),
    );
    let rim = edge_at(&cup, [10.0, 0.0, 0.0]);
    let cup = chamfer(&cup, &[rim], 2.0).unwrap();
    let body = union(&cup, &block([-1.5, 6.9, 0.0], [3.0, 4.1, 30.0]));
    let before = vol(&body);
    let kept = [1.49, 8.05, 0.02];
    let right = edge_at(&body, [1.5, 6.9, 15.0]);
    let left = edge_at(&body, [-1.5, 6.9, 15.0]);
    for (edges, stopped, under) in [
        (vec![right], 21.598040617013, 21.6),
        (vec![right, left], 43.196081234018, 43.2),
    ] {
        let n = edges.len();
        let got = chamfer(&body, &edges, 1.2).unwrap_or_else(|e| panic!("{n} edges: {e:?}"));
        sound(&format!("{n} edges"), &got);
        let v = before - vol(&got);
        assert!(
            (v - stopped).abs() < 1e-8,
            "{n} edges: removes {v} against {stopped}"
        );
        assert_eq!(classify(&got, kept), Where::Inside, "{n} edges: kept");
        let got = chamfer_cut_under(&body, &edges, 1.2)
            .unwrap_or_else(|e| panic!("{n} edges cut under: {e:?}"));
        sound(&format!("{n} edges cut under"), &got);
        let v = before - vol(&got);
        assert!(
            (v - under).abs() < 1e-8,
            "{n} edges cut under: removes {v} against {under}"
        );
        assert_eq!(
            classify(&got, kept),
            Where::Outside,
            "{n} edges cut under: taken"
        );
    }
}
