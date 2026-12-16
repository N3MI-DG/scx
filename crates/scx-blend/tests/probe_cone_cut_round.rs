// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own cases of #29406 (solidcraft#28718), a
//! round where a cut runs all but parallel to a cone's side. The pin failed it with "Fillet
//! Surface Computation Failure" (status 1001) for the cut at e = 1e-10, +-1e-7, 1e-5 and 1e-4
//! off the generator and built it for e = 0 and the larger e: the offsets' section is an
//! ellipse or hyperbola whose centre runs off to thousands of times the spine's size there.
//!
//! Two cases: the solidcore case (a frustum cut by a plane 0.3 in from its side turned `e`
//! off the generator, the cut's edge rounded 0.5), whose removed volume is smooth in `e`, and
//! the app's case (a revolved collar whose outside steps out through a concave arc, a 30 degree
//! cone line and a convex arc, cut by a flat all but parallel to the cone line, the cut's
//! rim rounded 0.5 along its tangent chain).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::{Brep, Document};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_planar::Segment;

use crate::sc::{
    arc, chain, cut, edge_at, extrude_in, frame, line, mm, revolve_in, round, sound, vol, with_cx,
};

/// Pin `a_round_where_a_plane_all_but_parallel_to_a_cones_generator_cuts_it_builds` (#29406):
/// a frustum (radius 9.7 to 9.7 + 2 tan 30 degrees, 2 high) cut by a plane 0.3 in from its side
/// turned `e` off the generator, the cut's edge at height 1 rounded 0.5. Every `e` builds a
/// valid body (also after the record is written and read), and the volume the round removes is
/// within 2e-11 of the quadratic through what the pin's main built at e = -1e-3, 0 and 1e-3
/// (2.919221423e-4, 2.900958351e-4 and 2.882961231e-4).
#[test]
#[ignore = "PF4984: the round builds but its removed volume is not smooth in e (e = 1e-7: 2.90079e-4 against the pin's 2.90096e-4)"]
fn a_round_where_a_plane_all_but_parallel_to_a_cones_generator_cuts_it_builds() {
    let s30 = 0.5;
    let c30 = 3.0f64.sqrt() / 2.0;
    let t30 = s30 / c30;
    let a = 9.7;
    let p0x = a - 0.3 / c30;
    // what the pin's main removed at e = 0, its slope and curvature from e = +-1e-3
    let (r0, slope, curve) = (
        2.900_958_351_119_698e-4,
        -1.813_009_589_568_537e-3,
        1.329_760_834_778_426e-2,
    );
    let mut misses = Vec::new();
    for e in [
        0.0, 1e-10, 1e-7, -1e-7, 1e-5, 1e-4, -1e-4, 3e-4, 1e-3, -1e-3,
    ] {
        let cone = with_cx(|cx| {
            scx_make::cone(&Frame::WORLD, [mm(a), mm(a + 2.0 * t30)], mm(2.0), cx)
                .unwrap()
                .body
        });
        // the box [p0x, p0x + 30] x [-15, 15] x [-15, 15] turned about the y axis through
        // (p0x, 0, 0) by 30 degrees + e: its corner's image and its axes
        let phi = PI / 6.0 + e;
        let (sp, cp) = (fmath::sin(phi), fmath::cos(phi));
        let corner = [p0x - 15.0 * sp, -15.0, -15.0 * cp];
        let f = frame(corner, [sp, 0.0, cp], [cp, 0.0, -sp]);
        let cutter = with_cx(|cx| {
            scx_make::block(&f, [mm(30.0), mm(30.0), mm(30.0)], cx)
                .unwrap()
                .body
        });
        let body = cut(&cone, &cutter);
        // the cut's edge at height 1: x = p0x + z tan(phi), on the cone's radius a + z tan 30
        let (z, r) = (1.0, a + t30);
        let x = p0x + z * fmath::tan(phi);
        let edge = edge_at(&body, [x, ((r - x) * (r + x)).sqrt(), z]);
        let before = vol(&body);
        let rounded = match round(&body, &[edge], 0.5) {
            Ok(r) => r,
            Err(err) => {
                misses.push(format!("e {e:e}: refused {err:?}"));
                continue;
            }
        };
        sound(&format!("e {e:e}"), &rounded);
        let removed = before - vol(&rounded);
        let expected = r0 + slope * e + curve * e * e;
        if (removed - expected).abs() >= 2e-11 {
            misses.push(format!("e {e:e}: removed {removed:e} against {expected:e}"));
        }
        let doc = Document::default();
        let bytes = scx_record::encode(&rounded).unwrap();
        let read = scx_record::decode(&bytes, &doc, scx_record::Limits::default())
            .unwrap_or_else(|err| panic!("e {e:e}: {err:?}"));
        sound(&format!("e {e:e} read back"), &read);
    }
    assert!(misses.is_empty(), "{misses:#?}");
}

/// The revolved collar of the app's test: the profile `(r, z)` from `(7, 0)` out to 9.5, up to
/// 5, the concave arc (radius 1.5 about (11, 5)) to 30 degrees, the 30 degree cone line, the
/// convex arc (radius 1.5 about (9.5, 8.4019)) and up the outside r = 11 to 30, turned a whole
/// turn about z.
fn collar() -> Brep {
    let c30 = 3.0f64.sqrt() / 2.0;
    let p3 = [11.0 - 1.5 * c30, 5.75];
    let l = 6.0 * c30 - 3.0;
    let p4 = [p3[0] + 0.5 * l, p3[1] + c30 * l];
    let y2 = p4[1] + 0.75;
    let outer: Vec<Segment> = vec![
        line([7.0, 0.0], [9.5, 0.0]),
        line([9.5, 0.0], [9.5, 5.0]),
        arc([11.0, 5.0], 1.5, PI, -PI / 6.0),
        line(p3, p4),
        arc([9.5, y2], 1.5, -PI / 6.0, PI / 6.0),
        line([11.0, y2], [11.0, 30.0]),
        line([11.0, 30.0], [7.0, 30.0]),
        line([7.0, 30.0], [7.0, 0.0]),
    ];
    revolve_in(&frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), outer)
}

/// The flat cut on the side `s` (+1 or -1) of the axis: in the plane through the axis, `x`
/// from 9 to 11 and `z` from -1 up to a slanted side parallel to the collar's cone line (60
/// degrees from the x axis), its corner rounded by an arc of radius 2.5 about (11.5, 4.5);
/// extruded through all along y.
fn flat(s: f64) -> Brep {
    let c30 = 3.0f64.sqrt() / 2.0;
    let a = [11.5 - 2.5 * c30, 5.75];
    let ztop = 5.75 + (11.0 - a[0]) * 3.0f64.sqrt();
    let outer: Vec<Segment> = if s > 0.0 {
        vec![
            line([9.0, -1.0], [11.0, -1.0]),
            line([11.0, -1.0], [11.0, ztop]),
            line([11.0, ztop], a),
            arc([11.5, 4.5], 2.5, 5.0 * PI / 6.0, PI / 6.0),
            line([9.0, 4.5], [9.0, -1.0]),
        ]
    } else {
        vec![
            line([-9.0, -1.0], [-9.0, 4.5]),
            arc([-11.5, 4.5], 2.5, 0.0, PI / 6.0),
            line([-a[0], a[1]], [-11.0, ztop]),
            line([-11.0, ztop], [-11.0, -1.0]),
            line([-11.0, -1.0], [-9.0, -1.0]),
        ]
    };
    extrude_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        outer,
        vec![],
        -50.0,
        50.0,
    )
}

/// Pin `a_collar_cut_all_but_parallel_to_its_cone_step_is_rounded_along_the_tangent_chain`
/// (the app's test of #29406): the 0.5 round of the cut's rim, with the tangent chain on, runs
/// over all three faces of the collar's step; it takes off more than the picked edge alone, and
/// the same cut on the far side of the axis (the mirror image across x = 0, with no revolve
/// seam in it) takes off the same, within 1e-7.
#[test]
#[ignore = "PF4985: the 0.5 round of the cut's rim along the tangent chain is refused (Geom, chain 0, Empty edge); the pin builds it"]
fn a_collar_cut_all_but_parallel_to_its_cone_step_is_rounded_along_the_tangent_chain() {
    let y = (9.5f64 * 9.5 - 81.0).sqrt();
    let mut misses = Vec::new();
    let mut removed = |side: f64, tangent_chain: bool| -> Option<f64> {
        let b = cut(&collar(), &flat(side));
        sound(&format!("cut {side}"), &b);
        let before = vol(&b);
        let pick = edge_at(&b, [side * 9.0, y, 2.0]);
        let edges = if tangent_chain {
            chain(&b, &[pick])
        } else {
            vec![pick]
        };
        match round(&b, &edges, 0.5) {
            Ok(rounded) => {
                sound(&format!("round {side} {tangent_chain}"), &rounded);
                Some(before - vol(&rounded))
            }
            Err(e) => {
                misses.push(format!("side {side} chain {tangent_chain}: {e:?}"));
                None
            }
        }
    };
    let (chained, picked, mirror) = (removed(1.0, true), removed(1.0, false), removed(-1.0, true));
    if let (Some(c), Some(p)) = (chained, picked) {
        if !(p > 0.0 && c > p) {
            misses.push(format!("the chain took off {c}, the picked edge alone {p}"));
        }
    }
    if let (Some(c), Some(m)) = (chained, mirror) {
        if (c - m).abs() >= 1e-7 {
            misses.push(format!("{c} vs the mirror image's {m}"));
        }
    }
    assert!(misses.is_empty(), "{misses:#?}");
}
