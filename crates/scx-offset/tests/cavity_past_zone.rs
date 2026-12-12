// Written for solidcorex. Apache-2.0.
//! Inward shells whose cavity is just past the resolution across (row PF3333): the built body
//! is Full clean, not left undecided by the check.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_offset::{Join, shell};

use crate::sc_b11::{block, cut, cylinder, face_at, mm, rel, union, vol, with_cx};

fn full_clean(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(r.is_clean(), "{case}: {r:?}");
}

/// A rod of radius 1 leaning on (0.6, 0, 0.8), its top cut slanted at z = 5, shelled with a
/// cavity of 1.05 and 1.5 zones, open at the top and closed: the cavity's rims lie wholly
/// within the allowance of its seam's ends.
#[test]
fn a_slanted_rod_s_cavity_just_past_the_resolution_builds_full_clean() {
    let rod = cut(
        &cylinder([0.0; 3], [0.6, 0.0, 0.8], 1.0, 10.0),
        &block([-50.0, -50.0, 5.0], [100.0, 100.0, 100.0]),
    );
    let zone = rod.resolution().zone().mm();
    let whole = vol(&rod);
    let top = face_at(&rod, [5.0 * 0.75, 0.1, 5.0]);
    for k in [1.05, 1.5] {
        let w = 1.0 - k * zone;
        let open = with_cx(|cx| shell(&rod, &[top], mm(-w), Join::Extend, cx)).unwrap();
        let c = k * zone;
        let want = whole - PI * c * c * (6.25 - w);
        assert!(rel(vol(&open.body), want) < 1e-12, "open k {k}");
        full_clean(&format!("open k {k}"), &open.body);
        let closed = with_cx(|cx| shell(&rod, &[], mm(-w), Join::Extend, cx)).unwrap();
        full_clean(&format!("closed k {k}"), &closed.body);
    }
}

/// A post of radius 1 on a plate, shelled open at its top with a cavity of 1.05 zones.
#[test]
fn a_post_s_cavity_just_past_the_resolution_builds_full_clean() {
    let post = union(
        &cylinder([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], 1.0, 10.0),
        &block([-5.0, -5.0, 0.0], [10.0, 10.0, 1.0]),
    );
    let zone = post.resolution().zone().mm();
    let top = face_at(&post, [0.1, 0.1, 11.0]);
    let d = with_cx(|cx| shell(&post, &[top], mm(-(1.0 - 1.05 * zone)), Join::Extend, cx)).unwrap();
    full_clean("post k 1.05", &d.body);
}
