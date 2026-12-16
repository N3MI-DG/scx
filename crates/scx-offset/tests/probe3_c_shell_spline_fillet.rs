// Written for solidcorex. Apache-2.0.
//! Pin PR #29401 (solidcraft#29345), pin test `solidcore-ops/src/offset/tests.rs::
//! a_closed_shell_of_a_filleted_spline_extrusion_near_the_fillet_radius_builds`: a closed
//! fit-point cubic spline (about 2.4 m across, 25 control points, interior knots of
//! multiplicity 3 so eight Bezier spans) extruded 1000 mm, its top rim rounded 90 mm, shelled
//! closed 77 mm. The pin builds it, the check at its level All is valid and the volume is
//! 853398249.80 to a relative 1e-5. (On the pin's closed-form fillet net the plane row's first
//! and last control points differed by 2 ulps and left the offset seam unclosed.) The spline
//! is the eight Bezier spans of its knot vector, extruded as one joined curve.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_make::{Span, extrude_joined};
use scx_planar::{Region, Segment};

use crate::sc_b11::{at, fillet, mm, p2, rel, shelled, sound, vol, with_cx};

/// The pin's 25 control points (x, y), all weight 1.
const PTS: [[f64; 2]; 25] = [
    [1200.0, 0.0],
    [1227.015841517122, 213.884740219935],
    [1090.4900939101392, 475.21786197926656],
    [909.0, 606.0],
    [661.6703136081389, 784.2262848921146],
    [330.8351568040695, 720.0],
    [0.0, 720.0],
    [-330.83515680406947, 720.0],
    [-661.6703136081389, 784.2262848921146],
    [-909.0, 606.0],
    [-1090.4900939101392, 475.21786197926656],
    [-1227.0158415171222, 213.88474021993497],
    [-1200.0, 0.0],
    [-1173.1737301009755, -212.38389945344682],
    [-985.0929787619214, -377.982976762981],
    [-789.0, -526.0],
    [-534.9645129556301, -717.7538140645332],
    [-267.48225647781504, -880.0],
    [0.0, -880.0],
    [267.48225647781504, -880.0],
    [534.9645129556301, -717.7538140645332],
    [789.0, -526.0],
    [985.0929787619214, -377.982976762981],
    [1173.1737301009755, -212.3838994534468],
    [1200.0, 0.0],
];

/// Pin #29401: the extrusion, its rim at (0, -880, 1000) rounded r 90 and shelled closed 77 is
/// valid and 853398249.80 in volume, to 1e-5.
#[test]
fn probe3_closed_shell_of_a_filleted_spline_extrusion_near_the_fillet_radius_builds() {
    let spans: Vec<Segment> = (0..8)
        .map(|k| {
            let c: Vec<_> = (0..4)
                .map(|i| p2(PTS[3 * k + i][0], PTS[3 * k + i][1]))
                .collect();
            Segment::bezier(&c).unwrap()
        })
        .collect();
    let mut joins = vec![true; 8];
    joins[0] = false;
    let b = with_cx(|cx| {
        let region = Region::new(spans, Vec::new(), cx.doc.resolution()).unwrap();
        extrude_joined(
            &region,
            &[joins],
            &at([0.0; 3]),
            Span::new(mm(0.0), mm(1000.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let rounded = fillet(&b, &[[0.0, -880.0, 1000.0]], 90.0);
    let made = shelled(&rounded, &[], 77.0).unwrap_or_else(|e| panic!("radius 90, wall 77: {e:?}"));
    sound("radius 90, wall 77", &made);
    let got = vol(&made);
    let want = 853_398_249.80;
    assert!(
        rel(got, want) < 1e-5,
        "radius 90, wall 77: got {got}, want {want}"
    );
}
