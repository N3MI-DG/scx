// Written for solidcorex. Apache-2.0.
//! Midsurface joints (#24556) and the steps that stay inside a round wall (#21904): the joint
//! lines a set of flat sheets make (T, X and L), the angle between two planes, and
//! [`wall_steps`]. The pin's tests, carried over with their closed-form answers. Where a pin
//! test turned on the kernel's half degree, it reads with [`half_degree`]: the document's
//! coincidence held over the reach whose angle (coincidence over reach) is that half degree's
//! sine, so the same case lands on the same side; the case at a body's own reach is read too.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use crate::along_common::doc;
use scx_bodyq::{
    BodyqError, BodyqRefusal, JointLine, Line3, Meeting, Near, OutwardPlane, SheetOnPlane,
    SheetsMeeting, WallsMeet, joint_lines, planes_angle, planes_meeting, wall_steps,
};
use scx_num::budget::Stop;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn plane(point: Point3, outward: Vec3) -> OutwardPlane {
    OutwardPlane { point, outward }
}

/// The document's coincidence (its resolution: no entity is less accurate).
fn coincidence() -> f64 {
    Near::of(doc().resolution(), Accuracy::ZERO, Accuracy::ZERO, mm(1.0))
        .unwrap()
        .coincidence()
        .mm()
}

/// The document's coincidence held over `reach`.
fn near(reach: f64) -> Near {
    Near::new(mm(coincidence()), mm(reach)).unwrap()
}

/// sin 0.5 degrees: the pin's angular tolerance.
const SIN_HALF_DEGREE: f64 = 0.008_726_535_498_373_935;

/// The document's coincidence over the reach that makes its angle the pin's half degree.
fn half_degree() -> Near {
    near(coincidence() / SIN_HALF_DEGREE)
}

/// A rectangle's four corners in order.
fn quad(a: Point3, b: Point3, c: Point3, d: Point3) -> Vec<Point3> {
    vec![a, b, c, d]
}

type Sheet = (Vec<Point3>, OutwardPlane);

fn on(sheets: &[Sheet]) -> Vec<SheetOnPlane<'_>> {
    sheets
        .iter()
        .map(|(c, pl)| SheetOnPlane {
            corners: c,
            plane: *pl,
        })
        .collect()
}

/// `sheets` read with `meetings`, each a line and the sheets on it.
fn read_with(
    sheets: &[Sheet],
    meetings: &[(Line3, Vec<usize>)],
    n: &Near,
) -> Result<Vec<JointLine>, BodyqError> {
    let m: Vec<SheetsMeeting> = meetings
        .iter()
        .map(|(line, s)| SheetsMeeting {
            line: *line,
            sheets: s.clone(),
        })
        .collect();
    joint_lines(&on(sheets), &m, n, &Stop::new())
}

/// The line two sheets' planes meet in.
fn meeting_line(a: &OutwardPlane, b: &OutwardPlane, n: &Near) -> Line3 {
    match planes_meeting(a, b, n).unwrap() {
        Meeting::Line(l) => l,
        other => panic!("{other:?}"),
    }
}

/// The joint lines of `sheets` where each of `meetings` (two sheet indices each) meets, the
/// line from the two sheets' planes.
fn lines_of_near(sheets: &[Sheet], meetings: &[[usize; 2]], n: &Near) -> Vec<JointLine> {
    let m: Vec<(Line3, Vec<usize>)> = meetings
        .iter()
        .map(|[a, b]| (meeting_line(&sheets[*a].1, &sheets[*b].1, n), vec![*a, *b]))
        .collect();
    read_with(sheets, &m, n).unwrap()
}

/// As [`lines_of_near`], at a reach of 100 (these sheets' size).
fn lines_of(sheets: &[Sheet], meetings: &[[usize; 2]]) -> Vec<JointLine> {
    lines_of_near(sheets, meetings, &near(100.0))
}

/// Whether the line's ends are `a` and `b`, either way round.
fn ends_are(j: &JointLine, a: Point3, b: Point3) -> bool {
    let [x, y] = j.ends;
    let at = |s: Point3, t: Point3| s.distance(t) < 1e-9;
    (at(x, a) && at(y, b)) || (at(x, b) && at(y, a))
}

/// The meet and sheets of the line from `a` to `b` among `got`.
fn find(got: &[JointLine], a: Point3, b: Point3) -> (WallsMeet, Vec<usize>) {
    got.iter()
        .find(|j| ends_are(j, a, b))
        .map_or_else(|| panic!("{got:?}"), |j| (j.meet, j.sheets.clone()))
}

#[test]
fn two_sheets_ending_on_one_line_are_a_corner_from_end_to_end() {
    // A floor sheet at z = 1 and a wall sheet at x = 1, each with an edge on x = 1, z = 1 from
    // y = 1 to 40 (as an L's joint leaves them): one corner, those ends.
    let floor = (
        quad(
            p(1.0, 1.0, 1.0),
            p(40.0, 1.0, 1.0),
            p(40.0, 40.0, 1.0),
            p(1.0, 40.0, 1.0),
        ),
        plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, -1.0)),
    );
    let wall = (
        quad(
            p(1.0, 1.0, 1.0),
            p(1.0, 40.0, 1.0),
            p(1.0, 40.0, 30.0),
            p(1.0, 1.0, 30.0),
        ),
        plane(p(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0)),
    );
    let got = lines_of(&[floor, wall], &[[0, 1]]);
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        (got[0].meet, got[0].sheets.clone()),
        (WallsMeet::Corner, vec![0, 1])
    );
    assert!(
        ends_are(&got[0], p(1.0, 1.0, 1.0), p(1.0, 40.0, 1.0)),
        "{got:?}"
    );
}

#[test]
fn crossing_ribs_on_a_split_floor_are_two_tees_and_a_cross() {
    // The sheets two ribs crossing on a floor leave: the floor's four quarters at z = 2 and the
    // ribs' halves, all reaching the lines x = 0, y = 0 and z = 2 (from x, y = -50 to 50; the
    // ribs up to z = 24). Each quarter meets the rib halves beside it, and each rib half the
    // two across.
    let floor = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, -1.0));
    let (along_x, along_y) = (
        plane(p(0.0, 0.0, 0.0), v(0.0, -1.0, 0.0)),
        plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0)),
    );
    let sq = |x0: f64, y0: f64| {
        quad(
            p(x0, y0, 2.0),
            p(x0 + 50.0, y0, 2.0),
            p(x0 + 50.0, y0 + 50.0, 2.0),
            p(x0, y0 + 50.0, 2.0),
        )
    };
    let rib_x = |x0: f64| {
        quad(
            p(x0, 0.0, 2.0),
            p(x0 + 50.0, 0.0, 2.0),
            p(x0 + 50.0, 0.0, 24.0),
            p(x0, 0.0, 24.0),
        )
    };
    let rib_y = |y0: f64| {
        quad(
            p(0.0, y0, 2.0),
            p(0.0, y0 + 50.0, 2.0),
            p(0.0, y0 + 50.0, 24.0),
            p(0.0, y0, 24.0),
        )
    };
    let sheets = [
        (sq(-50.0, 0.0), floor),
        (sq(0.0, 0.0), floor),
        (sq(-50.0, -50.0), floor),
        (sq(0.0, -50.0), floor),
        (rib_x(-50.0), along_x),
        (rib_x(0.0), along_x),
        (rib_y(0.0), along_y),
        (rib_y(-50.0), along_y),
    ];
    let meetings = [
        [0, 4],
        [2, 4],
        [1, 5],
        [3, 5],
        [0, 6],
        [1, 6],
        [2, 7],
        [3, 7],
        [4, 6],
        [4, 7],
        [5, 6],
        [5, 7],
    ];
    let got = lines_of(&sheets, &meetings);
    assert_eq!(got.len(), 3, "{got:?}");
    assert_eq!(
        find(&got, p(-50.0, 0.0, 2.0), p(50.0, 0.0, 2.0)),
        (WallsMeet::Tee, vec![0, 1, 2, 3, 4, 5])
    );
    assert_eq!(
        find(&got, p(0.0, -50.0, 2.0), p(0.0, 50.0, 2.0)),
        (WallsMeet::Tee, vec![0, 1, 2, 3, 6, 7])
    );
    assert_eq!(
        find(&got, p(0.0, 0.0, 2.0), p(0.0, 0.0, 24.0)),
        (WallsMeet::Cross, vec![4, 5, 6, 7])
    );
}

/// A floor half at z = 2 from y = `y0` to `y1`, x -50 to 50.
fn floor_half(y0: f64, y1: f64) -> Sheet {
    (
        quad(
            p(-50.0, y0, 2.0),
            p(50.0, y0, 2.0),
            p(50.0, y1, 2.0),
            p(-50.0, y1, 2.0),
        ),
        plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0)),
    )
}

/// A rib sheet in the plane y = 0 from x = `x0` to `x1` and z = `z0` to `z1`.
fn rib_on_y0(x0: f64, x1: f64, z0: f64, z1: f64) -> Sheet {
    (
        quad(
            p(x0, 0.0, z0),
            p(x1, 0.0, z0),
            p(x1, 0.0, z1),
            p(x0, 0.0, z1),
        ),
        plane(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
    )
}

#[test]
fn a_line_across_a_sheet_runs_on_past_both_sides_and_a_sheet_out_of_reach_is_no_joint() {
    // A whole floor at z = 2 and a rib from x = -20 to 20 carried down onto it: the line y = 0,
    // z = 2 runs across the floor's interior, so the floor runs on past it on both sides: a T,
    // from the rib's one end to its other.
    let floor = floor_half(-50.0, 50.0);
    let got = lines_of(
        &[floor.clone(), rib_on_y0(-20.0, 20.0, 2.0, 24.0)],
        &[[0, 1]],
    );
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        (got[0].meet, got[0].sheets.clone()),
        (WallsMeet::Tee, vec![0, 1])
    );
    assert!(
        ends_are(&got[0], p(-20.0, 0.0, 2.0), p(20.0, 0.0, 2.0)),
        "{got:?}"
    );
    // The rib's sheet stopping at z = 4, short of the floor's plane, and the floor with no edge
    // on the line: no sheet's edge lies on it, so there is no joint.
    let short = rib_on_y0(-20.0, 20.0, 4.0, 24.0);
    assert!(lines_of(&[floor, short.clone()], &[[0, 1]]).is_empty());
    // The floor's two halves moved onto the line from either side, the rib short of it: one
    // wall on the line, no joint.
    assert!(
        lines_of(
            &[floor_half(-50.0, 0.0), floor_half(0.0, 50.0), short],
            &[[0, 2], [1, 2]]
        )
        .is_empty()
    );
}

#[test]
fn a_joint_line_is_only_as_long_as_two_walls_share_it() {
    // A floor split on y = 0 (its halves' edges on y = 0, z = 2 from x = -50 to 50) and a rib
    // from x = -20 to 20 standing on that line: the floor alone lies on it past the rib's ends,
    // so the T is the rib's 40, (-20, 0, 2) to (20, 0, 2), as for the floor unsplit.
    let got = lines_of(
        &[
            floor_half(-50.0, 0.0),
            floor_half(0.0, 50.0),
            rib_on_y0(-20.0, 20.0, 2.0, 24.0),
        ],
        &[[0, 2], [1, 2]],
    );
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        (got[0].meet, got[0].sheets.clone()),
        (WallsMeet::Tee, vec![0, 1, 2])
    );
    assert!(
        ends_are(&got[0], p(-20.0, 0.0, 2.0), p(20.0, 0.0, 2.0)),
        "{got:?}"
    );
    // A rib under the whole split floor (z = -20 to 2, x = -50 to 50) and a short one above it
    // (x = -20 to 20, z = 2 to 24), both in the plane y = 0: one wall, running on past the line
    // on both sides only from x = -20 to 20. An X there, a T either side of it.
    let got = lines_of(
        &[
            floor_half(-50.0, 0.0),
            floor_half(0.0, 50.0),
            rib_on_y0(-50.0, 50.0, -20.0, 2.0),
            rib_on_y0(-20.0, 20.0, 2.0, 24.0),
        ],
        &[[0, 2], [1, 2], [0, 3], [1, 3]],
    );
    assert_eq!(got.len(), 3, "{got:?}");
    assert_eq!(
        find(&got, p(-50.0, 0.0, 2.0), p(-20.0, 0.0, 2.0)),
        (WallsMeet::Tee, vec![0, 1, 2])
    );
    assert_eq!(
        find(&got, p(-20.0, 0.0, 2.0), p(20.0, 0.0, 2.0)),
        (WallsMeet::Cross, vec![0, 1, 2, 3])
    );
    assert_eq!(
        find(&got, p(20.0, 0.0, 2.0), p(50.0, 0.0, 2.0)),
        (WallsMeet::Tee, vec![0, 1, 2])
    );
    // Two walls whose edges on one line only touch end to end (x = 0 to 10 and 10 to 20) share
    // no length of it: no joint.
    let floor = (
        quad(
            p(0.0, 0.0, 2.0),
            p(10.0, 0.0, 2.0),
            p(10.0, 30.0, 2.0),
            p(0.0, 30.0, 2.0),
        ),
        plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0)),
    );
    assert!(lines_of(&[floor, rib_on_y0(10.0, 20.0, 2.0, 24.0)], &[[0, 1]]).is_empty());
}

#[test]
fn a_corner_a_rounding_error_off_the_line_does_not_lose_the_sheets_inside() {
    // An L-shaped floor at z = 0: (0, e), (10, -e), (10, -10), (20, -10), (20, 10), (0, 10),
    // e a tenth of the coincidence, within it of y = 0. Its edge from (0, e) to (10, -e) lies on
    // the line y = 0, and the line runs across its interior from x = 10 to 20. A rib in the
    // plane y = 0 from x = 10 to 20 stands there: a T from (10, 0, 0) to (20, 0, 0), the floor
    // running on past it on both sides. The same with e the other way round.
    let tenth = coincidence() * 0.1;
    for e in [tenth, -tenth] {
        let floor = (
            vec![
                p(0.0, e, 0.0),
                p(10.0, -e, 0.0),
                p(10.0, -10.0, 0.0),
                p(20.0, -10.0, 0.0),
                p(20.0, 10.0, 0.0),
                p(0.0, 10.0, 0.0),
            ],
            plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
        );
        let got = lines_of(&[floor, rib_on_y0(10.0, 20.0, 0.0, 20.0)], &[[0, 1]]);
        assert_eq!(got.len(), 1, "{e}: {got:?}");
        assert_eq!(
            (got[0].meet, got[0].sheets.clone()),
            (WallsMeet::Tee, vec![0, 1]),
            "{e}"
        );
        assert!(
            ends_are(&got[0], p(10.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
            "{e}: {got:?}"
        );
    }
}

#[test]
fn nonsense_for_joint_lines_is_refused() {
    let n = near(10.0);
    let corners = quad(
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
    );
    let pl = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let good = (corners.clone(), pl);
    let x_axis = Line3 {
        point: p(0.0, 0.0, 0.0),
        direction: v(1.0, 0.0, 0.0),
    };
    let refused = |r: Result<Vec<JointLine>, BodyqError>| match r {
        Err(BodyqError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    // A meeting naming a sheet past those given.
    assert_eq!(
        refused(read_with(
            std::slice::from_ref(&good),
            &[(x_axis, vec![0]), (x_axis, vec![0, 1])],
            &n
        )),
        BodyqRefusal::NoSheet { meeting: 1 }
    );
    // Naming one sheet twice names it once: the square's edge on the x axis alone, one wall.
    assert!(
        read_with(std::slice::from_ref(&good), &[(x_axis, vec![0, 0])], &n)
            .unwrap()
            .is_empty()
    );
    // Two corners are no sheet.
    let two = (vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)], pl);
    assert_eq!(
        refused(read_with(&[two], &[(x_axis, vec![0])], &n)),
        BodyqRefusal::Corners
    );
    // A corner, plane or line that is not finite.
    let mut bad = corners.clone();
    bad[0] = p(f64::NAN, 0.0, 0.0);
    assert_eq!(
        refused(read_with(&[(bad, pl)], &[(x_axis, vec![0])], &n)),
        BodyqRefusal::NotFinite
    );
    let far = Line3 {
        point: p(f64::INFINITY, 0.0, 0.0),
        direction: v(1.0, 0.0, 0.0),
    };
    assert_eq!(
        refused(read_with(
            std::slice::from_ref(&good),
            &[(far, vec![0])],
            &n
        )),
        BodyqRefusal::NotFinite
    );
    // A direction of no length.
    let still = Line3 {
        point: p(0.0, 0.0, 0.0),
        direction: v(0.0, 0.0, 0.0),
    };
    assert_eq!(
        refused(read_with(
            std::slice::from_ref(&good),
            &[(still, vec![0])],
            &n
        )),
        BodyqRefusal::NoDirection
    );
    // Nothing given, nothing found.
    assert!(read_with(&[], &[], &n).unwrap().is_empty());
    // A sheet whose plane has a normal of no length is refused even when no meeting names it;
    // with a good normal and no meeting, nothing is found.
    let flat = (corners, plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 0.0)));
    assert_eq!(
        refused(read_with(&[flat], &[], &n)),
        BodyqRefusal::NoDirection
    );
    assert!(read_with(&[good], &[], &n).unwrap().is_empty());
}

/// A floor at z = 2 (x, y -50 to 50) and a rib in the plane y = 0 from x = 0 to 40 standing on
/// it (z 2 to 24), the line y = 0, z = 2 their meeting.
fn floor_and_rib() -> [Sheet; 2] {
    [floor_half(-50.0, 50.0), rib_on_y0(0.0, 40.0, 2.0, 24.0)]
}

#[test]
fn two_ribs_a_fraction_of_a_degree_apart_through_one_point_are_two_joints() {
    // The floor and rib of `floor_and_rib`, and a second rib from the origin the other way,
    // along (-200, -1, 0): atan(1 / 200) = 0.29 degrees off the first rib's line, inside the
    // pin's half degree. Its edge on the floor runs from (0, 0, 2) to (-40, -0.2, 2), 0.2 off
    // the first rib's line at its far end, far past coincidence, so the two meetings are two
    // lines: a T of the floor and each rib, each from the origin to the rib's far end. The same
    // at the sheets' own reach, where the two lines are not one line to begin with.
    let [floor, rib] = floor_and_rib();
    let other = (
        quad(
            p(0.0, 0.0, 2.0),
            p(-40.0, -0.2, 2.0),
            p(-40.0, -0.2, 24.0),
            p(0.0, 0.0, 24.0),
        ),
        plane(p(0.0, 0.0, 0.0), v(1.0, -200.0, 0.0)),
    );
    for n in [half_degree(), near(100.0)] {
        let got = lines_of_near(
            &[floor.clone(), rib.clone(), other.clone()],
            &[[0, 1], [0, 2]],
            &n,
        );
        assert_eq!(got.len(), 2, "{got:?}");
        assert_eq!(
            find(&got, p(0.0, 0.0, 2.0), p(40.0, 0.0, 2.0)),
            (WallsMeet::Tee, vec![0, 1])
        );
        assert_eq!(
            find(&got, p(0.0, 0.0, 2.0), p(-40.0, -0.2, 2.0)),
            (WallsMeet::Tee, vec![0, 2])
        );
    }
}

#[test]
fn joint_lines_stops_when_asked_and_reads_the_same_when_not() {
    // The floor and rib of `floor_and_rib`: one meeting, one line. A stop set before the call
    // stops it (also with no meeting, before the sheets are checked); clear, it gives the T
    // from (0, 0, 2) to (40, 0, 2).
    let n = near(100.0);
    let sheets = floor_and_rib();
    let line = meeting_line(&sheets[0].1, &sheets[1].1, &n);
    let m = [SheetsMeeting {
        line,
        sheets: vec![0, 1],
    }];
    let set = Stop::new();
    set.set();
    assert!(matches!(
        joint_lines(&on(&sheets), &m, &n, &set),
        Err(BodyqError::Cancelled)
    ));
    assert!(matches!(
        joint_lines(&on(&sheets), &[], &n, &set),
        Err(BodyqError::Cancelled)
    ));
    let got = joint_lines(&on(&sheets), &m, &n, &Stop::new()).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        (got[0].meet, got[0].sheets.clone()),
        (WallsMeet::Tee, vec![0, 1])
    );
    assert!(
        ends_are(&got[0], p(0.0, 0.0, 2.0), p(40.0, 0.0, 2.0)),
        "{got:?}"
    );
}

#[test]
fn a_normal_or_direction_too_long_to_square_keeps_its_direction() {
    // (0, 0, 1e200) is finite, but its square overflows: made unit through its squared length
    // it is (0, 0, 0). Scaled by its largest coordinate first it is (0, 0, 1): square to a wall
    // at x = 0, and the floor of `floor_and_rib` with that normal, read along the line with a
    // direction of (1e200, 0, 0), is the same T from (0, 0, 2) to (40, 0, 2).
    let n = near(100.0);
    let up = v(0.0, 0.0, 1e200);
    let wall = plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let got = planes_angle(&plane(p(0.0, 0.0, 2.0), up), &wall, &n).unwrap();
    assert!(
        got.square && (got.angle - std::f64::consts::FRAC_PI_2).abs() < 1e-12,
        "{got:?}"
    );
    let [floor, rib] = floor_and_rib();
    let line = meeting_line(&floor.1, &rib.1, &n);
    let huge = (floor.0.clone(), plane(floor.1.point, up));
    let long = Line3 {
        point: line.point,
        direction: line.direction * 1e200,
    };
    for (sheets, line) in [([floor, rib.clone()], line), ([huge, rib], long)] {
        let got = read_with(&sheets, &[(line, vec![0, 1])], &n).unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert_eq!(
            (got[0].meet, got[0].sheets.clone()),
            (WallsMeet::Tee, vec![0, 1])
        );
        assert!(
            ends_are(&got[0], p(0.0, 0.0, 2.0), p(40.0, 0.0, 2.0)),
            "{got:?}"
        );
    }
}

#[test]
fn a_floor_far_from_the_origin_reads_as_at_the_origin() {
    // A floor 1 x 1 at z = 0 and a wall at y = 0 standing on its edge there, from x = 0 to 1:
    // an L from (0, 0, 0) to (1, 0, 0). Moved by (2^30, 2^30, 0), the floor's corners' cross
    // products about the origin are about 2^60 and their sum, twice its area, rounds to 0;
    // about its first corner the floor keeps its area, and the L is the same one moved.
    let n = near(1.0);
    let at = |o: Point3| {
        let floor = (
            quad(
                o,
                o + v(1.0, 0.0, 0.0),
                o + v(1.0, 1.0, 0.0),
                o + v(0.0, 1.0, 0.0),
            ),
            plane(o, v(0.0, 0.0, 1.0)),
        );
        let wall = (
            quad(
                o,
                o + v(1.0, 0.0, 0.0),
                o + v(1.0, 0.0, 1.0),
                o + v(0.0, 0.0, 1.0),
            ),
            plane(o, v(0.0, -1.0, 0.0)),
        );
        let line = meeting_line(&floor.1, &wall.1, &n);
        read_with(&[floor, wall], &[(line, vec![0, 1])], &n).unwrap()
    };
    for o in [p(0.0, 0.0, 0.0), p(1_073_741_824.0, 1_073_741_824.0, 0.0)] {
        let got = at(o);
        assert_eq!(got.len(), 1, "{o:?}: {got:?}");
        assert_eq!(
            (got[0].meet, got[0].sheets.clone()),
            (WallsMeet::Corner, vec![0, 1])
        );
        assert!(ends_are(&got[0], o, o + v(1.0, 0.0, 0.0)), "{o:?}: {got:?}");
    }
}

#[test]
fn two_corners_on_one_line_are_one_only_when_their_walls_match_one_to_one() {
    // Two L stretches side by side on the x axis, each two walls through the axis turned about
    // it: from x = 0 to 10 at 0 and 0.8 degrees (each wall ending on the axis, the one at 0.8
    // the other way), from x = 10 to 20 at 0.4 and 90 degrees. Within the pin's half degree the
    // 0.4 degree wall holds both the 0 and the 0.8 degree ones, but nothing holds the 90 degree
    // wall: two corners, not one. The two walls of each stretch turned together instead (0 and
    // 90, 0.4 and 90.4 degrees: each matches one) are one. cos and sin of 0.4 degrees
    // 0.9999756307053947, 0.0069812602979615525; of 0.8 degrees 0.9999025240093042,
    // 0.013962180339145272.
    let (c4, s4) = (0.999_975_630_705_394_7, 0.006_981_260_297_961_552_5);
    let (c8, s8) = (0.999_902_524_009_304_2, 0.013_962_180_339_145_272);
    // A wall from x = `x0` to `x1` reaching 10 from the axis along (0, `y`, `z`).
    let wall = |x0: f64, x1: f64, y: f64, z: f64| {
        (
            quad(
                p(x0, 0.0, 0.0),
                p(x1, 0.0, 0.0),
                p(x1, 10.0 * y, 10.0 * z),
                p(x0, 10.0 * y, 10.0 * z),
            ),
            plane(p(0.0, 0.0, 0.0), v(0.0, -z, y)),
        )
    };
    let axis = Line3 {
        point: p(0.0, 0.0, 0.0),
        direction: v(1.0, 0.0, 0.0),
    };
    let apart = [
        wall(0.0, 10.0, 1.0, 0.0),
        wall(0.0, 10.0, -c8, -s8),
        wall(10.0, 20.0, c4, s4),
        wall(10.0, 20.0, 0.0, 1.0),
    ];
    let together = [
        wall(0.0, 10.0, 1.0, 0.0),
        wall(0.0, 10.0, 0.0, 1.0),
        wall(10.0, 20.0, c4, s4),
        wall(10.0, 20.0, -s4, c4),
    ];
    let meetings = [(axis, vec![0, 1]), (axis, vec![2, 3])];
    // At the pin's half degree, and at the walls' own reach (where no two of the turned walls
    // are one, so both sets are two corners).
    for (n, joined) in [(half_degree(), true), (near(20.0), false)] {
        let got = read_with(&apart, &meetings, &n).unwrap();
        assert_eq!(got.len(), 2, "{got:?}");
        assert!(got.iter().all(|j| j.meet == WallsMeet::Corner), "{got:?}");
        assert_eq!(
            (got[0].sheets.clone(), got[1].sheets.clone()),
            (vec![0, 1], vec![2, 3])
        );
        assert!(
            ends_are(&got[0], p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
            "{got:?}"
        );
        assert!(
            ends_are(&got[1], p(10.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
            "{got:?}"
        );
        let got = read_with(&together, &meetings, &n).unwrap();
        if joined {
            assert_eq!(got.len(), 1, "{got:?}");
            assert_eq!(
                (got[0].meet, got[0].sheets.clone()),
                (WallsMeet::Corner, vec![0, 1, 2, 3])
            );
            assert!(
                ends_are(&got[0], p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
                "{got:?}"
            );
        } else {
            assert_eq!(got.len(), 2, "{got:?}");
            assert_eq!(
                (got[0].sheets.clone(), got[1].sheets.clone()),
                (vec![0, 1], vec![2, 3])
            );
        }
    }
}

#[test]
fn an_edge_longer_than_the_coincidence_is_not_lost_where_cuts_are_merged() {
    // A coincidence of 1 (over the reach that keeps the pin's half degree). On the x axis: a
    // floor at z = 0 with its edge from x = 0 to 10 (on the side y > 0), a second floor in that
    // plane with its edge from 2 to 10 (y < 0), and a rib at y = 0 standing on the axis from
    // x = 1 to 2.5. The cuts 0, 1, 2, 2.5 and 10 merge into 0, 2 and 10. The rib's 1.5 is more
    // than the coincidence: with its ends moved to the cuts they were merged into (0 and 2) it
    // is on [0, 2], with the first floor alone there, an L from (0, 0, 0) to (2, 0, 0). Read
    // with its own ends it covered the middle of neither stretch and the joint was lost.
    let n = Near::new(mm(1.0), mm(1.0 / SIN_HALF_DEGREE)).unwrap();
    let floor = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let sheets = [
        (
            quad(
                p(0.0, 0.0, 0.0),
                p(10.0, 0.0, 0.0),
                p(10.0, 10.0, 0.0),
                p(0.0, 10.0, 0.0),
            ),
            floor,
        ),
        (
            quad(
                p(2.0, 0.0, 0.0),
                p(2.0, -10.0, 0.0),
                p(10.0, -10.0, 0.0),
                p(10.0, 0.0, 0.0),
            ),
            floor,
        ),
        rib_on_y0(1.0, 2.5, 0.0, 10.0),
    ];
    let axis = Line3 {
        point: p(0.0, 0.0, 0.0),
        direction: v(1.0, 0.0, 0.0),
    };
    let got = read_with(&sheets, &[(axis, vec![0, 2]), (axis, vec![1, 2])], &n).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        (got[0].meet, got[0].sheets.clone()),
        (WallsMeet::Corner, vec![0, 2])
    );
    assert!(
        ends_are(&got[0], p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0)),
        "{got:?}"
    );
}

#[test]
fn the_angle_between_planes_is_read_up_to_a_right_angle_and_square_within_coincidence() {
    let n = half_degree();
    let floor = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0));
    let o = p(0.0, 0.0, 0.0);
    let right = std::f64::consts::FRAC_PI_2;
    // Square: a wall's plane x = 0, whichever way it faces.
    for w in [v(1.0, 0.0, 0.0), v(-3.0, 0.0, 0.0)] {
        let got = planes_angle(&floor, &plane(o, w), &n).unwrap();
        assert!(got.square && (got.angle - right).abs() < 1e-12, "{got:?}");
    }
    // The normal (0, 3, 4) / 5 is cos = 0.8 from the floor's: acos 0.8 = 0.6435011087932844,
    // whichever way either faces; not square.
    for w in [v(0.0, 3.0, 4.0), v(0.0, -3.0, -4.0)] {
        let got = planes_angle(&floor, &plane(o, w), &n).unwrap();
        assert!(
            !got.square && (got.angle - 0.643_501_108_793_284_4).abs() < 1e-12,
            "{got:?}"
        );
    }
    // Parallel: 0.
    let got = planes_angle(&floor, &plane(p(0.0, 0.0, 9.0), v(0.0, 0.0, -1.0)), &n).unwrap();
    assert!(!got.square && got.angle.abs() < 1e-12, "{got:?}");
    // (1, 0, 0.005) is atan(1 / 0.005) = pi / 2 - atan(0.005) = 1.5657963684609383 from the
    // floor's normal: 0.29 degrees off square, square at the pin's half degree; at a reach of
    // 100 the cosine 0.005 is 0.5 mm over it, far past coincidence: not square.
    let tilt = plane(o, v(1.0, 0.0, 0.005));
    let nearly = planes_angle(&floor, &tilt, &n).unwrap();
    assert!(
        nearly.square && (nearly.angle - 1.565_796_368_460_938_3).abs() < 1e-12,
        "{nearly:?}"
    );
    let at_size = planes_angle(&floor, &tilt, &near(100.0)).unwrap();
    assert!(
        !at_size.square && at_size.angle == nearly.angle,
        "{at_size:?}"
    );
    // Square means |cos| over the reach within coincidence, |cos| <= sin 0.5 degrees = 0.0087265
    // here: (1, 0, 0.0085) has cos 0.0084997 (just inside), (1, 0, 0.0090) cos 0.0089996 (just
    // outside).
    let inside = planes_angle(&floor, &plane(o, v(1.0, 0.0, 0.0085)), &n).unwrap();
    assert!(inside.square, "{inside:?}");
    let outside = planes_angle(&floor, &plane(o, v(1.0, 0.0, 0.0090)), &n).unwrap();
    assert!(!outside.square, "{outside:?}");
    // Nonsense is refused.
    assert!(matches!(
        planes_angle(&floor, &plane(o, v(0.0, 0.0, 0.0)), &n),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    ));
    assert!(matches!(
        planes_angle(&floor, &plane(o, v(f64::NAN, 0.0, 1.0)), &n),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    ));
}

#[test]
fn steps_inside_a_round_wall_go_along_and_round_its_axis() {
    let c = mm(coincidence());
    // Axis z (length 2). From (9, 0, 25), inside the wall of radii 8 and 10, the outer face's
    // nearest point is (10, 0, 25): across is +x (length 1). Round the axis is z x x = +y.
    let s = wall_steps(v(0.0, 0.0, 2.0), v(1.0, 0.0, 0.0), c).unwrap();
    assert_eq!(
        s,
        [
            v(0.0, 0.0, 1.0),
            v(0.0, 0.0, -1.0),
            v(0.0, 1.0, 0.0),
            v(0.0, -1.0, 0.0)
        ]
    );
    // From (0, 9, 25), across +y (length 0.5): z x y = -x. Axis run down: -z x y = +x.
    let t = wall_steps(v(0.0, 0.0, 1.0), v(0.0, 0.5, 0.0), c).unwrap();
    assert_eq!(t[2], v(-1.0, 0.0, 0.0));
    let down = wall_steps(v(0.0, 0.0, -1.0), v(0.0, 0.5, 0.0), c).unwrap();
    assert_eq!(down[2], v(1.0, 0.0, 0.0));
    // Across a 45 degree diagonal (3, 3, 0): z x (3, 3, 0) = (-3, 3, 0), of length 3 sqrt 2,
    // so round is (-1, 1, 0) / sqrt 2, at right angles to the axis and to across.
    let d = wall_steps(v(0.0, 0.0, 1.0), v(3.0, 3.0, 0.0), c).unwrap();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    assert!((d[2] - v(-h, h, 0.0)).length() < 1e-15, "{d:?}");
    // Across with a part along the axis: only its part off the axis turns round it.
    let tilted = wall_steps(v(0.0, 0.0, 1.0), v(1.0, 0.0, 7.0), c).unwrap();
    assert!(
        (tilted[2] - v(0.0, 1.0, 0.0)).length() < 1e-15,
        "{tilted:?}"
    );
    // Across of any finite length keeps its direction: f64::MAX along x.
    let huge = wall_steps(v(0.0, 0.0, 1.0), v(f64::MAX, 0.0, 0.0), c).unwrap();
    assert_eq!(huge[2], v(0.0, 1.0, 0.0));
    // Across along the axis, or off it by no more than the coincidence: no direction round it.
    let along = |a: Vec3| {
        matches!(
            wall_steps(v(0.0, 0.0, 1.0), a, c),
            Err(BodyqError::Refused(BodyqRefusal::AlongAxis))
        )
    };
    assert!(along(v(0.0, 0.0, 3.0)));
    assert!(along(v(0.0, 0.0, 0.0)));
    assert!(along(v(coincidence() * 0.5, 0.0, 1.0)));
    assert!(!along(v(coincidence() * 2.0, 0.0, 1.0)));
    // Hostile: not finite, or no axis.
    assert!(wall_steps(v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), c).is_err());
    assert!(wall_steps(v(f64::NAN, 0.0, 1.0), v(1.0, 0.0, 0.0), c).is_err());
    assert!(wall_steps(v(0.0, 0.0, 1.0), v(f64::INFINITY, 0.0, 0.0), c).is_err());
    assert!(wall_steps(v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), mm(f64::NAN)).is_err());
}

/// The x axis, anchored at `(x, 0, 0)`.
fn x_axis_at(x: f64) -> Line3 {
    Line3 {
        point: p(x, 0.0, 0.0),
        direction: v(1.0, 0.0, 0.0),
    }
}

/// A sheet on the floor z = 0 from `x0` to `x1` along x and 0 to 1 along y.
fn floor_x(x0: f64, x1: f64) -> Sheet {
    (
        quad(
            p(x0, 0.0, 0.0),
            p(x1, 0.0, 0.0),
            p(x1, 1.0, 0.0),
            p(x0, 1.0, 0.0),
        ),
        plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
    )
}

/// A rib on y = 0 from `x0` to `x1` along x and 0 to 1 up z, its plane given at `anchor`.
fn rib_x(x0: f64, x1: f64, anchor: f64) -> Sheet {
    (
        quad(
            p(x0, 0.0, 0.0),
            p(x0, 0.0, 1.0),
            p(x1, 0.0, 1.0),
            p(x1, 0.0, 0.0),
        ),
        plane(p(anchor, 0.0, 0.0), v(0.0, 1.0, 0.0)),
    )
}

/// One spacing of f64 at 2^36 (2^-16 mm, 0.0000152587890625): past the coincidence (1e-5).
const D: f64 = 1.0 / 65_536.0;

/// 2^36.
const FAR: f64 = 68_719_476_736.0;

#[test]
fn a_short_corner_on_a_line_anchored_far_away_is_kept() {
    assert!(D > coincidence(), "{}", coincidence());
    // t2 1218zzBD: the line where the plane y = 0 (given at x = -2^36) meets the floor z = 0
    // is the x axis anchored at x = -2^36. A floor sheet and a rib, both from x = 0 to d (one
    // spacing at 2^36), meet on it in a corner of length d. Read from the anchor, the cuts are
    // 2^36 and 2^36 + d, whose midpoint rounds onto the first, and the corner was lost; read
    // exactly, it is (0, 0, 0) to (d, 0, 0).
    let sheets = [floor_x(0.0, D), rib_x(0.0, D, -FAR)];
    let got = read_with(&sheets, &[(x_axis_at(-FAR), vec![0, 1])], &near(1.0)).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        find(&got, p(0.0, 0.0, 0.0), p(D, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 1])
    );
    // The same anchored at the origin.
    let at_origin = read_with(&sheets, &[(x_axis_at(0.0), vec![0, 1])], &near(1.0)).unwrap();
    assert_eq!(at_origin, got);
    // Unit squares, the line anchored at -2^52 (a spacing of 1 there: the cuts 2^52 and
    // 2^52 + 1 have the midpoint 2^52 + 0.5, which rounds to 2^52): the corner from (0, 0, 0)
    // to (1, 0, 0).
    let unit = [floor_x(0.0, 1.0), rib_x(0.0, 1.0, -(FAR * 65_536.0))];
    let got = read_with(
        &unit,
        &[(x_axis_at(-(FAR * 65_536.0)), vec![0, 1])],
        &near(1.0),
    )
    .unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        find(&got, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 1])
    );
}

#[test]
fn two_ribs_a_spacing_apart_on_a_line_anchored_far_away_are_two_corners() {
    // t2 1218zzBD: a floor from x = 0 to 3 and two ribs on y = 0, from 0 to 1 and from 1 + d
    // to 3 (d one spacing at 2^36, past the coincidence), named in one meeting on the x axis
    // anchored at -2^36. Between 1 and 1 + d only the floor is on the line: no joint. Two
    // corners, floor and first rib from 0 to 1, floor and second rib from 1 + d to 3; read from
    // the anchor, adding the coincidence to the first's end rounded onto the second's start
    // and made them one corner from 0 to 3.
    let sheets = [
        floor_x(0.0, 3.0),
        rib_x(0.0, 1.0, -FAR),
        rib_x(1.0 + D, 3.0, -FAR),
    ];
    let got = read_with(&sheets, &[(x_axis_at(-FAR), vec![0, 1, 2])], &near(4.0)).unwrap();
    assert_eq!(got.len(), 2, "{got:?}");
    assert_eq!(
        find(&got, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 1])
    );
    assert_eq!(
        find(&got, p(1.0 + D, 0.0, 0.0), p(3.0, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 2])
    );
}

#[test]
fn far_along_a_line_from_its_sheets_middle_a_short_corner_and_a_gap_are_kept() {
    // The sheets' middle is the origin (a floor sheet mirrored at x = -2^36), so the line is
    // read from there and the joints at x = 2^36 lie 2^36 along it, a spacing of d.
    let far_floor = |len: f64| floor_x(-FAR - len, -FAR);
    // A corner from 2^36 to 2^36 + d: its cuts' midpoint, (2^37 + d) / 2, rounds onto 2^36;
    // it covers the stretch between them, its ends being those cuts.
    let short = [
        floor_x(FAR, FAR + D),
        rib_x(FAR, FAR + D, 0.0),
        far_floor(D),
    ];
    let got = read_with(&short, &[(x_axis_at(0.0), vec![0, 1, 2])], &near(1.0)).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(
        find(&got, p(FAR, 0.0, 0.0), p(FAR + D, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 1])
    );
    // Ribs from 2^36 to 2^36 + 1 and from 2^36 + 1 + d to 2^36 + 3 on a floor from 2^36 to
    // 2^36 + 3: 2^36 + 1 plus the coincidence rounds to 2^36 + 1 + d, yet the gap between is
    // no joint, and the two corners stay two.
    let gap = [
        floor_x(FAR, FAR + 3.0),
        rib_x(FAR, FAR + 1.0, 0.0),
        rib_x(FAR + 1.0 + D, FAR + 3.0, 0.0),
        far_floor(3.0),
    ];
    let got = read_with(&gap, &[(x_axis_at(0.0), vec![0, 1, 2, 3])], &near(4.0)).unwrap();
    assert_eq!(got.len(), 2, "{got:?}");
    assert_eq!(
        find(&got, p(FAR, 0.0, 0.0), p(FAR + 1.0, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 1])
    );
    assert_eq!(
        find(&got, p(FAR + 1.0 + D, 0.0, 0.0), p(FAR + 3.0, 0.0, 0.0)),
        (WallsMeet::Corner, vec![0, 2])
    );
}

#[test]
fn square_is_read_over_the_reach_and_any_planes_are_square_within_coincidence_of_it() {
    // The documented limit: over a reach no longer than the coincidence, |cos| x reach is
    // within it for any planes, parallel ones too.
    let c = coincidence();
    let floor = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let parallel = plane(p(0.0, 0.0, 5.0), v(0.0, 0.0, 1.0));
    assert!(planes_angle(&floor, &parallel, &near(c)).unwrap().square);
    assert!(
        !planes_angle(&floor, &parallel, &near(c * 2.0))
            .unwrap()
            .square
    );
}

#[test]
fn a_step_round_the_axis_is_read_from_across_off_the_axis_alone() {
    // t2 1218zzBD: axis +z, across (x, 0, h) with x just below, at and just above the
    // coincidence c: the part off the axis is x whatever h is, so only x above c steps round.
    let c = coincidence();
    let steps = |a: Vec3, coin: f64| wall_steps(v(0.0, 0.0, 1.0), a, mm(coin));
    for h in [0.0, 10.0, 20.0, 100.0] {
        for (x, ok) in [(c.next_down(), false), (c, false), (c.next_up(), true)] {
            let got = steps(v(x, 0.0, h), c);
            if ok {
                assert_eq!(got.unwrap()[2], v(0.0, 1.0, 0.0), "h {h}");
            } else {
                assert!(
                    matches!(got, Err(BodyqError::Refused(BodyqRefusal::AlongAxis))),
                    "h {h} x {x}: {got:?}"
                );
            }
        }
    }
    // An oblique axis (1, 1, 0) and across (MAX, MAX, c / 2): the part off the axis is
    // c / 2 / sqrt 2 in each of two components, c / 2 long, within c: no step round, though
    // across's length overflows. With 4c in z it is 4c long: the step round is (1, -1, 0) / sqrt 2.
    let oblique = |z: f64| wall_steps(v(1.0, 1.0, 0.0), v(f64::MAX, f64::MAX, z), mm(c));
    assert!(matches!(
        oblique(c * 0.5),
        Err(BodyqError::Refused(BodyqRefusal::AlongAxis))
    ));
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let got = oblique(c * 4.0).unwrap();
    assert!((got[2] - v(h, -h, 0.0)).length() < 1e-15, "{got:?}");
    // A negative coincidence is refused, as by Near::new; zero is valid and any part off the
    // axis steps round.
    for axis in [v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)] {
        assert!(matches!(
            wall_steps(axis, v(0.0, 1.0, 0.0), mm(-c)),
            Err(BodyqError::Refused(BodyqRefusal::NotPositive))
        ));
    }
    assert!(steps(v(1e-300, 0.0, 5.0), 0.0).is_ok());
    assert!(matches!(
        steps(v(0.0, 0.0, 5.0), 0.0),
        Err(BodyqError::Refused(BodyqRefusal::AlongAxis))
    ));
}

/// 2^40.
const B: f64 = 1_099_511_627_776.0;

#[test]
fn a_short_corner_and_one_far_along_the_same_line_are_both_kept_in_any_order() {
    // t2 1218zzBL: on the x axis, a floor sheet and a rib from 0 to d (d = 2^-16, past the
    // coincidence) and another pair from 2^40 - 1 to 2^40, read over a reach of 2^40. Both
    // corners are exactly representable and longer than the coincidence. Read from one origin
    // in doubles, the distances to 0 and d from a point near 2^40 are one value (a spacing
    // there is 2^-12): whichever meeting fixed the line's point first decided whether the short
    // corner was kept. Distances held exactly keep both, whatever the order, as one meeting,
    // and with the line anchored at 0 or at 2^40.
    assert!(D > coincidence(), "{}", coincidence());
    let sheets = [
        floor_x(0.0, D),
        rib_x(0.0, D, 0.0),
        floor_x(B - 1.0, B),
        rib_x(B - 1.0, B, 0.0),
    ];
    for anchor in [0.0, B] {
        let line = x_axis_at(anchor);
        for meetings in [
            vec![(line, vec![0, 1]), (line, vec![2, 3])],
            vec![(line, vec![2, 3]), (line, vec![0, 1])],
            vec![(line, vec![0, 1, 2, 3])],
        ] {
            let got = read_with(&sheets, &meetings, &near(B)).unwrap();
            assert_eq!(got.len(), 2, "anchor {anchor}: {got:?}");
            let short = got.iter().find(|j| j.sheets == [0, 1]).unwrap();
            assert_eq!(short.ends, [p(0.0, 0.0, 0.0), p(D, 0.0, 0.0)], "{got:?}");
            assert_eq!(short.meet, WallsMeet::Corner);
            let far = got.iter().find(|j| j.sheets == [2, 3]).unwrap();
            assert_eq!(far.ends, [p(B - 1.0, 0.0, 0.0), p(B, 0.0, 0.0)], "{got:?}");
            assert_eq!(far.meet, WallsMeet::Corner);
        }
    }
}

#[test]
fn an_across_along_the_axis_has_no_step_round_it_and_a_small_part_off_it_has() {
    // t2 1218zzBL: axis (1, 3, 7) and across the same vector, at a coincidence of zero, and
    // 2^40 times it at 1e-5: no part off the axis, so no step round it (a unit axis crossed
    // with across left a rounding residual, made unit a spurious step (0, 0, 1)).
    let axis = v(1.0, 3.0, 7.0);
    let along_axis = |a: Vec3, coin: f64| {
        matches!(
            wall_steps(axis, a, mm(coin)),
            Err(BodyqError::Refused(BodyqRefusal::AlongAxis))
        )
    };
    assert!(along_axis(axis, 0.0));
    assert!(along_axis(axis * B, 1e-5));
    assert!(along_axis(axis * B, 0.0));
    assert!(along_axis(-axis, coincidence()));
    let unit_axis = axis / axis.length();
    let is_step = |got: &[Vec3; 4], want: Vec3| {
        let want = want / want.length();
        (got[2] - want).length() < 1e-15 && got[2].dot(unit_axis).abs() < 1e-15
    };
    // A part e (3, -1, 0) off the axis (square to it): axis x across = e (7, 21, -10), of
    // length e sqrt 590; with the axis's length sqrt 59 the part off it is e sqrt 10 long. At
    // e = 2^-40 it steps round along (7, 21, -10) below a coincidence of e sqrt 10 (3e) and not
    // above it (3.2e).
    let e = 1.0 / B;
    let small = axis + v(3.0, -1.0, 0.0) * e;
    assert_eq!(small, v(1.0 + 3.0 * e, 3.0 - e, 7.0));
    let got = wall_steps(axis, small, mm(0.0)).unwrap();
    assert!(is_step(&got, v(7.0, 21.0, -10.0)), "{got:?}");
    assert!(wall_steps(axis, small, mm(3.0 * e)).is_ok());
    assert!(along_axis(small, 3.2 * e));
    // 2^40 (1, 3, 7) plus 2^-10 (7, 0, -1) (square to the axis, exactly representable): the
    // part off the axis is 2^-10 sqrt 50, past 1e-5; the step round is along
    // (1, 3, 7) x (7, 0, -1) = (-3, 50, -21).
    let k = 1.0 / 1024.0;
    let big = axis * B + v(7.0, 0.0, -1.0) * k;
    assert_eq!(big, v(B + 7.0 * k, 3.0 * B, 7.0 * B - k));
    let got = wall_steps(axis, big, mm(1e-5)).unwrap();
    assert!(is_step(&got, v(-3.0, 50.0, -21.0)), "{got:?}");
}

#[test]
fn moving_a_line_point_along_the_line_moves_no_end() {
    // t2 1218zzBZ: a floor sheet (normal +z) and a wall sheet (normal (1, -1, 0)), both through
    // the origin, meet in a corner from (0, 0, 0) to (1, 1, 0), read on the line along (1, 1, 0)
    // (or its unit, rounded) through (a, a, 0). Every such point and vector is the same line,
    // and the ends are the corners, exactly. Rebuilt as o + d t with d taken as exactly unit,
    // a point at a = 2^40 moved both ends by 1.9e-4 in x and y (the rounded unit's squared
    // length is a unit in the last place off one, times 2^40).
    let floor = (
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 2.0, 0.0),
            p(-1.0, 1.0, 0.0),
        ],
        plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
    );
    let wall = (
        vec![
            p(0.0, 0.0, 0.0),
            p(0.0, 0.0, 1.0),
            p(1.0, 1.0, 1.0),
            p(1.0, 1.0, 0.0),
        ],
        plane(p(0.0, 0.0, 0.0), v(1.0, -1.0, 0.0)),
    );
    let sheets = [floor, wall];
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for a in [0.0, B] {
        for direction in [v(1.0, 1.0, 0.0), v(h, h, 0.0)] {
            let line = Line3 {
                point: p(a, a, 0.0),
                direction,
            };
            let got = read_with(&sheets, &[(line, vec![0, 1])], &near(2.0 * B)).unwrap();
            assert_eq!(got.len(), 1, "a {a} {direction:?}: {got:?}");
            assert_eq!(
                got[0].ends,
                [p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0)],
                "a {a} {direction:?}"
            );
            assert_eq!(got[0].meet, WallsMeet::Corner);
            assert_eq!(got[0].sheets, [0, 1]);
        }
    }
}

#[test]
fn a_floor_crossing_the_line_far_from_its_corners_keeps_a_short_tee_either_way_round() {
    // t2 1218zzBZ: a rib on y = 0 from x = 0 to d (d = 2^-16, past the coincidence) on a floor
    // z = 0 with the corners (-B, -B), (2B, 2B), (3B, 2B), (3B, -B) (B = 2^40). The floor's
    // edges cross the x axis at x = 0 and x = 3B, so the floor runs on past the rib's edge on
    // both sides from 0 to 3B: a tee from (0, 0, 0) to (d, 0, 0). The crossing at 0 is the mean
    // of two corners 3B apart, weighted by their sides: with the fraction rounded before it was
    // multiplied by 3B, it landed at -2^-14 one way round and at +2^-13 (past the whole rib)
    // the other, and the tee was lost. Kept as a fraction, it is 0 exactly, either way round,
    // with the line through (0, 0, 0) or (B, 0, 0).
    assert!(D > coincidence(), "{}", coincidence());
    let corners = vec![
        p(-B, -B, 0.0),
        p(2.0 * B, 2.0 * B, 0.0),
        p(3.0 * B, 2.0 * B, 0.0),
        p(3.0 * B, -B, 0.0),
    ];
    let floor_plane = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let mut reversed = corners.clone();
    reversed.reverse();
    for floor in [corners, reversed] {
        let sheets = [rib_x(0.0, D, 0.0), (floor.clone(), floor_plane)];
        for anchor in [0.0, B] {
            let got =
                read_with(&sheets, &[(x_axis_at(anchor), vec![0, 1])], &near(6.0 * B)).unwrap();
            assert_eq!(got.len(), 1, "anchor {anchor} {floor:?}: {got:?}");
            assert_eq!(got[0].ends, [p(0.0, 0.0, 0.0), p(D, 0.0, 0.0)], "{got:?}");
            assert_eq!(got[0].meet, WallsMeet::Tee);
            assert_eq!(got[0].sheets, [0, 1]);
        }
    }
}

#[test]
fn a_line_far_from_the_origin_lies_in_a_diagonal_wall_exactly() {
    // t2 1218zzCI: the floor of `moving_a_line_point_along_the_line_moves_no_end` and a wall
    // with the corners (0, 0, 0), (0, 1/2, 1/2), (1, 3/2, 1/2), (1, 1, 0) in the plane through
    // (0, 1/2, 1/2) with the normal (1, -1, 1), read on the line through (a, a, 0) along
    // (h, h, 0), h = 1/sqrt 2 rounded. The line lies in both planes exactly ((a, a - 1/2, -1/2)
    // . (1, -1, 1) = 0, (h, h, 0) . (1, -1, 1) = 0), so they meet in a corner from the origin to
    // (1, 1, 0) wherever the point is. With the plane read from its unit normal (rounded), the
    // point at a = 2^40 was 2.1e-5 off the wall's plane, past the coincidence, and the corner
    // was lost.
    let floor = (
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 2.0, 0.0),
            p(-1.0, 1.0, 0.0),
        ],
        plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
    );
    let wall = (
        vec![
            p(0.0, 0.0, 0.0),
            p(0.0, 0.5, 0.5),
            p(1.0, 1.5, 0.5),
            p(1.0, 1.0, 0.0),
        ],
        plane(p(0.0, 0.5, 0.5), v(1.0, -1.0, 1.0)),
    );
    let sheets = [floor, wall];
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for a in [0.0, B] {
        let line = Line3 {
            point: p(a, a, 0.0),
            direction: v(h, h, 0.0),
        };
        let got = read_with(&sheets, &[(line, vec![0, 1])], &near(2.0 * B)).unwrap();
        assert_eq!(got.len(), 1, "a {a}: {got:?}");
        assert_eq!(got[0].ends, [p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0)], "a {a}");
        assert_eq!(got[0].meet, WallsMeet::Corner);
        assert_eq!(got[0].sheets, [0, 1]);
    }
}

#[test]
fn a_line_square_to_both_normals_exactly_lies_in_both_planes_over_a_long_reach() {
    // t2 1218zzCI: two walls through the origin meeting along (c, c, c), c = 1/sqrt 3 rounded,
    // from the origin to R = (B, B, B) (B = 2^40): one with the corners O, R, (B, B, B + 1),
    // (0, 0, 1) and the normal (1, -1, 0), the other with O, (-4, 1, 0), (B - 4, B + 1, B), R
    // and the normal (1, 4, -5). Both normals are square to the direction exactly, so the line
    // lies in both planes and they meet in a corner from O to R. Read from the unit normals
    // (rounded), the direction's cosine with one of them, over the reach of 2B, was past the
    // coincidence, and the corner was lost.
    let r = p(B, B, B);
    let o = p(0.0, 0.0, 0.0);
    let sheets = [
        (
            quad(o, r, p(B, B, B + 1.0), p(0.0, 0.0, 1.0)),
            plane(o, v(1.0, -1.0, 0.0)),
        ),
        (
            quad(o, p(-4.0, 1.0, 0.0), p(B - 4.0, B + 1.0, B), r),
            plane(o, v(1.0, 4.0, -5.0)),
        ),
    ];
    let c = 1.0 / 3.0_f64.sqrt();
    let line = Line3 {
        point: o,
        direction: v(c, c, c),
    };
    let got = read_with(&sheets, &[(line, vec![0, 1])], &near(2.0 * B)).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(got[0].ends, [o, r]);
    assert_eq!(got[0].meet, WallsMeet::Corner);
    assert_eq!(got[0].sheets, [0, 1]);
}

#[test]
fn one_meeting_split_in_two_or_repeated_reads_the_same_joint() {
    // t2 1218zzCI: a floor ending on the line from O to R = (3, 4, 0) (corners O, R, (-1, 7, 0),
    // (-4, 3, 0), normal +z) and a wall in the plane through A = (3B, 4B, 0) with the normal
    // (4, -3, 0) made of two sheets, one above the line and one below (O, (0, 0, s), (3, 4, s),
    // R, s = 1 and -1): the wall runs on past the line on both sides, so the floor stands on it
    // in a tee from O to R. Every meeting is on the same line, through A along (3, 4, 0), at a
    // reach of 20. Whether a later meeting was on the line was read from points rebuilt along
    // the unit direction, far out at A, and the identical line missed itself: the meetings
    // [0, 1] and [0, 2] were two lines, two corners on O-R, and [0, 1] twice was two corners.
    // Read exactly, the identical line holds the meeting: one tee either way, and one corner
    // for [0, 1] alone or twice; the same with the line through O.
    let o = p(0.0, 0.0, 0.0);
    let r = p(3.0, 4.0, 0.0);
    let wall = |s: f64| {
        (
            quad(o, p(0.0, 0.0, s), p(3.0, 4.0, s), r),
            plane(p(3.0 * B, 4.0 * B, 0.0), v(4.0, -3.0, 0.0)),
        )
    };
    let sheets = [
        (
            quad(o, r, p(-1.0, 7.0, 0.0), p(-4.0, 3.0, 0.0)),
            plane(o, v(0.0, 0.0, 1.0)),
        ),
        wall(1.0),
        wall(-1.0),
    ];
    let n = near(20.0);
    for anchor in [p(3.0 * B, 4.0 * B, 0.0), o] {
        let line = Line3 {
            point: anchor,
            direction: v(3.0, 4.0, 0.0),
        };
        let read = |meetings: &[&[usize]]| {
            let m: Vec<(Line3, Vec<usize>)> = meetings.iter().map(|s| (line, s.to_vec())).collect();
            read_with(&sheets, &m, &n).unwrap()
        };
        for (meetings, meet, on) in [
            (&[&[0, 1, 2][..]][..], WallsMeet::Tee, &[0, 1, 2][..]),
            (
                &[&[0, 1][..], &[0, 2][..]][..],
                WallsMeet::Tee,
                &[0, 1, 2][..],
            ),
            (
                &[&[0, 2][..], &[0, 1][..]][..],
                WallsMeet::Tee,
                &[0, 1, 2][..],
            ),
            (&[&[0, 1][..]][..], WallsMeet::Corner, &[0, 1][..]),
            (
                &[&[0, 1][..], &[0, 1][..]][..],
                WallsMeet::Corner,
                &[0, 1][..],
            ),
        ] {
            let got = read(meetings);
            assert_eq!(got.len(), 1, "{anchor:?} {meetings:?}: {got:?}");
            assert_eq!(got[0].ends, [o, r], "{anchor:?} {meetings:?}");
            assert_eq!(got[0].meet, meet, "{anchor:?} {meetings:?}");
            assert_eq!(got[0].sheets, on, "{anchor:?} {meetings:?}");
        }
    }
}

#[test]
fn two_exactly_coplanar_halves_of_a_wall_one_placed_far_away_are_one_wall() {
    // t2 1218zzCS: with O the origin, R = (1, 1, 0), S = (0, 1/2, 1/2) and N = (1, -1, 1), a floor
    // (O, R, (0, 2, 0), (-1, 1, 0), normal +z through O) and a diagonal wall in two halves, one
    // above the line from O to R and one below (O, S, R + S, R through S, and O, -S, R - S, R
    // through (a, a, 0), both with the normal N), on the line through O along (1, 1, 0). The
    // halves are exactly coplanar for any a ((a, a - 1/2, -1/2) . N = 0): one wall running on
    // past the line on both sides, so the floor stands on it in a tee from O to R, and the two
    // halves alone are no joint. With the planes compared through a rounded unit normal, the
    // point (a, a, 0) at a = 2^40 was read off the other half's plane, two walls: [0, 1, 2] a
    // star and [1, 2] a corner.
    let o = p(0.0, 0.0, 0.0);
    let r = p(1.0, 1.0, 0.0);
    let n = v(1.0, -1.0, 1.0);
    let line = Line3 {
        point: o,
        direction: v(1.0, 1.0, 0.0),
    };
    for a in [0.0, B] {
        let sheets = [
            (
                quad(o, r, p(0.0, 2.0, 0.0), p(-1.0, 1.0, 0.0)),
                plane(o, v(0.0, 0.0, 1.0)),
            ),
            (
                quad(o, p(0.0, 0.5, 0.5), p(1.0, 1.5, 0.5), r),
                plane(p(0.0, 0.5, 0.5), n),
            ),
            (
                quad(o, p(0.0, -0.5, -0.5), p(1.0, 0.5, -0.5), r),
                plane(p(a, a, 0.0), n),
            ),
        ];
        for reach in [20.0, 2.0 * B] {
            let got = read_with(&sheets, &[(line, vec![0, 1, 2])], &near(reach)).unwrap();
            assert_eq!(got.len(), 1, "a {a} reach {reach}: {got:?}");
            assert_eq!(got[0].ends, [o, r], "a {a} reach {reach}");
            assert_eq!(got[0].meet, WallsMeet::Tee, "a {a} reach {reach}");
            assert_eq!(got[0].sheets, [0, 1, 2], "a {a} reach {reach}");
            let got = read_with(&sheets, &[(line, vec![1, 2])], &near(reach)).unwrap();
            assert!(got.is_empty(), "a {a} reach {reach}: {got:?}");
        }
    }
}

#[test]
fn a_long_thin_sheet_turns_the_same_way_from_whichever_corner_it_is_read() {
    // t2 1218zzDG: a triangle O, R, A with R = (h, h, 0), h = 1.5 * 2^40, and A a distance
    // u / sqrt 2 (u = 2^-13, more than eight zones) to the left of O-R, normal +z, and a wall
    // O, R, R + Z, Z with the normal (1, -1, 0), meeting along O-R: twice the triangle's area is
    // h u = 201326592, the same outline whichever corner is first, so every order is a corner
    // from O to R. Summed in doubles about the first corner, two large products rounded to one
    // value and the orders O, R, A and R, A, O read no turn and no joint. A apart from O-R by
    // nothing (on the line) has no turn in any order: no joint.
    let h = 1.5 * B;
    let u = 1.0 / 8192.0; // 2^-13
    let o = p(0.0, 0.0, 0.0);
    let r = p(h, h, 0.0);
    let z = p(0.0, 0.0, 1.0);
    let line = Line3 {
        point: o,
        direction: v(1.0, 1.0, 0.0),
    };
    let wall = (
        quad(o, r, r + v(0.0, 0.0, 1.0), z),
        plane(o, v(1.0, -1.0, 0.0)),
    );
    for (a, joint) in [
        (p(h / 2.0 + 2.0 * u, h / 2.0 + 3.0 * u, 0.0), true),
        (p(h / 2.0, h / 2.0, 0.0), false),
    ] {
        for order in [[o, r, a], [r, a, o], [a, o, r]] {
            let sheets = [(order.to_vec(), plane(o, v(0.0, 0.0, 1.0))), wall.clone()];
            let got = read_with(&sheets, &[(line, vec![0, 1])], &near(4.0 * B)).unwrap();
            if joint {
                assert_eq!(got.len(), 1, "{order:?}: {got:?}");
                assert!(ends_are(&got[0], o, r), "{order:?}: {got:?}");
                assert_eq!(got[0].meet, WallsMeet::Corner, "{order:?}");
                assert_eq!(got[0].sheets, [0, 1], "{order:?}");
            } else {
                assert!(got.is_empty(), "{order:?}: {got:?}");
            }
        }
    }
}

#[test]
fn an_edge_on_the_line_strictly_longer_than_the_zone_is_a_joint() {
    // t2 1218zzDG: a zone of 1, a floor O, R, R + Y, Y (normal +z) and a wall O, R, R + Z, Z
    // (normal (d, -1, 0)) meeting along O-R, R = (1, d, 0), Y = (-4d, 4, 0), Z = (0, 0, 4). The
    // edge O-R has squared length 1 + d^2: at d = 0 exactly the zone, no joint; at d = 2^-20
    // and d = 2^-28 strictly longer, a corner from O to R. At 2^-28 the length in doubles rounds
    // to 1 and the joint was lost.
    let o = p(0.0, 0.0, 0.0);
    let n = Near::new(mm(1.0), mm(20.0)).unwrap();
    for (d, joint) in [
        (0.0, false),
        (1.0 / 1_048_576.0, true),
        (1.0 / 268_435_456.0, true),
    ] {
        let r = p(1.0, d, 0.0);
        let y = v(-4.0 * d, 4.0, 0.0);
        let z = v(0.0, 0.0, 4.0);
        let sheets = [
            (quad(o, r, r + y, o + y), plane(o, v(0.0, 0.0, 1.0))),
            (quad(o, r, r + z, o + z), plane(o, v(d, -1.0, 0.0))),
        ];
        let line = Line3 {
            point: o,
            direction: r - o,
        };
        let got = read_with(&sheets, &[(line, vec![0, 1])], &n).unwrap();
        if joint {
            assert_eq!(got.len(), 1, "d {d}: {got:?}");
            assert!(ends_are(&got[0], o, r), "d {d}: {got:?}");
            assert_eq!(got[0].meet, WallsMeet::Corner, "d {d}");
            assert_eq!(got[0].sheets, [0, 1], "d {d}");
        } else {
            assert!(got.is_empty(), "d {d}: {got:?}");
        }
    }
}
