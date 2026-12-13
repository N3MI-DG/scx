// Written for solidcorex. Apache-2.0.
//! A disc swept along paths whose pieces meet tangentially (PF3147, SolidCraft's motion
//! sweep, records-753 item 16): no joint is a corner, so no mitre is cut. A tight arc among
//! them (one the profile reaches past the axis of) is swept by its sides (module `bent`), the
//! pin refusing it (`SectionPastCorner`); a real corner beside tangent arcs is still a mitre.
//! Each volume is judged against a closed form (Pappus along the pieces no section reaches
//! past, the bend's sides by their first moments) or, where the sides of a tight arc meet
//! the next stretch, a slice integration independent of the kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

/// The route of records-753 item 16 in the plane `z = 12`, each arc about `+z` by its centre,
/// start and angle: ten arcs meeting tangentially (within `4e-14` rad), the ninth of radius
/// `0.8752`, which a unit disc reaches `0.125` past the axis of.
const ROUTE: [([f64; 2], [f64; 2], f64); 10] = [
    (
        [-10.0, 12.224678183818376],
        [-10.0, 10.0],
        0.13219822530637587,
    ),
    (
        [-9.913985812598511, 11.577827361943214],
        [-9.706757373088754, 10.019411355672716],
        0.18679751670595032,
    ),
    (
        [-10.296445573732731, 12.73583052144184],
        [-9.420944079697684, 10.085006567487333],
        0.14060666648306744,
    ),
    (
        [-12.520680884484218, 17.229655716034294],
        [-9.058087671247934, 10.233863254215896],
        0.050358775187720715,
    ),
    (
        [-358.131458917261, 635.155609063916],
        [-8.71032666935664, 10.417030327504216],
        0.02040708123110608,
    ),
    (
        [-27.180580440620474, 70.78962377034222],
        [3.9651238732227947, 17.677282193690075],
        0.23615507769979738,
    ),
    (
        [13.32792123317144, 28.72233371142496],
        [15.527157363681429, 26.438469821438826],
        0.09310052610263274,
    ),
    (
        [14.66747655536357, 27.56821386229484],
        [15.729954973104634, 26.652814990092462],
        0.2098587020471532,
    ),
    (
        [15.129859660859335, 27.314823501115473],
        [15.897342031920855, 26.894235826326707],
        0.22349960945533423,
    ),
    (
        [13.2100151371272, 27.86234244879405],
        [15.97147356442496, 27.07480429480176],
        0.06837463633647828,
    ),
];

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn z_axis(sign: f64) -> scx_num::vector3d::UnitVec3 {
    Vec3::new(0.0, 0.0, sign).normalized().unwrap()
}

/// The unit disc.
fn disc() -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        vec![],
        doc().resolution(),
    )
    .unwrap()
}

/// The arcs `from..to` of [`ROUTE`].
fn route(from: usize, to: usize) -> Vec<Piece> {
    ROUTE[from..to]
        .iter()
        .map(|(c, s, a)| Piece::Arc {
            centre: p3(c[0], c[1], 12.0),
            axis: z_axis(1.0),
            start: p3(s[0], s[1], 12.0),
            angle: *a,
        })
        .collect()
}

/// The profile's plane square to `pieces` at their start, its `x` axis in the path's plane
/// (as SolidCraft placed it).
fn start_plane(pieces: &[Piece]) -> Frame {
    let Piece::Arc { centre, start, .. } = pieces[0] else {
        panic!("arcs only");
    };
    let r = start - centre;
    let t = Vec3::new(-r.y, r.x, 0.0);
    Frame::new(start, t, Vec3::new(-t.y, t.x, 0.0)).unwrap()
}

/// The sweep of the unit disc along `pieces` (the path's G1 rule `1e-5`, as recorded) under
/// `proofs`.
fn swept(pieces: &[Piece], proofs: Proofs) -> Brep {
    swept_on(pieces, &start_plane(pieces), proofs)
}

/// [`swept`] with the profile on `plane`.
fn swept_on(pieces: &[Piece], plane: &Frame, proofs: Proofs) -> Brep {
    let doc = doc();
    let path = Path::with_smooth(pieces, doc.resolution(), 1e-5).unwrap();
    assert_eq!(path.corners().count(), 0, "every joint is tangent");
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep(&disc(), plane, &path, &PLAIN, &mut cx).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

/// The length of `pieces`.
fn length(pieces: &[Piece]) -> f64 {
    pieces.iter().map(Piece::length).sum()
}

/// scx's Full check finds nothing; what it leaves undecided is returned.
fn no_findings(b: &Brep, what: &str) -> usize {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    found.undecided.len()
}

/// The tight arc's sides by their first moments about its axis: the disc centred `d` from the
/// axis, turned `angle`, the near side `pi d + past` and the far side `past`, where `past` is
/// the moment of the segment beyond the axis, `2/3 (1 - d^2)^(3/2) - d (acos d - d sqrt(1 - d^2))`.
fn tight_sides(d: f64, angle: f64) -> (f64, f64) {
    let h = (1.0 - d * d).sqrt();
    let past = 2.0 / 3.0 * h * h * h - d * (fmath::acos(d) - d * h);
    (angle * (PI * d + past), angle * past)
}

/// The record's ten arcs (PF3147): refused `CornerJoin` before (no joint is a corner: the
/// ninth arc's radius `0.8752` is under the disc's, so its bend is swept by sides and their
/// unions failed). The pin refuses it, `SectionPastCorner { piece: 8 }`. Without the last arc,
/// the bend ends the path and its far side lies inside the arcs before it: `pi L` along the
/// first eight arcs plus the near side ([`tight_sides`]), exactly. With it, the last arc's
/// tube overlaps the far side and the eighth arc's tube beside the axis; the last three
/// arcs' union, `2.1559285` (to `5e-7`), is a slice integration (the disc's sections square to the path
/// at each height, each slice's union of segments measured by scanlines), so the whole is
/// `pi L` along the first seven arcs plus that. Built under Prove and Defer; the Full check
/// finds nothing (it leaves two walls' touch at a tube's bottom undecided: PF3695).
#[test]
fn ten_tangent_arcs_one_tighter_than_the_disc_sweep_the_swept_disc() {
    let all = route(0, 10);
    let Piece::Arc {
        centre,
        start,
        angle,
        ..
    } = all[8]
    else {
        panic!("arcs only");
    };
    let d = (start - centre).length();
    assert!(d < 1.0, "the ninth arc is tighter than the disc: {d}");
    let (near, _) = tight_sides(d, angle);
    for proofs in [Proofs::Prove, Proofs::Defer] {
        let what = format!("{proofs:?}");
        let ended = swept(&all[..9], proofs);
        let want = PI * length(&all[..8]) + near;
        let got = volume(&ended);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: ended at the bend: {got} vs {want}"
        );
        no_findings(&ended, &what);
        let whole = swept(&all, proofs);
        let want = PI * length(&all[..7]) + 2.155_928_5;
        let got = volume(&whole);
        assert!(
            (got - want).abs() <= 2e-6,
            "{what}: the record: {got} vs {want}"
        );
        no_findings(&whole, &what);
    }
}

/// The record's last two arcs (PF3147): the tight bend starts the path and the next arc
/// carries its end section on. That arc's tube meets the bend's near side along the end
/// section's arc outside the axis and holds its far side (the lens past the axis, turned onto
/// the arc's side), touching it along the lens's arc; before, the far side's union refused
/// (`SsiPair { Torus, Procedural }` Unresolved, or with the disc's seam up the path's plane
/// normal, the section circle against the far side undecided at the bend's axis). Under
/// Prove and Defer, with the profile's `x` in the path's plane and along `+z`: the volume is
/// `1.2322381` (a slice integration, as for the record, converging to `2e-7`) to `1e-6`, Full
/// clean, nothing undecided.
#[test]
fn a_tight_bend_starting_the_path_then_a_tangent_arc_sweep_the_swept_disc() {
    let pieces = route(8, 10);
    let flat = start_plane(&pieces);
    let up = Frame::new(flat.origin(), flat.z().as_vec(), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    for (plane, seam) in [(flat, "x in the path's plane"), (up, "x along +z")] {
        for proofs in [Proofs::Prove, Proofs::Defer] {
            let what = format!("{seam}, {proofs:?}");
            let b = swept_on(&pieces, &plane, proofs);
            let got = volume(&b);
            assert!((got - 1.232_238_1).abs() <= 1e-6, "{what}: {got}");
            assert_eq!(no_findings(&b, &what), 0, "{what}");
        }
    }
}

/// A disc along a line, a quarter of radius 3, a line, a quarter of radius 2 turning back and
/// a line, each piece tangent to the one before: no corner, every section clear of every
/// arc's axis, so the tube is Pappus's, `pi L`, one wall per piece, Full clean.
#[test]
fn a_disc_along_tangent_lines_and_arcs_is_pappus() {
    let pieces = [
        Piece::Line {
            from: p3(0.0, 0.0, 0.0),
            to: p3(10.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p3(10.0, 3.0, 0.0),
            axis: z_axis(1.0),
            start: p3(10.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(13.0, 3.0, 0.0),
            to: p3(13.0, 8.0, 0.0),
        },
        Piece::Arc {
            centre: p3(15.0, 8.0, 0.0),
            axis: z_axis(-1.0),
            start: p3(13.0, 8.0, 0.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(15.0, 10.0, 0.0),
            to: p3(19.0, 10.0, 0.0),
        },
    ];
    let path = Path::new(&pieces, doc().resolution()).unwrap();
    assert_eq!(path.corners().count(), 0);
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let made = sweep(
        &disc(),
        &plane,
        &path,
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(made.faces.walls.len(), 5);
    let want = PI * (19.0 + 2.5 * PI);
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert_eq!(no_findings(&made.body, "tangent chain"), 0);
}

/// [`a_disc_along_tangent_lines_and_arcs_is_pappus`]'s first three pieces, then a real corner:
/// a line leaving at 60 degrees. The corner is still one (the tangent joints beside it are
/// not): its mitre cuts the disc's tube in an ellipse of semi-axes `1 / cos 30` and 1, and
/// the volume is still `pi L`.
#[test]
fn a_real_corner_after_tangent_arcs_is_still_mitred() {
    let (c, s) = (fmath::cos(PI / 3.0), fmath::sin(PI / 3.0));
    let pieces = [
        Piece::Line {
            from: p3(0.0, 0.0, 0.0),
            to: p3(10.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p3(10.0, 3.0, 0.0),
            axis: z_axis(1.0),
            start: p3(10.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(13.0, 3.0, 0.0),
            to: p3(13.0, 8.0, 0.0),
        },
        // up +y, then 60 degrees to the left
        Piece::Line {
            from: p3(13.0, 8.0, 0.0),
            to: p3(13.0 - 6.0 * s, 8.0 + 6.0 * c, 0.0),
        },
    ];
    let path = Path::new(&pieces, doc().resolution()).unwrap();
    assert_eq!(path.corners().count(), 1);
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let made = sweep(
        &disc(),
        &plane,
        &path,
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(made.faces.walls.len(), 4);
    let ellipses: Vec<[f64; 2]> = made
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Ellipse(c),
                ..
            } => {
                let (x, y) = (c.semi_x().mm(), c.semi_y().mm());
                Some([x.max(y), x.min(y)])
            }
            _ => None,
        })
        .collect();
    assert_eq!(ellipses.len(), 1, "{ellipses:?}");
    let want = 1.0 / fmath::cos(PI / 6.0);
    assert!(
        (ellipses[0][0] - want).abs() < 1e-9 && (ellipses[0][1] - 1.0).abs() < 1e-9,
        "{ellipses:?}"
    );
    let want = PI * (10.0 + 1.5 * PI + 5.0 + 6.0);
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert_eq!(no_findings(&made.body, "corner"), 0);
}
