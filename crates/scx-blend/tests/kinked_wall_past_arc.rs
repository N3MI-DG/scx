// Written for solidcorex. Apache-2.0.
//! Row PF4046 (found by the arc-cap review): a round on the top edge of a concave quarter arc
//! whose ends are both tangent to the walls they meet, with the wall past one end kinked. An
//! L plate `0 <= z <= 2` has the arc about `(20, 20)` of radius 10 from `J1 = (20, 10)` to
//! `J2 = (10, 20)`; the wall past `J2` runs straight on along `x = 10`, and the wall past `J1`
//! runs from `J1` to `(40, 10 + 20 tan eps)`, turned by `eps` off the arc's tangent there.
//!
//! The round runs on past `J2` (the rolling ball's run-on, the faces past the end tangent).
//! Past `J1` it runs on where the kink leaves no more than the zone (`1e-5`, the pin's
//! `zone_tol3d`) across the run-on (row PF4137): a wall turned into the part (`eps < 0`)
//! leaves nothing, one turned out of it (`eps > 0`) leaves a fin of the plate inside the
//! arc's circle `5 eps^2` deep (the arc's radius over two, times `eps^2`), so the round runs
//! on up to `eps = 1.41e-3` (`sqrt(2e-6)`), the fin above the ball's foot going with the
//! run-on, and past that is cut square at `J1`, its cap on the section there keeping the
//! fin. Material that thin is one place with the arc's face continued (12-10 (a)): the
//! run-on's cut closes across it onto the ball's foot at `J1`, and the fin it takes off is
//! named, a [`Removal::Opened`] record on the result and a `FeatureRemoved` warning on the
//! wall (row PF4136). (The pin reads the zone too; its run-on's trim refuses, `TrimLeaks`,
//! from `eps = 1e-4` at `r = 0.3` and `1e-5` at `r = 1` until it cuts at `J1` from `3e-3`.)
//! Each case is built in the world frame and in a far, tilted one.
//!
//! Truth: about the arc's centre, the ball's corner section at distance `d` from the arc's
//! circle stands `h(d) = r - sqrt(2 r d - d^2)` tall, so the quarter takes away `pi / 2` times
//! the integral of `h(d) (10 + d)` over `0 <= d <= r`. A run-on takes away that section,
//! turned on past the end, wherever it is in the plate: at polar angle `a` past `J1` the
//! kinked wall stands at `10 cos(eps) / cos(a - eps) - 10` past the circle, up to where the
//! section leaves the wall, `a = eps + acos(10 cos(eps) / (10 + r))`. Both by Gauss-Legendre
//! over panels split where the wall crosses the circle (`a = 2 eps`) and the section's
//! foot. Where the pin builds these cases it takes away the same volumes; it refuses the
//! fins above and, at `eps = -5e-2`, the run-on (`ContinuesInto`, `NoRoom`), where scx
//! builds the truth.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The arc's radius.
const RC: f64 = 10.0;
/// The plate's height.
const TOP: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The frames each case is built in: the world's, and one far off and tilted.
fn frames() -> [Frame; 2] {
    let far = Frame::new(
        Point3::new(1e3, -2e3, 5e2),
        Vec3::new(0.3, -0.5, 1.0),
        Vec3::new(1.0, 0.4, 0.0),
    )
    .unwrap();
    [Frame::WORLD, far]
}

/// The plate in `f`, its wall past `J1` kinked by `eps`.
fn plate(f: &Frame, eps: f64) -> Brep {
    let doc = Document::default();
    let y1 = 10.0 + 20.0 * fmath::tan(eps);
    let outline = vec![
        Segment::line(p2(0.0, 0.0), p2(40.0, 0.0)),
        Segment::line(p2(40.0, 0.0), p2(40.0, y1)),
        Segment::line(p2(40.0, y1), p2(20.0, 10.0)),
        Segment::Arc {
            centre: p2(20.0, 20.0),
            start: p2(20.0, 10.0),
            end: p2(10.0, 20.0),
            sense: Sense::Reversed,
        },
        Segment::line(p2(10.0, 20.0), p2(10.0, 40.0)),
        Segment::line(p2(10.0, 40.0), p2(0.0, 40.0)),
        Segment::line(p2(0.0, 40.0), p2(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, f, Span::new(mm(0.0), mm(TOP)), &doc)
        .unwrap()
        .body
}

/// The arc's top edge, the plate in `f`.
fn arc_top(b: &Brep, f: &Frame) -> EdgeId {
    let h = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
    let at = f.to_world(Point3::new(20.0 - h, 20.0 - h, TOP));
    let gap = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=256).fold(f64::INFINITY, |least, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 256.0;
            least.min((curve.point(t) - at).length())
        })
    };
    let (e, d) = b
        .edges()
        .map(|e| (e.id(), gap(&e)))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap();
    assert!(d < 1e-3, "no edge near {at:?}: {d}");
    e
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Gauss-Legendre nodes and weights of order 20 on `[-1, 1]`, by Newton on the Legendre
/// recurrence.
fn gauss() -> Vec<(f64, f64)> {
    const N: usize = 20;
    (0..N)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (N as f64 + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=N {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = N as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The integral of `f` over `[lo, hi]` in `n` equal panels.
fn integral(g: &[(f64, f64)], f: &dyn Fn(f64) -> f64, lo: f64, hi: f64, n: u32) -> f64 {
    let w = (hi - lo) / f64::from(n);
    (0..n)
        .map(|k| {
            let a = lo + w * f64::from(k);
            g.iter()
                .map(|&(x, wt)| wt * f(a + 0.5 * w * (x + 1.0)))
                .sum::<f64>()
                * 0.5
                * w
        })
        .sum()
}

/// The section's area moment `integral of h(d) (RC + d)` over `lo <= d <= r`, on `d = r (1 -
/// cos t)`, which takes the square root's end away.
fn band(g: &[(f64, f64)], r: f64, lo: f64) -> f64 {
    if lo >= r {
        return 0.0;
    }
    let t0 = fmath::acos((1.0 - lo / r).clamp(-1.0, 1.0));
    let f = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let d = r * (1.0 - c);
        (r - r * s) * (RC + d) * r * s
    };
    integral(g, &f, t0, core::f64::consts::FRAC_PI_2, 4)
}

/// What the round on the arc alone takes away.
fn quarter(g: &[(f64, f64)], r: f64) -> f64 {
    core::f64::consts::FRAC_PI_2 * band(g, r, 0.0)
}

/// What the run-on past an end takes away, the wall there kinked by `eps`.
fn past(g: &[(f64, f64)], r: f64, eps: f64) -> f64 {
    let wall = |a: f64| (RC * fmath::cos(eps) / fmath::cos(a - eps) - RC).max(0.0);
    let end = eps + fmath::acos(RC * fmath::cos(eps) / (RC + r));
    let mut cuts = vec![0.0, end];
    if eps > 0.0 && 2.0 * eps < end {
        cuts.insert(1, 2.0 * eps);
    }
    cuts.iter()
        .zip(cuts.iter().skip(1))
        .map(|(&lo, &hi)| integral(g, &|a| band(g, r, wall(a)), lo, hi, 16))
        .sum()
}

/// The fin a wall turned out of the part by `eps` leaves inside the arc's circle past `J1`,
/// in plan: the polar area between the circle and the wall, up to where it crosses the circle
/// again (`a = 2 eps`).
fn fin(g: &[(f64, f64)], eps: f64) -> f64 {
    if eps <= 0.0 {
        return 0.0;
    }
    let f = |a: f64| {
        let w = RC * fmath::cos(eps) / fmath::cos(a - eps);
        0.5 * (RC * RC - w * w)
    };
    integral(g, &f, 0.0, 2.0 * eps, 4)
}

/// What a round makes: the volume it takes away, the faces it adds, and the fins it names
/// as removed (each warning's face and the bound of its record).
struct Rounded {
    taken: f64,
    faces: i64,
    fins: Vec<(Entity, f64)>,
}

/// The round of radius `r` on the plate in `f` kinked by `eps`: built Full-clean.
fn rounded(f: &Frame, eps: f64, r: f64) -> Rounded {
    let b = plate(f, eps);
    let ask = BlendAsk {
        edges: vec![arc_top(&b, f)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&b, &[ask], &mut cx).unwrap_or_else(|e| panic!("eps {eps} r {r}: {e:?}"));
    let body = &out.done.body;
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "eps {eps} r {r}: {:?}", report.list);
    let named: Vec<Entity> = out
        .done
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .inspect(|w| {
            assert_eq!(
                w.kind,
                WarningKind::FeatureRemoved {
                    how: Removal::Opened
                },
                "eps {eps} r {r}"
            );
        })
        .map(|w| w.entity)
        .collect();
    let records = body.removed();
    assert_eq!(named.len(), records.len(), "eps {eps} r {r}: {records:?}");
    let fins = named
        .into_iter()
        .zip(records)
        .map(|(e, rec)| {
            assert_eq!(rec.how, Removal::Opened, "eps {eps} r {r}");
            assert!(
                (rec.bound - rec.area * 1e-5).abs() <= 1e-12 * rec.bound,
                "eps {eps} r {r}: {rec:?}"
            );
            (e, rec.bound)
        })
        .collect();
    Rounded {
        taken: vol(&b) - vol(body),
        faces: body.faces().count() as i64 - b.faces().count() as i64,
        fins,
    }
}

/// The face of the plate in `f` that is the wall past `J1` kinked by `eps`.
fn wall(f: &Frame, eps: f64) -> Entity {
    let b = plate(f, eps);
    let on = [
        f.to_world(Point3::new(20.0, 10.0, 0.0)),
        f.to_world(Point3::new(40.0, 10.0 + 20.0 * fmath::tan(eps), TOP)),
    ];
    let face = b
        .faces()
        .find(|x| {
            let Surface::Plane(p) = x.surface() else {
                return false;
            };
            let n: Vec3 = p.frame().z().into();
            on.iter()
                .all(|&q| (q - p.frame().origin()).dot(n).abs() <= 1e-9)
        })
        .unwrap();
    Entity::Face(face.id())
}

/// Each `eps` at each radius of `radii`, in each frame: run on past `J1` (`run_on`) or cut
/// there. A run-on matches its truth to `1e-10` of it, or within the bound its record of the
/// fin it takes off gives (its cut closes across the fin, one place with the arc's face
/// continued: the fin's sliver under that close is the most it leaves), and names the fin
/// where the wall is turned out of the part; a cut matches its truth to `1e-10` and names
/// nothing.
///
/// At `eps = 1e-6` the fin is `5e-12` deep: in the far frame that is the rounding of the
/// wall's place there, and it is not named.
fn holds(cases: &[(f64, &[f64], bool)], frames: &[Frame]) {
    let g = gauss();
    for (k, f) in frames.iter().enumerate() {
        for &(eps, radii, run_on) in cases {
            for &r in radii {
                let (q, p0) = (quarter(&g, r), past(&g, r, 0.0));
                let got = rounded(f, eps, r);
                let (want, more) = if run_on {
                    (q + p0 + past(&g, r, eps) + r * fin(&g, eps), 1)
                } else {
                    (q + p0, 2)
                };
                let bound: f64 = got.fins.iter().map(|x| x.1).sum();
                assert!(
                    (got.taken - want).abs() <= 1e-10 * want + bound,
                    "eps {eps} r {r} {f:?}: took {}, truth {want}, bound {bound}",
                    got.taken
                );
                assert_eq!(got.faces, more, "eps {eps} r {r} {f:?}");
                let named: Vec<Entity> = got.fins.iter().map(|x| x.0).collect();
                let fin = run_on && eps > 0.0 && (k == 0 || eps >= 1e-5);
                let want_named = if fin { vec![wall(f, eps)] } else { vec![] };
                assert_eq!(named, want_named, "eps {eps} r {r} {f:?}");
            }
        }
    }
}

/// Both radii.
const BOTH: &[f64] = &[0.3, 1.0];

/// The truths match the pin's answers on the straight wall and the cut (9 digits shown).
#[test]
fn the_truths_hold_the_pin_s_answers() {
    let g = gauss();
    for (r, both, cut) in [
        (0.3, 0.345_983_045_1, 0.325_701_123_3),
        (1.0, 4.279_354_857_8, 3.862_804_506_6),
    ] {
        let (q, p0) = (quarter(&g, r), past(&g, r, 0.0));
        assert!((q + 2.0 * p0 - both).abs() < 1e-9, "{r}: {}", q + 2.0 * p0);
        assert!((q + p0 - cut).abs() < 1e-9, "{r}: {}", q + p0);
    }
}

/// A wall turned into the part leaves nothing across the run-on, which takes away the section
/// wherever it is in the plate. The run-on's cut of the other kinks is not yet Full-clean:
/// at `r = 0.3` from `eps = -1e-5` to `-1e-2` the intersector's fallback cubic turns more
/// than a degree at its knots where the cut bends beside `J1` (row PF4051), and at `r = 1`,
/// `eps = -1e-5` and `-1e-4`, that bend's radius `r |eps|` is below the curve check's
/// tolerance (row PF4052).
#[test]
fn a_wall_kinked_in_runs_on() {
    let world = [Frame::WORLD];
    holds(
        &[
            (-1e-6, BOTH, true),
            (-4e-4, &[1.0], true),
            (-1e-3, &[1.0], true),
            (-3e-3, BOTH, true),
            (-1e-2, &[1.0], true),
            (-5e-2, BOTH, true),
        ],
        &world,
    );
    // in the far frame the same cuts are not Full-clean, and at `r = 0.3` from `eps = -1e-5`
    // to `-4e-4` and at `r = 1` at `-4e-4` too (a trim's corner past the curve check's
    // tolerance, as at `r = 1`'s in the world frame, row PF4052); each takes away its truth
    let far = [frames()[1]];
    holds(
        &[
            (-1e-6, BOTH, true),
            (-1e-3, BOTH, true),
            (-3e-3, &[1.0], true),
            (-1e-2, &[1.0], true),
            (-5e-2, BOTH, true),
        ],
        &far,
    );
}

/// A wall turned out of the part runs on while the fin it leaves is within the zone, and is
/// cut square at `J1` past that: the step from the run-on to the cut is at `eps = 1.41e-3`
/// (row PF4137; at half the accuracy, `7.07e-4`, before). The run-on names the fin it takes
/// off (row PF4136).
#[test]
fn a_wall_kinked_out_runs_on_within_the_zone_and_is_cut_past_it() {
    holds(
        &[
            (1e-6, BOTH, true),
            (1e-5, BOTH, true),
            (1e-4, BOTH, true),
            (4e-4, BOTH, true),
            (7e-4, BOTH, true),
            (7.07e-4, BOTH, true),
            (7.15e-4, BOTH, true),
            (1e-3, BOTH, true),
            (1.2e-3, BOTH, true),
            (1.41e-3, BOTH, true),
            (1.42e-3, BOTH, false),
            (3e-3, BOTH, false),
            (5e-2, BOTH, false),
        ],
        &frames(),
    );
}
