// Written for solidcorex. Apache-2.0.
//! Row PF6291 (t2's review 1221zzRU): a section's short charge (its trace or its Sample
//! refit running out of budget) is the replacement's exhaustion. It is not a refusal for the
//! turned-seam retry ([`seams_turned_clear`]) to try again on a fresh budget, and a retry
//! already running passes it on instead of the first refusal.
//!
//! [`enter`] is the test's hook at the start of each run of [`replace_core`]: it counts the
//! runs, and in a run the test names it charges that run's budget past its limit and returns
//! the section's error [`section_error`] makes of it, as [`Work::traced`] does for a refit
//! that runs out (no replacement fixture reaches the refit with a limit that can be cut
//! short in one place; the injection is at the same boundary).

use super::*;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Document, FaceId};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Cylinder;
use std::sync::Mutex;

/// The call (its stop, by address) whose runs of [`replace_core`] are counted, the run
/// (counted from 1) whose section fails and how, and the runs made so far: one call's own,
/// so the tests running beside it read as they are.
static ARMED: Mutex<Option<Armed>> = Mutex::new(None);

#[derive(Clone, Copy, Debug)]
struct Armed {
    stop: usize,
    forced: Option<(u32, Forced)>,
    runs: u32,
}

/// How the forced run's section fails.
#[derive(Clone, Copy, Debug)]
enum Forced {
    /// A short charge: the budget runs out.
    Short,
    /// A geometric refusal: a span not certified.
    Uncertified,
}

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop) as usize
}

/// The hook at the start of each run of [`replace_core`].
pub(super) fn enter(body: &Brep, budget: &mut Budget, stop: &Stop) -> Option<LocalError> {
    let how = {
        let mut armed = ARMED.lock().ok()?;
        let a = armed.as_mut().filter(|a| a.stop == key(stop))?;
        a.runs += 1;
        match a.forced {
            Some((n, how)) if n == a.runs => how,
            _ => return None,
        }
    };
    let edge = body.edges().next()?;
    let cause = match how {
        Forced::Short => {
            SsiError::Budget(budget.charge(budget.remaining().saturating_add(1)).err()?)
        }
        Forced::Uncertified => SsiError::Uncertified {
            at: body.vertex(edge.ends()[0])?.point(),
        },
    };
    Some(section_error(edge.id(), cause))
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A cylinder of radius `r`, `h` high on `z0` about +Z, centred at `c`, its seam at x.
fn cylinder(c: [f64; 2], z0: f64, r: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &f,
        mm(r),
        mm(h),
        &mut scx_brep::op::PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The PF610 fixture (`tests/replace.rs`): the cylinder r 10, 50 high, notched 9 degrees from
/// its seam by a cylinder r 1.2 through the rim, and every wall offset in by 1 (r 10 to 9,
/// the notch's r 1.2 to 2.2). Its first run is refused at the passed seam and the turned-seam
/// retry builds it.
fn notched_and_offset() -> (Brep, Vec<(FaceId, Surface)>) {
    let a = 9.0_f64.to_radians();
    let notch = cylinder(
        [10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a)],
        40.0,
        1.2,
        10.0,
    );
    let d = Document::default();
    let body = scx_boolean::boolean(
        &cylinder([0.0; 2], 0.0, 10.0, 50.0),
        &notch,
        scx_boolean::BooleanOp::Subtract,
        &mut scx_brep::op::PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let mut with = Vec::new();
    for f in body.faces() {
        if let Surface::Cylinder(c) = f.surface() {
            let to = if (c.radius().mm() - 10.0).abs() < 1e-9 {
                9.0
            } else {
                2.2
            };
            with.push((
                f.id(),
                Surface::Cylinder(Cylinder::new(*c.frame(), mm(to), Sense::Forward).unwrap()),
            ));
        }
    }
    (body, with)
}

/// The replacement with `forced` set, and the runs of [`replace_core`] it made.
fn run(
    body: &Brep,
    with: &[(FaceId, Surface)],
    forced: Option<(u32, Forced)>,
) -> (Result<Done<Replaced>, LocalError>, u32) {
    let d = Document::default();
    // a limit well past the work, so a run's budget can be charged past it
    let settings = Settings::new().with_budget(1 << 40);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    *ARMED.lock().unwrap() = Some(Armed {
        stop: key(&stop),
        forced,
        runs: 0,
    });
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = replace_faces(body, with, &mut cx);
    let armed = ARMED.lock().unwrap().take().unwrap();
    (made, armed.runs)
}

/// A short charge in the first run is the call's exhaustion at once: no second run on a
/// fresh budget. One in the turned-seam retry's run is exhaustion too, not the first run's
/// refusal. A section refused for its geometry is still retried, and builds as before.
#[test]
fn a_short_section_charge_is_exhausted_and_never_tried_again() {
    let (body, with) = notched_and_offset();
    let (built, runs) = run(&body, &with, None);
    built.unwrap_or_else(|e| panic!("the notch at 9 degrees: {e:?}"));
    assert!(runs >= 2, "the seam's retry ran: {runs} runs");

    let (first, one) = run(&body, &with, Some((1, Forced::Short)));
    let e = first.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert_eq!(one, 1, "no second attempt");

    let (last, all) = run(&body, &with, Some((runs, Forced::Short)));
    let e = last.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert_eq!(all, runs);

    let (refused, again) = run(&body, &with, Some((1, Forced::Uncertified)));
    refused.unwrap_or_else(|e| panic!("an uncertified first section, retried: {e:?}"));
    assert_eq!(again, runs);
}

/// [`section_error`]: a stop is a stop, a spent budget exhaustion, a geometric refusal the
/// section's own cause, unsupported.
#[test]
fn a_section_error_keeps_a_stop_and_a_spent_budget() {
    let (body, _) = notched_and_offset();
    let e = body.edges().next().unwrap().id();
    let mut budget = Budget::new(3);
    let x = budget.charge(4).unwrap_err();
    assert_eq!(section_error(e, SsiError::Stopped), LocalError::Stopped);
    let spent = section_error(e, SsiError::Budget(x));
    assert_eq!(spent.kind(), ErrorKind::Exhausted, "{spent:?}");
    assert!(spent.spent());
    let at = Point3::new(0.0, 0.0, 0.0);
    let refused = section_error(e, SsiError::Uncertified { at });
    assert!(
        matches!(
            &refused,
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
                cause: SsiError::Uncertified { .. },
                ..
            }))
        ),
        "{refused:?}"
    );
    assert!(!refused.spent());
}
