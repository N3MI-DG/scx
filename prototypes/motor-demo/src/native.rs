// Written for solidcorex. Apache-2.0.
//! Direct queries against the imported motor in the stock's coordinate frame.
use crate::mount::{self, Y};
use scx_field::{Aabb, Error, Field};
use scx_hybrid::{Solid, native::BrepSolid};

// Entity 26 is scoped to the immutable STEP snapshot verified by run.sh.
pub(super) const CASE: u64 = 26;

pub fn check(source: BrepSolid, preview: &dyn Field, radius: f64, gap: f64) -> Result<(), Error> {
    let mut refs = mount::holes()?;
    let motor = refs.insert_brep(CASE, 1, source)?;
    // The 1 mm diameter shaft at Y=10 lies beyond the analytic case proxy.
    // These points exercise the imported shaft on both sides of its skin.
    let exact = motor.bind(&refs)?;
    for z in [-0.25, -0.75] {
        let d = exact.sample([0., 10., z])?;
        assert!((d - (z.abs() - 0.5)).abs() < 1e-7);
    }
    let stock = Solid::from_graph(mount::drilled_stock(None)?)?;
    let direct = stock.difference(motor.offset_in(&refs, gap)?)?;
    std::fs::write("target/native-saddle.field", direct.graph().to_bytes()?).unwrap();
    let reopened = Solid::reopen(&std::fs::read("target/native-saddle.field").unwrap())?;
    assert_eq!(direct, reopened);
    assert_eq!(reopened.clearance_lower_bound(&refs, CASE, 1)?, Some(gap));
    assert!(matches!(
        reopened.bind(&mount::holes()?),
        Err(Error::Missing)
    ));
    let field = reopened.bind(&refs)?;
    let original = refs.brep(CASE, 1)?;
    assert_eq!(mount::check_samples(original, preview, radius, gap)?, 45);

    // Independently known nominal case radius, without the preview proxy.
    let r = 4.25 + gap;
    let crossing = Aabb {
        min: [-0.1, Y - 0.1, -r - 0.1],
        max: [0.1, Y + 0.1, -r + 0.1],
    };
    let range = field.bounds(crossing)?;
    for offset in [-0.1, 0., 0.1] {
        let v = field.sample([0., Y, -r - offset])?;
        assert!((v + offset).abs() < 1e-7 && range.lo <= v && v <= range.hi);
    }
    // Stock retained below the case, stock exterior, and a screw opening.
    let retained = Aabb {
        min: [-0.1, Y - 0.1, -6.1],
        max: [0.1, Y + 0.1, -5.9],
    };
    let inside = field.bounds(retained)?;
    assert!(inside.hi < 0. && field.sample([0., Y, -6.])? < 0.);
    assert!(field.sample([0., Y, -7.])? > 0.);
    assert!(field.sample([7., Y, -3.])? > 0.);

    // Simulate re-import at a new revision. Existing bytes must not silently
    // pick up a new binding even if the snapshot is geometrically identical.
    let replacement = BrepSolid::new(original.body().clone(), 1_000_000)?;
    let new_motor = refs.insert_brep(CASE, 2, replacement)?;
    assert!(matches!(refs.brep(CASE, 1), Err(Error::Missing)));
    assert_eq!(
        reopened.bind(&refs).and_then(|f| f.sample([0., Y, -r])),
        Err(Error::Missing)
    );
    assert_eq!(
        reopened.bind(&refs).and_then(|f| f.bounds(crossing)),
        Err(Error::Missing)
    );
    let stock = Solid::from_graph(mount::drilled_stock(None)?)?;
    let updated = stock.difference(new_motor.offset_in(&refs, gap + 0.1)?)?;
    assert!((updated.bind(&refs)?.sample([0., Y, -r])? - 0.1).abs() < 1e-7);
    Ok(())
}
