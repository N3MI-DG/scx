// Written for solidcorex. Apache-2.0.
//! Row `PF6138`: a too-large refusal names the bound itself where the bound builds.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Brep;

use crate::sc::{block, cut, edges_at, round, vol};

/// Brett's `cylinder_out_of_nowhere` block: 100 x 40 x 40, less a notch y 0..10, z 20..40
/// along its whole length, leaving a lip y 0..10, z 0..20 at the front.
fn lip_block() -> Brep {
    cut(
        &block([0.0; 3], [100.0, 40.0, 40.0]),
        &block([-1.0, -1.0, 20.0], [102.0, 11.0, 21.0]),
    )
}

#[test]
fn probe_lip_fit() {
    let b = lip_block();
    let lip = edges_at(&b, &[[50.0, 0.0, 0.0], [50.0, 0.0, 20.0]]);
    for r in [10.001, 10.5] {
        match round(&b, &lip, r) {
            Ok(x) => eprintln!("PROBE {r}: built {}", vol(&x)),
            Err(e) => eprintln!("PROBE {r}: {e:?}"),
        }
    }
    for r in [10.0, 9.99] {
        match round(&b, &lip, r) {
            Ok(x) => eprintln!("PROBE {r}: built {}", vol(&x)),
            Err(e) => eprintln!("PROBE {r}: {e:?}"),
        }
    }
}
