# scx-hybrid

Bind a graph's external ID and revision to a closed solid. The registry owns an immutable snapshot. Supply geometry in local millimetres and place it with a graph rigid node. Replace the registration with a strictly increasing revision whenever the geometry, tolerance, unit conversion or clearance changes. The registry rejects stale revisions and holds no cross-revision distance cache.

## Native queries

Pass the validated finished body from the modeller or STEP reader to `native::BrepSolid::new`. The STEP reader belongs higher in the workspace layers. Resolve assembly placement and units before querying. The adapter rechecks orientation when the source skipped it and rejects sheets, wires, unbounded bodies and faces that do not separate solid from void. The caller must establish geometric validity including absence of self-intersections.

- `body()` retains the original B-rep topology. `closest()` reports a boundary witness and its entity. An inexact witness gives an upper estimate only. Multiple points can minimize distance, so a selected witness does not guarantee a unique gradient.
- `signed_distance()` requires a global numerical minimum and an unambiguous region. A point in the coincidence band with nonzero distance returns `Unknown`. For a capped cylinder, a surface foot beyond the wall's full axial extent excludes any interior wall minimum. The already searched trim edges suffice there. Other unresolved curved faces still return `Unknown`.
- `distance_range()` uses the accuracy-expanded B-rep box independently of point queries. Each supporting halfspace bounds signed distance below. The farthest box separation bounds it above. Directed interval arithmetic permits exterior pruning even if inversion fails. Bounds can straddle zero throughout a cavity or the interior. No numerical closest point is used as a certificate.

Positive clearance expands the keep-out. `Registry::inside_keepout` uses only conservative intervals. Contact or overlapping error bands produce `Unknown`. Positive values at a few sample points cannot establish global clearance.

## Checks

Run `cargo test -p scx-hybrid` and `cargo xtask layers`. The native cylinder tests check rotated placement, revision replacement, clearance, upper estimates, cancellation and box enclosures. The inscribed-prism test compares a native cylinder with a 16-sided approximation at a facet midpoint and propagates the sagitta. It covers that measurement only.
