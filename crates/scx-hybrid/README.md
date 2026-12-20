# scx-hybrid

This standalone prototype for SCX #171 binds a graph's stable external ID and revision to a closed solid. The host owns geometry and unit conversion. Query in local millimetres and apply assembly transforms with a field graph rigid node. Replace registrations with strictly increasing revisions whenever the geometry, tolerance, units or clearance changes.

The analytic cylinder is a reference backend. The native::BrepSolid adapter supports signed point queries on validated closed SCX solids. It returns uncertainty for ambiguous witnesses and does not yet implement cell bounds. For signed distance, find the nearest point on the trimmed solid boundary and classify against the closed solid. Open sheets, unverified orientation and ambiguous containment must never silently classify as empty. Approximate sources can implement distance_range with a conservative error interval and return Unknown for exact point queries.

A positive clearance expands the keep-out. Registry::inside_keepout uses a conservative query at the requested point, returning Unknown for exact contact or ambiguous signs. The field value alone is a numerical estimate. A negative value at one point demonstrates an intrusion, while sparse positive samples cannot establish global clearance.

Run `cargo test -p scx-hybrid`. The prism regression compares an analytic cylinder with a 16-sided inscribed prism at one facet midpoint. This checks a geometric error bound at that point and does not implement a general triangle mesh distance query.
