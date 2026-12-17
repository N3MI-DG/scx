The side a kept piece of a surface's extension lies on against a cut edge where the extension
stops at a body (`scx_boolean::stop::stop_extension`; the pin's ops `stop::stop_extension` through
`runs_away` and `cut_feet`), for an extension whose generators do not run one way (a law strip
off a turning edge, `scx_surfacing::law::law_up_to_body`): with no single direction to prove a
side against, each cut edge bounding a kept piece is looked at only at the pin's seven
fractions of its interval (`SIDE_SAMPLES`), where the direction into the piece square to the
edge must not lead away from the original surface's nearest point by more than `ON_PAST`.
Between the samples nothing is checked: a piece that runs on past the side of the body over a
short stretch of a cut edge is not found. Owed: a bound over the whole edge (as `stop_at_bodies`'s
`side` proves one against a direction), for instance an interval enclosure of the direction
into the piece against the direction away from an enclosure of the original's nearest points.
Extensions whose generators run one way keep `stop_at_bodies`'s proved test and owe nothing.

The same samples pick the faces an extension meets first (`scx_boolean::stop::faces_met_first`,
the pin's ops `stop::faces_met_first` through `facing_back`; SolidCraft extends up to a body
smaller than the extension by those faces' surfaces): a cut edge counts where the direction into
a kept piece leads back toward the original surface by more than `ON_PAST` at one of the seven
samples. A cut edge that faces back only between samples is not found, so its face is not
offered. The same bound over the whole edge discharges both.
