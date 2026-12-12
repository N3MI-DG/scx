# 105: Sample sites: one branch point, sampled marks recorded when the sampled code runs

Status: design, revision 2 (12-06 row date). Written 12-12 by sample-sites-design-1, reviewed
the same day by sites-review-1 (ADOPT WITH CHANGES, R1-R13), and revised 12-12 by
sample-sites-design-2 to take every R item, as the coordinator's ruling "research 105 adopted
with sites-review-1 R1-R13" and the owner's 12-12 ruling on exporting sampled results ask. No
kernel code. Trust: scx READ at main c51d865064 (scx-num `cert.rs` and `cert/owed.rs`, scx-brep
`op.rs` (`Cx`, `Scratch`, `Owing`, `settle`, `deferred`) and `brep.rs` (`Brep::owe`), the landed
Defer sites in scx-blend `geom.rs` (`closing_net`), scx-surface `fit_pcurve.rs` (`EdgeGap`) and
`procedural/offset.rs`, scx-ssi `march.rs`, `march/certify.rs` and `pieces.rs`, scx-offset
`meets.rs` and `join.rs`, scx-nurbs `fit/within.rs`, scx-bodyq `classify.rs`, scx-check
`findings.rs`, draft `transform.rs`, scx-cadir `write.rs`, scx-step `write.rs`, xtask
`ledger.rs`), re-read for the export parts at main f9c95e2e60. The PF3300 work in progress
(`Proofs::Sample`, `defers()`, `samples()`; seen in its worktree, not merged), research 104,
proof-later-design-1 and -review-1 (coordinator notes), rows PF2486, PF3300-PF3312, PF3462 and
PF3474-PF3476. The review's leak snippets compiled as a standalone rustc experiment (its §1);
nothing else was built or measured. Design JUDGED.

## Plain words

Some places in the kernel have two ways to get an answer: a slower one that proves it, and the
pin's faster one that only checks samples. The owner asked for two things: each such place
should have one plain switch between the two ways, and it should be hard to pass off a sampled
answer as a proved one.

- **One switch per place.** Each place is named once in one table. Its proved code and its
  sampled code sit side by side in one call, the fork, and that call is the only thing that
  picks between them. The sampled code needs a pass that only the fork hands out, so it cannot
  be run from anywhere else, and the compiler checks that.
- **The mark is made when the sampled code starts.** The first version marked a result as
  sampled when its answer was used. The review showed that sampled code can leave its trace in
  other ways: by changing things on the side, by refusing so the caller takes another route, or
  by having its answer thrown away. So now the mark is written the moment the sampled code
  starts. Any result it touched then says "sampled", whatever happened to the answer. This
  costs nothing when the kernel runs in proving mode, because the sampled code never starts.
- **The mark is not lost later.** Moving a body, running one operation inside another and
  helper functions all keep the mark. The places where it could slip are named, and each has a
  lint or a test.
- **Indicate, never reject.** A sampled answer is never refused, by any part of the kernel:
  checks, caches, export and later operations all take it and pass it on. What changes is that
  it carries its mark and a typed warning that names it sampled (which kinds, how many), so it
  can never be shown or reported as proved. This is the same rule as for any other result: if
  useful geometry can be made, it is made, with a warning rather than an error.
- **Proving mode now and later.** Proving mode is meant to be strict: what it returns is proved.
  For now some places have only the pin's sampled way and no proved way yet. There proving mode
  runs the sampled way and returns the result with the sampled warning, rather than refusing.
  Each such place carries one visible label in the table ("certified path pending"). When its
  proved way lands, the label is deleted and proving mode is strict there. A proving-mode result
  that went through a labelled place is never called proved.
- **Export.** A sampled body exports normally, as the owner asked. The export hands back a
  typed report of what in it is sampled (which kinds, how many), and the file itself says "not
  certified". A certified-only export is an extra option for callers who want one, not the only
  way.

## 0. What is asked

The owner, 12-12, on PF3310: a certified site may keep solidcore's sampled code as its Sample
branch where measured faster, "both the fast mode and the certified path. The code structure
should follow some design which clearly shows where these branches are, and the structure
should also try to make it difficult to accidentally call a sampled path's result certified."

The owner, 12-12, on export: "Make sure that we can still export sampled results, we should just
make sure to correctly indicate that the result is sampled when doing that; probably through a
returned warning indicator."

The owner, 12-12, clarifying both: "the structure I wanted was one where a sampled result
couldn't be passed off as proved, but that doesn't mean rejecting it, just indicating it. This
relates to our other rules around errors and warnings, where if we can produce useful geometry
still, warnings should be used rather than errors."

And on certified mode (replying to "certified-only is opt-in"): "This is what certified mode will
do in the future, but for now where some paths only have a sampled case, we've softened it."

PF3301 turns these into four requirements:

1. **One visible branch point per named site.** Not scattered `if cx.samples()` tests.
2. **It is hard to take a sampled result as certified.** Anything a sampled arm touched carries
   a recorded mark (`Basis::Decided` for a decision, `Basis::Deferred` for a bound). No reader
   can label or report it proved: every "is it proved" answer reads the mark.
3. **Indicate, never reject.** No consumer refuses a Decided, Sampled or Deferred result: ops,
   checks (`Findings`), the memo, export, F4's callers and everything else accept it, keep its
   `Basis`, and pass it on with a typed warning naming it sampled (site kinds and counts). A
   refusal happens only where no useful geometry can be produced, as for any other input. The
   types and lints of this note exist only to stop a sampled result being labelled proved; none
   of them blocks one. An explicit opt-in certified-only API (the `Proved`-witness export, §5.4)
   may exist as an extra option.
4. **Prove is strict by design, softened per site for now.** A Prove result is proved, except
   where a site has no certified path yet (the debt ports). There Prove runs the sampled path and
   returns the result with the typed sampled warning, never a refusal and never labelled proved.
   The softening is one visible per-site marker, the class `pending` ("certified path pending")
   in the `owed.rs` registry (§2.1). Deleting it when the certified path lands makes Prove
   strict at that site.

This note designs both, and how they are tested, how today's code migrates to them, how export
reports them, and how they compose with Defer (PF3300) and F4 (PF2486, PF3462). Words as in
proof-later-design-1: **A** = parity debt (`Basis::Sampled`, every mode), **B** = bound deferral
(`Basis::Deferred`, under Defer and Sample), **C** = sampled decision (`Basis::Decided`, under
Sample only).

## 1. The design in one page

- **A registry of sites.** Every B and C kind is a *site*, declared once in `cert/owed.rs` with a
  class. The table generates two closed enums, `BoundSite` and `DecisionSite`. A debt (A) kind
  has no site variant, so it cannot be forked; its class is `pending` ("certified path
  pending"), the one visible marker of Prove's present softening at that site (§2.3).
- **One fork per site.** The only way to run a non-Prove arm is a fork:
  `fork_decision(DecisionSite::X, ..)` or `fork_bound(BoundSite::X, ..)`, with the Prove arm and
  the sampled arm side by side in one call. The fork decides which arm runs from the mode and the
  site's class. Besides the fork, a site may have named *acceptance points* (`accepts`, §2.2), a
  reader that takes a recorded Deferred estimate under the mode. A lint holds each site to one
  fork plus its named acceptance points in library code (L1).
- **Note on run (R1).** The `Cx` fork wrapper writes the site's note (`Owing { Decided | Deferred,
  at: None }`) into the scratch and bumps the memo tag **before** it calls the sampled arm. Every
  result body of the op then carries the mark, whatever the arm's value, side effects or error
  did afterwards. Exits such as `settle` only *move* the note to the entity it belongs to.
- **Cx-less forks at the layer's entry (R2).** A layer with no `Cx` (scx-ssi, scx-surface,
  scx-nurbs) forks once at its public entry and passes the licence down as a capability
  parameter to where the code diverges. Its result is one `Decision<T>`, which the first `Cx`
  holder settles; settling notes the mark there. Dropping a marked `Decision` unsettled is
  caught by clippy and vet, never by a panic (§3.2.2).
- **A licence for sampled code.** The sampled arm gets a `Licence`, a token only a fork makes.
  The only constructor of a sampled value is `Licence::unproved`. Every function in a site's
  `mod sampled` takes `&Licence` (R4, lint L8), so no sampled helper can be called from a Prove
  arm. Mode literals (`Proofs::Sample`, `Proofs::Defer`) are not allowed in library code outside
  settings, `cert` and the op entry points (R5, lint L9).
- **Opaque results.** A fork returns `Decision<T>` or `Estimate<T>`, never a bare `T`:
  `Decision<T> { value: T, sampled: Option<Mark> }` with private fields (R11). The exits are
  `cx.settle`, `cx.settle_pending` + `cx.place`, `cx.settle_bound`, `cx.settle_err`,
  `Estimate::into_parts` (giving a `#[must_use]` `Stamp`, R9), and the query `.is_sampled()`.
  Every exit hands the value on; none withholds it.
- **Sampled refusals are marked (R3).** Cx forks are covered by note on run. A Cx-less layer's
  error enum gains `Sampled { site, inner: Box<Self> }`, which the fork wraps around a sampled
  `Err`; in-layer catch patterns then cannot take a sampled refusal for an ordinary one.
- **Marks survive.** `Basis::owes()` counts Decided (R6), so transforms and placement keep it.
  Decided notes go to the outermost op (R8), so an outer op's rebuild cannot drop an inner op's
  mark. Placement places Decided whatever the entity owes.
- **Consumers accept and warn (§5.0).** `Basis::Decided` joins on top. Every consumer takes a
  marked result, keeps its basis and carries a typed warning (`WarningKind::Decided`, `Deferred`,
  `Sampled`, with kinds and counts). Only "is it proved" answers change: `Findings::is_proved`
  and F4 say not proved; nothing refuses (§5).
- **Export with a typed warning (R13, the owner 12-12).** `scx_cadir::write` and
  `scx_step::write` write sampled, deferred and decided bodies. Each returns a `#[must_use]`
  `Written` whose `Provenance` counts what is not certified, taken only through `into_parts`, and
  the file carries a "not certified" marker. A `Proved<'_>` certified-only export is an extra
  option with F4 (§5.3).
- **Twin tests and counts.** Every site names a twin test that runs both arms (§6). The fast
  job counts Decided entities per kind and lists outcome differences against Prove.

What is compile-time, what is lint, what is vet and what is gate is in §4.

## 2. The registry

### 2.1 Where sites are declared

`cert/owed.rs` keeps one line per kind (union-merged). Every kind gains a class after its pin
method: `bound(..)` or `decision` for a B or C site, and `pending` for a debt (A) kind, whose
only path is the pin's sampled one ("certified path pending", the owner 12-12). `pending` is the
one visible marker of Prove's softening at that site (§2.3). PF3301 adds it to every existing A
line (a mechanical edit of about 108 lines; the macro refuses a line with no class, so a new
debt port must say `pending` out loud):

```text
    BlendNet = 176, "blend_net", "solidcore::blend::fillet_section::section::sampled_span_error", bound(in_place);
    PcurveEdgeGap = 179, "pcurve_edge_gap", "solidcore::topology::edgeuse::p3::sampled_trim_raise_distance", bound(in_place);
    FitWithin = 178, "fit_within", "solidcore::nurbs::b_spline_curve::p2::offset_curve_approximation", bound(rerun);
    OffsetFit = 187, "offset_fit", "solidcore::offset::construction::sheets::sampled_offset", bound(rerun);
    MarchCert = 194, "march_cert", "solidcore::intersect::surface_intersector::p4::SurfaceIntersector::trace_curve", decision;
    TraceAtSeam = 3, "trace_at_seam", "solidcore::blend::fillet_intersector::FilletIntersector::test_span_accuracy", pending;  // A
```

The `owed_kinds!` macro gets an optional `$(, $class:tt)?` and generates, beside `Owed`:

```rust
/// A named bound site (B): the sampled arm states its own estimate in place of a proved bound,
/// recorded Basis::Deferred; decisions, topology and refusals as Prove.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BoundSite { BlendNet, PcurveEdgeGap, FitWithin, OffsetFit, /* .. */ }

/// A named decision site (C): the sampled arm picks a branch (how many roots, inside or not,
/// keep or split) by the pin's samples, recorded Basis::Decided; settled only by a re-run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DecisionSite { MarchCert, /* SampledRoots, SkinSpanKept, .. */ }

impl BoundSite {
    pub const fn owed(self) -> Owed;
    /// Whether F4 can prove the estimate on the body as built (`in_place`), or only a re-run
    /// settles it (`rerun`: the source is a feature input, proof-later-review-1 R1).
    pub const fn in_place(self) -> bool;
    pub const ALL: [Self; N];
}
impl DecisionSite { pub const fn owed(self) -> Owed; pub const ALL: [Self; M]; }
impl Owed {
    /// The site of a B or C kind; None for a debt kind (proof-later-design-1's ledger class).
    pub const fn site(self) -> Option<Site>;
}
pub enum Site { Bound(BoundSite), Decision(DecisionSite) }
```

- As built (PF3301, 12-12): `MarchCert` took record code 194 (193 went to `UvGridStart`, PF3493) (the coordinator's ruling: the
  real kind of PF3302 now, not a test-only placeholder), with the pin's
  `SurfaceIntersector::trace_curve` as its pin method; it says `Unused:` until PF3302 forks
  the march. 182 in the sketch above was illustrative and is `UnreadSpan`'s.
- Two enums, not one `Site` with a class field, so the class is in the type. A decision site
  cannot reach a bound site's exits (§3.4), and the compiler says so.
- The record code and word stay the `Owed`'s. A saved document's `Deferred{blend_net}` reads as
  before. `Decided` is a new *basis* (BasisKind 6, PF3301), not a new kind.
- The site's doc (`cert/owed/<Name>.md`) carries, for a site, `Twin: <crate>::<path>::<test>`
  (research 104 §6.1), `Accepts: <crate>::<path>::<fn>` for each named acceptance point (§2.2),
  and `Measured: <case> Prove <n> / Sample <m> instructions:u, pin certified <p> / fast <q>`.
  The `Measured:` line is the evidence for keeping two paths (PF3310: "where measured faster").
  `cargo xtask sampled-ledger` prints all three. `cargo xtask lint` fails a site with no `Twin:`
  test that exists (L6).
- This replaces proof-later-design-1's ledger columns `debt/bound/decision` and `In place:
  yes|rerun` with the same facts in the table the code is generated from. No second list to
  keep in step.

### 2.2 The mode predicate, once, and the acceptance points (R5, R7)

```rust
impl Proofs {
    /// Whether a bound site's sampled arm runs: under Defer and Sample.
    pub(crate) const fn takes_bound(self, _: BoundSite) -> bool { self.defers() }
    /// Whether a decision site's sampled arm runs: under Sample only.
    pub(crate) const fn takes_decision(self, _: DecisionSite) -> bool { self.samples() }

    /// An acceptance point of `site`: whether a reader may take a record whose basis is
    /// Deferred for this site as stated (under Defer and Sample), instead of asking it proved.
    /// Named in the site's doc (`Accepts:`); counted by L1.
    pub const fn accepts(self, site: BoundSite, basis: &Basis) -> bool;
}
```

- Outside scx-num, the mode-to-arm rule lives in the forks and the named `accepts` points
  alone. PF3300's public `defers()` and `samples()` stay only for the landed B points not
  converted yet (§7.2). L3 forbids new calls of `samples()` outside scx-num `cert` and scx-brep
  `op`, and forbids `defers()` too once §7.2 is done. L3 has an allow list, by name, for mode
  readers that are not sites: scx-tess `plan.rs` (about line 61, the display plan's mode) and
  scx-check's D1 (`DeferredRecords::TakeStated`, §7.2).
- L3 is method-name based (`samples()`, `defers()`), so it uses a receiver rule (the receiver's
  type is `Proofs`, `Cx` or `Settings`, read from the path or the binding) plus the allow list.
  Unrelated methods of the same names elsewhere (scx-curve, scx-boolean) are not linted.
- **No mode literals (R5, L9).** `Proofs::Sample` and `Proofs::Defer` *expressions* are not
  allowed in library code outside `Settings`, scx-num `cert`, scx-brep `op` and the op entry
  points that read a request's mode. So `Proofs::Sample.fork_decision(..)` on a Prove path does
  not compile past lint. A scoped Prove (`cx.proving(..)`, §8.2) is the one allowed way to change
  the mode inside an op, and it can only strengthen it.

### 2.3 Prove now and later: the `pending` class

- **Later (the design's target):** Prove is strict. Every site has a certified arm, every Prove
  result is proved, and the main gate's test "Prove results carry no Sampled, Deferred or
  Decided" holds for every case.
- **Now:** a `pending` kind has no certified arm. Under every mode, Prove included, its site runs
  the pin's sampled code and writes `Basis::Sampled { owed }`, as the debt ports do today. The
  result is returned with `WarningKind::Sampled { owed }` (`sampled_warnings`), never refused,
  and `is_proved()` / F4 / `Provenance::is_certified()` say not proved. The main gate's test is
  therefore "Prove results carry no Deferred or Decided, and Sampled only of `pending` kinds".
- **Removing the softening:** the slice that certifies a kind (PF3310 tier L, §7.1) deletes
  `pending` from its line (one path) or replaces it by a site class (two paths). From then on
  Prove takes the certified arm there, and a `Sampled { that kind }` record under Prove fails the
  gate's test. `cargo xtask sampled-ledger` lists the `pending` kinds: that list is exactly the
  set of sites where Prove is still softened, and its length going to zero is Prove becoming
  strict.
- `Owed::pending(self) -> bool` is generated with the rest; L4-style lint: `Basis::Sampled` built
  only with a `pending` kind (so a kind that lost `pending` cannot keep writing it).

## 3. The branch point

### 3.1 Licence and Unproved

```rust
// scx-num cert/fork.rs: layer 0, so scx-nurbs, scx-surface and scx-ssi can fork without a Cx.

/// Leave to make a sampled value at one site: made only by a fork, for its sampled arm, and
/// branded by the arm's lifetime so it cannot outlive it. Not Clone, not Copy, no public
/// constructor, no Default.
pub struct Licence<'f> {
    site: Site,
    brand: PhantomData<fn(&'f ()) -> &'f ()>, // invariant: no coercion to another arm's licence
}

impl Licence<'_> {
    /// The value the sampled arm computed: the only way to make an `Unproved`.
    pub fn unproved<T>(&self, value: T) -> Unproved<T> { Unproved { value, site: self.site } }
    pub const fn site(&self) -> Site { self.site }
}

/// A value from a sampled arm. No public field, no Deref, no Display. Its value leaves only
/// through the fork, which turns it into a sampled `Decision` or `Estimate`.
#[must_use = "return it from the sampled arm"]
pub struct Unproved<T> { value: T, site: Site }
```

The review checked the two closed holes: the licence cannot escape its arm (the HRTB brand gives
E0521) and cannot be forged (private fields, no Default, `unsafe_code = "forbid"` in the
workspace; generic helpers cannot conjure one).

**Licence on every sampled helper (R4, L8).** A site's sampled code lives in a `mod sampled`
beside the site. *Every* function in it takes `&Licence<'_>` (or is a method of `Sampled<'l>`, a
handle only `Licence::sampled()` makes), not only the arm's entry function. A helper such as
`sampled_span_error` therefore cannot be called from the Prove arm, which has no licence. This
closes the review's H4: `pub(super)` visibility alone does not, because the parent module is where
the Prove code lives. L8 is a syn rule: every `fn` in a module named `sampled` (or a file
`sampled.rs`) under library code has a `&Licence` parameter or a `Sampled<'_>` receiver.

### 3.2 The two forks

```rust
impl Proofs {
    /// Decision site `site`: under Sample, `sample` (the pin's sampled route) with a licence;
    /// otherwise `prove` (today's certified code, unchanged). `input` goes to whichever runs,
    /// so both arms visibly read the same inputs. `cx` is state lent to the arm.
    pub fn fork_decision<C, I, T, E: MarkSampled>(
        self,
        site: DecisionSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E>;

    /// Bound site `site`: under Defer and Sample, `sample` (the pin's sampled estimate);
    /// otherwise `prove`. As `fork_decision`, giving an `Estimate`.
    pub fn fork_bound<C, I, T, E: MarkSampled>(
        self,
        site: BoundSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E>;
}

/// An error type that can cross a fork: a sampled arm's `Err` is wrapped, so it is never taken
/// for a Prove refusal (R3).
pub trait MarkSampled: Sized {
    fn sampled(site: Site, inner: Self) -> Self;
}
```

- **Gated sites.** Many sites take the sampled arm only where a cheap test allows. The pcurve gap
  defers a span only where twice the seen distance is within the aim (`fit_pcurve.rs` about line
  2217). For these there is `fork_bound_when` / `fork_decision_when`, with an extra
  `when: impl FnOnce(&mut C, &I) -> Result<bool, E>`. It is asked only where the mode takes the
  site, before either arm runs. That is a route chosen up front, not a retry: the sampled arm
  never "declines" after it has computed (the 12-12 PF2899 ruling's line). The test is part of
  the one fork call, so the site still has one branch point. `when` reads no sampled value: it
  runs before the licence exists.

#### 3.2.1 Note on run (R1): the Cx forks

`Cx::fork_decision(site, input, prove, sample)` and its siblings copy `self.settings.proofs` and
call the scx-num fork with `self` as `C`. When the mode takes the site, the wrapper, **before it
calls the sampled arm**:

1. pushes `Owing { owed: site.owed(), at: None, basis: Decided }` (or `Deferred` for a bound) into
   the scratch, and keeps the note's index in the `Decision`'s mark;
2. bumps the scratch's memo counter (`note_decided()` / `note_deferred()`), so a memo entry
   filled from here on, *inside* the arm included, is tagged. The memo guard is this counter, not
   the absence of a `Weigh` impl: a struct holding a `Decision` can implement `Weigh` by hand, as
   tight.rs and scx-mass do for their own types. `memo_under`'s `matches!(proofs, Proofs::Defer)`
   becomes the three-level tag (none, deferred, decided; PF3300).

Then it runs the arm. The note is at body level (`at: None`) from that moment, so every result of
the op is marked whatever happens next:

- the value is captured in a `map` closure and leaked (review H1);
- the arm writes into `&mut C`, a captured `&mut Draft`, a March field or a memo `keep` (H2);
- the arm refuses and the caller catches the refusal and takes another route (H3);
- the `Decision` is dropped with `let _ =` (H2).

The exits (§3.4) only move the note from the body to the entity it belongs to; they no longer
create it. Over-marking at body level is safe (a body-level Decided means "re-run this feature",
research 104 §8.10). Under Prove no note is written and no counter moves, so the cost under Prove
is unchanged (§9).

#### 3.2.2 Cx-less forks at the layer's entry (R2)

A layer with no `Cx` cannot note on run. It forks **once, at its public entry**, and passes the
licence down:

- The layer's public entry is the fork (e.g. scx-ssi `general::intersect` returns
  `Result<Decision<Traced>, SsiError>`). The sampled arm calls the same internal code as the
  Prove arm, with a capability parameter bound to the licence, e.g.
  `MarchRule::Certified | MarchRule::Sampled(&Licence<'_>)`, passed down to the spot where the
  code diverges. That inner `match` on `MarchRule` is allowed (it is not a mode test: it can only
  be built from a licence), and it is the only divergence inside the layer.
- Everything the layer's sampled arm makes is inside the one `Decision` it returns: its internal
  readers (rim_curves, field, tangent, compact, closed_walk, ...) see plain values, so the
  `Vec<Decision<Branch>>` churn of revision 1 does not happen (review §6).
- The state `C` lent to a Cx-less fork is the layer's own, made for the call. A Cx-less fork must
  not be lent a caller's `&mut` (vet V2): otherwise a sampled side effect could leave the layer
  outside the `Decision`.
- A path that never samples (an analytic intersection sharing the result type) builds its result
  with the public `Decision::certain(t)`. That is harmless: it carries no sampled mark, and only a
  fork's sampled arm can make a mark.
- A marked `Decision` dropped without being settled is a code bug (its mark is lost), not a bad
  result. It is caught by the clippy deny below and by vet, and the twin tests count marks
  (`op::decided` equals the forks that took the sampled arm). No `Drop` panic (this replaces
  review R2's `debug_assert` in `Drop`, after the owner's 12-12 "indicate, never reject"): a guard that can
  abort an op holding useful geometry would break the indicate-never-reject rule.
- Library code denies `clippy::let_underscore_must_use`, so `let _ = d;` does not compile past
  clippy.
- Sampled refusals (R3): the fork wraps a sampled arm's `Err(e)` as
  `E::sampled(site, e)`, i.e. the layer's error enum gains one variant,
  `Sampled { site: Site, inner: Box<Self> }`. In-layer catch patterns (scx-ssi `pieces.rs` about
  lines 825 and 896 turn `SsiError::Unresolved` into a result) then do not match a sampled
  refusal by accident: catching it means naming `Sampled`, which a lint can find (L1 counts a
  `Sampled` pattern as an acceptance point of the site, so it must be named in the doc). The
  first `Cx` holder calls `cx.settle_err(e)`, which notes Decided at body level and unwraps to
  the inner refusal. Under Prove the variant never occurs.

Cx forks use the same `MarkSampled` bound for one type rule across both kinds, but the Cx
wrapper's note already covers their refusals; it unwraps the variant itself before returning, so
an op's own error type is unchanged at a Cx fork.

#### 3.2.3 Nested forks and nested ops (R8)

- **Nested forks.** An arm may call code that forks again. Under a Cx each fork notes on run.
  Cx-less, an inner fork's `Decision` is carried out through the outer arm's value
  (`Decision::zip`/`and_then`), never unwrapped in between.
- **Nested ops (R8).** An op run inside another (scx-offset shell -> boolean `stop.rs`, and about
  35 `owed_mark` callers) today settles its own notes on its own result. If the outer op rebuilds
  or cuts away those entities, the final body carries no mark. This is latent for PinRetry notes
  today. Rule: only a depth-0 settle places Decided, Deferred-at-body, PinRetry and ScxRetry
  notes. A nested op leaves its notes in the shared scratch, and the outermost op's settle
  places each on the entity if that entity survives into its result, else at body level. The
  scratch already spans the nested call (the inner op borrows the outer `Cx`); what changes is
  that `owed_mark`/`settle` at depth > 0 do not drain it. Test: a nested op whose inner result
  carries a Decided note and whose outer op rebuilds the face; the final body is marked.
- An optional simplification the review offered (its §7): a body-level Decided set on the
  `Brep`, unioned through drafts, in place of edge placement. Decided's action is per feature
  ("re-run the feature"), so placement on an exact entity is only diagnostic. Not taken now
  (entity placement is kept for diagnostics and for F4's per-face `Rerun`), but it is the
  fallback if placement rules (§3.4) prove fragile in PF3301 or PF3476.

### 3.3 The results (R11)

```rust
/// A decision site's answer, with the mark of the sampled arm if it ran.
#[must_use = "settle it (Cx::settle): its mark must reach the result"]
pub struct Decision<T> { value: T, sampled: Option<Mark> } // private fields
/// A bound site's answer.
#[must_use = "record its basis (Estimate::into_parts)"]
pub struct Estimate<T> { value: T, sampled: Option<Mark> }

/// Which site's sampled arm ran, and (for a Cx fork) the index of the note it wrote on run.
#[derive(Clone, Copy)]
pub struct Mark { site: Site, note: Option<NoteId> } // private

impl<T> Decision<T> {
    /// A result from a path that never samples (R2). No mark.
    pub const fn certain(value: T) -> Self;
    /// Whether a sampled arm ran (its value stays hidden until settled). A query: a reader that
    /// wants a proved input proves it up front (`cx.proving`, §8.2); it never discards this one.
    pub const fn is_sampled(&self) -> bool;
    /// A value computed from this one, keeping the mark.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Decision<U>;
    /// Two answers as one: marked if either is (both marks kept).
    pub fn zip<U>(self, other: Decision<U>) -> Decision<(T, U)>;
}
// Estimate<T>: the same, plus into_parts (§3.4).
```

- A struct with an `Option<Mark>` rather than revision 1's `Arm` enum with `T` in both variants:
  the value moves out with no match, and `Option<Mark>` packs into a niche of `Site`. `zip`
  keeps both marks (a small `Marks` list is not needed: under a Cx both notes are already in the
  scratch, and Cx-less layers fork once per entry, so `zip` of two marked Cx-less decisions is
  rare; it keeps the lesser site and a debug count, and the fast job checks counts per kind).
- `map` closures can capture the value (H1). Under a Cx that is harmless (the note is already
  written). Cx-less, the value can only leave into the layer's own state (V2), which the layer's
  one `Decision` carries out. So revision 1's V2 vet item drops to a doc note on `map`.
- There is no public constructor of a *marked* `Decision` or `Estimate`; only a fork's sampled
  arm makes one. `certain` makes an unmarked one, which is what a never-sampling path is.

### 3.4 The exits

| exit | for | what it records | crate |
|---|---|---|---|
| `cx.settle(d: Decision<T>, at: Option<Entity>) -> T` | a decision whose result entity is known | moves the on-run note to `at` (Cx fork); for a Cx-less mark, writes the note now at `at` and bumps the memo counter | scx-brep |
| `cx.settle_pending(d) -> (T, Pending)`, then `cx.place(p, entity)` | a decision whose entity is made after its value is used (an edge built from a sampled branch) | the note stays (or is written) at body level; `place` moves it to the entity. A pending note never placed stays on the body (over-marking is safe) | scx-brep |
| `cx.settle_err(e: E) -> E` | a Cx-less layer's refusal reaching a `Cx` holder | for `E::Sampled { site, inner }`: a Decided note at body level, then `*inner` | scx-brep |
| `e.into_parts() -> (T, Stamp)` | a bound, Cx-less | a `#[must_use]` `Stamp` holding `Deferred { owed }` when sampled, which only `Recorded` constructors and `Basis::join` consume (R9) | scx-num |
| `cx.settle_bound(e, at) -> (T, Stamp)` | a bound whose estimate no record carries (today's `defer_at`) | moves the on-run Deferred note to `at`, and returns the stamp | scx-brep |

- **The bound's basis cannot be discarded silently (R9).** Revision 1's `Parts { value, basis:
  Option<Basis> }` let `let Parts { value, .. }` drop the basis with no warning. The `Stamp` is
  `#[must_use]`, has no public field and no `Into<Option<Basis>>`; the record constructors that
  take a basis today take a `Stamp` (`Recorded::new(value, accuracy, stamp)`), and
  `Stamp::certified(cert)` is how Prove code passes its own basis in the same place. Dropping a
  marked `Stamp` is caught by `#[must_use]`, the clippy deny and vet, not by a panic.
  Landed code already writes `let _ = cx.defer_at(..)` (scx-offset `join.rs` about lines 668 and
  687): harmless today, the same pattern, and it goes with §7.2 and the clippy deny of §3.2.2.
- **Under Prove no fork takes a sampled arm** (the fork's one match). A marked value can still
  reach a Prove op from upstream (a Sample body read by a Prove feature, a stored value): `settle`
  then records Decided as always and the result carries the warning. It is accepted, never
  refused and never relabelled proved. The CI test that Prove runs on Prove inputs carry no
  Decided (§5.2) is a test of the kernel, not a check any consumer makes.
- **Placement of Decided** (a change to `Brep::owe`). Today a note lands on "the first edge that
  owes nothing" (brep.rs about line 454), so a face whose edges all owe would lose it. A Decided
  note is placed on the entity, or the face's first edge, *whatever it owes*. The join (Decided
  above Sampled) raises it there. A decision is never dropped for want of a free edge. This
  placement rule is checked by vet and by the PF3301 tests, not by the compiler (§4).

## 4. What holds by type, by lint, by vet, by gate (R10)

| risk | guard | kind |
|---|---|---|
| sampled code run on a Prove path | the arm and every `mod sampled` function need a `&Licence`, which only a fork makes, and only when the mode takes the site | compile + L8 |
| a debt (A) kind forked as a site | `fork_*` take `BoundSite`/`DecisionSite`; A kinds have no variant | compile |
| a sampled arm's value, side effects, caught refusal or dropped result leave no mark (Cx forks) | note on run: the Cx wrapper writes the note before the arm runs (R1) | construction |
| the same, Cx-less | one fork at the layer entry; `Decision` carries the mark to the `Cx` holder; error `Sampled` variant (R3); `clippy::let_underscore_must_use` denied; lent `C` is the layer's own (V2); twin tests count marks | compile + clippy + vet + test |
| a sampled value in the memo untagged | the on-run memo counter (R1) | construction |
| a marked `Decision` made outside a fork | no public constructor of a marked `Decision`/`Estimate`; `certain` is unmarked | compile |
| a bound's basis discarded (`into_parts`) | `#[must_use]` `Stamp`, consumed only by record constructors (R9); clippy deny | compile + clippy |
| sampled code hard-coded to run (`Proofs::Sample.fork_*`) | L9: no `Proofs::Sample`/`Proofs::Defer` expressions in library code outside settings, `cert`, `op` and op entries (R5) | lint |
| a `match` over `Basis` that ignores Decided | L5: no wildcard arm in a library `match` over `Basis` outside `cert` | lint |
| a helper reader of `Basis` that ignores Decided (`owes()`, `owed()`, `deferred()` callers) | R6: `owes()` returns Some for Decided; the 7 `owes()` and 14 `owed()` library callers audited in PF3475, each with a test | test + vet |
| two branch points for one site | L1: each `BoundSite::X` / `DecisionSite::X` literal path is the site argument of exactly one `fork_*` call, plus the `accepts`/`Sampled`-pattern points named in its doc, in library code. The site argument must be a literal path (no `use DecisionSite::*`, no variable), reusing the ledger's import rule | lint |
| scattered mode tests | L3: no `samples()` outside scx-num `cert`, scx-brep `op`, tests and the named allow list (later also `defers()`, §7.2) | lint |
| `Basis::Decided` written by hand | L4: built only in scx-brep `op` (settle) and scx-record (reading a body) | lint |
| a site with no twin | L6: each site's doc names a `Twin:` test that exists | lint |
| sampled code hidden inside the closure | L7: a sampled closure's body is one call of a `mod sampled` function | lint |
| a decision's note lost in a nested op's rebuild | R8: only a depth-0 settle places notes (PF3476) | construction + test |
| a Decided note placed on the wrong entity, or not placed | placement rules (§3.4) | vet + test |
| a decision reading a Deferred estimate F4 cannot prove (proof-later-review R3) | the reader asks its input under Prove up front (`cx.proving(..)`, §8.2); an `accepts` point is named and ruled (§7.2); the fast job's rule that Defer keeps Prove's decisions | vet + gate |
| a Prove op reading an upstream Sample body (mixed modes) | mode per document (R7 of proof-later-review); if it happens anyway, the Prove op accepts the body, the marks join into its result with their warnings, and it is not labelled proved | construction |
| Prove softened where it should be strict | `pending` is the only class whose kind writes `Basis::Sampled`; the gate's test allows Sampled under Prove only of `pending` kinds (§2.3) | lint + gate |
| a consumer refusing a marked result | rule §5.0; vet reads every new `Basis`/`Findings`/`Provenance` reader for a refusal on a mark | vet |
| an export of a sampled body that looks certified | `Written` `#[must_use]`, provenance taken only with the output (`into_parts`), marker in the file (§5.3) | compile + test |

Struck from revision 1's table (R10): "no `Weigh` impl" as a compile guard (the memo guard is
R1's counter), and "a decision's mark cannot be dropped in a lower layer" (H2 and H3 show it can
be, without R1-R3). The entity-placement rules are vet, not compile.

L1-L9 are syn scans in xtask beside `ledger.rs`, which already walks library code for `Owed::X`
sites (`cx.defer`, `Basis::Deferred`) and forbids `Owed` imports and renames. L1 replaces the
ledger's syntactic search for deferred sites with "the fork call that names the site". With R1,
vet no longer has to prove that no sampled value leaked; it checks placement and V2 only.

## 5. Consumers and export: indicate, never reject

### 5.0 The rule (the owner 12-12)

No consumer refuses a result because it is Decided, Sampled or Deferred. Every op, check, memo,
export and F4 caller:

- **accepts** the marked result and builds on it as on any other;
- **keeps** its `Basis` (joins carry the strongest mark up, §5.1; transforms keep it, R6);
- **passes it on with a typed warning** naming it sampled: `WarningKind::Sampled { owed }`,
  `Deferred { owed }` or `Decided { owed }`, counted per kind (`sampled_warnings`,
  `deferred_warnings`, `decided_warnings` on the `Done`, `Provenance` on export,
  `Findings::unchecked` on a check);
- **answers "not proved"** wherever it is asked whether the result is proved (`is_proved()`,
  F4, `is_certified()`), so a marked result is never *labelled* proved.

A refusal happens only where no useful geometry can be produced, as for any other input. The
types and lints of §3-§4 exist only to stop a marked result being labelled or reported proved;
none of them blocks one. The one exception is explicitly opt-in: a certified-only API that a
caller chooses (`write_certified`, §5.4), offered beside the accepting one, never in its place.
In Prove mode this is the softening of §2.3: strict by design, accepting `pending` kinds for now.

The memo follows the same rule. Its three-level tag (none, deferred, decided) keys an entry by
the strongest mark it was filled under, so a marked entry is reused with its mark carried and is
never handed out as unmarked. It is never discarded or refused for being marked.

### 5.1 The basis

`Basis::Decided { owed }` (PF3301; BasisKind 6, word `decided`). Join: **Decided > Sampled >
Deferred > rest**, each the lesser kind of two (proof-later-design-1 §1). Helpers:

```rust
impl Basis {
    /// The proved certificate, if the accuracy is a proved bound: Certified only. Every other
    /// basis (Measured, Unproven, Stated, Sampled, Deferred, Decided) gives None.
    pub const fn proof(&self) -> Option<Cert>;
    /// The decision kind, where a sampled decision made or touched this entity.
    pub const fn decided(&self) -> Option<Owed>;
    /// The kind owed: Sampled, Deferred and (R6) Decided.
    pub const fn owes(&self) -> Option<Owed>;
}
```

`owes()` counting Decided (R6, PF3475) keeps the mark through the readers that are not
`match`es: draft `transform.rs` about lines 406-412 drops a changed record within the zone unless
`basis.owes().is_some()` or it is Certified, so without R6 a transform would erase Decided. The
same pattern is at brep.rs about lines 458 and 514 (placement) and scx-deform `lib.rs` about line
354. PF3475 audits every `owes()`/`owed()`/`deferred()` library caller and adds a test per named
site (transform a Decided body; the mark is kept).

### 5.2 Readers

Every row accepts the marked result; the right column is how it indicates it.

| consumer | reads | a marked result |
|---|---|---|
| an op taking a marked input | its operands' bases | built on as any input; its result joins the marks and carries their warnings |
| `Done` report | `sampled_warnings`, `deferred_warnings`, `decided_warnings(&body)`: `WarningKind::{Sampled, Deferred, Decided} { owed }` per entity | returned; the app shows "not certified" |
| `Findings` (a check) | every marked entity is listed in `Findings::unchecked` under **every** mode, Prove included (a Prove-mode check proves gaps, but a missed crossing leaves nothing to check) | checked as usual, no defect for the mark itself; `is_clean()` unaffected; `is_proved()` false |
| memo | the three-level tag (§5.0) | reused with its mark; never relabelled unmarked |
| F4 `scx_ops::prove` (PF2486) | `Owed::site()`: bound in place -> prove; bound rerun -> `Rerun`; decision -> `Rerun`; `pending` -> `Sampled` (reported, not proved) | the face answers `Rerun`/`Sampled`; geometry unchanged, nothing refused (the pin's prove_unchecked contract) |
| export (`scx_cadir::write`, `scx_step::write`) | the bases of the written entities and the surfaces' proof states (§5.3) | **written**, counted in `Written`'s `Provenance`, file marked not certified |
| certified-only export (`write_certified`, opt-in, with F4) | a `Proved<'_>` witness (§5.4) | the caller proves first (F4) or uses `write`; an extra option only |
| SolidCraft adapter | `op::decided` per feature | shows "not certified"; may re-run the feature under Defer, then F4 (proof-later-design-1 §3) |
| main gate (CI test, not a consumer) | `op::decided`/`op::deferred`/`op::sampled` on every built Prove case | a test that Prove *made* no Deferred/Decided and only `pending` Sampled (§2.3); the kernel never refuses on it |

### 5.3 Export: sampled bodies export, with a typed warning (R13, the owner 12-12)

Revision 1 refused export of a body with Deferred nets unless a `Proved` witness was passed. The
owner ruled the other way: export is not certified-only. The design:

**Write what the body carries.**

- `scx_cadir::write` and `scx_step::write` write a body whose records are Decided, Sampled or
  Deferred, as they write a Certified one.
- At scx-cadir `write.rs` about line 452, a `NetProof::Deferred { estimate, basis }` net is
  written with its stated estimate instead of `WriteError::Unbounded`. Its `Approximation` keeps
  `bound: estimate`, `within_aim: false`, and gains `basis: Basis` (the net's own: `Deferred` or
  `Sampled`), so the number is never read as a proved bound. An `Unproven` net keeps its
  certificate as today. A net with no finite estimate at all (none stated) is still written: its
  `Approximation` has `bound: f64::INFINITY`, it is counted in `Provenance::unbounded`, and the
  file marker names it. `WriteError::Unbounded` goes: the net is useful geometry, so it warns
  rather than refuses.

**Return the warning, typed.**

```rust
/// What in a written body is not certified, counted per kind from the written entities' bases
/// and the surfaces' proof states, so no note can be forgotten. Never a scratch note or a log.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Provenance {
    /// Debt (A) kinds: Basis::Sampled records written, per kind.
    pub sampled: BTreeMap<Owed, usize>,
    /// Bound (B) kinds: Basis::Deferred records and NetProof::Deferred nets written.
    pub deferred: BTreeMap<Owed, usize>,
    /// Decision (C) kinds: Basis::Decided records written.
    pub decided: BTreeMap<Owed, usize>,
    /// Export-time approximations past the resolution (today's ExportNetGap, PF3474).
    pub export: BTreeMap<Owed, usize>,
    /// Nets written with no stated bound at all (faces).
    pub unbounded: usize,
}
impl Provenance {
    /// Nothing sampled, deferred, decided, unbounded or approximated past the resolution.
    pub fn is_certified(&self) -> bool;
}

#[must_use = "a written body says whether it is certified: take its provenance with into_parts"]
#[non_exhaustive]
pub struct Written { /* model or exchange + text, ids, approximations, .. (private) */ provenance: Provenance }

impl Written {
    /// The output and what in it is not certified. The only way to the model (scx-cadir) or the
    /// text and exchange (scx-step).
    pub fn into_parts(self) -> (Output, Provenance);
    pub fn provenance(&self) -> &Provenance;
    // read-only accessors for ids and approximations as today
}
```

- Both `Written` structs become `#[must_use]`. The model (scx-cadir) or the text and exchange
  (scx-step) come out only through `into_parts`, which hands back the provenance beside them;
  the public `model` / `text` fields go (an accessor-only read for the ids and approximations
  stays). A caller that throws the provenance away has to name it (`let (model, _provenance)`),
  which vet reads at the SolidCraft adapter.
- scx-step's `cx.scratch.owe(Owed::ExportNetGap, ..)` (write.rs about line 613) is orphaned
  today: an export has no result body to settle on, and the next op's mark starts after it. It
  moves into `Provenance::export` (PF3474). Nothing in export writes to the scratch.

**Say it in the file.**

- STEP: when `!is_certified()`, the writer adds a `FILE_DESCRIPTION` line, e.g.
  `'not certified: sampled kinds blend_net (3), march_cert (1); see scx provenance'`, beside the
  caller's own `WriteOptions::description` lines, using the kinds' record words. A Prove body's
  file is unchanged byte for byte.
- scx-cadir model: the same line as a model-level note (property or comment, whichever the
  model already carries; PF3480 picks the one that survives a round trip).
- So the indication survives outside scx.

**Tests (PF3480).**

- A Sample body (one constructed Decided site, one Deferred net) exports through both writers;
  its provenance counts equal `op::decided` / `op::deferred` / `sampled_warnings` on the body,
  and the file carries the marker.
- A Prove body exports with empty provenance, `is_certified()`, and no marker; its output is
  byte-identical to today's.
- A Deferred net is written with its estimate (no `Unbounded`), `within_aim: false`, basis
  Deferred.

### 5.4 The certified-only option (with F4)

```rust
// scx-check
/// A body shown proved: a Prove-mode Full check found it clean with nothing unchecked
/// (Findings::is_proved), or F4 proved every face. Borrowing the body, so it cannot drift.
pub struct Proved<'b> { body: &'b Brep }
pub fn proved<'b>(body: &'b Brep, cx: &mut Cx<'_>) -> Result<Proved<'b>, NotProved>;
```

An export that promises certified output (the pin's `prove_for_export`) is an extra, opt-in entry point,
`write_certified(p: Proved<'_>, ..)`, beside `write`: it cannot be called on an unproved body,
and its provenance is empty by construction. It is an option for callers who want that promise,
never the only path. It belongs with F4 and PF3462 (the "certified is shown to users" rows),
PF3481.

### 5.5 Wording for proof-later-design-1 §7 and swap-time F5

proof-later-design-1 §7 says the Certify-on option exports after "export waits for the proofs or
proves the rest itself". Under the 12-12 export ruling that line becomes (for the coordinator to
apply there and in the swap-time F5 line):

> Certify on -> `Proofs::Defer` + background F4 (geometry shown at once, "proving" indicator).
> Export never waits: it writes the body as it stands and returns `Written`'s `Provenance`; the
> app shows "not certified" (and the file says so) while anything is unproved. A user who asks
> for certified export gets `write_certified`, which needs F4's `Proved` (it proves the rest
> first, or answers what is not provable).

The F5 "until F4 lands, a Prove-mode check" route stays for diagnostics; export no longer
depends on it.

## 6. Testing a site with both arms

### 6.1 Twin test (per site, required by L6)

In the site's crate, one test over the site's cases, named in its doc:

```rust
/// Twin of DecisionSite::MarchCert (research 105 §6.1).
#[test]
fn march_cert_twin() {
    for case in cases::march_cert() {
        let p = run(&case, Proofs::Prove);
        let s = run(&case, Proofs::Sample);
        // Prove: no note of the site; the certified answer (closed form or pin truth).
        assert!(op::decided(&p.body).is_empty());
        assert_eq!(p.outcome(), case.truth());
        // Sample: Full clean or the same named refusal; the kind noted where expected.
        assert!(s.full_clean_or_refused());
        assert!(op::decided(&s.body).iter().all(|&(_, o)| o == Owed::MarchCert));
        // The relation the site promises: B same topology; C the stated difference or "same here".
        assert_eq!(agreement(&p, &s), case.expected_agreement());
    }
}
```

- `agreement` is a library function (scx-check, beside `Findings`), not testkit: the fast job
  uses it too. It gives `{ same_outcome, same_topology (stamp digest), volume_gap, decided:
  BTreeMap<Owed, usize> }`.
- Where the pin has a fast-mode test for the site, its numbers are the Sample half (pin probe
  under `Rigor::Fast`), as research 104 §6.1 says.
- A unit-level half calls the site function itself under both modes. The two values are
  compared with the site's own measure (a span bound, a root count), so a difference is seen
  where it is made, not only in the body.
- PF3301's own tests for the plumbing (constructed site in scx-brep tests): a sampled arm that
  (a) leaks its value through a `map` capture, (b) writes into `&mut C`, (c) refuses and is
  caught, (d) is dropped with `let _` (allowed in the test with the clippy lint) each leave a
  Decided note on the result body (R1); a Cx-less sampled `Err` reaches `settle_err` as
  `Sampled` (R3); a nested op's Decided note survives the outer rebuild (R8, with PF3476).

### 6.2 Corpus (the fast job)

- Runs under `SCX_DIFFTEST_PROOFS=sample` on every branch that touches a fork (path filter: a
  diff naming `fork_decision`, `fork_bound`, `accepts` or `cert/owed.rs` site lines).
- Per case: `agreement(prove_result, sample_result)` against the Prove count file. Rules from
  research 104 §6.2: no notes -> identical; notes -> Full clean or named refusal, differences only
  in `SAMPLE_KNOWN`; a determinism re-run on a few cases.
- **Decided counts per kind**: the job prints a table `kind, cases noted, entities noted, cases
  differing, Prove op / Sample op instructions` from `op::decided` and the case costs it already
  takes. That table is the site's `Measured:` evidence (§2.1) and the input F4's per-kind counts
  (PF2486) join. No counter in the kernel: the counts are read off the bodies.

## 7. Migration

### 7.1 Debt (A) ports: unchanged until certified

The ~108 `Basis::Sampled` kinds (about 175 library sites) stay as they are. They run under every
mode, the Sampled ledger and the swap gate count them, and no type changes. The `(T,
Option<Owed>)` debt pairs (scx-ssi `Marched::owed`, the tests' `type Sampled`) stay A's carrier.
They must not be reused for C: a decision is never an `Option<Owed>` beside a bare value (vet
V4).

When an A kind is certified (tier L, PF3310), its slice does one of two things:

1. **One path** (the default): the pin's sampled code is deleted, the kind's sites write
   Certified, `pending` is deleted from its line (Prove is strict there from then on, §2.3), and
   the kind gets `Unused:` or is removed by the ledger's rule.
2. **Two paths** (only with a `Measured:` line showing the sampled code faster on the site's
   cases, Prove vs Sample, with the pin's numbers):
   - classify the site B or C by proof-later-design-1 §1's rule (does the sampled code change
     only a recorded number, decisions unchanged? then B, else C), and replace `pending` by
     that class on the kind's `owed.rs` line (Prove strict there from then on);
   - move the pin code into `mod sampled`, every function taking `&Licence`;
   - write the one fork, Prove arm = the new certified code, sampled arm = that function;
   - replace the site's `Basis::Sampled { owed: X }` writes with the fork's exits;
   - add the twin test.
   Saved documents keep reading `Sampled{X}` (the record word is the basis's; the kind's code is
   unchanged). §8.3 sketches TraceAtSeam this way.

### 7.2 The landed B kinds: convert to forks and named acceptance points (R7, PF3479)

The landed B kinds already have more than one mode point each, so "one fork" is not yet true of
them. The review counted about 12-15 mode points in 6 crates (revision 1 said "about 8 sites,
mechanical"; that was low):

| kind | produced (fork) | accepted / noted (acceptance points) |
|---|---|---|
| OffsetFit | scx-surface `procedural/offset.rs` about lines 298 and 482 (two producers: one fork, or two kinds if two call shapes, §11.7) | scx-offset `meets.rs` about line 371 (`Proofs::Defer => o.proof().is_deferred_within()`, a Meet/No decision made on an estimate); `join.rs` about line 687 (note) |
| FitWithin | scx-nurbs `fit/within.rs` about line 306 | scx-offset `join.rs` about line 668 (note) |
| PcurveEdgeGap | scx-brep `pcurve.rs` about lines 2183 and 3459, and `fit_pcurve` (`EdgeGap`) | the readers PF3479 lists |
| BlendNet | scx-blend `geom.rs` `closing_net` | none known |
| PF2828 kept trims, PF3341 face notes | their landed producers | the readers PF3479 lists |

PF3479 does, per kind:

- the producer becomes one `fork_bound` (or `fork_bound_when`) call;
- each reader that takes a Deferred record under the mode goes through
  `proofs.accepts(BoundSite::X, &basis)`, named in the kind's doc (`Accepts:`), counted by L1;
- each `cx.defer(owed)` / `cx.defer_at(..)` and each `let _ = cx.defer_at(..)` goes (the exits
  return a `Stamp`, R9);
- results are bit-identical under all three modes; that is the slice's test.

After it, `cx.defer`, `cx.defer_at` and `defers()` are private to the fork, and L3 covers
`defers()` too. The ~115 non-test `Proofs::Defer` mentions are mostly docs and `proofs` passed
through, which PF3300 already rewrites to the predicates.

**meets.rs:371 needs a ruling first.** It is a decision (Meet or No) made on a Deferred estimate,
the proof-later-review R3 case: under R3's contract a decision may read a Deferred estimate only
where that estimate lands on a record F4 proves in the same body. OffsetFit is `rerun`, so F4
cannot prove it in place. Either the reader proves its input up front (`cx.proving(..)`), or the
point is reclassified as a decision site (C, Decided). This is a question for the coordinator
(§11, Q8); PF3479 does not convert that point until it is ruled.

Not converted (L3 allow list, by name): the check's D1 (`DeferredRecords::TakeStated`,
fast-check-1), which makes no value and lists Deferred records in `Findings::unchecked`; and
scx-tess `plan.rs` about line 61 (the display plan's mode, PF-swap-time display line).

### 7.3 PF3302-PF3306 (the first C sites)

They are written in this shape from the start. PF3301 builds the plumbing and one constructed
site in scx-brep's tests. No production site lands before it (proof-later-design-1 §8).
PF3302 (MarchCert) waits until its readers are counted under §3.2.2's layout, the fork at the
layer entry (R12), not revision 1's per-branch layout.

## 8. Sketches on real sites

### 8.1 MarchCert (C, PF3302): scx-ssi, no Cx, fork at the layer's entry (R2)

Today (`march.rs` about line 3408): `let (vs, certificate) = self.certify(vs, closed)?;`, and
`assemble` builds a `Branch`. The marcher proves every span. scx-ssi has no `proofs` plumbing
today (March has no such field; its existing debt carrier is a bool, `sampled_hairpin` ->
KnotRayStrand), so PF3302 plumbs the mode whatever the design.

```rust
// scx-ssi general.rs: the layer's public entry is the one MarchCert fork.
pub fn intersect(
    a: &Surface, b: &Surface, req: &Request, proofs: Proofs, budget: &mut Budget, stop: &Stop,
) -> Result<Decision<Traced>, SsiError> {
    proofs.fork_decision(
        DecisionSite::MarchCert,
        &mut Run::new(budget, stop),             // the layer's own state, made for this call (V2)
        (a, b, req),
        |run, (a, b, req)| trace(run, a, b, req, MarchRule::Certified),          // Prove: today's code
        |run, lic, (a, b, req)| sampled::trace(lic, run, a, b, req),             // the pin's route
    )
}

// scx-ssi general/sampled.rs: the sampled arm runs the same tracer with the licence bound in.
pub(super) fn trace(
    lic: &Licence<'_>, run: &mut Run<'_>, a: &Surface, b: &Surface, req: &Request,
) -> Result<Unproved<Traced>, SsiError> {
    super::trace(run, a, b, req, MarchRule::Sampled(lic)).map(|t| lic.unproved(t))
}

// scx-ssi general/march.rs: the one divergence inside the layer, bound to the licence.
let (vs, cert) = match self.rule {
    MarchRule::Certified => self.certify(vs, closed)?,
    // research 99 §9.1a option (c), the pin's route (its marcher proves no span): marched
    // vertices kept, no knot-line, turn or middle vertices, span error sampled.
    MarchRule::Sampled(lic) => sampled::span_error(lic, self, vs)?,
};
```

- Internal readers of `.branches` (about 45 of the 76 non-test reads, in rim_curves, field,
  tangent, mod, compact, closed_walk, ...) see plain `Branch` values: no `Vec<Decision<Branch>>`.
- Analytic paths that share `Traced` but never march return `Decision::certain(t)`.
- `pieces.rs` about lines 825 and 896 catch `SsiError::Unresolved`. A sampled `Unresolved` comes
  out as `SsiError::Sampled { site: MarchCert, inner }` at the entry and is not matched by them.
  Inside the layer, a sampled arm's own `Unresolved` caught *within* the tracer is part of the
  sampled arm's value, so it is inside the one `Decision`: no mark lost.
- The callers (the Cx holders in scx-boolean, scx-blend, scx-offset) settle once per intersect.
  At the boolean's imprint, where edges are made after the curves are used:

```rust
// scx-boolean imprint.rs
let (traced, pending) = cx.settle_pending(ssi::intersect(..).map_err(|e| cx.settle_err(e))?);
for branch in traced.branches() {
    let e = draft.add_edge(branch.curve(), /* .. */)?;
    cx.place(&pending, Entity::Edge(e));                // the note moves to each edge it made
}
```

Under Prove: `fork_decision` takes the first closure, `settle_pending` moves the value with no
note, and `place` does nothing. Bit-identical, by construction. PF3302 counts the readers of
`intersect`'s result under this layout before building (R12).

### 8.2 SampledRoots (C, PF3304): scx-bodyq point class, a query below the op

Today (`classify.rs` about lines 80-85) every ray is cast with certified crossings, and the first
clean ray decides the region.

```rust
// scx-bodyq classify.rs: the op-facing form; the public Prove-only `point_class` stays as is
pub(crate) fn point_class_in(
    body: &Brep, p: Point3, proofs: Proofs, budget: &mut Budget, stop: &Stop,
) -> Result<Decision<PointClass>, BodyqError> {
    // .. box and on-entity tests unchanged (certified, no samples) ..
    proofs.fork_decision(
        DecisionSite::SampledRoots,
        &mut Run::new(budget, stop),
        p,
        |run, p| point_class_cast(body, p, RAYS, len, run),       // Prove: today's loop
        |run, lic, p| sampled::point_class(lic, body, p, len, run), // the pin's add_sampled_roots ray (#25788)
    )
}
```

- The public `point_class` (apps, picking) is not a fork and is not changed: it calls
  `point_class_cast` directly. A Prove arm is an ordinary certified function, and anyone may
  call it. Only the sampled arm needs a licence. So one implementation, and the public Prove
  API is untouched.
- The boolean's classify holds the `Cx` and settles at the face it classified:
  `let class = cx.settle(point_class_in(..).map_err(|e| cx.settle_err(e))?, Some(Entity::Face(f)));`.
  A Boolean that kept the face because of a sampled "inside" therefore marks it (research 104
  §3.2 rule 1). If the op can call the Cx form instead (`cx.fork_decision`), the note is written
  on run and `settle` only places it.
- Proof-later-review R3 in this shape: a site that must decide on proved inputs only, such as a
  later step that needs certified containment, calls `point_class_cast` (the Prove arm), not
  `point_class_in`. The route is chosen up front, by which function is called. The general form
  for code that forks deeper is `cx.proving(|cx| ..)`, a scoped `Cx` whose settings say Prove
  (the PF2539 Turn(Mitre) precedent, which forces its nets to prove).

### 8.3 Blend nets (A + B, then PF3310): one function, three kinds of path

Today (`geom.rs` `closing_net`, about lines 6146-6190):

```rust
let owed = self.sampled_net();                              // A: debt, read from the run
let build = match (owed, self.proofs) {
    (Some(_), _) => Blend::to_nurbs_sampled,
    (None, Proofs::Prove) => Blend::to_nurbs_across,
    (None, Proofs::Defer) => Blend::to_nurbs_deferred,     // B, PF2482
};
// .. build, close ..
let basis = match owed { Some(owed) => Some(Basis::Sampled { owed }), None => net.deferred().map(..) };
```

After §7.2 (B converted), with the blend's `Cx` lent (note on run):

```rust
let (net, stamp) = match self.sampled_net() {
    // A: parity debt, every mode, no fork (no certified route yet)
    Some(owed) => (self.build(Blend::to_nurbs_sampled, open, cx)?, Stamp::sampled(owed)),
    // B: the one BlendNet branch point
    None => cx.settle_bound(
        cx.fork_bound(
            BoundSite::BlendNet,
            open,
            |cx, open| self.build(Blend::to_nurbs_across, open, cx),
            |cx, lic, open| sampled::blend_net(lic, self, open, cx), // was to_nurbs_deferred
        )?,
        None,
    ),
};
```

After TraceAtSeam (A, code 3) is certified with its pin code measured faster (PF3310, §7.1
item 2), its `pending` becomes `bound(in_place)` and the A arm splits:

```rust
    Some(Owed::TraceAtSeam) => cx.settle_bound(
        cx.fork_bound(
            BoundSite::TraceAtSeam,
            open,
            |cx, open| self.build(Blend::to_nurbs_across_seam, open, cx), // the new proof
            |cx, lic, open| sampled::seam_net(lic, self, open, cx),       // the pin's, kept: faster
        )?,
        None,
    ),
    Some(owed) => /* other debt kinds as before */,
```

Under Prove the seam net is now Certified (that is the certification). Under Defer and Sample it
is the pin's sampled net, recorded `Deferred { trace_at_seam }`, which F4 proves in place. Each
site has one fork, which is visible in the code, and the A arm that remains is plainly the debt.

## 9. Costs

- **Prove:** a fork adds one match on `Proofs` (Copy); no note, no counter, no allocation, no dyn
  dispatch (the closures are monomorphised and inlined). `Decision { value, sampled: None }`
  moves the value out with no match (R11); `Option<Mark>` packs into a niche. On `fork_*_when`
  the `when` closure does not run under Prove. Expected under 0.1% on any case. PF3301 measures
  it on its constructed twin and on one boolean corpus case: instructions:u, op-only, test
  profile with debug-assertions off, beside the pin's op on the same case and profile (one call
  per process). If it shows, the fork is `#[inline]`.
- **Defer/Sample:** a Cx fork that takes the sampled arm writes one scratch note and bumps one
  counter before the arm runs (R1): one push per fork call, not per element. Each site's slice
  measures Prove vs Sample op-only on its cases against the pin's `Rigor::Certified` and
  `Rigor::Fast` (research 104 §6.3). The `Measured:` line records it. A sampled arm not faster
  than the Prove arm is not landed (one path).
- **Export:** `Provenance` is counted in the pass that already visits every written entity and
  surface; one map insert per non-certified entity, nothing for a Prove body. PF3480 measures one
  STEP write of a Prove corpus body (before/after) and the pin's STEP write of the same body.
- **Build time:** no generics beyond the closures, which are monomorphised once per site. No mode
  type parameter runs through the kernel (§10, alternative 4).

## 10. Alternatives

1. **`if cx.samples()` at the site plus `cx.decide_at(owed, at)`** (research 104 §2.2,
   proof-later-design-1 §1). This is the smallest change. But the branch point is a convention,
   and forgetting `decide_at` is found only by the corpus identity gate on cases that reach the
   site. This is what the owner asked to move past. Rejected. (Note on run, R1, keeps its one
   good idea: the record is written by the kernel, not hoped for.)
2. **A macro** (`sample_site! { MarchCert => prove { .. } sample { .. } }`). It is as visible as
   the fork. But the arms become macro tokens, which syn does not parse (the ledger already has
   to special-case `Owed::X` in macro tokens, ledger.rs about line 219), and rust-analyzer and
   clippy see less. Rejected. The function form gives the same one line per site.
3. **A trait per site** (`impl DecisionSiteImpl for MarchCert { type In; type Out; fn prove; fn
   sample }`). Very visible, and the registry is the set of impls. But every site needs a
   struct, and context must be passed by associated types where closures borrow it. It is heavy
   for small sites. Rejected as the default. A large site may still put its two arms in such an
   impl and fork on it.
4. **Mode as a type parameter** (`Mode` trait with `type Out<T>`, a `Certified` ZST whose
   `Out<T> = T`). This gives compile-time Prove-only paths with no `Decision` to unwrap. But
   every function between a fork and its settle becomes generic, so the march, imprint and blend
   paths would be compiled twice. Build time is the owner's first speed priority (12-04). The
   public Prove API gets the same effect more cheaply by calling the Prove arm directly (§8.2).
   Rejected.
5. **A token beside a bare value** (`(T, Decided)` with a debug drop-bomb). This would change
   fewer return types. But the value is readable without the token, and the guard works only in
   debug builds and only on paths tests reach. Rejected. No drop-bomb is kept either: a
   panic could abort an op holding useful geometry (§3.2.2, indicate never reject).
6. **Record-level only** (the bases plus the fast job's identity gate, as today for B). Kept as
   the backstop (§4 gate rows), but it does not meet "make it difficult" at the site.
7. **Body-level Decided set** on the `Brep` instead of entity placement (review §7). Simpler and
   loss-proof, but loses per-face diagnostics and F4's per-face `Rerun`. Kept as the fallback
   (§3.2.3).
8. **Export refused unless proved** (revision 1). Rejected by the owner 12-12: sampled results
   must export, with a returned warning. `write_certified` keeps the certified promise as an
   option (§5.4).

## 11. Questions, answered and open

1. **Q1, sampled refusals: answered yes (R3).** Cx forks: note on run marks the body whatever
   the refusal's fate. Cx-less: the layer's error enum gains `Sampled { site, inner }`, unwrapped
   by `settle_err`, which notes Decided.
2. **Q2, `map` closures can leak: closed by R1.** Under a Cx the note is written before the arm
   runs; Cx-less, the value stays in the layer's one `Decision` (V2). A doc note on `map` only.
3. **Q3, return-type churn: replaced by R2 and R12.** The fork sits at the layer's entry; PF3302
   counts the readers under that layout before building.
4. **`settle_pending` over-marks** at the body until placed. A body-level Decided means "re-run
   this feature", which is right but coarse. Vet checks every pending is placed on the path that
   makes the entity.
5. **Two site enums** cost a little ergonomics (`Owed::site()` gives an enum of enums). Accepted
   for the compile-time class split.
6. **Proof-later-review R3 stays a gate, not a type.** A Defer-mode decision reading an
   `Estimate`'s value after `into_parts` is legal code. The fast job's "Defer keeps Prove's
   decisions" rule, the named `accepts` points and vet catch it.
7. **L1 "one fork per site"** forbids one sampled function serving two call shapes. Such a site
   is two kinds (two codes) sharing one `mod sampled` function, which keeps the counts honest
   per caller. OffsetFit's two producers (§7.2) are decided in PF3479 by this rule.
8. **Open, for the coordinator: scx-offset `meets.rs` about line 371** decides Meet/No on an
   OffsetFit estimate (a `rerun` kind F4 cannot prove in place). Ruling needed under
   proof-later-review R3: prove the input up front (`cx.proving`), or reclassify the point as a
   decision site (C). PF3479 leaves it until ruled.

## 12. Row text (for the coordinator)

Rows that exist (text to add):

- **PF3301** add after STRUCTURE: "Built per research 105 rev 2: `BoundSite`/`DecisionSite`
  generated from `cert/owed.rs` class column (`bound(in_place|rerun)`, `decision`; replaces the
  ledger class columns); `Proofs::fork_bound`/`fork_decision` (+ `_when`) in scx-num
  `cert/fork.rs` with `Licence`, `Unproved`, `Decision`/`Estimate { value, sampled: Option<Mark> }`
  (no public marked constructor, `Decision::certain`), `MarkSampled` error wrap; `Cx` fork
  wrappers write the note and bump the memo counter before the sampled arm runs (note on run,
  R1); exits `Cx::settle`, `settle_pending`/`place`, `settle_err`, `settle_bound`,
  `Estimate::into_parts -> (T, Stamp)` (`#[must_use]` Stamp, R9), `.is_sampled()`; no `Drop`
  panics (review R2's debug_assert replaced by clippy + vet + twin mark counts, per indicate
  never reject); deny `clippy::let_underscore_must_use` in library code;
  `Proofs::accepts`; class `pending` ('certified path pending') on every debt kind's owed.rs
  line, `Owed::pending()`, Basis::Sampled only for pending kinds, sampled-ledger lists them
  (Prove softened exactly there, research 105 §2.3); rule §5.0: no consumer refuses a
  Decided/Sampled/Deferred result, each accepts, keeps the Basis and returns a typed warning
  (`deferred_warnings`/`decided_warnings` beside `sampled_warnings`), only 'is it proved'
  answers say no; main gate test: Prove makes no Deferred/Decided and Sampled only of pending
  kinds; `Brep::owe` places Decided whatever the edge owes; `Basis::proof()`/
  `decided()`; `decided_warnings`; `Findings::unchecked` lists Decided under every mode; lints
  L1-L9 (research 105 §4; L1 literal site paths, L3 receiver rule + allow list, L8 licence on
  every `mod sampled` fn, L9 no mode literals); constructed twin site in scx-brep tests with the
  H1-H3 leak tests (§6.1); Prove cost of a fork measured beside the pin (§9). Export is not in
  PF3301: PF3480."
- **PF3302** add: "as a `fork_decision` at scx-ssi `general::intersect` with
  `MarchRule::Sampled(&Licence)` passed down (research 105 §8.1, R2); `SsiError::Sampled`
  variant (R3); twin test named in the kind's doc; counts `intersect`'s result readers under
  that layout first (R12); plumbs the mode into March."
- **PF3304, PF3305, PF3306** add: "as a `fork_decision` (or `fork_bound` if classified B) per
  research 105 §8, Cx form where the caller holds the `Cx` (note on run); twin test named in the
  kind's doc."
- **PF3310** add: "per research 105 §7.1 item 2: two paths only with a `Measured:` line (Prove vs
  Sample and the pin's certified/fast numbers); else one path; every `mod sampled` fn takes the
  licence; either way the kind's `pending` class is removed (one path) or replaced by its site
  class (two paths), which makes Prove strict at that site (§2.3)."
- **PF3474** add: "the note moves into `Provenance::export` of scx-step's `Written` (research 105
  §5.3); built with PF3480 (same `Written` change), or first if PF3480 waits."
- **PF3475** add: "research 105 §5.1 R6: `owes()` returns Some for Decided; audit the 7 `owes()`,
  14 `owed()` and `deferred()` library callers; test per named site."
- **PF3476** add: "research 105 §3.2.3 R8: only a depth-0 settle places Decided, Deferred-at-body,
  PinRetry and ScxRetry notes; nested ops leave them in the shared scratch; body-level Decided
  set (alt 7) is the fallback."

New rows, filed in pin-fix-rows.md (12-12):

- **PF3479** (P early, after PF3301; research 105 §7.2, sites-review-1 R7/R9): "Convert the
  landed B kinds (OffsetFit, FitWithin, PcurveEdgeGap, BlendNet, PF2828 kept trims, PF3341 face
  notes; ~12-15 mode points in 6 crates) to one `fork_bound` per kind plus named
  `Proofs::accepts` points (`Accepts:` in the kind's doc, counted by L1); `cx.defer`/`defer_at`
  and `let _ = cx.defer_at(..)` (join.rs ~668/687) replaced by `Stamp` exits; bit-identical
  under Prove, Defer and Sample; then `defer`, `defer_at`, `defers()` private to the fork and L3
  covers `defers()` (allow list: scx-tess plan.rs ~61, check D1). meets.rs ~371 (Meet/No on an
  OffsetFit estimate) waits for a ruling under proof-later-review R3."
- **PF3480** (S, the owner 12-12 on exporting sampled results; research 105 §5.3, sites-review-1
  R13): "Export writes sampled/deferred/decided bodies and says so: `scx_cadir::write` and
  `scx_step::write` write a body carrying Basis::Decided/Sampled/Deferred; a
  `NetProof::Deferred` net is written with its estimate (`Approximation { bound: estimate,
  within_aim: false, basis }`) instead of `WriteError::Unbounded` (cadir write.rs ~452), and a
  net with no stated bound is written too (bound INFINITY, `Provenance::unbounded`; Unbounded
  error removed: useful geometry warns, the owner 12-12 'indicate, never reject'); both
  `Written` become `#[must_use]`, output only through `into_parts() -> (Output, Provenance)`;
  `Provenance { sampled, deferred, decided, export: BTreeMap<Owed, usize> }` counted from the
  written entities' bases and surface proof states, `is_certified()`; a 'not certified: <kinds>'
  FILE_DESCRIPTION line (STEP) / model note (cadir) when not certified, Prove output
  byte-identical; tests: Sample body counts = op::decided/deferred/sampled_warnings + marker;
  Prove body empty provenance, no marker; Deferred net written. With PF3474. Swap-time line: the
  adapter takes `Provenance` and shows 'not certified'."
- **PF3481** (P early, with PF2486/PF3462; research 105 §5.4): "`scx_check::Proved<'b>` witness
  (Prove-mode Full check `is_proved`, or F4 all faces Proved) and `write_certified(Proved<'_>,
  ..)` beside `write` in scx-cadir and scx-step, provenance empty by construction: an extra
  certified-only option, never the only export path."

Other text:

- **proof-later-design-1 §7 and swap-time F5**: replace "export waits for the proofs or proves the
  rest itself" with the wording in §5.5.
- **docs/04 row (suggested)**: `| 12-06 | Ruled 12-06 (coordinator), for review | Sample sites
  (research 105 rev 2, sites-review-1 R1-R13): one fork per named site (BoundSite/DecisionSite
  from owed.rs) plus named accepts points; the sampled mark is written when the sampled arm
  starts (note on run), Cx-less layers fork once at their entry with the licence passed down and
  a Sampled error variant; every mod sampled fn takes the fork-only Licence; no mode literals;
  results Decision/Estimate {value, sampled}; Stamp for bound bases; owes() counts Decided;
  notes placed by the outermost op; export writes sampled bodies with a typed Provenance in a
  must_use Written and a not-certified marker in the file, certified-only export an extra opt-in
  option with F4. No consumer refuses a marked result: each accepts, keeps the Basis and warns
  (Brett 12-12, indicate never reject). Prove is strict by design, softened for now only at kinds
  marked pending (no certified path yet), whose results carry the sampled warning and are never
  labelled proved. Accepted. | For: a sampled arm's mark survives whatever its value, side effects or
  errors do, by construction, at no Prove cost; one visible branch per site; no mode generics;
  sampled results export honestly (Brett 12-12); the Prove softening is one visible marker per
  kind, removed as each certifies. Against: return types change at layer entries;
  placement and lent-state rules stay vet; the landed B kinds need a conversion slice (PF3479).
  Open: meets.rs:371 accept-on-estimate (proof-later-review R3). | 105 |`
