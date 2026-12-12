# 105: Sample sites: one branch point, typed so a sampled result cannot pass as proved

Status: design (12-06 row date; written 12-12 by sample-sites-design-1). No kernel code. An
adversarial review follows before PF3301 builds. Trust: scx READ at main c51d865064 (scx-num
`cert.rs` and `cert/owed.rs`, scx-brep `op.rs` (`Cx`, `Scratch`, `Owing`, `settle`,
`deferred`) and `brep.rs` (`Brep::owe`), the landed Defer sites in scx-blend `geom.rs`
(`closing_net`), scx-surface `fit_pcurve.rs` (`EdgeGap`), scx-ssi `march.rs` and
`march/certify.rs`, scx-bodyq `classify.rs`, scx-check `findings.rs`, scx-cadir `write.rs`,
xtask `ledger.rs`), the PF3300 work in progress (`Proofs::Sample`, `defers()`, `samples()`;
seen in its worktree, not merged), research 104, proof-later-design-1 and proof-later-review-1
(coordinator notes), rows PF2486, PF3300-PF3312 and PF3462. Nothing measured. Design JUDGED.

## 0. What is asked

The owner, 12-12, on PF3310: a certified site may keep solidcore's sampled code as its Sample
branch where measured faster, "both the fast mode and the certified path. The code structure
should follow some design which clearly shows where these branches are, and the structure
should also try to make it difficult to accidentally call a sampled path's result certified."

PF3301 turns that into two requirements:

1. **One visible branch point per named site.** Not scattered `if cx.samples()` tests.
2. **Types that keep a sampled result from being taken as certified.** A sampled value becomes
   usable only by recording what it is (`Basis::Decided` for a decision); a consumer that needs
   a proof cannot take it without that.

This note designs both, and how they are tested, how today's code migrates to them, and how they
compose with Defer (PF3300) and F4 (PF2486, PF3462). Words as in proof-later-design-1: **A** =
parity debt (`Basis::Sampled`, every mode), **B** = bound deferral (`Basis::Deferred`, under
Defer and Sample), **C** = sampled decision (`Basis::Decided`, under Sample only).

## 1. The design in one page

- **A registry of sites.** Every B and C kind is a *site*, declared once in `cert/owed.rs` with a
  class. The table generates two closed enums, `BoundSite` and `DecisionSite`. A debt (A) kind
  has no site variant, so it cannot be forked.
- **One fork per site.** The only way to run a non-Prove arm is a fork:
  `proofs.fork_decision(DecisionSite::X, ..)` or `fork_bound(BoundSite::X, ..)`, with the Prove
  arm and the sampled arm side by side in one call. The fork decides which arm runs from the
  mode and the site's class. It is the only code in the kernel that does. A lint holds each site
  to exactly one fork in library code.
- **A licence for sampled code.** The sampled arm gets a `Licence`, a token only a fork makes.
  The only constructor of a sampled value (`Unproved<T>`) is `Licence::unproved`. So a function
  that returns a sampled value cannot be called except from inside its site's fork. This is
  checked by the compiler.
- **Opaque results.** A fork returns `Decision<T>` or `Estimate<T>`, never a bare `T`. Neither
  exposes its value. The exits are:
  - `cx.settle(d, at) -> T`, which notes `Basis::Decided` for the result when the sampled arm
    ran. It is the only exit for a decision that hands back the value.
  - `e.into_parts() -> (T, Option<Basis>)` for a bound. The basis (`Deferred`) goes into the
    record the value makes, as `cx.defer` does today.
  - `.proved() -> Result<T, Unproved<T>>`, for a consumer that may only take a proved value.
  Neither type implements `Weigh`, so a sampled value cannot be kept in the memo un-settled.
- **Certified-only consumers read bases, not hopes.** `Basis::Decided` joins on top. Every
  library `match` over `Basis` must name each variant (lint), so adding Decided forces every
  reader to decide. `Findings::is_proved`, F4, export and the main gate treat Decided as not
  proved (§5). A `Proved<'b>` witness for export is the compile-time end of this chain (§5.3,
  with F4).
- **Twin tests and counts.** Every site names a twin test that runs both arms (§6). The fast
  job counts Decided entities per kind and lists outcome differences against Prove.

What is compile-time, what is lint and what is gate is in §4.

## 2. The registry

### 2.1 Where sites are declared

`cert/owed.rs` keeps one line per kind (union-merged). A B or C kind gains a class after its
pin method. A line without one is a debt (A) kind, which keeps every existing line as it is:

```text
    BlendNet = 176, "blend_net", "solidcore::blend::fillet_section::section::sampled_span_error", bound(in_place);
    PcurveEdgeGap = 179, "pcurve_edge_gap", "solidcore::topology::edgeuse::p3::sampled_trim_raise_distance", bound(in_place);
    FitWithin = 178, "fit_within", "solidcore::nurbs::b_spline_curve::p2::offset_curve_approximation", bound(rerun);
    OffsetFit = 187, "offset_fit", "solidcore::offset::construction::sheets::sampled_offset", bound(rerun);
    MarchCert = 182, "march_cert", "<pin marcher, none certified in either mode>", decision;
    TraceAtSeam = 3, "trace_at_seam", "solidcore::blend::fillet_intersector::FilletIntersector::test_span_accuracy";  // A: unchanged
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

- Two enums, not one `Site` with a class field, so the class is in the type. A decision site
  cannot reach a bound site's exit (§3.4), and the compiler says so.
- The record code and word stay the `Owed`'s. A saved document's `Deferred{blend_net}` reads as
  before. `Decided` is a new *basis* (BasisKind 6, PF3301), not a new kind.
- The site's doc (`cert/owed/<Name>.md`) carries, for a site, `Twin: <crate>::<path>::<test>`
  (research 104 §6.1) and `Measured: <case> Prove <n> / Sample <m> instructions:u, pin
  certified <p> / fast <q>`. The `Measured:` line is the evidence for keeping two paths
  (PF3310: "where measured faster"). `cargo xtask sampled-ledger` prints both. `cargo xtask
  lint` fails a site with no `Twin:` test that exists.
- This replaces proof-later-design-1's ledger columns `debt/bound/decision` and `In place:
  yes|rerun` with the same facts in the table the code is generated from. No second list to
  keep in step.

### 2.2 The mode predicate, once

```rust
impl Proofs {
    /// Whether a bound site's sampled arm runs: under Defer and Sample (`defers()`).
    pub const fn takes_bound(self, _: BoundSite) -> bool { self.defers() }
    /// Whether a decision site's sampled arm runs: under Sample only (`samples()`).
    pub const fn takes_decision(self, _: DecisionSite) -> bool { self.samples() }
}
```

These are private to `cert` (`pub(crate)`). Outside scx-num, the mode-to-arm rule lives in the
fork alone. PF3300's public `defers()` and `samples()` stay for the B sites not converted yet
(§7.2). The lint (§4, L3) forbids new calls of `samples()` outside scx-num `cert` and scx-brep
`op`, and forbids all of them once §7.2 is done.

## 3. The branch point

### 3.1 Licence and Unproved

```rust
// scx-num cert/fork.rs: layer 0, so scx-nurbs, scx-surface and scx-ssi can fork without a Cx.

/// Leave to make a sampled value at one site: made only by a fork, for its sampled arm, and
/// branded by the arm's lifetime so it cannot outlive it. Not Clone, not Copy, no public
/// constructor.
pub struct Licence<'f> {
    site: Site,
    brand: PhantomData<fn(&'f ()) -> &'f ()>, // invariant: no coercion to another arm's licence
}

impl Licence<'_> {
    /// The value the sampled arm computed: the only way to make an `Unproved`.
    pub fn unproved<T>(&self, value: T) -> Unproved<T> { Unproved { value, site: self.site } }
    pub const fn site(&self) -> Site { self.site }
}

/// A value from a sampled arm. No public field, no Deref, no Weigh (it cannot be a memo
/// value), no Display. Its value leaves only through the exits of §3.4.
#[must_use = "a sampled value must be settled (Cx::settle) or recorded (Estimate::into_parts)"]
pub struct Unproved<T> { value: T, site: Site }
```

A sampled arm's code goes in a function whose first parameter is `&Licence<'_>` and that returns
`Unproved<T>` (or `Result<Unproved<T>, E>`). Nothing else can call it: no caller outside a
fork has a licence. Its helpers are private to a `mod sampled` beside the site (vet, §4 V1), so
the pin's sampled code has one caller, the fork.

### 3.2 The two forks

```rust
impl Proofs {
    /// Decision site `site`: under Sample, `sample` (the pin's sampled route) with a licence;
    /// otherwise `prove` (today's certified code, unchanged). `input` goes to whichever runs,
    /// so both arms visibly read the same inputs. `cx` is the caller's context, lent to the arm
    /// (a `Cx`, a `March`, a `(budget, stop)` pair).
    pub fn fork_decision<C, I, T, E>(
        self,
        site: DecisionSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E>;

    /// Bound site `site`: under Defer and Sample, `sample` (the pin's sampled estimate);
    /// otherwise `prove`. As `fork_decision`, giving an `Estimate`.
    pub fn fork_bound<C, I, T, E>(
        self,
        site: BoundSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E>;
}
```

- **Gated sites.** Many sites take the sampled arm only where a cheap test allows. The pcurve gap
  defers a span only where twice the seen distance is within the aim (`fit_pcurve.rs` about line
  2217). For these there is `fork_bound_when` / `fork_decision_when`, with an extra
  `when: impl FnOnce(&mut C, &I) -> Result<bool, E>`. It is asked only where the mode takes the
  site, before either arm runs. That is a route chosen up front, not a retry: the sampled arm
  never "declines" after it has computed (the 12-12 PF2899 ruling's line). The test is part of
  the one fork call, so the site still has one branch point.
- **Cx wrappers.** `Cx::fork_decision(site, input, prove, sample)` and its siblings copy
  `self.settings.proofs` and call the scx-num fork with `self` as `C`. When the sampled arm ran,
  the Cx wrapper also notes the memo tag (`scratch.note_decided()`, or `note_deferred()` for a
  bound, proof-later-design-1 §1 memo), so a memo entry filled across a sampled arm is tagged.
  A fork with no `Cx` (scx-ssi, scx-surface) cannot note the tag. Its `Decision` carries the
  sampled flag up to the first `Cx` holder, and settling there notes the tag (§3.4). Because no
  `T` can be read before settling, no memo `keep` of a value derived from it can come first.
- **Under Prove** the fork is one `match` on a `Copy` enum, then the Prove closure. The sampled
  closure is compiled but never called. The result is `Decision::Proved(t)` (a private variant),
  which `settle` moves out. Expected cost: unmeasurable. PF3301 measures it on a fork-heavy case
  (§9).
- **Nested forks.** An arm may call code that forks again. The inner result is settled by
  whoever holds the `Cx` (both kinds are then noted), or carried out inside the outer arm's
  `Unproved` through `Decision::map` (§3.4). It is never unwrapped in between.
- **Refusals from a sampled arm** pass out as the op's typed refusal, unmarked: the `E` type is
  the op's own. The application re-runs a feature refused under Sample under Prove (the pin's
  `eval.rs` CertifiedRetry, an app choice on a recorded mode, research 104 §3.4). The fast job
  lists every Sample refusal that Prove builds (`SAMPLE_KNOWN`, research 104 §5 "no Sample-only
  capability"). Open question Q1 (§11).

### 3.3 The results

```rust
/// A decision site's answer: proved (the Prove arm ran) or sampled (the sampled arm ran).
#[must_use = "settle it (Cx::settle) or take it only if proved (Decision::proved)"]
pub struct Decision<T>(Arm<T>);
/// A bound site's answer.
#[must_use = "record its basis (Estimate::into_parts) or take it only if proved"]
pub struct Estimate<T>(Arm<T>);
enum Arm<T> { Proved(T), Sampled(Unproved<T>) } // private

impl<T> Decision<T> {
    /// The value if the Prove arm ran; the sampled one back otherwise (for a consumer that must
    /// not take it, e.g. a decision under R3 reading only proved values).
    pub fn proved(self) -> Result<T, Unproved<T>>;
    /// Whether the sampled arm ran (its value stays hidden).
    pub const fn is_sampled(&self) -> bool;
    /// A value computed from this one, still a Decision of the same site.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Decision<U>;
    /// Two answers as one: sampled if either is, naming the lesser site (as Basis::join).
    pub fn zip<U>(self, other: Decision<U>) -> Decision<(T, U)>;
}
// Estimate<T>: the same, plus into_parts (§3.4).
```

There is no public constructor of `Decision` or `Estimate`. A `Decision::Proved` made anywhere
but the fork would be the hole Brett names (a sampled value wrapped as proved), so it cannot be
written.

### 3.4 The exits

| exit | for | what it records | crate |
|---|---|---|---|
| `cx.settle(d: Decision<T>, at: Option<Entity>) -> T` | a decision whose result entity is known | when sampled: an `Owing { owed, at, basis: Decided }` note, which `settle` (op.rs) places on the result, and the memo tag | scx-brep |
| `cx.settle_pending(d) -> (T, Pending)`, then `cx.place(p, entity)` | a decision whose entity is made after its value is used (an edge built from a sampled branch) | the note at once, at the body; `place` moves it to the entity. A pending note never placed stays on the body (over-marking is safe, research 104 §8.10) | scx-brep |
| `e.into_parts() -> Parts<T> { value, basis: Option<Basis> }` | a bound, Cx-less | `basis = Some(Deferred { owed })` when sampled, which the caller writes into the record the value makes (as `cx.defer` returns it today) | scx-num |
| `cx.settle_bound(e, at) -> (T, Option<Basis>)` | a bound whose estimate no record carries (today's `defer_at`) | `into_parts` plus an `Owing { Deferred }` note at `at` | scx-brep |
| `.proved()` | a consumer that needs a proof | nothing: the sampled value is handed back unused | scx-num |

- **No Cx-less exit for a decision.** `Decision` has no `into_parts`. A decision travels up as
  `Decision<T>` (or as a `Decision`-typed field of the result struct, §8.1) to the first `Cx`
  holder. That is a compile-time rule: lower layers cannot drop the mark.
- **Under Prove an `Arm::Sampled` cannot occur** (the fork's one match). If one ever reached
  `settle` (a bug: a memo or a stored value carried it across modes), `settle`
  `debug_assert!`s the mode and, in release, still records `Decided`. The main gate then fails
  the case ("Prove results carry no Decided"), so it is never dropped silently.
- **Placement of Decided** (a change to `Brep::owe`). Today a note lands on "the first edge that
  owes nothing" (brep.rs 454), so a face whose edges all owe would lose it. A Decided note is
  placed on the entity, or the face's first edge, *whatever it owes*. The join (Decided above
  Sampled) raises it there. A decision is never dropped for want of a free edge.

## 4. What holds by type, by lint, by gate

| risk | guard | kind |
|---|---|---|
| sampled code run on a Prove path | its function needs a `&Licence`, which only a fork makes, and only when the mode takes the site | compile |
| a debt (A) kind forked as a site | `fork_*` take `BoundSite`/`DecisionSite`; A kinds have no variant | compile |
| a sampled value read without a record | `Unproved`, `Decision` and `Estimate` hide their value; exits record | compile |
| a decision's mark dropped in a lower layer | `Decision` has no Cx-less exit | compile |
| a sampled value kept in the memo un-settled | no `Weigh` impl for the three types | compile |
| a sampled value wrapped as proved | no public constructor of `Decision`/`Estimate`/`Arm::Proved` | compile |
| a `Basis` reader that ignores Decided | L5: no wildcard arm in a library `match` over `Basis` outside `cert` | lint |
| two branch points for one site | L1: each `BoundSite::X` / `DecisionSite::X` is the first argument of exactly one `fork_*` call in library code | lint |
| scattered mode tests | L3: no `samples()` outside scx-num `cert`, scx-brep `op` and tests (later also `defers()`, §7.2) | lint |
| `Basis::Decided` written by hand | L4: `Basis::Decided` built only in scx-brep `op` (settle) and scx-record (reading a body) | lint |
| a site with no twin | L6: each site's doc names a `Twin:` test that exists | lint |
| sampled code hidden inside the closure | L7: a sampled closure's body is one call of a function taking the licence | lint |
| a sampled value leaked through a `map` closure's captures | V2: vet reads every `map` on a `Decision` | vet |
| sampled helpers called from elsewhere | V1: the sampled arm's helpers are private to `mod sampled` | vet |
| a `Basis` from `into_parts` discarded (`let Parts { value, .. }`) | V3: vet, plus the B gate (Defer result carries Deferred where the sampled arm ran: the fast job's identity rule, research 104 §3.3) | vet + gate |
| a decision reading a Deferred estimate F4 cannot prove (review R3) | the reader asks its input under Prove up front (`cx.proving(..)`, §8.2), or takes `.proved()` values only; checked by the fast job's rule that Defer keeps Prove's decisions | gate |
| a Prove op reading an upstream Sample body (mixed modes) | mode per document (R7); Prove results carrying Decided fail the main gate | gate |

L1-L7 are syn scans in xtask beside `ledger.rs`, which already walks library code for `Owed::X`
sites (`cx.defer`, `Basis::Deferred`). L1 replaces the ledger's syntactic search for deferred
sites with "the fork call that names the site".

## 5. Certified-only consumers

### 5.1 The basis

`Basis::Decided { owed }` (PF3301; BasisKind 6, word `decided`). Join: **Decided > Sampled >
Deferred > rest**, each the lesser kind of two (proof-later-design-1 §1). A new helper is the one
question certified-only readers ask:

```rust
impl Basis {
    /// The proved certificate, if the accuracy is a proved bound: Certified only. Every other
    /// basis (Measured, Unproven, Stated, Sampled, Deferred, Decided) gives None.
    pub const fn proof(&self) -> Option<Cert>;
    /// The decision kind, where a sampled decision made or touched this entity.
    pub const fn decided(&self) -> Option<Owed>;
}
```

### 5.2 Readers

| consumer | reads | Decided means |
|---|---|---|
| main gate (Prove) | `op::decided(&body)` and `op::deferred(&body)` on every built case | must be empty (no extra build) |
| `Findings::unchecked` / `is_proved` | every Decided entity is listed under **every** mode, Prove included: a Prove-mode check proves gaps, but a missed crossing leaves nothing to check | `is_proved()` false |
| F4 `scx_ops::prove` (PF2486) | `Owed::site()`: bound in place → prove; bound rerun → `Rerun`; decision → `Rerun` | the face answers `Rerun` |
| export (scx-cadir `write`) | as for `NetProof::Deferred` today (write.rs 452: unbounded, refused) | refused unless the caller passed a `Proved` witness (§5.3) |
| `Done` report | `decided_warnings(&body)` beside `sampled_warnings`: `WarningKind::Decided { owed }` per entity | the app shows "not certified" |
| SolidCraft adapter | `op::decided` per feature | re-run the feature under Defer, then F4 (proof-later-design-1 §3) |

### 5.3 The witness (compile-time end, with F4)

```rust
// scx-check
/// A body shown proved: a Prove-mode Full check found it clean with nothing unchecked
/// (Findings::is_proved), or F4 proved every face. Borrowing the body, so it cannot drift.
pub struct Proved<'b> { body: &'b Brep }
pub fn proved<'b>(body: &'b Brep, cx: &mut Cx<'_>) -> Result<Proved<'b>, NotProved>;
```

An export that promises certified output (the pin's `prove_for_export`, F5) takes
`Proved<'_>`, not `&Brep`, so it cannot be called on an unproved body. This is the consumer
side of Brett's ask in types. It changes a public signature, so it belongs with F4 and PF3462
(the "certified is shown to users" rows, P early), not with PF3301. Until then export refuses at
run time, as it does for Deferred nets.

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

### 6.2 Corpus (the fast job)

- Runs under `SCX_DIFFTEST_PROOFS=sample` on every branch that touches a fork (review R8 path
  filter: a diff naming `fork_decision`, `fork_bound` or `cert/owed.rs` site lines).
- Per case: `agreement(prove_result, sample_result)` against the Prove count file. Rules from
  research 104 §6.2: no notes → identical; notes → Full clean or named refusal, differences only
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
   Certified, and the kind gets `Unused:` or is removed by the ledger's rule.
2. **Two paths** (only with a `Measured:` line showing the sampled code faster on the site's
   cases, Prove vs Sample, with the pin's numbers):
   - classify the site B or C by proof-later-design-1 §1's rule (does the sampled code change
     only a recorded number, decisions unchanged? then B, else C), and add the class to the
     kind's `owed.rs` line;
   - move the pin code into `mod sampled` behind a `&Licence` function returning `Unproved`;
   - write the one fork, Prove arm = the new certified code, sampled arm = that function;
   - replace the site's `Basis::Sampled { owed: X }` writes with the fork's exits;
   - add the twin test.
   Saved documents keep reading `Sampled{X}` (the record word is the basis's; the kind's code is
   unchanged). §8.3 sketches TraceAtSeam this way.

### 7.2 The landed B sites: convert to `fork_bound` (one slice after PF3301)

The deferred sites `cargo xtask sampled-ledger` lists today (BlendNet in `closing_net`,
PcurveEdgeGap in `EdgeGap`, FitWithin in the revolved meridian, OffsetFit in the offset nets,
the PF2828 kept trims, the PF3341 face notes) become `fork_bound` calls. Each `defers()` test and
each `cx.defer(owed)` / `cx.defer_at` at them goes. Results are bit-identical under all three
modes; that is the slice's test. After it, `cx.defer`, `cx.defer_at` and `defers()` are private
to the fork, and L3 covers `defers()` too. Mechanical, about 8 sites. The ~115 non-test
`Proofs::Defer` mentions are mostly docs and `proofs` passed through, which PF3300 already
rewrites to the predicates.

Not converted: the check's D1 (`DeferredRecords::TakeStated`, fast-check-1). It makes no value.
It decides how a check reads records already Deferred, and lists them in `Findings::unchecked`.
It stays a `cx.proves()` test inside scx-check, named in L3's allow list.

### 7.3 PF3302-PF3306 (the first C sites)

They are written in this shape from the start. PF3301 builds the plumbing and one constructed
site in scx-brep's tests. No production site lands before it (proof-later-design-1 §8).

## 8. Sketches on real sites

### 8.1 MarchCert (C, PF3302): scx-ssi, no Cx, a long path to the caller

Today (`march.rs` about line 3408): `let (vs, certificate) = self.certify(vs, closed)?;`, and
`assemble` builds a `Branch`. The marcher proves every span.

```rust
// scx-ssi general/march.rs
let branch = self.proofs.fork_decision(
    DecisionSite::MarchCert,
    self,                                     // the March, lent to the arm that runs
    (vs, ends, closed, swap, at),             // one input, read by whichever arm runs
    |m, (vs, ends, closed, swap, at)| {       // Prove: today's code, unchanged
        let (vs, cert) = m.certify(vs, closed)?;
        assemble(&vs, ends, closed, cert, swap, at)
    },
    |m, lic, (vs, ends, closed, swap, at)| sampled::march_cert(m, lic, vs, ends, closed, swap, at),
)?;                                           // Decision<Branch>

// scx-ssi general/march/sampled.rs: research 99 §9.1a option (c), the pin's route (its marcher
// proves no span): marched vertices kept, no knot-line, turn or middle vertices, span error
// sampled. Private helpers; one caller.
pub(super) fn march_cert(
    m: &mut March<'_, '_>, lic: &Licence<'_>, vs: Vec<Vert>, /* .. */
) -> Result<Unproved<Branch>, SsiError> {
    let cert = m.sampled_span_error(&vs);
    assemble(&vs, ends, closed, cert, swap, at).map(|b| lic.unproved(b))
}
```

The result struct carries it typed. `Marched.branches: Vec<Branch>` becomes
`Vec<Decision<Branch>>`, so every reader of `.branches` must settle. The compiler lists them
(the PF3302 slice counts them; most are `Cx` holders in scx-boolean, scx-blend and scx-offset).
At the boolean's imprint, where the edge is made after the curve is used:

```rust
// scx-boolean imprint.rs
let (branch, pending) = cx.settle_pending(branch);   // noted Decided at the body now
let e = draft.add_edge(branch.curve(), /* .. */)?;
cx.place(pending, Entity::Edge(e));                   // and moved to the edge it made
```

Under Prove: `fork_decision` takes the first closure, `settle_pending` moves the value, and
`place` does nothing (no note). Bit-identical, by construction.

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
        &mut (budget, stop),
        p,
        |(b, s), p| point_class_cast(body, p, RAYS, len, b, s),      // Prove: today's loop
        |(b, s), lic, p| sampled::point_class(lic, body, p, len, b, s), // the pin's add_sampled_roots ray (#25788)
    )
}
```

- The public `point_class` (apps, picking) is not a fork and is not changed: it calls
  `point_class_cast` directly. A Prove arm is an ordinary certified function, and anyone may
  call it. Only the sampled arm needs a licence. So one implementation, and the public Prove
  API is untouched.
- The boolean's classify holds the `Cx` and settles at the face it classified:
  `let class = cx.settle(point_class_in(..)?, Some(Entity::Face(f)));`. A Boolean that kept the
  face because of a sampled "inside" therefore marks it (research 104 §3.2 rule 1).
- R3 in this shape: a site that must decide on proved inputs only, such as a later step that
  needs certified containment, calls `point_class_cast` (the Prove arm), not `point_class_in`.
  The route is chosen up front, by which function is called, not by catching an unproved value.
  The general form for code that forks deeper is `cx.proving(|cx| ..)`, a scoped `Cx` whose
  settings say Prove (the PF2539 Turn(Mitre) precedent, which forces its nets to prove).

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

After §7.2 (B converted):

```rust
let (net, basis) = match self.sampled_net() {
    // A: parity debt, every mode, no fork (no certified route yet)
    Some(owed) => (self.build(Blend::to_nurbs_sampled, open, budget, stop)?, Some(Basis::Sampled { owed })),
    // B: the one BlendNet branch point
    None => {
        let Parts { value, basis } = self.proofs.fork_bound(
            BoundSite::BlendNet,
            &mut (budget, stop),
            open,
            |(b, s), open| self.build(Blend::to_nurbs_across, open, b, s),
            |(b, s), lic, open| sampled::blend_net(lic, self, open, b, s), // was to_nurbs_deferred
        )?.into_parts();
        (value, basis)
    }
};
```

After TraceAtSeam (A, code 3) is certified with its pin code measured faster (PF3310, §7.1
item 2), the kind gains `bound(in_place)` and the A arm splits:

```rust
    Some(Owed::TraceAtSeam) => {
        let Parts { value, basis } = self.proofs.fork_bound(
            BoundSite::TraceAtSeam,
            &mut (budget, stop),
            open,
            |(b, s), open| self.build(Blend::to_nurbs_across_seam, open, b, s), // the new proof
            |(b, s), lic, open| sampled::seam_net(lic, self, open, b, s),       // the pin's, kept: faster
        )?.into_parts();
        (value, basis)
    }
    Some(owed) => /* other debt kinds as before */,
```

Under Prove the seam net is now Certified (that is the certification). Under Defer and Sample it
is the pin's sampled net, recorded `Deferred { trace_at_seam }`, which F4 proves in place. Each
site has one fork, which is visible in the code, and the A arm that remains is plainly the debt.

## 9. Costs

- **Prove:** a fork adds one match on `Proofs` (Copy) and one enum wrap and unwrap per call. On
  `fork_*_when` the `when` closure does not run under Prove. Expected under 0.1% on any case.
  PF3301 measures it on MarchCert's constructed twin and on one boolean corpus case.
  instructions:u, test profile with debug-assertions off, the pin's op on the same case (one call
  per process). If it shows, the fork is `#[inline]` and `Arm` niche-packs.
- **Defer/Sample:** each site's slice measures Prove vs Sample op-only on its cases against the
  pin's `Rigor::Certified` and `Rigor::Fast` (research 104 §6.3). The `Measured:` line records
  it. A sampled arm not faster than the Prove arm is not landed (one path).
- **Build time:** no generics beyond the closures, which are monomorphised once per site. No mode
  type parameter runs through the kernel (§10, alternative 4).

## 10. Alternatives

1. **`if cx.samples()` at the site plus `cx.decide_at(owed, at)`** (research 104 §2.2,
   proof-later-design-1 §1). This is the smallest change. But the branch point is a convention,
   the sampled value is a bare `T`, and forgetting `decide_at` is found only by the corpus
   identity gate on cases that reach the site. This is what Brett asked to move past. Rejected.
2. **A macro** (`sample_site! { MarchCert => prove { .. } sample { .. } }`). It is as visible as
   the fork. But the arms become macro tokens, which syn does not parse (the ledger already has
   to special-case `Owed::X` in macro tokens, ledger.rs 219), and rust-analyzer and clippy see
   less. Rejected. The function form gives the same one line per site.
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
   debug builds and only on paths tests reach. Rejected: wrapping the value is the compile-time
   form.
6. **Record-level only** (the bases plus the fast job's identity gate, as today for B). This is
   kept as the backstop (§4 gate rows), but it does not meet "make it difficult" at the site.

## 11. Self-review and open questions (for the adversarial reviewer)

1. **Q1: sampled refusals.** A sampled arm's `Err` leaves unmarked (§3.2). The app re-runs Sample
   refusals under Prove, and the fast job lists them. Should `fork_decision` instead return
   `Result<Decision<T>, Decision<E>>`, so a sampled refusal is typed as one? That is stronger
   but changes every op's error path at a fork. Default: no; the mode is on the request, so the
   app knows any Sample refusal may be sampled.
2. **`map` closures can leak** the value through captured `&mut` state (V2). A `fn(T) -> U`
   pointer would close this, but it is awkward (no captures at all). Vet only, for now.
3. **Return-type churn** along MarchCert's path: every reader of `Marched.branches` changes.
   That is intended (each reader then knows), but the slice may find many. Measure the count in
   PF3302 before building. If it is large, the fork moves up to `general::intersect`'s
   per-branch loop so the churn stops there.
4. **`settle_pending` over-marks** at the body until placed. A body-level Decided means "re-run
   this feature", which is right but coarse. Vet checks every pending is placed on the path that
   makes the entity.
5. **Two site enums** cost a little ergonomics (`Owed::site()` gives an enum of enums). This is
   accepted for the compile-time class split (no Cx-less exit for decisions).
6. **R3 stays a gate, not a type.** A Defer-mode decision reading an `Estimate`'s value after
   `into_parts` is legal code. The fast job's "Defer keeps Prove's decisions" rule and vet catch
   it. A type form (an `Estimated<T>` that decisions cannot read) would need every bound value
   to stay wrapped in records too. That is out of scope.
7. **L1 "one fork per site"** forbids one sampled function serving two call shapes. Such a site
   is two kinds (two codes) sharing one `mod sampled` function, which keeps the counts honest
   per caller.

## 12. Row text (for the coordinator; numbers from the coordinator)

- **PF3301** add after STRUCTURE: "Built per research 105: `BoundSite`/`DecisionSite` generated
  from `cert/owed.rs` class column (`bound(in_place|rerun)`, `decision`; replaces the ledger
  class columns); `Proofs::fork_bound`/`fork_decision` (+ `_when`) in scx-num `cert/fork.rs` with
  `Licence`, `Unproved`, `Decision`, `Estimate` (no Weigh, no public constructors); `Cx` fork
  wrappers note memo tags; exits `Cx::settle`, `settle_pending`/`place`, `settle_bound`,
  `Estimate::into_parts`, `.proved()`; `Brep::owe` places Decided whatever the edge owes;
  `Basis::proof()`/`decided()`; `decided_warnings`; `Findings::unchecked` lists Decided under every
  mode; lints L1-L7 (research 105 §4); one constructed twin site in scx-brep tests; Prove cost of
  a fork measured (§9)."
- **New (P early, after PF3301)**: "Convert the landed B sites (BlendNet, PcurveEdgeGap,
  FitWithin, OffsetFit, PF2828 kept trims, PF3341 notes) to `fork_bound` (research 105 §7.2);
  bit-identical under Prove, Defer and Sample; then `cx.defer`, `defer_at`, `defers()` private to
  the fork and L3 covers `defers()`."
- **New (P early, with PF2486/PF3462)**: "`scx_check::Proved<'b>` witness (Prove-mode Full check
  `is_proved`, or F4 all faces Proved); certified export takes `Proved<'_>` (research 105 §5.3);
  swap-time line in swap-time-solidcraft.md (F5)."
- **PF3302, PF3304, PF3305, PF3306** add: "as a `fork_decision` (or `fork_bound` if classified B)
  per research 105 §8; twin test named in the kind's doc; PF3302 counts `Marched.branches`
  readers first (§11.3)."
- **PF3310** add: "per research 105 §7.1 item 2: two paths only with a `Measured:` line (Prove vs
  Sample and the pin's certified/fast numbers); else one path."
- **docs/04 row (suggested)**: `| 12-06 | Ruled 12-06 (coordinator), for review | Sample sites
  (research 105): one fork per named site (BoundSite/DecisionSite from owed.rs), sampled code
  behind a fork-only Licence, results opaque (Decision/Estimate) until settled with
  Basis::Decided/Deferred; lints L1-L7; Proved witness for export with F4. Accepted. | For:
  compile-time guard that sampled code runs only at its fork and its value is recorded before
  use; one visible branch per site; no mode generics. Against: return types change along forked
  paths; R3 and map leaks stay gate/vet. Open: sampled refusals typed (Q1). | 105 |`
