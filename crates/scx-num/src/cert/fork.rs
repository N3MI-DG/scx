// Written for solidcorex. Apache-2.0.
//! Sample sites (research 105 §3, row PF3301): the one branch point of each named site, the
//! licence its sampled code needs, and the results that carry the sampled arm's mark.
//!
//! - A site is a [`BoundSite`] or a [`DecisionSite`], generated from the class column of
//!   `cert/owed.rs`. A debt kind (class `pending`) has no site and cannot be forked.
//! - The only way to run a site's sampled arm is its fork ([`Proofs::fork_decision`],
//!   [`Proofs::fork_bound`] and their `_when` and `_noting` forms): the Prove arm and the sampled
//!   arm side by side in one call, the mode picking which runs.
//! - The sampled arm gets a [`Licence`], which only a fork makes and which cannot outlive the
//!   arm; the only constructor of a sampled value is [`Licence::unproved`]. Every function of a
//!   site's `mod sampled` takes `&Licence<'_>`, so no sampled helper can be called from a Prove
//!   arm.
//! - A fork returns a [`Decision`] or an [`Estimate`], never a bare value. Its value leaves only
//!   through an exit that hands its mark on: [`Decision::settle_with`] (the `Cx` holder's
//!   `settle`, in scx-brep), [`Estimate::into_parts`] (a `#[must_use]` [`Stamp`] with the
//!   bound's basis).
//! - A Cx-less fork wraps a sampled arm's refusal with [`MarkSampled::sampled`], so a catch in
//!   the layer cannot take it for an ordinary one (R3). A `_noting` fork (a holder that notes
//!   the mark when the arm starts, scx-brep's `Cx`) leaves the error as it is: its note already
//!   marks the result.
//!
//! Indicate, never reject (the owner, 12-12): nothing here refuses a sampled value. The types
//! only keep it from being labelled proved.

use core::fmt;
use core::marker::PhantomData;

use super::{Basis, BoundSite, Cert, DecisionSite, Owed, Proofs};

/// A named sample site: a bound or a decision (research 105 §2.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Site {
    /// A bound site: the sampled arm states its own estimate in place of a proved bound,
    /// recorded [`Basis::Deferred`].
    Bound(BoundSite),
    /// A decision site: the sampled arm picks a branch by the pin's samples, recorded
    /// [`Basis::Decided`].
    Decision(DecisionSite),
}

impl Site {
    /// The kind the site's mark records.
    #[must_use]
    pub const fn owed(self) -> Owed {
        match self {
            Self::Bound(b) => b.owed(),
            Self::Decision(d) => d.owed(),
        }
    }

    /// The basis the site's mark records: [`Basis::Deferred`] for a bound,
    /// [`Basis::Decided`] for a decision.
    #[must_use]
    pub const fn basis(self) -> Basis {
        match self {
            Self::Bound(b) => Basis::Deferred { owed: b.owed() },
            Self::Decision(d) => Basis::Decided { owed: d.owed() },
        }
    }
}

/// Leave to make a sampled value at one site: made only by a fork, for its sampled arm, and
/// branded by the arm's lifetime so it cannot outlive it. Not `Clone`, not `Copy`, no public
/// constructor, no `Default`.
pub struct Licence<'f> {
    site: Site,
    // invariant in 'f: no coercion to another arm's licence
    brand: PhantomData<fn(&'f ()) -> &'f ()>,
}

impl fmt::Debug for Licence<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Licence").field("site", &self.site).finish()
    }
}

impl Licence<'_> {
    /// The value the sampled arm computed: the only way to make an [`Unproved`].
    pub const fn unproved<T>(&self, value: T) -> Unproved<T> {
        Unproved {
            value,
            site: self.site,
        }
    }

    /// The site the licence is for.
    #[must_use]
    pub const fn site(&self) -> Site {
        self.site
    }
}

/// A value from a sampled arm. No public field, no `Deref`, no `Display`: its value leaves
/// only through the fork, which turns it into a marked [`Decision`] or [`Estimate`].
#[must_use = "return it from the sampled arm"]
#[derive(Debug)]
pub struct Unproved<T> {
    value: T,
    site: Site,
}

impl<T> Unproved<T> {
    /// A value computed from this one, still unproved and of the same site: for a sampled
    /// helper whose answer the arm reads into the fork's value (its value still leaves only
    /// through the fork).
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Unproved<U> {
        Unproved {
            value: f(self.value),
            site: self.site,
        }
    }
}

/// Where a `_noting` fork's holder wrote the site's note when the sampled arm started (an
/// index into its own list of notes, scx-brep's scratch).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NoteId(pub usize);

/// Which site's sampled arm ran, and, for a `_noting` fork, the note its holder wrote on run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mark {
    site: Site,
    note: Option<NoteId>,
}

impl Mark {
    /// The site whose sampled arm ran.
    #[must_use]
    pub const fn site(&self) -> Site {
        self.site
    }

    /// The note the holder wrote when the arm started; `None` for a Cx-less fork, whose
    /// settling writes it.
    #[must_use]
    pub const fn note(&self) -> Option<NoteId> {
        self.note
    }
}

/// A decision site's answer, with the mark of the sampled arm if it ran (research 105 §3.3).
#[must_use = "settle it (Cx::settle): its mark must reach the result"]
#[derive(Debug)]
pub struct Decision<T> {
    value: T,
    sampled: Option<Mark>,
}

impl<T> Decision<T> {
    /// A result from a path that never samples. No mark.
    pub const fn certain(value: T) -> Self {
        Self {
            value,
            sampled: None,
        }
    }

    /// Whether a sampled arm ran (its value stays hidden until settled). A query: a reader
    /// that wants a proved input asks its input under Prove up front; it never discards this
    /// one.
    #[must_use]
    pub const fn is_sampled(&self) -> bool {
        self.sampled.is_some()
    }

    /// The sampled arm's mark, if it ran.
    #[must_use]
    pub const fn mark(&self) -> Option<Mark> {
        self.sampled
    }

    /// A value computed from this one, keeping the mark. Under a `_noting` fork the note is
    /// written already, so a value `f` captures is marked whatever it does with it.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Decision<U> {
        Decision {
            value: f(self.value),
            sampled: self.sampled,
        }
    }

    /// Two answers as one: marked if either is (the lesser site's mark where both are; a
    /// `_noting` fork's notes are both written already).
    pub fn zip<U>(self, other: Decision<U>) -> Decision<(T, U)> {
        Decision {
            value: (self.value, other.value),
            sampled: lesser(self.sampled, other.sampled),
        }
    }

    /// The value, after `record` has taken the mark where the sampled arm ran: the exit of a
    /// holder that records it (scx-brep's `Cx::settle`). `record` is not called for an
    /// unmarked decision.
    pub fn settle_with(self, record: impl FnOnce(Mark)) -> T {
        if let Some(m) = self.sampled {
            record(m);
        }
        self.value
    }
}

/// A bound site's answer, with the mark of the sampled arm if it ran (research 105 §3.3).
#[must_use = "record its basis (Estimate::into_parts)"]
#[derive(Debug)]
pub struct Estimate<T> {
    value: T,
    sampled: Option<Mark>,
}

impl<T> Estimate<T> {
    /// A result from a path that never samples. No mark.
    pub const fn certain(value: T) -> Self {
        Self {
            value,
            sampled: None,
        }
    }

    /// Whether the sampled arm ran.
    #[must_use]
    pub const fn is_sampled(&self) -> bool {
        self.sampled.is_some()
    }

    /// The sampled arm's mark, if it ran.
    #[must_use]
    pub const fn mark(&self) -> Option<Mark> {
        self.sampled
    }

    /// A value computed from this one, keeping the mark.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Estimate<U> {
        Estimate {
            value: f(self.value),
            sampled: self.sampled,
        }
    }

    /// The value and the stamp of its basis: [`Basis::Deferred`] naming the site where the
    /// sampled arm ran, none otherwise. The stamp is `#[must_use]`: the record the estimate
    /// lands on takes it (R9).
    pub fn into_parts(self) -> (T, Stamp) {
        let basis = self.sampled.map(|m| m.site.basis());
        (self.value, Stamp { basis })
    }

    /// The value, after `record` has taken the mark where the sampled arm ran, and the stamp:
    /// the exit of a holder that records a bound no record carries (scx-brep's
    /// `Cx::settle_bound`).
    pub fn settle_with(self, record: impl FnOnce(Mark)) -> (T, Stamp) {
        if let Some(m) = self.sampled {
            record(m);
        }
        self.into_parts()
    }
}

/// The basis a bound's record takes from its site (research 105 §3.4, R9): which proof was
/// skipped, if any. No public field; a record reads it with [`Stamp::into_basis`] or
/// [`Stamp::join`], which consume it.
#[must_use = "a stamp is the record's basis: give it to the record (into_basis or join)"]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stamp {
    basis: Option<Basis>,
}

impl Stamp {
    /// The stamp of a bound Prove code certified itself.
    pub const fn certified(cert: Cert) -> Self {
        Self {
            basis: Some(Basis::Certified(cert)),
        }
    }

    /// Whether the site's sampled arm ran (the stamp is [`Basis::Deferred`]).
    #[must_use]
    pub const fn is_deferred(&self) -> bool {
        matches!(self.basis, Some(Basis::Deferred { .. }))
    }

    /// The basis the record takes: `None` where the estimate is the Prove arm's and nothing
    /// is owed.
    #[must_use]
    pub const fn into_basis(self) -> Option<Basis> {
        self.basis
    }

    /// `basis` with the stamp joined to it ([`Basis::join`]): a deferred stamp makes it
    /// Deferred, unless it owes more already.
    #[must_use]
    pub fn join(self, basis: Basis) -> Basis {
        self.basis.map_or(basis, |s| basis.join(s))
    }
}

/// An error type that can cross a Cx-less fork: a sampled arm's `Err` is wrapped, so a catch
/// in the layer never takes it for a Prove refusal (research 105 §3.2.2, R3).
pub trait MarkSampled: Sized {
    /// `inner`, refused by the sampled arm of `site`.
    fn sampled(site: Site, inner: Self) -> Self;

    /// The site and the inner refusal where this is a sampled arm's ([`MarkSampled::sampled`]);
    /// otherwise `Err(self)`. A holder's `settle_err` notes the mark and goes on with the
    /// inner refusal.
    ///
    /// # Errors
    ///
    /// `self` where it is no sampled arm's refusal.
    fn unmark(self) -> Result<(Site, Self), Self>;
}

impl MarkSampled for core::convert::Infallible {
    fn sampled(_: Site, inner: Self) -> Self {
        match inner {}
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self {}
    }
}

/// Where a fork runs its arm: under the mode, the site taken and the gate allows it.
#[allow(clippy::too_many_arguments)]
fn run<C, I, T, E>(
    takes: bool,
    site: Site,
    cx: &mut C,
    input: I,
    when: impl FnOnce(&mut C, &I) -> Result<bool, E>,
    note: impl FnOnce(&mut C, Site) -> Option<NoteId>,
    prove: impl FnOnce(&mut C, I) -> Result<T, E>,
    sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    wrap: impl FnOnce(Site, E) -> E,
) -> Result<(T, Option<Mark>), E> {
    if !takes || !when(cx, &input)? {
        return prove(cx, input).map(|v| (v, None));
    }
    // note on run (R1): before the sampled arm starts, so whatever it does is marked
    let note = note(cx, site);
    let licence = Licence {
        site,
        brand: PhantomData,
    };
    match sample(cx, &licence, input) {
        Ok(u) => Ok((u.value, Some(Mark { site: u.site, note }))),
        Err(e) => Err(wrap(site, e)),
    }
}

/// The lesser of two marks, for a [`Decision::zip`].
fn lesser(a: Option<Mark>, b: Option<Mark>) -> Option<Mark> {
    match (a, b) {
        (Some(a), Some(b)) => Some(if b.site < a.site { b } else { a }),
        (a, b) => a.or(b),
    }
}

impl Proofs {
    /// Whether a bound site's sampled arm runs: under [`Proofs::Defer`] and [`Proofs::Sample`].
    #[must_use]
    pub(crate) const fn takes_bound(self, _: BoundSite) -> bool {
        self.defers()
    }

    /// Whether a decision site's sampled arm runs: under [`Proofs::Sample`] only.
    #[must_use]
    pub(crate) const fn takes_decision(self, _: DecisionSite) -> bool {
        self.samples()
    }

    /// An acceptance point of `site` (research 105 §2.2): whether a reader may take a record
    /// whose basis is the site's [`Basis::Deferred`] as stated, under [`Proofs::Defer`] and
    /// [`Proofs::Sample`], instead of asking it proved. Named in the site's doc (`Accepts:`).
    #[must_use]
    pub fn accepts(self, site: BoundSite, basis: &Basis) -> bool {
        self.takes_bound(site) && basis.deferred() == Some(site.owed())
    }

    /// Decision site `site`, Cx-less (research 105 §3.2): under [`Proofs::Sample`], `sample`
    /// (the pin's sampled route) with a licence; otherwise `prove` (the certified code).
    /// `input` goes to whichever runs; `cx` is the layer's own state, made for the call (vet
    /// V2: never a caller's `&mut`). A sampled refusal is wrapped ([`MarkSampled::sampled`]).
    ///
    /// # Errors
    ///
    /// The arm's that ran.
    pub fn fork_decision<C, I, T, E: MarkSampled>(
        self,
        site: DecisionSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E> {
        self.fork_decision_when(site, cx, input, |_, _| Ok(true), prove, sample)
    }

    /// [`Proofs::fork_decision`] where the sampled arm runs only where `when` allows it,
    /// asked before either arm runs and only where the mode takes the site: a route chosen up
    /// front, never a retry (the sampled arm does not decline after it computed).
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    pub fn fork_decision_when<C, I, T, E: MarkSampled>(
        self,
        site: DecisionSite,
        cx: &mut C,
        input: I,
        when: impl FnOnce(&mut C, &I) -> Result<bool, E>,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E> {
        let takes = self.takes_decision(site);
        let site = Site::Decision(site);
        run(
            takes,
            site,
            cx,
            input,
            when,
            |_, _| None,
            prove,
            sample,
            E::sampled,
        )
        .map(|(value, sampled)| Decision { value, sampled })
    }

    /// [`Proofs::fork_decision_when`] for a holder that notes the mark when the sampled arm
    /// starts (scx-brep's `Cx`, note on run, R1): `note` runs just before the arm and its id
    /// rides in the mark. A sampled refusal is not wrapped: the note marks the result already.
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    #[allow(clippy::too_many_arguments)]
    pub fn fork_decision_noting<C, I, T, E>(
        self,
        site: DecisionSite,
        cx: &mut C,
        input: I,
        when: impl FnOnce(&mut C, &I) -> Result<bool, E>,
        note: impl FnOnce(&mut C, Site) -> NoteId,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E> {
        let takes = self.takes_decision(site);
        let site = Site::Decision(site);
        let note = |cx: &mut C, s| Some(note(cx, s));
        run(takes, site, cx, input, when, note, prove, sample, |_, e| e)
            .map(|(value, sampled)| Decision { value, sampled })
    }

    /// Bound site `site`, Cx-less: under [`Proofs::Defer`] and [`Proofs::Sample`], `sample`
    /// (the pin's sampled estimate) with a licence; otherwise `prove`. As
    /// [`Proofs::fork_decision`], giving an [`Estimate`].
    ///
    /// # Errors
    ///
    /// The arm's that ran.
    pub fn fork_bound<C, I, T, E: MarkSampled>(
        self,
        site: BoundSite,
        cx: &mut C,
        input: I,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E> {
        self.fork_bound_when(site, cx, input, |_, _| Ok(true), prove, sample)
    }

    /// [`Proofs::fork_bound`] gated by `when`, as [`Proofs::fork_decision_when`].
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    pub fn fork_bound_when<C, I, T, E: MarkSampled>(
        self,
        site: BoundSite,
        cx: &mut C,
        input: I,
        when: impl FnOnce(&mut C, &I) -> Result<bool, E>,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E> {
        let takes = self.takes_bound(site);
        let site = Site::Bound(site);
        run(
            takes,
            site,
            cx,
            input,
            when,
            |_, _| None,
            prove,
            sample,
            E::sampled,
        )
        .map(|(value, sampled)| Estimate { value, sampled })
    }

    /// [`Proofs::fork_bound_when`] for a holder that notes the mark on run, as
    /// [`Proofs::fork_decision_noting`].
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    #[allow(clippy::too_many_arguments)]
    pub fn fork_bound_noting<C, I, T, E>(
        self,
        site: BoundSite,
        cx: &mut C,
        input: I,
        when: impl FnOnce(&mut C, &I) -> Result<bool, E>,
        note: impl FnOnce(&mut C, Site) -> NoteId,
        prove: impl FnOnce(&mut C, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut C, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E> {
        let takes = self.takes_bound(site);
        let site = Site::Bound(site);
        let note = |cx: &mut C, s| Some(note(cx, s));
        run(takes, site, cx, input, when, note, prove, sample, |_, e| e)
            .map(|(value, sampled)| Estimate { value, sampled })
    }
}

#[cfg(test)]
#[allow(clippy::ignored_unit_patterns)] // the closures' unit context
mod tests {
    use super::*;

    #[derive(Debug, PartialEq)]
    enum E {
        No,
        Sampled { site: Site, inner: Box<Self> },
    }

    impl MarkSampled for E {
        fn sampled(site: Site, inner: Self) -> Self {
            Self::Sampled {
                site,
                inner: Box::new(inner),
            }
        }

        fn unmark(self) -> Result<(Site, Self), Self> {
            match self {
                Self::Sampled { site, inner } => Ok((site, *inner)),
                e @ Self::No => Err(e),
            }
        }
    }

    const SITE: BoundSite = BoundSite::FitWithin;

    /// The fork runs the Prove arm under Prove and the sampled arm under Defer and Sample, and
    /// only the sampled arm's value is marked; `when` is asked only where the mode takes it.
    #[test]
    fn a_bound_fork_runs_one_arm_by_the_mode() {
        for (proofs, sampled) in [
            (Proofs::Prove, false),
            (Proofs::Defer, true),
            (Proofs::Sample, true),
        ] {
            let mut asked = 0;
            let est = proofs
                .fork_bound_when(
                    SITE,
                    &mut asked,
                    2_i32,
                    |asked, _| {
                        *asked += 1;
                        Ok::<_, E>(true)
                    },
                    |_, x| Ok(x),
                    |_, lic, x| Ok(lic.unproved(x * 10)),
                )
                .unwrap();
            assert_eq!(est.is_sampled(), sampled, "{proofs:?}");
            assert_eq!(asked, i32::from(sampled), "{proofs:?}");
            let (v, stamp) = est.into_parts();
            assert_eq!(v, if sampled { 20 } else { 2 });
            assert_eq!(stamp.is_deferred(), sampled);
            assert_eq!(
                stamp.into_basis(),
                sampled.then_some(Basis::Deferred {
                    owed: Owed::FitWithin
                })
            );
        }
    }

    /// A gate that says no sends the call to the Prove arm, unmarked.
    #[test]
    fn a_closed_gate_takes_the_prove_arm() {
        let est = Proofs::Sample
            .fork_bound_when(
                SITE,
                &mut (),
                1_i32,
                |_, _| Ok::<_, E>(false),
                |_, x| Ok(x),
                |_, lic, x| Ok(lic.unproved(x + 1)),
            )
            .unwrap();
        assert!(!est.is_sampled());
        assert_eq!(est.into_parts().0, 1);
    }

    /// R3: a Cx-less sampled refusal comes out wrapped, naming the site; a Prove refusal
    /// does not. A `_noting` fork leaves it as it is, its note made before the arm ran.
    #[test]
    fn a_sampled_refusal_is_marked() {
        let refuse = |p: Proofs| {
            p.fork_bound(
                SITE,
                &mut (),
                (),
                |_, ()| Err::<(), _>(E::No),
                |_, _, ()| Err(E::No),
            )
            .map(|_| ())
        };
        assert_eq!(refuse(Proofs::Prove), Err(E::No));
        let e = refuse(Proofs::Defer).unwrap_err();
        assert_eq!(e.unmark(), Ok((Site::Bound(SITE), E::No)));
        let mut notes = Vec::new();
        let e = Proofs::Defer
            .fork_bound_noting(
                SITE,
                &mut notes,
                (),
                |_, ()| Ok(true),
                |n: &mut Vec<Site>, s| {
                    n.push(s);
                    NoteId(n.len() - 1)
                },
                |_, ()| Err::<(), _>(E::No),
                |_, _, ()| Err(E::No),
            )
            .unwrap_err();
        assert_eq!(e, E::No);
        assert_eq!(notes, [Site::Bound(SITE)]);
    }

    /// The note is written before the sampled arm runs, so an arm that leaks its value into
    /// the holder still leaves the note (R1).
    #[test]
    fn a_noting_fork_notes_before_the_arm() {
        let mut log: Vec<&str> = Vec::new();
        let est = Proofs::Sample
            .fork_bound_noting(
                SITE,
                &mut log,
                (),
                |_, ()| Ok::<_, E>(true),
                |log, _| {
                    log.push("note");
                    NoteId(7)
                },
                |_, ()| Ok(0),
                |log, lic, ()| {
                    log.push("arm");
                    Ok(lic.unproved(1))
                },
            )
            .unwrap();
        assert_eq!(log, ["note", "arm"]);
        assert_eq!(est.mark().and_then(|m| m.note()), Some(NoteId(7)));
        let mut seen = None;
        let (v, _stamp) = est.settle_with(|m| seen = Some(m.site()));
        assert_eq!((v, seen), (1, Some(Site::Bound(SITE))));
    }

    /// A decision keeps its mark through `map` and `zip`; `certain` is unmarked; an
    /// acceptance point reads only its own site's Deferred, and only where the mode defers.
    #[test]
    fn marks_survive_map_and_zip() {
        let a = Decision::certain(1).map(|x| x + 1);
        assert!(!a.is_sampled());
        let b = Decision::certain(2);
        let z = a.zip(b);
        assert!(!z.is_sampled());
        let mut recorded = false;
        assert_eq!(z.settle_with(|_| recorded = true), (2, 2));
        assert!(!recorded);
        let own = Basis::Deferred {
            owed: Owed::FitWithin,
        };
        let other = Basis::Deferred {
            owed: Owed::BlendNet,
        };
        assert!(!Proofs::Prove.accepts(SITE, &own));
        assert!(Proofs::Defer.accepts(SITE, &own));
        assert!(Proofs::Sample.accepts(SITE, &own));
        assert!(!Proofs::Defer.accepts(SITE, &other));
        assert!(!Proofs::Defer.accepts(SITE, &Basis::Measured));
    }

    #[test]
    fn every_site_names_its_kind_and_class() {
        for b in BoundSite::ALL {
            assert_eq!(b.owed().site(), Some(Site::Bound(b)));
            assert!(!b.owed().pending());
        }
        for d in DecisionSite::ALL {
            assert_eq!(d.owed().site(), Some(Site::Decision(d)));
            assert!(!d.owed().pending());
        }
        for o in Owed::ALL {
            assert_eq!(o.site().is_none(), o.pending(), "{o}");
        }
        assert!(BoundSite::BlendNet.in_place());
        assert!(BoundSite::PcurveEdgeGap.in_place());
        assert!(!BoundSite::FitWithin.in_place());
        assert!(!BoundSite::OffsetFit.in_place());
        assert!(Owed::TraceAtSeam.pending());
    }
}
