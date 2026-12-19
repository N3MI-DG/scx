// Written for solidcorex. Apache-2.0.
//! Which builds run while a parameter is dragged (row PF5901, Brett 12-19), as a state
//! machine with no clock or thread of its own, so that it is tested over scripted sequences.
//!
//! scx builds at once on every change of the value, no debounce, with at most two builds
//! for the drag in flight:
//! - the *first* (the earliest value tried and not yet finished) runs to completion and is
//!   shown when done;
//! - the *latest* (the newest value) is cancelled and started again whenever the value moves
//!   again. When the first finishes, the latest in flight becomes the new first (it keeps
//!   running) and the next move starts a new latest.
//!
//! Once the user stops adjusting (the pointer released, or no change for [`SETTLE`] seconds)
//! every build whose value is not the current one is cancelled, and the current value's build
//! runs to completion. A finished build is shown only if it is newer than the one on screen,
//! so the final display is always the current value's. The solidcore side (a server or a
//! local `scx-lab-pin`) is asked only then, once for the current value; the viewer's
//! [`crate::pin::Pairing`] drops an answer for any other value.
//!
//! Values are named by their request numbers ([`crate::job::Request::seq`]), which grow with
//! each change: the newest change is the current value.

/// Seconds without a change after which a held drag counts as stopped.
pub const SETTLE: f64 = 0.3;

/// What happened.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Event {
    /// The value changed to the one numbered `seq`, at `now` (seconds); `held` while the
    /// pointer still drags it (a click, a typed value, a choice or a mode is not held: the
    /// user has stopped at once).
    Changed {
        /// The new value's number.
        seq: u64,
        /// The time of the change.
        now: f64,
        /// Whether the pointer still drags.
        held: bool,
    },
    /// The pointer was released at `now`.
    Released {
        /// The time of the release.
        now: f64,
    },
    /// A frame at `now`: a held drag left alone for [`SETTLE`] seconds counts as stopped.
    Tick {
        /// The frame's time.
        now: f64,
    },
    /// The build of value `seq` finished (made or not).
    Built {
        /// The value's number.
        seq: u64,
    },
    /// The solidcore side was shown (`true`) or hidden.
    Pin(bool),
}

/// What to do.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Action {
    /// Start building value `seq` (the current one).
    Start(u64),
    /// Cancel the build of value `seq`; its result, should one still come, is not shown.
    Cancel(u64),
    /// Show the finished build of value `seq` (labelled with its value if not the current).
    Show(u64),
    /// Ask the solidcore side for value `seq` (the current one).
    AskPin(u64),
}

/// The scheduler's state.
#[derive(Debug, Clone, Default)]
pub struct Sched {
    /// The current value's number (0: none yet).
    current: u64,
    /// The first build in flight.
    first: Option<u64>,
    /// The latest build in flight, newer than the first.
    latest: Option<u64>,
    /// The value whose build is on screen.
    shown: Option<u64>,
    /// Whether the user has stopped adjusting since the last change.
    settled: bool,
    /// When the value last changed.
    changed_at: f64,
    /// Whether the solidcore side is shown, and the value it was last asked for.
    pin: bool,
    pin_asked: Option<u64>,
}

impl Sched {
    /// A scheduler with nothing asked.
    #[must_use]
    pub fn new() -> Self {
        Self {
            settled: true,
            ..Self::default()
        }
    }

    /// Takes `event` in; what to do about it, in order.
    pub fn on(&mut self, event: Event) -> Vec<Action> {
        let mut out = Vec::new();
        match event {
            Event::Changed { seq, now, held } => {
                self.current = seq;
                self.changed_at = now;
                self.settled = false;
                if self.first.is_none() {
                    self.first = Some(seq);
                } else if let Some(old) = self.latest.replace(seq) {
                    out.push(Action::Cancel(old));
                }
                out.push(Action::Start(seq));
                if !held {
                    self.settle(&mut out);
                }
            }
            Event::Released { .. } => self.settle(&mut out),
            Event::Tick { now } => {
                if now - self.changed_at >= SETTLE {
                    self.settle(&mut out);
                }
            }
            Event::Built { seq } => {
                if self.first == Some(seq) {
                    // the latest in flight keeps running, now as the first
                    self.first = self.latest.take();
                } else if self.latest == Some(seq) {
                    self.latest = None;
                } else {
                    // a cancelled build's result: never shown
                    return out;
                }
                if self.shown.is_none_or(|s| seq > s) {
                    self.shown = Some(seq);
                    out.push(Action::Show(seq));
                }
            }
            Event::Pin(on) => {
                self.pin = on;
                self.pin_asked = None;
                if on && self.settled {
                    self.ask_pin(&mut out);
                }
            }
        }
        out
    }

    /// The user stopped adjusting: every build but the current value's cancelled, the
    /// current one running (started if it is neither running nor shown), the pin asked.
    fn settle(&mut self, out: &mut Vec<Action>) {
        if self.settled {
            return;
        }
        self.settled = true;
        let current = self.current;
        for b in [self.first.take(), self.latest.take()]
            .into_iter()
            .flatten()
        {
            if b == current {
                self.first = Some(b);
            } else {
                out.push(Action::Cancel(b));
            }
        }
        if self.first.is_none() && self.shown != Some(current) {
            self.first = Some(current);
            out.push(Action::Start(current));
        }
        self.ask_pin(out);
    }

    fn ask_pin(&mut self, out: &mut Vec<Action>) {
        if self.pin && self.current != 0 && self.pin_asked != Some(self.current) {
            self.pin_asked = Some(self.current);
            out.push(Action::AskPin(self.current));
        }
    }

    /// The seconds from `now` until a held drag would count as stopped, if the scheduler is
    /// waiting for that (the window asks for a frame then).
    #[must_use]
    pub fn settle_in(&self, now: f64) -> Option<f64> {
        (!self.settled).then(|| (self.changed_at + SETTLE - now).max(0.0))
    }

    /// The builds in flight: the first, then the latest.
    #[must_use]
    pub fn in_flight(&self) -> Vec<u64> {
        self.first.into_iter().chain(self.latest).collect()
    }

    /// The value whose build is on screen.
    #[must_use]
    pub fn shown(&self) -> Option<u64> {
        self.shown
    }

    /// Whether the user has stopped adjusting.
    #[must_use]
    pub fn settled(&self) -> bool {
        self.settled
    }
}

#[cfg(test)]
mod tests {
    use super::{Action, Event, SETTLE, Sched};

    fn drag(s: &mut Sched, seq: u64, now: f64) -> Vec<Action> {
        s.on(Event::Changed {
            seq,
            now,
            held: true,
        })
    }

    #[test]
    fn every_change_starts_a_build_at_once() {
        let mut s = Sched::new();
        assert_eq!(drag(&mut s, 1, 0.0), [Action::Start(1)]);
        assert_eq!(drag(&mut s, 2, 0.01), [Action::Start(2)]);
        assert_eq!(s.in_flight(), [1, 2]);
    }

    #[test]
    fn the_first_is_kept_and_the_latest_replaced() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        assert_eq!(drag(&mut s, 3, 0.02), [Action::Cancel(2), Action::Start(3)]);
        assert_eq!(drag(&mut s, 4, 0.03), [Action::Cancel(3), Action::Start(4)]);
        assert_eq!(s.in_flight(), [1, 4]);
    }

    #[test]
    fn the_first_is_shown_and_the_latest_becomes_the_first() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        assert_eq!(s.on(Event::Built { seq: 1 }), [Action::Show(1)]);
        assert_eq!(s.in_flight(), [2]);
        // the next move starts a new latest beside the running 2
        assert_eq!(drag(&mut s, 3, 0.02), [Action::Start(3)]);
        assert_eq!(drag(&mut s, 4, 0.03), [Action::Cancel(3), Action::Start(4)]);
        assert_eq!(s.in_flight(), [2, 4]);
        assert_eq!(s.on(Event::Built { seq: 2 }), [Action::Show(2)]);
        assert_eq!(s.in_flight(), [4]);
    }

    #[test]
    fn a_cancelled_build_and_an_older_one_are_never_shown() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        drag(&mut s, 3, 0.02);
        // 2 was cancelled; its result is late
        assert_eq!(s.on(Event::Built { seq: 2 }), []);
        // the latest finishes before the first: shown, and the first older than it is not
        assert_eq!(s.on(Event::Built { seq: 3 }), [Action::Show(3)]);
        assert_eq!(s.on(Event::Built { seq: 1 }), []);
        assert_eq!(s.shown(), Some(3));
        assert!(s.in_flight().is_empty());
    }

    #[test]
    fn release_cancels_the_stale_builds_and_keeps_the_current() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        assert_eq!(
            s.on(Event::Released { now: 0.02 }),
            [Action::Cancel(1)],
            "the first's value is stale"
        );
        assert_eq!(s.in_flight(), [2]);
        assert!(s.settled());
        assert_eq!(s.on(Event::Built { seq: 2 }), [Action::Show(2)]);
        assert_eq!(s.shown(), Some(2));
    }

    #[test]
    fn a_held_drag_left_alone_settles_after_the_settle_time() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.1);
        assert!(
            s.settle_in(0.2)
                .is_some_and(|t| (t - (SETTLE - 0.1)).abs() < 1e-9)
        );
        assert_eq!(
            s.on(Event::Tick {
                now: 0.1 + SETTLE * 0.5
            }),
            []
        );
        assert_eq!(s.on(Event::Tick { now: 0.1 + SETTLE }), [Action::Cancel(1)]);
        assert_eq!(s.settle_in(1.0), None);
        // released later with no move: nothing more to do
        assert_eq!(s.on(Event::Released { now: 2.0 }), []);
        // moving again after the pause starts a new drag beside the running 2
        assert_eq!(drag(&mut s, 3, 2.1), [Action::Start(3)]);
        assert_eq!(s.in_flight(), [2, 3]);
    }

    #[test]
    fn a_single_edit_settles_at_once() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        let a = s.on(Event::Changed {
            seq: 2,
            now: 0.01,
            held: false,
        });
        assert_eq!(a, [Action::Start(2), Action::Cancel(1)]);
        assert_eq!(s.in_flight(), [2]);
    }

    #[test]
    fn the_final_display_is_the_current_value_whatever_the_order() {
        // scripted drags: `d` moves the value, `f` finishes the first build in flight, `l` the
        // latest; then the release, the builds left finishing (in either order) and the
        // cancelled ones' late results. What is shown only ever gets newer, and ends at the
        // current value.
        for script in ["dddd", "ddfdd", "ddldfd", "dfdfdf", "ddlddlf", "dddfldd"] {
            for last_first in [false, true] {
                let mut s = Sched::new();
                let (mut seq, mut shows) = (0_u64, Vec::new());
                let mut take = |a: Vec<Action>| {
                    shows.extend(a.into_iter().filter_map(|x| match x {
                        Action::Show(v) => Some(v),
                        _ => None,
                    }));
                };
                for c in script.chars() {
                    let a = match c {
                        'd' => {
                            seq += 1;
                            drag(&mut s, seq, seq as f64 * 0.01)
                        }
                        'f' => match s.in_flight().first() {
                            Some(&b) => s.on(Event::Built { seq: b }),
                            None => Vec::new(),
                        },
                        _ => match s.in_flight().get(1) {
                            Some(&b) => s.on(Event::Built { seq: b }),
                            None => Vec::new(),
                        },
                    };
                    take(a);
                }
                let a = s.on(Event::Released { now: 10.0 });
                take(a);
                let mut left = s.in_flight();
                if last_first {
                    left.reverse();
                }
                for b in left {
                    let a = s.on(Event::Built { seq: b });
                    take(a);
                }
                for b in 1..=seq {
                    let a = s.on(Event::Built { seq: b });
                    take(a);
                }
                assert_eq!(s.shown(), Some(seq), "{script}");
                assert_eq!(shows.last(), Some(&seq), "{script}");
                assert!(shows.windows(2).all(|w| w[0] < w[1]), "{script}: {shows:?}");
                assert!(s.in_flight().is_empty(), "{script}");
            }
        }
    }

    #[test]
    fn the_pin_is_asked_once_after_settling_for_the_current_value() {
        let mut s = Sched::new();
        s.on(Event::Pin(true));
        let mut asked = Vec::new();
        for (i, seq) in (1..=4).enumerate() {
            for a in drag(&mut s, seq, i as f64 * 0.01) {
                if let Action::AskPin(v) = a {
                    asked.push(v);
                }
            }
        }
        assert!(asked.is_empty(), "no pin ask while dragging");
        let a = s.on(Event::Released { now: 0.1 });
        assert!(a.contains(&Action::AskPin(4)), "{a:?}");
        assert!(!s.on(Event::Tick { now: 5.0 }).contains(&Action::AskPin(4)));
        assert!(
            !s.on(Event::Released { now: 5.0 })
                .contains(&Action::AskPin(4))
        );
    }

    #[test]
    fn showing_the_pin_asks_for_the_current_value_only_when_settled() {
        let mut s = Sched::new();
        drag(&mut s, 1, 0.0);
        assert_eq!(s.on(Event::Pin(true)), []);
        assert_eq!(s.on(Event::Released { now: 0.1 }), [Action::AskPin(1)]);
        assert_eq!(s.on(Event::Pin(false)), []);
        assert_eq!(s.on(Event::Pin(true)), [Action::AskPin(1)]);
    }

    #[test]
    fn a_pin_answer_for_an_old_value_is_never_shown_as_current() {
        use crate::pin::Pairing;
        let mut s = Sched::new();
        let mut pairing = Pairing::default();
        s.on(Event::Pin(true));
        drag(&mut s, 1, 0.0);
        s.on(Event::Released { now: 0.1 });
        let old = pairing.ask(1);
        // the user drags again and stops at 3 before the pin answered for 1
        drag(&mut s, 2, 1.0);
        drag(&mut s, 3, 1.01);
        let a = s.on(Event::Released { now: 1.1 });
        assert!(a.contains(&Action::AskPin(3)), "{a:?}");
        let new = pairing.ask(3);
        assert!(
            !pairing.take(old, Err("late".to_string())),
            "an old ask's answer"
        );
        assert!(pairing.error(3).is_none());
        assert!(pairing.take(new, Err("current".to_string())));
        assert_eq!(pairing.error(3), Some("current"));
        // and an answer kept for 1 is never the comparison of 3
        let mut p = Pairing::default();
        let one = p.ask(1);
        p.take(one, Err("one".to_string()));
        assert!(p.error(3).is_none() && p.side(3, Some(3)).is_none());
    }
}
