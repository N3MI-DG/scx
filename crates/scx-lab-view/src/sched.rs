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
//! The browser schedules builds otherwise ([`Sched::queued`], row PF5960, Brett 12-20): a
//! Web Worker cannot be interrupted, only terminated and started anew, so there at most one
//! build runs and at most one waits. A running build always finishes (no worker is
//! terminated); the waiting slot holds only the newest value, the values passed over in
//! between never built; when the running build finishes, the waiting value starts. Once the
//! user stops, the last value is the one built and shown: at worst one build (the one
//! running when the drag stopped) and then the last value's own.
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

/// Which builds run while a value is dragged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Policy {
    /// The first build runs to completion, the latest is cancelled and restarted at every
    /// move, and every stale build is cancelled once the user stops (row PF5901: natively,
    /// where a build is cancelled by its flag).
    #[default]
    Latest,
    /// One build runs, never cancelled, and at most one newer value waits, replaced by each
    /// move (row PF5960: in the browser, where a cancelled build's worker is terminated).
    Queue,
}

/// The scheduler's state.
#[derive(Debug, Clone, Default)]
pub struct Sched {
    /// How builds are scheduled.
    policy: Policy,
    /// The current value's number (0: none yet).
    current: u64,
    /// The first build in flight.
    first: Option<u64>,
    /// The latest build: in flight, newer than the first ([`Policy::Latest`]); or the value
    /// waiting, not started, for the first to finish ([`Policy::Queue`]).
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
    /// A scheduler with nothing asked, under [`Policy::Latest`].
    #[must_use]
    pub fn new() -> Self {
        Self::with(Policy::Latest)
    }

    /// A scheduler with nothing asked, under [`Policy::Queue`] (the browser's).
    #[must_use]
    pub fn queued() -> Self {
        Self::with(Policy::Queue)
    }

    /// A scheduler with nothing asked, under `policy`.
    #[must_use]
    pub fn with(policy: Policy) -> Self {
        Self {
            policy,
            settled: true,
            ..Self::default()
        }
    }

    /// How builds are scheduled.
    #[must_use]
    pub fn policy(&self) -> Policy {
        self.policy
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
                    out.push(Action::Start(seq));
                } else if self.policy == Policy::Queue {
                    // the newest value waits; the one it replaces was never started
                    self.latest = Some(seq);
                } else {
                    if let Some(old) = self.latest.replace(seq) {
                        out.push(Action::Cancel(old));
                    }
                    out.push(Action::Start(seq));
                }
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
                let queue = self.policy == Policy::Queue;
                if self.first == Some(seq) {
                    // the latest in flight keeps running, now as the first; or the waiting
                    // value starts
                    self.first = self.latest.take();
                } else if self.latest == Some(seq) && !queue {
                    self.latest = None;
                } else {
                    // a cancelled build's result (or a value never started): never shown
                    return out;
                }
                if self.shown.is_none_or(|s| seq > s) {
                    self.shown = Some(seq);
                    out.push(Action::Show(seq));
                }
                if let (true, Some(next)) = (queue, self.first) {
                    out.push(Action::Start(next));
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
        if self.policy == Policy::Queue {
            // the running build finishes; the current value is running or waits for it
            self.ask_pin(out);
            return;
        }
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

    /// The builds in flight: the first, then the latest ([`Policy::Queue`]: only the one
    /// running).
    #[must_use]
    pub fn in_flight(&self) -> Vec<u64> {
        match self.policy {
            Policy::Latest => self.first.into_iter().chain(self.latest).collect(),
            Policy::Queue => self.first.into_iter().collect(),
        }
    }

    /// The value waiting for the running build to finish ([`Policy::Queue`]).
    #[must_use]
    pub fn waiting(&self) -> Option<u64> {
        (self.policy == Policy::Queue)
            .then_some(self.latest)
            .flatten()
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

/// Whether a finished build's body goes on screen (t2 1220zzIZ): one the scheduler shows
/// ([`Action::Show`]) that is the `current` value's, or an older value's of the `same` case,
/// script and mode (only the point differs: a drag's interim body). An older body of another
/// case, script or mode is never shown: it would show the old case under the new one's
/// labels and view. Its scheduler actions still run (the waiting value starts).
#[must_use]
pub fn present(show: bool, current: bool, same: bool) -> bool {
    show && (current || same)
}

/// Whether a body put on screen takes the pending view fit (`fit`, after a case is chosen):
/// only the `current` value's, never an older one's (whose bounds may be another case's).
#[must_use]
pub fn takes_fit(fit: bool, current: bool) -> bool {
    fit && current
}

#[cfg(test)]
mod tests {
    use super::{Action, Event, Policy, SETTLE, Sched};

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

    /// A browser drag (row PF5960) over a slow build: `moves` values, one per `dt` seconds,
    /// each build taking `build` seconds; the drag released `hold` seconds after the last
    /// move. The values started (in order), shown (in order), whether any was cancelled, the
    /// most builds running at once, and when the last value was shown.
    fn queued_drag(moves: u64, dt: f64, build: f64, hold: f64) -> QueuedRun {
        let mut s = Sched::queued();
        let mut run = QueuedRun::default();
        // the builds running: (value, finish time)
        let mut running: Vec<(u64, f64)> = Vec::new();
        let take =
            |a: Vec<Action>, now: f64, run: &mut QueuedRun, running: &mut Vec<(u64, f64)>| {
                for x in a {
                    match x {
                        Action::Start(v) => {
                            run.started.push(v);
                            running.push((v, now + build));
                        }
                        Action::Cancel(_) => run.cancelled = true,
                        Action::Show(v) => {
                            run.shown.push(v);
                            if v == moves {
                                run.landed = Some(now);
                            }
                        }
                        Action::AskPin(_) => {}
                    }
                }
                run.most = run.most.max(running.len());
            };
        let release = moves as f64 * dt + hold;
        let mut events: Vec<(f64, Option<u64>)> =
            (1..=moves).map(|v| (v as f64 * dt, Some(v))).collect();
        events.push((release, None));
        let mut next = 0;
        loop {
            // the earliest of: the next input, the next build to finish
            let done = running.iter().copied().min_by(|a, b| a.1.total_cmp(&b.1));
            let input = events.get(next).copied();
            match (input, done) {
                (Some((t, v)), d) if d.is_none_or(|d| t < d.1) => {
                    next += 1;
                    let a = match v {
                        Some(seq) => s.on(Event::Changed {
                            seq,
                            now: t,
                            held: true,
                        }),
                        None => s.on(Event::Released { now: t }),
                    };
                    take(a, t, &mut run, &mut running);
                }
                (_, Some((v, t))) => {
                    running.retain(|r| r.0 != v);
                    let a = s.on(Event::Built { seq: v });
                    take(a, t, &mut run, &mut running);
                }
                (_, None) => break,
            }
        }
        run.release = release;
        run
    }

    #[derive(Default)]
    struct QueuedRun {
        started: Vec<u64>,
        shown: Vec<u64>,
        cancelled: bool,
        most: usize,
        landed: Option<f64>,
        release: f64,
    }

    #[test]
    fn queued_a_slow_build_and_fast_moves_build_only_the_first_and_the_landing_value() {
        // 20 moves 16 ms apart (a drag at frame rate) over a 2 s build: value 1 builds, the
        // moves in between are never built, value 20 waits and builds when 1 is done
        let r = queued_drag(20, 0.016, 2.0, 0.5);
        assert_eq!(r.started, [1, 20]);
        assert_eq!(r.shown, [1, 20]);
        assert!(
            !r.cancelled,
            "a running build is never cancelled in the browser"
        );
        assert_eq!(r.most, 1);
        // the landing value shows one build after the running one: at worst two builds
        // after the last move
        let landed = r.landed.expect("the landing value is shown");
        assert!((landed - (0.016 + 2.0 + 2.0)).abs() < 1e-9, "{landed}");
    }

    #[test]
    fn queued_fast_builds_follow_the_drag_and_end_at_the_landing_value() {
        // a 50 ms build under moves 100 ms apart: every value builds, in order
        let r = queued_drag(10, 0.1, 0.05, 0.5);
        assert_eq!(r.started, (1..=10).collect::<Vec<_>>());
        assert_eq!(r.shown.last(), Some(&10));
        assert!(!r.cancelled && r.most == 1);
        // a 250 ms build under moves 100 ms apart: one build at a time, each the newest
        // value when the last finished, the shown values only ever newer, ending at 10
        let r = queued_drag(10, 0.1, 0.25, 0.5);
        assert!(r.started.windows(2).all(|w| w[0] < w[1]), "{:?}", r.started);
        assert!(r.shown.windows(2).all(|w| w[0] < w[1]), "{:?}", r.shown);
        assert_eq!(r.shown.last(), Some(&10));
        assert!(!r.cancelled && r.most == 1);
        // the wait after the last move is under two builds
        let landed = r.landed.expect("the landing value is shown");
        assert!(landed - 1.0 <= 2.0 * 0.25 + 1e-9, "{landed}");
    }

    #[test]
    fn queued_the_waiting_slot_holds_only_the_newest_value() {
        let mut s = Sched::queued();
        assert_eq!(drag(&mut s, 1, 0.0), [Action::Start(1)]);
        assert_eq!(drag(&mut s, 2, 0.01), []);
        assert_eq!(drag(&mut s, 3, 0.02), []);
        assert_eq!((s.in_flight(), s.waiting()), (vec![1], Some(3)));
        // the release cancels nothing: 1 finishes, then 3 builds and is shown
        assert_eq!(s.on(Event::Released { now: 0.1 }), []);
        assert_eq!(
            s.on(Event::Built { seq: 1 }),
            [Action::Show(1), Action::Start(3)]
        );
        assert_eq!((s.in_flight(), s.waiting()), (vec![3], None));
        assert_eq!(s.on(Event::Built { seq: 3 }), [Action::Show(3)]);
        assert!(s.in_flight().is_empty());
        // a late result for a value never started is never shown
        assert_eq!(s.on(Event::Built { seq: 2 }), []);
        assert_eq!(s.shown(), Some(3));
    }

    #[test]
    fn queued_a_single_edit_builds_at_once_and_the_pin_is_asked_for_the_current_value() {
        let mut s = Sched::queued();
        s.on(Event::Pin(true));
        let a = s.on(Event::Changed {
            seq: 1,
            now: 0.0,
            held: false,
        });
        assert_eq!(a, [Action::Start(1), Action::AskPin(1)]);
        // an edit while 1 builds waits for it (never cancels it); the pin is asked for 2
        let a = s.on(Event::Changed {
            seq: 2,
            now: 0.1,
            held: false,
        });
        assert_eq!(a, [Action::AskPin(2)]);
        assert_eq!(
            s.on(Event::Built { seq: 1 }),
            [Action::Show(1), Action::Start(2)]
        );
        assert_eq!(s.on(Event::Built { seq: 2 }), [Action::Show(2)]);
    }

    /// The viewer's side of a finished build, as the app does it: the body on screen and the
    /// view it frames ((centre, radius) of the body that took the fit).
    #[derive(Default)]
    struct Screen {
        fit: bool,
        showing: Option<u64>,
        framed: Option<(f64, f64)>,
    }

    impl Screen {
        /// Build `seq` (of `context`, framing `bounds`) finished while `current` is the
        /// current value of `now`: the scheduler's actions, the body shown or not.
        fn built(
            &mut self,
            s: &mut Sched,
            seq: u64,
            current: u64,
            same: bool,
            bounds: (f64, f64),
        ) -> Vec<Action> {
            let a = s.on(Event::Built { seq });
            if super::present(a.contains(&Action::Show(seq)), seq == current, same) {
                if super::takes_fit(self.fit, seq == current) {
                    self.framed = Some(bounds);
                    self.fit = false;
                }
                self.showing = Some(seq);
            }
            a
        }
    }

    #[test]
    fn a_case_chosen_during_a_slow_build_frames_its_own_body_under_either_policy() {
        // case A (bounds (1000, 1)) builds as value 1; case B (bounds (2000, 2)) is chosen
        // (value 2, not held, a fit pending), then a slider of B moves (value 3, held)
        for policy in [Policy::Queue, Policy::Latest] {
            let mut s = Sched::with(policy);
            let mut v = Screen::default();
            let a = s.on(Event::Changed {
                seq: 1,
                now: 0.0,
                held: false,
            });
            assert_eq!(a, [Action::Start(1)]);
            v.fit = true;
            let a = s.on(Event::Changed {
                seq: 2,
                now: 0.1,
                held: false,
            });
            // A finishes: under Queue B starts now; A's body (another case) is never shown and
            // never takes B's fit
            let a2 = v.built(&mut s, 1, 2, false, (1000.0, 1.0));
            match policy {
                Policy::Queue => {
                    assert!(a.is_empty(), "{a:?}");
                    assert_eq!(a2, [Action::Show(1), Action::Start(2)]);
                }
                Policy::Latest => {
                    assert!(a.contains(&Action::Cancel(1)) && a.contains(&Action::Start(2)));
                    assert!(a2.is_empty(), "{a2:?}");
                }
            }
            assert_eq!(
                (v.showing, v.framed, v.fit),
                (None, None, true),
                "{policy:?}"
            );
            // B finishes: shown and framed
            assert_eq!(
                v.built(&mut s, 2, 2, true, (2000.0, 2.0)),
                [Action::Show(2)]
            );
            assert_eq!(v.showing, Some(2));
            assert_eq!(v.framed, Some((2000.0, 2.0)), "{policy:?}");
            // a slider edit of B: its body shows; the view stays as it is
            assert_eq!(drag(&mut s, 3, 1.0), [Action::Start(3)]);
            assert_eq!(
                v.built(&mut s, 3, 3, true, (2100.0, 2.5)),
                [Action::Show(3)]
            );
            assert_eq!((v.showing, v.framed), (Some(3), Some((2000.0, 2.0))));
        }
    }

    #[test]
    fn an_older_body_of_the_same_case_shows_during_a_drag_without_taking_a_fit() {
        let mut s = Sched::queued();
        let mut v = Screen {
            fit: true,
            ..Screen::default()
        };
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        assert_eq!(
            v.built(&mut s, 1, 2, true, (5.0, 1.0)),
            [Action::Show(1), Action::Start(2)]
        );
        assert_eq!((v.showing, v.framed, v.fit), (Some(1), None, true));
        v.built(&mut s, 2, 2, true, (6.0, 1.0));
        assert_eq!(
            (v.showing, v.framed, v.fit),
            (Some(2), Some((6.0, 1.0)), false)
        );
    }

    #[test]
    fn a_worker_that_fails_to_start_answers_its_build_and_the_waiting_edit_runs() {
        use crate::job::{START_TRIES, Starts, build_failure};
        use crate::wire::failed_of;
        // the loader's own failure message is the worker's unnumbered failure
        let loader = include_str!("../lab-worker_loader.js");
        let sent = loader
            .split('"')
            .find(|t| t.starts_with("failed"))
            .expect("the loader sends a failure message")
            .replace("\\t", "\t")
            .replace("\\n", "\n");
        let (n, why) = failed_of(&sent).expect("a failure message the page reads");
        assert_eq!(n, None);
        assert!(why.contains("initialization"), "{why}");
        // value 1's worker fails to start while the edit 2 waits: build 1 is answered as
        // failed (its body says why), the scheduler moves on, and 2 starts on a healthy worker
        let mut s = Sched::queued();
        let mut starts = Starts::default();
        drag(&mut s, 1, 0.0);
        drag(&mut s, 2, 0.01);
        let f = build_failure(Some(1), n);
        assert!(f.retire);
        assert_eq!(f.fail, Some(1));
        starts.failed();
        assert!(starts.may_warm());
        assert_eq!(
            s.on(Event::Built { seq: 1 }),
            [Action::Show(1), Action::Start(2)]
        );
        starts.ready();
        assert_eq!(s.on(Event::Built { seq: 2 }), [Action::Show(2)]);
        assert!(s.in_flight().is_empty() && s.waiting().is_none());
        // a program that never loads: idle workers stop being started after START_TRIES
        // failures in a row (no restart loop); a ready worker starts the count afresh
        let mut starts = Starts::default();
        for _ in 0..START_TRIES {
            assert!(starts.may_warm());
            starts.failed();
        }
        assert!(!starts.may_warm());
        starts.ready();
        assert!(starts.may_warm());
    }

    #[test]
    fn an_older_pin_answer_during_a_new_drag_is_not_the_newer_edits_time() {
        use crate::pin::{Pairing, answered};
        let mut p = Pairing::default();
        let old = p.ask(1);
        // the user drags on to 2 and 3 before the next pin ask; 1's answer comes
        assert!(p.take(old, Err("one".to_string())));
        assert!(answered(&p, 1));
        assert!(!answered(&p, 3), "1's answer is not timed against 3");
        let new = p.ask(3);
        assert!(p.take(new, Err("three".to_string())));
        assert!(answered(&p, 3));
    }
}
