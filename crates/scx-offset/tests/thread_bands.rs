// Written for solidcorex. Apache-2.0.
//! Closed shells of a block with a threaded bore, of walls from which the grown turns of the groove
//! run into each other (row `PF10713`): the void's thread is taken off in bands
//! (`thread_bands.rs`). solidcore refuses them.
//!
//! The truth is worked out from the dimensions: at each radius the grown turns cover the heights
//! between the lowest flank and the highest, once where they overlap.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_6, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_offset::{Join, shell};
use scx_planar::Region;

use crate::blunt_end::with;
use crate::sc_b11::{block, cut, cylinder, frame, mm, polygon, solid_shells, union, vol, with_cx};

/// The bore's radius, the groove's floor, half its floor's width, where its middle starts, and the
/// block's height.
const BORE: f64 = 2.4585;
const FLOOR: f64 = 3.0;
const HALF: f64 = 0.0625;
const MID: f64 = 10.6;
const HIGH: f64 = 34.0;

/// A groove in the bore: its pitch, below nought for a left-hand thread, its turns, and how many
/// degrees round from the bore's seam it starts.
#[derive(Clone, Copy, Debug)]
pub struct Thread {
    pub pitch: f64,
    pub turns: f64,
    pub start: f64,
}

impl Thread {
    /// The block 30 x 30 x 34 with a bore from z 5 up and the groove in it.
    pub fn body(self) -> Brep {
        let (sin, cos) = fmath::sin_cos(self.start.to_radians());
        let half = HALF + 0.7 * fmath::tan(FRAC_PI_6);
        // a left-hand groove runs down
        let mid = if self.pitch > 0.0 {
            MID
        } else {
            MID - self.pitch * self.turns
        };
        let groove = with_cx(|cx| {
            let section = polygon(&[
                [2.3, mid - half],
                [FLOOR, mid - HALF],
                [FLOOR, mid + HALF],
                [2.3, mid + half],
            ]);
            let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
            let place = frame([0.0; 3], [sin, -cos, 0.0], [cos, sin, 0.0]);
            let motion = Screw {
                pitch: self.pitch,
                turns: self.turns,
                law: vec![],
            };
            let axis = ScrewAxis::of(&place);
            screw(&region, &place, axis, &motion, cx).unwrap().body
        });
        let b = block([-15.0, -15.0, 0.0], [30.0, 30.0, HIGH]);
        let b = cut(&b, &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], BORE, HIGH));
        cut(&b, &groove)
    }

    /// Half the height at radius `r` of the groove grown by `w`: the flank's line, moved along
    /// the normal of its screw sweep.
    fn half_height(self, r: f64, w: f64) -> f64 {
        let (t, k) = (fmath::tan(FRAC_PI_6), self.pitch.abs() / TAU);
        // the old flank's point at `q` moves to radius `to(q).0`, which grows with `q`
        let to = |q: f64| {
            let n = (1.0 + t * t + (k / q) * (k / q)).sqrt();
            let (a, b) = (q + w * t / n, w * k / (q * n));
            let up = HALF + (FLOOR - q) * t + w / n + k * fmath::atan2(b, a);
            (fmath::hypot(a, b), up)
        };
        let (mut lo, mut hi) = (0.5, 12.0);
        for _ in 0..60 {
            let q = 0.5 * (lo + hi);
            if to(q).0 < r { lo = q } else { hi = q }
        }
        to(lo).1
    }

    /// The volume of the shell's void of wall `w`: the block's inset less the grown bore and the
    /// grown turns.
    pub fn void(self, w: f64) -> f64 {
        let (r0, r1, pitch) = (BORE + w, FLOOR + w, self.pitch.abs());
        let n = 20_000;
        let h = (r1 - r0) / f64::from(n);
        let mut grown = 0.0;
        for i in 0..n {
            let r = r0 + h * (f64::from(i) + 0.5);
            let round = TAU * self.turns + 2.0 * fmath::asin(w / r);
            let high = 2.0 * self.half_height(r, w);
            // `rest` of the circle has one turn more over it than the others
            let over = (round / TAU).floor();
            let rest = round - over * TAU;
            let up = |turns: f64| match turns {
                t if t < 0.5 => 0.0,
                t if high < pitch => high * t,
                t => high + (t - 1.0) * pitch,
            };
            grown += h * r * (rest * up(over + 1.0) + (TAU - rest) * up(over));
        }
        let side = 30.0 - 2.0 * w;
        side * side * (HIGH - 2.0 * w) - PI * r0 * r0 * (HIGH - 5.0) - grown
    }

    /// What is wrong with the closed shell of wall `w`, or the number of faces of its void.
    pub fn shelled(self, w: f64, proofs: Proofs) -> Result<usize, String> {
        self.shelled_of(&self.body(), w, proofs)
    }

    /// The same of `body`, this thread's with something on it that holds no cavity.
    fn shelled_of(self, body: &Brep, w: f64, proofs: Proofs) -> Result<usize, String> {
        let made = with(proofs, |cx| {
            shell(body, &[], mm(-w), Join::Extend, cx).map(|d| d.body)
        });
        let made = made.map_err(|e| format!("refused {e:?}"))?;
        let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
        let (got, want) = (vol(body) - vol(&made), self.void(w));
        let shells = solid_shells(&made);
        if !report.is_clean() || report.class != Class::Solid || shells != 2 {
            return Err(format!("WRONG {shells} shells, volume {got}, {report:?}"));
        }
        if (got - want).abs() >= 1e-4 {
            return Err(format!("WRONG void {got} for {want}"));
        }
        Ok(made.faces().len() - body.faces().len())
    }
}

/// Shells of each thread at each wall; what is wrong is listed together.
fn table(proofs: Proofs, cases: &[(f64, f64, f64, f64)]) {
    let mut found = Vec::new();
    for &(pitch, turns, start, w) in cases {
        let thread = Thread {
            pitch,
            turns,
            start,
        };
        match thread.shelled(w, proofs) {
            // the block's six, the bore's foot, its wall, the groove's two flanks, its floor and
            // its two ends; where the turns meet, the wall is cut in one under and one over them
            Ok(n)
                if n == if 2.0 * thread.half_height(BORE + w, w) < pitch.abs() {
                    13
                } else {
                    14
                } => {}
            Ok(n) => found.push(format!("{thread:?}, wall {w}: {n} faces")),
            Err(e) => found.push(format!("{thread:?}, wall {w}: {e:.400}")),
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

#[test]
fn a_thread_shells_from_the_wall_at_which_its_turns_meet_and_past_it() {
    table(
        Proofs::Sample,
        &[
            (1.0, 2.6, 37.0, 0.21),
            (1.0, 2.6, 37.0, 0.22),
            (1.0, 2.6, 37.0, 0.5),
            (1.0, 2.6, 37.0, 1.2),
            (1.0, 2.6, 0.0, 1.2),
        ],
    );
}

/// The thread of the CAD acid test 3, its groove here blind at both ends.
#[test]
fn a_thread_of_fifteen_turns_shells_at_a_wall_wider_than_its_pitch() {
    let thread = Thread {
        pitch: 1.0,
        turns: 15.0,
        start: 0.0,
    };
    assert!((thread.void(1.2) - 22_639.406_26).abs() < 1e-4);
    table(Proofs::Sample, &[(1.0, 15.0, 0.0, 1.2)]);
}

#[test]
fn a_left_hand_thread_and_a_coarser_one_shell_so_too() {
    table(
        Proofs::Sample,
        &[(-1.0, 2.6, 37.0, 0.5), (1.5, 2.6, 37.0, 1.2)],
    );
}

/// The thread's body with a thin round pin on its top, which every wall here leaves solid.
fn with_pin(thread: Thread) -> Brep {
    let pin = cylinder([9.0, 9.0, HIGH], [0.0, 0.0, 1.0], 0.15, 2.0);
    union(&thread.body(), &pin)
}

/// A thin pin beside the thread comes off first, and what is left is shelled in bands.
#[test]
fn a_thin_pin_beside_the_thread_stays_solid() {
    let thread = Thread {
        pitch: 1.0,
        turns: 1.1,
        start: 37.0,
    };
    assert_eq!(
        thread.shelled_of(&with_pin(thread), 0.5, Proofs::Sample),
        Ok(14)
    );
}

/// Once the bands are chosen a step's refusal, or a budget spent inside one, is the shell's, with a
/// thin pin beside the thread as without: no other route is tried after it.
#[test]
fn a_band_refused_or_out_of_budget_is_the_shell_s_own_answer() {
    let thread = Thread {
        pitch: 1.0,
        turns: 1.1,
        start: 37.0,
    };
    let bodies = [thread.body(), with_pin(thread)];
    // over three turns a band's Boolean asks for more than its local edit
    let long = Thread {
        turns: 3.0,
        start: 35.0,
        ..thread
    };
    let long = [long.body(), with_pin(long)];
    let refused = |body: &Brep, w: f64, limit: Option<u64>| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = limit.map_or(settings, |n| settings.with_budget(n));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        shell(body, &[], mm(-w), Join::Extend, &mut cx)
            .map(|made| made.report.work)
            .map_err(|e| (e.kind(), e.name()))
    };
    let [alone, pinned] = bodies.each_ref().map(|b| refused(b, 3.0, None));
    assert_eq!(alone, pinned);
    assert_eq!(alone.unwrap_err().0, ErrorKind::Unsupported);
    // The shell ends where all its steps together pass the budget (row `PF11994`): 901,675 units here,
    // and 437 more with the pin. That is what it tells, and the least that is enough. 212,284 of them
    // are what the bands' replacements take past the number of their meetings.
    for body in &bodies {
        let got = refused(body, 0.5, Some(200_000)).unwrap_err();
        assert_eq!(got, (ErrorKind::Exhausted, "offset_exhausted"));
        let told = refused(body, 0.5, Some(950_000)).unwrap();
        assert_eq!(refused(body, 0.5, Some(told)), Ok(told));
        let got = refused(body, 0.5, Some(told - 1)).unwrap_err().0;
        assert_eq!(got, ErrorKind::Exhausted, "{told}");
    }
    // the budget of the reading, of a band's local edit and of its Boolean
    for (bodies, w, limit, name) in [
        (&bodies, 0.5, 1_000, "offset_exhausted"),
        (&bodies, 3.0, 400_000, "offset_local"),
        (&long, 0.5, 225_000, "exhausted"),
    ] {
        for body in bodies {
            let got = refused(body, w, Some(limit)).unwrap_err();
            assert_eq!(got, (ErrorKind::Exhausted, name), "wall {w}, {limit}");
        }
    }
}

/// Each step of the shell gets by on a grant far below what one of an application's calls has: beside
/// dense nets a rim is paid what it reads (row `PF12845`).
#[test]
fn a_thread_shells_within_a_small_grant() {
    for (turns, grant) in [(3.0, 3_000_000), (6.0, 5_000_000)] {
        let thread = Thread {
            pitch: 1.0,
            turns,
            start: 90.0,
        };
        let body = thread.body();
        let made = with(Proofs::Sample, |cx| {
            let grant = &mut Budget::new(grant);
            cx.metered(grant, |cx| shell(&body, &[], mm(-0.5), Join::Extend, cx))
        });
        let got = vol(&body) - vol(&made.unwrap().body);
        assert!((got - thread.void(0.5)).abs() < 1e-4, "{thread:?}: {got}");
    }
}
