// Written for solidcorex. Apache-2.0.
//! A bore with a thread-shaped groove, its two ends flat and blunt, offset: the wall moves the
//! flanks along the axis by more than half the pitch, so another turn's crossing with an end's
//! plane is nearer the old corner than the corner's own (row `PF10145`). Each corner goes where
//! the faces' moves take it.
//!
//! The truth is worked out from the dimensions: each flank moved is a screw sweep of the moved
//! line, the groove's ends are flat faces through the axis moved by the wall.
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_6, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};
use scx_planar::Region;

use crate::sc_b11::{cylinder, face_at, frame, mm, polygon, vol, with_cx};

/// The bore's radius, the groove's floor, half its floor's width, where its middle starts, and
/// how high the bore is (from z 5).
const BORE: f64 = 2.4585;
const FLOOR: f64 = 3.0;
const HALF: f64 = 0.0625;
const MID: f64 = 10.6;
const HIGH: f64 = 34.0;

/// The groove: its pitch, how many turns, and how many degrees round from the bore's seam it
/// starts.
#[derive(Clone, Copy, Debug)]
pub struct Groove {
    pub pitch: f64,
    pub turns: f64,
    pub start: f64,
}

/// How far the faces move: the bore, the floor and the ends, then the lower and the upper flank.
#[derive(Clone, Copy, Debug)]
pub struct Wall {
    pub rest: f64,
    pub low: f64,
    pub high: f64,
}

impl Wall {
    pub const fn all(wall: f64) -> Self {
        Self {
            rest: wall,
            low: wall,
            high: wall,
        }
    }
}

/// `f` with its proofs taken as `proofs`.
pub fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

impl Groove {
    /// The bore with this groove in it, as one solid.
    pub fn tool(self) -> Brep {
        let (sin, cos) = fmath::sin_cos(self.start.to_radians());
        let half = HALF + 0.7 * fmath::tan(FRAC_PI_6);
        let groove = with_cx(|cx| {
            let section = polygon(&[
                [2.3, MID - half],
                [FLOOR, MID - HALF],
                [FLOOR, MID + HALF],
                [2.3, MID + half],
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
        let bore = cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], BORE, HIGH);
        with(Proofs::Sample, |cx| {
            boolean(&bore, &groove, BooleanOp::Union, cx).unwrap().body
        })
    }

    /// How far a flank moved by `w` stands from the groove's middle at radius `r`: the flank's
    /// line, moved along the normal of its screw sweep.
    fn height(self, r: f64, w: f64) -> f64 {
        let (t, k) = (fmath::tan(FRAC_PI_6), self.pitch / TAU);
        // the old flank's point at `q` moves to radius `to(q).0`, which grows with `q`
        let to = |q: f64| {
            let n = (1.0 + t * t + (k / q) * (k / q)).sqrt();
            let (a, b) = (q + w * t / n, w * k / (q * n));
            let up = HALF + (FLOOR - q) * t + w / n + k * fmath::atan2(b, a);
            (fmath::hypot(a, b), up)
        };
        let (mut lo, mut hi) = (0.5, 8.0);
        for _ in 0..60 {
            let q = 0.5 * (lo + hi);
            if to(q).0 < r { lo = q } else { hi = q }
        }
        to(lo).1
    }

    /// The volume of the tool with its faces moved by `m`, turns that run into each other
    /// counted once each.
    pub fn volume(self, m: Wall) -> f64 {
        let (r0, r1) = (BORE + m.rest, FLOOR + m.rest);
        let n = 400;
        let h = (r1 - r0) / f64::from(n);
        let mut grown = 0.0;
        for i in 0..=n {
            let r = r0 + h * f64::from(i);
            let k = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i => 2.0 + 2.0 * f64::from(i % 2),
            };
            let round = TAU * self.turns + 2.0 * fmath::asin(m.rest / r);
            grown += k * h / 3.0 * r * round * (self.height(r, m.low) + self.height(r, m.high));
        }
        PI * r0 * r0 * (HIGH + 2.0 * m.rest) + grown
    }

    /// The eight corners of the grown groove, each on the turn it came from: the end it bounds
    /// moves back, or on, by the wall.
    pub fn corners(self, m: Wall) -> Vec<Point3> {
        let mut out = Vec::new();
        for r in [BORE + m.rest, FLOOR + m.rest] {
            let on = fmath::asin(m.rest / r);
            for round in [-on, TAU * self.turns + on] {
                let mid = MID + self.pitch * round / TAU;
                let (sin, cos) = fmath::sin_cos(round + self.start.to_radians());
                for z in [mid - self.height(r, m.low), mid + self.height(r, m.high)] {
                    out.push(Point3::new(r * cos, r * sin, z));
                }
            }
        }
        out
    }

    /// The tool with its faces moved by `m`.
    pub fn grown(self, m: Wall, proofs: Proofs) -> Result<Brep, OffsetError> {
        let tool = self.tool();
        // the flanks, picked half way along the groove
        let round = 0.5 * self.turns;
        let (sin, cos) = fmath::sin_cos(TAU * round + self.start.to_radians());
        let up = HALF + (FLOOR - 2.75) * fmath::tan(FRAC_PI_6);
        let flank = |z: f64| {
            face_at(
                &tool,
                [2.75 * cos, 2.75 * sin, MID + self.pitch * round + z],
            )
        };
        let (low, high) = (flank(-up), flank(up));
        let asks: Vec<_> = tool
            .faces()
            .map(scx_brep::Face::id)
            .map(|f| match f {
                f if f == low => (f, mm(m.low)),
                f if f == high => (f, mm(m.high)),
                f => (f, mm(m.rest)),
            })
            .collect();
        with(proofs, |cx| {
            offset_faces(&tool, &asks, Join::Extend, cx).map(|d| d.body)
        })
    }

    /// What is wrong with `body` as this tool moved by `m`, if anything: its volume, or a corner
    /// that is not on its own turn.
    pub fn wrong(self, body: &Brep, m: Wall) -> Option<String> {
        let (v, want) = (vol(body), self.volume(m));
        if (v - want).abs() > 1.0e-4 {
            return Some(format!("volume {v:.6} for {want:.6}"));
        }
        self.corners(m).into_iter().find_map(|p| {
            let near = body.vertices().map(|v| v.point().distance(p));
            let near = near.fold(f64::INFINITY, f64::min);
            (near > 2.0e-5).then(|| format!("no corner at {p:?}, nearest {near:.2e}"))
        })
    }
}

/// Each `(turns, wall)` built and right, its corners on their own turns.
fn build(pitch: f64, start: f64, proofs: Proofs, cases: &[(f64, Wall)]) {
    let bad: Vec<String> = cases
        .iter()
        .filter_map(|&(turns, m)| {
            let g = Groove {
                pitch,
                turns,
                start,
            };
            let what = match g.grown(m, proofs) {
                Ok(body) => g.wrong(&body, m)?,
                Err(e) => format!("{e:?}"),
            };
            Some(format!("{g:?} {m:?} {proofs:?}: {what}"))
        })
        .collect();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// At a wall of 0.5 the section with the next turn is nearer the old corner by 0.62 to 0.71.
#[test]
fn a_blunt_end_keeps_its_turn_past_half_the_pitch() {
    let cases = [
        (0.7, 0.5),
        (0.8, 0.5),
        (0.8, 0.8),
        (0.6, 1.2),
        (0.7, 1.2),
        (0.8, 1.2),
    ];
    build(
        1.0,
        37.0,
        Proofs::Sample,
        &cases.map(|(n, w)| (n, Wall::all(w))),
    );
}

#[test]
fn a_blunt_end_keeps_its_turn_where_the_flanks_move_apart() {
    let m = |low, high| Wall {
        rest: 0.5,
        low,
        high,
    };
    build(
        1.0,
        37.0,
        Proofs::Sample,
        &[(0.8, m(0.5, 0.17)), (0.8, m(0.17, 0.5))],
    );
}

#[test]
fn a_blunt_end_of_a_coarser_thread_keeps_its_turn() {
    build(
        2.0,
        37.0,
        Proofs::Sample,
        &[(0.75, Wall::all(0.7)), (0.75, Wall::all(0.85))],
    );
}

/// In Prove the helix comes cut where the flank's net runs on past its end, and the piece without
/// the corner passes as near the old one, so thin walls were refused too.
#[test]
fn a_blunt_end_is_found_on_the_run_past_the_flank_in_prove() {
    build(
        1.0,
        37.0,
        Proofs::Prove,
        &[(0.5, Wall::all(0.1)), (0.8, Wall::all(0.5))],
    );
}

/// From 0.95 turns at these walls the grown ends pass each other, so the floor covers a part of
/// its cylinder twice, and at 2.6 turns the bore's wall too: refused by the face whose loop crosses
/// itself, not as a defect.
#[test]
fn ends_that_pass_each_other_are_refused_by_the_loop_that_crosses_itself() {
    for (turns, wall) in [(0.95, 0.8), (1.1, 0.8), (2.6, 1.2)] {
        let g = Groove {
            pitch: 1.0,
            turns,
            start: 37.0,
        };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let e = g.grown(Wall::all(wall), proofs).unwrap_err();
            assert!(
                matches!(
                    e,
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                        cause: Some(TopologyCause::LoopCrossesItself { .. }),
                        ..
                    })
                ),
                "{turns} turns, wall {wall}, {proofs:?}: {e:?}"
            );
        }
    }
}
