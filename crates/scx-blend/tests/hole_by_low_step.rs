// Written for solidcorex. Apache-2.0.
//! A thin hole through a block beside a low step, both edges of the step rounded in one call by almost
//! the step's height (row `PF10024`): the round of the foot ends on the round of the edge above it, and
//! the hole goes through whichever of the two it stands under. At one place of the hole the body had
//! 72 mm³ too little, with no message.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edges_at, mm, sound, union, vol};

/// The block, 30 long: its depth, the height of its low part, the step's riser and its height.
const LONG: f64 = 30.0;
const DEEP: f64 = 20.0;
const LOW: f64 = 10.0;
const RISER: f64 = 8.0;
const RISE: f64 = 7.7;
/// The radius of both rounds, and of the hole.
const R: f64 = 7.3;
const HOLE: f64 = 0.17;

/// The section across the step after the rounds: the ball of the foot stands on the low part and
/// against the round of the edge above.
struct Profile {
    /// Where the foot's round begins, the two rounds meet, and the upper one ends.
    at: [f64; 3],
}

impl Profile {
    fn new() -> Self {
        let upper = [RISER + R, LOW + RISE - R];
        let foot = upper[0] - (4.0 * R * R - fmath::powi(LOW + R - upper[1], 2)).sqrt();
        Self {
            at: [foot, 0.5 * (foot + upper[0]), upper[0]],
        }
    }

    /// The body's height `y` from the front.
    fn height(&self, y: f64) -> f64 {
        let [foot, meet, top] = self.at;
        if y <= foot {
            LOW
        } else if y <= meet {
            LOW + R - (R * R - (y - foot) * (y - foot)).sqrt()
        } else if y <= top {
            LOW + RISE - R + (R * R - (y - top) * (y - top)).sqrt()
        } else {
            LOW + RISE
        }
    }

    /// The prism's volume: the section by the midpoint rule, its stations closer at the ends of each arc.
    fn prism(&self) -> f64 {
        let [a, b, c] = self.at;
        let n = 20_000;
        let mut area = 0.0;
        for [from, to] in [[0.0, a], [a, b], [b, c], [c, DEEP]] {
            for i in 0..n {
                let t = (f64::from(i) + 0.5) / f64::from(n);
                let y = from + (to - from) * t * t * (3.0 - 2.0 * t);
                area += self.height(y) * (to - from) * 6.0 * t * (1.0 - t) / f64::from(n);
            }
        }
        LONG * area
    }

    /// What a hole about `y` takes, up to the rounded top over it.
    fn hole(&self, y: f64) -> f64 {
        let n = 4000;
        let step = std::f64::consts::PI / f64::from(n);
        (0..n)
            .map(|i| {
                let (sin, cos) = fmath::sin_cos((f64::from(i) + 0.5) * step);
                self.height(y - HOLE * cos) * 2.0 * HOLE * HOLE * sin * sin * step
            })
            .sum()
    }
}

/// Both edges of the step rounded, every piece of them where the hole parts them, with the hole `y`
/// from the front.
fn rounded(y: f64, upper_first: bool, proofs: Proofs) -> Result<Brep, InsertError> {
    let low = block([0.0; 3], [LONG, DEEP, LOW]);
    let step = block([0.0, RISER, LOW], [LONG, DEEP - RISER, RISE]);
    let drill = cylinder([15.0, y, -1.0], [0.0, 0.0, 1.0], HOLE, 30.0);
    let body = cut(&union(&low, &step), &drill);
    let on = |x: f64| [[x, RISER, LOW], [x, RISER, LOW + RISE]];
    let mut edges = edges_at(&body, &[on(5.0), on(25.0)].concat());
    edges.sort_unstable();
    edges.dedup();
    if upper_first {
        edges.reverse();
    }
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(&body, &[ask], &mut cx).map(|d| d.done.body)
}

/// The hole from 4 to 17 from the front in steps of a half, and at 8.7, where the fault was. At 8 it
/// stands in the riser itself and parts both edges: refused by name there.
#[test]
fn a_thin_hole_beside_a_low_step_takes_only_itself_at_every_place() {
    let section = Profile::new();
    let prism = section.prism();
    for i in 0..=27 {
        let y = if i == 27 {
            8.7
        } else {
            4.0 + 0.5 * f64::from(i)
        };
        let upper_first = i % 2 == 1;
        let body = rounded(y, upper_first, Proofs::Sample);
        if (y - RISER).abs() < HOLE {
            assert!(
                matches!(&body, Err(e) if ["blend_past_parted_edge", "blend_over_opening"].contains(&e.name())),
                "hole at {y}: {body:?}"
            );
            continue;
        }
        let body = body.unwrap_or_else(|e| panic!("hole at {y}: {e:?}"));
        sound(&format!("hole at {y}"), &body);
        let truth = prism - section.hole(y);
        let got = vol(&body);
        assert!(
            (got - truth).abs() < 1e-4,
            "hole at {y}, upper edge first {upper_first}: {got}, not {truth}"
        );
    }
}

/// The same under Prove, in both orders, where the hole stands under either round and by the place
/// where the two meet.
#[test]
fn a_thin_hole_under_two_rounds_is_proved() {
    let section = Profile::new();
    let prism = section.prism();
    for y in [5.0, 8.7, 12.0] {
        for upper_first in [false, true] {
            let body = rounded(y, upper_first, Proofs::Prove)
                .unwrap_or_else(|e| panic!("hole at {y}: {e:?}"));
            sound(&format!("hole at {y}"), &body);
            let truth = prism - section.hole(y);
            let got = vol(&body);
            assert!(
                (got - truth).abs() < 1e-4,
                "hole at {y}, upper edge first {upper_first}: {got}, not {truth}"
            );
        }
    }
}
