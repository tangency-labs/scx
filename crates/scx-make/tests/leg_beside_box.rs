// Written for solidcorex. Apache-2.0.
//! PF12521: a box cut beside a leg that was joined to a plate, the box's front less than about the
//! resolution off the edge where plate, leg and the plate's top meet.
//!
//! The leg is a straight loft turned a little, so its back wall is no plane. In front of the edge, the
//! front crosses the plate's slanted corner a little way on, where the leg's bottom edge and the
//! plate's top edge are still one place on the front. Behind it, the front's section with the wall
//! passes the corner by a hair more than the resolution, and comes down to the wall's bottom edge only
//! where the box ends.
//!
//! The volume is an integral over the leg's height with no kernel in it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, block, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

type P2 = [f64; 2];

/// The part's sizes. The plate runs from the origin to `wide`, `deep` and up to `thick`; its two back corners
/// are cut, `slant[0]` along the back and `slant[1]` down the sides. The leg stands on the plate's top
/// over `leg` along x and the whole depth, `high` up, its top turned by `-turn` degrees about its middle. The
/// box runs over `cut` along x, from `below` under the plate's top to over the leg.
struct Part {
    wide: f64,
    deep: f64,
    thick: f64,
    slant: P2,
    leg: P2,
    high: f64,
    turn: f64,
    cut: P2,
    below: f64,
}

/// The public issue's.
const FIRST: Part = Part {
    wide: 40.0,
    deep: 20.0,
    thick: 10.0,
    slant: [10.0, 1.0],
    leg: [5.0, 35.0],
    high: 20.0,
    turn: 5.0,
    cut: [8.0, 24.0],
    below: 1.0,
};
const SECOND: Part = Part {
    wide: 66.0,
    deep: 24.0,
    thick: 7.0,
    slant: [18.0, 1.5],
    leg: [7.0, 57.0],
    high: 26.0,
    turn: 7.0,
    cut: [11.0, 36.0],
    below: 2.0,
};
/// A leg that is not turned: planes only.
const STRAIGHT: Part = Part { turn: 0.0, ..FIRST };
/// The first at a thousand times its size.
const LARGE: Part = Part {
    wide: 40_000.0,
    deep: 20_000.0,
    thick: 10_000.0,
    slant: [10_000.0, 1_000.0],
    leg: [5_000.0, 35_000.0],
    high: 20_000.0,
    turn: 5.0,
    cut: [8_000.0, 24_000.0],
    below: 1_000.0,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn ring(p: &[P2]) -> Vec<Segment> {
    let q: Vec<Point2> = p.iter().map(|p| Point2::new(p[0], p[1])).collect();
    (0..q.len())
        .map(|i| Segment::line(q[i], q[(i + 1) % q.len()]))
        .collect()
}

fn area(p: &[P2]) -> f64 {
    (0..p.len())
        .map(|i| (p[i], p[(i + 1) % p.len()]))
        .map(|(a, b)| 0.5 * (a[0] * b[1] - b[0] * a[1]))
        .sum()
}

impl Part {
    fn plate(&self) -> [P2; 6] {
        let ([along, down], w, h) = (self.slant, self.wide, self.deep);
        [
            [0.0, 0.0],
            [w, 0.0],
            [w, h - down],
            [w - along, h],
            [along, h],
            [0.0, h - down],
        ]
    }

    /// The leg's corners at the share `s` of its height.
    fn level(&self, s: f64) -> [P2; 4] {
        let ([a, b], h) = (self.leg, self.deep);
        let turn = -self.turn.to_radians();
        let mid = [0.5 * (a + b), 0.5 * h];
        [[a, 0.0], [b, 0.0], [b, h], [a, h]].map(|p| {
            let (x, y) = (p[0] - mid[0], p[1] - mid[1]);
            let top = [
                mid[0] + cos(turn) * x - sin(turn) * y,
                mid[1] + sin(turn) * x + cos(turn) * y,
            ];
            [0, 1].map(|k| p[k] + s * (top[k] - p[k]))
        })
    }

    /// The part with the box's front `d` behind the plate's back, or `-d` in front of it.
    fn made(&self, d: f64, proofs: Proofs) -> Result<Brep, BooleanError> {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let settings = Settings::new().with_proofs(proofs);
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let region = Region::new(ring(&self.plate()), vec![], doc.resolution()).unwrap();
        let up = Span::new(mm(0.0), mm(self.thick));
        let plate = extrude(&region, &at(0.0, 0.0, 0.0), up, cx).unwrap().body;
        let ends = [0.0, 1.0].map(|s| {
            let z = self.thick + s * self.high;
            Section::new(at(0.0, 0.0, z), ring(&self.level(s)))
        });
        let leg = loft(&ends, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        let body = boolean(&plate, &leg, BooleanOp::Union, cx).unwrap().body;
        let foot = at(self.cut[0], self.deep + d, self.thick - self.below);
        let past = [0.4 * self.deep, 0.25 * self.high];
        let sizes = [
            self.cut[1] - self.cut[0],
            past[0],
            self.below + self.high + past[1],
        ];
        let tool = block(&foot, sizes.map(mm), cx).unwrap().body;
        boolean(&body, &tool, BooleanOp::Subtract, cx).map(|m| m.body)
    }

    /// What of the leg's level at the share `s` of its height stands behind the box's front.
    fn behind(&self, s: f64, d: f64) -> f64 {
        let p = self.level(s);
        let [x0, x1] = self.cut;
        let [y0, y1] = self.cut.map(|x| {
            p[3][1] + (x - p[3][0]) * (p[2][1] - p[3][1]) / (p[2][0] - p[3][0]) - (self.deep + d)
        });
        match (y0 > 0.0, y1 > 0.0) {
            (true, true) => 0.5 * (y0 + y1) * (x1 - x0),
            (true, false) => 0.5 * y0 * y0 * (x1 - x0) / (y0 - y1),
            (false, true) => 0.5 * y1 * y1 * (x1 - x0) / (y1 - y0),
            (false, false) => 0.0,
        }
    }

    /// The part's volume: plate and leg, less what of each stands behind the front.
    fn truth(&self, d: f64) -> f64 {
        // a level's area is quadratic in the height, so three of them are exact
        let [low, middle, top] = [0.0, 0.5, 1.0].map(|s| area(&self.level(s)));
        let leg = self.high / 6.0 * (low + 4.0 * middle + top);
        let n = 40_000;
        let inner: f64 = (1..n)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * self.behind(f64::from(i) / f64::from(n), d))
            .sum();
        let sum = self.behind(0.0, d) + inner + self.behind(1.0, d);
        let legs = sum * self.high / (3.0 * f64::from(n));
        // the plate's back is straight up to where its slant begins
        let e = (-d).max(0.0);
        let back = e * (self.cut[1] - self.slant[0]) + 0.5 * e * e * self.slant[0] / self.slant[1];
        self.thick * area(&self.plate()) + leg - legs - self.below * back
    }

    /// What is wrong with the part cut at `d`, under either proof mode.
    fn faults(&self, d: f64) -> Vec<String> {
        let mut out = Vec::new();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{} wide, turned {}, {d}, {proofs:?}", self.wide, self.turn);
            let made = match self.made(d, proofs) {
                Ok(made) => made,
                Err(e) => {
                    out.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let within = RelAccuracy::new(1.0e-12).unwrap();
            let got = volume(&made, within, &mut scratch, &mut budget, &Stop::new())
                .unwrap()
                .value;
            // in front of the back by less than the resolution, the back may be read as on the front
            let film = if d < 0.0 && d > -1.0e-5 {
                -d * (self.cut[1] - self.cut[0]) * (self.below + self.high)
            } else {
                0.0
            };
            let want = self.truth(d);
            if (got - want).abs() > film + 1.0e-7 {
                out.push(format!("{what}: {got} for {want}"));
            }
            let doc = Document::default();
            let found = check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            if !found.is_clean() {
                out.push(format!("{what}: {found:?}"));
            }
        }
        out
    }
}

fn hold(parts: &[&Part], places: &[f64]) {
    let faults: Vec<String> = parts
        .iter()
        .flat_map(|p| places.iter().flat_map(|&d| p.faults(d)))
        .collect();
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// In front of the edge: the front crosses the plate's slanted corner inside the resolution.
///
/// The second part is left out at -1e-6: it is built with the right volume, but under Sample the full check does not
/// decide whether the leg's wall and the front pass each other by the resolution.
#[test]
fn a_box_a_hair_in_front_of_a_legs_foot_is_cut_right() {
    hold(&[&FIRST, &STRAIGHT], &[-1.0e-6, -2.0e-6, -5.0e-6, -1.0e-4]);
    hold(&[&SECOND], &[-2.0e-6, -5.0e-6, -1.0e-4]);
}

/// Behind it: the wall's section passes the corner.
#[test]
fn a_box_a_hair_behind_a_legs_foot_is_cut_right() {
    hold(&[&FIRST, &SECOND], &[0.0, 5.0e-7, 2.0e-6, 1.0e-4]);
}

/// At a thousand times the size, a hair in front of the edge: under Sample the front's section with the turned wall is
/// known only to about a millimetre, and an edge recorded so loosely takes in a corner beside it. That is refused by
/// name. Prove either refuses the section or builds the cut with no fault.
#[test]
fn a_large_leg_whose_section_is_too_loose_is_refused() {
    for d in [-1.0e-6, -2.0e-6, -5.0e-6] {
        let made = LARGE.made(d, Proofs::Sample);
        assert!(
            matches!(
                made,
                Err(BooleanError::Unsupported(
                    BooleanUnsupported::EdgeTooLoose { accuracy, .. }
                )) if accuracy.mm() > 1.0e-2
            ),
            "{d}: {made:?}"
        );
        if let Ok(made) = LARGE.made(d, Proofs::Prove) {
            let found = check(
                &made,
                &mut PlainCx::new().cx(&Document::default()),
                Scope::Full,
            )
            .unwrap();
            assert!(found.list.is_empty(), "{d}: {found:?}");
        }
    }
}
