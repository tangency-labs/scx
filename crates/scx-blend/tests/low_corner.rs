// Written for solidcorex. Apache-2.0.
//! A low pad on a plate, its top edges and the uprights between them blended in one request wider
//! than the pad is high (rows `PF9559` and `PF9560`), rolled past the pad's foot or keeping it.
//!
//! Every volume is held to an integral over the height, made here from the outline alone. At the
//! height `h` over the balls' centre each blended side has moved in by `i(h)`, and an upright's round
//! `r` between two of them is an arc of `r - i(h)` about the same axis. Rolled past,
//! `i = r - sqrt(r^2 - h^2)`; ending on the foot, `i = sqrt(r^2 - (r - H)^2) - sqrt(r^2 - h^2)`, `H`
//! the pad's height.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, MadeBlend, Size,
    blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The plate's half side, its height, and the pad's.
const HALF: f64 = 30.0;
const PLATE: f64 = 10.0;
const HIGH: f64 = 4.0;

const KEEP: EdgeOverflow = EdgeOverflow::KeepEdges;
const PAST: EdgeOverflow = EdgeOverflow::RollPast;

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The turn of the whole part about the vertical, the part's own places turned with it.
#[derive(Clone, Copy)]
struct Part<'a> {
    pad: &'a [[f64; 2]],
    high: f64,
    turn: f64,
}

impl Part<'_> {
    fn place(&self, p: [f64; 2], z: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(self.turn);
        Point3::new(c * p[0] - s * p[1], s * p[0] + c * p[1], z)
    }

    fn prism(&self, outline: &[[f64; 2]], from: f64, to: f64) -> Brep {
        let at = |k: usize| {
            let p = self.place(outline[k % outline.len()], 0.0);
            Point2::new(p.x, p.y)
        };
        let sides = (0..outline.len())
            .map(|k| Segment::line(at(k), at(k + 1)))
            .collect();
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(from), Length::from_mm(to));
        with(|cx| extrude(&region, &frame, span, cx).unwrap().body)
    }

    fn body(&self) -> Brep {
        let pad = self.prism(self.pad, PLATE, PLATE + self.high);
        let h = HALF;
        let plate = self.prism(&[[-h, -h], [h, -h], [h, h], [-h, h]], 0.0, PLATE);
        with(|cx| boolean(&plate, &pad, BooleanOp::Union, cx).unwrap().body)
    }

    fn edge(&self, body: &Brep, p: [f64; 2], z: f64) -> EdgeId {
        let q = self.place(p, z);
        body.edges()
            .find(|e| e.middle().is_some_and(|m| (m - q).length() < 1e-9))
            .unwrap_or_else(|| panic!("no edge at {q:?}"))
            .id()
    }

    /// The pad's top edges `tops` (each from the corner of its number) and the uprights at its
    /// corners `uprights`, blended together.
    fn blended(
        &self,
        tops: &[usize],
        uprights: &[usize],
        (size, section): (Size, Section),
        edge_overflow: EdgeOverflow,
    ) -> Result<Blended, InsertError> {
        let body = self.body();
        let n = self.pad.len();
        let mid = |k: usize| {
            let (a, b) = (self.pad[k], self.pad[(k + 1) % n]);
            [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1])]
        };
        let edges = tops
            .iter()
            .map(|&k| self.edge(&body, mid(k), PLATE + self.high))
            .chain(
                uprights
                    .iter()
                    .map(|&k| self.edge(&body, self.pad[k], PLATE + self.high / 2.0)),
            )
            .collect();
        let asks = [BlendAsk {
            edges,
            size,
            section,
        }];
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        with(|cx| blend_with(&body, &asks, &opts, cx))
    }

    /// The volume by the integral over the height (module docs), a round `r` of all the picks.
    fn truth(&self, tops: &[usize], uprights: &[usize], r: f64, kept: bool) -> f64 {
        let (n, high) = (self.pad.len(), self.high);
        let up = r - high;
        let back = if kept { (r * r - up * up).sqrt() } else { r };
        let area = |inset: f64| {
            let point = |k: usize| Point2::new(self.pad[k % n][0], self.pad[k % n][1]);
            let dir = |k: usize| {
                let d = point(k + 1) - point(k);
                d * (1.0 / d.length())
            };
            let moved = |k: usize| if tops.contains(&(k % n)) { inset } else { 0.0 };
            // each corner, its two sides moved in
            let at: Vec<Point2> = (0..n)
                .map(|k| {
                    let (a, b) = (dir(k + n - 1), dir(k));
                    let (i, j) = (moved(k + n - 1), moved(k));
                    let sin = a.cross(b);
                    point(k) + (b * i - a * j) * (1.0 / sin)
                })
                .collect();
            let whole: f64 = (0..n)
                .map(|k| at[k].to_vec().cross(at[(k + 1) % n].to_vec()) / 2.0)
                .sum();
            let lost: f64 = uprights
                .iter()
                .map(|&k| {
                    let (a, b): (Vec2, Vec2) = (dir(k + n - 1), dir(k));
                    let turn = fmath::atan2(a.cross(b), a.dot(b));
                    let arc = r - inset;
                    arc * arc * (fmath::tan(turn / 2.0) - turn / 2.0)
                })
                .sum();
            whole - lost
        };
        // h = r sin t, which is smooth at the ball's top
        let from = fmath::asin(up.max(0.0) / r);
        let (n, half) = (2000, std::f64::consts::FRAC_PI_2);
        let step = (half - from) / f64::from(n);
        let f = |t: f64| area(back - r * fmath::cos(t)) * r * fmath::cos(t);
        let sum: f64 = (0..=n)
            .map(|k| {
                let w = if k == 0 || k == n {
                    1.0
                } else if k % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * f(from + f64::from(k) * step)
            })
            .sum();
        let plate = 4.0 * HALF * HALF * PLATE;
        // under the balls' centres only the uprights' rounds take anything
        plate + sum * step / 3.0 + (-up).max(0.0) * area(0.0)
    }

    /// Blended as asked, Full clean, at the integral's volume; whether a warning says that an edge
    /// asked to be kept is not.
    fn right(&self, tops: &[usize], uprights: &[usize], r: f64, over: EdgeOverflow, kept: bool) {
        let what = format!("{} high, r {r}, {tops:?} {uprights:?} {over:?}", self.high);
        let round = (Size::Radius(Length::from_mm(r)), Section::Circle);
        let done = self
            .blended(tops, uprights, round, over)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let out = &done.done.body;
        let truth = self.truth(tops, uprights, r, kept);
        let got = volume_of(out);
        assert!((got - truth).abs() < 1e-6, "{what}: {got}, not {truth}");
        full_clean(out, &what);
        assert_eq!(
            warned(&done),
            over == KEEP && !kept && r > self.high,
            "{what}: the warning"
        );
        let rest = done
            .made
            .iter()
            .filter(|m| matches!(m.blend(), MadeBlend::OnEdge(_)))
            .count();
        if kept {
            assert_eq!(rest, tops.len(), "{what}: the rounds that rest on a foot");
            // the ball's turn about an upright's arc is that corner's one face
            let turned = done.corners.iter().filter(|c| c.faces().len() == 1);
            assert_eq!(turned.count(), uprights.len(), "{what}: the corners");
        }
    }
}

/// Whether a warning says that an edge asked to be kept is not.
fn warned(done: &Blended) -> bool {
    done.done.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: NotHonoured::EdgeRolledPast
            }
        )
    })
}

fn volume_of(out: &Brep) -> f64 {
    volume(
        out,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(out: &Brep, what: &str) {
    let found = with(|cx| scx_check::check(out, cx, scx_check::Scope::Full).unwrap());
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
}

const SQUARE: [[f64; 2]; 4] = [[-15.0, -15.0], [15.0, -15.0], [15.0, 15.0], [-15.0, 15.0]];

const PAD: Part<'static> = Part {
    pad: &SQUARE,
    high: HIGH,
    turn: 0.0,
};

/// The user's three edges: the top edges at `(15, 0, 14)` and `(0, 15, 14)` and the upright between.
#[test]
fn the_ball_at_a_low_pads_corner_is_cut_by_the_plate() {
    for r in [3.0, 3.99, 4.0, 4.01, 4.5, 5.0, 9.0] {
        PAD.right(&[1, 2], &[2], r, PAST, false);
    }
    assert!((PAD.truth(&[1, 2], &[2], 5.0, false) - 39_279.501_209).abs() < 1e-6);
}

#[test]
fn three_kept_rounds_leave_the_foot_with_the_uprights_arc() {
    for r in [4.5, 5.0, 7.0, 9.0] {
        PAD.right(&[1, 2], &[2], r, KEEP, true);
    }
    PAD.right(&[1, 2], &[2], 3.0, KEEP, false);
    PAD.right(&[1, 2], &[2], 4.0, KEEP, false);
    // the arc left on the top is too short beside the length the ball lies flat there
    for r in [4.01, 4.1, 4.2, 4.4] {
        PAD.right(&[1, 2], &[2], r, KEEP, false);
    }
    assert!((PAD.truth(&[1, 2], &[2], 5.0, true) - 39_302.065_007).abs() < 1e-6);
}

#[test]
fn two_kept_rounds_meet_in_a_mitre() {
    for r in [4.01, 4.5, 5.0, 9.0] {
        PAD.right(&[1, 2], &[], r, KEEP, true);
    }
    PAD.right(&[1, 2], &[], 5.0, PAST, false);
    assert!((PAD.truth(&[1, 2], &[], 5.0, true) - 39_315.299_744).abs() < 1e-6);
}

#[test]
fn a_whole_pad_is_rounded_at_every_corner() {
    for (over, kept) in [(PAST, false), (KEEP, true)] {
        for r in [4.5, 5.0, 9.0] {
            PAD.right(&[0, 1, 2, 3], &[0, 1, 2, 3], r, over, kept);
        }
        PAD.right(&[0, 1, 2, 3], &[2], 5.0, over, kept);
        PAD.right(&[0, 1, 2], &[1, 2], 5.0, over, kept);
    }
}

/// A corner of 60 degrees and one of 120, the part turned by 0.3 as well.
#[test]
fn a_corner_that_is_not_square() {
    let slant = 20.0 / 3.0_f64.sqrt();
    let pad = [
        [-20.0, -10.0],
        [10.0, -10.0],
        [10.0 + slant, 10.0],
        [slant - 20.0, 10.0],
    ];
    for turn in [0.0, 0.3] {
        let part = Part {
            pad: &pad,
            turn,
            ..PAD
        };
        for (over, kept) in [(PAST, false), (KEEP, true)] {
            part.right(&[1, 2], &[2], 5.0, over, kept);
            part.right(&[0, 1], &[1], 5.0, over, kept);
        }
    }
}

/// An L's inner corner, its upright not asked: kept rounds are not built there, so they roll past the foot and say so.
#[test]
fn two_rounds_at_an_inner_corner_roll_past_the_foot_and_say_so() {
    let pad = [
        [-20.0, -20.0],
        [20.0, -20.0],
        [20.0, 0.0],
        [0.0, 0.0],
        [0.0, 20.0],
        [-20.0, 20.0],
    ];
    let part = Part { pad: &pad, ..PAD };
    for over in [KEEP, PAST] {
        part.right(&[2, 3], &[], 5.0, over, false);
    }
}

/// Pads of other heights, down to one the ball is nearly five times as wide as.
#[test]
fn pads_of_other_heights() {
    for (high, r) in [(1.0, 1.2), (1.0, 4.9), (2.0, 5.0), (8.0, 9.0), (10.0, 11.0)] {
        let part = Part { high, ..PAD };
        part.right(&[1, 2], &[2], r, PAST, false);
        part.right(&[1, 2], &[2], r, KEEP, true);
        part.right(&[1, 2], &[], r, KEEP, true);
    }
}

/// Chamfers of 5 on the same three edges: at the depth `t` each side is `5 - t` in, and the
/// upright's cuts a triangle of legs `5 - 2 (5 - t)` off what is left where that is above zero.
#[test]
fn three_chamfers_are_cut_by_the_plate() {
    let chamfer = (
        Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        Section::Chord,
    );
    let done = PAD.blended(&[1, 2], &[2], chamfer, PAST).unwrap();
    full_clean(&done.done.body, "chamfers");
    // sum over t 0..4 of (25 + t)^2, less (2 t - 5)^2 / 2 from t = 2.5
    let truth = 36_000.0 + (29.0 * 29.0 * 29.0 - 25.0 * 25.0 * 25.0) / 3.0 - 27.0 / 12.0;
    let got = volume_of(&done.done.body);
    assert!((got - truth).abs() < 1e-7, "{got}, not {truth}");
}

/// The least rounds that are kept: the arc `r - c` they leave on the top a little longer than the
/// ball lies flat there, `sqrt(2 r t)` with `t` the approximation tolerance.
#[test]
fn the_least_kept_rounds() {
    for high in [1.0_f64, 2.0, 4.0, 10.0] {
        for over in [4.05, 5.0] {
            let left = |r: f64| r - (r * r - (r - high) * (r - high)).sqrt();
            let tol = Document::default().resolution().approx().mm();
            let (mut lo, mut hi) = (high, 2.0 * high);
            for _ in 0..60 {
                let r = f64::midpoint(lo, hi);
                if left(r) < over * (2.0 * r * tol).sqrt() {
                    lo = r;
                } else {
                    hi = r;
                }
            }
            for turn in [0.0, 0.3, 1.1] {
                let part = Part { high, turn, ..PAD };
                part.right(&[1, 2], &[2], hi, KEEP, true);
                part.right(&[0, 1, 2, 3], &[0, 1, 2, 3], hi, KEEP, true);
            }
        }
    }
}
