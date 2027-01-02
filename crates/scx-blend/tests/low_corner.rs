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

use std::collections::BTreeSet;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeExtension, EdgeOverflow, InsertError, MadeBlend,
    Size, SurfaceExtension, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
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
    /// How far the turned part is moved.
    by: [f64; 3],
}

impl Part<'_> {
    fn place(&self, p: [f64; 2], z: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(self.turn);
        let [x, y, up] = self.by;
        Point3::new(x + c * p[0] - s * p[1], y + s * p[0] + c * p[1], up + z)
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
        let up = self.by[2];
        let span = Span::new(Length::from_mm(up + from), Length::from_mm(up + to));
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

    /// The top edge from the pad's corner `k`.
    fn top(&self, body: &Brep, k: usize) -> EdgeId {
        let (a, b) = (self.pad[k], self.pad[(k + 1) % self.pad.len()]);
        let mid = [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1])];
        self.edge(body, mid, PLATE + self.high)
    }

    /// The upright at the pad's corner `k`.
    fn upright(&self, body: &Brep, k: usize) -> EdgeId {
        self.edge(body, self.pad[k], PLATE + self.high / 2.0)
    }

    /// Rounded by `picks`, an edge and its radius each, in that order, Full clean.
    fn rounded(&self, body: &Brep, picks: &[(EdgeId, f64)], over: EdgeOverflow) -> Blended {
        let asks: Vec<BlendAsk> = picks.iter().map(|&(e, r)| round(e, r)).collect();
        let opts = BlendOptions {
            edge_overflow: over,
            ..BlendOptions::default()
        };
        let what = format!("{picks:?} {over:?}, turned {}", self.turn);
        let done =
            with(|cx| blend_with(body, &asks, &opts, cx)).unwrap_or_else(|e| panic!("{what}: {e}"));
        full_clean(&done.done.body, &what);
        done
    }

    /// The volume of the part whose pad is a column of its outline, 30 high and on nothing, rounded by
    /// `tops` and `uprights` (a corner and a radius each) in one request and cut off below its top at
    /// the pad's height. The block that keeps the rest stands clear of the column on all other sides: a
    /// corner's patch is tangent to the column's own planes, where a Boolean often does not finish.
    fn clipped(&self, tops: &[(usize, f64)], uprights: &[(usize, f64)]) -> f64 {
        let tall = 30.0;
        let to = PLATE + self.high;
        let column = self.prism(self.pad, to - tall, to);
        let picks: Vec<(EdgeId, f64)> = tops
            .iter()
            .map(|&(k, r)| (self.top(&column, k), r))
            .chain(
                uprights
                    .iter()
                    .map(|&(k, r)| (self.edge(&column, self.pad[k], to - tall / 2.0), r)),
            )
            .collect();
        let column = self.rounded(&column, &picks, PAST).done.body;
        let h = HALF;
        let slab = self.prism(&[[-h, -h], [h, -h], [h, h], [-h, h]], PLATE, to + tall);
        let cut = with(|cx| {
            boolean(&column, &slab, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        });
        4.0 * HALF * HALF * PLATE + volume_of(&cut)
    }

    /// The volume by the integral over the height (module docs), a round `r` of all the picks.
    fn truth(&self, tops: &[usize], uprights: &[usize], r: f64, kept: bool) -> f64 {
        self.truth_of(tops, uprights, (r, r), kept)
    }

    /// [`Part::truth`] with the uprights' radius `upright`, not under the tops' `r` by more than a hair.
    fn truth_of(
        &self,
        tops: &[usize],
        uprights: &[usize],
        (r, upright): (f64, f64),
        kept: bool,
    ) -> f64 {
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
                    let arc = upright - inset;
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

fn round(e: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

/// The picks whose edge asked to be kept is not, as the warnings name them.
fn passed(done: &Blended) -> BTreeSet<Entity> {
    let past = WarningKind::PickNotHonoured {
        why: NotHonoured::EdgeRolledPast,
    };
    let said = done.done.report.warnings.iter();
    said.filter(|w| w.kind == past).map(|w| w.entity).collect()
}

/// Whether a warning says that an edge asked to be kept is not.
fn warned(done: &Blended) -> bool {
    !passed(done).is_empty()
}

/// The radius from which `r` on all three edges of a corner is kept on a wall of `high`, by the arc
/// `r - c` it leaves on the top being `times` the length `sqrt(2 r t)`.
fn switch(high: f64, times: f64) -> f64 {
    let left = |r: f64| r - (r * r - (r - high) * (r - high)).sqrt();
    let tol = Document::default().resolution().approx().mm();
    let (mut lo, mut hi) = (high, 2.0 * high);
    for _ in 0..60 {
        let r = f64::midpoint(lo, hi);
        if left(r) < times * (2.0 * r * tol).sqrt() {
            lo = r;
        } else {
            hi = r;
        }
    }
    hi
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
    by: [0.0; 3],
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
            let hi = switch(high, over);
            for turn in [0.0, 0.3, 1.1] {
                let part = Part { high, turn, ..PAD };
                part.right(&[1, 2], &[2], hi, KEEP, true);
                part.right(&[0, 1, 2, 3], &[0, 1, 2, 3], hi, KEEP, true);
            }
        }
    }
}

/// Two tops a hair either side of the upright's radius, which is the switch's: the narrower alone would
/// be kept and the wider alone not. One ball turns about an upright only between two rounds of one
/// radius, so neither way round is kept, in either order of the picks. What builds rolls past, both tops
/// named, with the corner a tall column gets; mostly the Boolean does not finish that corner, a patch
/// tangent to the top, and the request is refused by the name of the rolled route, never of the kept
/// one (`PF9830`). Two of the narrower are kept.
#[test]
fn tops_of_two_radii_at_an_upright_are_not_kept_whichever_is_wider() {
    let up = 4.489_858_165_711_365;
    let body = PAD.body();
    let (a, b, u) = (PAD.top(&body, 1), PAD.top(&body, 2), PAD.upright(&body, 2));
    let both = BTreeSet::from([Entity::Edge(a), Entity::Edge(b)]);
    let opts = BlendOptions {
        edge_overflow: KEEP,
        ..BlendOptions::default()
    };
    let mut built = 0;
    // about the switch, and well over it, where about one in four is built: which ones changes with the
    // last digits of the patch
    for (mid, d) in [
        (up, 2e-6),
        (up, 1e-5),
        (5.0, 1e-3),
        (4.6, 0.1),
        (5.0, 0.1),
        (5.5, 0.1),
        (6.0, 1e-4),
    ] {
        for (ra, rb) in [(mid - d, mid + d), (mid + d, mid - d)] {
            let mut picks = [(a, ra), (b, rb), (u, mid)];
            for _ in 0..2 {
                let asks = picks.map(|(e, r)| round(e, r));
                let done = with(|cx| blend_with(&body, &asks, &opts, cx));
                picks.reverse();
                let done = match done {
                    Ok(done) => done,
                    Err(e) => {
                        assert!(matches!(e, InsertError::Crease { .. }), "{ra} {rb}: {e}");
                        continue;
                    }
                };
                built += 1;
                full_clean(&done.done.body, "two radii");
                assert_eq!(passed(&done), both, "{ra} {rb}");
                let got = volume_of(&done.done.body);
                let truth = PAD.clipped(&[(1, ra), (2, rb)], &[(2, mid)]);
                assert!((got - truth).abs() < 1e-6, "{ra} {rb}: {got}, not {truth}");
            }
        }
    }
    assert!(built > 0, "none built");
    for (r, kept) in [(up - 1e-5, true), (up + 1e-5, false)] {
        // rolled past, the upright is a hair narrower than the tops: the tall column's corner
        let truth = if kept {
            PAD.truth_of(&[1, 2], &[2], (r, up), kept)
        } else {
            PAD.clipped(&[(1, r), (2, r)], &[(2, up)])
        };
        let asks = [(a, r), (b, r), (u, up)].map(|(e, r)| round(e, r));
        match with(|cx| blend_with(&body, &asks, &opts, cx)) {
            Ok(done) => {
                assert_eq!(passed(&done).is_empty(), kept, "{r}");
                let got = volume_of(&done.done.body);
                assert!((got - truth).abs() < 1e-6, "{r}: {got}, not {truth}");
            }
            Err(e) => panic!("{r}: {e}"),
        }
    }
}

/// At the switch itself the measured height decides nothing: turned and moved, the part rolls past and
/// says so; a little over it, it is kept wherever it stands.
#[test]
fn the_switch_does_not_move_with_the_part() {
    for high in [1.0, 4.0, 10.0] {
        for turn in [0.0, 0.3, 1.1, 2.0] {
            for by in [[0.0; 3], [311.7, -205.3, 97.1], [-1003.9, 777.7, -503.3]] {
                let part = Part {
                    high,
                    turn,
                    by,
                    ..PAD
                };
                part.right(&[1, 2], &[2], switch(high, 4.0), KEEP, false);
                part.right(&[1, 2], &[2], switch(high, 4.05), KEEP, true);
            }
        }
    }
}

/// One upright too narrow to keep its arc rolls the whole top past its foot: every top edge is named,
/// those at the other corners too.
#[test]
fn one_upright_too_narrow_is_said_of_every_top_edge() {
    let body = PAD.body();
    let tops: Vec<(EdgeId, f64)> = (0..4).map(|k| (PAD.top(&body, k), 5.0)).collect();
    let all: BTreeSet<Entity> = tops.iter().map(|t| Entity::Edge(t.0)).collect();
    let mut picks = tops;
    picks.push((PAD.upright(&body, 0), 5.0));
    assert!(!warned(&PAD.rounded(&body, &picks, KEEP)));
    picks.push((PAD.upright(&body, 2), 4.9));
    let done = PAD.rounded(&body, &picks, KEEP);
    assert_eq!(passed(&done), all);
    let truth = PAD.clipped(&[0, 1, 2, 3].map(|k| (k, 5.0)), &[(0, 5.0), (2, 4.9)]);
    let got = volume_of(&done.done.body);
    assert!((got - truth).abs() < 1e-6, "{got}, not {truth}");
}

/// Tops of 5 with an upright of 2: the corner is the one a tall column of the outline gets, cut off at
/// the pad's height. That is agreement with the corner rule as it is, not a check of the rule (rows
/// `PF9829`, `PF9830`).
#[test]
fn an_upright_narrower_than_the_tops_is_the_tall_columns_corner() {
    let body = PAD.body();
    let (a, b, up) = (PAD.top(&body, 1), PAD.top(&body, 2), PAD.upright(&body, 2));
    let tall = PAD.clipped(&[(1, 5.0), (2, 5.0)], &[(2, 2.0)]);
    assert!((tall - 39_290.169_224).abs() < 1e-6, "{tall}");
    for over in [PAST, KEEP] {
        let done = PAD.rounded(&body, &[(a, 5.0), (b, 5.0), (up, 2.0)], over);
        let got = volume_of(&done.done.body);
        assert!((got - tall).abs() < 1e-6, "{over:?}: {got}, not {tall}");
        let named = if over == KEEP {
            BTreeSet::from([Entity::Edge(a), Entity::Edge(b)])
        } else {
            BTreeSet::new()
        };
        assert_eq!(passed(&done), named, "{over:?}");
    }
}

/// Each pick with a choice of its own for its ends (row `PF9455`), which name edges of the part and not
/// of the column blended: the walls the rounds end on are square, so every choice gives the one body.
#[test]
fn the_ends_choices_of_single_edges_are_carried() {
    let body = PAD.body();
    let picks = [PAD.top(&body, 1), PAD.top(&body, 2), PAD.upright(&body, 2)];
    let choices = [SurfaceExtension::Follow, SurfaceExtension::Tangent];
    let asks = picks.map(|e| round(e, 5.0));
    for (over, kept) in [(PAST, false), (KEEP, true)] {
        for k in 0..2 {
            let listed = (0..3).map(|i| EdgeExtension::new(picks[i], choices[(i + k) % 2]));
            let opts = BlendOptions {
                edge_overflow: over,
                edge_extensions: listed.collect(),
                ..BlendOptions::default()
            };
            let done = with(|cx| blend_with(&body, &asks, &opts, cx)).unwrap();
            full_clean(&done.done.body, "listed ends");
            let (got, truth) = (
                volume_of(&done.done.body),
                PAD.truth(&[1, 2], &[2], 5.0, kept),
            );
            assert!(
                (got - truth).abs() < 1e-6,
                "{over:?} {k}: {got}, not {truth}"
            );
        }
    }
}
