// Written for solidcorex. Apache-2.0.
//! A round or chamfer of an arm's top edge where the arm runs into a round hub a little lower than
//! the arm (row `PF12540`, issue #3226).
//!
//! **The part.** An arm 40 x 2w x 10, `x` 0 to 40, `y` -w to w, `z` 0 to 10, and at its end an
//! upright cylinder of radius `R` and height `h` about `(40, 0)`, joined. The arm's side is a wall
//! down to the floor in front of the hub, and above the hub's top it runs on to the arm's end.
//!
//! **What fits.** A round of `r` of the arm's top edge takes from the arm alone. Where it reaches
//! under the hub's top, `r > 10 - h`, the hub stands there, so it keeps its size and ends on the
//! hub's side and top carried on into the arm. That is the arm blended first and joined to the hub
//! after, at any `r` the arm holds.
//!
//! **Truth.** At the height `z` the part's section is a rectangle, the arm with each blended side
//! moved in by the blend's setback there, together with a disc: the hub, its own radius less its rim's
//! setback. The rectangle's part in the disc is integrated across it; the sum over the height is
//! Gauss's rule on each stretch between the heights where a blend or the hub begins or ends, the steps
//! crowded toward both ends of a stretch, where a round's setback has a root.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const LENGTH: f64 = 40.0;
const TOP: f64 = 10.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The arm and the hub. `turn`: where the hub's seam lies about its axis, in degrees from `x`.
#[derive(Clone, Copy)]
struct Part {
    half: f64,
    radius: f64,
    height: f64,
    turn: f64,
}

/// The issue's part, the hub `height` high.
const fn hub(height: f64) -> Part {
    Part {
        half: 5.0,
        radius: 12.0,
        height,
        turn: 0.0,
    }
}

fn join(a: &Brep, b: &Brep) -> Brep {
    let how = BooleanOp::Union;
    with_cx(Proofs::Prove, |cx| boolean(a, b, how, cx).unwrap().body)
}

/// A box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let p = p.map(|[x, y]| Point2::new(x, y));
    let segs = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
    with_cx(Proofs::Prove, |cx| {
        let region = Region::new(segs.collect(), vec![], cx.doc.resolution()).unwrap();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, cx);
        made.unwrap().body
    })
}

impl Part {
    fn built(self) -> Brep {
        let arm = block([0.0, -self.half, 0.0], [LENGTH, self.half, TOP]);
        let (s, c) = self.turn.to_radians().sin_cos();
        let at = Frame::new(Point3::new(LENGTH, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0));
        let (radius, height) = (Length::from_mm(self.radius), Length::from_mm(self.height));
        let hub = with_cx(Proofs::Prove, |cx| {
            scx_make::cylinder(&at.unwrap(), radius, height, cx)
                .unwrap()
                .body
        });
        join(&arm, &hub)
    }

    /// The part's volume with the sides `ends` of the arm's top, at `-half` and at `half`, moved in by
    /// `set(depth)` at each depth under the top, down to `size`, and the hub's rim by the same if `rim`.
    fn truth(self, size: f64, set: impl Fn(f64) -> f64, ends: [bool; 2], rim: bool) -> f64 {
        let moved = |on: bool, depth: f64| {
            if on && (0.0..size).contains(&depth) {
                set(depth)
            } else {
                0.0
            }
        };
        let section = |z: f64| {
            let [a, b] = ends.map(|on| self.half - moved(on, TOP - z));
            let arm = if z < TOP { LENGTH * (a + b) } else { 0.0 };
            if z >= self.height {
                return arm;
            }
            let r = self.radius - moved(rim, self.height - z);
            // the disc's half chord, integrated from the axis to `y`
            let half = |y: f64| {
                let y = y.min(r);
                0.5 * (y * (r * r - y * y).sqrt() + r * r * (y / r).asin())
            };
            let shared = if z < TOP { half(a) + half(b) } else { 0.0 };
            arm + PI * r * r - shared
        };
        let mut at = [0.0, self.height, TOP, TOP - size, self.height - size];
        at.sort_by(f64::total_cmp);
        let pair = at.windows(2);
        pair.map(|w| gauss(w[0], w[1], section)).sum()
    }
}

/// `f` from `a` to `b`, 400 steps crowded toward both ends, three points each.
fn gauss(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const STEPS: u32 = 400;
    let mut sum = 0.0;
    for i in 0..STEPS {
        for (x, w) in [(-0.6_f64.sqrt(), 5.0), (0.0, 8.0), (0.6_f64.sqrt(), 5.0)] {
            let u = (f64::from(i) + 0.5 + 0.5 * x) / f64::from(STEPS);
            let at = a + (b - a) * u * u * (3.0 - 2.0 * u);
            sum += w * f(at) * 6.0 * u * (1.0 - u);
        }
    }
    sum * (b - a) / (18.0 * f64::from(STEPS))
}

/// A round's setback from its face at the depth `d` under the other.
fn rolled(r: f64) -> impl Fn(f64) -> f64 {
    move |d| r - (r * r - (r - d) * (r - d)).sqrt()
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let mut edges: Vec<_> = b.edges().collect();
    edges.sort_by(|a, b| off(a.shape()).total_cmp(&off(b.shape())));
    edges[0].id()
}

fn blended(proofs: Proofs, b: &Brep, edges: &[EdgeId], size: Size) -> Result<Brep, InsertError> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let edges = edges.to_vec();
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

fn radius(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
}

/// One clean solid of the volume `truth`.
fn holds(b: &Brep, truth: f64, what: &str) {
    let found = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, rel, &mut scratch, &mut budget, &Stop::new()).unwrap();
    let off = got.value - truth;
    assert!(
        off.abs() < 2e-6,
        "{what}: {} for {truth}, {off:e} off",
        got.value
    );
}

/// The arm's top edge at `-half` blended by `size`, in both modes.
fn one_edge(p: Part, size: f64, round: bool) {
    let b = p.built();
    let edge = edge_at(&b, [0.5 * LENGTH, -p.half, TOP]);
    let truth = if round {
        p.truth(size, rolled(size), [true, false], false)
    } else {
        p.truth(size, |d| size - d, [true, false], false)
    };
    for proofs in MODES {
        let (h, turn) = (p.height, p.turn);
        let what = format!(
            "{proofs:?} h {h} half {} turn {turn} {size} round {round}",
            p.half
        );
        let ask = if round { radius(size) } else { chamfer(size) };
        let made = blended(proofs, &b, &[edge], ask).unwrap_or_else(|e| panic!("{what}: {e}"));
        holds(&made, truth, &what);
    }
}

/// The volumes of the issue, worked out there by hand, as this file's integral gives them.
#[test]
fn the_truth_is_the_issues() {
    for (r, by_hand) in [
        (0.8, 7085.3209),
        (0.9, 7083.8636),
        (1.0, 7082.2453),
        (2.0, 7058.1555),
    ] {
        let got = hub(9.2).truth(r, rolled(r), [true, false], false);
        assert!((got - by_hand).abs() < 6e-5, "r {r}: {got}");
    }
}

/// From a round that ends on the hub's top edge to one far below it.
#[test]
fn a_round_that_reaches_under_the_hubs_top_ends_on_the_hub() {
    for r in [0.8, 0.81, 0.9, 1.0, 1.5, 2.0, 4.0] {
        one_edge(hub(9.2), r, true);
    }
}

#[test]
fn the_hub_may_stand_at_any_height_under_the_top() {
    for (h, r) in [(9.9, 0.2), (9.9, 1.0), (9.5, 2.0), (9.0, 2.0), (8.0, 2.0)] {
        one_edge(hub(h), r, true);
    }
}

#[test]
fn a_chamfer_ends_on_the_hub_as_a_round_does() {
    for d in [0.5, 1.0, 2.0] {
        one_edge(hub(9.2), d, false);
    }
}

/// The hub's seam in front of the arm, inside it, on the edge where the arm's side meets the hub (204.6
/// degrees), and where designs put it.
#[test]
fn the_hubs_seam_may_lie_anywhere() {
    let foot = 180.0 + (5.0_f64 / 12.0).asin().to_degrees();
    for turn in [35.128, 35.1223, 90.0, 180.0, 200.0, foot, 205.0, 270.0] {
        one_edge(Part { turn, ..hub(9.2) }, 1.0, true);
    }
}

#[test]
fn the_arm_may_be_narrow_or_nearly_as_wide_as_the_hub() {
    for half in [1.5, 9.0, 11.0] {
        one_edge(Part { half, ..hub(9.2) }, 1.0, true);
    }
}

/// Both of the arm's edges, and after them the hub's own rim, which runs on under them now.
#[test]
fn both_edges_build_and_the_hubs_rim_after_them() {
    let p = hub(9.2);
    let b = p.built();
    let two = [-5.0, 5.0].map(|y| edge_at(&b, [0.5 * LENGTH, y, TOP]));
    for proofs in MODES {
        for r in [1.0, 2.0] {
            let what = format!("{proofs:?} both {r}");
            let made =
                blended(proofs, &b, &two, radius(r)).unwrap_or_else(|e| panic!("{what}: {e}"));
            holds(&made, p.truth(r, rolled(r), [true; 2], false), &what);
        }
        let what = format!("{proofs:?} then the rim");
        let arm = blended(proofs, &b, &two, radius(1.0)).unwrap();
        let rim = edge_at(&arm, [LENGTH + p.radius, 0.0, p.height]);
        let made =
            blended(proofs, &arm, &[rim], radius(1.0)).unwrap_or_else(|e| panic!("{what}: {e}"));
        holds(&made, p.truth(1.0, rolled(1.0), [true; 2], true), &what);
    }
}

/// The arm and the hub on a plate: its top is one more wall under the arm's side, which the round does
/// not come near.
#[test]
fn the_floor_under_the_hub_takes_no_part() {
    let p = hub(9.2);
    let b = join(&p.built(), &block([-10.0, -30.0, -5.0], [70.0, 30.0, 0.0]));
    let edge = edge_at(&b, [0.5 * LENGTH, -5.0, TOP]);
    for proofs in MODES {
        for r in [1.0, 4.0] {
            let what = format!("{proofs:?} on a plate {r}");
            let made =
                blended(proofs, &b, &[edge], radius(r)).unwrap_or_else(|e| panic!("{what}: {e}"));
            let truth = p.truth(r, rolled(r), [true, false], false) + 80.0 * 60.0 * 5.0;
            holds(&made, truth, &what);
        }
    }
}
