// Written for solidcorex. Apache-2.0.
//! The upright edges of an opening in a block's side, blended up into a sloped mouth with a plate
//! over it (row PF11822).
//!
//! A block 12 x 16 x 6 opens at its side x = 0: a pocket 4 wide, or a hole of radius 2.1 about
//! (1.3, 8). The opening's mouth at the top leans out by `LEAN` over the last `LEAN`, and a plate 3
//! thick stands on the block and out past its side, its own opening as wide as the mouth. A blend
//! wider than the mouth runs on beside it up to the plate and ends there: the plate stays whole.
//! Before, the blend ran on to the mouth's slope carried on, up inside the plate.
//!
//! Every volume is counted without a kernel: at each height the blend's section less what the
//! opening has taken of it already.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

const HIGH: f64 = 6.0;
const LEAN: f64 = 0.5;
/// Half the pocket's width.
const HALF: f64 = 2.0;
/// The hole's radius, and how far inside the block its axis stands.
const R: f64 = 2.1;
const IN: f64 = 1.3;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    reading(proofs, true, f)
}

/// [`with`], nets read as the planes they are only where `promoted`.
fn reading<T>(proofs: Proofs, promoted: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promoted);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Opening {
    Pocket,
    Hole,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

/// A box from `at`, `size` long.
fn block(at: [f64; 3], size: [f64; 3], cx: &Cx<'_>) -> Brep {
    let [x, y, z] = at;
    let corner = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    made::block(&corner, size.map(mm), cx.doc).unwrap().body
}

/// The prism 5 long along x from x = -1 over the pocket's half widths `w` at the heights `z`.
fn wedge(w: [f64; 2], z: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let ring = [[-w[0], z[0]], [w[0], z[0]], [w[1], z[1]], [-w[1], z[1]]];
    let corners: Vec<Point3> = [-1.0, 4.0]
        .iter()
        .flat_map(|&x| ring.map(|[y, z]| Point3::new(x, 8.0 + y, z)))
        .collect();
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

/// The block and its opening; with `over`, the plate on it, that far out past the side.
fn part(opening: Opening, over: Option<f64>, cx: &mut Cx<'_>) -> Brep {
    let cut = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
    let axis = |z| Frame::new(Point3::new(IN, 8.0, z), Vec3::Z, Vec3::X).unwrap();
    let mut b = block([0.0; 3], [12.0, 16.0, HIGH], cx);
    let (through, mouth) = match opening {
        Opening::Pocket => (
            wedge([HALF, HALF], [-1.0, HIGH + 1.0], cx),
            wedge([HALF, HALF + LEAN], [HIGH - LEAN, HIGH], cx),
        ),
        Opening::Hole => {
            let hole = made::cylinder(&axis(-1.0), mm(R), mm(HIGH + 2.0), cx.doc);
            let radii = [mm(R), mm(R + LEAN)];
            let sink = scx_make::cone(&axis(HIGH - LEAN), radii, mm(LEAN), cx);
            (hole.unwrap().body, sink.unwrap().body)
        }
    };
    b = cut(&b, &through, BooleanOp::Subtract, cx);
    b = cut(&b, &mouth, BooleanOp::Subtract, cx);
    let Some(over) = over else {
        return b;
    };
    let plate = block([-over, 0.0, HIGH], [12.0 + over, 16.0, 3.0], cx);
    let clear = match opening {
        Opening::Pocket => {
            let at = [-9.0, 8.0 - HALF - LEAN, HIGH - 1.0];
            block(at, [13.0, 2.0 * (HALF + LEAN), 5.0], cx)
        }
        Opening::Hole => {
            let hole = made::cylinder(&axis(HIGH - 1.0), mm(R + LEAN), mm(5.0), cx.doc);
            hole.unwrap().body
        }
    };
    let plate = cut(&plate, &clear, BooleanOp::Subtract, cx);
    cut(&b, &plate, BooleanOp::Union, cx)
}

/// The two edges of the opening at the block's side, their lower ends on z = 0.
fn uprights(b: &Brep, opening: Opening) -> Vec<EdgeId> {
    let half = match opening {
        Opening::Pocket => HALF,
        Opening::Hole => (R * R - IN * IN).sqrt(),
    };
    vec![upright(b, 8.0 - half), upright(b, 8.0 + half)]
}

/// The edge of the opening at the block's side at `y`.
fn upright(b: &Brep, y: f64) -> EdgeId {
    let e = b.edges().find(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let p = curve.point(interval.mid());
        p.x.abs() < 1e-7 && (p.y - y).abs() < 1e-7
    });
    e.unwrap_or_else(|| panic!("no edge at y = {y}")).id()
}

/// Simpson's rule on 2 `n` steps.
fn simpson(n: u32, [a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(2 * n);
    let inner: f64 = (1..2 * n)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// What the blend of size `s` takes at a height where the mouth stands `t` out of the opening.
fn section(opening: Opening, kind: Kind, s: f64, t: f64) -> f64 {
    if opening == Opening::Pocket {
        let m = (s - t).max(0.0);
        return match kind {
            Kind::Chamfer => 0.5 * m * m,
            // under the quarter circle, from the mouth's side on
            Kind::Round => s * m - 0.5 * (m * (s * s - m * m).sqrt() + s * s * fmath::asin(m / s)),
        };
    }
    // about the hole's axis, the side at x = -IN: the ball beside it stands s in
    let ball = [s - IN, ((R + s) * (R + s) - (s - IN) * (s - IN)).sqrt()];
    let far = match kind {
        Kind::Round => ball[1],
        Kind::Chamfer => (R * R - IN * IN).sqrt() + s,
    };
    let (from, to) = (R + t, fmath::hypot(IN, far));
    if from >= to {
        return 0.0;
    }
    // the angle at the radius p between the side and the blend
    let open = |p: f64| {
        let side = fmath::atan2((p * p - IN * IN).max(0.0).sqrt(), -IN);
        let on = match kind {
            Kind::Round => {
                let c = ((R + s) * (R + s) + p * p - s * s) / (2.0 * p * (R + s));
                fmath::atan2(ball[1], ball[0]) + fmath::acos(c.clamp(-1.0, 1.0))
            }
            // the chord from s along the hole's wall to s up the side
            Kind::Chamfer => {
                let turn = fmath::atan2((R * R - IN * IN).sqrt(), -IN) - s / R;
                let foot = [R * fmath::cos(turn), R * fmath::sin(turn)];
                let d = [-IN - foot[0], far - foot[1]];
                let (a, h) = (d[0] * d[0] + d[1] * d[1], foot[0] * d[0] + foot[1] * d[1]);
                let c = R * R - p * p;
                let k = (-h + (h * h - a * c).max(0.0).sqrt()) / a;
                fmath::atan2(foot[1] + k * d[1], foot[0] + k * d[0])
            }
        };
        side - on
    };
    // eased at both ends, where the angle starts as a root
    simpson(200, [0.0, PI], |u| {
        let p = from + 0.5 * (to - from) * (1.0 - fmath::cos(u));
        0.5 * (to - from) * fmath::sin(u) * p * open(p)
    })
}

/// What both blends take of the block.
fn taken(opening: Opening, kind: Kind, s: f64) -> f64 {
    let upright = section(opening, kind, s, 0.0) * (HIGH - LEAN);
    // a pocket's blend is gone where the mouth reaches its size
    let top = s.min(LEAN);
    let top = if opening == Opening::Pocket {
        top
    } else {
        LEAN
    };
    2.0 * (upright + simpson(200, [0.0, top], |t| section(opening, kind, s, t)))
}

/// The blend of size `s`, no edge named yet.
fn ask_of(kind: Kind, s: f64) -> BlendAsk {
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm(s)), Section::Circle),
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord),
    };
    BlendAsk {
        edges: Vec::new(),
        size,
        section,
    }
}

fn ask(b: &Brep, opening: Opening, kind: Kind, s: f64) -> BlendAsk {
    BlendAsk {
        edges: uprights(b, opening),
        ..ask_of(kind, s)
    }
}

/// The blended part is sound, `taken` smaller, and what of it stands over the block is the plate.
fn leaves_the_plate(
    b: &Brep,
    over: f64,
    (opening, kind, s): (Opening, Kind, f64),
    (proofs, promoted): (Proofs, bool),
) {
    let name = format!("{opening:?} {kind:?} {s} out {over} {proofs:?} promoted {promoted}");
    let ask = ask(b, opening, kind, s);
    let out = reading(proofs, promoted, |cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .done
        .body;
    let (off, want) = (vol(b) - vol(&out), taken(opening, kind, s));
    assert!((off - want).abs() < 1e-5, "{name}: took {off} for {want}");
    crate::sc::sound(&name, &out);
    let above = |b: &Brep| {
        with(proofs, |cx| {
            let half = block([-20.0, -5.0, HIGH], [40.0, 30.0, 9.0], cx);
            vol(&boolean(b, &half, BooleanOp::Intersect, cx).unwrap().body)
        })
    };
    let (left, plate) = (above(&out), above(b));
    assert!((left - plate).abs() < 1e-7, "{name}: {left} of {plate}");
}

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Sizes inside the mouth, just past it and far past it, the plate a little or far out.
#[test]
fn a_blend_past_its_mouth_ends_under_the_plate() {
    for opening in [Opening::Pocket, Opening::Hole] {
        for over in [0.2, 3.0] {
            let b = with(Proofs::Prove, |cx| part(opening, Some(over), cx));
            for kind in [Kind::Round, Kind::Chamfer] {
                for s in [0.4, 0.7, 1.4] {
                    for proofs in PROOFS {
                        leaves_the_plate(&b, over, (opening, kind, s), (proofs, true));
                    }
                }
            }
        }
    }
}

/// With nothing on the block the blend runs out over its top, as it did.
#[test]
fn with_no_plate_the_blend_runs_out_at_the_top() {
    for opening in [Opening::Pocket, Opening::Hole] {
        let b = with(Proofs::Prove, |cx| part(opening, None, cx));
        for (kind, s) in [(Kind::Round, 1.4), (Kind::Chamfer, 1.4)] {
            let out = with(Proofs::Prove, |cx| {
                blend(&b, &[ask(&b, opening, kind, s)], cx)
                    .unwrap()
                    .done
                    .body
            });
            let (off, want) = (vol(&b) - vol(&out), taken(opening, kind, s));
            assert!(
                (off - want).abs() < 1e-5,
                "{opening:?} {kind:?}: {off} for {want}"
            );
        }
    }
}

/// The pocket with every face a net, read as planes and as the nets they are: each has its own
/// route.
#[test]
fn a_blend_past_its_mouth_ends_under_the_plate_of_nets() {
    let b = with(Proofs::Prove, |cx| part(Opening::Pocket, Some(3.0), cx));
    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for kind in [Kind::Round, Kind::Chamfer] {
        for proofs in PROOFS {
            for promoted in [true, false] {
                leaves_the_plate(&b, 3.0, (Opening::Pocket, kind, 1.4), (proofs, promoted));
            }
        }
    }
}

/// The pocket in the side of a round post of radius 15, its plate a wider disc: the blends take
/// what they take with no plate, and leave the plate whole. As stored and as nets that aren't read
/// as planes, which have their own routes.
#[test]
fn a_blend_in_a_round_post_ends_under_its_plate() {
    let far = 15.0;
    let post = |plate: bool| {
        with(Proofs::Prove, |cx| {
            let axis = |z| Frame::new(Point3::new(far, 8.0, z), Vec3::Z, -Vec3::X).unwrap();
            let disc = |z, r, h, cx: &Cx<'_>| made::cylinder(&axis(z), mm(r), mm(h), cx.doc);
            let mut b = disc(0.0, far, HIGH, cx).unwrap().body;
            for tool in [
                wedge([HALF, HALF], [-1.0, HIGH + 1.0], cx),
                wedge([HALF, HALF + LEAN], [HIGH - LEAN, HIGH], cx),
            ] {
                b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            if !plate {
                return b;
            }
            let top = disc(HIGH, far + 3.0, 3.0, cx).unwrap().body;
            let at = [-9.0, 8.0 - HALF - LEAN, HIGH - 1.0];
            let clear = block(at, [13.0, 2.0 * (HALF + LEAN), 5.0], cx);
            let top = boolean(&top, &clear, BooleanOp::Subtract, cx).unwrap().body;
            boolean(&b, &top, BooleanOp::Union, cx).unwrap().body
        })
    };
    let x = far - (far * far - HALF * HALF).sqrt();
    let edges = |b: &Brep| -> Vec<EdgeId> {
        let on = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.x - x).abs() < 1e-6 && ((p.y - 8.0).abs() - HALF).abs() < 1e-6 && p.z < HIGH - LEAN
        };
        b.edges().filter(on).map(scx_brep::Edge::id).collect()
    };
    for kind in [Kind::Round, Kind::Chamfer] {
        for (proofs, nets) in [
            (Proofs::Prove, false),
            (Proofs::Sample, false),
            (Proofs::Prove, true),
            (Proofs::Sample, true),
        ] {
            let took = [false, true].map(|plate| {
                let mut b = post(plate);
                if nets {
                    b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
                }
                let ask = BlendAsk {
                    edges: edges(&b),
                    ..ask_of(kind, 1.2)
                };
                assert_eq!(ask.edges.len(), 2);
                let out = reading(proofs, !nets, |cx| blend(&b, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{kind:?} {proofs:?} nets {nets}: {e}"))
                    .done
                    .body;
                vol(&b) - vol(&out)
            });
            assert!(
                took[0] > 1.0 && (took[0] - took[1]).abs() < 1e-5,
                "{kind:?} {proofs:?} nets {nets}: {took:?}"
            );
        }
    }
}

/// The edges of a pocket 4 wide, its mouth 2 wider on each side over the last 2, rounded by a radius
/// that grows upward: at the mouth's foot the rail is still inside the mouth, and growing on it
/// leaves the mouth under the plate. The round takes what it takes with no plate, and the plate stays
/// whole. One that grows too little for that ends in the mouth. As stored, and as nets that aren't read as
/// planes: there the round was cut on the mouth carried on, 0.0068 mm3 up into the plate.
#[test]
fn a_round_that_grows_out_of_its_mouth_ends_under_the_plate() {
    let foot = HIGH - 2.0;
    let pocket = |plate: bool| {
        with(Proofs::Prove, |cx| {
            let mut b = block([0.0; 3], [12.0, 16.0, HIGH], cx);
            for tool in [
                wedge([HALF, HALF], [-1.0, HIGH + 1.0], cx),
                wedge([HALF, HALF + 2.0], [foot, HIGH], cx),
            ] {
                b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            if !plate {
                return b;
            }
            let top = block([-3.0, 0.0, HIGH], [15.0, 16.0, 3.0], cx);
            let clear = block([-9.0, 8.0 - HALF - 2.0, HIGH - 1.0], [13.0, 8.0, 5.0], cx);
            let top = boolean(&top, &clear, BooleanOp::Subtract, cx).unwrap().body;
            boolean(&b, &top, BooleanOp::Union, cx).unwrap().body
        })
    };
    for (low, high) in [(0.35, 1.95), (0.9, 1.7)] {
        for (proofs, nets) in [
            (Proofs::Prove, false),
            (Proofs::Sample, false),
            (Proofs::Prove, true),
            (Proofs::Sample, true),
        ] {
            let took = [false, true].map(|plate| {
                let mut b = pocket(plate);
                if nets {
                    b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
                }
                let name = format!("{low} to {high}, plate {plate}, {proofs:?}, nets {nets}");
                let mut out = b.clone();
                for k in 0..2 {
                    let edge = upright(&out, 8.0 + [-HALF, HALF][k]);
                    let low_end = |b: &Brep| {
                        let e = b.edge(edge).unwrap();
                        let mut ends = [e.start(), e.end()].into_iter();
                        ends.find(|v| v.point().z < 1.0).unwrap().id()
                    };
                    let from = low_end(&out);
                    let (at, round) = ([mm(low), mm(high)], LawRound::RollingBall);
                    let law = EdgeLaw::new(Measure::Radius, round, &at, from).unwrap();
                    let ask = BlendAsk {
                        edges: vec![edge],
                        size: Size::law(law),
                        section: Section::Circle,
                    };
                    out = reading(proofs, !nets, |cx| blend(&out, &[ask], cx))
                        .unwrap_or_else(|e| panic!("{name}: {e}"))
                        .done
                        .body;
                }
                crate::sc::sound(&name, &out);
                vol(&b) - vol(&out)
            });
            assert!(
                took[0] > 0.5 && (took[0] - took[1]).abs() < 1e-5,
                "{low} to {high}, {proofs:?}, nets {nets}: {took:?}"
            );
        }
    }
}
