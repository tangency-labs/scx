// Written for solidcorex. Apache-2.0.
//! Issue 3981: a boss's foot blended so wide that its ring runs out over the plate's side, and a second
//! edge of the plate blended in the same call. The foot's rail leaves the plate's top over the side, or
//! is off it from the start where the boss's seam has the trace start past the side: the seam says
//! which, and the blend is one. Every volume is an integral over the circles about the boss's axis, the
//! parts of them past the plate's sides left out.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::sc::{self, block, cut, cylinder, extrude_xy, mm, rect, sound, union, vol};

const BOSS: f64 = 10.0;
const TOP: f64 = 20.0;
/// The seam in degrees from -y, square to the plate's long side: on it, beside it, one in each quarter,
/// and on the other sides.
const SEAMS: [f64; 8] = [0.0, 37.0, 90.0, 135.0, 180.0, 200.0, 270.0, 315.0];

/// How an edge is blended.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Chamfer,
    Round,
}

impl Kind {
    const BOTH: [Self; 2] = [Self::Chamfer, Self::Round];

    /// The height the blend of `d` takes `t` in from its edge on a flat square to a wall.
    fn height(self, d: f64, t: f64) -> f64 {
        match self {
            Self::Chamfer => d - t,
            Self::Round => d - (t * (2.0 * d - t)).max(0.0).sqrt(),
        }
    }

    fn ask(self, edges: &[EdgeId], d: f64) -> BlendAsk {
        assert!(!edges.is_empty());
        let (size, section) = match self {
            Self::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
            Self::Round => (Size::Radius(mm(d)), Section::Circle),
        };
        BlendAsk {
            edges: edges.to_vec(),
            size,
            section,
        }
    }
}

/// The integral of `f` from `a` to `b`, which may start and end like a square root.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000_u32;
    let at = |i: u32| {
        let s = f64::from(i) / f64::from(n);
        f(a + (b - a) * s * s * (3.0 - 2.0 * s)) * (b - a) * 6.0 * s * (1.0 - s)
    };
    let inner = (1..n).map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 });
    inner.sum::<f64>() / (3.0 * f64::from(n))
}

/// What the foot's blend of `d` adds: the ring about the boss, without its parts past the sides, whose
/// distances from the axis are `sides`. (No two of the parts left out meet.)
fn ring(kind: Kind, d: f64, sides: &[f64]) -> f64 {
    let of = |rho: f64| {
        let past = |far: &&f64| rho > **far;
        let left_out = sides
            .iter()
            .filter(past)
            .map(|far| 2.0 * fmath::acos(far / rho));
        rho * (2.0 * PI - left_out.sum::<f64>()) * kind.height(d, rho - BOSS)
    };
    let mut ends = vec![BOSS, BOSS + d];
    ends.extend(sides.iter().filter(|far| **far < BOSS + d));
    ends.sort_by(f64::total_cmp);
    let parts = ends.iter().zip(ends.iter().skip(1));
    parts.map(|(a, b)| integral(of, *a, *b)).sum()
}

/// What the blend of `d` takes off the rim of a hole of radius `r`.
fn mouth(kind: Kind, r: f64, d: f64) -> f64 {
    integral(|x| 2.0 * PI * x * kind.height(d, x - r), r, r + d)
}

/// A boss of radius 10 through the plate's top at the origin and 20 over it, its seam at `seam`.
fn boss(seam: f64) -> Brep {
    let a = (seam - 90.0).to_radians();
    let toward = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, TOP / 2.0), Vec3::Z, toward).unwrap();
    let made = made::cylinder(&at, mm(BOSS), mm(30.0), &Document::default());
    made.unwrap().body
}

/// A hole of radius `r` at `x` through everything.
fn drilled(b: &Brep, x: f64, r: f64) -> Brep {
    cut(b, &cylinder([x, 0.0, -5.0], [0.0, 0.0, 1.0], r, 60.0))
}

/// The edges on the circle of radius `r` about `(x, 0, z)`.
fn circle(b: &Brep, x: f64, r: f64, z: f64) -> Vec<EdgeId> {
    let on = |p: Point3| (p.z - z).abs() < 1e-6 && (fmath::hypot(p.x - x, p.y) - r).abs() < 1e-6;
    let edges = b.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            matches!(curve, Curve::Circle(_))
                && [0.0, 0.3, 0.7]
                    .iter()
                    .all(|k| on(curve.point(interval.min() + k * interval.length())))
        }
        EdgeShape::Collapsed => false,
    });
    edges.map(scx_brep::Edge::id).collect()
}

/// `b` with `asks` made.
fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend(b, asks, &mut cx).map(|made| made.done.body)
}

/// `b` with `asks` made in either order, in both modes: clean, one solid, of the volume `want`.
fn built(what: &str, b: &Brep, asks: &[BlendAsk], want: f64) {
    let back: Vec<BlendAsk> = asks.iter().rev().cloned().collect();
    for (order, asks) in [("", asks), (" turned round", &back)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{what}{order} {proofs:?}");
            let made = blended(b, asks, proofs).unwrap_or_else(|e| panic!("{what}: {e:.300}"));
            sound(&what, &made);
            let off = vol(&made) - want;
            assert!(off.abs() < 1e-5, "{what}: {want}, off by {off:e}");
        }
    }
}

/// The plate from `y = -near` to `far`, 80 long and 20 thick, with the boss and a hole of radius 3
/// beside it, and its volume.
fn plate(near: f64, far: f64, seam: f64) -> (Brep, f64) {
    let plate = block([-30.0, -near, 0.0], [80.0, near + far, TOP]);
    let volume = 80.0 * (near + far) * TOP + PI * (BOSS * BOSS * 20.0 - 9.0 * TOP);
    (drilled(&union(&plate, &boss(seam)), 30.0, 3.0), volume)
}

/// The reported shape: the foot 0.01, 1 and 3 past either side, and the hole's rim, each in an ask of its
/// own.
#[test]
fn a_foot_past_both_sides_is_blended_beside_a_hole_s_rim_wherever_its_seam_lies() {
    for seam in SEAMS {
        let (b, volume) = plate(12.0, 12.0, seam);
        for kind in Kind::BOTH {
            for d in [2.01, 3.0, 5.0] {
                let want = volume + ring(kind, d, &[12.0, 12.0]) - mouth(kind, 3.0, 1.0);
                if (kind, d) == (Kind::Chamfer, 2.01) {
                    assert!((want - 44_242.653_960).abs() < 1e-6, "{want}");
                }
                let asks = [
                    kind.ask(&circle(&b, 0.0, BOSS, TOP), d),
                    kind.ask(&circle(&b, 30.0, 3.0, TOP), 1.0),
                ];
                built(&format!("{kind:?} {d}, seam {seam}"), &b, &asks, want);
            }
        }
    }
}

/// The foot and the hole's rim in one ask, of one size.
#[test]
fn a_foot_past_the_sides_and_a_hole_s_rim_are_blended_in_one_ask() {
    for seam in SEAMS {
        let (b, volume) = plate(12.0, 12.0, seam);
        let mut edges = circle(&b, 0.0, BOSS, TOP);
        edges.extend(circle(&b, 30.0, 3.0, TOP));
        for kind in Kind::BOTH {
            let want = volume + ring(kind, 2.01, &[12.0, 12.0]) - mouth(kind, 3.0, 2.01);
            let what = format!("{kind:?}, seam {seam}");
            built(&what, &b, &[kind.ask(&edges, 2.01)], want);
        }
    }
}

/// A hole so near the plate's end that its rim's blend runs out over that too, the seam of either on the
/// side its blend runs out over and away from it.
#[test]
fn a_foot_and_a_hole_s_rim_are_blended_past_the_sides_both() {
    let block = block([-30.0, -12.0, 0.0], [80.0, 24.0, TOP]);
    let volume = 80.0 * 24.0 * TOP + PI * (BOSS * BOSS * 20.0 - 9.0 * TOP);
    for (seam, of_hole) in [(0.0, 0.0), (0.0, PI), (37.0, 0.0), (37.0, PI)] {
        let (at, toward) = (
            Point3::new(45.0, 0.0, -5.0),
            Vec3::new(fmath::cos(of_hole), fmath::sin(of_hole), 0.0),
        );
        let at = Frame::new(at, Vec3::Z, toward).unwrap();
        let drill = made::cylinder(&at, mm(3.0), mm(40.0), &Document::default());
        let b = cut(&union(&block, &boss(seam)), &drill.unwrap().body);
        for kind in Kind::BOTH {
            // the hole's ring is cut off 5 from its axis
            let of = |x: f64| {
                let past = if x > 5.0 {
                    2.0 * fmath::acos(5.0 / x)
                } else {
                    0.0
                };
                x * (2.0 * PI - past) * kind.height(2.01, x - 3.0)
            };
            let rim = integral(of, 3.0, 5.0) + integral(of, 5.0, 5.01);
            let want = volume + ring(kind, 2.01, &[12.0, 12.0]) - rim;
            let asks = [
                kind.ask(&circle(&b, 0.0, BOSS, TOP), 2.01),
                kind.ask(&circle(&b, 45.0, 3.0, TOP), 2.01),
            ];
            built(
                &format!("{kind:?}, seams {seam} {of_hole}"),
                &b,
                &asks,
                want,
            );
        }
    }
}

/// A plate that ends beside the boss on one side only, either one: with the seam on that side, opposite
/// it and between.
#[test]
fn a_foot_past_one_side_is_blended_beside_a_hole_s_rim_wherever_its_seam_lies() {
    for (near, far) in [(12.0, 40.0), (40.0, 12.0)] {
        for seam in SEAMS {
            let (b, volume) = plate(near, far, seam);
            for kind in Kind::BOTH {
                let want = volume + ring(kind, 2.01, &[12.0]) - mouth(kind, 3.0, 1.0);
                let asks = [
                    kind.ask(&circle(&b, 0.0, BOSS, TOP), 2.01),
                    kind.ask(&circle(&b, 30.0, 3.0, TOP), 1.0),
                ];
                built(&format!("{kind:?}, to {far}, seam {seam}"), &b, &asks, want);
            }
        }
    }
}

/// What the second pick is does not matter: the hole's far rim, the boss's own top, an upright of the
/// plate, a chamfer beside a round, and two of them.
#[test]
fn a_foot_past_the_sides_is_blended_beside_any_edge_apart_from_it() {
    for seam in [0.0, 37.0, 90.0] {
        let (b, volume) = plate(12.0, 12.0, seam);
        let foot = Kind::Chamfer.ask(&circle(&b, 0.0, BOSS, TOP), 2.01);
        let volume = volume + ring(Kind::Chamfer, 2.01, &[12.0, 12.0]);
        let upright: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                e.ends().iter().all(|v| {
                    let p = b.vertex(*v).unwrap().point();
                    fmath::hypot(p.x - 50.0, p.y - 12.0) < 1e-6
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        let top = integral(
            |x| 2.0 * PI * x * Kind::Round.height(1.0, BOSS - x),
            9.0,
            BOSS,
        );
        let others = [
            (
                "the far rim",
                Kind::Chamfer.ask(&circle(&b, 30.0, 3.0, 0.0), 1.0),
                mouth(Kind::Chamfer, 3.0, 1.0),
            ),
            (
                "the rim rounded",
                Kind::Round.ask(&circle(&b, 30.0, 3.0, TOP), 1.0),
                mouth(Kind::Round, 3.0, 1.0),
            ),
            (
                "the boss's top",
                Kind::Round.ask(&circle(&b, 0.0, BOSS, 40.0), 1.0),
                top,
            ),
            (
                "an upright",
                Kind::Round.ask(&upright, 2.0),
                (1.0 - PI / 4.0) * 4.0 * TOP,
            ),
        ];
        for (what, ask, off) in &others {
            built(
                &format!("{what}, seam {seam}"),
                &b,
                &[foot.clone(), ask.clone()],
                volume - off,
            );
        }
        let mut all = vec![foot.clone()];
        all.extend(others.iter().map(|(_, ask, _)| ask.clone()));
        let off: f64 = others.iter().map(|(_, _, off)| off).sum();
        built(&format!("all, seam {seam}"), &b, &all, volume - off);
    }
}

/// A foot of eight edges, a square boss with rounded uprights turned by 20 degrees: the corner's arc
/// reaches past the side beside its middle, so no edge of the foot is off the top at its own middle.
#[test]
fn a_foot_in_arcs_past_the_sides_is_blended_beside_a_hole_s_rim() {
    let (half, r, turn) = (8.0, 5.0, 20.0_f64.to_radians());
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let corner = Point3::new(half * (s - c), -half * (s + c), TOP / 2.0);
    let at = Frame::new(corner, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let doc = Document::default();
    let sides = [2.0 * half, 2.0 * half, 30.0].map(mm);
    let post = made::block(&at, sides, &doc).unwrap().body;
    let uprights: Vec<EdgeId> = post
        .edges()
        .filter(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    let post = blended(&post, &[Kind::Round.ask(&uprights, r)], Proofs::Prove).unwrap();
    let plate = block([-30.0, -12.0, 0.0], [80.0, 24.0, TOP]);
    let b = drilled(&union(&plate, &post), 30.0, 3.0);
    let foot: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let near = |p: Point3| (p.z - TOP).abs() < 1e-6 && fmath::hypot(p.x, p.y) < 9.5;
            near(e.start().point()) && near(e.end().point())
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(foot.len(), 8);
    // the arc about the corner's middle reaches `far` along y, where the side stands at 12
    let far = (half - r) * (s + c) + r;
    for kind in Kind::BOTH {
        for d in [3.16, 3.5] {
            let side = 12.0 - (far - r);
            assert!(r + d > side);
            let of = |rho: f64| {
                let past = if rho > side {
                    4.0 * fmath::acos(side / rho)
                } else {
                    0.0
                };
                rho * (2.0 * PI - past) * kind.height(d, rho - r)
            };
            let arcs = integral(of, r, side) + integral(of, side, r + d);
            let lines = 8.0 * (half - r) * integral(|t| kind.height(d, t), 0.0, d);
            let area = 4.0 * half * half - (4.0 - PI) * r * r;
            let volume = 80.0 * 24.0 * TOP + area * 20.0 - PI * 9.0 * TOP;
            let want = volume + arcs + lines - mouth(kind, 3.0, 1.0);
            let asks = [
                kind.ask(&foot, d),
                kind.ask(&circle(&b, 30.0, 3.0, TOP), 1.0),
            ];
            built(&format!("{kind:?} {d}"), &b, &asks, want);
        }
    }
}

/// A plate of 24 across with the boss and `n` holes of radius 1.5 in three rows beside it, its volume,
/// and one ask of the foot and every hole's rim, the foot in the middle of the picks.
fn plate_of_holes(n: u32, kind: Kind) -> (Brep, f64, BlendAsk) {
    let long = 50.0 + 7.5 * f64::from(n.div_ceil(3));
    let holes = (0..n).map(|i| {
        let at = [
            20.0 + 7.5 * f64::from(i / 3),
            7.5 * (f64::from(i % 3) - 1.0),
        ];
        sc::circle(at, 1.5)
    });
    let outline = rect([-30.0, -12.0], [long - 30.0, 12.0]);
    let plate = extrude_xy(outline, holes.collect(), 0.0, TOP);
    let b = union(&plate, &boss(37.0));
    let holes = f64::from(n) * (PI * 2.25 * TOP + mouth(kind, 1.5, 2.01));
    let want = long * 24.0 * TOP + PI * BOSS * BOSS * 20.0 - holes;
    let mut picks: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => matches!(
                curve,
                Curve::Circle(c) if (c.radius().mm() - 1.5).abs() < 1e-9 && e.start().point().z > TOP - 1e-6
            ),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(picks.len(), n as usize);
    let middle = picks.len() / 2;
    picks.splice(middle..middle, circle(&b, 0.0, BOSS, TOP));
    let want = want + ring(kind, 2.01, &[12.0, 12.0]);
    (b, want, kind.ask(&picks, 2.01))
}

/// The foot and many rims in one ask: the rims wait for the foot, however many they are and in
/// whichever order they are picked.
#[test]
fn a_foot_past_the_sides_goes_before_many_rims_of_its_ask() {
    for n in [32, 128] {
        let (b, want, ask) = plate_of_holes(n, Kind::Chamfer);
        let mut back = ask.clone();
        back.edges.reverse();
        for (order, ask) in [("", ask), (" turned round", back)] {
            let what = format!("{n} rims{order}");
            let made =
                blended(&b, &[ask], Proofs::Prove).unwrap_or_else(|e| panic!("{what}: {e:.300}"));
            sound(&what, &made);
            let off = vol(&made) - want;
            assert!(off.abs() < 1e-7 * want, "{what}: {want}, off by {off:e}");
        }
    }
}

/// A grant that is short ends the blend as such wherever it runs out, and a stop as a stop: neither is
/// taken for a refusal of the foot.
#[test]
fn a_foot_beside_rims_ends_as_exhausted_or_stopped() {
    let (b, _, ask) = plate_of_holes(3, Kind::Chamfer);
    let doc = Document::default();
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        scx_blend::blend(&b, std::slice::from_ref(&ask), &mut cx)
            .map(|made| made.done.report.work)
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let work = run(None, &go).unwrap();
    let mut built = false;
    let limits = std::iter::successors(Some(0_u64), |l| Some(l + 1 + l / 12));
    for limit in limits.take_while(|&l| l < 4 * work) {
        match run(Some(limit), &go) {
            Ok(_) => built = true,
            Err(e) => assert!(!built && e == ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
    }
    assert!(built);
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(None, &stop), Err(ErrorKind::Cancelled));
}
