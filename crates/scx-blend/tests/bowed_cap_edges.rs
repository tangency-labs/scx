// Written for solidcorex. Apache-2.0.
//! Two cap edges rounded 0.5 round a rounded upright concave edge `K`, the cap bowed as a
//! cylinder of radius 20 (row `PF8287`, after `PF7721`): the ball's contact comes just short of an
//! edge of the cap or of `K`'s round, just touches it, or passes it, the picks in either order.
//!
//! The ball's centre runs at 19.5 from the bow's axis and `R + r` from the axis of `K`'s round, so
//! both contacts are known in closed form. What it takes, where nothing cuts it, is integrated
//! over its own sections without the kernel; `pass_order` holds the same two figures.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::print_stdout
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Overflow, RollWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope, Undecided, Why};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    with_cx(Proofs::Prove, |cx| block(&at, size, cx).unwrap().body)
}

fn rod(from: [f64; 3], z: Vec3, r: f64, long: f64) -> Brep {
    let x = if z == Vec3::Y { Vec3::X } else { Vec3::Y };
    let at = Frame::new(Point3::new(from[0], from[1], from[2]), z, x).unwrap();
    with_cx(Proofs::Prove, |cx| {
        cylinder(&at, mm(r), mm(long), cx).unwrap().body
    })
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

fn vol(b: &Brep) -> f64 {
    let (accuracy, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The cap edges' radius.
const BALL: f64 = 0.5;

/// Where the ball's centre stands at the angle `t` about the axis of `K`'s round, `big` in radius.
fn centre(big: f64, t: f64) -> [f64; 3] {
    let (s, c) = fmath::sin_cos(t);
    let x = big + (big + BALL) * c;
    let z = ((20.0 - BALL) * (20.0 - BALL) - x * x).sqrt() - 10.0;
    [x, big + (big + BALL) * s, z]
}

/// The least of `f` over the turn about `K`.
fn least(f: impl Fn(f64) -> f64) -> f64 {
    let (mut lo, mut hi) = (PI, 1.5 * PI);
    for _ in 0..200 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if f(a) < f(b) { hi = b } else { lo = a }
    }
    f((lo + hi) / 2.0)
}

/// The bowed block with a step cut into it as far as `K`, its floor at `floor(x + y)`.
fn stepped(slope: f64, foot: f64) -> Brep {
    let whole = bx([-10.0, -10.0, -30.0], [10.0, 10.0, 12.0]);
    let bow = rod([0.0, -20.0, -10.0], Vec3::Y, 20.0, 40.0);
    let quarter = bx([0.0, 0.0, -40.0], [30.0, 30.0, 40.0]);
    let up = Vec3::new(slope, slope, 1.0);
    let up = up * (1.0 / up.length());
    let side = Vec3::new(FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0);
    // over the plane z = foot - slope (x + y)
    let along = up.cross(side);
    let from = Point3::new(0.0, 0.0, foot) - side * 80.0 - along * 80.0;
    let at = Frame::new(from, up, side).unwrap();
    let above = with_cx(Proofs::Prove, |cx| {
        block(&at, [mm(160.0), mm(160.0), mm(100.0)], cx)
            .unwrap()
            .body
    });
    let step = joined(&quarter, &above, BooleanOp::Intersect);
    joined(
        &joined(&whole, &bow, BooleanOp::Intersect),
        &step,
        BooleanOp::Subtract,
    )
}

/// `K`, and the two cap edges that meet there.
fn picks(body: &Brep) -> (Vec<EdgeId>, Vec<EdgeId>) {
    let near = |v: f64, w: f64| (v - w).abs() < 1e-6;
    let pick = |on: &dyn Fn(Point3) -> bool| -> Vec<EdgeId> {
        body.edges()
            .filter(|e| {
                e.ends()
                    .iter()
                    .all(|&v| on(body.vertex(v).unwrap().point()))
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let k = pick(&|p| near(p.x, 0.0) && near(p.y, 0.0));
    let capped = |p: Point3| near(fmath::hypot(p.x, p.z + 10.0), 20.0);
    let top = [
        pick(&|p| capped(p) && near(p.x, 0.0) && p.y > -1e-6),
        pick(&|p| capped(p) && near(p.y, 0.0) && p.x > -1e-6),
    ]
    .concat();
    assert_eq!((k.len(), top.len()), (1, 2));
    (k, top)
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// The hole's radius.
const HOLE: f64 = 0.3;

/// Where the axis of a hole in the cap stands, in `x` and in `y`, its rim `gap` past the contact on
/// the diagonal of `K`'s turn.
fn hole_at(big: f64, gap: f64) -> f64 {
    let far = |d: f64| {
        let at = big - d * FRAC_1_SQRT_2;
        least(|t| {
            let [x, y, _] = centre(big, t);
            fmath::hypot(x * 20.0 / (20.0 - BALL) - at, y - at)
        }) - HOLE
            - gap
    };
    let (mut lo, mut hi) = (big + BALL, big + BALL + 1.0);
    for _ in 0..100 {
        let d = (lo + hi) / 2.0;
        if far(d) < 0.0 { lo = d } else { hi = d }
    }
    big - (lo + hi) / 2.0 * FRAC_1_SQRT_2
}

/// The stepped block with that hole: the cap's own edge is as far from the ball's contact.
fn holed(big: f64, gap: f64) -> Brep {
    let at = hole_at(big, gap);
    let hole = rod([at, at, 5.0], Vec3::Z, HOLE, 10.0);
    joined(&stepped(0.0, 0.0), &hole, BooleanOp::Subtract)
}

/// The block whose step has a floor falling away from `K`, `gap` under the ball's contact on `K`'s
/// round where that is nearest, between the round's two seams.
fn floored(big: f64, gap: f64) -> Brep {
    let slope = 0.4;
    let foot = least(|t| {
        let (s, c) = fmath::sin_cos(t);
        centre(big, t)[2] + slope * big * (2.0 + s + c)
    });
    stepped(slope, foot - gap)
}

/// Which of the faces that meet at the corner `f` is, `big` the radius of `K`'s round.
fn part(b: &Brep, f: FaceId, big: f64) -> &'static str {
    let is = |r: Length, w: f64| (r.mm() - w).abs() < 1e-9;
    match b.face(f).unwrap().surface() {
        // the caps' round about `K`'s
        Surface::Procedural(_) => "wrap",
        Surface::Cylinder(c) if is(c.radius(), 20.0) => "cap",
        // (as wide as the ball at 0.5, but the caps' rounds are no upright cylinders)
        Surface::Cylinder(c) if is(c.radius(), big) && c.frame().z().z.abs() > 0.5 => "K",
        Surface::Plane(p) if (0.1..0.99).contains(&p.frame().z().z.abs()) => "floor",
        _ => "other",
    }
}

/// `body` rounded by `asks` under `proofs`: its volume. It is one solid and Full finds nothing.
/// Full may leave open, under Prove alone, what it has no certificate for yet: whether the wrap, a
/// procedural face, crosses the face whose edge the ball is beside (`beside`: the cap by the hole,
/// `K`'s round by the floor), and, where the ball `touches` the floor, whether the two edges of
/// `K`'s round cross there. Anything else open fails.
fn blended(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    (big, beside, touches): (f64, &str, bool),
) -> Result<f64, InsertError> {
    with_cx(proofs, |cx| {
        let made = blend_with(body, asks, &BlendOptions::default(), cx)?
            .done
            .body;
        let found = scx_check::check(&made, cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{:?}", found.list);
        assert_eq!(found.class, Class::Solid);
        let part = |f: FaceId| part(&made, f, big);
        let between = |e: EdgeId, x: &str, y: &str| {
            let on: Vec<_> = made.edge(e).unwrap().fins().map(|n| part(n.face)).collect();
            on == [x, y] || on == [y, x]
        };
        for u in &found.undecided {
            let known = match u {
                Undecided::SsiRefused {
                    a,
                    b,
                    cause: SsiError::Procedural { .. },
                } => [[part(*a), part(*b)], [part(*b), part(*a)]].contains(&[beside, "wrap"]),
                Undecided::LoopsCross {
                    face,
                    a,
                    b,
                    why: Why::Precision,
                    ..
                } => {
                    touches
                        && beside == "K"
                        && part(*face) == "K"
                        && [(*a, *b), (*b, *a)]
                            .iter()
                            .any(|&(x, y)| between(x, "floor", "K") && between(y, "K", "wrap"))
                }
                _ => false,
            };
            assert!(known && proofs == Proofs::Prove, "{proofs:?}: {u:?}");
        }
        Ok(vol(&made))
    })
}

/// Just short of the edge and just touching it the ball takes what it takes with no edge there,
/// whichever pick comes first; past it, no ball touches the three faces and the blend is refused
/// by name, never filled: past the hole's rim at that edge, past the floor with a size that fits.
#[test]
fn a_ball_beside_an_edge_of_a_bowed_cap_builds_until_it_passes_it() {
    let mut wrong = Vec::new();
    // `K`'s radius, and what the ball takes
    for (big, takes) in [(0.5, 1.117_823_786), (1.0, 1.104_930_266)] {
        for (what, made) in [
            ("hole", holed as fn(f64, f64) -> Brep),
            ("floor", floored as fn(f64, f64) -> Brep),
        ] {
            for gap in [1e-3, 0.0, -1e-3] {
                let body = made(big, gap);
                let (k, top) = picks(&body);
                // on the hole's wall, where the contact comes to its rim
                let at = hole_at(big, gap);
                let on_rim = |p: Point3| (fmath::hypot(p.x - at, p.y - at) - HOLE).abs() < 1e-6;
                let beside = if what == "hole" { "cap" } else { "K" };
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let [k, top] = [round(k.clone(), big), round(top.clone(), BALL)];
                    let case = format!("{what} K {big} gap {gap:e} {proofs:?}");
                    let told =
                        |asks: &[BlendAsk]| blended(&body, asks, proofs, (big, beside, gap == 0.0));
                    let bare = told(core::slice::from_ref(&k)).unwrap();
                    for (order, asks) in [
                        ("K first", [k.clone(), top.clone()]),
                        ("cap first", [top.clone(), k.clone()]),
                    ] {
                        let got = told(&asks).map(|v| bare - v);
                        let right = match &got {
                            Ok(took) => gap >= 0.0 && (took - takes).abs() < 1e-6,
                            Err(InsertError::Unrolled {
                                overflow,
                                why: RollWhy::NotLine { .. },
                            }) => {
                                gap < 0.0
                                    && what == "hole"
                                    && matches!(&**overflow, Overflow::Leaves { leave, .. }
                                        if on_rim(leave.point()))
                            }
                            Err(InsertError::TooLarge { fits, .. }) => {
                                gap < 0.0 && what == "floor" && *fits > 0.0 && *fits < BALL
                            }
                            Err(_) => false,
                        };
                        if !right {
                            wrong.push(format!("{case} {order}: {got:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
