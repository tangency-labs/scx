// Written for solidcorex. Apache-2.0.
//! A bore that crosses the corner between a floor and a wall leaning out over it, the corner's
//! concave edge rounded or chamfered over it (row `PF8843`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, InsertError, KeepError, Size, blend};
use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::sc::{frame, mm, sound, vol, with_cx};

/// `f` under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The prism over the polygon `p` of `f`'s plane, over `span`.
fn prism(f: &Frame, p: &[[f64; 2]], span: [f64; 2]) -> Brep {
    let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    with_cx(|cx| {
        let segs = (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, f, Span::new(mm(span[0]), mm(span[1])), cx)
            .unwrap()
            .body
    })
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The bar 40 along x over the floor z 0 for y < 0, its wall going up from the edge y 0, z 0 to
/// (`top`, 12).
fn bar(top: f64) -> Brep {
    prism(
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        &[
            [-20.0, -5.0],
            [15.0, -5.0],
            [15.0, 12.0],
            [top, 12.0],
            [0.0, 0.0],
            [-20.0, 0.0],
        ],
        [0.0, 40.0],
    )
}

/// What runs along `along` (y, z) through (20, `at`), from `run[0]` to `run[1]`: round of radius
/// `r`, or square with the half side `r`.
fn rod(at: [f64; 2], along: [f64; 2], r: f64, run: [f64; 2], square: bool) -> Brep {
    let f = frame(
        [20.0, at[0], at[1]],
        [0.0, along[0], along[1]],
        [1.0, 0.0, 0.0],
    );
    if square {
        return prism(&f, &[[-r, -r], [r, -r], [r, r], [-r, r]], run);
    }
    with_cx(|cx| {
        let l = fmath::hypot(along[0], along[1]);
        let f = frame(
            [
                20.0,
                at[0] + along[0] / l * run[0],
                at[1] + along[1] / l * run[0],
            ],
            [0.0, along[0], along[1]],
            [1.0, 0.0, 0.0],
        );
        scx_make::cylinder(&f, mm(r), mm(run[1] - run[0]), cx)
            .unwrap()
            .body
    })
}

fn foot(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - Point3::new(20.0, 0.0, 0.0)).length() < 0.1)
        })
        .unwrap()
        .id()
}

/// The fill between the feet `d` from the edge along the floor and the wall to (`top`, 12), a
/// chamfer's or a round's: `(its volume, what of it lies in the rod)`.
fn fill(
    top: f64,
    d: f64,
    round: bool,
    at: [f64; 2],
    along: [f64; 2],
    r: f64,
    square: bool,
) -> [f64; 2] {
    let l = fmath::hypot(top, 12.0);
    let w = [top / l, 12.0 / l];
    // half the angle between the floor (-y) and the wall
    let half = 0.5 * fmath::acos(-w[0]);
    let rad = d * fmath::tan(half);
    // the ball's centre
    let mid = [(-1.0 + w[0]) / 2.0, w[1] / 2.0];
    let m = fmath::hypot(mid[0], mid[1]);
    let c = [
        mid[0] / m * d / fmath::cos(half),
        mid[1] / m * d / fmath::cos(half),
    ];
    let f1 = [-d, 0.0];
    let f2 = [d * w[0], d * w[1]];
    let poly: Vec<[f64; 2]> = if round {
        vec![[0.0, 0.0], f2, c, f1]
    } else {
        vec![[0.0, 0.0], f2, f1]
    };
    let area = if round {
        d * rad - rad * rad * (std::f64::consts::FRAC_PI_2 - half)
    } else {
        0.5 * d * d * w[1]
    };
    let al = fmath::hypot(along[0], along[1]);
    let a = [along[0] / al, along[1] / al];
    let n = [-a[1], a[0]];
    let len = |t: f64| {
        let o = [at[0] + n[0] * t, at[1] + n[1] * t];
        let (mut lo, mut hi) = (-1e9_f64, 1e9_f64);
        for i in 0..poly.len() {
            let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
            // clockwise: the inside is to the right of p -> q
            let e = [q[0] - p[0], q[1] - p[1]];
            let side = |x: [f64; 2]| e[0] * x[1] - e[1] * x[0];
            let s0 = side([o[0] - p[0], o[1] - p[1]]);
            let s1 = side(a);
            // the polygon's own turn
            let turn = side([
                (poly[0][0] + poly[1][0] + poly[2][0]) / 3.0 - p[0],
                (poly[0][1] + poly[1][1] + poly[2][1]) / 3.0 - p[1],
            ])
            .signum();
            let (s0, s1) = (s0 * turn, s1 * turn);
            if s1.abs() < 1e-14 {
                if s0 < 0.0 {
                    return 0.0;
                }
            } else if s1 > 0.0 {
                lo = lo.max(-s0 / s1);
            } else {
                hi = hi.min(-s0 / s1);
            }
        }
        if hi <= lo {
            return 0.0;
        }
        let mut out = hi - lo;
        if round {
            let b = (o[0] - c[0]) * a[0] + (o[1] - c[1]) * a[1];
            let k = (o[0] - c[0]) * (o[0] - c[0]) + (o[1] - c[1]) * (o[1] - c[1]) - rad * rad;
            let disc = b * b - k;
            if disc > 0.0 {
                let s = disc.sqrt();
                out -= ((-b + s).min(hi) - (-b - s).max(lo)).max(0.0);
            }
        }
        out
    };
    let steps = 200_000;
    let mut taken = 0.0;
    for i in 0..steps {
        if square {
            let t = -r + 2.0 * r * (f64::from(i) + 0.5) / f64::from(steps);
            taken += 2.0 * r * len(t) * 2.0 * r / f64::from(steps);
        } else {
            let p = std::f64::consts::PI * (f64::from(i) + 0.5) / f64::from(steps);
            let (s, co) = fmath::sin_cos(p);
            taken += 2.0 * r * s * len(r * co) * r * s * std::f64::consts::PI / f64::from(steps);
        }
    }
    [area * 40.0, taken]
}

fn ask(b: &Brep, top: f64, d: f64, round: bool) -> BlendAsk {
    let l = fmath::hypot(top, 12.0);
    let half = 0.5 * fmath::acos(-top / l);
    BlendAsk {
        edges: vec![foot(b)],
        size: if round {
            Size::Radius(mm(d * fmath::tan(half)))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

/// The body with the bore, `ask`ed `d` from the edge under `proofs`: sound, and what it adds.
fn added(what: &str, b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> (f64, usize) {
    let out = under(proofs, |cx| blend(b, asks, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    sound(what, &out);
    (vol(&out) - vol(b), out.faces().count())
}

/// A volume by the integral, good to its steps and the bodies' own.
fn near(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() < 3e-6, "{what}: adds {got}, not {want}");
}

const UP: [f64; 2] = [0.0, 1.0];

/// The way square to the bisector of the leaning corner.
fn across() -> [f64; 2] {
    let r = 10f64.sqrt();
    [3.0 / r, 1.0 + 1.0 / r]
}

fn bored(top: f64, at: [f64; 2], along: [f64; 2], run: [f64; 2], square: bool) -> Brep {
    op(
        &bar(top),
        &rod(at, along, 0.25, run, square),
        BooleanOp::Subtract,
    )
}

fn twin(b: &Brep) -> Brep {
    let planes: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    scx_bodyq::nurbs_twin(b, &planes).unwrap().body
}

/// An upright bore through the floor and up into the leaning wall stays one bore through the
/// chamfer, on both sides of the size (2.752) from which the wall's mouth, carried along the wall's
/// normal, left it; the added volumes are the wedge less the bore in it.
#[test]
fn an_upright_bore_stays_open_through_the_chamfer_under_a_leaning_wall() {
    let b = bored(-4.0, [-1.0, 0.0], UP, [-6.0, 30.0], false);
    for (d, want) in [
        (2.5, 118.177_320),
        (2.75, 143.019_368),
        (2.76, 144.062_602),
        (2.8, 148.273_679),
        (3.0, 170.244_630),
        (3.5, 231.850_377),
        (4.0, 302.989_607),
    ] {
        let [all, taken] = fill(-4.0, d, false, [-1.0, 0.0], UP, 0.25, false);
        near("the integral", all - taken, want);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{d} {proofs:?}");
            let (got, faces) = added(&what, &b, &[ask(&b, -4.0, d, false)], proofs);
            near(&what, got, want);
            assert_eq!(faces, 10, "{what}");
        }
    }
}

/// The same for bores and slots at other leans, blind at both ends, and square to the wall, for
/// chamfers and rounds, and on the bores' NURBS twins: sizes short of the first mouth's far side, across
/// it and past the second mouth.
#[test]
fn a_bore_or_slot_across_the_corner_is_one_through_any_fill() {
    let bi = [-1.0 - 1.0 / 10f64.sqrt(), 3.0 / 10f64.sqrt()];
    let half = [0.6 * bi[0], 0.6 * bi[1]];
    let (floor, all) = ([-1.0, 0.0], [-20.0, 6.0]);
    let thirty = [3f64.sqrt(), 1.0];
    for (name, top, at, along, run, square) in [
        ("upright slot", -4.0, floor, UP, [-6.0, 30.0], true),
        ("blind at both ends", -4.0, floor, UP, [-2.0, 5.0], false),
        (
            "square to the wall",
            -4.0,
            [-0.6, 1.0],
            [3.0, 1.0],
            all,
            false,
        ),
        ("square to the bisector", -4.0, half, across(), all, false),
        ("45 degrees", 0.0, floor, [1.0, 1.0], all, false),
        ("30 degrees", 0.0, floor, thirty, all, false),
        (
            "slot at 45 degrees",
            0.0,
            floor,
            [1.0, 1.0],
            [-6.0, 6.0],
            true,
        ),
    ] {
        let b = bored(top, at, along, run, square);
        let bodies = if square { vec![b] } else { vec![twin(&b), b] };
        for (k, b) in bodies.iter().enumerate() {
            for round in [false, true] {
                for d in [0.5, 1.2, 1.6, 2.5, 4.0] {
                    let what = format!("{name}, body {k}, round {round}, {d}");
                    let [all, taken] = fill(top, d, round, at, along, 0.25, square);
                    let (got, _) = added(&what, b, &[ask(b, top, d, round)], Proofs::Sample);
                    near(&what, got, all - taken);
                }
            }
        }
    }
}

/// The answer hangs neither on the end the bore is drilled from nor on the order of the asks.
#[test]
fn a_bore_across_the_corner_is_the_same_from_either_end_and_in_either_order() {
    let (at, along) = ([-1.0, 0.0], [1.0, 1.0]);
    let [all, taken] = fill(0.0, 2.5, false, at, along, 0.25, false);
    // the far edge of the floor, chamfered 1: half a square millimetre along 40
    let want = all - taken - 0.5 * 40.0;
    for (along, run) in [(along, [-20.0, 6.0]), ([-1.0, -1.0], [-6.0, 20.0])] {
        let b = bored(0.0, at, along, run, false);
        let far = Point3::new(20.0, -20.0, 0.0);
        let far = b
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, interval }
                if (curve.point(interval.mid()) - far).length() < 0.1)
            })
            .unwrap()
            .id();
        let rim = BlendAsk {
            edges: vec![far],
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        let foot = ask(&b, 0.0, 2.5, false);
        for asks in [[foot.clone(), rim.clone()], [rim, foot]] {
            let (got, _) = added("in this order", &b, &asks, Proofs::Sample);
            near("in this order", got, want);
        }
    }
}

/// A small blind hole beside a bore that slants to both faces keeps its own way, straight up.
#[test]
fn a_blind_hole_beside_a_slanted_bore_goes_straight_up() {
    let (at, along) = ([-1.0, 0.0], [1.0, 1.0]);
    let b = bored(0.0, at, along, [-20.0, 6.0], false);
    let hole = with_cx(|cx| {
        let f = frame([22.0, -0.9, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&f, mm(0.2), mm(3.0), cx).unwrap().body
    });
    let b = op(&b, &hole, BooleanOp::Subtract);
    for round in [false, true] {
        for d in [1.6, 2.5] {
            let what = format!("round {round}, {d}");
            let [all, taken] = fill(0.0, d, round, at, along, 0.25, false);
            let [_, up] = fill(0.0, d, round, [-0.9, 0.0], UP, 0.2, false);
            let (got, _) = added(&what, &b, &[ask(&b, 0.0, d, round)], Proofs::Sample);
            near(&what, got, all - taken - up);
        }
    }
}

/// A bore with its one mouth in the leaning wall is no bore across the corner: it goes on along the
/// wall's normal, as every cut with one mouth does. Its mouth there is an ellipse, 0.25 by
/// `0.25 sqrt 10` along the wall, `sqrt 10` from the edge, and the chamfer of 4 stands over the wall by
/// `(4 - t) sin / (1 - cos)` at `t` along it, so the ellipse's area times the height at its middle is open.
#[test]
fn a_bore_in_the_wall_alone_goes_on_along_the_walls_normal() {
    let b = bored(-4.0, [-1.0, 0.0], UP, [1.0, 30.0], false);
    let r = 10f64.sqrt();
    let (sin, cos) = (3.0 / r, 1.0 / r);
    let open = std::f64::consts::PI * 0.25 * 0.25 * r * (4.0 - r) * sin / (1.0 - cos);
    let (got, _) = added(
        "wall alone",
        &b,
        &[ask(&b, -4.0, 4.0, false)],
        Proofs::Sample,
    );
    near("wall alone", got, 0.5 * 16.0 * sin * 40.0 - open);
}

/// A bore that tapers from the one mouth to the other is refused by name once the fill reaches a
/// mouth of it, and left alone before.
#[test]
fn a_tapered_bore_across_the_corner_is_refused_by_name() {
    for k in [0.02, -0.02] {
        let f = frame([20.0, -1.0, -6.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let radii = [mm(0.25 - 6.0 * k), mm(0.25 + 10.0 * k)];
        let tool = made::cone(&f, radii, mm(16.0), &Document::default())
            .unwrap()
            .body;
        let b = op(&bar(-4.0), &tool, BooleanOp::Subtract);
        let [all, _] = fill(-4.0, 0.74, false, [-1.0, 0.0], UP, 0.25, false);
        let (got, _) = added("short", &b, &[ask(&b, -4.0, 0.74, false)], Proofs::Sample);
        near("short of the bore", got, all);
        for d in [0.8, 1.5, 3.0] {
            let e = with_cx(|cx| blend(&b, &[ask(&b, -4.0, d, false)], cx)).unwrap_err();
            assert!(
                matches!(
                    &e,
                    InsertError::Kept {
                        cause: KeepError::BoreNotCarried { .. },
                        ..
                    }
                ),
                "{k}, {d}: {e:?}"
            );
        }
    }
}

/// Whether the point is in the open.
fn open_at(b: &Brep, p: [f64; 3]) -> bool {
    let p = Point3::new(p[0], p[1], p[2]);
    match scx_bodyq::classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => !b.regions().any(|q| q.id() == r && q.is_solid()),
        other => panic!("{p:?} is {other:?}"),
    }
}

/// Two blind pockets, one in each face, on the same six planes along (0, 1, 1), each an L that leaves another
/// corner out: x 19 to 21 and `t = z - y` 1 to 3, the floor's without x > 20, t > 2 and the wall's
/// without x > 20, t < 2. They are two cuts, not one bore, so each goes along its own face's normal, and both
/// stay open to their bottoms. The fill of 4 stands `4 - t` over the floor and off the wall: the floor's column
/// takes 2.5 + 2.5 + 1.5, the wall's 2.5 + 1.5 + 1.5, and they share 2 at x < 20 and 0.5 past it.
#[test]
fn two_pockets_on_the_same_walls_are_not_one_bore() {
    let r = std::f64::consts::SQRT_2;
    let f = frame([0.0; 3], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0]);
    let cut = |p: &[[f64; 2]], run: [f64; 2]| {
        // the frame's y runs against t; the outline is turned with it
        let p: Vec<_> = p.iter().rev().map(|q| [q[0], -q[1] / r]).collect();
        prism(&f, &p, run)
    };
    let floor = cut(
        &[
            [19.0, 1.0],
            [21.0, 1.0],
            [21.0, 2.0],
            [20.0, 2.0],
            [20.0, 3.0],
            [19.0, 3.0],
        ],
        [-5.0 / r, 0.0],
    );
    let wall = cut(
        &[
            [19.0, 1.0],
            [20.0, 1.0],
            [20.0, 2.0],
            [21.0, 2.0],
            [21.0, 3.0],
            [19.0, 3.0],
        ],
        [0.0, 5.0 / r],
    );
    for (order, [one, two]) in [[&floor, &wall], [&wall, &floor]].into_iter().enumerate() {
        let b = op(
            &op(&bar(0.0), one, BooleanOp::Subtract),
            two,
            BooleanOp::Subtract,
        );
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("order {order} {proofs:?}");
            let out = under(proofs, |cx| blend(&b, &[ask(&b, 0.0, 4.0, false)], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            sound(&what, &out);
            near(&what, vol(&out) - vol(&b), 320.0 - 9.5);
            // `s = y + z` behind each mouth, in every cell of its own, the one the other lacks too
            for (x, t) in [(19.5, 1.5), (19.5, 2.5), (20.5, 1.5)] {
                let s = -4.5;
                assert!(
                    open_at(&out, [x, (s - t) / 2.0, (s + t) / 2.0]),
                    "{what}: floor {x} {t}"
                );
            }
            for (x, t) in [(19.5, 1.5), (19.5, 2.5), (20.5, 2.5)] {
                let s = 4.5;
                assert!(
                    open_at(&out, [x, (s - t) / 2.0, (s + t) / 2.0]),
                    "{what}: wall {x} {t}"
                );
            }
        }
    }
}

/// A boss on the wall on the very cylinder of a blind hole in the floor: no bore crosses the corner, so the
/// hole goes straight up. Its mouth is an ellipse, 0.25 by 0.25 / cos 30 about y -1, and the chamfer of 1.1,
/// which stays short of the boss, stands `1.1 - |y|` over it.
#[test]
fn a_boss_on_the_walls_of_a_hole_is_not_its_other_mouth() {
    let along = [1.0, 3f64.sqrt()];
    let hole = rod([-1.0, 0.0], along, 0.25, [-2.0, 0.5], false);
    let boss = rod([-1.0, 0.0], along, 0.25, [1.4, 4.0], false);
    let half = 0.25 * 2.0 / 3f64.sqrt();
    let steps = 200_000;
    let mut taken = 0.0;
    for i in 0..steps {
        let v = half * (2.0 * (f64::from(i) + 0.5) / f64::from(steps) - 1.0);
        let wide = 0.5 * (1.0 - (v / half) * (v / half)).sqrt();
        taken += wide * (0.1 + v).max(0.0) * 2.0 * half / f64::from(steps);
    }
    for first in [true, false] {
        let b = if first {
            op(
                &op(&bar(0.0), &hole, BooleanOp::Subtract),
                &boss,
                BooleanOp::Union,
            )
        } else {
            op(
                &op(&bar(0.0), &boss, BooleanOp::Union),
                &hole,
                BooleanOp::Subtract,
            )
        };
        let what = format!("hole first {first}");
        let (got, _) = added(&what, &b, &[ask(&b, 0.0, 1.1, false)], Proofs::Sample);
        near(&what, got, 0.5 * 1.21 * 40.0 - taken);
    }
}

/// A slot with round ends is one through the corner like a square one, drilled from below or in two halves.
#[test]
fn a_slot_with_round_ends_is_one_through_the_fill() {
    let (at, along) = ([-1.0, 0.0], UP);
    let f = |x: f64| frame([x, -1.0, -6.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let end = |x: f64| {
        with_cx(|cx| {
            scx_make::cylinder(&f(x), mm(0.25), mm(36.0), cx)
                .unwrap()
                .body
        })
    };
    let flat = |lo: f64, hi: f64| {
        prism(
            &f(0.0),
            &[[lo, -0.25], [hi, -0.25], [hi, 0.25], [lo, 0.25]],
            [0.0, 36.0],
        )
    };
    let mut b = bar(-4.0);
    for tool in [end(19.0), flat(19.0, 20.0), flat(20.0, 21.0), end(21.0)] {
        b = op(&b, &tool, BooleanOp::Subtract);
    }
    for round in [false, true] {
        for d in [2.0, 2.5, 3.0, 4.0] {
            let what = format!("round {round}, {d}");
            let [all, disc] = fill(-4.0, d, round, at, along, 0.25, false);
            // the square's share is over 0.5 along the edge, the slot's flat part over 2
            let [_, square] = fill(-4.0, d, round, at, along, 0.25, true);
            let (got, _) = added(&what, &b, &[ask(&b, -4.0, d, round)], Proofs::Sample);
            near(&what, got, all - disc - 4.0 * square);
        }
    }
}

/// A tiny bore on a long run, off the floor's normal by less than its own mouth shows: 4e-7 is 8e-9 across the
/// mouth of 0.02, but 1.2e-4 by the wall, 300 up. It keeps to its axis all the way.
#[test]
fn a_tiny_bore_on_a_long_run_keeps_to_its_axis() {
    let b = prism(
        &frame([19.5, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        &[
            [-700.0, -5.0],
            [15.0, -5.0],
            [15.0, 720.0],
            [-240.0, 720.0],
            [0.0, 0.0],
            [-700.0, 0.0],
        ],
        [0.0, 1.0],
    );
    let (at, along) = ([-100.0, 0.0], [4e-7, 1.0]);
    let bore = rod(at, along, 0.01, [-6.0, 800.0], false);
    let b = op(&b, &bore, BooleanOp::Subtract);
    let [all, taken] = fill(-4.0, 600.0, false, at, along, 0.01, false);
    let what = "a tiny bore";
    let (got, _) = added(what, &b, &[ask(&b, -4.0, 600.0, false)], Proofs::Sample);
    // the normal's prism would lose about 0.02 * 1.2e-4 * 300 / 2 = 3.6e-4 beside it
    let want = all / 40.0 - taken;
    assert!((got - want).abs() < 5e-5, "{what}: adds {got}, not {want}");
}

/// The leaning corner with an upright slot through both its faces, one side of the slot a cubic.
fn spline_slot() -> Brep {
    op(
        &bar(-4.0),
        &spline_tool(20.0, [-6.0, 30.0]),
        BooleanOp::Subtract,
    )
}

/// The tool of [`spline_slot`] about `x`, over the heights `span`.
fn spline_tool(x: f64, span: [f64; 2]) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let third = 0.5 / 3.0;
    with_cx(|cx| {
        let segs = vec![
            Segment::line(p(-0.25, -0.25), p(0.25, -0.25)),
            Segment::cubic(
                p(0.25, -0.25),
                p(0.55, third - 0.25),
                p(0.55, 0.25 - third),
                p(0.25, 0.25),
            ),
            Segment::line(p(0.25, 0.25), p(-0.25, 0.25)),
            Segment::line(p(-0.25, 0.25), p(-0.25, -0.25)),
        ];
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let f = frame([x, -1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(span[0]), mm(span[1])), cx)
            .unwrap()
            .body
    })
}

/// What a chamfer of `d` adds beside [`spline_slot`].
fn beside_the_slot(d: f64) -> f64 {
    let w = [-1.0 / 10f64.sqrt(), 3.0 / 10f64.sqrt()];
    // 0.5 and the cubic's bulge wide, as high as the chamfer or, nearer the edge, the wall
    let steps = 200_000;
    let mut taken = 0.0;
    for i in 0..steps {
        let t = (f64::from(i) + 0.5) / f64::from(steps);
        let y = -1.25 + 0.5 * t;
        let high = (w[1] * (y + d) / (1.0 + w[0])).min(-3.0 * y).max(0.0);
        taken += (0.5 + 0.9 * t * (1.0 - t)) * high * 0.5 / f64::from(steps);
    }
    0.5 * d * d * w[1] * 40.0 - taken
}

/// `b` standing another way; its edges keep their names.
fn turned(b: &Brep) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    draft.transform(&turn, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn not_carried(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::Kept {
            cause: KeepError::BoreNotCarried { .. },
            ..
        }
    )
}

/// A slot with one cubic side, upright through both faces of the leaning corner. The floor stands square to it, so
/// a chamfer that reaches the floor's mouth alone builds; from 2.3618 on it reaches the wall's mouth too, and
/// the slot is refused by name.
#[test]
fn a_slot_with_a_spline_side_is_refused_where_it_leans_to_its_mouth() {
    let b = spline_slot();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [1.0, 2.0, 2.3] {
            let what = format!("{d} {proofs:?}");
            let (got, _) = added(&what, &b, &[ask(&b, -4.0, d, false)], proofs);
            near(&what, got, beside_the_slot(d));
        }
        for d in [2.5, 2.8, 3.0, 4.0] {
            let e = under(proofs, |cx| blend(&b, &[ask(&b, -4.0, d, false)], cx)).unwrap_err();
            assert!(not_carried(&e), "{d} {proofs:?}: {e:?}");
        }
    }
}

/// The slot of [`spline_slot`], its cubic side in the floor or the one in the wall written as another net of the same
/// surface, the other left as it was: the two are not alike as records, and no size may be silently wrong. A
/// chamfer that reaches the floor's mouth alone builds where the floor's walls are still shown square to it; past the
/// wall's mouth (2.3717) all are refused by name, 2.8 to 4 being the sizes the faces' own normals get wrong.
#[test]
fn a_slot_whose_spline_side_is_two_nets_is_right_or_refused() {
    type Rewrite = fn(&NurbsSurface<3>, ParamAxis) -> NurbsSurface<3>;
    // its name, and whether the net is still shown to run straight
    let ways: [(&str, bool, Rewrite); 5] = [
        ("one more knot", false, |n, run| {
            n.insert_knot(run, n.knot_vector(run).domain().mid(), 1)
                .unwrap()
        }),
        ("a degree up", false, |n, run| n.elevate(run, 1).unwrap()),
        ("run back", true, |n, _| {
            n.reversed(ParamAxis::U).reversed(ParamAxis::V)
        }),
        ("u for v", true, |n, _| n.swapped().reversed(ParamAxis::U)),
        ("cut short at z 21", true, |n, run| {
            let d = n.knot_vector(run).domain();
            let top = |n: &NurbsSurface<3>| {
                let z = n.points().points().iter().map(|p| p[2]);
                z.fold(f64::NEG_INFINITY, f64::max)
            };
            [0.25, 0.75]
                .into_iter()
                .flat_map(|k| {
                    let (a, b) = n.split(run, d.min() + k * d.length()).unwrap();
                    [a, b]
                })
                .find(|n| (top(n) - 21.0).abs() < 1e-9)
                .unwrap()
        }),
    ];
    let whole = spline_slot();
    let nets: Vec<_> = whole
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), n.clone(), f.bounding_box().unwrap().min().z)),
            _ => None,
        })
        .collect();
    assert_eq!(nets.len(), 2);
    for (side, net, low) in &nets {
        let run = if net.degree(ParamAxis::U) == 1 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        for (what, straight, way) in ways {
            let mut draft = whole.clone().into_draft();
            draft.face_mut(*side).unwrap().surface = Surface::Nurbs(Arc::new(way(net, run)));
            // its edges' images in the new net's own parameters
            let (doc, mut budget, stop) = (Document::default(), Budget::unlimited(), Stop::new());
            draft
                .write_pcurves_fitting(*side, &doc, Proofs::Prove, &mut budget, &stop)
                .unwrap();
            let done = draft.finish(&doc);
            let b = done.map_err(|u| u.cause).unwrap().0;
            let turned = turned(&b);
            let (sizes, few) = ([1.0, 2.0, 2.3, 2.5, 2.8, 3.0, 4.0], [2.0, 3.0, 4.0]);
            for (how, part, proofs, sizes) in [
                ("as drawn", &b, Proofs::Prove, &sizes[..]),
                ("as drawn", &b, Proofs::Sample, &few),
                ("turned", &turned, Proofs::Prove, &few),
                ("turned", &turned, Proofs::Sample, &few),
            ] {
                for &d in sizes {
                    let what = format!("{what}, from z {low:.2}, {d}, {how}, {proofs:?}");
                    let builds = d < 2.37 && (straight || *low > 0.0);
                    match under(proofs, |cx| blend(part, &[ask(&b, -4.0, d, false)], cx)) {
                        Ok(o) => {
                            assert!(builds, "{what} builds");
                            near(&what, vol(&o.done.body) - vol(part), beside_the_slot(d));
                        }
                        Err(e) => assert!(!builds && not_carried(&e), "{what}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// The slot of [`spline_slot`] with one of its spline sides given one more knot along the slot, and that side's mouth
/// written as the same arc run through at `t = k u / (1 + (k - 1) u)`: nearly all of its parameter lies by one end,
/// so points spread over it do not tell the arc from another. Refused or right as with the knot alone; a rational
/// cubic is no footprint the kept cuts read, so the refusal may also be the plain one of a cut in the band.
#[test]
fn a_slot_whose_spline_mouth_is_run_through_unevenly_is_right_or_refused() {
    let whole = spline_slot();
    let nets: Vec<_> = whole
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), n.clone(), f.bounding_box().unwrap().min().z)),
            _ => None,
        })
        .collect();
    assert_eq!(nets.len(), 2);
    let third = 0.5 / 3.0;
    let arc = [
        [20.25, -1.25],
        [20.55, third - 1.25],
        [20.55, -0.75 - third],
        [20.25, -0.75],
    ];
    for (side, net, low) in &nets {
        let floor = *low < 0.0;
        // the mouth's points, in the floor or in the wall over it
        let points = arc.map(|[x, y]| [x, y, if floor { 0.0 } else { -3.0 * y }]);
        let at = |k: usize| Point3::new(points[k][0], points[k][1], points[k][2]);
        let mouth = whole
            .edges()
            .find(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let ends = |a: Point3, b: Point3| (p - a).length() + (q - b).length() < 1e-4;
                e.fins().any(|fin| fin.face == *side) && (ends(at(0), at(3)) || ends(at(3), at(0)))
            })
            .unwrap();
        let along = (mouth.start().point() - at(0)).length() < 1e-4;
        let faces: Vec<_> = mouth.fins().map(|fin| fin.face).collect();
        let run = if net.degree(ParamAxis::U) == 1 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        for k in [64.0, 128.0] {
            let weights = vec![1.0, k, k * k, k * k * k];
            let mut held = points.to_vec();
            if !along {
                held.reverse();
            }
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, held, Some(weights)).unwrap();
            let mut draft = whole.clone().into_draft();
            draft.edge_mut(mouth.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(curve)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let more = net.insert_knot(run, net.knot_vector(run).domain().mid(), 1);
            draft.face_mut(*side).unwrap().surface = Surface::Nurbs(Arc::new(more.unwrap()));
            let (doc, mut budget, stop) = (Document::default(), Budget::unlimited(), Stop::new());
            for &f in &faces {
                draft
                    .write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
                    .unwrap();
            }
            let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for d in [1.0, 2.0, 2.3, 2.5, 2.8, 3.0, 4.0] {
                    let what = format!("{k}, floor {floor}, {d}, {proofs:?}");
                    match under(proofs, |cx| blend(&b, &[ask(&b, -4.0, d, false)], cx)) {
                        Ok(o) => {
                            assert!(d < 2.37 && !floor, "{what} builds");
                            near(&what, vol(&o.done.body) - vol(&b), beside_the_slot(d));
                        }
                        Err(e) => {
                            println!("{what}: {e:?}");
                            let plain = matches!(
                                e,
                                InsertError::TooLarge { .. } | InsertError::Consumed { .. }
                            );
                            assert!(
                                (d > 2.37 || floor) && (plain || not_carried(&e)),
                                "{what}: {e:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Two slots with a spline side each, one blind in the floor and one from the wall up, apart along the edge: proved two
/// cuts, so each is carried as it is alone, and together they take what they take one by one.
#[test]
fn two_spline_slots_apart_along_the_edge_are_two_cuts() {
    let (floor, wall) = (
        spline_tool(10.0, [-6.0, 0.5]),
        spline_tool(30.0, [1.0, 30.0]),
    );
    let one = |tool: &Brep| op(&bar(-4.0), tool, BooleanOp::Subtract);
    let (below, above) = (one(&floor), one(&wall));
    let both = op(&below, &wall, BooleanOp::Subtract);
    let turned = turned(&both);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [2.0, 3.0, 4.0] {
            let adds = |b: &Brep, asks: BlendAsk| {
                let what = format!("{d} {proofs:?}, {} faces", b.faces().count());
                added(&what, b, &[asks], proofs).0
            };
            let alone = |b: &Brep| adds(b, ask(b, -4.0, d, false));
            let want = alone(&below) + alone(&above) - alone(&bar(-4.0));
            near(&format!("both, {d} {proofs:?}"), alone(&both), want);
            // turned, its walls are rounded each by itself and share no line exactly
            let what = format!("turned, {d} {proofs:?}");
            let (got, _) = added(&what, &turned, &[ask(&both, -4.0, d, false)], proofs);
            near(&what, got, want);
        }
    }
}

/// The same two slots 0.01 apart along the edge, and crossing: apart they are two on the turned part too; crossing, no
/// line across tells them apart and they are refused by name, drawn along the axes or turned.
#[test]
fn two_spline_slots_side_by_side_are_two_cuts_and_crossing_ones_are_refused() {
    let one = |b: &Brep, x: f64, span| op(b, &spline_tool(x, span), BooleanOp::Subtract);
    let (floor, wall) = ([-6.0, 0.5], [1.0, 30.0]);
    // 0.25 and the cubic's bulge, 0.225, to one side and 0.25 to the other
    let beside = 20.0 + 0.25 + 0.225 + 0.25 + 0.01;
    let d = 3.0;
    let adds = |b: &Brep| added("alone", b, &[ask(b, -4.0, d, false)], Proofs::Sample).0;
    let below = one(&bar(-4.0), 20.0, floor);
    let want = adds(&below) + adds(&one(&bar(-4.0), beside, wall)) - adds(&bar(-4.0));
    for (x, apart) in [(beside, true), (20.4, false)] {
        let b = one(&below, x, wall);
        let asks = [ask(&b, -4.0, d, false)];
        for (how, part) in [("as drawn", &b), ("turned", &turned(&b))] {
            let what = format!("{x}, {how}");
            if apart {
                near(&what, added(&what, part, &asks, Proofs::Sample).0, want);
            } else {
                let e = under(Proofs::Sample, |cx| blend(part, &asks, cx)).unwrap_err();
                assert!(not_carried(&e), "{what}: {e:?}");
            }
        }
    }
}

/// One slot with a spline side drilled across the open corner and closed at both ends, its floor 3 under the one face and
/// its top in the wall: each mouth has walls and an end of its own, and it is still one cut, refused by name where the
/// chamfer reaches the wall's mouth. So is the slot that a wide cut across it parts below the floor's mouth.
#[test]
fn a_spline_slot_closed_at_both_ends_or_parted_by_another_cut_is_not_two() {
    let slot = |span| op(&bar(-4.0), &spline_tool(20.0, span), BooleanOp::Subtract);
    let closed = slot([-3.0, 8.0]);
    let cross = prism(
        &frame([15.0, -1.0, -3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        &[[0.0, -2.0], [10.0, -2.0], [10.0, 2.0], [0.0, 2.0]],
        [0.0, 1.0],
    );
    let parted = op(&slot([-6.0, 30.0]), &cross, BooleanOp::Subtract);
    for (what, b) in [("closed", &closed), ("parted", &parted)] {
        for (how, part) in [("as drawn", b), ("turned", &turned(b))] {
            for d in [2.0, 3.0, 4.0] {
                let asks = [ask(b, -4.0, d, false)];
                let what = format!("{what}, {how}, {d}");
                if d < 2.37 {
                    let (got, _) = added(&what, part, &asks, Proofs::Sample);
                    near(&what, got, beside_the_slot(d));
                } else {
                    let e = under(Proofs::Sample, |cx| blend(part, &asks, cx)).unwrap_err();
                    assert!(not_carried(&e), "{what}: {e:?}");
                }
            }
        }
    }
}

/// Two slots with a spline side, each closed at its own end, are two, turned or not.
#[test]
fn two_blind_spline_slots_are_two_cuts() {
    let one = |b: &Brep, x: f64, span| op(b, &spline_tool(x, span), BooleanOp::Subtract);
    let (floor, wall) = ([-3.0, 0.5], [1.0, 8.0]);
    let plain = bar(-4.0);
    let (below, above) = (one(&plain, 10.0, floor), one(&plain, 30.0, wall));
    let both = one(&below, 30.0, wall);
    let d = 4.0;
    let adds = |b: &Brep| added("alone", b, &[ask(b, -4.0, d, false)], Proofs::Sample).0;
    let want = adds(&below) + adds(&above) - adds(&plain);
    // every slot's flat walls and floor written as nets too
    let flats: Vec<_> = both
        .faces()
        .filter(|f| {
            let b = f.bounding_box().unwrap();
            b.max().x - b.min().x < 1.0
        })
        .map(scx_brep::Face::id)
        .collect();
    let nets = scx_bodyq::nurbs_twin_of(&both, &flats).unwrap().body;
    for (how, part) in [
        ("as drawn", &both),
        ("turned", &turned(&both)),
        ("nets", &nets),
    ] {
        let (got, _) = added(how, part, &[ask(&both, -4.0, d, false)], Proofs::Sample);
        near(how, got, want);
    }
    // the nets turned: taking a blind slot of nets off the turned part is refused for one slot alone as well, so what is
    // asked here is that the two are told
    let part = turned(&nets);
    match under(Proofs::Sample, |cx| {
        blend(&part, &[ask(&both, -4.0, d, false)], cx)
    }) {
        Ok(o) => near("nets, turned", vol(&o.done.body) - vol(&part), want),
        Err(e) => assert!(
            matches!(
                &e,
                InsertError::Kept {
                    cause: KeepError::Delete(_),
                    ..
                }
            ),
            "{e:?}"
        ),
    }
}
