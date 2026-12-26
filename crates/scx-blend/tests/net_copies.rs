// Written for solidcorex. Apache-2.0.
//! Bodies whose faces lie on another copy of a closed net's period than its own knots, or across
//! its cut (row `PF9189`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_bodyq::{
    ContinuityTolerances, Limit, contact, continuity, convex_along, convex_mid, tangent_sampled,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_curve::{Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Aim, Surface};

use crate::sc::{block, cut, edge_at, mm, vol};

/// The point of the square of side 4 about the `z` axis at `u` sides round from its corner
/// `(-2, -2)`.
fn on_square(u: f64) -> [f64; 2] {
    let k = u.floor();
    let s = 4.0 * (u - k);
    match k.rem_euclid(4.0) {
        0.0 => [s - 2.0, -2.0],
        1.0 => [2.0, s - 2.0],
        2.0 => [2.0 - s, 2.0],
        _ => [-2.0, 2.0 - s],
    }
}

/// The square tube of period 4 and height 3 with its cut at `from`, its height along `u` where
/// `along_v` runs round it.
fn tube(from: f64, along_v: bool) -> NurbsSurface<3> {
    let mut at = vec![from];
    at.extend(
        (0..5)
            .map(|k| from.floor() + 1.0 + f64::from(k))
            .filter(|&k| k < from + 4.0),
    );
    at.push(from + 4.0);
    let mut knots = vec![from];
    knots.extend(&at);
    knots.push(from + 4.0);
    let round = KnotVector::new(1, knots).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap();
    let n = at.len();
    if along_v {
        let pts = [3.0, 0.0].iter().flat_map(|&z| {
            at.iter().map(move |&u| {
                let [x, y] = on_square(u);
                [x, y, z]
            })
        });
        let net = Net::new(2, n, pts.collect()).unwrap();
        NurbsSurface::new(up, round, net, None)
            .unwrap()
            .with_period(ParamAxis::V)
            .unwrap()
    } else {
        let pts = at.iter().flat_map(|&u| {
            let [x, y] = on_square(u);
            [[x, y, 0.0], [x, y, 3.0]]
        });
        let net = Net::new(n, 2, pts.collect()).unwrap();
        NurbsSurface::new(round, up, net, None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
    }
}

/// The post of side 4 and height 3 with its four sides on [`tube`], side `k` over `k..k + 1`.
fn post(from: f64, along_v: bool) -> Brep {
    let body = block([-2.0, -2.0, 0.0], [4.0, 4.0, 3.0]);
    let s = Surface::Nurbs(Arc::new(tube(from, along_v)));
    let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let mut draft = body.edit();
    for id in ids {
        let mid = |p: Point3| [p.x, p.y, p.z];
        // the side the face is on, by its edges' middles
        let mids: Vec<[f64; 3]> = (draft.face_mut(id).unwrap().loops[0].uses.iter())
            .map(|u| {
                let e = body.edge(u.edge).unwrap();
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    panic!()
                };
                mid(curve.point(interval.mid()))
            })
            .collect();
        let c = [0, 1].map(|k| mids.iter().map(|m| m[k]).sum::<f64>() / 4.0);
        let Some(side) = (0..4).find(|&k| {
            let [x, y] = on_square(f64::from(k) + 0.5);
            fmath::hypot(x - c[0], y - c[1]) < 1e-9
        }) else {
            continue;
        };
        let (a, b) = (on_square(f64::from(side)), on_square(f64::from(side) + 1.0));
        let place = |p: Point3| {
            let s = ((p.x - a[0]) * (b[0] - a[0]) + (p.y - a[1]) * (b[1] - a[1])) / 16.0;
            let u = f64::from(side) + s;
            if along_v {
                Point2::new(3.0 - p.z, u)
            } else {
                Point2::new(u, p.z)
            }
        };
        let rec = draft.face_mut(id).unwrap();
        rec.surface = s.clone();
        for u in &mut rec.loops[0].uses {
            let e = body.edge(u.edge).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!()
            };
            let (t0, t1) = (interval.min(), interval.max());
            let (p, q) = (place(curve.point(t0)), place(curve.point(t1)));
            let d = (q - p) / (t1 - t0);
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(p - d * t0, d).unwrap()),
                interval: *interval,
            };
        }
    }
    let done = draft.finish(&Document::with_resolution(body.resolution()));
    done.map_err(|u| u.cause).unwrap().0
}

fn tol() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: mm(1e-6),
        angle: 0.01,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    }
}

/// Each edge of the post is told as the plain block's, whichever copy of the net its sides are
/// on and wherever its cut runs, and so is the post's mirror image: a square corner is no smooth edge.
#[test]
fn a_post_on_another_copy_is_told_as_the_block() {
    let plain = block([-2.0, -2.0, 0.0], [4.0, 4.0, 3.0]);
    let (mut g, stop) = (Budget::unlimited(), Stop::new());
    let mut told = |b: &Brep, e: EdgeId| {
        let c = continuity(b, e, &tol(), &mut g, &stop).unwrap();
        (
            c.proved,
            matches!(c.limit, Some(Limit::Refuted { .. })),
            convex_along(b, e, 0.01, &mut g, &stop).unwrap(),
            convex_mid(b, e, 0.01).unwrap(),
            tangent_sampled(b, e, 0.01, &mut g, &stop).unwrap(),
        )
    };
    let mirror = Affine::reflection(Point3::new(1.0, 0.0, 0.5), Vec3::new(1.0, 2.0, -0.5)).unwrap();
    let mut wrong = Vec::new();
    for along_v in [false, true] {
        for from in [0.0, 0.5, 1.0, -0.5, 4.0, -8.0, 2.5] {
            let b = post(from, along_v);
            assert!((vol(&b) - 48.0).abs() < 1e-9);
            let turned = {
                let doc = Document::with_resolution(b.resolution());
                let mut draft = b.edit();
                draft.transform(&mirror, &doc).unwrap();
                draft.finish(&doc).map_err(|u| u.cause).unwrap().0
            };
            for p in [
                [-2.0, -2.0, 1.5],
                [2.0, -2.0, 1.5],
                [2.0, 2.0, 1.5],
                [-2.0, 2.0, 1.5],
                [0.5, -2.0, 3.0],
                [2.0, 0.5, 3.0],
                [0.5, 2.0, 3.0],
                [-2.0, 0.5, 3.0],
            ] {
                let own = format!("{:?}", told(&plain, edge_at(&plain, p)));
                let e = edge_at(&b, p);
                for (b, what) in [(&b, "as built"), (&turned, "turned over")] {
                    let there = format!("{:?}", told(b, e));
                    if own != there {
                        wrong.push(format!("{along_v} {from} {p:?} {what}: {there}, not {own}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A block 0.3 off a side of the post is that far from it, and one through a corner overlaps it,
/// whichever copy of the net the sides are on.
#[test]
fn a_block_beside_a_post_on_another_copy_is_as_far_as_from_the_block() {
    let off = block([1.0, -2.8, 1.0], [0.5, 0.5, 1.0]);
    let through = block([-2.5, -2.7, 1.0], [1.0, 1.3, 1.0]);
    let asked = |a: &Brep, b: &Brep, tol: f64| {
        let (mut g, stop) = (Budget::new(1_000_000), Stop::new());
        contact(a, b, Aim::Against(tol), &mut g, &stop).unwrap()
    };
    for along_v in [false, true] {
        for from in [0.0, 0.5, 1.0, -0.5, 4.0, -8.0, 2.5] {
            let b = post(from, along_v);
            let what = format!("{along_v} {from}");
            assert_eq!(asked(&b, &off, 0.299).meets(0.299), Some(false), "{what}");
            assert_eq!(asked(&b, &off, 0.301).meets(0.301), Some(true), "{what}");
            let met = asked(&b, &through, 1e-3);
            assert_eq!(met.meets(1e-3), Some(true), "{what}: {met:?}");
        }
    }
}

/// A box through a corner of the post cuts 0.3 off it whichever copy of the net the sides are on,
/// where their windows end a rounding past a crease of another copy too (row `PF9313`).
#[test]
fn a_box_through_a_corner_cuts_a_post_on_another_copy() {
    let corners = [(-2.5, -2.7), (-2.5, 1.4), (1.5, -2.7), (1.5, 1.4)];
    for along_v in [false, true] {
        for from in [0.0, 0.5, 1.0, -0.5, 4.0, -8.0, 2.5] {
            let b = post(from, along_v);
            for (x, y) in corners {
                let left = cut(&b, &block([x, y, 1.0], [1.0, 1.3, 1.0]));
                assert!(
                    (vol(&left) - 47.7).abs() < 1e-9,
                    "{along_v} {from} ({x}, {y}): {}",
                    vol(&left)
                );
                assert_eq!((left.faces().count(), left.edges().count()), (10, 24));
            }
        }
    }
}

/// A rod of radius 0.5 through two opposite corners of the post, square to both edges, leaves what
/// it leaves of the block, `48 - (4 sqrt(2) pi r^2 - 8 r^3 / 3)`, from outside and from the first
/// edge on, its flat end along the edge (row `PF9313`).
#[test]
fn a_rod_through_two_corners_cuts_a_post_on_another_copy() {
    let r = 0.5_f64;
    let whole = 4.0 * std::f64::consts::SQRT_2 * std::f64::consts::PI * r * r;
    let want = 48.0 - (whole - 8.0 * r * r * r / 3.0);
    for at in [-3.0, -2.0] {
        let rod = crate::sc::cylinder([at, at, 1.5], [1.0, 1.0, 0.0], r, 9.0);
        for from in [0.0, 0.5, 1.0, -0.5, 4.0, -8.0, 2.5] {
            let left = vol(&cut(&post(from, false), &rod));
            assert!((left - want).abs() < 1e-9, "{at} {from}: {left} for {want}");
        }
    }
}
