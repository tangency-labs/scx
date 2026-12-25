// Written for solidcorex. Apache-2.0.
//! A plane through both ends of a net's side that bows away between them (row PF7573, from a
//! chamfer through the joints of a boss's outline): the curve runs from one corner of the
//! patch to the next one, and the side between them lies on one side of the plane.
//!
//! The net is a wall over the plane cubic `(17, 5) (17, 2) (23, 3) (23, 5)`, upright, its foot
//! at `v = 0`, `z = 14`; the plane is `z = 9 + y`. So the truth is the wall's own outline
//! lifted onto the plane (the pin answers it, in both orders): over the whole wall one curve from `(17, 5, 14)` to `(23, 5, 14)`,
//! `z = 9 + y(u)`, wherever the wall is cut in knots. The field at both corners is zero to its
//! rounding, whose sign is arbitrary: the frames below give both.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::{Traced, intersect, intersect_sampled};
use crate::SsiError;

/// The outline's control points over `u` in `[1, 2]`.
const OUTLINE: [[f64; 2]; 4] = [[17.0, 5.0], [17.0, 2.0], [23.0, 3.0], [23.0, 5.0]];

/// How low the wall reaches.
const LOW: f64 = -1.4;

/// The outline at `t` in `[0, 1]`.
fn outline(t: f64) -> [f64; 2] {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    [0, 1].map(|k| OUTLINE.iter().zip(w).map(|(p, w)| w * p[k]).sum())
}

/// The outline's two halves as one row of seven control points.
fn halves() -> Vec<[f64; 2]> {
    let mid = |a: [f64; 2], b: [f64; 2]| [0, 1].map(|k| 0.5 * (a[k] + b[k]));
    let [a, b, c, d] = OUTLINE;
    let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    vec![a, ab, abc, mid(abc, bcd), bcd, cd, d]
}

/// The wall: the outline whole or in halves, its height from `v = -3` to `1` with the knots
/// `inner` between.
fn wall(split: bool, inner: &[f64]) -> Surface {
    let (row, ku) = if split {
        (
            halves(),
            vec![1.0, 1.0, 1.0, 1.0, 1.5, 1.5, 1.5, 2.0, 2.0, 2.0, 2.0],
        )
    } else {
        (
            OUTLINE.to_vec(),
            vec![1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        )
    };
    let vs: Vec<f64> = [-3.0]
        .into_iter()
        .chain(inner.iter().copied())
        .chain([1.0])
        .collect();
    let kv: Vec<f64> = [-3.0]
        .into_iter()
        .chain(vs.iter().copied())
        .chain([1.0])
        .collect();
    let pts = row
        .iter()
        .flat_map(|r| vs.iter().map(move |v| [r[0], r[1], 14.0 + 4.0 * v]))
        .collect();
    let net = Net::new(row.len(), vs.len(), pts).unwrap();
    let (ku, kv) = (
        KnotVector::new(3, ku).unwrap(),
        KnotVector::new(1, kv).unwrap(),
    );
    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
}

/// The plane `z = 9 + y`, its frame's origin at `y`, facing up or down.
fn plane(y: f64, up: bool) -> Surface {
    let h = if up { 1.0 } else { -1.0 };
    let f = Frame::new(
        Point3::new(20.0, y, 9.0 + y),
        Vec3::new(0.0, -h, h),
        Vec3::new(1.0, 0.0, 0.0),
    );
    Surface::Plane(Plane::new(f.unwrap()))
}

fn ask(
    a: (&Surface, &Extent2d),
    b: (&Surface, &Extent2d),
    sampled: bool,
) -> Result<Traced, SsiError> {
    let res = Resolution::DEFAULT;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let acc = [Accuracy::ZERO; 2];
    if sampled {
        intersect_sampled(
            a.0,
            a.1,
            b.0,
            b.1,
            acc,
            res,
            res.approx(),
            &mut budget,
            &stop,
        )
        .map(|t| t.0)
    } else {
        intersect(
            a.0,
            a.1,
            b.0,
            b.1,
            acc,
            res,
            res.approx(),
            &mut budget,
            &stop,
        )
    }
}

/// What is wrong with `t` as the curve over the outline's `[t0, t1]`, `None` where it is
/// that curve: its branches lie on the plane and the wall, and together cover the outline.
fn wrong(t: &Traced, net: &Surface, first: bool, [t0, t1]: [f64; 2]) -> Option<String> {
    let tol = Resolution::DEFAULT.zone().mm();
    if t.branches.is_empty() {
        return Some("no curve".to_owned());
    }
    let mut us = Vec::new();
    for b in &t.branches {
        let d = b.curve.domain();
        for i in 0..=64 {
            let at = d.min() + d.length() * f64::from(i) / 64.0;
            let p = Point3::from(b.curve.point(at, Approach::Below).unwrap());
            let off = (p.z - 9.0 - p.y).abs() / 2.0_f64.sqrt();
            let q = b.pcurves[usize::from(!first)].point(at);
            let on = net.point(q).distance(p);
            if off > tol || on > tol {
                return Some(format!(
                    "{p:?} is {off:e} off the plane, {on:e} off the wall"
                ));
            }
            us.push(q.x - 1.0);
        }
    }
    us.sort_by(f64::total_cmp);
    let ends = [us[0], us[us.len() - 1]];
    let near = |t: f64, u: f64| {
        let (p, q) = (outline(t), outline(u));
        fmath::hypot(p[0] - q[0], p[1] - q[1]) <= 2.0 * tol
    };
    if !near(t0, ends[0]) || !near(t1, ends[1]) {
        return Some(format!("it runs over {ends:?}"));
    }
    us.windows(2)
        .find(|w| w[1] - w[0] > 0.1)
        .map(|w| format!("a gap at {w:?}"))
}

/// Every ask of one wall over `[u0, u1] x [LOW, top]`: both orders, both modes, the plane's
/// frame in six places and both ways up.
fn all(name: &str, net: &Surface, [u0, u1]: [f64; 2], top: f64) -> Vec<String> {
    let we = Extent2d::from_bounds(u0, LOW, u1, top).unwrap();
    let pe = Extent2d::from_bounds(-40.0, -40.0, 40.0, 40.0).unwrap();
    let over = [(u0 - 1.0).max(0.0), (u1 - 1.0).min(1.0)];
    let mut bad = Vec::new();
    for y in [0.0, 1.7, 2.5, 4.9, 5.0, 7.3] {
        for up in [true, false] {
            let p = plane(y, up);
            for first in [true, false] {
                for sampled in [true, false] {
                    let (a, b) = ((net, &we), (&p, &pe));
                    let got = if first {
                        ask(a, b, sampled)
                    } else {
                        ask(b, a, sampled)
                    };
                    let say = match got {
                        Err(e) => Some(format!("{e:?}")),
                        Ok(t) => wrong(&t, net, first, over),
                    };
                    if let Some(s) = say {
                        bad.push(format!(
                            "{name} y {y} up {up} net first {first} sampled {sampled}: {s}"
                        ));
                    }
                }
            }
        }
    }
    bad
}

#[test]
fn a_curve_from_corner_to_corner_of_a_bowed_side_is_found() {
    let mut bad = Vec::new();
    // The side is the patch's own rim: the curve alone lies in the patch.
    for (split, inner) in [
        (false, &[][..]),
        (true, &[]),
        (false, &[0.0]),
        (true, &[0.0]),
        (true, &[-0.5, 0.0]),
    ] {
        let net = wall(split, inner);
        let foot = net.point(Point2::new(1.5, 0.0)).z;
        assert!((foot - 14.0).abs() < 1e-12, "{foot}");
        let name = format!("split {split} knots {inner:?}");
        bad.extend(all(&format!("{name} to the side"), &net, [1.0, 2.0], 0.0));
        bad.extend(all(&format!("{name} half"), &net, [1.0, 1.5], 0.0));
        // The wall goes on past the side, a knot line there or not.
        bad.extend(all(&format!("{name} past the side"), &net, [1.0, 2.0], 1.0));
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
