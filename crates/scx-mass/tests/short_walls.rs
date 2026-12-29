// Written for solidcorex. Apache-2.0.
//! PF11244 (issue #2217): a volume over a net with a wall between two knots a few floats apart
//! states an error that holds the exact volume.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document};
use scx_curve::Curve2;
use scx_mass::{MassDefect, MassError, RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};
use std::sync::Arc;

/// A box `[0.3, 0.9] x [0, 1] x [0, 1]` of 0.6 with a tent on its top: it rises over 0.225 along
/// `x` to the height 0.5, 0.4 wide, and ends in a wall.
const EXACT: f64 = 0.6 + 0.5 * 0.225 / 2.0 * 0.2;

const TURN: [[f64; 3]; 3] = [[2.0, -1.0, 2.0], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]];

/// Turned, so that no face is along an axis.
fn place([x, y, z]: [f64; 3]) -> Point3 {
    let at = |i: usize| (TURN[0][i] * x + TURN[1][i] * y + TURN[2][i] * z) / 3.0;
    Point3::new(at(0), at(1), at(2))
}

fn back(p: Point3) -> [f64; 3] {
    TURN.map(|a| (a[0] * p.x + a[1] * p.y + a[2] * p.z) / 3.0)
}

fn knots(k: &[f64]) -> KnotVector {
    KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat()).unwrap()
}

/// The box whose top is a net closed along `x`, with the period 1: the wall stands over the knots
/// 0.625 and 0.625 + `gap`, on the copy `copy`. `x` runs along `u`, or along `v` where `turned`.
fn walled(gap: f64, copy: f64, turned: bool) -> Brep {
    walled_at(gap, copy, turned, [0.3, 0.6, 0.4, 0.95], 0.0)
}

/// [`walled`] with the box from `x[0]`, `x[1]` long, the tent's foot at `x[2]` and the net's last
/// line at `x[3]`, and the parameter along `x` moved by `base`, its knots and trims alike.
fn walled_at(gap: f64, copy: f64, turned: bool, x: [f64; 4], base: f64) -> Brep {
    let [start, long, foot, last] = x;
    let doc = Document::default();
    let v = |p| place(p) - Point3::ORIGIN;
    let map = Affine::from_axes(
        v([long, 0.0, 0.0]),
        v([0.0, 1.0, 0.0]),
        v([0.0, 0.0, 1.0]),
        place([start, 0.0, 0.0]),
    );
    let draft = || {
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        d.transform(&map, &Document::default()).unwrap();
        d
    };
    let (mut d, b) = (draft(), draft().finish(&doc).unwrap().0);
    for f in b.faces() {
        let Surface::Plane(plane) = f.surface() else {
            panic!("a block's face is a plane")
        };
        let at = |u, v| plane.point(Point2::new(u, v));
        let (du, dv) = (at(1.0, 0.0) - at(0.0, 0.0), at(0.0, 1.0) - at(0.0, 0.0));
        let n = back(Point3::ORIGIN + du.cross(dv));
        if n[2].abs() < 0.5 || back(at(0.0, 0.0))[2] < 0.5 {
            continue;
        }
        // `y` runs so that the net's normal is the plane's.
        let q = n[2].signum() * if turned { -1.0 } else { 1.0 };
        let rows = [
            (0.0, 0.0, 0.0),
            (0.25, 0.25, 0.0),
            (foot, foot, 0.0),
            (0.625, 0.625, 0.5),
            (0.625 + gap, 0.625, 0.0),
            (last, last, 0.0),
            (1.0, 0.0, 0.0),
        ];
        let mut cols = [(0.0, 0.0), (0.3, 0.0), (0.5, 1.0), (0.7, 0.0), (1.0, 0.0)];
        if q < 0.0 {
            cols.reverse();
        }
        let point = |i: usize, j: usize| {
            let ((_, x, h), (y, s)) = (rows[i], cols[j]);
            let p = place([x, y, 1.0 + h * s]);
            [p.x, p.y, p.z]
        };
        let along = knots(&rows.map(|r| base + r.0));
        let across = knots(&cols.map(|c| q * c.0));
        let (net, axis) = if turned {
            let points = (0..5).flat_map(|j| (0..7).map(move |i| (i, j)));
            let points = points.map(|(i, j)| point(i, j)).collect();
            let net = Net::new(5, 7, points).unwrap();
            (NurbsSurface::new(across, along, net, None), ParamAxis::V)
        } else {
            let points = (0..7).flat_map(|i| (0..5).map(move |j| (i, j)));
            let points = points.map(|(i, j)| point(i, j)).collect();
            let net = Net::new(7, 5, points).unwrap();
            (NurbsSurface::new(along, across, net, None), ParamAxis::U)
        };
        let r = d.face_mut(f.id()).unwrap();
        r.surface = Surface::Nurbs(Arc::new(net.unwrap().with_period(axis).unwrap()));
        for (lp, rl) in f.loops().zip(&mut r.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!("a block's edge is a curve")
                };
                let t = [interval.min(), interval.max()];
                let ends = t.map(|t| {
                    let [x, y, _] = back(curve.point(t));
                    let [x, y] = [base + (x + copy), q * y];
                    if turned { [y, x] } else { [x, y] }
                });
                let trim = NurbsCurve::new(knots(&t), ends.to_vec(), None).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(trim)),
                    interval: Extent1d::new(t[0], t[1]).unwrap(),
                };
            }
        }
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The knots 1 to `2^34` floats apart, on the net's own copy and on others, along `u` and along
/// `v`: the stated error holds the exact volume, or none is given. On the net's own copy with one
/// float it was 0.580231 with an error of 1.5e-8. Where the span has many floats the error stays
/// small.
#[test]
fn a_wall_over_two_neighbouring_knots_is_in_the_volume_s_error() {
    let mut refused = 0;
    for turned in [false, true] {
        for copy in [0.0, 1.0, -3.0, 100.0] {
            for floats in [0, 1, 2, 4, 6, 8, 9, 10, 14, 20, 26, 30, 34] {
                let gap = (1_u64 << floats) as f64 * 0.5 * f64::EPSILON;
                let v = volume(
                    &walled(gap, copy, turned),
                    RelAccuracy::new(1e-6).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let v = match v {
                    Ok(v) => v,
                    Err(MassError::Defect(MassDefect::StepControl { .. })) => {
                        refused += 1;
                        continue;
                    }
                    Err(e) => panic!("2^{floats} copy {copy} turned {turned}: {e:?}"),
                };
                let off = (v.value - EXACT).abs();
                assert!(
                    off <= v.error + 1e-15,
                    "2^{floats} copy {copy} turned {turned}: {v:?} is {off} off"
                );
                if floats >= 30 {
                    assert!(
                        v.error < 1e-5,
                        "2^{floats} copy {copy} turned {turned}: {v:?}"
                    );
                }
            }
        }
    }
    assert!(refused <= 3, "{refused}");
}

/// The same box with its parameters moved by `2^33` either way, all its places along `x` dyadic: the
/// wall stands over one spacing of the floats there, `2^-19`, which is more than a millionth of the
/// net's whole range. No node is inside it, and the error holds the exact volume, or none is given.
#[test]
fn a_wall_over_one_spacing_far_from_zero_is_in_the_volume_s_error() {
    let (x, far) = ([0.3125, 0.5625, 0.375, 0.9375], 8_589_934_592.0_f64);
    let exact = 0.5625 + 0.5 * 0.25 / 2.0 * 0.2;
    let gap = 1.0 / 524_288.0;
    assert_eq!((far + 0.625).next_up(), far + (0.625 + gap));
    let mut told = 0;
    for turned in [false, true] {
        for base in [far, -far - 1.0] {
            for wide in [1.0, 2.0, 4.0] {
                let v = volume(
                    &walled_at(wide * gap, 0.0, turned, x, base),
                    RelAccuracy::new(1e-6).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                match v {
                    Ok(v) => {
                        told += 1;
                        assert!(
                            (v.value - exact).abs() <= v.error,
                            "{base} {turned} {wide}: {v:?}"
                        );
                    }
                    Err(MassError::Defect(MassDefect::StepControl { .. })) => {}
                    Err(e) => panic!("{base} {turned} {wide}: {e:?}"),
                }
            }
        }
    }
    assert!(told > 0);
}

/// The same net far out with the trims near zero, a whole number of periods away: the trims' copy has
/// many floats over the wall, the net's own none, and the net is read at its own. Over one spacing the
/// whole wall, 0.1, is in the error; the volume is within its error, or refused by name.
#[test]
fn a_wall_over_one_spacing_of_a_far_net_is_in_the_error_of_a_face_near_zero() {
    let (x, far) = ([0.3125, 0.5625, 0.375, 0.9375], 8_589_934_592.0_f64);
    let mut told = 0;
    for turned in [false, true] {
        for base in [far, -far - 1.0] {
            for wide in [1.0, 2.0, 4.0] {
                let v = volume(
                    &walled_at(wide / 524_288.0, -base, turned, x, base),
                    RelAccuracy::new(1e-6).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                match v {
                    Ok(v) => {
                        told += 1;
                        assert!(
                            (v.value - 0.575).abs() <= v.error && (wide > 1.0 || v.error > 0.1),
                            "{base} {turned} {wide}: {v:?}"
                        );
                    }
                    Err(MassError::Defect(MassDefect::StepControl { .. })) => {}
                    Err(e) => panic!("{base} {turned} {wide}: {e:?}"),
                }
            }
        }
    }
    assert!(told > 0);
}
