// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a truncated spike's top beside a part that is clear of the tip its walls
//! close to (row `PF8309`): whether it closes turns on the tip itself, not on a box round it,
//! so not on how the spike stands either. Every volume is the parts' own, in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

use crate::common;

use common::{class, doc, with_cx};
use core::f64::consts::{PI, TAU};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Scratch;
use scx_brep::{Brep, EdgeShape, FaceId, UseGeom};
use scx_check::Class;
use scx_local::{LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use std::sync::Arc;

fn polyhedron(points: &[Point3], faces: &[Vec<usize>]) -> Brep {
    with_cx(|cx| scx_make::polyhedron(points, faces, cx))
        .unwrap()
        .body
}

/// The ring `low` at height `z[0]` and `high` at `z[1]`, joined by flat walls.
fn drum(low: &[[f64; 2]], high: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let n = low.len();
    let at = |ring: &[[f64; 2]], z: f64| -> Vec<Point3> {
        ring.iter().map(|&[x, y]| Point3::new(x, y, z)).collect()
    };
    let points = [at(low, z[0]), at(high, z[1])].concat();
    let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    faces.extend((0..n).map(|k| vec![k, (k + 1) % n, (k + 1) % n + n, k + n]));
    polyhedron(&points, &faces)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let ring = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    drum(&ring, &ring, [lo[2], hi[2]])
}

/// The spike of `n` walls on a plate, 5 from the axis at the foot and meeting 10 up, cut off
/// at 6, its first corner `turn` round from x; and beside it a post with the arm `lo` to `hi`.
/// The body, the spike's top and the volume with the spike whole.
fn beside(n: usize, turn: f64, lo: [f64; 3], hi: [f64; 3]) -> (Brep, FaceId, f64) {
    let ring = |part: f64| -> Vec<[f64; 2]> {
        let r = 5.0 * part / fmath::cos(PI / n as f64);
        (0..n)
            .map(|k| {
                let (s, c) = fmath::sin_cos(turn + TAU * k as f64 / n as f64);
                [r * c, r * s]
            })
            .collect()
    };
    let union = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let spike = drum(&ring(1.0), &ring(0.4), [0.0, 6.0]);
    let b = union(&cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]), &spike);
    let b = union(&b, &cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]));
    let b = union(&b, &cuboid(lo, hi));
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 6.0).abs() < 1e-9))
        .unwrap()
        .id();
    let whole = n as f64 * fmath::tan(PI / n as f64) * 250.0 / 3.0;
    let arm: f64 = lo.iter().zip(hi).map(|(l, h)| h - l).product();
    (b, top, whole + 28_800.0 + 2_000.0 + arm)
}

fn closes(what: &str, (b, top, want): (Brep, FaceId, f64)) {
    let done = match with_cx(|cx| delete_faces(&b, &[top], cx)) {
        Ok(d) => d.body,
        Err(e) => panic!("{what}: {e:?}"),
    };
    let got = volume(
        &done,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
    assert_eq!(class(&done), Class::Solid, "{what}");
    assert_eq!(done.faces().len() + 1, b.faces().len(), "{what}");
}

/// An arm over the point, its side 5 from the axis. The top reaches 4 from the axis, but the
/// box round the tip, held square to a wall, has corners 5.3 out.
#[test]
fn a_top_under_an_arm_clear_of_the_point_closes_to_it() {
    for n in [3, 4, 5] {
        for degrees in [0.0_f64, 10.0, 30.0, 45.0, 75.0] {
            for under in [10.001, 11.0, 15.0] {
                let arm = ([-5.0, -5.0, under], [12.0, 5.0, under + 4.0]);
                closes(
                    &format!("{n} {degrees} {under}"),
                    beside(n, degrees.to_radians(), arm.0, arm.1),
                );
            }
        }
    }
}

/// An arm beside the tip, from under the point to over it: 0.01 off the top's corner it is
/// clear, and where it stands in the tip, though not in the top, nothing closes.
#[test]
fn an_arm_beside_the_tip_stops_it_only_where_it_stands_in_it() {
    // the top's corner farthest along y
    let corner = 4.0 * fmath::sin(PI / 3.0);
    let arm = |from: f64, under: f64| ([-5.0, from, under], [12.0, from + 5.0, 12.0]);
    let (lo, hi) = arm(corner + 0.01, 7.0);
    closes("beside", beside(3, 0.0, lo, hi));
    for (from, under) in [(2.0, 7.0), (0.0, 9.0), (-5.0, 8.0), (-5.0, 9.99)] {
        let (lo, hi) = arm(from, under);
        let (b, top, _) = beside(3, 0.0, lo, hi);
        let refused = with_cx(|cx| delete_faces(&b, &[top], cx)).err();
        assert!(
            matches!(
                refused,
                Some(LocalError::Refused(_) | LocalError::Unsupported(_))
            ),
            "{from} {under}: {refused:?}"
        );
    }
}

/// A block 10 wide from the origin, its corner there cut off 3 along each edge (`runs` 3), or
/// its edge along y cut so (4). With `kept`, the upright edge over the cut is taken off too, by
/// a plane from the cut's corner J at (0, 0, 3) to 1.4 along x and y at the top: that plane is
/// met at J alone, and the closure keeps J. The body, the cut's face, and the volume closed.
fn cut_corner(runs: usize, kept: bool) -> (Brep, FaceId, f64) {
    let solid = |points: &[[f64; 3]], faces: &[Vec<usize>]| {
        let points: Vec<_> = points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        polyhedron(&points, faces)
    };
    let four = [vec![0, 2, 1], vec![0, 1, 3], vec![1, 2, 3], vec![0, 3, 2]];
    let less = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let block = cuboid([0.0; 3], [10.0; 3]);
    let tool = if runs == 3 {
        solid(
            &[[0.0; 3], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]],
            &four,
        )
    } else {
        solid(
            &[
                [0.0; 3],
                [3.0, 0.0, 0.0],
                [0.0, 0.0, 3.0],
                [0.0, 10.0, 0.0],
                [3.0, 10.0, 0.0],
                [0.0, 10.0, 3.0],
            ],
            &[
                vec![0, 1, 2],
                vec![3, 5, 4],
                vec![0, 3, 4, 1],
                vec![1, 4, 5, 2],
                vec![2, 5, 3, 0],
            ],
        )
    };
    let mut b = less(&block, &tool);
    let mut want = 1000.0;
    if kept {
        let wedge = [
            [0.0, 0.0, 10.0],
            [0.0, 1.4, 10.0],
            [1.4, 0.0, 10.0],
            [0.0, 0.0, 3.0],
        ];
        b = less(&b, &solid(&wedge, &four));
        want -= 1.4 * 1.4 / 2.0 * 7.0 / 3.0;
    }
    let cut = b
        .faces()
        .find(|f| {
            f.uses().count() == runs
                && f.uses().all(|u| {
                    let p = u.start().point();
                    let y = if runs == 3 { p.y } else { 0.0 };
                    (p.x + y + p.z - 3.0).abs() < 1e-9
                })
        })
        .unwrap()
        .id();
    (b, cut, want)
}

/// The corner J of [`cut_corner`] may stand off the ends of its edges by the reach it states:
/// here 10 zones up, the cut's own edges ending where they did. The closure starts from J where
/// it is kept, and otherwise from the end of the upright edge, which ends at J. A wide block laid
/// over the corner, 5 zones over the cut's edges, is clear of the closure with J on their ends
/// and is met by it with J up.
#[test]
fn a_corner_off_its_edges_ends_is_in_what_the_closure_reaches() {
    let zone = doc().resolution().zone().mm();
    let lid = cuboid([-20.0, -20.0, 3.0 + 5.0 * zone], [20.0, 20.0, 20.0]);
    for (runs, kept) in [(3, false), (4, false), (3, true), (4, true)] {
        let what = format!("{runs} {kept}");
        let (b, cut, want) = cut_corner(runs, kept);
        closes(&what, (b.clone(), cut, want));
        let j = b
            .vertices()
            .find(|v| v.point().distance(Point3::new(0.0, 0.0, 3.0)) < 1e-9)
            .unwrap();
        let mut d = b.edit();
        let r = d.vertex_mut(j.id()).unwrap();
        r.point = Point3::new(0.0, 0.0, 3.0 + 10.0 * zone);
        r.accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(11.0 * zone)).unwrap(),
            basis: Basis::Stated,
        }));
        if !kept {
            let upright = j.edges().find(|e| e.fins().all(|x| x.face != cut)).unwrap();
            let beside: Vec<_> = upright.fins().map(|x| x.face).collect();
            let EdgeShape::Curve { curve, interval } = &mut d.edge_mut(upright.id()).unwrap().shape
            else {
                unreachable!()
            };
            let (lo, hi) = (interval.min(), interval.max());
            let rise = (curve.point(hi).z - curve.point(lo).z) / (hi - lo);
            let (up, by) = (rise > 0.0, 10.0 * zone / rise.abs());
            let (lo, hi) = if up { (lo + by, hi) } else { (lo, hi - by) };
            *interval = Extent1d::new(lo, hi).unwrap();
            // on a plane a pcurve runs with its edge
            let short = *interval;
            for f in beside {
                let loops = &mut d.face_mut(f).unwrap().loops;
                for u in loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    if let UseGeom::Pcurve { interval, .. } = &mut u.geom
                        && u.edge == upright.id()
                    {
                        *interval = short;
                    }
                }
            }
        }
        let up = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
        let under = |b: &Brep| {
            let both = with_cx(|cx| scx_stitch::gather(&[b, &lid], cx))
                .unwrap()
                .body;
            with_cx(|cx| delete_faces(&both, &[cut], cx)).map(|d| d.body.faces().len())
        };
        // the lid's six faces, and the corner's without the cut
        assert_eq!(under(&b).unwrap(), b.faces().len() + 5, "{what}");
        let met = under(&up);
        assert!(
            matches!(
                met,
                Err(LocalError::Refused(_) | LocalError::Unsupported(_))
            ),
            "{what}: {met:?}"
        );
    }
}
