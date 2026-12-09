// Written for solidcorex. Apache-2.0.
//! A plane whose crossing with a net touches a knot line at a knot (row PF2456): the
//! crossing `u = v^2` of the net `(u - v^2, v, u + v)` with the plane `x = 0` touches the
//! net's knot line `u = 0` at its knot `v = 0`, so the two pieces before that line each
//! hold only the corner (an arc of no length, both ends the one point) and the crossing
//! passes the corner from the piece below it to the piece above. As the extended rebuild's
//! ring of a NURBS round meets the ring of an end wall where the round's rim reaches the
//! wall (the PF1955 spline prism, r4 with three r1 rounds, shelled by 2).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::super::field;
use super::super::{Survey, intersect};
use super::frame;

/// The net `(u - v^2, v, u + v)` over `[-1, 1]^2`, biquadratic, the knot `0` inserted
/// `times` times in each direction.
fn net(times: usize) -> Surface {
    let kv = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    // Bezier coefficients over [-1, 1]: of u (and v): -1, 0, 1; of v^2: 1, -1, 1.
    let (lin, sq) = ([-1.0, 0.0, 1.0], [1.0, -1.0, 1.0]);
    let mut pts = Vec::new();
    for u in lin {
        for (v, v2) in lin.iter().zip(sq) {
            pts.push([u - v2, *v, u + v]);
        }
    }
    let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    let n = n.insert_knot(ParamAxis::U, 0.0, times).unwrap();
    let n = n.insert_knot(ParamAxis::V, 0.0, times).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The crossing touching a knot line at a knot is one branch from rim to rim through the
/// corner, on both surfaces, `u = v^2` on the net, with the knots simple and doubled (the
/// round's net's are) and in both orders. The field path answers it itself: it refused
/// `Unresolved` at the corner, the grazed piece's port there linked to both pieces beyond
/// the line; the march from the survey's seeds then traced this net, but not the round's.
#[test]
fn a_crossing_touching_a_knot_line_at_a_knot_passes_the_corner() {
    let a = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let ae = Extent2d::from_bounds(-4.0, -4.0, 4.0, 4.0).unwrap();
    let be = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let acc = [Accuracy::new(Length::from_mm(0.0)).unwrap(); 2];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for times in [1, 2] {
        let b = net(times);
        for flip in [false, true] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (s, se, o, oe) = if flip {
                (&b, &be, &a, &ae)
            } else {
                (&a, &ae, &b, &be)
            };
            let t = intersect(
                s,
                se,
                o,
                oe,
                acc,
                res,
                Length::from_mm(5e-6),
                &mut budget,
                &stop,
            )
            .unwrap_or_else(|e| panic!("{times} {flip}: {e:?}"));
            assert_eq!(t.branches.len(), 1, "{times} {flip}");
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{times} {flip}");
            let survey = Survey::new(s, se, o, oe, acc, res, &mut budget, &stop).unwrap();
            let found = survey.candidates();
            let f = field::trace(
                found,
                [s, o],
                [se, oe],
                found.floor(),
                5e-6,
                &mut budget,
                &stop,
            )
            .unwrap_or_else(|e| panic!("{times} {flip}: the field path: {e:?}"));
            assert!(f.is_some_and(|f| f.branches.len() == 1), "{times} {flip}");
            let br = &t.branches[0];
            let d = br.curve.domain();
            let mut least = f64::INFINITY;
            for i in 0..=400 {
                let s = d.min() + (d.max() - d.min()) * f64::from(i) / 400.0;
                let p = br.curve.point(s, Approach::Above).unwrap();
                // On the plane, and on the net where u = v^2: x = 0, z = y^2 + y.
                assert!(p[0].abs() <= 1e-5, "{times} {flip}: {p:?} off the plane");
                assert!(
                    (p[2] - p[1] * p[1] - p[1]).abs() <= 1e-5,
                    "{times} {flip}: {p:?} off the crossing"
                );
                least = least.min(p[1].abs() + p[2].abs());
            }
            // It passes the corner (the origin), and runs from v = -1 to v = 1.
            assert!(least <= 1e-2, "{times} {flip}: {least}");
            let ends = [d.min(), d.max()].map(|s| br.curve.point(s, Approach::Above).unwrap()[1]);
            assert!(
                (ends[0].min(ends[1]) + 1.0).abs() <= 1e-9
                    && (ends[0].max(ends[1]) - 1.0).abs() <= 1e-9,
                "{times} {flip}: {ends:?}"
            );
        }
    }
}
