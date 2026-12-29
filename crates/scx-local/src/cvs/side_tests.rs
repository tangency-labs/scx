// Written for solidcorex. Apache-2.0.
//! [`side_in`] and [`pcurve_ends`] on a straight pcurve written as a spline (PF11328): the side
//! and the ends a [`Line2`] gives, for a segment exactly on the side, and no other spline.
#![allow(clippy::unwrap_used)]

use super::*;
use scx_nurbs::KnotVector;

const BOX: [[f64; 2]; 2] = [[0.1, 0.7], [-0.3, 2.0]];

/// The spline of degree `p` through the control points `pts`, clamped on `[t0, t1]`.
fn spline(p: usize, pts: &[[f64; 2]], w: Option<Vec<f64>>, [t0, t1]: [f64; 2]) -> UseGeom {
    let mut k = vec![t0; p + 1];
    let inner = pts.len() - p - 1;
    for i in 1..=inner {
        k.push(t0 + (t1 - t0) * i as f64 / (inner + 1) as f64);
    }
    k.extend(vec![t1; p + 1]);
    let c = NurbsCurve::new(KnotVector::new(p, k).unwrap(), pts.to_vec(), w).unwrap();
    UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(c)),
        interval: Extent1d::new(t0, t1).unwrap(),
    }
}

fn segment(a: [f64; 2], b: [f64; 2]) -> UseGeom {
    spline(1, &[a, b], None, [3.0, 5.0])
}

/// Each side of the box, run either way, whole and in part (from a third of it to its end): the
/// side, and the ends bit for bit the segment's own points.
#[test]
fn a_segment_on_a_side_is_that_side_with_its_own_ends() {
    let [[u0, u1], [v0, v1]] = BOX;
    let third = |a: f64, b: f64| a + (b - a) / 3.0;
    for (side, axis, a, b) in [
        (Boundary::UMin, ParamAxis::U, [u0, v0], [u0, v1]),
        (Boundary::UMax, ParamAxis::U, [u1, v0], [u1, v1]),
        (Boundary::VMin, ParamAxis::V, [u0, v0], [u1, v0]),
        (Boundary::VMax, ParamAxis::V, [u0, v1], [u1, v1]),
    ] {
        let along = usize::from(axis == ParamAxis::U);
        let part = [third(a[0], b[0]), third(a[1], b[1])];
        // The coordinate the side fixes is the side's own, not a rounding of the third.
        let part = if along == 1 {
            [a[0], part[1]]
        } else {
            [part[0], a[1]]
        };
        for (from, to) in [(a, b), (b, a), (part, b), (b, part)] {
            let g = segment(from, to);
            assert_eq!(side_in(BOX, &g), Some(side), "{from:?} {to:?}");
            assert_eq!(pcurve_ends(&g, axis), Some([from[along], to[along]]));
        }
    }
}

/// A use of a part of its segment has the ends the line gives there.
#[test]
fn a_part_of_a_segment_ends_where_the_line_does() {
    let UseGeom::Pcurve { curve, .. } = segment([0.1, -0.3], [0.1, 2.0]) else {
        unreachable!()
    };
    let g = UseGeom::Pcurve {
        curve,
        interval: Extent1d::new(3.0, 4.0).unwrap(),
    };
    assert_eq!(side_in(BOX, &g), Some(Boundary::UMin));
    let [a, b] = pcurve_ends(&g, ParamAxis::U).unwrap();
    assert_eq!(a, -0.3);
    assert!((b - 0.85).abs() < 1e-15, "{b}");
}

/// No side: a point one rounding off it at either end, a segment across the box, one point
/// twice, three points on the side, a degree of 2, and two points of weights, even or not.
#[test]
fn no_other_spline_is_a_side() {
    let [[u0, _], [v0, v1]] = BOX;
    for off in [u0.next_up(), u0.next_down()] {
        assert_eq!(side_in(BOX, &segment([u0, v0], [off, v1])), None);
        assert_eq!(side_in(BOX, &segment([off, v0], [u0, v1])), None);
        assert_eq!(side_in(BOX, &segment([off, v0], [off, v1])), None);
    }
    assert_eq!(side_in(BOX, &segment([u0, v0], [0.7, v1])), None);
    assert_eq!(side_in(BOX, &segment([u0, v0], [u0, v0])), None);
    let on = [[u0, v0], [u0, 0.5], [u0, v1]];
    for g in [
        spline(1, &on, None, [0.0, 1.0]),
        spline(1, &[on[0], [0.2, 0.5], on[2]], None, [0.0, 1.0]),
        spline(2, &on, None, [0.0, 1.0]),
        spline(1, &[on[0], on[2]], Some(vec![1.0, 2.0]), [0.0, 1.0]),
        spline(1, &[on[0], on[2]], Some(vec![1.0, 1.0]), [0.0, 1.0]),
    ] {
        assert_eq!(side_in(BOX, &g), None, "{g:?}");
    }
}

/// A rational segment is evaluated from its weighted points over its weights. Its control points
/// on the side, one weight on both, do not put the curve there: `1.7500000000000002 * 2.5 / 2.5`
/// is `1.7500000000000004`. And two weighted points that differ can both divide to the side's
/// coordinate. Neither is the side.
#[test]
fn a_rational_segment_is_no_side_even_under_one_weight() {
    let at = 1.75_f64.next_up();
    let domain = [[at, 3.0], [0.0, 1.0]];
    let g = spline(1, &[[at, 0.0], [at, 1.0]], Some(vec![2.5, 2.5]), [0.0, 1.0]);
    let UseGeom::Pcurve { curve, .. } = &g else {
        unreachable!()
    };
    for t in [0.0, 1.0] {
        assert_eq!(curve.point(t).x, at.next_up());
    }
    assert_eq!(side_in(domain, &g), None);

    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weighted = vec![[2.500_000_000_000_001, 0.0], [2.500_000_000_000_001_3, 2.5]];
    assert_ne!(weighted[0][0], weighted[1][0]);
    let c = NurbsCurve::from_homogeneous(knots, weighted, vec![2.5, 2.5]).unwrap();
    let at = 1.0_f64.next_up().next_up();
    assert_eq!(c.points(), [[at, 0.0], [at, 1.0]]);
    let g = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(c)),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    assert_eq!(side_in([[at, 3.0], [0.0, 1.0]], &g), None);
}
