// Written for solidcorex. Apache-2.0.
//! A bend's two sides past its axis (PF2641): the arch `(0, 0), (8, 12), (22, 12), (30, 0)`
//! in the plane `z = 20`, cut at its apex `(15, 9)` by the axis through `(15, 0, 20)` along
//! `y`, each half turned a quarter about it, the near half up and the far half down. The two
//! walls stand in half-planes a quarter turn apart either way and share only the apex, the
//! pole of both: exactly one tangent point there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::Curve;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::*;

type P = [f64; 3];

fn lerp(a: P, b: P, t: f64) -> P {
    [0, 1, 2].map(|i| a[i] + (b[i] - a[i]) * t)
}

/// The arch's cubic over `[t0, t1]` in the plane `z = 20`, by de Casteljau (exact at these
/// dyadic splits).
fn arch(t0: f64, t1: f64) -> NurbsCurve<3> {
    let whole = [
        [0.0, 0.0, 20.0],
        [8.0, 12.0, 20.0],
        [22.0, 12.0, 20.0],
        [30.0, 0.0, 20.0],
    ];
    let split = |c: [P; 4], t: f64| {
        let [a, b, d, e] = c;
        let (ab, bd, de) = (lerp(a, b, t), lerp(b, d, t), lerp(d, e, t));
        let (abd, bde) = (lerp(ab, bd, t), lerp(bd, de, t));
        let m = lerp(abd, bde, t);
        ([a, ab, abd, m], [m, bde, de, e])
    };
    let (_, rest) = split(whole, t0);
    let (piece, _) = split(rest, (t1 - t0) / (1.0 - t0));
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        piece.to_vec(),
        None,
    )
    .unwrap()
}

/// `g` turned about the line through `(15, 0, 20)` along `axis`, over `u` and its whole range.
fn turned(g: NurbsCurve<3>, axis: Vec3, u: [f64; 2]) -> (Procedural, Extent2d) {
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(g)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(15.0, 0.0, 20.0),
        axis,
    )
    .unwrap();
    let e = Extent2d::from_bounds(u[0], 0.0, u[1], 1.0).unwrap();
    (Procedural::new(Definition::Revolution(r)).unwrap(), e)
}

const TOL: f64 = 1e-5;

#[test]
fn the_two_sides_of_a_bend_past_its_axis_touch_only_at_the_apex() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    // The far half the other way: a quarter right-handed about `y`, or the same quarter
    // about `-y` read from its end.
    for (axis, u) in [
        (Vec3::Y, [0.0, FRAC_PI_2]),
        (Vec3::Y * -1.0, [1.5 * PI, TAU]),
    ] {
        let (far, fe) = turned(arch(0.5, 1.0), axis, u);
        for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
            let Some(Intersection::Pieces { curves, points }) = apart(x, xe, y, ye, TOL) else {
                panic!("not solved")
            };
            assert!(curves.is_empty(), "{curves:?}");
            assert_eq!(points.len(), 1, "{points:?}");
            assert!(points[0].point.distance(Point3::new(15.0, 9.0, 20.0)) <= 1e-12);
            assert_eq!(points[0].contact, Contact::Tangent);
        }
    }
}

#[test]
fn a_far_side_that_keeps_off_the_axis_is_apart() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.75, 1.0), Vec3::Y, [0.0, FRAC_PI_2]);
    assert_eq!(apart(&near, &ne, &far, &fe, TOL), Some(Intersection::Empty));
}

#[test]
fn turns_that_overlap_round_the_axis_are_not_taken() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.5, 1.0), Vec3::Y, [0.0, 3.5]);
    assert_eq!(apart(&near, &ne, &far, &fe, TOL), None);
}

#[test]
fn revolutions_on_two_axes_are_not_taken() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.5, 1.0), Vec3::new(0.0, 1.0, 1e-3), [0.0, FRAC_PI_2]);
    assert_eq!(apart(&near, &ne, &far, &fe, TOL), None);
}

/// `g` moved by `d`.
fn moved(g: &NurbsCurve<3>, d: [f64; 3]) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(3, g.knots().to_vec()).unwrap(),
        g.points()
            .iter()
            .map(|p| [0, 1, 2].map(|i| p[i] + d[i]))
            .collect(),
        None,
    )
    .unwrap()
}

#[test]
fn sides_reaching_the_axis_at_two_heights_are_apart() {
    // The far half moved 1 along the axis: both poles on the axis, a unit apart.
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(
        moved(&arch(0.5, 1.0), [0.0, 1.0, 0.0]),
        Vec3::Y,
        [0.0, FRAC_PI_2],
    );
    for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
        assert_eq!(apart(x, xe, y, ye, TOL), Some(Intersection::Empty));
    }
}

#[test]
fn a_side_that_comes_within_reach_of_the_axis_without_a_pole_is_not_taken() {
    // The far half moved half the tolerance off the axis at the apex's height: within `r0` of
    // the near pole, but no pole of its own, so no touch is claimed.
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(
        moved(&arch(0.5, 1.0), [0.5 * TOL, 0.0, 0.0]),
        Vec3::Y,
        [0.0, FRAC_PI_2],
    );
    assert_eq!(apart(&near, &ne, &far, &fe, TOL), None);
}
