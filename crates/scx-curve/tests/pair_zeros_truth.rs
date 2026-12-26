// Written for solidcorex. Apache-2.0.
//! The pairs of points of two curves where two equations hold (research 88, curve port
//! slices 12 and 13): common normals, points at a distance, directed pairs, against closed
//! forms. The pin has no unit tests of `global_curve_solve`'s `Normalize`, `AtDistance` or
//! directed operations; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line, PairEquations, PairZero, PropertyError, Seen};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: f64 = 1e-9;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn circle(r: f64) -> Curve {
    circle_at(p(0.0, 0.0, 0.0), r)
}

fn circle_at(c: Point3, r: f64) -> Curve {
    let xy = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

fn zeros(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d, e: PairEquations) -> Vec<PairZero> {
    a.pair_zeros(ia, b, ib, e, TOL, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
}

fn normals(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d) -> Vec<PairZero> {
    zeros(a, ia, b, ib, PairEquations::Normal(Seen::Whole))
}

/// The gap at a proved answer is square to both curves.
fn square_to_both(a: &Curve, b: &Curve, n: &PairZero) {
    let ja = a.jet::<1>(n.at[0], scx_nurbs::Approach::Above);
    let jb = b.jet::<1>(n.at[1], scx_nurbs::Approach::Above);
    let w = ja.point - jb.point;
    let scale = 1.0 + w.length();
    assert!(
        w.dot(ja.d[0]).abs() <= 1e-9 * scale * ja.d[0].length(),
        "{n:?}"
    );
    assert!(
        w.dot(jb.d[0]).abs() <= 1e-9 * scale * jb.d[0].length(),
        "{n:?}"
    );
}

#[test]
fn skew_segments_have_one_common_normal() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, -1.0, 3.0), p(2.0, 1.0, 3.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!(
        (r[0].at[0] - 0.5).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12,
        "{r:?}"
    );
}

#[test]
fn crossing_segments_are_normal_where_they_cross() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(0.25, -1.0, 0.0), p(0.25, 1.0, 0.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!((r[0].at[0] - 0.625).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

#[test]
fn a_circle_and_a_line_beside_it_have_two() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 3.0, 0.0), p(2.0, 3.0, 0.0));
    let r = normals(&c, ext(0.0, TAU), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    for n in &r {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[1] - 0.5).abs() < 1e-12, "{n:?}");
    }
    assert!((r[0].at[0] - FRAC_PI_2).abs() < 1e-12);
    assert!((r[1].at[0] - 3.0 * FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn a_cubic_and_a_line() {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(n));
    // a line along x above the cubic: the normals are at the cubic's two flat points
    // (y' = 0), each straight above
    let l = segment(p(-1.0, 2.0, 0.0), p(4.0, 2.0, 0.0));
    let r = normals(&c, ext(0.0, 1.0), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    // y(s) = 3s(1-s)(1-2s): y' = 3 - 18s + 18s² = 0 at s = (3 ± √3) / 6
    let roots = [(3.0 - 3f64.sqrt()) / 6.0, (3.0 + 3f64.sqrt()) / 6.0];
    for (n, s) in r.iter().zip(roots) {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[0] - s).abs() < 1e-9, "{n:?}");
    }
}

/// A line of answers is a stretch: concentric circles in one plane are square to every
/// gap along a ray, `t = s` and `t = s ± π`.
#[test]
fn concentric_circles_are_stretches() {
    let (a, b) = (circle(1.0), circle(3.0));
    let tol = 1e-3;
    let mut budget = Budget::new(1 << 20);
    let r = a
        .pair_zeros(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            PairEquations::Normal(Seen::Whole),
            tol,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 3, "{r:?}");
    let mut r = r;
    r.sort_by(|p, q| {
        let key = |z: &PairZero| [z.at[0].round(), z.at[1].round()];
        key(p)[0]
            .total_cmp(&key(q)[0])
            .then(key(p)[1].total_cmp(&key(q)[1]))
    });
    let want = [
        [[0.0, 0.0], [TAU, TAU]],
        [[0.0, PI], [PI, TAU]],
        [[PI, 0.0], [TAU, PI]],
    ];
    for (z, [from, to]) in r.iter().zip(want) {
        let end = z.to.unwrap();
        assert!(z.proved, "{z:?}");
        for (got, want) in [(z.at, from), (end, to)] {
            assert!(
                (got[0] - want[0]).abs() < 1e-3 && (got[1] - want[1]).abs() < 1e-3,
                "{z:?}"
            );
        }
    }
}

/// At a fine tolerance the stretches are proved in pieces about `∛tol` long (to second
/// order along the line of answers), within a budget the first-order bound (pieces about
/// `√tol` long, 668,310 halvings) ran far past.
#[test]
fn concentric_circles_are_stretches_at_a_fine_tolerance() {
    let (a, b) = (circle(1.0), circle(3.0));
    let mut budget = Budget::new(100_000);
    let r = a
        .pair_zeros(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            PairEquations::Normal(Seen::Whole),
            1e-6,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 3, "{r:?}");
    assert!(r.iter().all(|z| z.proved && z.to.is_some()), "{r:?}");
}

/// Parallel segments overlapping: one stretch, proved in one piece.
#[test]
fn parallel_segments_are_a_stretch() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, 3.0, 0.0), p(6.0, 3.0, 0.0));
    let mut budget = Budget::new(1 << 20);
    let r = a
        .pair_zeros(
            ext(0.0, 1.0),
            &b,
            ext(0.0, 1.0),
            PairEquations::Normal(Seen::Whole),
            TOL,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 1, "{r:?}");
    let z = r[0];
    // s from 0.5 to 1 against t from 0 to 0.5: x from 2 to 4
    let end = z.to.unwrap();
    assert!(
        (z.at[0] - 0.5).abs() < 1e-6 && z.at[1].abs() < 1e-6,
        "{z:?}"
    );
    assert!(
        (end[0] - 1.0).abs() < 1e-6 && (end[1] - 0.5).abs() < 1e-6,
        "{z:?}"
    );
}

#[test]
fn points_of_a_circle_at_a_distance_from_a_line() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 3.0, 0.0), p(2.0, 3.0, 0.0));
    // 2.5 below the line: y = 0.5 on the circle
    let r = zeros(
        &c,
        ext(0.0, TAU),
        &l,
        ext(0.0, 1.0),
        PairEquations::AtDistance(2.5),
    );
    assert_eq!(r.len(), 2, "{r:?}");
    for (n, angle) in r.iter().zip([PI / 6.0, 5.0 * PI / 6.0]) {
        assert!(n.proved, "{n:?}");
        assert!((n.at[0] - angle).abs() < 1e-12, "{n:?}");
        let gap = c.point(n.at[0]) - l.point(n.at[1]);
        assert!(
            (gap.length() - 2.5).abs() < 1e-12 && gap.x.abs() < 1e-12,
            "{n:?}"
        );
    }
}

#[test]
fn directed_pairs_of_a_line_and_a_circle() {
    // tangents parallel seen along z, gap along y: the circle's top and bottom, straight
    // above the line's point
    let l = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let c = circle_at(p(2.0, 3.0, 0.0), 1.0);
    let e = PairEquations::Directed {
        normal: Vec3::new(0.0, 0.0, 1.0),
        along: Vec3::new(0.0, 1.0, 0.0),
    };
    let r = zeros(&l, ext(0.0, 1.0), &c, ext(0.0, TAU), e);
    assert_eq!(r.len(), 2, "{r:?}");
    let mut angles: Vec<f64> = r.iter().map(|n| n.at[1]).collect();
    angles.sort_by(f64::total_cmp);
    for n in &r {
        assert!(n.proved && (n.at[0] - 0.5).abs() < 1e-12, "{n:?}");
    }
    assert!((angles[0] - FRAC_PI_2).abs() < 1e-12 && (angles[1] - 3.0 * FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn projected_common_normals_of_skew_segments() {
    // seen along z the segments cross: the shadows' crossing is the one answer
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 5.0));
    let r = zeros(
        &a,
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        PairEquations::Normal(Seen::Along(Vec3::new(0.0, 0.0, 2.0))),
    );
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved && (r[0].at[0] - 0.25).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

fn at(c: &Curve, t: f64) -> Point3 {
    c.jet::<1>(t, scx_nurbs::Approach::Above).point
}

/// Each answer's pair of points, in the plane `z = 0`, matched once against `want`.
fn pairs_are(a: &Curve, b: &Curve, r: &[PairZero], want: &[[(f64, f64); 2]]) {
    assert_eq!(r.len(), want.len(), "{r:?}");
    let mut left: Vec<[(f64, f64); 2]> = want.to_vec();
    for n in r {
        assert!(n.proved && n.to.is_none(), "{n:?}");
        let (pa, pb) = (at(a, n.at[0]), at(b, n.at[1]));
        let i = left
            .iter()
            .position(|w| {
                (pa.x - w[0].0).abs() < 1e-9
                    && (pa.y - w[0].1).abs() < 1e-9
                    && (pb.x - w[1].0).abs() < 1e-9
                    && (pb.y - w[1].1).abs() < 1e-9
            })
            .unwrap_or_else(|| panic!("unexpected {n:?}: {pa:?} {pb:?}"));
        left.swap_remove(i);
    }
}

#[test]
fn common_tangents_of_two_circles_seen_along_their_axes() {
    // unit circles about (0, 0, 0) and (4, 0, 5), seen along z: two outer tangents
    // (y = ±1) and two crossing at (2, 0), touching at 60° from the line of centres
    let a = circle(1.0);
    let b = circle_at(p(4.0, 0.0, 5.0), 1.0);
    let e = PairEquations::Tangent {
        view: Vec3::new(0.0, 0.0, -3.0),
    };
    let r = zeros(&a, ext(0.0, TAU), &b, ext(0.0, TAU), e);
    let h = 3f64.sqrt() / 2.0;
    pairs_are(
        &a,
        &b,
        &r,
        &[
            [(0.0, 1.0), (4.0, 1.0)],
            [(0.0, -1.0), (4.0, -1.0)],
            [(0.5, h), (3.5, -h)],
            [(0.5, -h), (3.5, h)],
        ],
    );
}

#[test]
fn segments_crossing_in_view_are_tangent_where_they_cross() {
    // the pin refuses a gap whose shadow is short (`ProjectedGapShort`); the crossing of
    // the shadows is where both shadow lines are the line through the two points
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 5.0));
    let e = PairEquations::Tangent {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved && (r[0].at[0] - 0.25).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

#[test]
fn turning_a_line_about_a_pivot_until_it_touches_a_circle() {
    // the line x = 1 turned about the z axis stays at distance 1 from it; it touches the
    // circle of radius 1/2 about (0, 3) when its normal m has 3 m_y - 1 = ±1/2. The touching
    // point q = c - (m·c - 1) m, and the line's point turned onto it is (1, q·(-m_y, m_x)).
    let a = segment(p(1.0, -5.0, 0.0), p(1.0, 5.0, 2.0));
    let b = circle_at(p(0.0, 3.0, -1.0), 0.5);
    let e = PairEquations::Pivot {
        view: Vec3::new(0.0, 0.0, 2.0),
        pivot: p(0.0, 0.0, 7.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, TAU), e);
    let mut want = Vec::new();
    for my in [0.5f64, 1.0 / 6.0] {
        for sx in [1.0f64, -1.0] {
            let (mx, my) = (sx * (1.0 - my * my).sqrt(), my);
            let k = 3.0 * my - 1.0;
            let q = (-k * mx, 3.0 - k * my);
            want.push([(1.0, -q.0 * my + q.1 * mx), q]);
        }
    }
    pairs_are(&a, &b, &r, &want);
}

#[test]
fn mirrored_tangents_are_not_turned_onto_each_other() {
    // b is a's mirror image in y = x: equally far from the pivot along s = t, the tangents
    // meet the radii at mirrored angles (where the pin's second equation, equal |cos|,
    // holds all along), and the angle turned, 90° - 2φ, is stationary nowhere
    let c = 3f64.sqrt() / 2.0;
    let a = segment(p(1.0, 0.0, 0.0), p(1.0 + c, 0.5, 0.0));
    let b = segment(p(0.0, 1.0, 0.0), p(0.5, 1.0 + c, 0.0));
    let e = PairEquations::Pivot {
        view: Vec3::new(0.0, 0.0, 1.0),
        pivot: p(0.0, 0.0, 0.0),
    };
    let r = zeros(&a, ext(-0.2, 0.2), &b, ext(-0.2, 0.2), e);
    assert!(r.is_empty(), "{r:?}");
}

#[test]
fn bad_equations_are_refused() {
    let a = segment(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let run = |e| {
        a.pair_zeros(
            ext(0.0, 1.0),
            &a,
            ext(0.0, 1.0),
            e,
            TOL,
            &mut Budget::new(10),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(PairEquations::Normal(Seen::Along(Vec3::new(0.0, 0.0, 0.0)))),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::AtDistance(-1.0)),
        Err(PropertyError::Tolerance { .. })
    ));
    assert!(matches!(
        run(PairEquations::Directed {
            normal: Vec3::new(0.0, 0.0, 1.0),
            along: Vec3::new(0.0, 0.0, 2.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::Tangent {
            view: Vec3::new(0.0, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::Pivot {
            view: Vec3::new(0.0, 0.0, 1.0),
            pivot: p(f64::NAN, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    for e in [
        PairEquations::Crossing {
            view: Vec3::new(f64::NAN, 0.0, 1.0),
        },
        PairEquations::Sighted {
            eye: p(0.0, 0.0, f64::INFINITY),
            normal: Vec3::new(0.0, 0.0, 1.0),
        },
        PairEquations::Sighted {
            eye: p(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 0.0),
        },
        PairEquations::Turned {
            point: p(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 0.0),
        },
    ] {
        assert!(matches!(run(e), Err(PropertyError::Parallel)), "{e:?}");
    }
}

#[test]
fn skew_segments_cross_once_in_view() {
    let a = segment(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 5.0), p(1.0, 1.0, 5.0));
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 3.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    pairs_are(&a, &b, &r, &[[(1.0, 0.0), (1.0, 0.0)]]);
}

#[test]
fn a_circle_crosses_a_line_twice_in_view() {
    // the unit circle 2 above, seen along z over the line y = 1/2: x = ±√3/2
    let a = segment(p(-2.0, 0.5, 0.0), p(2.0, 0.5, 0.0));
    let b = circle_at(p(0.0, 0.0, 2.0), 1.0);
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, TAU), e);
    let x = 0.75f64.sqrt();
    pairs_are(&a, &b, &r, &[[(x, 0.5), (x, 0.5)], [(-x, 0.5), (-x, 0.5)]]);
}

#[test]
fn segments_overlapping_in_view_are_a_stretch() {
    // the x axis from 0 to 2 and, 3 above, from 1 to 3: they overlap from x = 1 to 2
    let a = segment(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = segment(p(1.0, 0.0, 3.0), p(3.0, 0.0, 3.0));
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    let z = r[0];
    let end = z.to.unwrap();
    assert!(
        (z.at[0] - 0.5).abs() < 1e-6 && z.at[1].abs() < 1e-6,
        "{z:?}"
    );
    assert!(
        (end[0] - 1.0).abs() < 1e-6 && (end[1] - 0.5).abs() < 1e-6,
        "{z:?}"
    );
}

#[test]
fn segments_seen_from_an_eye_meet_on_one_ray() {
    // from the origin, (x, 1/2, 1) and (1, y, 2) are on one ray where x = 1/2 and y = 1
    let a = segment(p(-1.0, 0.5, 1.0), p(1.0, 0.5, 1.0));
    let b = segment(p(1.0, -2.0, 2.0), p(1.0, 2.0, 2.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved, "{r:?}");
    assert!(
        (r[0].at[0] - 0.75).abs() < 1e-9 && (r[0].at[1] - 0.75).abs() < 1e-9,
        "{r:?}"
    );
}

#[test]
fn segments_turned_together_about_an_axis() {
    // about the z axis, the x axis from 1 to 3 sweeps radii 1 to 3 at height 0; the
    // segment over (0, 2) from z = −1 to 1 is at radius 2: they meet at (2, 0, 0) and (0, 2, 0)
    let a = segment(p(1.0, 0.0, 0.0), p(3.0, 0.0, 0.0));
    let b = segment(p(0.0, 2.0, -1.0), p(0.0, 2.0, 1.0));
    let e = PairEquations::Turned {
        point: p(0.0, 0.0, 4.0),
        axis: Vec3::new(0.0, 0.0, -2.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    pairs_are(&a, &b, &r, &[[(2.0, 0.0), (0.0, 2.0)]]);
}

#[test]
fn points_whose_rays_part_parallel_to_the_picture_do_not_meet() {
    // seen from the origin onto a plane square to z, the segment at x = 1 on the plane
    // z = 0 lies on the plane through the eye parallel to the picture, as does the other
    // segment's point (0, 2, 0): every pair of them solves the equations, and their rays
    // part, so they meet only at infinity
    let a = segment(p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0));
    let b = segment(p(0.0, 2.0, -1.0), p(0.0, 2.0, 1.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert!(r.is_empty(), "{r:?}");
}

#[test]
fn rays_that_may_meet_parallel_to_the_picture_are_refused_by_name() {
    // as above, but the other segment's point (2, 0, 0) is on the ray through (1, 0, 0):
    // the line of answers holds a pair whose rays agree, at infinity in the picture
    let a = segment(p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0));
    let b = segment(p(2.0, 0.0, -1.0), p(2.0, 0.0, 1.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = a.pair_zeros(
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        e,
        1e-9,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    );
    assert_eq!(r, Err(PropertyError::Horizon));
}

/// A Bézier curve of the points given, over 0 to 1.
fn bezier(points: &[[f64; 3]]) -> Curve {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points.to_vec(), None).unwrap(),
    ))
}

fn crossings(a: &Curve, b: &Curve, tol: f64) -> Vec<PairZero> {
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    a.pair_zeros(
        ext(0.0, 1.0),
        b,
        ext(0.0, 1.0),
        e,
        tol,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
}

const WAVE: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 0.0],
    [2.0, -2.0, 0.0],
    [3.0, 0.0, 0.0],
];

/// A cubic and its first half (de Casteljau at 1/2) share all of the half: one stretch from
/// `(0, 0)` to `(1/2, 1)`, `t = 2s` (PF1482).
#[test]
fn a_cubic_and_its_first_half_are_one_stretch() {
    let a = bezier(&WAVE);
    let half = bezier(&[
        [0.0, 0.0, 0.0],
        [0.5, 1.0, 0.0],
        [1.0, 0.5, 0.0],
        [1.5, 0.0, 0.0],
    ]);
    for tol in [1e-9, 1e-6] {
        let r = crossings(&a, &half, tol);
        assert_eq!(r.len(), 1, "{tol}: {r:?}");
        let z = r[0];
        let end = z.to.expect("a stretch");
        assert!(z.proved, "{z:?}");
        assert!(z.at[0].abs() < tol && z.at[1].abs() < 2.0 * tol, "{z:?}");
        assert!(
            (end[0] - 0.5).abs() < tol && (end[1] - 1.0).abs() < tol,
            "{z:?}"
        );
    }
}

/// `y = x²` and `y = 2x²` touch at the origin only: one answer there, not a stretch about it
/// (the curves part as `x²`, so within `tol` over `|x| < √tol`) (PF1482).
#[test]
fn touching_parabolas_touch_once() {
    let a = bezier(&[[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]]);
    let b = bezier(&[[-1.0, 2.0, 0.0], [0.0, -2.0, 0.0], [1.0, 2.0, 0.0]]);
    for tol in [1e-9, 1e-6] {
        let r = crossings(&a, &b, tol);
        assert_eq!(r.len(), 1, "{tol}: {r:?}");
        let z = r[0];
        assert!(z.to.is_none(), "{z:?}");
        // x = 2s − 1 on both: the touch is at s = t = 1/2
        assert!(
            (z.at[0] - 0.5).abs() < tol && (z.at[1] - 0.5).abs() < tol,
            "{z:?}"
        );
    }
}

/// A cubic tangent to the wave at its start, `(0,0) (1/2,1) (1,3/4) (3/2,0)`, against the wave:
/// `t = 2s` keeps x together and y parts as `3s²`, so they touch at the start and cross at the
/// wave's middle, `(3/2, 0)`, the cubic's end; no stretch (PF1482: main gave a stretch
/// `s ∈ [1.2e-7, 7.3e-4]` at `tol = 1e-6` for the touch).
#[test]
fn a_cubic_touching_the_wave_at_its_start_meets_it_twice() {
    let a = bezier(&WAVE);
    let b = bezier(&[
        [0.0, 0.0, 0.0],
        [0.5, 1.0, 0.0],
        [1.0, 0.75, 0.0],
        [1.5, 0.0, 0.0],
    ]);
    for tol in [1e-9, 1e-6] {
        let r = crossings(&a, &b, tol);
        assert_eq!(r.len(), 2, "{tol}: {r:?}");
        assert!(r.iter().all(|z| z.to.is_none()), "{r:?}");
        let [touch, cross] = [r[0], r[1]];
        assert!(touch.at[0] < tol && touch.at[1] < 2.0 * tol, "{touch:?}");
        assert!(
            (cross.at[0] - 0.5).abs() < tol && (cross.at[1] - 1.0).abs() < tol,
            "{cross:?}"
        );
    }
}

/// The crossings of `a` with `b`, both orders, read at `tol` with a small budget; the first
/// curve's `x` of each, whether proved, and how long its place is.
fn read_crossings(
    a: &Curve,
    over_a: Extent1d,
    b: &Curve,
    over_b: Extent1d,
    tol: f64,
) -> [Vec<(f64, bool, f64)>; 2] {
    let read = |a: &Curve, oa: Extent1d, b: &Curve, ob: Extent1d| {
        let mut r: Vec<_> = a
            .pair_crossings(
                oa,
                b,
                ob,
                Vec3::new(0.0, 0.0, 1.0),
                [tol, 1e-13],
                &mut Budget::new(4000),
                &Stop::new(),
            )
            .unwrap()
            .iter()
            .map(|z| {
                assert!(z.to.is_none(), "{z:?}");
                assert!(
                    z.within
                        .iter()
                        .zip(z.at)
                        .all(|(w, t)| w.min() <= t && t <= w.max()),
                    "{z:?}"
                );
                let ends = [z.within[0].min(), z.within[0].max()].map(|t| a.point(t));
                (a.point(z.at[0]).x, z.proved, ends[0].distance(ends[1]))
            })
            .collect();
        r.sort_by(|p, q| p.0.total_cmp(&q.0));
        r
    };
    [read(a, over_a, b, over_b), read(b, over_b, a, over_a)]
}

/// A chord of a circle crosses it twice at `±x`, however near the top it runs: both crossings
/// are proved at a tolerance wider than they are apart, and at the rounding (PF7469; read in
/// pieces of the tolerance they were one unproved place).
#[test]
fn a_chord_close_to_a_touch_crosses_a_circle_twice() {
    for r in [0.5_f64, 1.0, 40.0] {
        for x in [5.1e-6_f64, 8e-6, 3e-5, 1e-3, 0.1] {
            let h = (r * r - x * x).sqrt();
            let a = segment(p(-2.0 * r, h, 0.0), p(2.0 * r, h, 0.0));
            let b = circle(r);
            // the height's own rounding moves the crossing by `ulp(r) r / x`
            let off = 4.0 * f64::EPSILON * r * r / x + 1e-15;
            for tol in [1e-5, 1e-13] {
                for found in read_crossings(&a, ext(0.0, 1.0), &b, ext(0.0, TAU), tol) {
                    let [(lo, true, _), (hi, true, _)] = found[..] else {
                        panic!("{r} {x} {tol}: {found:?}")
                    };
                    assert!(
                        (lo + x).abs() < off && (hi - x).abs() < off,
                        "{r} {x} {tol}: {found:?}"
                    );
                }
            }
        }
    }
}

/// A line that touches a circle is one unproved place, as short as the rounding leaves it, and
/// one that passes it by a hair is no place; neither is searched in pieces of the tolerance
/// (PF7469: 4 million pieces and no end at `1e-13`).
#[test]
fn a_touch_is_one_short_place_in_a_few_steps() {
    for r in [1.0_f64, 40.0, 1000.0] {
        // where the circle's pieces meet, and within one
        for turn in [0.0_f64, 0.3] {
            let (s, c) = turn.sin_cos();
            let at = |x: f64, y: f64| p(c * x - s * y, s * x + c * y, 0.0);
            let b = circle(r);
            for tol in [1e-5, 1e-13] {
                let touch = segment(at(-2.0 * r, r), at(1.7 * r, r));
                for found in read_crossings(&touch, ext(0.0, 1.0), &b, ext(0.0, TAU), tol) {
                    let [(_, false, long)] = found[..] else {
                        panic!("{r} {turn} {tol}: {found:?}")
                    };
                    // the gap grows as `x² / 2r` out of some tens of ulps
                    let most = 2.0 * (2.0 * r * 64.0 * f64::EPSILON * r).sqrt();
                    assert!(long < most, "{r} {turn} {tol}: {found:?}");
                }
                let past = segment(
                    at(-2.0 * r, r * (1.0 + 1e-12)),
                    at(1.7 * r, r * (1.0 + 1e-12)),
                );
                let none = read_crossings(&past, ext(0.0, 1.0), &b, ext(0.0, TAU), tol);
                assert!(none.iter().all(Vec::is_empty), "{r} {turn} {tol}: {none:?}");
            }
        }
    }
}

/// An arc that ends before the chord it bends towards has no crossing with it, and no place left
/// open: the gap's bend alone would put one just past the arc's end (PF7469: a rail's piece
/// beside the one an edge crosses).
#[test]
fn an_arc_that_ends_before_its_chord_does_not_meet_it() {
    let x = 0.1_f64;
    let chord = segment(
        p(-2.0, (1.0 - x * x).sqrt(), 0.0),
        p(2.0, (1.0 - x * x).sqrt(), 0.0),
    );
    // from x = 0.5 to just short of the crossing at 0.1, and to just past it
    for (end, count) in [(0.1001, 0), (0.1 + 1e-9, 0), (0.0999, 1)] {
        let arc = ext(scx_num::fmath::acos(0.5), scx_num::fmath::acos(end));
        for tol in [1e-5, 1e-13] {
            for found in read_crossings(&circle(1.0), arc, &chord, ext(0.0, 1.0), tol) {
                assert_eq!(found.len(), count, "{end} {tol}: {found:?}");
                assert!(found.iter().all(|f| f.1), "{end} {tol}: {found:?}");
            }
        }
    }
}

/// `y = x³ − e²x` crosses the axis at `−e`, `0` and `e`: the gap bends both ways about the
/// middle, and all three are still proved, though the two stay within the tolerance of each
/// other all about them. With `e = 0` the gap has no bend at the crossing and is under the
/// rounding for `3e-5` either way: a short run or an undecided place, never proved one crossing.
#[test]
fn a_gap_that_bends_both_ways_is_not_read_as_one_touch() {
    let axis = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let wave = |e: f64| {
        let k = e * e;
        // Bernstein form of x³ − k x over x = 2t − 1
        bezier(&[
            [-1.0, -1.0 + k, 0.0],
            [-1.0 / 3.0, 1.0 + k / 3.0, 0.0],
            [1.0 / 3.0, -1.0 - k / 3.0, 0.0],
            [1.0, 1.0 - k, 0.0],
        ])
    };
    let e = 0.01;
    for found in read_crossings(&wave(e), ext(0.0, 1.0), &axis, ext(0.0, 1.0), 1e-5) {
        let [(a, true, _), (b, true, _), (c, true, _)] = found[..] else {
            panic!("{found:?}")
        };
        assert!(
            (a + e).abs() < 1e-9 && b.abs() < 1e-9 && (c - e).abs() < 1e-9,
            "{found:?}"
        );
    }
    let found = wave(0.0)
        .pair_crossings(
            ext(0.0, 1.0),
            &axis,
            ext(0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            [1e-5, 1e-13],
            &mut Budget::new(4000),
            &Stop::new(),
        )
        .unwrap();
    let [z] = found[..] else { panic!("{found:?}") };
    assert!(z.to.is_some() || !z.proved, "{z:?}");
    assert!((z.at[0] - 0.5).abs() < 5e-5, "{z:?}");
}

/// A curve of cubic Bezier pieces one after another, piece `i` over `[i, i + 1]`, from the `y`
/// of its four control points, their `x` at thirds, so that `x` is the parameter.
fn cubics(pieces: &[[f64; 4]]) -> Curve {
    let mut knots = vec![0.0; 4];
    let mut net = vec![[0.0, pieces[0][0], 0.0]];
    for (i, y) in pieces.iter().enumerate() {
        let i = i as f64;
        for (k, y) in y.iter().enumerate().skip(1) {
            net.push([i + k as f64 / 3.0, *y, 0.0]);
        }
        knots.extend([i + 1.0; 3]);
    }
    knots.push(pieces.len() as f64);
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), net, None).unwrap(),
    ))
}

/// The crossings of `a` and `b` at a reach of `1e-5`, as the boolean asks for them.
fn railed(a: &Curve, oa: Extent1d, b: &Curve, ob: Extent1d) -> Vec<PairZero> {
    a.pair_crossings(
        oa,
        b,
        ob,
        Vec3::new(0.0, 0.0, 1.0),
        [2.5e-6, 1e-12],
        &mut Budget::new(1 << 22),
        &Stop::new(),
    )
    .unwrap()
}

/// A spline that weaves about a line within `1.4e-9` mm of it, three crossings to each of 2050
/// pieces, more than the halvings below the tolerance: what is proved is a crossing, each once,
/// and every other lies in an answer that is not proved.
#[test]
fn a_run_with_more_crossings_than_halvings_is_not_proved_and_keeps_those_found() {
    const N: usize = 2050;
    let k = 2.0_f64.powi(-26);
    let mut pieces: Vec<[f64; 4]> = (0..N)
        .map(|i| {
            // (s - 1/4)(s - 1/2)(s - 3/4) in Bernstein form
            let c = if i % 2 == 0 { k } else { -k };
            [-3.0, 13.0 / 3.0, -13.0 / 3.0, 3.0].map(|y| c * y / 32.0)
        })
        .collect();
    // then off the line and back across it, once, in the middle of the last piece
    pieces.push([pieces[N - 1][3], 0.1, 0.1, 0.1]);
    pieces.push([0.1, 0.1, -0.1, -0.1]);
    let wave = cubics(&pieces);
    let long = pieces.len() as f64;
    let over = ext(0.0, long);
    let axis = segment(p(-1.0, 0.0, 0.0), p(long + 1.0, 0.0, 0.0));
    let mut truth: Vec<f64> = (0..N)
        .flat_map(|i| [0.25, 0.5, 0.75].map(|s| i as f64 + s))
        .collect();
    // the last wave ends `1.4e-9` below the line, which the next piece leaves upwards
    truth.extend([N as f64, long - 0.5]);
    let unit = ext(0.0, 1.0);
    for (i, found) in [
        railed(&wave, over, &axis, unit),
        railed(&axis, unit, &wave, over),
    ]
    .into_iter()
    .enumerate()
    {
        let mut met = vec![0; truth.len()];
        let mut left = Vec::new();
        for z in &found {
            let w = z.within[i];
            match z.to {
                Some(to) => {
                    assert!(!z.proved, "{z:?}");
                    left.push([z.at[i].min(to[i]), z.at[i].max(to[i])]);
                }
                None if z.proved => {
                    let near = truth.iter().position(|x| (x - z.at[i]).abs() < 1e-3);
                    met[near.unwrap_or_else(|| panic!("no crossing: {z:?}"))] += 1;
                }
                None => left.push([w.min(), w.max()]),
            }
        }
        assert!(met.last() == Some(&1), "the crossing found apart from them");
        assert!(met.iter().all(|n| *n <= 1), "one answered twice");
        assert!(!left.is_empty());
        for (x, n) in truth.iter().zip(&met) {
            assert!(
                *n == 1 || left.iter().any(|[a, b]| a - 1e-3 <= *x && *x <= b + 1e-3),
                "the crossing at {x} is lost"
            );
        }
    }
}

/// An overlap from an end of one curve to the end of a piece of the other is proved one run, and
/// the crossing after it is answered beside it.
#[test]
fn an_overlap_and_a_crossing_after_it_are_both_answered() {
    let rail = cubics(&[
        [0.0; 4],
        [0.0, 0.0, 0.1, 0.1],
        // crosses the axis at its middle
        [0.1, 0.1, -0.1, -0.1],
    ]);
    let axis = segment(p(-1.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let (unit, over) = (ext(0.0, 1.0), ext(0.0, 3.0));
    for (i, found) in [
        railed(&rail, over, &axis, unit),
        railed(&axis, unit, &rail, over),
    ]
    .into_iter()
    .enumerate()
    {
        let [run, one] = found[..] else {
            panic!("{found:?}")
        };
        let to = run.to.unwrap_or_else(|| panic!("no run: {run:?}"));
        assert!(run.proved, "{run:?}");
        assert!(
            run.at[i].abs() < 1e-5 && (to[i] - 1.0).abs() < 1e-5,
            "{run:?}"
        );
        assert!(
            one.to.is_none() && one.proved && (one.at[i] - 2.5).abs() < 1e-9,
            "{one:?}"
        );
    }
}

/// The spline `(X(t), k (X(t) - 0.2))`, whose `X` runs one way but so unevenly that Newton's
/// steps for its inverse at 0.2 leap from end to end for ever: its one crossing with the axis is
/// placed at `x = 0.2`.
fn uneven(k: f64) -> Curve {
    let net: Vec<[f64; 3]> = (0..=6)
        .map(|i| {
            let x = f64::from(i) / 600.0 + if i >= 2 { 1.0 } else { 0.0 };
            [x, k * (x - 0.2), 0.0]
        })
        .collect();
    bezier(&net)
}

#[test]
fn a_crossing_is_placed_where_it_is_however_uneven_the_curves_run() {
    let b = uneven(1e-3);
    let axis = segment(p(-0.1, 0.0, 0.0), p(1.1, 0.0, 0.0));
    for tol in [1e-5, 1e-13] {
        for found in read_crossings(&axis, ext(0.0, 1.0), &b, ext(0.0, 1.0), tol) {
            let [(x, true, long)] = found[..] else {
                panic!("{tol}: {found:?}")
            };
            assert!((x - 0.2).abs() < 1e-10 && long < 1e-10, "{tol}: {found:?}");
        }
    }
}

/// A line along a curve that runs one way but so unevenly that Newton's steps for the curve's
/// parameter where the line begins, from the middle of the run, end past the whole of it: the
/// ends of the run are the same places of both, and what each curve is known within holds the
/// whole of it and little more.
#[test]
fn the_ends_of_a_run_are_enclosed_however_uneven_the_curves_run() {
    let b = bezier(&[0.0, 0.001, 0.576, 0.583, 0.589, 0.933, 1.0].map(|x| [x, 0.0, 0.0]));
    let unit = ext(0.0, 1.0);
    for truth in [[0.003, 0.9], [0.003, 0.98], [0.2, 0.9]] {
        // the line at three paces
        for pace in [1e3, 1.0, 1e-3] {
            let along = Vec3::new(pace, 0.0, 0.0);
            let axis = Curve::Line(Line::new(p(truth[0], 0.0, 0.0), along).unwrap());
            let over = ext(0.0, (truth[1] - truth[0]) / pace);
            for (i, found) in [railed(&axis, over, &b, unit), railed(&b, unit, &axis, over)]
                .into_iter()
                .enumerate()
            {
                let [run] = found[..] else {
                    panic!("{truth:?} {pace} {i}: {found:?}")
                };
                let to = run.to.unwrap_or_else(|| panic!("no run: {run:?}"));
                let curves = if i == 0 { [&axis, &b] } else { [&b, &axis] };
                let x = |at: [f64; 2]| [curves[0].point(at[0]).x, curves[1].point(at[1]).x];
                let mut ends = [x(run.at), x(to)];
                ends.sort_by(|p, q| p[0].total_cmp(&q[0]));
                for (end, truth) in ends.iter().zip(truth) {
                    assert!(
                        end.iter().all(|x| (x - truth).abs() < 2.5e-6),
                        "{pace} {i}: {ends:?}"
                    );
                }
                for (c, within) in curves.iter().zip(run.within) {
                    let [lo, hi] = [within.min(), within.max()].map(|t| c.point(t).x);
                    let slack = [truth[0] - lo, hi - truth[1]];
                    assert!(
                        slack.iter().all(|s| (-1e-12..1e-5).contains(s)),
                        "{truth:?} {pace} {i}: {lo} {hi}"
                    );
                }
                // and what is sure to be on the run ends short of it, by little
                for (c, sure) in curves.iter().zip(run.sure) {
                    let sure = sure.unwrap_or_else(|| panic!("nothing sure: {run:?}"));
                    let [lo, hi] = [sure.min(), sure.max()].map(|t| c.point(t).x);
                    let slack = [lo - truth[0], truth[1] - hi];
                    assert!(
                        slack.iter().all(|s| (-1e-12..2.5e-6).contains(s)),
                        "{truth:?} {pace} {i}: sure {lo} {hi}"
                    );
                }
            }
        }
    }
}

/// An arc on its own circle: what is sure to be on the run is the arc on both, though the
/// equation a piece follows changes as the two turn.
#[test]
fn what_is_sure_of_a_run_round_a_circle_is_all_of_the_arc() {
    let c = circle(10.0);
    let (part, all) = (ext(0.1, 2.5), ext(0.0, 3.0));
    for (i, found) in [railed(&c, part, &c, all), railed(&c, all, &c, part)]
        .into_iter()
        .enumerate()
    {
        let [run] = found[..] else {
            panic!("{i}: {found:?}")
        };
        for sure in run.sure {
            let sure = sure.unwrap_or_else(|| panic!("nothing sure: {run:?}"));
            let slack = [sure.min() - 0.1, 2.5 - sure.max()];
            assert!(
                slack.iter().all(|s| (-1e-13..2.5e-7).contains(s)),
                "{i}: {sure:?}"
            );
        }
    }
}
