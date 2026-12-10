// Written for solidcorex. Apache-2.0.
//! Curve proximity, the plane of curve pieces, and arc definitions (research 88 PT43, PT45),
//! against closed forms: the distance between parallel lines, concentric circles, an arc and
//! its chord; the plane of curves drawn in a plane; arcs with known centres and angles. None
//! is read from the pin.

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

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::arc_def::{ArcDefinition, ArcError, Join, JoinRefusal, join_arcs};
use scx_curve::plane_of::{PlaneError, plane_of};
use scx_curve::proximity::Overlap;
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn line(o: [f64; 3], d: [f64; 3]) -> Curve {
    Curve::Line(Line::new(Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2])).unwrap())
}

fn circle(centre: [f64; 3], r: f64) -> Curve {
    let f = Frame::new(
        Point3::new(centre[0], centre[1], centre[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn near(a: &Curve, ai: Extent1d, b: &Curve, bi: Extent1d, radius: f64) -> bool {
    a.proved_near(
        &ai,
        b,
        &bi,
        radius,
        &[],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Two parallel segments `d` apart: proved within any radius past `d`, never within one
/// short of it.
#[test]
fn parallel_lines_are_near_past_their_distance_only() {
    let d = 0.5;
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([0.0, d, 0.0], [1.0, 0.0, 0.0]);
    let i = ext(0.0, 10.0);
    assert!(near(&a, i, &b, i, d * 1.001));
    assert!(near(&b, i, &a, i, d * 1.001));
    assert!(!near(&a, i, &b, i, d * 0.999));
    // the other segment shorter: a's far part is farther than d from it
    assert!(!near(&a, i, &b, ext(0.0, 5.0), d * 1.001));
    // unless that end is covered by a ball
    let ball = [(Point3::new(7.5, 0.0, 0.0), 2.6)];
    assert!(
        a.proved_near(
            &i,
            &b,
            &ext(0.0, 5.0),
            d * 1.001,
            &ball,
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap()
    );
}

/// Concentric circles of radii `r` and `r + d`: `d` apart everywhere.
#[test]
fn concentric_circles_are_near_past_the_gap_only() {
    let (r, d) = (2.0, 0.3);
    let a = circle([1.0, -1.0, 0.5], r);
    let b = circle([1.0, -1.0, 0.5], r + d);
    let i = ext(0.0, TAU);
    assert!(near(&a, i, &b, i, d * 1.01));
    assert!(near(&b, i, &a, i, d * 1.01));
    assert!(!near(&a, i, &b, i, d * 0.99));
    assert!(
        a.proved_together(
            &i,
            &b,
            &i,
            d * 1.01,
            &[],
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap()
    );
}

/// An arc of half angle `h` on the unit circle, and its chord: the sagitta `1 - cos h` apart
/// at the arc's middle.
#[test]
fn an_arc_is_within_its_sagitta_of_its_chord() {
    let h: f64 = 0.4;
    let arc = circle([0.0; 3], 1.0);
    let (p, q) = ([h.cos(), -h.sin(), 0.0], [h.cos(), h.sin(), 0.0]);
    let chord = line(p, [q[0] - p[0], q[1] - p[1], 0.0]);
    let sagitta = 1.0 - h.cos();
    let (ai, ci) = (ext(-h, h), ext(0.0, 1.0));
    assert!(near(&arc, ai, &chord, ci, sagitta * 1.01));
    assert!(near(&chord, ci, &arc, ai, sagitta * 1.01));
    assert!(!near(&arc, ai, &chord, ci, sagitta * 0.99));
}

/// The pin's `Curve::piece_tube` (#19680): an arc of half-angle `h` lies within its tube,
/// whose segment is its chord and whose radius is at least the sagitta `1 - cos h` (the
/// arc's middle is that far from the chord) and at most the hull corner's distance
/// `1 / cos h - cos h`, rounding aside. A segment's tube is itself; a reversed or infinite
/// interval has none.
#[test]
fn an_arc_lies_in_its_piece_tube() {
    let h: f64 = 0.4;
    let arc = circle([0.0; 3], 1.0);
    let ([a, b], rho) = arc.piece_tube(-h, h).unwrap();
    assert!(a.distance(Point3::new(h.cos(), -h.sin(), 0.0)) < 1e-15);
    assert!(b.distance(Point3::new(h.cos(), h.sin(), 0.0)) < 1e-15);
    assert!(rho >= 1.0 - h.cos());
    assert!(rho <= 1.0 / h.cos() - h.cos() + 1e-12);
    let axis = b - a;
    for i in 0..=64 {
        let p = arc.point(-h + 2.0 * h * f64::from(i) / 64.0);
        let s = ((p - a).dot(axis) / axis.dot(axis)).clamp(0.0, 1.0);
        assert!(p.distance(a + axis * s) <= rho, "i {i}");
    }
    let seg = line([1.0, 2.0, 3.0], [4.0, 0.0, 0.0]);
    let ([p, q], r) = seg.piece_tube(0.0, 1.0).unwrap();
    assert_eq!((p, q), (seg.point(0.0), seg.point(1.0)));
    assert!(r < 1e-14);
    assert_eq!(arc.piece_tube(h, -h), None);
    assert_eq!(arc.piece_tube(0.0, f64::INFINITY), None);
}

/// The rational quadratic quarter circle and the circle over the quarter: the same points.
/// The radius is past the hulls' sagitta at the piece cap (`MAX_PIECES` pieces of a
/// quarter turn, each about `h^2 / 8` from its chord).
#[test]
fn a_nurbs_quarter_circle_is_near_the_circle() {
    let w = FRAC_1_SQRT_2;
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let n = Curve::Nurbs(Arc::new(n));
    let c = circle([0.0; 3], 1.0);
    assert!(near(&n, ext(0.0, 1.0), &c, ext(0.0, FRAC_PI_2), 1e-6));
    assert!(near(&c, ext(0.0, FRAC_PI_2), &n, ext(0.0, 1.0), 1e-6));
    // the quarter is not near the opposite quarter
    assert!(!near(&n, ext(0.0, 1.0), &c, ext(PI, PI + FRAC_PI_2), 1.0));
}

/// A NURBS quarter circle whose start lies a little before the circle's interval: that
/// end's foot falls just outside it, and is the interval's near end, not the far one a turn
/// on. Within a radius past the gap at that end, the two are proved together.
#[test]
fn a_foot_just_before_a_circles_interval_is_its_near_end() {
    let w = FRAC_1_SQRT_2;
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let n = Curve::Nurbs(Arc::new(n));
    let c = circle([0.0; 3], 1.0);
    let (ni, ci) = (ext(0.0, 1.0), ext(1e-9, FRAC_PI_2));
    assert!(near(&n, ni, &c, ci, 1e-6));
    assert!(
        n.proved_together(
            &ni,
            &c,
            &ci,
            1e-6,
            &[],
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap()
    );
}

/// Two collinear segments `[0, 10]` and `[5, 15]` overlap on `[5, 10]`.
#[test]
fn collinear_segments_overlap_on_their_common_part() {
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let i = ext(0.0, 10.0);
    let o = a
        .proved_overlap(&i, &b, &i, 1e-6, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let Overlap::Proved(run) = o else {
        panic!("{o:?}")
    };
    let close = |x: f64, y: f64| (x - y).abs() < 1e-9;
    assert!(close(run.intervals[0].min(), 5.0) && close(run.intervals[0].max(), 10.0));
    assert!(close(run.intervals[1].min(), 0.0) && close(run.intervals[1].max(), 5.0));
    assert!(close(run.fractions[0][0], 0.5) && close(run.fractions[0][1], 1.0));
    assert!(close(run.fractions[1][0], 0.0) && close(run.fractions[1][1], 0.5));
    assert!(run.same_sense);
    // reversed: the other runs against
    let back = line([15.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    let o = a
        .proved_overlap(&i, &back, &i, 1e-6, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let Overlap::Proved(run) = o else {
        panic!("{o:?}")
    };
    assert!(!run.same_sense);
    // parallel a unit apart: no run within a smaller radius
    let off = line([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let o = a
        .proved_overlap(&i, &off, &i, 0.5, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert_eq!(o, Overlap::Apart);
    assert!(
        a.proved_overlap(&i, &b, &i, 0.0, &mut Budget::unlimited(), &Stop::new())
            .is_err()
    );
    assert!(
        a.proved_overlap(&i, &b, &i, f64::NAN, &mut Budget::unlimited(), &Stop::new())
            .is_err()
    );
}

#[test]
fn separated_curves_are_proved_disjoint_and_crossing_ones_not() {
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([0.0, 5.0, 0.0], [1.0, 0.0, 0.0]);
    let c = circle([0.5, 0.0, 0.0], 0.25);
    let i = ext(0.0, 1.0);
    assert!(a.proved_disjoint(i, &b, i, &Stop::new()).unwrap());
    assert!(
        c.proved_disjoint(ext(0.0, TAU), &b, i, &Stop::new())
            .unwrap()
    );
    assert!(
        !a.proved_disjoint(i, &c, ext(0.0, TAU), &Stop::new())
            .unwrap()
    );
}

/// Two circles in a plane, of radii 5 and 3, centres 8.1 apart: 0.1 apart at the nearest. A
/// gap under that is proved, the gap itself and one over it are not; nor is any for centres
/// 7.999 apart, where they cross, with or without a gap.
#[test]
fn curves_are_proved_a_gap_apart_up_to_their_distance() {
    let all = ext(0.0, TAU);
    let a = circle([0.0; 3], 5.0);
    let apart = |d: f64, gap: f64| {
        let b = circle([d, 0.0, 0.0], 3.0);
        let gap = Length::from_mm(gap);
        let there = a.proved_apart(all, &b, all, gap, &Stop::new()).unwrap();
        let back = b.proved_apart(all, &a, all, gap, &Stop::new()).unwrap();
        assert_eq!(there, back);
        there
    };
    assert!(apart(8.1, 0.0));
    assert!(apart(8.1, 0.05));
    assert!(!apart(8.1, 0.1 + 1e-9));
    assert!(!apart(8.1, f64::NAN));
    assert!(!apart(7.999, 0.0));
    assert!(!apart(7.999, 0.05));
}

/// Two concentric circles of radii 10 and 10.0002 over the same part of a turn, away from the
/// axes: 2e-4 apart everywhere, side by side. Proved 1e-4 apart along the direction between
/// their hull points (the pin's `on_face::apart`, solidcore#2343 (d)), where axis boxes of
/// pieces short enough to part need more pieces than the search takes; not proved 3e-4 apart.
#[test]
fn concentric_arcs_side_by_side_are_proved_apart_along_their_hulls() {
    let over = ext(0.2, 1.3);
    let a = circle([0.0; 3], 10.0);
    let b = circle([0.0; 3], 10.0002);
    let apart = |gap: f64| {
        let gap = Length::from_mm(gap);
        let there = a.proved_apart(over, &b, over, gap, &Stop::new()).unwrap();
        let back = b.proved_apart(over, &a, over, gap, &Stop::new()).unwrap();
        assert_eq!(there, back);
        there
    };
    assert!(apart(1e-4));
    assert!(!apart(3e-4));
}

/// A line's tangents are its direction; a quarter circle's turn through a right angle, so
/// its cone's half angle is at least 45 degrees about the chord.
#[test]
fn tangent_cones() {
    let a = line([1.0, 2.0, 3.0], [0.0, 3.0, 4.0]);
    let cone = a.tangent_cone(0.0, 2.0).unwrap();
    assert!((cone.axis - Vec3::new(0.0, 0.6, 0.8)).length() < 1e-12);
    assert!(cone.half_angle < 1e-9);
    assert!((cone.ends[1] - Point3::new(1.0, 8.0, 11.0)).length() <= cone.rounding + 1e-12);
    let c = circle([0.0; 3], 1.0);
    let cone = c.tangent_cone(0.0, FRAC_PI_2).unwrap();
    let chord = Vec3::new(-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0);
    assert!((cone.axis - chord).length() < 1e-12);
    assert!(cone.half_angle >= PI / 4.0 - 1e-12 && cone.half_angle < FRAC_PI_2);
}

/// A circle and a line drawn in the plane `z = 3`: the plane's normal is the z axis.
#[test]
fn curves_in_a_plane_give_that_plane() {
    let c = circle([1.0, 2.0, 3.0], 2.0);
    let l = line([0.0, 0.0, 3.0], [1.0, 1.0, 0.0]);
    let p = plane_of(&[(&c, ext(0.0, TAU)), (&l, ext(-4.0, 4.0))], 1e-9)
        .unwrap()
        .unwrap();
    assert!(p.normal.as_vec().z.abs() > 1.0 - 1e-12);
    assert!((p.origin.z - 3.0).abs() < 1e-12);
    assert!(p.deviation <= 1e-9);
    // a quarter arc alone is planar too
    let p = plane_of(&[(&c, ext(0.3, 1.2))], 1e-9).unwrap().unwrap();
    assert!(p.normal.as_vec().z.abs() > 1.0 - 1e-12);
    // a line leaving the plane by 1: no plane within a smaller tolerance
    let up = line([0.0, 0.0, 3.0], [0.0, 0.0, 1.0]);
    assert_eq!(
        plane_of(&[(&c, ext(0.0, TAU)), (&up, ext(0.0, 1.0))], 0.1),
        Ok(None)
    );
    // collinear segments single out no plane
    let l2 = line([10.0, 10.0, 3.0], [1.0, 1.0, 0.0]);
    assert_eq!(
        plane_of(&[(&l, ext(0.0, 1.0)), (&l2, ext(0.0, 1.0))], 1e-6),
        Ok(None)
    );
    assert_eq!(plane_of(&[], 1e-6), Err(PlaneError::NoPieces));
    assert_eq!(
        plane_of(&[(&l, ext(0.0, 1.0))], 0.0),
        Err(PlaneError::Tolerance { tol: 0.0 })
    );
}

/// An arc about `(1, 2, 3)` from `+x` to `+y` at radius 2: a quarter turn.
#[test]
fn an_arc_from_its_centre_and_ends() {
    let o = Point3::new(1.0, 2.0, 3.0);
    let s = o + Vec3::new(2.0, 0.0, 0.0);
    let e = o + Vec3::new(0.0, 2.0, 0.0);
    let a = ArcDefinition::from_points(o, Vec3::new(0.0, 0.0, 5.0), s, e).unwrap();
    assert!((a.radius - 2.0).abs() < 1e-15);
    assert_eq!(a.start, 0.0);
    assert!((a.end - FRAC_PI_2).abs() < 1e-15);
    assert!((a.sweep() - FRAC_PI_2).abs() < 1e-15);
    assert!((a.point_at(a.end).unwrap() - e).length() < 1e-14);
    let mid = a.point_at(PI / 4.0).unwrap();
    assert!((mid - (o + Vec3::new(2.0_f64.sqrt(), 2.0_f64.sqrt(), 0.0))).length() < 1e-14);
    // the same ends the other way about: three quarters
    let b = ArcDefinition::from_points(o, Vec3::new(0.0, 0.0, -1.0), s, e).unwrap();
    assert!((b.sweep() - 3.0 * FRAC_PI_2).abs() < 1e-14);
    // ends that meet: a full turn
    let f = ArcDefinition::from_points(o, Vec3::new(0.0, 0.0, 1.0), s, s).unwrap();
    assert_eq!(f.sweep(), TAU);
    // an end on the axis is refused
    assert!(matches!(
        ArcDefinition::from_points(o, Vec3::new(0.0, 0.0, 1.0), s, o + Vec3::new(0.0, 0.0, 1.0)),
        Err(ArcError::OnAxis(_))
    ));
    // its circle has the radius and the extent
    let (c, x) = a.circle().unwrap();
    let cc = Curve::Circle(c);
    assert!((cc.point(x.max()) - e).length() < 1e-14);
    assert!((cc.point(x.min()) - s).length() < 1e-14);
}

fn quarter(k: u32) -> ArcDefinition {
    let k = f64::from(k);
    ArcDefinition {
        centre: Point3::new(0.0, 0.0, 1.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        reference: Vec3::new(3.0, 0.0, 0.0),
        radius: 3.0,
        start: k * FRAC_PI_2,
        end: (k + 1.0) * FRAC_PI_2,
    }
}

/// Two quarters end to end join into a half; four close into a circle.
#[test]
fn arcs_join_end_to_end() {
    let (half, c, x) = join_arcs(&[quarter(0), quarter(1)], Join::Open, 1e-9).unwrap();
    assert!((half.sweep() - PI).abs() < 1e-14);
    assert!((x.max() - x.min() - PI).abs() < 1e-14);
    let cc = Curve::Circle(c);
    assert!((cc.point(x.max()) - Point3::new(-3.0, 0.0, 1.0)).length() < 1e-13);
    let run = [quarter(0), quarter(1), quarter(2), quarter(3)];
    let (full, _, _) = join_arcs(&run, Join::ClosedAtFrameStart, 1e-9).unwrap();
    assert!((full.sweep() - TAU).abs() < 1e-14);
    // a gap: the second does not start where the first ends
    assert!(matches!(
        join_arcs(&[quarter(0), quarter(2)], Join::Open, 1e-9),
        Err(ArcError::Join(_))
    ));
    // another radius: off the first's circle
    let mut wide = quarter(1);
    wide.radius = 3.5;
    wide.reference = Vec3::new(3.5, 0.0, 0.0);
    assert!(matches!(
        join_arcs(&[quarter(0), wide], Join::Open, 1e-9),
        Err(ArcError::Join(
            JoinRefusal::OffCircle { .. } | JoinRefusal::Apart { .. }
        ))
    ));
    // a half turn does not close
    assert!(matches!(
        join_arcs(&[quarter(0), quarter(1)], Join::ClosedAtFrameStart, 1e-9),
        Err(ArcError::Join(_))
    ));
    assert_eq!(
        join_arcs(&[], Join::Open, 1e-9).unwrap_err(),
        ArcError::Join(JoinRefusal::Empty)
    );
}

/// A polynomial cubic through `n + 1` points of the quarter circle of radius `r` about the
/// origin: each span the Hermite cubic of its ends and tangents, parameterised apart from the
/// circle's angle.
fn cubic_along(r: f64, n: u32) -> Curve {
    let h = FRAC_PI_2 / f64::from(n);
    let k = 4.0 / 3.0 * (h / 4.0).tan();
    let mut pts = Vec::new();
    let mut knots = vec![0.0; 4];
    for i in 0..n {
        let (a, b) = (h * f64::from(i), h * f64::from(i + 1));
        let p = |t: f64| [r * t.cos(), r * t.sin()];
        let d = |t: f64| [-r * t.sin(), r * t.cos()];
        let (pa, pb, da, db) = (p(a), p(b), d(a), d(b));
        if i == 0 {
            pts.push([pa[0], pa[1], 0.0]);
        }
        pts.push([pa[0] + k * da[0], pa[1] + k * da[1], 0.0]);
        pts.push([pb[0] - k * db[0], pb[1] - k * db[1], 0.0]);
        pts.push([pb[0], pb[1], 0.0]);
        if i + 1 < n {
            knots.extend([b / h; 3]);
        }
    }
    knots.extend([f64::from(n); 4]);
    let knots = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

/// An arc and a cubic fitted along it, parameterised apart, within a radius just past twice
/// the cubic's sampled distance from the circle: the circle certificate proves them near both
/// ways (the pin's `hausdorff_about_circle` in `proved_near`), and no radius below the sampled
/// distance is proved.
#[test]
fn an_arc_and_a_cubic_along_it_are_near_by_the_circle_certificate() {
    let r = 1.15;
    let arc = circle([0.0; 3], r);
    for n in [2, 8] {
        let cubic = cubic_along(r, n);
        let (ia, ib) = (ext(0.0, FRAC_PI_2), ext(0.0, f64::from(n)));
        let mut sampled = 0.0_f64;
        for i in 0..=4000 {
            let p = cubic.point(f64::from(n) * f64::from(i) / 4000.0);
            sampled = sampled.max((p.x.hypot(p.y) - r).abs());
        }
        let radius = 2.0 * sampled + 1e-12;
        assert!(near(&arc, ia, &cubic, ib, radius), "n = {n}");
        assert!(near(&cubic, ib, &arc, ia, radius), "n = {n}");
        assert!(!near(&cubic, ib, &arc, ia, 0.99 * sampled), "n = {n}");
    }
}

fn along(a: &Curve, b: &Curve, from: [f64; 2], to: [f64; 2], radius: f64) -> bool {
    a.proved_along(b, from, to, radius, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// The arch `z = x^2 / 8` over `x` in `[-4, 4]`, a quadratic Bezier piece: its middle
/// control point is where the end tangents meet, at `z = -2`.
fn arch() -> Curve {
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[-4.0, 0.0, 2.0], [0.0, 0.0, -2.0], [4.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// A curve stays within any radius of itself along the path that pairs each point with
/// itself, both ways along it. The tubes give the same arch at `1e-6` up: thousands of
/// pieces a side, past their limit; the paired path's second-order bound is exact here.
#[test]
fn a_curve_stays_with_itself_along_a_paired_path() {
    let a = arch();
    assert!(along(&a, &a, [0.0, 0.0], [1.0, 1.0], 1e-6));
    assert!(along(&a, &a, [1.0, 1.0], [0.0, 0.0], 1e-6));
    assert!(!near(&a, ext(0.0, 1.0), &a, ext(0.0, 1.0), 1e-6));
    // the arch against itself run the other way: their ends are 8 apart
    assert!(!along(&a, &a, [0.0, 1.0], [1.0, 0.0], 1.0));
}

/// Two parallel segments `d` apart, and one of them run backwards: within any radius past
/// `d` along the path that pairs their ends, never within one short of it.
#[test]
fn parallel_segments_stay_a_gap_apart_along_their_path() {
    let d = 0.25;
    let a = line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0]);
    let b = line([10.0, d, 0.0], [-10.0, 0.0, 0.0]);
    assert!(along(&a, &b, [0.0, 1.0], [1.0, 0.0], d * 1.01));
    assert!(!along(&a, &b, [0.0, 1.0], [1.0, 0.0], d * 0.99));
}

/// A circle's quarter and the NURBS quarter circle on it (their parameters differ, a turn
/// against a rational one), paired at their ends.
#[test]
fn a_circle_and_its_nurbs_quarter_stay_together_along_their_path() {
    let w = FRAC_1_SQRT_2;
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let n = Curve::Nurbs(Arc::new(n));
    let c = circle([0.0; 3], 1.0);
    assert!(along(&c, &n, [0.0, 0.0], [FRAC_PI_2, 1.0], 1e-6));
    assert!(along(&n, &c, [1.0, FRAC_PI_2], [0.0, 0.0], 1e-6));
    // the quarter against the next one along the circle: they part to 2 sin(pi / 4) apart
    assert!(!along(&c, &n, [FRAC_PI_2, 0.0], [PI, 1.0], 1.0));
}

/// What proves nothing: a parameter or radius not finite, or a radius below zero.
#[test]
fn a_path_not_finite_proves_nothing() {
    let a = arch();
    assert!(!along(&a, &a, [f64::NAN, 0.0], [1.0, 1.0], 1.0));
    assert!(!along(&a, &a, [0.0, 0.0], [1.0, 1.0], f64::INFINITY));
    assert!(!along(&a, &a, [0.0, 0.0], [1.0, 1.0], -1.0));
}

/// The ellipse of SolidCraft #6848 (semi-axes 28.4 and 15.2, four rational quadratic
/// quarters over `[0, 4]`), from `(28.4, 0)` round anticlockwise or, `back`, clockwise.
fn ellipse(back: bool, shift: f64) -> Curve {
    let w = FRAC_1_SQRT_2;
    let mut pts = vec![
        [28.4, 0.0, 0.0],
        [28.4, 15.2, 0.0],
        [0.0, 15.2, 0.0],
        [-28.4, 15.2, 0.0],
        [-28.4, 0.0, 0.0],
        [-28.4, -15.2, 0.0],
        [0.0, -15.2, 0.0],
        [28.4, -15.2, 0.0],
        [28.4, 0.0, 0.0],
    ];
    if back {
        pts.reverse();
    }
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0]
        .iter()
        .map(|k| k + shift)
        .collect();
    let n = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(weights)).unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// SD36: one ellipse written twice, the second traced back or its knots shifted, stays with
/// itself along the path its map pairs, to any radius (the gap is nought point for point);
/// the bounded pieces took ~2000 per proof at `1e-5`. A copy with its points rounded apart
/// stays within their largest gap; ends the map does not pair are bounded as before, and a
/// copy one control point off by more than the radius is not proved.
#[test]
fn one_curve_written_back_or_shifted_stays_with_itself() {
    let a = ellipse(false, 0.0);
    let back = ellipse(true, 0.0);
    let shifted = ellipse(false, -4.0);
    assert!(along(&a, &back, [0.0, 4.0], [4.0, 0.0], 0.0));
    assert!(along(&back, &a, [1.0, 3.0], [2.5, 1.5], 0.0));
    assert!(along(&shifted, &a, [-4.0, 0.0], [-0.0, 4.0], 0.0));
    assert!(along(&a, &a, [0.5, 0.5], [3.0, 3.0], 0.0));
    // traced the same way round, the reversed copy is the other side of the ellipse
    assert!(!along(&a, &back, [1.0, 1.0], [3.0, 3.0], 1e-5));
    // the same ends one way round, the pieces bounded as before: the whole ellipse against
    // a half of its reversal parts at once
    assert!(!along(&a, &back, [0.0, 4.0], [4.0, 2.0], 1e-5));
    let mut moved = ellipse(true, 0.0);
    if let Curve::Nurbs(n) = &mut moved {
        let mut pts = n.points().to_vec();
        pts[4][1] += 1e-3;
        let w = n.weights().map(<[f64]>::to_vec);
        *n = Arc::new(NurbsCurve::new(n.knot_vector().clone(), pts, w).unwrap());
    }
    assert!(!along(&a, &moved, [0.0, 4.0], [4.0, 0.0], 1e-6));
    // the plate's top rim against its section on the ring's wall: the same ellipse 1.6 up,
    // its heights a few ulps apart
    let lift = |c: &Curve, dz: &[f64]| {
        let Curve::Nurbs(n) = c else { unreachable!() };
        let pts = n
            .points()
            .iter()
            .zip(dz)
            .map(|(p, d)| [p[0], p[1], 1.6 + d])
            .collect();
        let w = n.weights().map(<[f64]>::to_vec);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(n.knot_vector().clone(), pts, w).unwrap(),
        ))
    };
    let rim = lift(&a, &[0.0; 9]);
    let section = lift(
        &back,
        &[
            4.4e-16, 2.2e-16, 0.0, -2.2e-16, 0.0, 2.2e-16, 4.4e-16, 6.7e-16, 4.4e-16,
        ],
    );
    assert!(along(&section, &rim, [0.0, 4.0], [4.0, 0.0], 1e-12));
    assert!(along(&rim, &section, [0.0, 4.0], [4.0, 0.0], 1e-12));
}

/// SD36: [`shared_basis_gap`] reads one ellipse against itself traced back or with its knots
/// shifted as nought apart over all of it, and a copy with one control point 1e-3 off as within
/// that point's move (the convex hull of the differences); a curve whose weights or knots are
/// not the other's, shifted or reversed, has no shared basis.
#[test]
fn a_shared_basis_bounds_a_copy_by_its_control_points() {
    use scx_curve::proximity::shared_basis_gap;
    let nurbs = |c: Curve| match c {
        Curve::Nurbs(n) => n,
        _ => unreachable!(),
    };
    let a = nurbs(ellipse(false, 0.0));
    assert_eq!(shared_basis_gap(&a, &nurbs(ellipse(true, 0.0))), Some(0.0));
    assert_eq!(
        shared_basis_gap(&a, &nurbs(ellipse(false, -4.0))),
        Some(0.0)
    );
    assert_eq!(shared_basis_gap(&a, &a), Some(0.0));
    let back = nurbs(ellipse(true, 0.0));
    let mut pts = back.points().to_vec();
    pts[4][1] += 1e-3;
    let w = back.weights().map(<[f64]>::to_vec);
    let moved = NurbsCurve::new(back.knot_vector().clone(), pts.clone(), w).unwrap();
    let gap = shared_basis_gap(&a, &moved).unwrap();
    assert!((1e-3..1e-3 * (1.0 + 1e-9)).contains(&gap), "{gap}");
    let heavier = NurbsCurve::new(
        back.knot_vector().clone(),
        back.points().to_vec(),
        Some(vec![1.0, 0.7, 1.0, 0.7, 1.0, 0.7, 1.0, 0.7, 1.0]),
    )
    .unwrap();
    assert_eq!(shared_basis_gap(&a, &heavier), None);
    let squeezed = NurbsCurve::new(
        KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.5, 2.5, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap(),
        back.points().to_vec(),
        back.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    assert_eq!(shared_basis_gap(&a, &squeezed), None);
}
