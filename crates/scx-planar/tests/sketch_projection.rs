// Written for solidcorex. Apache-2.0.
//! Truth tests for the plane-to-plane sketch projection core (research 86 IN3; the pin's
//! `curve::conic_projection` tests): a circle in a plane tilted by `a` projects to the
//! ellipse of semi-axes `r` and `r cos a`; parallel, edge-on and flipped planes are told
//! apart; points map through world space; linear images coalesce to their whole extent; a
//! circle's samples give its plane, and non-circles none. Arcs
//! and control splines project between planes (research 88 R10K2; the pin's
//! `conic_projection` tests in kernel and ops).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::Closure;
use scx_planar::{
    ControlSpline, Seg2, SketchImage, SketchPiece, SketchProjectionError, circle_plane,
    classify_control, coalesce_linear, line_or_point, one_arc_chain, plane_relation, project_arcs,
    project_beziers, project_ellipse, project_fit, project_points, split_spline_at,
};
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

/// [`scx_planar::classify_pieces`] under an unlimited budget and a clear stop.
fn classify_pieces(
    t: &Frame,
    pieces: &[SketchPiece],
    limit: usize,
    max: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let (mut b, s) = (
        scx_num::budget::Budget::unlimited(),
        scx_num::budget::Stop::new(),
    );
    scx_planar::classify_pieces(t, pieces, limit, max, &mut b, &s)
}

fn xy(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plane through `o` tilted by `a` about x.
fn tilted(o: Point3, a: f64) -> Frame {
    Frame::new(
        o,
        Vec3::new(0.0, -a.sin(), a.cos()),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_tilted_circle_projects_to_the_cosine_ellipse() {
    let a = 50f64.to_radians();
    let src = tilted(Point3::new(3.0, 4.0, 5.0), a);
    let img = project_ellipse(&src, [2.0, 2.0], &xy(0.0), 1e6)
        .unwrap()
        .unwrap();
    let SketchImage::Ellipse {
        centre,
        major,
        minor,
    } = img
    else {
        panic!()
    };
    assert_eq!(centre, Point2::new(3.0, 4.0));
    // Major along x (length 2), minor 2 cos a.
    assert!(((major - centre).length() - 2.0).abs() <= 1e-14);
    assert!((major.y - centre.y).abs() <= 1e-14);
    assert!((minor - 2.0 * a.cos()).abs() <= 1e-14);
    // An ellipse of semi-axes 3 (x) and 1 (y) seen square keeps them; a narrow image is no
    // ellipse; too large is refused.
    let img = project_ellipse(&xy(1.0), [1.0, 3.0], &xy(0.0), 1e6)
        .unwrap()
        .unwrap();
    let SketchImage::Ellipse { major, minor, .. } = img else {
        panic!()
    };
    assert!(
        (major.y.abs() - 3.0).abs() <= 1e-14
            && major.x.abs() <= 1e-14
            && (minor - 1.0).abs() <= 1e-15
    );
    let edge = tilted(Point3::ORIGIN, std::f64::consts::FRAC_PI_2);
    assert_eq!(project_ellipse(&edge, [2.0, 2.0], &xy(0.0), 1e6), Ok(None));
    assert_eq!(project_ellipse(&src, [0.0, 2.0], &xy(0.0), 1e6), Ok(None));
    assert_eq!(
        project_ellipse(&src, [2.0, 2.0], &xy(0.0), 4.0),
        Err(SketchProjectionError::OutOfRange)
    );
    assert_eq!(
        project_ellipse(&src, [2.0, 2.0], &xy(0.0), f64::NAN),
        Err(SketchProjectionError::OutOfRange)
    );
}

#[test]
fn plane_relations_and_point_maps() {
    let r = plane_relation(&xy(0.0), &xy(9.0));
    assert!(r.parallel && !r.edge_on && !r.flip);
    let down = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let r = plane_relation(&xy(0.0), &down);
    assert!(r.parallel && r.flip);
    let r = plane_relation(
        &tilted(Point3::ORIGIN, std::f64::consts::FRAC_PI_2),
        &xy(0.0),
    );
    assert!(!r.parallel && r.edge_on);
    // (1, 2) on the plane tilted 60 degrees is (1, 2 cos 60, 2 sin 60) in the world.
    let a = 60f64.to_radians();
    let p = project_points(
        &tilted(Point3::new(0.0, 0.0, 7.0), a),
        &xy(0.0),
        &[Point2::new(1.0, 2.0)],
    );
    assert!((p[0] - Point2::new(1.0, 2.0 * a.cos())).length() <= 1e-15);
}

#[test]
fn linear_images_coalesce_to_their_extent() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    assert_eq!(
        line_or_point(p(1.0, 1.0), p(1.0, 1.0 + 5e-8)),
        SketchImage::Point(p(1.0, 1.0))
    );
    assert_eq!(
        line_or_point(p(0.0, 0.0), p(2.0, 0.0)),
        SketchImage::Line(p(0.0, 0.0), p(2.0, 0.0))
    );
    // A retracing line and a point on it: the whole extent.
    let got = coalesce_linear(vec![
        SketchImage::Line(p(1.0, 1.0), p(3.0, 3.0)),
        SketchImage::Line(p(3.0, 3.0), p(0.0, 0.0)),
        SketchImage::Point(p(2.0, 2.0)),
    ]);
    assert_eq!(got.len(), 1);
    let SketchImage::Line(a, b) = got[0] else {
        panic!()
    };
    assert!((a - p(0.0, 0.0)).length() <= 1e-15 && (b - p(3.0, 3.0)).length() <= 1e-15);
    // Off one line: unchanged. All one point: the point.
    let off = vec![
        SketchImage::Line(p(0.0, 0.0), p(1.0, 0.0)),
        SketchImage::Point(p(0.5, 0.1)),
    ];
    assert_eq!(coalesce_linear(off.clone()), off);
    let same = vec![
        SketchImage::Point(p(4.0, 4.0)),
        SketchImage::Point(p(4.0, 4.0)),
    ];
    assert_eq!(coalesce_linear(same), vec![SketchImage::Point(p(4.0, 4.0))]);
}

#[test]
fn circle_samples_give_its_plane() {
    let a = 35f64.to_radians();
    let f = tilted(Point3::new(1.0, -2.0, 3.0), a);
    let on = |t: f64| {
        f.origin() + Vec3::from(f.x()) * (4.0 * t.cos()) + Vec3::from(f.y()) * (4.0 * t.sin())
    };
    // An open arc and a closed run.
    for (n, turn) in [(9usize, 2.0), (13, TAU)] {
        let s: Vec<Point3> = (0..n)
            .map(|k| on(turn * k as f64 / (n - 1) as f64))
            .collect();
        let g = circle_plane(&s).unwrap();
        assert!((g.origin() - f.origin()).length() <= 1e-13, "{n}");
        assert!(Vec3::from(g.z()).cross(f.z().into()).length() <= 1e-13);
        assert!((Vec3::from(g.x()) - Vec3::from(f.x())).length() <= 1e-13);
    }
    // Not a circle; too few; collinear.
    let mut s: Vec<Point3> = (0..9).map(|k| on(0.2 * k as f64)).collect();
    s[4] = s[4] + Vec3::new(0.0, 0.0, 1e-3);
    assert_eq!(circle_plane(&s), None);
    assert_eq!(circle_plane(&s[..3]), None);
    let line: Vec<Point3> = (0..5).map(|k| Point3::new(k as f64, 0.0, 0.0)).collect();
    assert_eq!(circle_plane(&line), None);
}

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3]) -> Frame {
    let (x, y) = (Vec3::new(x[0], x[1], x[2]), Vec3::new(y[0], y[1], y[2]));
    Frame::new(Point3::new(o[0], o[1], o[2]), x.cross(y), x).unwrap()
}

#[test]
fn a_short_certified_arc_far_from_the_origin_keeps_its_selected_sweep() {
    let source = frame([1e6, 0., 0.], [1., 0., 0.], [0., 1., 0.]);
    let target = frame([1e6, 0., 0.], [0.8, 0., 0.6], [0., 1., 0.]);
    let arc = Seg2::Arc {
        centre: Point2::new(0., 0.),
        radius: 1.,
        start: 0.,
        sweep: 0.0005,
    };
    let projected = project_arcs(&source, &target, &[arc], 1e9)
        .unwrap()
        .unwrap();
    assert_eq!(projected.len(), 1);
    let points = match &projected[0] {
        SketchImage::Segment(Seg2::Conic { a, apex, b, .. }) => vec![*a, *apex, *b],
        SketchImage::Spline { curve, .. } => curve
            .points()
            .iter()
            .map(|p| Point2::new(p[0], p[1]))
            .collect(),
        SketchImage::Line(a, b) => vec![*a, *b],
        other => panic!("a tiny selected arc must not become a full ellipse: {other:?}"),
    };
    let expected = |t: f64| {
        let w =
            source.origin() + Vec3::from(source.x()) * t.cos() + Vec3::from(source.y()) * t.sin();
        let d = w - target.origin();
        Point2::new(d.dot(Vec3::from(target.x())), d.dot(Vec3::from(target.y())))
    };
    assert!(points.first().unwrap().distance(expected(0.)) < 1e-7);
    assert!(points.last().unwrap().distance(expected(0.0005)) < 1e-7);
    assert!(points.iter().all(|p| p.distance(expected(0.)) < 0.001));
}

#[test]
fn a_full_certified_circle_projects_to_an_ellipse() {
    let source = frame([0., 0., 0.], [1., 0., 0.], [0., 1., 0.]);
    let target = frame([0., 0., 0.], [0.8, 0., 0.6], [0., 1., 0.]);
    let arc = Seg2::Arc {
        centre: Point2::new(0., 0.),
        radius: 5.,
        start: 0.,
        sweep: TAU,
    };
    let projected = project_arcs(&source, &target, &[arc], 1e9)
        .unwrap()
        .unwrap();
    let [
        SketchImage::Ellipse {
            centre,
            major,
            minor,
        },
    ] = projected.as_slice()
    else {
        panic!("{projected:?}");
    };
    assert_eq!(*centre, Point2::new(0., 0.));
    assert!((major.distance(*centre) - 5.).abs() < 1e-14);
    assert!((minor - 4.).abs() < 1e-14);
}

#[test]
fn representability_is_checked_before_a_projection_is_stored() {
    let pts = [Point2::new(1e10, 0.), Point2::new(1e10, 5.)];
    let got = classify_control(
        ControlSpline::Uniform {
            points: &pts,
            degree: 1,
        },
        1e10,
        true,
        1e9,
    );
    assert_eq!(got, Err(SketchProjectionError::OutOfRange));
}

fn half(start: f64) -> Seg2 {
    Seg2::Arc {
        centre: Point2::new(-35.0, 0.0),
        radius: 6.0,
        start,
        sweep: PI,
    }
}

/// A plane tilted 45 degrees about x, so a circle on XY is seen as an ellipse.
fn tilted45() -> Frame {
    frame([0.; 3], [1., 0., 0.], [0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2])
}

#[test]
fn two_identical_semicircles_are_not_a_full_circle() {
    assert!(!one_arc_chain(&[half(0.0), half(0.0)]));
    let got = project_arcs(&xy(0.), &tilted45(), &[half(0.0), half(0.0)], 1e6).unwrap();
    assert!(got.is_none(), "{got:?}");
    let gap = project_arcs(&xy(0.), &tilted45(), &[half(0.0), half(PI + 0.1)], 1e6).unwrap();
    assert!(gap.is_none(), "{gap:?}");
    assert!(!one_arc_chain(&[]));
    assert!(!one_arc_chain(&[Seg2::Line {
        a: Point2::new(0., 0.),
        b: Point2::new(1., 0.)
    }]));
}

#[test]
fn two_halves_end_to_end_are_the_whole_circle() {
    let got = project_arcs(&xy(0.), &tilted45(), &[half(0.0), half(PI)], 1e6).unwrap();
    assert!(
        matches!(got.as_deref(), Some([SketchImage::Ellipse { .. }])),
        "{got:?}"
    );
}

#[test]
fn a_circle_seen_edge_on_is_its_whole_diameter() {
    let xz = frame([0.; 3], [1., 0., 0.], [0., 0., 1.]);
    let got = project_arcs(&xy(0.), &xz, &[half(0.0), half(PI)], 1e6).unwrap();
    let Some([SketchImage::Line(a, b)]) = got.as_deref() else {
        panic!("{got:?}");
    };
    let (lo, hi) = (a.x.min(b.x), a.x.max(b.x));
    assert!(
        (lo + 41.0).abs() < 1e-9 && (hi + 29.0).abs() < 1e-9,
        "{a:?} {b:?}"
    );
    assert!(a.y.abs() < 1e-9 && b.y.abs() < 1e-9, "{a:?} {b:?}");
}

#[test]
fn control_splines_project_and_collapse_edge_on() {
    let piece = [
        Point2::new(0., 0.),
        Point2::new(1., 2.),
        Point2::new(3., -1.),
        Point2::new(4., 0.),
    ];
    // Parallel planes keep the spline; edge-on, its controls fall on one line.
    let kept = project_beziers(&xy(0.), &xy(3.), &[piece], true, 1e9).unwrap();
    let [SketchImage::Spline { curve, uniform }] = kept.as_slice() else {
        panic!("{kept:?}");
    };
    assert_eq!(*uniform, Some(3));
    assert_eq!(curve.points()[1], [1., 2.]);
    let xz = frame([0.; 3], [1., 0., 0.], [0., 0., 1.]);
    let flat = project_beziers(&xy(0.), &xz, &[piece], true, 1e9).unwrap();
    let [SketchImage::Line(a, b)] = flat.as_slice() else {
        panic!("{flat:?}");
    };
    assert!(a.x <= 0. && b.x >= 4. && b.x < 4. + 1e-9, "{a:?} {b:?}");
    let fit = [
        Point2::new(0., 0.),
        Point2::new(1., 1.),
        Point2::new(2., 0.),
        Point2::new(3., 1.),
    ];
    let kept = project_fit(&xy(0.), &xy(1.), &fit, Closure::Open, 500, true, 1e9).unwrap();
    assert!(matches!(
        kept.as_slice(),
        [SketchImage::Spline { uniform: None, .. }]
    ));
    let pieces = [
        SketchPiece::Seg(Seg2::Line {
            a: Point2::new(0., 0.),
            b: Point2::new(1., 0.),
        }),
        SketchPiece::Seg(Seg2::Cubic {
            p0: Point2::new(1., 0.),
            p1: Point2::new(2., 0.),
            p2: Point2::new(3., 0.),
            p3: Point2::new(4., 0.),
        }),
    ];
    let joined = classify_pieces(&xy(0.), &pieces, 500, 1e9).unwrap();
    assert!(
        matches!(joined.as_slice(), [SketchImage::Line(..)]),
        "{joined:?}"
    );
}

#[test]
fn a_native_spline_loses_its_joint_copies_and_keeps_its_ends() {
    let points: Vec<Point2> = (0..7)
        .map(|i| Point2::new(i as f64, (i as f64 * 0.9).sin()))
        .collect();
    let plain = scx_planar::control_spline::uniform_spline(&points, 3).unwrap();
    // Two more copies of an interior knot: the same curve, two more controls.
    let u = plain.knot_vector().knots()[5];
    let padded = plain.insert_knot(u, 2).unwrap();
    assert_eq!(padded.points().len(), plain.points().len() + 2);
    let got = classify_pieces(&xy(0.), &[SketchPiece::Spline(padded.clone())], 500, 1e9).unwrap();
    let [
        SketchImage::Spline {
            curve,
            uniform: None,
        },
    ] = got.as_slice()
    else {
        panic!("{got:?}");
    };
    assert_eq!(curve.points().len(), plain.points().len());
    assert_eq!(curve.points().first(), plain.points().first());
    assert_eq!(curve.points().last(), plain.points().last());
    // A rational spline is kept as it is.
    let w = vec![1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    let rational = scx_nurbs::NurbsCurve::new(
        padded.knot_vector().clone(),
        padded.points().to_vec(),
        Some(w),
    )
    .unwrap();
    let got = classify_pieces(&xy(0.), &[SketchPiece::Spline(rational)], 500, 1e9).unwrap();
    let [SketchImage::Spline { curve, .. }] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert_eq!(curve.points().len(), padded.points().len());
    // A limit cuts it.
    let got = classify_pieces(&xy(0.), &[SketchPiece::Spline(padded)], 4, 1e9).unwrap();
    assert!(got.len() > 1);
}

/// The pin's `a_merged_spline_cuts_back_into_its_saved_pieces`
/// (`curve/spline_projection.rs` tests): a saved joint cuts the merged spline back there.
#[test]
fn a_merged_spline_cuts_back_into_its_saved_pieces() {
    let points: Vec<Point2> = (0..9)
        .map(|i| Point2::new(i as f64, (i as f64 * 0.9).sin()))
        .collect();
    let merged = scx_planar::control_spline::uniform_spline(&points, 3).unwrap();
    let u = merged.knot_vector().knots()[6];
    let p = merged.point(u, scx_nurbs::Approach::Below).unwrap();
    let joint = Point2::new(p[0], p[1]);
    let pieces = split_spline_at(&merged, &[joint], 1e-9).unwrap().unwrap();
    let [head, tail] = pieces.as_slice() else {
        panic!("{pieces:?}");
    };
    assert_eq!(head.points().first(), merged.points().first());
    assert_eq!(tail.points().last(), merged.points().last());
    let end = head.points().last().unwrap();
    assert!(Point2::new(end[0], end[1]).distance(joint) < 1e-9);
    assert_eq!(head.points().last(), tail.points().first());
    let (lo, hi) = (merged.domain().min(), merged.domain().max());
    assert_eq!((head.domain().min(), head.domain().max()), (lo, u));
    // The pieces are the spline: points along each match it at the same parameter.
    for (piece, (a, b)) in [(head, (lo, u)), (tail, (u, hi))] {
        for i in 0..=100 {
            let t = a + (b - a) * f64::from(i) / 100.0;
            let (x, y) = (
                piece.point(t, scx_nurbs::Approach::Above).unwrap(),
                merged.point(t, scx_nurbs::Approach::Above).unwrap(),
            );
            assert!(Point2::new(x[0], x[1]).distance(Point2::new(y[0], y[1])) < 1e-9);
        }
    }
    // A held end a little off the knot (the edge moved) still cuts at the nearest knot.
    let near = Point2::new(joint.x + 1e-4, joint.y);
    let moved = split_spline_at(&merged, &[near], 1e-3).unwrap().unwrap();
    assert_eq!(moved, pieces);
    // Two joints cut three pieces, in order, whatever order they are given in.
    let v = merged.knot_vector().knots()[4];
    let q = merged.point(v, scx_nurbs::Approach::Below).unwrap();
    let three = split_spline_at(&merged, &[joint, Point2::new(q[0], q[1])], 1e-9)
        .unwrap()
        .unwrap();
    assert_eq!(three.len(), 3);
    assert_eq!(three[1].domain().min(), v);
    // An end of the spline, or a point away from it, cuts nothing.
    let start = merged.points()[0];
    assert!(
        split_spline_at(&merged, &[Point2::new(start[0], start[1])], 1e-9)
            .unwrap()
            .is_none()
    );
    assert!(
        split_spline_at(&merged, &[Point2::new(0.0, 5.0)], 1e-9)
            .unwrap()
            .is_none()
    );
    assert!(split_spline_at(&merged, &[joint], f64::NAN).is_err());
    assert!(split_spline_at(&merged, &[joint], 0.0).is_err());
}

/// The pin's `hermite_ellipse` (`curve/spline_projection.rs` tests): the ellipse of
/// semi-axes 30 and 18 as `pieces` cubic Hermite pieces, C1 at each station, on knots at the
/// stations' angles.
fn hermite_ellipse(pieces: usize) -> scx_nurbs::NurbsCurve<2> {
    let at = |t: f64| [30.0 * t.cos(), 18.0 * t.sin()];
    let speed = |t: f64| [-30.0 * t.sin(), 18.0 * t.cos()];
    let step = TAU / pieces as f64;
    let mut points = vec![at(0.0)];
    let mut knots = vec![0.0; 4];
    for i in 0..pieces {
        let (a, b) = (i as f64 * step, (i + 1) as f64 * step);
        let (pa, pb) = (at(a), if i + 1 == pieces { at(0.0) } else { at(b) });
        let (da, db) = (speed(a), speed(b));
        points.push([pa[0] + da[0] * step / 3.0, pa[1] + da[1] * step / 3.0]);
        points.push([pb[0] - db[0] * step / 3.0, pb[1] - db[1] * step / 3.0]);
        points.push(pb);
        knots.extend([(i + 1) as f64 * step; 3]);
    }
    knots.truncate(knots.len() - 3);
    knots.extend([TAU; 4]);
    scx_nurbs::NurbsCurve::new(scx_nurbs::KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

fn at2(c: &scx_nurbs::NurbsCurve<2>, t: f64) -> Point2 {
    let p = c.point(t, scx_nurbs::Approach::Above).unwrap();
    Point2::new(p[0], p[1])
}

/// The pin's `a_merged_spline_cuts_back_into_its_saved_pieces`, its re-read part (#27512):
/// the same curve re-read on other knots (its stations moved) has no knot near a saved
/// joint, so the joint cuts it at its nearest point, exactly there, within the distance.
#[test]
fn a_saved_joint_no_knot_passes_cuts_at_its_nearest_point() {
    let source = hermite_ellipse(40);
    // The point at station 25, where a saved split met.
    let u = source.knots()[4 + 3 * 24];
    let joint = at2(&source, u);
    let other = hermite_ellipse(37);
    let off_knot = split_spline_at(&other, &[joint], 1e-3).unwrap().unwrap();
    let [h2, t2] = off_knot.as_slice() else {
        panic!("{off_knot:?}");
    };
    assert_eq!(h2.points().last(), t2.points().first());
    let cut = *h2.points().last().unwrap();
    // the ellipse's pieces lie within about 1e-5 of it at 37 stations: the cut is on the
    // curve, nearest the saved joint, so within that of it
    assert!(
        Point2::new(cut[0], cut[1]).distance(joint) < 1e-4,
        "{cut:?} against {joint:?}"
    );
    let u2 = h2.domain().max();
    assert!(!other.knots().contains(&u2), "cut between knots");
    assert!(at2(h2, u2).distance(at2(&other, u2)) < 1e-12);
    // The pieces are the curve: points along each match it at the same parameter.
    for (piece, (a, b)) in [(h2, (0.0, u2)), (t2, (u2, TAU))] {
        for i in 0..=100 {
            let t = a + (b - a) * f64::from(i) / 100.0;
            assert!(at2(piece, t).distance(at2(&other, t)) < 1e-9);
        }
    }

    // Truth: a point of the curve between its knots cuts it at that parameter; one moved
    // off it along the normal by less than the distance cuts at the same foot; one moved
    // by more cuts nothing.
    let k = other.knots();
    let (a, b) = (k[4 + 3 * 10], k[4 + 3 * 11]);
    let t = a + 0.37 * (b - a);
    let on = at2(&other, t);
    let d = other.derivs::<2>(t, scx_nurbs::Approach::Above).unwrap()[1];
    let len = d[0].hypot(d[1]);
    let normal = [-d[1] / len, d[0] / len];
    // tol = rel (1 + extent): extent 60 here
    let tol = 1e-3 * 61.0;
    let cut_at = |q: Point2| {
        split_spline_at(&other, &[q], 1e-3)
            .unwrap()
            .map(|p| p[0].domain().max())
    };
    let exact = cut_at(on).unwrap();
    assert!((exact - t).abs() < 1e-9, "{exact} against {t}");
    let near = Point2::new(on.x + 0.5 * tol * normal[0], on.y + 0.5 * tol * normal[1]);
    let moved = cut_at(near).unwrap();
    assert!((moved - t).abs() < 1e-7, "{moved} against {t}");
    let far = Point2::new(on.x + 2.0 * tol * normal[0], on.y + 2.0 * tol * normal[1]);
    assert_eq!(cut_at(far), None);
}
