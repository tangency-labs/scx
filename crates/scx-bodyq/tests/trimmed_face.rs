// Written for solidcorex. Apache-2.0.
//! A face read on its surface and trims (PF1397): ported from solidcore 303f928276's
//! `measure.rs` tests `trimmed_face_spans_keep_both_sides_of_a_round_hole` and
//! `trimmed_face_samples_curvature_and_outward_normal_on_a_cylinder`, with the box's
//! rectangular trim, the refusals and a sphere's poles.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;

use std::sync::Arc;

use along_common::doc;
use scx_bodyq::{BodyqError, BodyqRefusal, Running, iso_pieces, trimmed_face};
use scx_brep::{
    Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, UseGeom,
    VertexRecord,
};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Hole, Span, block, cylinder, extrude, plate, sphere};
use scx_testkit::bodies::pole_patch;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn spans(f: &scx_bodyq::TrimmedFace<'_>, u: f64) -> Vec<[f64; 2]> {
    f.v_spans(u, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .iter()
        .map(|s| [s.min(), s.max()])
        .collect()
}

#[test]
fn trimmed_face_spans_keep_both_sides_of_a_round_hole() {
    let hole = Hole {
        centre: [5.0, 5.0],
        radius: 2.0,
    };
    let m = plate(&Frame::WORLD, [10.0, 10.0], mm(1.0), &[hole], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.end).unwrap();
    let b = f.uv_bounds();
    let u = b.mid().x;
    let s = spans(&f, u);
    let [[low, near_hole], [far_hole, high]] = s.as_slice() else {
        panic!("expected two spans, got {s:?}");
    };
    for v in [*near_hole, *far_hole] {
        let x = f.sample(Point2::new(u, v)).unwrap();
        let (dx, dy) = (x.point.x - 5.0, x.point.y - 5.0);
        assert!((dx * dx + dy * dy - 4.0).abs() < 4e-6, "{x:?}");
        assert!((x.point.z - 1.0).abs() < 1e-9, "{x:?}");
        assert!((x.jacobian - 1.0).abs() < 1e-9, "{x:?}");
        assert!(x.normal.unwrap().z > 1.0 - 1e-9, "{x:?}");
    }
    assert!((near_hole - low - 3.0).abs() < 1e-6, "{s:?}");
    assert!((high - far_hole - 3.0).abs() < 1e-6, "{s:?}");
    // Four sides and the hole's circle, three points each.
    let pts = f.boundary_samples(3, &Stop::new()).unwrap();
    assert_eq!(pts.len(), 5 * 3, "{pts:?}");
    // Past the hole, one span across the plate.
    let side = spans(&f, b.min().x + 1.0);
    assert_eq!(side.len(), 1, "{side:?}");
    assert!((side[0][1] - side[0][0] - 10.0).abs() < 1e-9, "{side:?}");
}

#[test]
fn trimmed_face_samples_curvature_and_outward_normal_on_a_cylinder() {
    let m = cylinder(&Frame::WORLD, mm(6.0), mm(4.0), &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.wall).unwrap();
    let b = f.uv_bounds();
    let (umin, umax) = (b.min().x, b.max().x);
    for fraction in [0.2, 0.4, 0.6] {
        let u = umin + fraction * (umax - umin);
        let s = spans(&f, u);
        let [[lo, hi]] = s.as_slice() else {
            panic!("expected a single span, got {s:?}");
        };
        let x = f.sample(Point2::new(u, 0.5 * (lo + hi))).unwrap();
        let p = x.point;
        assert!((p.x * p.x + p.y * p.y - 36.0).abs() < 1.2e-8, "{x:?}");
        assert!((p.z - 2.0).abs() < 1e-9, "{x:?}");
        let n = x.normal.unwrap();
        assert!((n.x - p.x / 6.0).abs() < 1e-9, "{x:?}");
        assert!((n.y - p.y / 6.0).abs() < 1e-9, "{x:?}");
        assert!(n.z.abs() < 1e-9, "{x:?}");
        assert!(x.jacobian > 0.0, "{x:?}");
    }
}

#[test]
fn a_rectangular_trim_is_its_whole_box_and_a_bottom_faces_down() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.bottom).unwrap();
    let b = f.uv_bounds();
    let u = b.mid().x;
    assert_eq!(spans(&f, u), vec![[b.min().y, b.max().y]]);
    assert!(spans(&f, b.max().x + 1.0).is_empty());
    let x = f.sample(b.mid()).unwrap();
    assert!(x.normal.unwrap().z < -1.0 + 1e-12, "{x:?}");
    assert!((x.point.z).abs() < 1e-12, "{x:?}");
    let pts = f.boundary_samples(2, &Stop::new()).unwrap();
    assert_eq!(pts.len(), 4 * 2);
    // Each use's samples start where the one before ended: the trims run in their sense.
    for w in pts.chunks(2).collect::<Vec<_>>().windows(2) {
        assert!(w[0][1].distance(w[1][0]) < 1e-12, "{pts:?}");
    }
}

#[test]
fn bad_requests_are_refused() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.top).unwrap();
    for n in [0, 1, 258] {
        assert_eq!(
            f.boundary_samples(n, &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Items {
                given: usize::from(n)
            }))
        );
    }
    assert_eq!(
        f.v_spans(f64::NAN, &mut Budget::unlimited(), &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        f.sample(Point2::new(f64::INFINITY, 0.0)),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    let c = cylinder(&Frame::WORLD, mm(6.0), mm(4.0), &doc()).unwrap();
    let wall = trimmed_face(&c.body, c.faces.wall).unwrap();
    // A cylinder's u is periodic; its v is a line: every parameter is in its domain.
    assert!(wall.sample(Point2::new(100.0, -50.0)).is_ok());
    let s = sphere(&Frame::WORLD, mm(3.0), &doc()).unwrap();
    let face = s.faces.face;
    let ball = trimmed_face(&s.body, face).unwrap();
    // Past the sphere's latitude range.
    assert_eq!(
        ball.sample(Point2::new(0.0, 4.0)),
        Err(BodyqError::Refused(BodyqRefusal::OutOfRange))
    );
}

#[test]
fn a_sphere_has_no_area_at_its_poles_and_its_normal_there_points_out() {
    let s = sphere(&Frame::WORLD, mm(3.0), &doc()).unwrap();
    let face = s.faces.face;
    let f = trimmed_face(&s.body, face).unwrap();
    let b = f.uv_bounds();
    for v in [b.min().y, b.max().y] {
        let x = f.sample(Point2::new(b.mid().x, v)).unwrap();
        assert!(x.jacobian.abs() < 1e-12, "{x:?}");
        let n = x.normal.unwrap();
        assert!(
            (n.z.abs() - 1.0).abs() < 1e-12 && n.z * x.point.z > 0.0,
            "{x:?}"
        );
    }
    let s = spans(&f, b.mid().x);
    assert_eq!(s.len(), 1, "{s:?}");
}

/// The pole patch of degree `n` ([`pole_patch`]) and its NURBS face, read on its trims.
fn pole_face_sample(n: usize, v: f64) -> scx_bodyq::FaceSample {
    let doc = scx_brep::Document::default();
    let (d, _) = pole_patch(n, &doc).unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    let f = trimmed_face(&body, face).unwrap();
    f.sample(Point2::new(0.0, v)).unwrap()
}

/// At a pole of order three the normal is the certified limit, `-e_x` out of the solid,
/// owing nothing; at one of order four the limit cannot be read and the normal is the pin's
/// `evaluate_normal_at_singularity` mean (the face's `S_u x S_v` along `u = 1/100`, in closed
/// form `(-1, 0, 4u^3)` normalised, the same at every sample), owed `PoleNormalMean`.
#[test]
fn a_pole_normal_is_the_limit_or_the_pins_mean_marked_sampled() {
    for v in [0.0, 0.5, 1.0] {
        let x = pole_face_sample(3, v);
        assert!(x.jacobian.abs() < 1e-12, "{x:?}");
        let n = x.normal.unwrap();
        assert!((n.x + 1.0).abs() < 1e-12, "{x:?}");
        assert_eq!(x.normal_owed, None);
        let x = pole_face_sample(4, v);
        let n = x.normal.unwrap();
        let u: f64 = 0.01;
        let c = Vec3::new(-1.0, 0.0, 4.0 * u * u * u);
        let want = c / c.length();
        assert!(
            (n.x - want.x).abs() + n.y.abs() + (n.z - want.z).abs() < 1e-15,
            "{x:?}"
        );
        assert_eq!(x.normal_owed, Some(Owed::PoleNormalMean));
    }
}

/// A quarter ring of radii `r` and `2 r` about `(c, c)`, from the x axis a quarter turn on,
/// 1 thick: the body and its top.
fn quarter_ring(r: f64, c: f64) -> (scx_brep::Brep, scx_brep::FaceId) {
    let at = |x: f64, y: f64| Point2::new(c + x, c + y);
    let arc = |start, end, sense| Segment::Arc {
        centre: at(0.0, 0.0),
        start,
        end,
        sense,
    };
    let line = |start, end| Segment::Line { start, end };
    let (a, b) = (at(2.0 * r, 0.0), at(0.0, 2.0 * r));
    let (d, e) = (at(0.0, r), at(r, 0.0));
    let outer = vec![
        arc(a, b, Sense::Forward),
        line(b, d),
        arc(d, e, Sense::Reversed),
        line(e, a),
    ];
    let doc = doc();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(1.0));
    let m = extrude(&region, &Frame::WORLD, span, &doc).unwrap();
    (m.body, m.faces.end)
}

/// The line that touches the ring's inner arc at the arc's own end, and lines a few floats
/// beside it: one span, from the side on the axis to the outer arc at `r sqrt(3)`, within 1000
/// units of work, along `u` and along `v`. The arc's parameter is 0 there, where a
/// halving to adjacent floats has no practical end, and its enclosure at the radius is wider
/// than the rounding of the face's largest coordinate.
#[test]
fn a_line_that_touches_an_arc_at_its_start_is_one_span() {
    for (r, c) in [
        (0.01, 0.0),
        (2.0, 0.0),
        (3.0, 0.0),
        (10.0, 0.0),
        (1000.0, 0.0),
        (2.0, 500.0),
    ] {
        let (body, face) = quarter_ring(r, c);
        let f = trimmed_face(&body, face).unwrap();
        let mut beside = vec![c + r];
        for _ in 0..3 {
            beside.insert(0, beside[0].next_down());
            beside.push(beside[beside.len() - 1].next_up());
        }
        // A line `k` floats off the touch meets the arc up to `sqrt(2 r k ulp)` from its end.
        let off = (2.0 * r * 64.0 * f64::EPSILON * (c + r)).sqrt();
        for at in beside {
            let mut budget = Budget::new(1000);
            let got = f.v_spans(at, &mut budget, &Stop::new()).unwrap();
            let [s] = got.as_slice() else {
                panic!("r {r} c {c} at {at}: {got:?}");
            };
            assert!((s.min() - c).abs() <= off, "r {r} c {c} at {at}: {s:?}");
            let far = c + r * 3.0_f64.sqrt();
            assert!((s.max() - far).abs() <= off, "r {r} c {c} at {at}: {s:?}");
            for running in [Running::U, Running::V] {
                let mut budget = Budget::new(1000);
                let got = iso_pieces(&body, face, running, at, &mut budget, &Stop::new()).unwrap();
                let [p] = got.as_slice() else {
                    panic!("r {r} c {c} {running:?} at {at}: {got:?}");
                };
                assert!((p.span.min() - c).abs() <= off, "{running:?} {p:?}");
                assert!((p.span.max() - far).abs() <= off, "{running:?} {p:?}");
            }
        }
    }
}

/// A flat sheet whose outline holds a spline with a first knot span of `h` in a range of 1, out from
/// `(0, 0)` to `u = 2` and back to `(0, 4)` over that span and on to `(-2, 6)`; and an arc of
/// radius 3 about `(-1.5, -3)` from `(1.5, -3)`, its parameter 0, a quarter turn on.
fn bulged_sheet(h: f64) -> (scx_brep::Brep, scx_brep::FaceId) {
    let flat = |[x, y]: [f64; 2]| Point3::new(x, y, 0.0);
    let corners = [
        [0.0, 0.0],
        [-2.0, 6.0],
        [-2.0, -3.0],
        [1.5, -3.0],
        [-1.5, 0.0],
    ];
    let side = |i: usize| -> (Curve, Curve2, [f64; 2]) {
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, h, h, 1.0, 1.0, 1.0]).unwrap();
        let (from, to) = (corners[i], corners[(i + 1) % 5]);
        match i {
            0 => {
                let poles = [[0.0, 0.0], [4.0, 2.0], [0.0, 4.0], [-1.0, 5.0], [-2.0, 6.0]];
                let on = poles.map(|[x, y]| [x, y, 0.0]);
                let edge = NurbsCurve::<3>::new(knots(), on.to_vec(), None).unwrap();
                let trim = NurbsCurve::<2>::new(knots(), poles.to_vec(), None).unwrap();
                let (edge, trim) = (Curve::Nurbs(Arc::new(edge)), Curve2::Nurbs(Arc::new(trim)));
                (edge, trim, [0.0, 1.0])
            }
            3 => {
                let centre = [-1.5, -3.0];
                let frame = Frame::new(flat(centre), Vec3::Z, Vec3::X).unwrap();
                let edge = Circle::new(frame, mm(3.0), Sense::Forward).unwrap();
                let frame = Frame2::new(Point2::new(-1.5, -3.0), Vec2::new(1.0, 0.0)).unwrap();
                let trim = Circle2::new(frame, mm(3.0), Sense::Forward).unwrap();
                let quarter = core::f64::consts::FRAC_PI_2;
                (Curve::Circle(edge), Curve2::Circle(trim), [0.0, quarter])
            }
            _ => {
                let (a, b) = (flat(from), flat(to));
                let long = (b - a).length();
                let edge = Curve::Line(Line::new(a, (b - a) * (1.0 / long)).unwrap());
                let (dx, dy) = (to[0] - from[0], to[1] - from[1]);
                let along = Vec2::new(dx / long, dy / long);
                let trim = Line2::new(Point2::new(from[0], from[1]), along).unwrap();
                (edge, Curve2::Line(trim), [0.0, long])
            }
        }
    };
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let at = corners.map(|c| d.add_vertex(VertexRecord::new(flat(c))).unwrap());
    let mut uses = Vec::new();
    for i in 0..5 {
        let (curve, trim, [a, b]) = side(i);
        let interval = Extent1d::new(a, b).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        let edge = d
            .add_edge(EdgeGeom::new(shape, [at[i], at[(i + 1) % 5]]))
            .unwrap();
        let geom = UseGeom::Pcurve {
            curve: trim,
            interval,
        };
        uses.push(EdgeUse::new(edge, Sense::Forward, geom));
    }
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let face = FaceRecord::new(plane, [outside, outside], vec![LoopRecord::new(uses)]);
    d.add_face(face).unwrap();
    let (body, _) = d.finish(&doc()).map_err(|u| u.cause).unwrap();
    let face = body.faces().next().unwrap().id();
    (body, face)
}

/// The line `u = 1.5` across that sheet touches the arc at its start and crosses the bulge at
/// `v = 1` and `3`, 2 apart inside the short knot span: it is inside between them only.
#[test]
fn a_line_across_a_short_knot_span_is_inside_between_its_two_crossings() {
    // `f64::from_bits((1023 - e) << 52)` is 2^-e
    for e in [1_u64, 20, 44, 52, 60, 80, 100, 101, 103, 104, 106, 119] {
        let (body, face) = bulged_sheet(f64::from_bits((1023 - e) << 52));
        let f = trimmed_face(&body, face).unwrap_or_else(|x| panic!("2^-{e}: {x}"));
        let mut budget = Budget::new(1000);
        let got = f.v_spans(1.5, &mut budget, &Stop::new()).unwrap();
        let [s] = got.as_slice() else {
            panic!("2^-{e}: {got:?}");
        };
        assert!((s.min() - 1.0).abs() < 1e-14, "2^-{e}: {s:?}");
        assert!((s.max() - 3.0).abs() < 1e-14, "2^-{e}: {s:?}");
    }
}
