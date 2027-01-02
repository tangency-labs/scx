// Written for solidcorex. Apache-2.0. The first three tests port solidcore's
// `query/api_queries.rs` tests of `closest_to_members` with a curve probe; their
// expectations are the closed forms the pin's comments state.
//! `curve_contact`: the least distance from a curve to chosen faces and edges, against
//! closed forms (circles, a block's faces, a cylinder's wall).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_bodyq::{BodyqError, BodyqRefusal, ContactError, CurveGap, curve_contact};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};
use scx_surface::{Aim, Short, Surface};
use scx_testkit::bodies::made::{block, cylinder, wire};

const AIM: Aim = Aim::Width(1e-10);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// A cylinder of `radius` standing on the plane z = `z` about the z axis, and its bottom rim:
/// the whole circle of `radius` about (0, 0, `z`).
fn rim(radius: f64, z: f64) -> (Brep, EdgeId) {
    let m = cylinder(
        &at(pt(0.0, 0.0, z)),
        mm(radius),
        mm(10.0),
        &Document::default(),
    )
    .unwrap();
    let e = m
        .body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.frame().origin().z - z).abs() < 1e-12,
            _ => false,
        })
        .unwrap()
        .id();
    (m.body, e)
}

/// The arc of `radius` about `center` over the angles `from..to` (degrees from +x,
/// counterclockwise), in an xy plane.
fn arc(center: Point3, radius: f64, [from, to]: [f64; 2]) -> (Curve, Extent1d) {
    let c = Circle::new(at(center), mm(radius), Sense::Forward).unwrap();
    let over = Extent1d::new(from.to_radians(), to.to_radians()).unwrap();
    (Curve::Circle(c), over)
}

/// The segment from `p` to `q`, over its length.
fn segment(p: Point3, q: Point3) -> (Curve, Extent1d) {
    let d = q - p;
    let len = d.length();
    let line = Line::new(p, d * (1.0 / len)).unwrap();
    (Curve::Line(line), Extent1d::new(0.0, len).unwrap())
}

fn measure(
    (curve, over): &(Curve, Extent1d),
    body: &Brep,
    faces: &[FaceId],
    edges: &[EdgeId],
) -> CurveGap {
    curve_contact(
        curve,
        *over,
        body,
        faces,
        edges,
        AIM,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The arc against the whole circle, as the pin's `arc_to_circle` measures it.
fn arc_to_circle(
    center: Point3,
    radius: f64,
    angles: [f64; 2],
    whole_radius: f64,
    z: f64,
) -> CurveGap {
    let (body, e) = rim(whole_radius, z);
    measure(&arc(center, radius, angles), &body, &[], &[e])
}

/// The gap is `d` to within the aim, and the witness's points are `d` apart.
fn gap_is(c: &CurveGap, d: f64) {
    assert!(
        c.gap.lower() <= d + 1e-12 && d - 1e-10 <= c.gap.upper(),
        "{c:?}"
    );
    assert!((c.gap.upper() - d).abs() <= 1e-9, "{c:?}");
    let w = c.witness.unwrap();
    assert!(
        (w.on_curve.distance(w.on_body.point) - d).abs() <= 1e-9,
        "{c:?}"
    );
}

/// A half circle of radius 35 about the centre of a circle of radius 20 is 15 from it,
/// at points on both.
#[test]
fn concentric_circles_are_their_radii_apart() {
    let c = arc_to_circle(pt(0.0, 0.0, 5.0), 35.0, [0.0, 180.0], 20.0, 5.0);
    gap_is(&c, 15.0);
    let w = c.witness.unwrap();
    let radius = |p: Point3| fmath::hypot(p.x, p.y);
    assert!((radius(w.on_curve) - 35.0).abs() <= 1e-9, "{c:?}");
    assert!((radius(w.on_body.point) - 20.0).abs() <= 1e-9, "{c:?}");
    assert!(w.on_curve.y >= -1e-9, "{c:?}");
    assert!(matches!(
        w.on_body.entity,
        Entity::Edge(_) | Entity::Vertex(_)
    ));
}

/// The radius 35 arc moved 2 up, over its lower left quarter, against the radius 20 circle:
/// a point P of the circle is 35 - |P - C| from the arc's circle, largest |P - C| at
/// P = (0, -20), whose nearest arc point is the arc's end (0, -33): 13 apart.
#[test]
fn shifted_circles_are_nearest_at_their_lowest_points() {
    let c = arc_to_circle(pt(0.0, 2.0, 0.0), 35.0, [180.0, 270.0], 20.0, 0.0);
    gap_is(&c, 13.0);
    let w = c.witness.unwrap();
    assert!(
        w.on_body.point.distance(pt(0.0, -20.0, 0.0)) <= 1e-6,
        "{c:?}"
    );
    assert!(w.on_curve.distance(pt(0.0, -33.0, 0.0)) <= 1e-6, "{c:?}");
    assert!((w.at - 270f64.to_radians()).abs() <= 1e-6, "{c:?}");
}

/// A radius 10 arc about (40, 0) over 0°..170° against the radius 10 circle about the
/// origin: the circles come nearest at 180° on the arc's circle, past its end, and a point
/// at angle t of the arc is sqrt(1700 + 800 cos t) - 10 from the circle, least at the end
/// E (t = 170°), with the circle's point 10 E / |E|.
#[test]
fn an_arc_past_its_end_is_nearest_at_the_end() {
    let end = 170f64.to_radians();
    let c = arc_to_circle(pt(40.0, 0.0, 0.0), 10.0, [0.0, 170.0], 10.0, 0.0);
    let e = pt(40.0 + 10.0 * fmath::cos(end), 10.0 * fmath::sin(end), 0.0);
    let reach = (1700.0 + 800.0 * fmath::cos(end)).sqrt();
    gap_is(&c, reach - 10.0);
    let w = c.witness.unwrap();
    assert!(w.on_curve.distance(e) <= 1e-9, "{c:?}");
    assert_eq!(w.at, end, "{c:?}");
    let near = pt(e.x * 10.0 / reach, e.y * 10.0 / reach, 0.0);
    assert!(w.on_body.point.distance(near) <= 1e-6, "{c:?}");
}

/// A segment over a block's top face (z = 4 over 10 by 6) is its height above it; one
/// reaching past the face is nearest at the face's edge; one through the block touches.
#[test]
fn a_segment_over_a_face_is_its_height_or_reaches_the_edge() {
    let m = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let top = [m.faces.top];
    let c = measure(
        &segment(pt(2.0, 2.0, 9.0), pt(8.0, 4.0, 9.0)),
        &m.body,
        &top,
        &[],
    );
    gap_is(&c, 5.0);
    assert_eq!(c.witness.unwrap().on_body.entity, Entity::Face(m.faces.top));
    // falling from (14, 3, 8) to (12, 3, 6): its lower end is nearest the edge x = 10 at
    // (10, 3, 4), sqrt(2^2 + 2^2) away
    let c = measure(
        &segment(pt(14.0, 3.0, 8.0), pt(12.0, 3.0, 6.0)),
        &m.body,
        &top,
        &[],
    );
    gap_is(&c, 8f64.sqrt());
    let w = c.witness.unwrap();
    assert!(
        w.on_body.point.distance(pt(10.0, 3.0, 4.0)) <= 1e-6,
        "{c:?}"
    );
    assert!(w.on_curve.distance(pt(12.0, 3.0, 6.0)) <= 1e-9, "{c:?}");
    // straight down through the top
    let c = measure(
        &segment(pt(5.0, 3.0, 9.0), pt(5.0, 3.0, 1.0)),
        &m.body,
        &top,
        &[],
    );
    assert!(c.gap.upper() <= 1e-9, "{c:?}");
}

/// A segment beside a cylinder's wall, level with it, is the gap to the wall; above the
/// wall it is nearest the top rim.
#[test]
fn a_segment_beside_a_wall_is_its_gap_to_the_wall_or_the_rim() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &Document::default()).unwrap();
    let wall = [m.faces.wall];
    // along x at y = 20, z = 5: nearest at (0, 20, 5), 17 from the wall
    let c = measure(
        &segment(pt(-5.0, 20.0, 5.0), pt(5.0, 20.0, 5.0)),
        &m.body,
        &wall,
        &[],
    );
    gap_is(&c, 17.0);
    // the same at z = 10: nearest the rim point (0, 3, 7), sqrt(17^2 + 3^2)
    let c = measure(
        &segment(pt(-5.0, 20.0, 10.0), pt(5.0, 20.0, 10.0)),
        &m.body,
        &wall,
        &[],
    );
    gap_is(&c, 298f64.sqrt());
    let w = c.witness.unwrap();
    assert!(w.on_body.point.distance(pt(0.0, 3.0, 7.0)) <= 1e-6, "{c:?}");
}

/// No members, a member the body lacks, and a range off the curve are refused.
#[test]
fn bad_requests_are_refused() {
    let (body, e) = rim(20.0, 0.0);
    let (curve, over) = segment(pt(0.0, 0.0, 1.0), pt(1.0, 0.0, 1.0));
    let run = |over: Extent1d, faces: &[FaceId], edges: &[EdgeId]| {
        curve_contact(
            &curve,
            over,
            &body,
            faces,
            edges,
            AIM,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(over, &[], &[]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::EmptyBody
        )))
    ));
    let missing = EdgeId::from_raw(9999);
    assert!(matches!(
        run(over, &[], &[missing]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::NoEntity { .. }
        )))
    ));
    let point = Extent1d::new(0.5, 0.5).unwrap();
    assert!(matches!(
        run(point, &[], &[e]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::OutOfRange
        )))
    ));
}

/// The pin's `closest_points_of_a_large_circle_and_a_large_sheet_are_the_closest` (#30901): the
/// circle of radius `r` about the z axis and a square sheet in the plane x = -r - 1, centred
/// on (-r - 1, 0, 0), sides `2 half`. The circle's point (-r, 0, 0) is 1 in front of the
/// sheet's middle and every other circle point is farther from the plane, so the distance is 1
/// for every `r` and `half`, from (-r, 0, 0) to (-r - 1, 0, 0): a 10 m circle against a 40 m
/// sheet once gave the sheet's far edge, 12.37 m away. The sheet is the far x face of a block
/// 1 thick behind it (only that face is a member).
#[test]
fn a_large_circle_and_a_large_sheet_come_nearest_where_the_circle_meets_the_sheets_middle() {
    for (r, half) in [
        (10_000.0, 100.0),
        (10_000.0, 16_010.0),
        (10_000.0, 17_000.0),
        (10_000.0, 18_000.0),
        (10_000.0, 20_010.0),
        (8_000.0, 20_010.0),
        (100_000.0, 200_010.0),
    ] {
        let m = block(
            &at(pt(-r - 2.0, -half, -half)),
            [mm(1.0), mm(2.0 * half), mm(2.0 * half)],
            &Document::default(),
        )
        .unwrap();
        // sides: y = 0, x = size x, y = size y, x = 0: the sheet is the x = -r - 1 face
        let sheet = [m.faces.sides[1]];
        let circle = Circle::new(at(pt(0.0, 0.0, 0.0)), mm(r), Sense::Forward).unwrap();
        let over = Extent1d::new(0.0, TAU).unwrap();
        // the aim is 1e-6: at 1e5 an f64 step is 1.5e-11 and the bracket cannot narrow to 1e-10
        let c = curve_contact(
            &Curve::Circle(circle),
            over,
            &m.body,
            &sheet,
            &[],
            Aim::Width(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let note = format!("r {r}, half side {half}: {c:?}");
        assert!(
            c.gap.lower() <= 1.0 + 1e-9 && 1.0 - 1e-9 <= c.gap.upper(),
            "{note}"
        );
        let w = c.witness.expect("a witness");
        assert!(w.on_curve.distance(pt(-r, 0.0, 0.0)) <= 1e-6, "{note}");
        assert!(
            w.on_body.point.distance(pt(-r - 1.0, 0.0, 0.0)) <= 1e-6,
            "{note}"
        );
    }
}

/// The conic (0, 0), (10, 20), (20, 0) with weights 1, 7/3, 1, moved by `o`.
fn conic(o: Point3, weights: [f64; 3]) -> (Curve, Extent1d) {
    let points = [[0.0, 0.0], [10.0, 20.0], [20.0, 0.0]].map(|[x, y]| [o.x + x, o.y + y, o.z]);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsCurve::new(knots, points.to_vec(), Some(weights.to_vec())).unwrap();
    (Curve::Nurbs(Arc::new(n)), Extent1d::new(0.0, 1.0).unwrap())
}

/// The nearest points of `a` and `b`, each once as the probe and once as a listed edge.
fn both_ways(a: &(Curve, Extent1d), b: &(Curve, Extent1d), aim: Aim) -> [CurveGap; 2] {
    [(a, b), (b, a)].map(|(probe, listed)| {
        let body = wire(&listed.0, listed.1, &Document::default()).unwrap();
        let e = body.edges().next().unwrap().id();
        let gap = curve_contact(
            &probe.0,
            probe.1,
            &body,
            &[],
            &[e],
            aim,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        );
        gap.unwrap_or_else(|e| panic!("{e:?}"))
    })
}

/// Issue 4939: a conic is highest in its middle, at `(2 * 7/3 * 20) / (2 + 2 * 7/3) = 14`, so it is 9
/// under the segment at 23, whichever of the two is the probe. Its weights' sum over the whole
/// range has an interval that reaches zero, and it was refused as not finite.
#[test]
fn a_conic_under_a_segment_is_its_height_away() {
    let arch = conic(Point3::ORIGIN, [1.0, 7.0 / 3.0, 1.0]);
    let over = segment(pt(-5.0, 23.0, 0.0), pt(25.0, 23.0, 0.0));
    for c in both_ways(&arch, &over, AIM) {
        gap_is(&c, 9.0);
        let w = c.witness.unwrap();
        for p in [w.on_curve, w.on_body.point] {
            assert!((p.x - 10.0).abs() < 1e-4, "{c:?}");
        }
    }
}

/// The ellipse of semi-axes 15 and 8 as a rational spline, whole and its first quarter, against a
/// segment, a circle and a polynomial spline, near the origin and far from it. Along the unit normal
/// (3/5, 4/5) it reaches `h = sqrt(225 (3/5)^2 + 64 (4/5)^2)`, at the point `(225 * 3/5, 64 * 4/5) / h`;
/// each of the three has its nearest point 10 farther out along that normal and bends away from it.
#[test]
fn an_ellipse_s_spline_is_measured_to_every_kind_of_curve() {
    for o in [Point3::ORIGIN, pt(1e5, -2e5, 3e4)] {
        let ellipse =
            Curve::Ellipse(Ellipse::new(at(o), mm(15.0), mm(8.0), Sense::Forward).unwrap());
        let n = Vec3::new(0.6, 0.8, 0.0);
        let t = Vec3::new(-0.8, 0.6, 0.0);
        let h = f64::sqrt(225.0 * n.x * n.x + 64.0 * n.y * n.y);
        let near = o + Vec3::new(225.0 * n.x / h, 64.0 * n.y / h, 0.0);
        let out = near + n * 10.0;
        let bow = [
            out + n * 4.0 - t * 12.0,
            out - n * 4.0,
            out + n * 4.0 + t * 12.0,
        ];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let bow = NurbsCurve::new(knots, bow.map(|p| [p.x, p.y, p.z]).to_vec(), None).unwrap();
        let round = Circle::new(at(out + n * 5.0), mm(5.0), Sense::Forward).unwrap();
        let others = [
            segment(out - t * 20.0, out + t * 20.0),
            (Curve::Circle(round), Extent1d::new(0.0, TAU).unwrap()),
            (
                Curve::Nurbs(Arc::new(bow)),
                Extent1d::new(0.0, 1.0).unwrap(),
            ),
        ];
        // (at 2e5 a coordinate's own step is 3e-11)
        let (aim, off) = if o == Point3::ORIGIN {
            (AIM, 1e-9)
        } else {
            (Aim::Width(1e-7), 1e-6)
        };
        for turn in [TAU, FRAC_PI_2] {
            let form = ellipse
                .nurbs_form(Extent1d::new(0.0, turn).unwrap())
                .unwrap()
                .curve;
            assert!(form.is_rational());
            let over = form.domain();
            let spline = (Curve::Nurbs(form), over);
            for (k, other) in others.iter().enumerate() {
                for c in both_ways(&spline, other, aim) {
                    assert!(
                        c.gap.lower() <= 10.0 + off && (c.gap.upper() - 10.0).abs() <= off,
                        "{k} over {turn} at {o:?}: {c:?}"
                    );
                    assert!(c.gap.upper() - c.gap.lower() <= off, "{c:?}");
                }
            }
        }
    }
}

/// The budget and the stop end the boxing of a rational curve as themselves: a curve of one span
/// is charged one unit before its control points are read. (No curve holds a weight of zero or
/// less: making it is refused by name.)
#[test]
fn a_rational_curve_s_box_is_paid_for() {
    let over = segment(pt(-5.0, 23.0, 0.0), pt(25.0, 23.0, 0.0));
    let body = wire(&over.0, over.1, &Document::default()).unwrap();
    let e = body.edges().next().unwrap().id();
    let run = |weights, budget: &mut Budget, stop: &Stop| {
        let (curve, all) = conic(Point3::ORIGIN, weights);
        curve_contact(&curve, all, &body, &[], &[e], AIM, budget, stop)
    };
    let good = [1.0, 7.0 / 3.0, 1.0];
    let stopped = Stop::new();
    stopped.set();
    for (budget, stop, exhausted) in [(0, Stop::new(), true), (10, stopped, false)] {
        let Err(ContactError::Short { reached, why }) = run(good, &mut Budget::new(budget), &stop)
        else {
            panic!("{budget} is enough");
        };
        assert_eq!(matches!(why, Short::Exhausted(_)), exhausted, "{why:?}");
        assert_eq!((reached.gap.lower(), reached.witness), (0.0, None));
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let flat = NurbsCurve::new(knots, vec![[0.0; 3]; 3], Some(vec![1.0, 0.0, 1.0]));
    assert!(
        matches!(flat, Err(NurbsError::Weight { index: 1, .. })),
        "{flat:?}"
    );
}

/// A cap whose rim is the circle's rational spline is as near as the cap drawn with the circle, beside it,
/// above its rim and over its middle: the rim stands for the cap's boundary, so it needs a box there too.
#[test]
fn a_cap_with_a_rational_rim_is_as_near_as_its_circle() {
    let (round, edge) = rim(20.0, 0.0);
    let cap = round
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_)) && f.uses().any(|u| u.edge().id() == edge)
        })
        .unwrap();
    let Surface::Plane(plane) = cap.surface() else {
        unreachable!("the cap is a plane");
    };
    let frame = *plane.frame();
    let cap = cap.id();
    let mut d = round.edit();
    let geom = d.edge_mut(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = &mut geom.shape else {
        panic!("the rim is a curve");
    };
    let form = curve.nurbs_form(*interval).unwrap().curve;
    let over = form.domain();
    let flat = form
        .points()
        .iter()
        .map(|p| {
            let v = pt(p[0], p[1], p[2]) - frame.origin();
            [v.dot(frame.x().as_vec()), v.dot(frame.y().as_vec())]
        })
        .collect();
    let trim = NurbsCurve::new(
        form.knot_vector().clone(),
        flat,
        form.weights().map(<[f64]>::to_vec),
    );
    let trim = Curve2::Nurbs(Arc::new(trim.unwrap()));
    (*curve, *interval) = (Curve::Nurbs(form), over);
    for u in d
        .face_mut(cap)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.geom = UseGeom::Pcurve {
            curve: trim.clone(),
            interval: over,
        };
    }
    let splined = d.finish(&Document::default()).unwrap().0;
    for (probe, gap) in [
        (segment(pt(25.0, 0.0, -9.0), pt(25.0, 0.0, 3.0)), 5.0),
        (segment(pt(23.0, -9.0, -4.0), pt(23.0, 9.0, -4.0)), 5.0),
        (segment(pt(-3.0, 1.0, -7.0), pt(3.0, 1.0, -7.0)), 7.0),
    ] {
        for body in [&round, &splined] {
            let mut budget = Budget::new(1_000_000);
            let c = curve_contact(
                &probe.0,
                probe.1,
                body,
                &[cap],
                &[],
                AIM,
                &mut budget,
                &Stop::new(),
            );
            gap_is(&c.unwrap(), gap);
        }
    }
}
