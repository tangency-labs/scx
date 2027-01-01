// Written for solidcorex. Apache-2.0.
//! PF3718, PF7023: when a section cut only obliquely at a corner of a face passes that corner by
//! ([`crate::faceface::passed_by`], the choice `faceface::sections` makes): on the corner at the
//! origin of a unit block, where three edges and three faces meet, and on the corner of a disc whose
//! arc the section crosses twice. The Booleans the rule is for are `tests/wedge_tip.rs` and
//! `tests/bowed_tip.rs`.

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::{pt, unit};
use crate::contact::{On, beside_a_crossing, crosses_past, off_the_section, passes_beside};
use crate::faceface::passed_by;
use crate::points::Point;

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The edge from the origin along axis `i`.
fn axis_edge(body: &Brep, i: usize) -> EdgeId {
    let mut far = [0.0; 3];
    far[i] = 1.0;
    let ends = [vertex_at(body, pt([0.0; 3])), vertex_at(body, pt(far))];
    body.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

/// The face at the origin holding the edges along the axes `i` and `j`.
fn face_of(body: &Brep, i: usize, j: usize) -> Face<'_> {
    let (e, f) = (axis_edge(body, i), axis_edge(body, j));
    body.faces()
        .find(|g| {
            [e, f]
                .iter()
                .all(|&e| body.edge(e).unwrap().fins().any(|x| x.face == g.id()))
        })
        .unwrap()
}

/// Inside edge `edge`, `t` along it.
fn inside(edge: EdgeId, t: f64) -> On {
    On::Edge { edge, t }
}

/// A merged point at `at` on `on` of the first operand, and in a face of the second.
fn point(at: Point3, on: On, gap: f64) -> Point {
    Point {
        at,
        anchor: None,
        gap,
        on: [vec![on], Vec::new()],
        tangent: false,
        banded: false,
        crossed: 0.0,
        inside: Vec::new(),
    }
}

/// The parameter of `p`'s foot on `curve`.
fn foot(curve: &Curve, p: Point3) -> f64 {
    curve.invert(p, None).unwrap().foot().at
}

/// The coincidence the sections are cut at.
const REACH: f64 = 1e-5;

/// Whether the line from `from` to `to`, run on 1 either way, passes `corner` by, `hits` the
/// points it is cut at.
fn line_passes(
    faces: [Face<'_>; 2],
    [from, to]: [Point3; 2],
    corner: &Point,
    hits: &[Point],
) -> bool {
    let line = Curve::Line(Line::through(from, to).unwrap());
    let points: Vec<Point> = std::iter::once(corner).chain(hits).cloned().collect();
    let at: Vec<(f64, usize)> = points
        .iter()
        .enumerate()
        .map(|(i, p)| (foot(&line, p.at), i))
        .collect();
    passed_by(
        faces,
        [&points, &[]],
        (&line, Extent1d::new(-1.0, 1.0).unwrap(), false),
        REACH,
        at[0],
        &at[1..],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .inspect(|owes| {
        assert!(
            owes.is_empty(),
            "every meeting of two lines or a line and an arc is proved"
        );
    })
    .is_some()
}

/// `p` with the operands swapped.
fn swapped(p: &Point) -> Point {
    let mut p = p.clone();
    p.on.reverse();
    p
}

/// The block's corner at the origin and the crossings of the line `x + y = d` with its two bottom
/// edges there; the line's two ways along.
fn across(body: &Brep, d: f64) -> (Point, [Point; 2], [[Point3; 2]; 2]) {
    let origin = pt([0.0; 3]);
    let corner = point(origin, On::Vertex(vertex_at(body, origin)), 0.0);
    let [x, y] = [0, 1].map(|i| axis_edge(body, i));
    let hits = [
        point(pt([d, 0.0, 0.0]), inside(x, d), 0.0),
        point(pt([0.0, d, 0.0]), inside(y, d), 0.0),
    ];
    let ends = [pt([2.0 * d, -d, 0.0]), pt([-d, 2.0 * d, 0.0])];
    (corner, hits, [ends, [ends[1], ends[0]]])
}

/// A crossing cut on each of the corner's two edges: the section passes the corner, whichever way it
/// runs, whichever operand holds the corner, and whatever else cuts it beside a crossing or at the
/// corner's own place.
#[test]
fn a_cut_on_each_of_the_two_edges_crossed_passes_the_corner() {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let (corner, [on_x, on_y], ways) = across(&body, 4e-5);
    let on_face = On::Face {
        face: bottom.id(),
        uv: Point2::new(0.5, 0.5),
    };
    let above = |p: &Point| point(p.at + Vec3::Z * (3.0 * REACH), on_face, 3.0 * REACH);
    for ends in ways {
        let passes = |hits: &[Point]| line_passes([bottom, bottom], ends, &corner, hits);
        assert!(passes(&[on_x.clone(), on_y.clone()]));
        assert!(passes(&[on_y.clone(), on_x.clone()]));
        for beside in [above(&on_x), above(&on_y), above(&corner)] {
            assert!(passes(&[beside.clone(), on_x.clone(), on_y.clone()]));
            assert!(passes(&[on_x.clone(), on_y.clone(), beside]));
        }
        let turned = [swapped(&on_x), swapped(&on_y)];
        assert!(line_passes(
            [bottom, bottom],
            ends,
            &swapped(&corner),
            &turned
        ));
    }
}

/// A crossing with no cut of its own leaves the corner's cut standing for it: none on that edge, one
/// on it elsewhere, one there on another edge or on the other operand.
#[test]
fn a_crossing_with_no_cut_of_its_own_leaves_the_corner_s() {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let (corner, [on_x, on_y], ways) = across(&body, 4e-5);
    let elsewhere = point(pt([-0.5, 0.5, 0.0]), inside(axis_edge(&body, 1), 0.5), 0.0);
    let another = point(on_y.at, inside(axis_edge(&body, 2), 0.5), 0.0);
    for ends in ways {
        let passes = |hits: &[Point]| line_passes([bottom, bottom], ends, &corner, hits);
        assert!(!passes(&[]));
        assert!(!passes(std::slice::from_ref(&on_x)));
        assert!(!passes(std::slice::from_ref(&on_y)));
        for no in [&elsewhere, &another, &swapped(&on_y)] {
            assert!(!passes(&[on_x.clone(), no.clone()]));
        }
    }
}

/// A corner within the reach of the section is where the section is.
#[test]
fn a_corner_within_the_reach_keeps_its_cut() {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let (corner, hits, ways) = across(&body, 1.2 * REACH);
    for ends in ways {
        assert!(!line_passes([bottom, bottom], ends, &corner, &hits));
    }
}

/// A slab whose top is a disc of radius 2 cut by a chord: one edge an arc of nearly the whole
/// circle, the other the chord from its end back to its start, the corner `(0, tip)`.
fn bowed(tip: f64) -> (Brep, [Point3; 3]) {
    let r = 2.0;
    let lean = fmath::atan(0.1);
    let centre = Point2::new(r * fmath::sin(lean), tip - r * fmath::cos(lean));
    let corner = Point2::new(0.0, tip);
    let top = Point2::new(centre.x, centre.y + r);
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::arc(centre, corner, top, Sense::Forward),
            Segment::line(top, corner),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(1.0));
    let body = extrude(
        &region,
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        span,
        &doc,
    )
    .unwrap()
    .body;
    // Where the arc crosses y = 0.
    let half = (r * r - centre.y * centre.y).sqrt();
    let on = [-half, half].map(|h| Point3::new(centre.x + h, 0.0, 1.0));
    (body, [Point3::new(0.0, tip, 1.0), on[0], on[1]])
}

/// The section `y = 0` crosses the arc `10 tip` from the corner and again on its far side, and
/// the chord nowhere: with a cut at both crossings it passes the corner, in either operand and either way
/// along. Without the near one the corner's cut stands for it.
#[test]
fn a_bowed_edge_crossed_twice_passes_the_corner_its_other_edge_leaves() {
    let (body, [tip, left, right]) = bowed(2e-5);
    let other = unit(Document::default());
    let v = vertex_at(&body, tip);
    let arc = body
        .edges()
        .find(|e| {
            e.ends().contains(&v)
                && matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
        })
        .unwrap()
        .id();
    let top = body
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .any(|u| u.edge().id() == arc)
                && f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .all(|u| (u.start().point().z - 1.0).abs() < 1e-12)
        })
        .unwrap();
    let corner = point(tip, On::Vertex(v), 0.0);
    let hits = [left, right].map(|p| point(p, inside(arc, 0.5), 0.0));
    let far = other.faces().next().unwrap();
    for ends in [[left, right], [right, left]] {
        assert!(line_passes([top, far], ends, &corner, &hits));
        assert!(!line_passes([top, far], ends, &corner, &hits[1..]));
        let turned = hits.each_ref().map(swapped);
        assert!(line_passes([far, top], ends, &swapped(&corner), &turned));
    }
}

/// PF7023: which corners stand beside a crossing ([`crate::contact::passes_beside`]), each `5e-6`
/// off the other surface.
#[test]
fn a_wall_passes_a_face_beside_a_corner_only_where_it_crosses_it_and_goes_on() {
    let plane = |tilt: f64| {
        let n = Vec3::new(0.0, -tilt, 1.0);
        Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::X).unwrap()))
    };
    let mm = Length::from_mm;
    // A ball or a rod along x whose highest place stands `up` over `z = 0`.
    let at = |r: f64, up: f64, z: Vec3, x: Vec3| Frame::new(pt([0.0, 0.0, up - r]), z, x).unwrap();
    let ball = |r: f64, up: f64| {
        Surface::Sphere(Sphere::new(at(r, up, Vec3::Z, Vec3::X), mm(r), Sense::Forward).unwrap())
    };
    let rod = |r: f64, up: f64| {
        Surface::Cylinder(
            Cylinder::new(at(r, up, Vec3::X, Vec3::Y), mm(r), Sense::Forward).unwrap(),
        )
    };
    let passes = |wall: &Surface, p: [f64; 3]| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        passes_beside(wall, &plane(0.0), pt(p), (REACH, 0.0), &mut budget, &stop)
    };
    // A plane leaning by `a` crosses `z = 0` at `h / a`, whether the height is over it or under.
    for a in [0.05, 0.1] {
        assert!(passes(&plane(a), [0.0, 5e-6 / a, 5e-6]));
        assert!(passes(&plane(a), [0.0, -5e-6 / a, -5e-6]));
    }
    // Readings that may stand as far from their faces as the corner does prove nothing.
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (wall, flat, corner) = (plane(0.1), plane(0.0), pt([0.0, 5e-5, 5e-6]));
    for (read, want) in [(1e-7, true), (5e-6, false)] {
        let got = passes_beside(&wall, &flat, corner, (REACH, read), &mut budget, &stop);
        assert_eq!(got, want, "{read}");
    }
    // A point off the coincidence is no corner beside a crossing: 3e-5 over the plane on one at 30
    // degrees, it would step 4e-5 and still stand 1e-5 over (t2 1222zA). At the reach it is one.
    let lean = 1.0 / 3.0_f64.sqrt();
    for (h, want) in [(3e-5, false), (1.1e-5, false), (1e-5, true)] {
        for h in [h, -h] {
            assert_eq!(passes(&plane(lean), [0.0, h / lean, h]), want, "{h}");
        }
    }
    // The crossing within the reach of the corner, and a corner on both.
    assert!(!passes(&plane(1.0), [0.0, 5e-6, 5e-6]));
    assert!(!passes(&plane(0.1), [0.0, 0.0, 0.0]));
    // Tops a hair over and under the plane: they turn back within the coincidence, at the top and
    // beside it.
    for up in [5e-6, -5e-6] {
        assert!(!passes(&ball(5.0, up), [0.0, 0.0, up]));
        assert!(!passes(&rod(5.0, up), [0.0, 0.0, up]));
    }
    let y = 5e-3;
    let beside = 5.0 - (25.0_f64 - y * y).sqrt();
    assert!(!passes(&ball(5.0, 7e-6), [0.0, y, 7e-6 - beside]));
    // A wall as bent whose top stands 0.1 over the plane crosses it at a real angle.
    let y = (25.0_f64 - (4.9 + 5e-6) * (4.9 + 5e-6)).sqrt();
    assert!(passes(&rod(5.0, 0.1), [0.0, y, 5e-6]));
    // No bound is read on a net.
    let twin = scx_bodyq::nurbs_twin(&unit(Document::default()), &[]).unwrap();
    let net = twin.body.faces().next().unwrap().surface().clone();
    assert!(!passes(&net, [0.0, 0.0, 5e-6]));
}

/// The curve `y = k (x - a) (x - b) (x - c) + up` in the plane `z = 0` over `x` from -0.1 to 0.5, as a spline whose
/// parameter runs evenly with `x`.
fn cubic(k: f64, roots: [f64; 3], up: f64) -> Curve {
    let (lo, hi) = (-0.1, 0.5);
    let [a, b, c] = roots;
    // the polynomial's blossom at the ends gives the control points
    let y = |[u, v, w]: [f64; 3]| {
        let of = |u: f64, v: f64, w: f64| (u - a) * (v - b) * (w - c);
        k * (of(u, v, w) + of(u, w, v) + of(v, u, w) + of(v, w, u) + of(w, u, v) + of(w, v, u))
            / 6.0
            + up
    };
    let points = [[lo; 3], [lo, lo, hi], [lo, hi, hi], [hi; 3]]
        .map(|at| [at.iter().sum::<f64>() / 3.0, y(at), 0.0]);
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ))
}

/// Whether `curve` passes the block's corner at the origin by, cut at the places `at` of the edge along x; what
/// that rests on. `loose` where the curve is known no closer than an edge may be.
fn curve_passes(curve: &Curve, at: &[f64], loose: bool) -> Option<Vec<Owed>> {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let origin = pt([0.0; 3]);
    let mut points = vec![point(origin, On::Vertex(vertex_at(&body, origin)), 0.0)];
    let edge = axis_edge(&body, 0);
    points.extend((at.iter()).map(|&x| point(pt([x, 0.0, 0.0]), inside(edge, x), 0.0)));
    let cuts: Vec<(f64, usize)> = (points.iter().enumerate())
        .map(|(i, p)| ((p.at.x + 0.1) / 0.6, i))
        .collect();
    let passes = passed_by(
        [bottom, bottom],
        [&points, &[]],
        (curve, Extent1d::new(0.0, 1.0).unwrap(), loose),
        REACH,
        cuts[0],
        &cuts[1..],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    passes.map(|owes| owes.into_iter().collect())
}

/// PF12521: a section that crosses the corner's edge twice, 0.001 off the corner. Every meeting is proved, so with a
/// cut at both it passes and owes nothing. With one only at the far crossing, the near one, between the corner
/// and that cut, leaves the corner's cut standing.
#[test]
fn a_section_proved_to_meet_the_edge_only_at_its_cuts_owes_nothing() {
    let curve = cubic(4e-3, [0.25, 0.5, 2.0], 0.0);
    assert_eq!(curve_passes(&curve, &[0.25, 0.5], false), Some(vec![]));
    assert_eq!(curve_passes(&curve, &[0.5], false), None);
    assert_eq!(curve_passes(&curve, &[0.25], false), None);
}

/// PF12521: a section outside the corner that turns back at 0.25 off the edge and comes down to it at about 0.49. A
/// hair past the reach at 0.25, the search neither meets the edge there nor proves that nothing does, so passing
/// rests on the search, and says so. A hair inside the reach it meets the edge there with no cut of its own, between
/// the corner and the next cut, and the corner's cut stands.
#[test]
fn a_section_that_passes_on_an_unproved_search_owes_it() {
    let [near, down] = [0.25_f64, 0.49];
    let turning = |off: f64| {
        let end = (0..20).fold(down, |x, _| down + off / ((x - near) * (x - near)));
        (cubic(1.0, [near, near, down], -off), end)
    };
    let (curve, end) = turning(1.0001 * REACH);
    assert_eq!(
        curve_passes(&curve, &[end], false),
        Some(vec![Owed::PassedCorner])
    );
    // known no closer than an edge may be, it isn't told to pass
    assert_eq!(curve_passes(&curve, &[end], true), None);
    let (curve, end) = turning(0.9999 * REACH);
    assert_eq!(curve_passes(&curve, &[end], false), None);
}

/// #3604: two rounds of 0.5 whose rails cross at 17.5 degrees, on the top's plane, and a corner on the
/// one's rail `e` past the other's, `e^2` over the other. The two cross about `e / 2` from it, at an
/// angle of `2 e`. That is too flat to be told from a touch by the bends alone, but the corner is off
/// the section all the same where `e / 2` is more than the coincidence. On a touch and on the section
/// itself it is not.
#[test]
fn a_corner_beside_a_flat_crossing_is_off_the_section() {
    let mm = Length::from_mm;
    let turned = |x: f64, major: f64| {
        let frame = Frame::new(pt([x, 0.0, -0.5]), Vec3::Z, Vec3::X).unwrap();
        Surface::Torus(Torus::new(frame, mm(major), mm(0.5), Sense::Forward).unwrap())
    };
    let (disc, bore) = (turned(0.0, 14.5), turned(9.4, 5.5));
    let crossing = (9.4_f64 * 9.4 + 14.5 * 14.5 - 5.5 * 5.5) / (2.0 * 9.4);
    let at = fmath::acos((crossing - 9.4) / 5.5);
    let read = |e: f64| {
        // the way round the bore's rail that leaves the disc's by `e`
        let (s, c) = fmath::sin_cos(at - e / (5.5 * fmath::sin(0.305)));
        let p = pt([9.4 + 5.5 * c, 5.5 * s, 0.0]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut ask = |f: fn(&_, &_, _, _, &mut _, &_) -> bool| {
            f(&bore, &disc, p, (REACH, 0.0), &mut budget, &stop)
        };
        (ask(off_the_section), ask(passes_beside))
    };
    for e in [4e-3, 3e-3, 1e-3, 1e-4, 4e-5] {
        assert_eq!(read(e), (true, false), "{e}");
    }
    for e in [1e-5, 1e-6, 0.0] {
        assert_eq!(read(e), (false, false), "{e}");
    }
}

/// #3604: the rounds part to either side of each other, so their section runs on past the corner. Two balls
/// that dip into each other by 5e-6 bend apart every way: the corner is on their lens, 5e-3 from its rim. A rod's
/// seam under a flat that rises through it 4.5 mm on, or 1e-4 on, is near it along a film, which is kept.
/// Nor is a longer piece given up, over which the rounds bend by more than twice the coincidence.
#[test]
fn a_lens_and_a_film_are_not_beside_a_crossing() {
    let mm = Length::from_mm;
    let turned = |x: f64, major: f64| {
        let frame = Frame::new(pt([x, 0.0, -0.5]), Vec3::Z, Vec3::X).unwrap();
        Surface::Torus(Torus::new(frame, mm(major), mm(0.5), Sense::Forward).unwrap())
    };
    let read = |wall: &Surface, other: &Surface, p: Point3, q: Point3| {
        let (mut budget, stop, reads) = (Budget::unlimited(), Stop::new(), (REACH, 0.0));
        assert!(off_the_section(wall, other, p, reads, &mut budget, &stop));
        (
            crosses_past(wall, other, p, reads, &mut budget, &stop),
            beside_a_crossing(wall, other, (p, q), reads, &mut budget, &stop),
        )
    };
    let (disc, bore) = (turned(0.0, 14.5), turned(9.4, 5.5));
    // on the bore's rail 2.88e-3 outside the disc's, and 1.47e-3 on down the bore's round
    let (s, c) = fmath::sin_cos(27.492_165_f64.to_radians());
    let on = |x: f64| {
        let r = 5.5 - x;
        pt([9.4 + r * c, r * s, (0.25 - x * x).sqrt() - 0.5])
    };
    assert_eq!(read(&bore, &disc, on(0.0), on(1.47e-3)), (true, true));
    assert_eq!(read(&bore, &disc, on(0.0), on(4e-3)), (true, false));

    let ball = |z: f64| {
        let frame = Frame::new(pt([0.0, 0.0, z]), Vec3::Z, Vec3::X).unwrap();
        Surface::Sphere(Sphere::new(frame, mm(5.0), Sense::Forward).unwrap())
    };
    let dip = 5e-6;
    let (low, high) = (ball(-5.0), ball(5.0 - dip));
    let near = 1e-3;
    let place = |x: f64| pt([x, 0.0, (25.0 - x * x).sqrt() - 5.0]);
    assert_eq!(
        read(&low, &high, place(near), place((5.0 * dip).sqrt())),
        (false, false)
    );

    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    for (under, rise) in [(9e-6, 2e-6), (1e-8, 1e-4)] {
        let along = Vec3::new(1.0, 0.0, rise);
        let up = Vec3::new(-rise, 0.0, 1.0) * (1.0 / along.length());
        let foot = pt([0.0, 0.0, -under]);
        let frame = Frame::new(foot - up * 3.0, along, up).unwrap();
        let rod = Surface::Cylinder(Cylinder::new(frame, mm(3.0), Sense::Forward).unwrap());
        let crossing = foot + along * (under / rise);
        assert_eq!(read(&rod, &flat, foot, crossing), (false, false), "{under}");
    }
}
