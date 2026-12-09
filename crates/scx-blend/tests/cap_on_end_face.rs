// Written for solidcorex. Apache-2.0.
//! A round or chamfer that ends where both its faces stop at a plane wall, the two walls meeting
//! in an edge of their own, against closed forms (row `PF922`; the shape of the pin's
//! `report-chamfer-slanted-side-front-upright-corner`). A slab `9 <= z <= 29` whose front leans
//! back by `k` per unit of height, its top chamfered 4 x 4 along `x = ±14`, carries an upright
//! `|x| <= 10` as deep as its top. The edge between the front and the right top chamfer runs
//! from `(10, -7.9, 29)`, where the upright's walls `x = 10` and `y = -7.9` meet, to `x = 14`.
//! The blend is cut square to neither wall: it ends on the plane of the one squarer to the edge,
//! `x = 10` for `k < 1`, and at `k = 1`, where the two are equally square, on both.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, GeomError, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, moved};

/// The volume with no blend: the slab, less its two chamfers, and the upright.
const PLAIN: f64 = 25.8 * (20.0 * 28.0 - 2.0 * 8.0 + 20.0 * 36.0);
/// The vertex the blend ends at.
const V: Point3 = Point3::new(10.0, -7.9, 29.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The polygon `at` on the plane of `frame`, swept over `span` along its normal.
fn prism(at: &[[f64; 2]], frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let p: Vec<Point2> = at.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(span[0]), mm(span[1]));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with(|cx| boolean(a, b, op, cx).unwrap().body)
}

/// The slab and its upright, the front leaning back by `k`.
fn body(k: f64) -> Brep {
    let o = Point3::new(0.0, 0.0, 0.0);
    // in (z, x) along y, and in (y, z) along x
    let along_y = Frame::new(o, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let along_x = Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let front = [
        [9.0, -14.0],
        [25.0, -14.0],
        [29.0, -10.0],
        [65.0, -10.0],
        [65.0, 10.0],
        [29.0, 10.0],
        [25.0, 14.0],
        [9.0, 14.0],
    ];
    let side = [
        [-7.9 - 20.0 * k, 9.0],
        [17.9 - 20.0 * k, 9.0],
        [17.9, 29.0],
        [17.9, 65.0],
        [-7.9, 65.0],
        [-7.9, 29.0],
    ];
    both(
        &prism(&front, &along_y, [-60.0, 60.0]),
        &prism(&side, &along_x, [-20.0, 20.0]),
        BooleanOp::Intersect,
    )
}

/// `body` with the line edges `pick` takes written as NURBS lines of degree 1 over an interval
/// that is not their length, as an import writes a straight edge (the pin's recorded bodies).
fn straight_nurbs(body: &Brep, pick: impl Fn(EdgeId) -> bool) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    for g in body.edges().filter(|g| pick(g.id())) {
        let ends = [g.start().point(), g.end().point()].map(|p| [p.x, p.y, p.z]);
        let knots = KnotVector::new(1, vec![12.9, 12.9, 38.7, 38.7]).unwrap();
        let line = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
        draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
            interval: line.domain(),
            curve: Curve::Nurbs(Arc::new(line)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// `body` with the line edges at `V` that `pick` takes written as NURBS lines of degree 2 whose
/// two control points nearest `V` are both on it: the curve stays on its line, but its first
/// derivative is zero at `V`, so only its second gives the edge's direction there.
fn cusped_nurbs(body: &Brep, pick: impl Fn(EdgeId) -> bool) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    for g in body.edges().filter(|g| pick(g.id())) {
        let [p, q] = [g.start().point(), g.end().point()];
        let starts = (p - V).length() < 1e-9;
        assert!(starts || (q - V).length() < 1e-9, "an edge at V");
        let points = if starts { [p, p, q] } else { [p, q, q] };
        let knots = KnotVector::new(2, vec![12.9, 12.9, 12.9, 38.7, 38.7, 38.7]).unwrap();
        let points = points.map(|p| [p.x, p.y, p.z]).to_vec();
        let line = NurbsCurve::new(knots, points, None).unwrap();
        let (at, side) = if starts {
            (line.domain().min(), Approach::Above)
        } else {
            (line.domain().max(), Approach::Below)
        };
        let [_, d1] = line.derivs::<2>(at, side).unwrap();
        assert!(d1.iter().all(|x| *x == 0.0), "{d1:?}");
        draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
            interval: line.domain(),
            curve: Curve::Nurbs(Arc::new(line)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The middle of the edge from the upright's corner to `x = 14`.
fn middle(k: f64) -> Point3 {
    V + Vec3::new(2.0, -2.0 * k, -2.0)
}

/// The edge whose middle is at `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-9,
        EdgeShape::Collapsed => false,
    });
    let e = found.next().expect("an edge there");
    assert!(found.next().is_none());
    e.id()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Chamfer(f64),
    Round(f64),
}

fn ask(body: &Brep, q: Point3, kind: Kind) -> BlendAsk {
    let (size, section) = match kind {
        Kind::Chamfer(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Kind::Round(r) => (Size::Radius(mm(r)), Section::Circle),
    };
    BlendAsk {
        edges: vec![edge_at(body, q)],
        size,
        section,
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The blended body passes the whole check and measures `want` to 1e-9 of it.
fn built(body: &Brep, asks: &[BlendAsk], want: f64, what: &str) -> Brep {
    with(|cx| {
        let out = blend(body, asks, cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let got = vol(&out);
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
        out
    })
}

/// Where a chamfer stops at the upright.
#[derive(Clone, Copy, Debug)]
enum Stops {
    /// On the wall `x = 10`.
    X,
    /// On the wall `y = -7.9`.
    Y,
    /// On the two walls, each line of the chamfer at the further of them.
    Both,
}

/// What a chamfer set back by `d` takes off the edge of the body leaning by `k`: a prism along
/// the edge over the triangle of the vertex and its two feet, from where it stops to `x = 14`.
/// A prism between two planes is its section times its length over the section's centroid.
fn chamfer_takes(k: f64, d: f64, stops: Stops) -> f64 {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let e = unit(Vec3::new(1.0, -k, -1.0));
    let front = unit(Vec3::new(0.0, -1.0, k));
    let top = unit(Vec3::new(1.0, 0.0, 1.0));
    // into each face, square to the edge, away from the other face's outward side
    let into = |n: Vec3, other: Vec3| {
        let w = n.cross(e);
        if w.dot(other) > 0.0 { w * -1.0 } else { w }
    };
    let feet = [into(front, top) * d, into(top, front) * d];
    let area = 0.5 * d * d * front.cross(top).length();
    // along the edge from each corner of the section to each wall and to the far side
    let to_x = feet.map(|p| -p.x / e.x);
    let to_y = feet.map(|p| -p.y / e.y);
    let far = (3.0 * 4.0 - feet[0].x - feet[1].x) / e.x;
    let start = match stops {
        Stops::X => to_x[0] + to_x[1],
        Stops::Y => to_y[0] + to_y[1],
        Stops::Both => {
            // the further wall: `x`, less what `x` is nearer by, zero at the vertex and of
            // opposite signs at the feet, so a triangle of its own
            let nearer = [to_x[0] - to_y[0], to_x[1] - to_y[1]];
            let (a, b) = (nearer[0].max(nearer[1]), nearer[0].min(nearer[1]));
            assert!(a > 0.0 && b < 0.0);
            to_x[0] + to_x[1] - a * a / (a - b)
        }
    };
    area * (far - start) / 3.0
}

/// What a round of radius `r` takes off the edge at `k = 1/4`, stopped on `x = 10`: its section
/// `r² (tan(θ/2) - θ/2)`, `θ` between the two faces' normals, times the edge's length.
fn round_takes(r: f64) -> f64 {
    let angle = fmath::acos((5.0 / 425f64.sqrt()) / 2f64.sqrt());
    let length = 4.0 * (2.0 + 1.0 / 16.0f64).sqrt();
    r * r * (fmath::tan(angle / 2.0) - angle / 2.0) * length
}

fn map(name: &'static str, affine: Affine) -> Map {
    Map {
        name,
        affine,
        scale: 1.0,
    }
}

fn maps() -> Vec<Map> {
    let o = Point3::new(0.0, 0.0, 0.0);
    let turn = |axis, angle| Affine::rotation(o, axis, angle).unwrap();
    let flip = |n| Affine::reflection(o, n).unwrap();
    vec![
        Map::IDENTITY,
        map("turned", turn(Vec3::new(0.0, 0.0, 1.0), 90f64.to_radians())),
        map("tilted", turn(Vec3::new(1.0, 2.0, 3.0), 0.7)),
        map("mirrored in x", flip(Vec3::new(1.0, 0.0, 0.0))),
        map("mirrored in y", flip(Vec3::new(0.0, 1.0, 0.0))),
    ]
}

#[test]
fn a_chamfer_ends_on_the_squarer_wall_however_the_body_lies() {
    let body = body(0.25);
    assert!((vol(&body) - PLAIN).abs() < 1e-9 * PLAIN);
    let want = PLAIN - chamfer_takes(0.25, 1.0, Stops::X);
    assert!((want - 32_608.370_273_345_15).abs() < 1e-9, "{want}");
    for m in maps() {
        let b = moved(&body, &m).unwrap();
        let q = m.point(middle(0.25));
        let out = built(&b, &[ask(&b, q, Kind::Chamfer(1.0))], want, m.name);
        // the cap on the wall's plane is part of the wall, as the pin's is (row PF934)
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        assert_eq!(counts, [13, 30, 19], "{}", m.name);
    }
}

#[test]
fn a_round_ends_on_the_squarer_wall_however_the_body_lies() {
    let body = body(0.25);
    let want = PLAIN - round_takes(1.0);
    assert!((want - 32_610.385_777_676_845).abs() < 1e-9, "{want}");
    for m in maps() {
        let b = moved(&body, &m).unwrap();
        let q = m.point(middle(0.25));
        built(&b, &[ask(&b, q, Kind::Round(1.0))], want, m.name);
    }
}

/// A straight edge is one however it is written: the blend ends on the same wall with any one
/// of the vertex's four edges a NURBS line, and with every edge of the body one.
#[test]
fn straight_edges_written_as_nurbs_build_the_same() {
    let plain = body(0.25);
    let at = plain.vertices().find(|v| (v.point() - V).length() < 1e-9);
    let four: Vec<EdgeId> = at.unwrap().edges().map(scx_brep::Edge::id).collect();
    assert_eq!(four.len(), 4);
    let mut bodies: Vec<_> = four
        .iter()
        .map(|&x| (format!("{x}"), straight_nurbs(&plain, |g| g == x)))
        .collect();
    bodies.push(("all".to_owned(), straight_nurbs(&plain, |_| true)));
    let q = middle(0.25);
    for (what, b) in &bodies {
        let want = PLAIN - chamfer_takes(0.25, 1.0, Stops::X);
        built(b, &[ask(b, q, Kind::Chamfer(1.0))], want, what);
        // along a NURBS line the round's faces are traced, and checking them takes seconds
        let Some(EdgeShape::Curve { curve, .. }) = b.edge(edge_at(b, q)).map(|g| g.shape().clone())
        else {
            panic!("{what}");
        };
        if matches!(curve, Curve::Line(_)) {
            let want = PLAIN - round_takes(1.0);
            built(b, &[ask(b, q, Kind::Round(1.0))], want, what);
        }
    }
}

/// An edge whose first derivative is zero at the vertex still leaves it along its line, and the
/// blend ends on the same wall: the degenerate-edge arm of the pin's `edge_leaves_in_face`, which
/// reads the raw first derivative and answers that such an edge does not leave in the face,
/// where scx reads its direction from the first derivative that is not zero
/// (`scx_curve::Curve::tangent_dir`). Each of the vertex's three edges other than the blended
/// one is written so alone. (The blended edge written so: the next test.)
#[test]
fn an_edge_with_no_first_derivative_at_the_vertex_ends_the_blend_the_same() {
    let plain = body(0.25);
    let at = plain.vertices().find(|v| (v.point() - V).length() < 1e-9);
    let four: Vec<EdgeId> = at.unwrap().edges().map(scx_brep::Edge::id).collect();
    assert_eq!(four.len(), 4);
    let q = middle(0.25);
    let blended = edge_at(&plain, q);
    for &x in four.iter().filter(|&&x| x != blended) {
        let b = cusped_nurbs(&plain, |g| g == x);
        let what = format!("{x}");
        let want = PLAIN - chamfer_takes(0.25, 1.0, Stops::X);
        built(&b, &[ask(&b, q, Kind::Chamfer(1.0))], want, &what);
        let want = PLAIN - round_takes(1.0);
        built(&b, &[ask(&b, q, Kind::Round(1.0))], want, &what);
    }
}

/// The blended edge itself written with no first derivative at the vertex is the line it is
/// (row `PF1211`): the blend ends on the same wall and takes off the same, as the pin's does.
#[test]
fn a_blended_edge_with_no_first_derivative_at_the_vertex_ends_the_same() {
    let plain = body(0.25);
    let blended = edge_at(&plain, middle(0.25));
    let b = cusped_nurbs(&plain, |g| g == blended);
    for (kind, takes) in [
        (Kind::Chamfer(1.0), chamfer_takes(0.25, 1.0, Stops::X)),
        (Kind::Round(1.0), round_takes(1.0)),
    ] {
        let mut asked = ask(&plain, middle(0.25), kind);
        asked.edges = vec![blended];
        built(&b, &[asked], PLAIN - takes, &format!("{kind:?}"));
    }
}

/// The two corners of the upright, picked in either order, take the same off twice.
#[test]
fn both_corners_in_either_order() {
    let body = body(0.25);
    let right = middle(0.25);
    let left = Point3::new(-right.x, right.y, right.z);
    for (kind, takes) in [
        (Kind::Chamfer(1.0), chamfer_takes(0.25, 1.0, Stops::X)),
        (Kind::Round(1.0), round_takes(1.0)),
    ] {
        let one = |qs: [Point3; 2]| {
            let mut a = ask(&body, qs[0], kind);
            a.edges.push(edge_at(&body, qs[1]));
            a
        };
        let want = PLAIN - 2.0 * takes;
        built(&body, &[one([right, left])], want, "right first");
        built(&body, &[one([left, right])], want, "left first");
        let two = [ask(&body, left, kind), ask(&body, right, kind)];
        built(&body, &two, want, "two asks");
    }
}

/// Two walls equally square to the edge: neither is the one to end on, so the chamfer is cut by
/// both, the same solid in the body and its mirror images. Just either side of equal it ends on
/// the squarer of them, so the solid changes there.
#[test]
fn two_walls_equally_square_both_cut() {
    for (k, stops) in [
        (1.0, Stops::Both),
        (1.0 - 1e-6, Stops::X),
        (1.0 + 1e-6, Stops::Y),
    ] {
        let body = body(k);
        let want = PLAIN - chamfer_takes(k, 1.0, stops);
        for m in maps() {
            let b = moved(&body, &m).unwrap();
            let q = m.point(middle(k));
            let what = format!("{k} {}", m.name);
            built(&b, &[ask(&b, q, Kind::Chamfer(1.0))], want, &what);
        }
    }
}

/// `body` kept on the side of the plane through `at` that its normal `n` points away from.
fn kept(body: &Brep, at: Point3, n: Vec3) -> Brep {
    let x = n.cross(Vec3::new(0.3, 0.7, 0.2));
    let frame = Frame::new(at, n, x).unwrap();
    let w = 200.0;
    let tool = prism(&[[-w, -w], [w, -w], [w, w], [-w, w]], &frame, [0.0, w]);
    both(body, &tool, BooleanOp::Subtract)
}

/// A frame on the origin with its axes along the world's.
fn up() -> Frame {
    let o = Point3::new(0.0, 0.0, 0.0);
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The box from `a` to `b`.
fn block(a: [f64; 3], b: [f64; 3]) -> Brep {
    let at = [[a[0], a[1]], [b[0], a[1]], [b[0], b[1]], [a[0], b[1]]];
    prism(&at, &up(), [a[2], b[2]])
}

/// The refusal of one blend, a two-wall end's by what stopped it.
fn refused(body: &Brep, q: Point3, kind: Kind) -> InsertError {
    match with(|cx| {
        blend(body, &[ask(body, q, kind)], cx)
            .map(|_| ())
            .unwrap_err()
    }) {
        InsertError::EndFaces { cause, .. } => *cause,
        e => e,
    }
}

/// A larger blend ends on the same wall.
#[test]
fn larger_sizes_end_on_the_same_wall() {
    let body = body(0.25);
    for d in [3.0, 5.0, 8.0] {
        let what = format!("{d}");
        let want = PLAIN - chamfer_takes(0.25, d, Stops::X);
        built(
            &body,
            &[ask(&body, middle(0.25), Kind::Chamfer(d))],
            want,
            &what,
        );
        let want = PLAIN - round_takes(d);
        built(
            &body,
            &[ask(&body, middle(0.25), Kind::Round(d))],
            want,
            &what,
        );
    }
}

/// An upright only 0.5 deep: a blend that ends within its wall `x = 10` is built, one whose
/// line on the top runs past the wall's back edge is refused (the pin refuses it too).
#[test]
fn a_line_that_misses_the_wall_is_refused() {
    let low = kept(
        &body(0.25),
        Point3::new(0.0, 0.0, 29.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let blade = block([-10.0, -7.9, 20.0], [10.0, -7.4, 65.0]);
    let thin = both(&low, &blade, BooleanOp::Union);
    let plain = 25.8 * (20.0 * 28.0 - 2.0 * 8.0) + 0.5 * 20.0 * 36.0;
    let q = middle(0.25);
    let want = plain - chamfer_takes(0.25, 0.4, Stops::X);
    built(&thin, &[ask(&thin, q, Kind::Chamfer(0.4))], want, "chamfer");
    let want = plain - round_takes(0.4);
    built(&thin, &[ask(&thin, q, Kind::Round(0.4))], want, "round");
    for kind in [Kind::Chamfer(1.0), Kind::Round(1.0)] {
        let e = refused(&thin, q, kind);
        assert!(matches!(e, InsertError::Unrolled { .. }), "{e:?}");
    }
}

/// A closed hollow across the wall's plane under the vertex: no cap there is the body's
/// boundary, and the chamfer is refused, not cut by both walls (the pin builds a body that
/// crosses itself: `bug:blend-end-through-a-hollow-crosses-itself`).
#[test]
fn a_face_in_the_way_is_refused() {
    let hollow = block([9.9, -7.8, 28.5], [10.1, -7.6, 28.7]);
    let body = both(&body(0.25), &hollow, BooleanOp::Subtract);
    for kind in [Kind::Chamfer(1.5), Kind::Round(1.5)] {
        let e = refused(&body, middle(0.25), kind);
        assert!(
            matches!(
                &e,
                InsertError::Geom {
                    cause: GeomError::EndPlane { .. },
                    ..
                }
            ),
            "{e:?}"
        );
    }
}

/// Three edges at the vertex: an upright as wide as the slab's top has one wall there, and the
/// blend is cut by that wall.
#[test]
fn three_edges_keep_their_rule() {
    let b = body(0.25);
    let q = middle(0.25);
    let wide = both(
        &b,
        &block([-10.0, -30.0, 9.0], [10.0, 17.9, 65.0]),
        BooleanOp::Union,
    );
    let plain = vol(&wide);
    let want = plain - chamfer_takes(0.25, 1.0, Stops::X);
    built(&wide, &[ask(&wide, q, Kind::Chamfer(1.0))], want, "three");
    let want = plain - round_takes(1.0);
    built(&wide, &[ask(&wide, q, Kind::Round(1.0))], want, "three");
}

/// Five edges: the upright's corner cut off by a plane through the vertex, a face between the
/// two walls (row `PF976`). The cap on `x = 10` and the prism it closes lie on the kept side of
/// that plane, so the blend takes off what it takes with four edges, however the body lies.
#[test]
fn a_face_between_the_walls_ends_on_the_squarer() {
    let q = middle(0.25);
    let five = kept(&body(0.25), V, Vec3::new(1.0, -1.0, 1.5));
    let plain = vol(&five);
    for m in maps() {
        let b = moved(&five, &m).unwrap();
        let at = m.point(q);
        let what = format!("five {}", m.name);
        let want = plain - chamfer_takes(0.25, 1.0, Stops::X);
        built(&b, &[ask(&b, at, Kind::Chamfer(1.0))], want, &what);
        let want = plain - round_takes(1.0);
        built(&b, &[ask(&b, at, Kind::Round(1.0))], want, &what);
    }
}

/// Two faces between the walls, three edges between them: the corner cut by two planes
/// through the vertex, both clear of the cap.
#[test]
fn two_faces_between_the_walls_end_on_the_squarer() {
    let q = middle(0.25);
    let once = kept(&body(0.25), V, Vec3::new(1.0, -1.0, 1.5));
    let twice = kept(&once, V, Vec3::new(1.0, -0.3, 1.2));
    let plain = vol(&twice);
    assert!(plain < vol(&once) - 1e-3, "{plain} {}", vol(&once));
    let want = plain - chamfer_takes(0.25, 1.0, Stops::X);
    built(
        &twice,
        &[ask(&twice, q, Kind::Chamfer(1.0))],
        want,
        "chamfer",
    );
    let want = plain - round_takes(1.0);
    built(&twice, &[ask(&twice, q, Kind::Round(1.0))], want, "round");
}

/// A face in the way of the cap at a five-edge end: the hollow of `a_face_in_the_way_is_refused`
/// under the vertex, the corner cut off above it. No cap on `x = 10` is the body's boundary, and
/// the blend is refused by that wall, not cut by both nor called crowded. (A plane face between
/// the walls cannot reach the cap: a plane through the vertex that takes the upright's corner
/// and keeps the edge and both side edges leaves the triangle of the vertex and its feet whole.)
#[test]
fn a_face_in_the_way_at_five_edges_is_refused() {
    let five = kept(&body(0.25), V, Vec3::new(1.0, -1.0, 1.5));
    let hollow = block([9.9, -7.8, 28.5], [10.1, -7.6, 28.7]);
    let body = both(&five, &hollow, BooleanOp::Subtract);
    for kind in [Kind::Chamfer(1.5), Kind::Round(1.5)] {
        let e = refused(&body, middle(0.25), kind);
        assert!(
            matches!(
                &e,
                InsertError::Geom {
                    cause: GeomError::EndPlane { .. },
                    ..
                }
            ),
            "{e:?}"
        );
    }
}

/// Two walls seven degrees apart, the back one leaning by 5 degrees and the front one, the
/// squarer, by 2: the side edge along the top leaves the vertex within the tangency of the
/// front wall's plane, and the chamfer is cut by the walls that meet it, the back one alone.
#[test]
fn a_side_edge_along_the_other_wall_keeps_the_cut() {
    let [back, front] = [5f64, 2.0].map(|a| fmath::tan(a.to_radians()));
    let walls = [
        [10.0, -7.9],
        [10.0 - 27.9 * back, 20.0],
        [0.0, 20.0],
        [0.0, -20.0],
        [10.0 - 12.1 * front, -20.0],
    ];
    let upright = prism(&walls, &up(), [0.0, 65.0]);
    let shelf = block([5.0, -7.9, 0.0], [20.0, 17.0, 29.0]);
    let body = both(&upright, &shelf, BooleanOp::Union);
    let q = Point3::new(15.0, -7.9, 29.0);
    // the section's area times its length over its centroid, 1/3 in from the front
    let want = vol(&body) - 0.5 * (10.0 + back / 3.0);
    built(&body, &[ask(&body, q, Kind::Chamfer(1.0))], want, "chamfer");
}

/// Both sides running on smoothly into their end faces (5 degrees out), so that there is no
/// cliff: the end is cut by both end faces, as it was before row PF963. Their planes run on
/// under the chamfer, so `x` from the vertex it takes the triangle of legs 1 less the one of
/// legs `1 - 2 x tan 5°`: `1 / (12 tan 5°)` less than its prism.
#[test]
fn both_sides_smooth_keep_the_cut_by_both() {
    let slope = fmath::tan(5f64.to_radians());
    let flare = 20.0 * slope;
    let ring = |x: f64, top: f64| {
        [[-20.0, -20.0], [top, -20.0], [top, top], [-20.0, top]].map(|[y, z]| Point3::new(x, y, z))
    };
    let points = [ring(20.0, 0.0), ring(0.0, 0.0), ring(-20.0, flare)].concat();
    let mut rings = vec![vec![0, 1, 2, 3], vec![11, 10, 9, 8]];
    for k in [0, 4] {
        for i in 0..4 {
            let j = (i + 1) % 4;
            rings.push(vec![k + j, k + i, k + 4 + i, k + 4 + j]);
        }
    }
    let faces: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    let body = with(|cx| scx_make::polyhedron(&points, &faces, cx).unwrap().body);
    let q = Point3::new(10.0, 0.0, 0.0);
    let want = vol(&body) - (0.5 * 20.0 - 1.0 / (12.0 * slope));
    built(&body, &[ask(&body, q, Kind::Chamfer(1.0))], want, "chamfer");
}
