// Written for solidcorex. Apache-2.0.
//! Lofts from a chain of edges over several faces (issue 2742): a strip for each edge, each
//! tangent to the face beside it, judged against closed forms worked out by hand.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    Bound, EndOrder, PatchSide, SectionFrame, SheetBlendError, SheetBlendRefusal, chain_side, face,
    nurbs_sheet, section_frames_across,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Sphere, Surface};
use scx_surfacing::bridge::{
    BridgeError, BridgeUnsupported, ChainSide, CornerFault, Loft, LoftStrip, MIN_IN_PLANE,
    SectionFault, face_changes, loft_blend, loft_chain, stitch_loft,
};
use scx_testkit::bodies::made::{Span, extrude};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The rise of a slope of 5 degrees over a millimetre.
fn slope() -> f64 {
    fmath::tan(5f64.to_radians())
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-10).unwrap();
    area(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The edge of `b` whose middle is at `at`.
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let t = 0.5 * (interval.min() + interval.max());
                curve.point(t).distance(at) < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [one] = found.as_slice() else {
        panic!("{} edges at {at:?}", found.len())
    };
    *one
}

/// The four-cornered sheet on the bilinear surface of its corners.
fn quad(corners: [Point3; 4]) -> Brep {
    let linear = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, corners.iter().map(|c| [c.x, c.y, c.z]).collect()).unwrap();
    let s = NurbsSurface::new(linear(), linear(), net, None).unwrap();
    with_cx(|cx| nurbs_sheet(s, None, cx)).unwrap().body
}

fn sewn(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| stitch(&[a, b], Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The level sheet `0..10` by `0..10` at `z = 10`, and one beside it from `x = 10` to `20` that
/// rises by `along` to a millimetre of `x` and by `back` to a millimetre of `y`. They meet in the
/// vertex `(10, 0, 10)`, in a whole edge where `back` is 0.
fn two_tops(along: f64, back: f64) -> Brep {
    let level = quad([
        p(0.0, 0.0, 10.0),
        p(0.0, 10.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 10.0, 10.0),
    ]);
    let z = |x: f64, y: f64| 10.0 + along * (x - 10.0) + back * y;
    let on = |x: f64, y: f64| p(x, y, z(x, y));
    let other = quad([on(10.0, 0.0), on(10.0, 10.0), on(20.0, 0.0), on(20.0, 10.0)]);
    sewn(&level, &other)
}

/// The front edges of [`two_tops`], the level one first.
fn fronts(b: &Brep, along: f64) -> [EdgeId; 2] {
    [
        edge_at(b, p(5.0, 0.0, 10.0)),
        edge_at(b, p(15.0, 0.0, 10.0 + 5.0 * along)),
    ]
}

fn side<'a>(body: &'a Brep, chain: &'a [EdgeId], order: EndOrder) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order,
        align: None,
        seam: None,
    }
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(Curve::Line(Line::new(a, b - a).unwrap()), over(0.0, 1.0))
}

/// The lines from point to point.
fn lines(points: &[Point3]) -> Vec<PatchSide> {
    points.windows(2).map(|w| line(w[0], w[1])).collect()
}

/// The parameter at an angle in degrees round a surface whose whole turn is `period` long in it.
fn turn(period: f64, degrees: f64) -> f64 {
    Arcs::turn(period).parameter(degrees.to_radians())
}

/// The arc of radius `r` about the z axis at height `z`, between two angles in degrees.
fn arc(r: f64, z: f64, from: f64, to: f64) -> PatchSide {
    let frame = Frame::new(p(0.0, 0.0, z), UP, v(1.0, 0.0, 0.0)).unwrap();
    let c = Circle::new(frame, mm(r), Sense::Forward).unwrap();
    PatchSide::new(Curve::Circle(c), over(from.to_radians(), to.to_radians()))
}

fn loft(start: &ChainSide<'_>, sections: &[Vec<PatchSide>]) -> Result<Loft, BridgeError> {
    with_cx(|cx| loft_chain(start, sections, 0.0, 9, cx))
}

/// The point, `S_u`, `S_v` and `S_uu` of a strip at `(u, w)`, read from inside.
fn jet(s: &LoftStrip, u: f64, w: f64) -> [Vec3; 4] {
    let from = |t: f64| {
        if t >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let sides = [from(u), from(w)];
    let j = s.blend.surface.jet::<2>([u, w], sides).unwrap();
    [(0, 0), (1, 0), (0, 1), (2, 0)].map(|(i, k)| {
        let q = j.get(i, k).unwrap();
        v(q[0], q[1], q[2])
    })
}

fn at(s: &LoftStrip, u: f64, w: f64) -> Point3 {
    let q = jet(s, u, w)[0];
    p(q.x, q.y, q.z)
}

/// The angle between two planes given by their normals, in degrees.
fn degrees(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b).abs()).to_degrees()
}

/// The largest angle between a strip and the face it leaves, over 401 places along the edge,
/// stations and between them, in degrees. `up` is the face's normal at a point.
fn off_face(s: &LoftStrip, up: impl Fn(Point3) -> Vec3) -> f64 {
    (0..=400)
        .map(|i| {
            let [q, su, sv, _] = jet(s, 0.0, f64::from(i) / 400.0);
            degrees(su.cross(sv), up(p(q.x, q.y, q.z)))
        })
        .fold(0.0, f64::max)
}

/// Every strip ends on the edge the next one starts on, point by point within the rounding of two
/// evaluations. Gives the largest angle between two neighbours along the edges they share.
fn neighbours_share_their_edges(l: &Loft) -> f64 {
    let mut most = 0.0_f64;
    for w in l.strips.windows(2) {
        for i in 0..=64 {
            let u = f64::from(i) / 64.0;
            let ([q, su, sv, _], [r, tu, tv, _]) = (jet(&w[0], u, 1.0), jet(&w[1], u, 0.0));
            assert!((q - r).length() < 1e-13, "at {u}: {}", (q - r).length());
            most = most.max(degrees(su.cross(sv), tu.cross(tv)));
        }
    }
    most
}

fn clean(b: &Brep, class: Class) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == class, "{r:?}");
}

/// The strip from an edge along the way `d` to an edge moved by `(0, -10, -5)`, tangent to the
/// level at the start: with the chord `5 sqrt 5` and a third of it as the speed `c`, a section is
/// `y = -(c u + (10 - c) u^2)`, `z = -5 u^2` from its point of the edge.
fn drop(u: f64) -> (f64, f64) {
    let c = 5.0 * 5f64.sqrt() / 3.0;
    (-(c * u + (10.0 - c) * u * u), -5.0 * u * u)
}

/// The area that section sweeps along the edge from `(x, 0, z)` to `(x + 10, 0, z + 10 k)`:
/// ten times the integral of `sqrt((1 + k^2) y'^2 + z'^2)` over `u`, in closed form as the root
/// of the quadratic `a u^2 + b u + d`.
fn swept(k: f64) -> f64 {
    let c = 5.0 * 5f64.sqrt() / 3.0;
    let (g, m) = (1.0 + k * k, 2.0 * (10.0 - c));
    let (a, b, d) = (g * m * m + 100.0, 2.0 * g * c * m, g * c * c);
    let whole = |u: f64| {
        let root = (a * u * u + b * u + d).sqrt();
        (2.0 * a * u + b) / (4.0 * a) * root
            + (4.0 * a * d - b * b) / (8.0 * a * a.sqrt())
                * fmath::ln(2.0 * a * u + b + 2.0 * a.sqrt() * root)
    };
    10.0 * (whole(1.0) - whole(0.0))
}

/// A level top and one that rises by 5 degrees along the chain: two strips, each the closed form
/// above its own edge, each in its own top's plane at the start, meeting in one edge.
#[test]
fn a_level_and_a_sloping_top_loft_as_two_strips() {
    let t = slope();
    let body = two_tops(t, 0.0);
    let chain = fronts(&body, t);
    let below = lines(&[
        p(0.0, -10.0, 5.0),
        p(10.0, -10.0, 5.0),
        p(20.0, -10.0, 5.0 + 10.0 * t),
    ]);
    let l = loft(&side(&body, &chain, EndOrder::G1), &[below]).unwrap();
    assert_eq!(l.strips.len(), 2);
    for (k, (s, rise)) in l.strips.iter().zip([0.0, t]).enumerate() {
        assert_eq!(s.edge, chain[k]);
        for (i, j) in (0..=16).flat_map(|i| (0..=16).map(move |j| (i, j))) {
            let (u, w) = (f64::from(i) / 16.0, f64::from(j) / 16.0);
            let x = 10.0 * (f64::from(u8::try_from(k).unwrap()) + w);
            let (y, z) = drop(u);
            let want = p(x, y, 10.0 + rise * (x - 10.0) + z);
            assert!(at(s, u, w).distance(want) < 1e-9, "strip {k} at ({u}, {w})");
        }
        let off = off_face(s, |_| v(-rise, 0.0, 1.0));
        assert!(off < 1e-9, "strip {k} leaves its top by {off} degrees");
    }
    assert_ne!(l.strips[0].face, l.strips[1].face);
    neighbours_share_their_edges(&l);
    let sheet = with_cx(|cx| stitch_loft(&l, None, Want::Sheets, cx)).unwrap();
    assert_eq!(counts(&sheet), (2, 7, 6));
    clean(&sheet, Class::Sheet);
    near(area_of(&sheet), swept(0.0) + swept(t), 1e-6);
    // sewn on to the two tops: four faces round the vertex the chain turns at
    let whole = with_cx(|cx| stitch_loft(&l, Some(&body), Want::Sheets, cx)).unwrap();
    assert_eq!(counts(&whole), (4, 12, 9));
    clean(&whole, Class::Sheet);
    near(
        area_of(&whole),
        swept(0.0) + swept(t) + 100.0 + 100.0 * (1.0 + t * t).sqrt(),
        1e-6,
    );
}

/// The same two blocks as one solid, whose front is one face: straight on from the tops where
/// that is asked, down the front where nothing is, and the strips say which.
#[test]
fn the_face_beside_a_solid_s_edge_is_chosen_by_the_direction_asked() {
    let t = slope();
    let outline = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0 + 10.0 * t),
        (10.0, 10.0),
        (0.0, 10.0),
    ];
    let corner = |i: usize| Point2::new(outline[i % 5].0, outline[i % 5].1);
    let sides = (0..5)
        .map(|i| Segment::Line {
            start: corner(i),
            end: corner(i + 1),
        })
        .collect();
    let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
    // the outline stands in x and z, its frame's z runs to the front
    let upright = Frame::new(p(0.0, 10.0, 0.0), v(0.0, -1.0, 0.0), v(1.0, 0.0, 0.0)).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    let body = extrude(&region, &upright, span, &doc()).unwrap().body;
    let chain = fronts(&body, t);
    let below = [lines(&[
        p(0.0, -10.0, 5.0),
        p(10.0, -10.0, 5.0),
        p(20.0, -10.0, 5.0 + 10.0 * t),
    ])];
    let on = ChainSide {
        align: Some(p(10.0, -10.0, 10.0)),
        ..side(&body, &chain, EndOrder::G1)
    };
    let l = loft(&on, &below).unwrap();
    for (s, rise) in l.strips.iter().zip([0.0, t]) {
        assert!(off_face(s, |_| v(-rise, 0.0, 1.0)) < 1e-9);
        assert!(at(s, 0.5, 0.5).y < 0.0);
    }
    neighbours_share_their_edges(&l);
    let faces = [l.strips[0].face, l.strips[1].face];
    assert_ne!(faces[0], faces[1]);
    let down = loft(&side(&body, &chain, EndOrder::G1), &below).unwrap();
    assert_eq!(down.strips[0].face, down.strips[1].face);
    for s in &down.strips {
        assert!(!faces.contains(&s.face));
        assert!(off_face(s, |_| v(0.0, 1.0, 0.0)) < 1e-9);
    }
}

/// Where the second top slopes to the back, the front edges run on in one line and the two tops
/// meet in it alone, so no edge leaves the vertex along both. Refused by name at the vertex, on
/// sheets and on two solids made one. Held in position alone the loft asks no direction and is
/// two ruled strips.
#[test]
fn tops_turned_about_the_chain_are_refused_at_the_vertex() {
    let t = slope();
    let sheets = two_tops(0.0, t);
    let block = |outline: &[(f64, f64)], x: f64| {
        let n = outline.len();
        let corner = |i: usize| Point2::new(outline[i % n].0, outline[i % n].1);
        let sides = (0..n)
            .map(|i| Segment::Line {
                start: corner(i),
                end: corner(i + 1),
            })
            .collect();
        let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
        // the outline stands in y and z, extruded along x
        let frame = Frame::new(p(x, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)).unwrap();
        extrude(&region, &frame, Span::new(mm(0.0), mm(10.0)), &doc())
            .unwrap()
            .body
    };
    let level = block(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)], 0.0);
    let high = 10.0 + 10.0 * t;
    let sloping = block(&[(0.0, 0.0), (10.0, 0.0), (10.0, high), (0.0, 10.0)], 10.0);
    let solid = with_cx(|cx| boolean(&level, &sloping, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let below = [lines(&[p(0.0, -10.0, 5.0), p(20.0, -10.0, 5.0)])];
    for body in [&sheets, &solid] {
        let chain = fronts(body, 0.0);
        let on = ChainSide {
            align: Some(p(10.0, -10.0, 10.0)),
            ..side(body, &chain, EndOrder::G1)
        };
        let Err(BridgeError::ChainCorner {
            side: 0,
            edges: Some(edges),
            at,
            fault: CornerFault::NoDirection,
        }) = loft(&on, &below)
        else {
            panic!("not refused at the vertex")
        };
        assert_eq!(edges, chain);
        assert!(at.distance(p(10.0, 0.0, 10.0)) < 1e-9);
        let changes = with_cx(|cx| face_changes(&on, p(0.0, 0.0, 0.0), cx)).unwrap();
        assert_eq!(changes.len(), 1);
        near(changes[0].angle.to_degrees(), 5.0, 1e-9);
        near(changes[0].turn, 0.0, 1e-12);
        assert!(changes[0].leave.is_none());
        let flat = ChainSide {
            order: EndOrder::G0,
            ..on
        };
        let l = loft(&flat, &below).unwrap();
        assert_eq!(l.strips.len(), 2);
        for (s, x) in l.strips.iter().zip([0.0, 10.0]) {
            let want = p(x + 5.0, -5.0, 7.5);
            assert!(self::at(s, 0.5, 0.5).distance(want) < 1e-9);
        }
        neighbours_share_their_edges(&l);
    }
}

/// A caller asks where the face changes: once along two tops, at the vertex, with the angle
/// between them, how far the chain turns and the way both are left; nowhere along one face, a
/// corner of the chain or not.
#[test]
fn a_chain_says_where_the_face_beside_it_changes() {
    let t = slope();
    let ahead = p(10.0, -20.0, 10.0);
    // the planes z = 10 and z = 10 + t (x - 10) + s y meet along (s, -t, 0); the front edge of
    // the second runs along (1, 0, t)
    for s in [0.0, 0.5 * t, t] {
        let body = two_tops(t, s);
        let chain = fronts(&body, t);
        let changes =
            with_cx(|cx| face_changes(&side(&body, &chain, EndOrder::G2), ahead, cx)).unwrap();
        assert_eq!(changes.len(), 1);
        let c = &changes[0];
        assert_eq!(c.edges, chain);
        assert_ne!(c.faces[0], c.faces[1]);
        near(c.at.along(), 10.0, 1e-9);
        assert!(c.at.point().distance(p(10.0, 0.0, 10.0)) < 1e-9);
        near(c.angle, fmath::atan2((s * s + t * t).sqrt(), 1.0), 1e-12);
        near(c.turn.to_degrees(), 5.0, 1e-9);
        let leave = c.leave.unwrap();
        let way = v(s, -t, 0.0) * (1.0 / (s * s + t * t).sqrt());
        assert!((leave.frame.leave - way).length() < 1e-12);
        near(leave.apart[0], 0.0, 0.0);
    }
    // round both tops, from the vertex: there and where they part at the back
    let body = two_tops(t, 0.0);
    let ring = [
        p(15.0, 0.0, 10.0 + 5.0 * t),
        p(20.0, 5.0, 10.0 + 10.0 * t),
        p(15.0, 10.0, 10.0 + 5.0 * t),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
        p(5.0, 0.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let on = side(&body, &ring, EndOrder::G1);
    let changes = with_cx(|cx| face_changes(&on, p(60.0, 5.0, 10.0), cx)).unwrap();
    let [a, b] = changes.as_slice() else {
        panic!("{} changes", changes.len())
    };
    let long = 10.0 * (1.0 + t * t).sqrt();
    near(a.at.along(), 0.0, 0.0);
    near(b.at.along(), 10.0 + 2.0 * long, 1e-9);
    assert_eq!((a.edges, b.edges), ([ring[5], ring[0]], [ring[2], ring[3]]));
    assert_eq!(a.faces, [b.faces[1], b.faces[0]]);
    // the chain round a corner of one top: a corner, and no other face
    let top = quad([
        p(0.0, 0.0, 10.0),
        p(0.0, 20.0, 10.0),
        p(20.0, 0.0, 10.0),
        p(20.0, 20.0, 10.0),
    ]);
    let chain = [
        edge_at(&top, p(10.0, 0.0, 10.0)),
        edge_at(&top, p(20.0, 10.0, 10.0)),
    ];
    let on = side(&top, &chain, EndOrder::G1);
    let none = with_cx(|cx| face_changes(&on, p(40.0, -20.0, 10.0), cx)).unwrap();
    assert!(none.is_empty());
}

/// Two tops turned both along and about the chain: the edge between the strips leaves askew,
/// along the line the tops meet in, and each strip still leaves its own top flat all along.
#[test]
fn a_shared_edge_leaves_along_the_line_the_faces_meet_in() {
    let t = slope();
    let body = two_tops(t, t);
    let chain = fronts(&body, t);
    let below = [lines(&[p(0.0, -10.0, 5.0), p(20.0, -10.0, 5.0)])];
    for order in [EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        let l = loft(&side(&body, &chain, order), &below).unwrap();
        for (s, up) in l.strips.iter().zip([UP, v(-t, -t, 1.0)]) {
            let off = off_face(s, |_| up);
            assert!(off < 1e-6, "{order:?}: {off} degrees");
        }
        // t (x - 10) + t y = 0 where both planes are at z = 10: along (1, -1, 0)
        let way = jet(&l.strips[0], 0.0, 1.0)[1];
        assert!(
            (way.normalized().unwrap().as_vec() - v(1.0, -1.0, 0.0) * 0.5f64.sqrt()).length()
                < 1e-12
        );
        neighbours_share_their_edges(&l);
        let sheet = with_cx(|cx| stitch_loft(&l, None, Want::Sheets, cx)).unwrap();
        assert_eq!(counts(&sheet), (2, 7, 6));
        clean(&sheet, Class::Sheet);
    }
}

/// Round a corner of one flat top the strips meet on its mitre: the plane `x - 20 = -y`.
#[test]
fn a_corner_of_one_top_is_mitred() {
    let top = quad([
        p(0.0, 0.0, 10.0),
        p(0.0, 20.0, 10.0),
        p(20.0, 0.0, 10.0),
        p(20.0, 20.0, 10.0),
    ]);
    let chain = [
        edge_at(&top, p(10.0, 0.0, 10.0)),
        edge_at(&top, p(20.0, 10.0, 10.0)),
    ];
    let below = [lines(&[
        p(0.0, -10.0, 5.0),
        p(30.0, -10.0, 5.0),
        p(30.0, 20.0, 5.0),
    ])];
    let l = loft(&side(&top, &chain, EndOrder::G2), &below).unwrap();
    assert_eq!(l.strips.len(), 2);
    for (k, s) in l.strips.iter().enumerate() {
        assert!(off_face(s, |_| UP) < 1e-9);
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            let q = at(s, u, if k == 0 { 1.0 } else { 0.0 });
            near(q.x - 20.0 + q.y, 0.0, 1e-9);
            // the one strip is the other mirrored in that plane
            let w = f64::from(i) / 16.0;
            let r = at(&l.strips[1 - k], 0.5, 1.0 - w);
            assert!(at(s, 0.5, w).distance(p(20.0 - r.y, 20.0 - r.x, r.z)) < 1e-9);
        }
    }
    neighbours_share_their_edges(&l);
}

/// A piece of the wall of a cylinder of radius 10 about z, 6 high, from one angle to another
/// in degrees, its surface's own seam at the angle `seam`.
fn wall(from: f64, to: f64, seam: f64) -> Brep {
    let (sin, cos) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(p(0.0, 0.0, 0.0), UP, v(cos, sin, 0.0)).unwrap();
    let c = Cylinder::new(frame, mm(10.0), Sense::Forward).unwrap();
    let u = |a: f64| turn(10.0 * TAU, a - seam);
    let bound = Bound::Box(Extent2d::from_intervals(
        over(u(from), u(to)),
        over(0.0, 6.0),
    ));
    with_cx(|cx| face(&Surface::Cylinder(c), &bound, cx))
        .unwrap()
        .body
}

fn on_circle(r: f64, z: f64, degrees: f64) -> Point3 {
    let (sin, cos) = fmath::sin_cos(degrees.to_radians());
    p(r * cos, r * sin, z)
}

/// A round wall of two faces with its surfaces' seams anywhere, inside a face, on the joint or
/// beside it: the loft straight up to the same arc ten higher is the wall gone on, at G1 and G2,
/// and the joint shows no angle and no difference in curvature.
#[test]
fn a_round_wall_goes_on_wherever_its_seam_lies() {
    // sewing is slow, and done where the seam is inside a face and where it is on the joint
    for (seams, sew) in [
        ([0.0, 0.0], false),
        ([30.0, 100.0], true),
        ([60.0, 60.0], true),
        ([200.0, -20.0], false),
        ([40.0, 220.0], false),
    ] {
        let body = sewn(&wall(0.0, 60.0, seams[0]), &wall(60.0, 150.0, seams[1]));
        let chain = [
            edge_at(&body, on_circle(10.0, 6.0, 30.0)),
            edge_at(&body, on_circle(10.0, 6.0, 105.0)),
        ];
        let up = [vec![arc(10.0, 16.0, 0.0, 150.0)]];
        for order in [EndOrder::G1, EndOrder::G2] {
            let on = side(&body, &chain, order);
            let l = loft(&on, &up).unwrap();
            assert_eq!(l.strips.len(), 2);
            for (s, (from, to)) in l.strips.iter().zip([(0.0, 60.0), (60.0, 150.0)]) {
                let off = off_face(s, |q| v(q.x, q.y, 0.0));
                assert!(off < 1e-2, "seams {seams:?}: {off} degrees");
                for (i, j) in (0..=8).flat_map(|i| (0..=64).map(move |j| (i, j))) {
                    let (u, w) = (f64::from(i) / 8.0, f64::from(j) / 64.0);
                    let q = at(s, u, w);
                    let want = on_circle(10.0, q.z, from + (to - from) * w);
                    let off = q.distance(want);
                    assert!(off < 1e-5, "seams {seams:?} at ({u}, {w}): {off}");
                }
            }
            let crease = neighbours_share_their_edges(&l);
            assert!(crease < 1e-2, "seams {seams:?}: {crease} degrees");
            let c = with_cx(|cx| face_changes(&on, p(0.0, 0.0, 16.0), cx)).unwrap();
            assert_eq!(c.len(), 1);
            near(c[0].at.along(), 10.0 * 60f64.to_radians(), 1e-9);
            near(c[0].angle, 0.0, 1e-12);
            near(c[0].turn, 0.0, 1e-12);
            near(c[0].leave.unwrap().apart[0], 0.0, 1e-12);
            if order != EndOrder::G1 || !sew {
                continue;
            }
            let sheet = with_cx(|cx| stitch_loft(&l, Some(&body), Want::Sheets, cx)).unwrap();
            assert_eq!(sheet.faces().count(), 4);
            clean(&sheet, Class::Sheet);
            // ten more of the wall's 150 degrees, on six
            near(area_of(&sheet), 10.0 * 150f64.to_radians() * 16.0, 1e-3);
        }
    }
}

/// A flat top beside the top of a round bar that is tangent to it along the front edges' line,
/// radius 10: one tangent plane there, and the curvatures 0 and 1/10 across the chain. A G1 loft
/// takes both; a G2 one cannot leave the vertex with both curvatures and is refused by name.
#[test]
fn faces_that_curve_differently_loft_at_g1_and_are_refused_at_g2() {
    let level = quad([
        p(0.0, 0.0, 10.0),
        p(0.0, 5.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
    ]);
    // about x through (0, 0), its top line at z = 10; u runs from that line to the back
    let frame = Frame::new(p(10.0, 0.0, 0.0), v(-1.0, 0.0, 0.0), UP).unwrap();
    let bar = Cylinder::new(frame, mm(10.0), Sense::Forward).unwrap();
    // about 28 degrees of it
    let bound = Bound::Box(Extent2d::from_intervals(over(0.0, 5.0), over(-10.0, 0.0)));
    let round = with_cx(|cx| face(&Surface::Cylinder(bar), &bound, cx))
        .unwrap()
        .body;
    let body = sewn(&level, &round);
    let chain = fronts(&body, 0.0);
    let below = [lines(&[
        p(0.0, -10.0, 5.0),
        p(10.0, -10.0, 5.0),
        p(20.0, -10.0, 5.0),
    ])];
    let l = loft(&side(&body, &chain, EndOrder::G1), &below).unwrap();
    for (k, s) in l.strips.iter().enumerate() {
        assert!(off_face(s, |_| UP) < 1e-9);
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            let (y, z) = drop(u);
            let want = p(
                5.0 + 10.0 * f64::from(u8::try_from(k).unwrap()),
                y,
                10.0 + z,
            );
            assert!(at(s, u, 0.5).distance(want) < 1e-9);
        }
    }
    let on = side(&body, &chain, EndOrder::G2);
    let c = with_cx(|cx| face_changes(&on, p(10.0, -20.0, 10.0), cx)).unwrap();
    near(c[0].angle, 0.0, 1e-9);
    near(c[0].leave.unwrap().apart[0], 0.1, 1e-9);
    assert!(matches!(
        loft(&on, &below),
        Err(BridgeError::ChainCorner {
            fault: CornerFault::Curvature,
            ..
        })
    ));
}

/// A ball's cap in two faces, radius 10, left along its meridians at 30 degrees of latitude: the
/// direction turns all along the chain, and each strip follows it, at its stations and between.
#[test]
fn a_ball_is_left_along_its_meridians() {
    let ball = |from: f64, to: f64| {
        let s = Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap();
        let bound = Bound::Box(Extent2d::from_intervals(
            over(turn(1.0, from), turn(1.0, to)),
            // up from the equator
            over(0.5, Arcs::half().parameter(30f64.to_radians())),
        ));
        with_cx(|cx| face(&Surface::Sphere(s), &bound, cx))
            .unwrap()
            .body
    };
    let body = sewn(&ball(0.0, 40.0), &ball(40.0, 120.0));
    let r = 10.0 * fmath::cos(30f64.to_radians());
    let chain = [
        edge_at(&body, on_circle(r, 5.0, 20.0)),
        edge_at(&body, on_circle(r, 5.0, 80.0)),
    ];
    let up = [vec![arc(5.0, 12.0, 0.0, 120.0)]];
    let l = loft(&side(&body, &chain, EndOrder::G2), &up).unwrap();
    for s in &l.strips {
        let off = off_face(s, |q| v(q.x, q.y, q.z));
        assert!(off < 1e-2, "{off} degrees");
        // the ball's own curvature along the meridian: the part of S_uu along its normal is the
        // speed squared over the radius, towards the middle
        for w in [0.0, 0.3, 1.0] {
            let [q, su, _, suu] = jet(s, 0.0, w);
            near(suu.dot(q) / q.length() / su.dot(su), -0.1, 1e-4);
        }
    }
    assert!(neighbours_share_their_edges(&l) < 1e-2);
}

/// Through a section between: it is passed in each strip's own part, a section that runs the
/// other way is turned, one curve for the whole chain is shared out by length, and the chain
/// given backwards gives the same strips backwards.
#[test]
fn a_loft_passes_through_every_section_whichever_way_it_runs() {
    let t = slope();
    let body = two_tops(t, 0.0);
    let chain = fronts(&body, t);
    let middle = lines(&[
        p(20.0, -8.0, 6.0 + 10.0 * t),
        p(10.0, -8.0, 6.0),
        p(0.0, -8.0, 6.0),
    ]);
    let last = vec![line(p(0.0, -20.0, 0.0), p(20.0, -20.0, 0.0))];
    let sections = [middle, last];
    let l = loft(&side(&body, &chain, EndOrder::G1), &sections).unwrap();
    // the chain is 10 and 10 / cos 5 long: its vertex stands against that share of the last
    let share = 1.0 / (1.0 + (1.0 + t * t).sqrt());
    for w in [0.0, 0.25, 0.5, 1.0] {
        let [a, b] = [&l.strips[0], &l.strips[1]];
        assert!(at(a, 0.5, w).distance(p(10.0 * w, -8.0, 6.0)) < 1e-9);
        let rise = 6.0 + 10.0 * t * w;
        assert!(at(b, 0.5, w).distance(p(10.0 + 10.0 * w, -8.0, rise)) < 1e-9);
        let x = 20.0 * share;
        assert!(at(a, 1.0, w).distance(p(x * w, -20.0, 0.0)) < 1e-9);
        assert!(at(b, 1.0, w).distance(p(x + (20.0 - x) * w, -20.0, 0.0)) < 1e-9);
    }
    neighbours_share_their_edges(&l);
    let turned = [chain[1], chain[0]];
    let r = loft(&side(&body, &turned, EndOrder::G1), &sections).unwrap();
    for (s, q) in l.strips.iter().zip(r.strips.iter().rev()) {
        assert_eq!((s.edge, s.face), (q.edge, q.face));
        for (i, j) in (0..=8).flat_map(|i| (0..=8).map(move |j| (i, j))) {
            let (u, w) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
            assert!(at(s, u, w).distance(at(q, u, 1.0 - w)) < 1e-9);
        }
    }
}

/// From one edge the loft is one strip, the face [`loft_blend`] makes of the same frames.
#[test]
fn a_loft_from_one_edge_is_the_loft_it_was() {
    let body = two_tops(0.0, 0.0);
    let chain = [fronts(&body, 0.0)[0]];
    let (a, b) = (p(1.0, -10.0, 4.0), p(12.0, -11.0, 6.0));
    let toward = p(6.5, -10.5, 5.0) - p(5.0, 0.0, 10.0);
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2, EndOrder::G3] {
        let l = loft(&side(&body, &chain, order), &[vec![line(a, b)]]).unwrap();
        let [s] = l.strips.as_slice() else {
            panic!("one strip")
        };
        assert_eq!(s.stations, 9);
        let start = section_frames_across(
            &body,
            &chain,
            toward,
            9,
            MIN_IN_PLANE,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let end = (0..9)
            .map(|i| SectionFrame::at(a + (b - a) * (f64::from(i) / 8.0)))
            .collect();
        let one = with_cx(|cx| loft_blend(&[start, end], [order, EndOrder::G0], [0.0; 2], cx));
        let one = one.unwrap();
        for (i, j) in (0..=16).flat_map(|i| (0..=16).map(move |j| (i, j))) {
            let uv = [f64::from(i) / 16.0, f64::from(j) / 16.0];
            let q = one.surface.point(uv, [Approach::Below; 2]).unwrap();
            assert!(at(s, uv[0], uv[1]).distance(Point3::from_array(q)) < 1e-12);
        }
    }
}

/// Moved and turned in space the loft is the same one, moved and turned.
#[test]
fn a_loft_turned_in_space_is_the_same() {
    let t = slope();
    let frame = Frame::new(p(120.0, -35.0, 8.0), v(1.0, 2.0, 2.0), v(2.0, 1.0, -2.0)).unwrap();
    let to = |q: Point3| frame.origin() + *frame.x() * q.x + *frame.y() * q.y + *frame.z() * q.z;
    let z = |x: f64| 10.0 + t * (x - 10.0).max(0.0);
    let top = |x: [f64; 2]| {
        let c = [(x[0], 0.0), (x[0], 10.0), (x[1], 0.0), (x[1], 10.0)];
        quad(c.map(|(x, y)| to(p(x, y, z(x)))))
    };
    let body = sewn(&top([0.0, 10.0]), &top([10.0, 20.0]));
    let chain = [5.0, 15.0].map(|x| edge_at(&body, to(p(x, 0.0, z(x)))));
    let below = [0.0, 10.0, 20.0].map(|x| to(p(x, -10.0, z(x) - 5.0)));
    let l = loft(&side(&body, &chain, EndOrder::G1), &[lines(&below)]).unwrap();
    for (k, s) in l.strips.iter().enumerate() {
        for (i, j) in (0..=8).flat_map(|i| (0..=8).map(move |j| (i, j))) {
            let (u, w) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
            let x = 10.0 * (f64::from(u8::try_from(k).unwrap()) + w);
            let (y, dz) = drop(u);
            assert!(at(s, u, w).distance(to(p(x, y, z(x) + dz))) < 1e-9);
        }
    }
    neighbours_share_their_edges(&l);
}

/// What no strip runs to, or from, is refused by its own name.
#[test]
fn a_loft_refuses_by_name() {
    let body = two_tops(0.0, 0.0);
    let chain = fronts(&body, 0.0);
    let on = side(&body, &chain, EndOrder::G1);
    let straight = || lines(&[p(0.0, -10.0, 5.0), p(20.0, -10.0, 5.0)]);
    let fault = |section: Vec<PatchSide>| match loft(&on, &[straight(), section]) {
        Err(BridgeError::Section { section: 1, fault }) => fault,
        other => panic!("{other:?}"),
    };
    // a corner at a quarter of its length, inside the first strip
    let bent = [
        p(0.0, -20.0, 0.0),
        p(4.0, -23.0, 0.0),
        p(12.0, -17.0, 0.0),
        p(16.0, -20.0, 0.0),
    ];
    assert!(matches!(
        fault(lines(&bent)),
        SectionFault::Corner { at } if at.distance(bent[1]) < 1e-12
    ));
    let [a, b, c, _] = bent;
    assert!(matches!(fault(lines(&[a, b, c, a])), SectionFault::Closed));
    assert!(matches!(fault(Vec::new()), SectionFault::Curves(_)));
    assert!(matches!(
        fault(vec![line(a, b), line(p(4.0, -23.0, 1.0), c)]),
        SectionFault::Curves(_)
    ));
    assert!(matches!(
        fault(vec![arc(1.0, 0.0, 0.0, 360.0)]),
        SectionFault::Closed
    ));
    // one and a half zones long, three quarters of one for each edge
    let zone = doc().resolution().zone().mm();
    let end = p(4.0 + 1.5 * zone, -23.0, 0.0);
    assert!(matches!(
        fault(vec![line(b, end)]),
        SectionFault::Short { at, .. } if at.distance(b) < 1e-12
    ));
    // the same corner hidden inside one curve: no strip comes within the zone of it
    let hidden = chain_side(&lines(&bent[..3]), &doc()).unwrap();
    assert!(matches!(
        loft(&on, &[vec![hidden]]),
        Err(BridgeError::GapPastZone { .. })
    ));
    assert!(matches!(loft(&on, &[]), Err(BridgeError::Blend(_))));
    let few = with_cx(|cx| loft_chain(&on, &[straight()], 0.0, 4, cx));
    assert!(matches!(few, Err(BridgeError::BetweenStations(4))));
    let lost = ChainSide {
        align: Some(p(f64::NAN, 0.0, 0.0)),
        ..on
    };
    assert!(matches!(
        loft(&lost, &[straight()]),
        Err(BridgeError::AlignSeam)
    ));
    // edges that are no chain, and none
    let apart = [chain[0], edge_at(&body, p(20.0, 5.0, 10.0))];
    for (edges, want) in [
        (&apart[..], SheetBlendRefusal::NotChained { at: 1 }),
        (&[][..], SheetBlendRefusal::NoChain),
    ] {
        let off = side(&body, edges, EndOrder::G1);
        let Err(BridgeError::Frames(SheetBlendError::Refused(why))) = loft(&off, &[straight()])
        else {
            panic!("not refused as {want:?}")
        };
        assert_eq!(why, want);
        let asked = with_cx(|cx| face_changes(&off, p(0.0, -9.0, 0.0), cx));
        assert!(matches!(asked, Err(BridgeError::Frames(_))));
    }
    let rim = [
        p(5.0, 0.0, 10.0),
        p(15.0, 0.0, 10.0),
        p(20.0, 5.0, 10.0),
        p(15.0, 10.0, 10.0),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    assert!(matches!(
        loft(&side(&body, &rim, EndOrder::G1), &[straight()]),
        Err(BridgeError::Unsupported(BridgeUnsupported::ClosedLoft))
    ));
}
