// Written for solidcorex. Apache-2.0.
//! The flat faces a round of a concave straight edge can be carried on past (row `PT204`,
//! the pin's `blend::carried_face`, #3252): which faces of an edge, and the slab that
//! carries each on. The pin's four tests, the sloped cut that ends the round for one face of
//! the edge only, and flat faces written as NURBS (row `PF1058`).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_blend::{
    CarriedFace, CarryError, OtherTurns, behind_other, carried_faces, past_edge_outline,
    slab_outline,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// An L of legs 40 and width 20, 10 high: its inner upright edge at (20, 20) is concave,
/// between the planes y = 20 (facing +y) and x = 20 (facing +x).
const L: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [40.0, 0.0],
    [40.0, 20.0],
    [20.0, 20.0],
    [20.0, 40.0],
    [0.0, 40.0],
];

/// The prism of the polygon `pts` (in xy, counter-clockwise) from z = 0 to `h`.
fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// `body` less everything on the side `n` points to of the plane through `at` with normal
/// `n`.
fn cut(body: &Brep, at: Point3, n: Vec3) -> Brep {
    let doc = Document::default();
    let hint = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let f = Frame::new(at, n, hint).unwrap();
    let corner = at - *f.x() * 200.0 - *f.y() * 200.0;
    let f = Frame::new(corner, n, hint).unwrap();
    let half = made::block(&f, [mm(400.0), mm(400.0), mm(200.0)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(body, &half, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The edge of `b` through `p`.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (s, t) = (curve.point(interval.min()), curve.point(interval.max()));
                let d = (t - s).length();
                let u = (p - s).dot(t - s) / (d * d);
                (0.0..=1.0).contains(&u) && (s + (t - s) * u - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn carried(b: &Brep, e: EdgeId, radius: f64) -> Result<Vec<CarriedFace>, CarryError> {
    carried_faces(b, e, radius, &mut Budget::new(1_000_000), &Stop::new())
}

/// The inner edge of the L carries both its faces on: the slab's frame starts at the edge's
/// start, runs the edge's 10 along it, and `along` × `across` is the face's outward normal.
/// The body's diagonal is √(40² + 40² + 10²) = √3300, so a radius 6 reaches 4 (√3300 + 6).
#[test]
fn an_inner_edge_of_an_l_carries_both_its_faces_on() {
    let b = prism(&L, 10.0);
    let e = edge_at(&b, Point3::new(20.0, 20.0, 5.0));
    let found = carried(&b, e, 6.0).unwrap();
    assert_eq!(found.len(), 2);
    let reach = 4.0 * (3300.0_f64.sqrt() + 6.0);
    let mut normals = Vec::new();
    for c in &found {
        assert!((c.along.length() - 1.0).abs() < 1e-12 && c.along.z.abs() > 1.0 - 1e-12);
        assert!((c.origin - Point3::new(20.0, 20.0, c.origin.z)).length() < 1e-9);
        assert!(c.across.dot(c.along).abs() < 1e-12);
        // the body's box may be padded: no less than the exact reach, and close
        assert!(
            c.reach >= reach - 1e-9 && c.reach < reach * 1.01,
            "{} vs {reach}",
            c.reach
        );
        assert_eq!(
            c.outline,
            [
                [0.0, -c.reach],
                [10.0, -c.reach],
                [10.0, c.reach],
                [0.0, c.reach]
            ]
        );
        assert_eq!(c.depth, [-c.reach, 0.0]);
        // the material in the face's plane stands toward the other face's inside: in y = 20
        // at x < 20, in x = 20 at y < 20
        let n = c.along.cross(c.across);
        let toward = c.across * c.other_side;
        assert!(
            (toward - Vec3::new(-n.y, -n.x, 0.0)).length() < 1e-9,
            "{toward:?} for {n:?}"
        );
        normals.push(n);
    }
    let is = |n: Vec3, x: f64, y: f64| (n - Vec3::new(x, y, 0.0)).length() < 1e-9;
    assert!(
        normals.iter().any(|&n| is(n, 1.0, 0.0)) && normals.iter().any(|&n| is(n, 0.0, 1.0)),
        "{normals:?}"
    );
}

/// The slab's outline between square ends is the rectangle of the edge's length and the
/// reach to either side. Between ends that lean alike (0.5 along for each unit across) it is
/// a parallelogram as wide. Where only the end leans, by 0.25, the traces close on the side
/// across is negative and cross 10 / 0.25 = 40 from the edge's line: a blend that touches the
/// face 6 from the edge has its slab reach (6 + 40) / 2 = 23 there, where the end's trace has
/// come back 0.25 x 23 = 5.75, and the full reach on the other side. Leaning the other way
/// the short side is the other one. A blend that touches the face as far off as the traces
/// cross, or further, has no slab. An argument that is not finite is refused, not carried
/// into the outline.
#[test]
fn the_slabs_outline_follows_its_ends_traces() {
    let reach = 500.0;
    assert_eq!(
        slab_outline(10.0, 0.0, 0.0, 6.0, reach).unwrap(),
        Some([[0.0, -reach], [10.0, -reach], [10.0, reach], [0.0, reach]])
    );
    assert_eq!(
        slab_outline(10.0, 0.5, 0.5, 6.0, reach).unwrap(),
        Some([
            [-250.0, -reach],
            [-240.0, -reach],
            [260.0, reach],
            [250.0, reach]
        ])
    );
    assert_eq!(
        slab_outline(10.0, 0.0, 0.25, 6.0, reach).unwrap(),
        Some([[0.0, -23.0], [4.25, -23.0], [135.0, reach], [0.0, reach]])
    );
    assert_eq!(
        slab_outline(10.0, 0.0, -0.25, 6.0, reach).unwrap(),
        Some([[0.0, -reach], [135.0, -reach], [4.25, 23.0], [0.0, 23.0]])
    );
    // the start leaning toward the end closes the same side as the end leaning back
    assert_eq!(
        slab_outline(10.0, 0.25, 0.0, 6.0, reach).unwrap(),
        Some([[-125.0, -reach], [10.0, -reach], [10.0, 23.0], [5.75, 23.0]])
    );
    // a reach short of the half-way point is the reach
    assert_eq!(
        slab_outline(10.0, 0.0, 0.25, 6.0, 20.0).unwrap(),
        Some([[0.0, -20.0], [5.0, -20.0], [15.0, 20.0], [0.0, 20.0]])
    );
    assert!(
        slab_outline(10.0, 0.0, 0.25, 39.0, reach)
            .unwrap()
            .is_some()
    );
    assert_eq!(slab_outline(10.0, 0.0, 0.25, 40.0, reach).unwrap(), None);
    assert_eq!(slab_outline(10.0, 0.0, -0.25, 41.0, reach).unwrap(), None);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for at in 0..5 {
            let mut args = [10.0, 0.0, 0.25, 6.0, reach];
            args[at] = bad;
            let [length, start, end, need, reach] = args;
            assert_eq!(
                slab_outline(length, start, end, need, reach),
                Err(CarryError::Argument),
                "{args:?}"
            );
        }
    }
}

/// Past the edge's line, on the other face's side of it, the region lies between the slab's
/// two ends out to the room asked for: a rectangle between square ends, on the side the other
/// face is. Where the end leans by 0.25 its far corner follows the trace (10 + 0.25 x 8 = 12
/// at 8 across, 10 - 0.25 x 8 = 8 on the other side), and the region stops where the slab
/// does (23 from the line on the side its traces close on). A room that is not finite and
/// positive is refused.
#[test]
fn the_region_past_the_edge_lies_between_the_slabs_ends() {
    let reach = 500.0;
    let square = slab_outline(10.0, 0.0, 0.0, 6.0, reach).unwrap().unwrap();
    assert_eq!(
        past_edge_outline(10.0, [0.0, 0.0], &square, 1.0, 8.0).unwrap(),
        [[0.0, 0.0], [10.0, 0.0], [10.0, 8.0], [0.0, 8.0]]
    );
    assert_eq!(
        past_edge_outline(10.0, [0.0, 0.0], &square, -1.0, 8.0).unwrap(),
        [[0.0, -8.0], [10.0, -8.0], [10.0, 0.0], [0.0, 0.0]]
    );
    let leaning = slab_outline(10.0, 0.0, 0.25, 6.0, reach).unwrap().unwrap();
    assert_eq!(
        past_edge_outline(10.0, [0.0, 0.25], &leaning, 1.0, 8.0).unwrap(),
        [[0.0, 0.0], [10.0, 0.0], [12.0, 8.0], [0.0, 8.0]]
    );
    assert_eq!(
        past_edge_outline(10.0, [0.0, 0.25], &leaning, -1.0, 8.0).unwrap(),
        [[0.0, -8.0], [8.0, -8.0], [10.0, 0.0], [0.0, 0.0]]
    );
    assert_eq!(
        past_edge_outline(10.0, [0.0, 0.25], &leaning, -1.0, 30.0).unwrap(),
        [[0.0, -23.0], [4.25, -23.0], [10.0, 0.0], [0.0, 0.0]]
    );
    for room in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            past_edge_outline(10.0, [0.0, 0.25], &leaning, 1.0, room),
            Err(CarryError::Argument),
            "{room}"
        );
    }
    assert_eq!(
        past_edge_outline(f64::NAN, [0.0, 0.25], &leaning, 1.0, 8.0),
        Err(CarryError::Argument)
    );
}

/// A convex edge of the L has nothing to carry on, and neither has the concave rim edge
/// between its top and a side. A radius that is not finite and positive is refused. The
/// inner edge of an L whose top is cut on a slope across both its faces (the cut's normal
/// (0.3, 0.3, 1)) has nothing to carry on either: the cut's plane holds neither face's
/// normal. (The pin's case is an L with tapered sides, whose flat top and bottom are not
/// square to its leaning inner edge; scx makes the slope with a cut.)
#[test]
fn convex_edges_and_unsquare_ends_carry_nothing() {
    let b = prism(&L, 10.0);
    let convex = edge_at(&b, Point3::new(40.0, 0.0, 5.0));
    assert!(carried(&b, convex, 6.0).unwrap().is_empty());
    let rim = edge_at(&b, Point3::new(30.0, 20.0, 10.0));
    assert!(carried(&b, rim, 6.0).unwrap().is_empty());
    let inner = edge_at(&b, Point3::new(20.0, 20.0, 5.0));
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(carried(&b, inner, bad), Err(CarryError::Argument), "{bad}");
    }
    let sloped = cut(&b, Point3::new(20.0, 20.0, 8.0), Vec3::new(0.3, 0.3, 1.0));
    let inner = edge_at(&sloped, Point3::new(20.0, 20.0, 4.0));
    assert!(carried(&sloped, inner, 6.0).unwrap().is_empty());
}

/// The inner edge of an L whose top is cut on a slope along the face x = 20 only (the cut's
/// normal (0, sin 30°, cos 30°) through (20, 20, 8)): the cut's plane holds that face's
/// normal and leans 30 degrees from square to the edge, so it ends the round there for that
/// face, whose slab's end follows its trace, tan 30° along the edge for each unit across. It
/// does not hold the normal of y = 20, which is not carried on. The flat bottom is square to
/// the edge: the start's trace is 0 exactly. The edge runs 8, the round of radius 2 touches
/// the faces 2 from it, and the slab is [`slab_outline`]'s for those.
#[test]
fn a_sloped_end_carries_on_the_face_whose_normal_it_holds() {
    let b = prism(&L, 10.0);
    let (s, c) = (0.5, 0.75_f64.sqrt());
    let sloped = cut(&b, Point3::new(20.0, 20.0, 8.0), Vec3::new(0.0, s, c));
    let inner = edge_at(&sloped, Point3::new(20.0, 20.0, 4.0));
    let found = carried(&sloped, inner, 2.0).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    let f = found[0];
    let n = f.along.cross(f.across);
    assert!((n - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9, "{n:?}");
    assert!((f.length - 8.0).abs() < 1e-9, "{}", f.length);
    // the bottom's trace is 0 exactly; the top's tan 30°, its sign as `across` makes it
    let up = f.along.z > 0.0;
    let [bottom, top] = if up { f.ends } else { [f.ends[1], f.ends[0]] };
    assert_eq!(bottom, 0.0);
    // the top rises as y falls: along the edge's start-to-end for each unit across
    let rise = -f.across.y * s / c * if up { 1.0 } else { -1.0 };
    assert!((top - rise).abs() < 1e-9, "{top} vs {rise}");
    assert_eq!(
        Some(f.outline),
        slab_outline(f.length, f.ends[0], f.ends[1], 2.0, f.reach).unwrap()
    );
    // the region past the edge is the slab's, out to the room
    assert_eq!(
        f.past_edge(5.0).unwrap(),
        past_edge_outline(f.length, f.ends, &f.outline, f.other_side, 5.0).unwrap()
    );
}

/// `b` with each face whose plane passes through `p` with normal `n` (either way) rewritten
/// as the NURBS image of its plane over its uv box.
fn as_nurbs(b: &Brep, p: Point3, n: Vec3) -> Brep {
    let ids: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(q) => {
                let m: Vec3 = q.frame().z().into();
                m.cross(n).length() < 1e-12 && (p - q.frame().origin()).dot(m).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert!(!ids.is_empty());
    let mut draft = b.clone().into_draft();
    for f in ids {
        let face = b.face(f).unwrap();
        let over = face.uv_box().unwrap();
        let over =
            Extent2d::from_bounds(over.x_min(), over.y_min(), over.x_max(), over.y_max()).unwrap();
        let image = face.surface().to_nurbs(&over).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row `PF1058`: the pin reads a face as planar within the body's tolerance, so a flat face
/// written as a NURBS surface carries on as its plane does. The L's face y = 20 and its top
/// (an end face of the edge) rewritten as NURBS give the analytic L's two slabs.
#[test]
fn a_flat_face_written_as_nurbs_carries_on_as_its_plane() {
    let b = prism(&L, 10.0);
    let nb = as_nurbs(
        &as_nurbs(&b, Point3::new(30.0, 20.0, 5.0), Vec3::new(0.0, 1.0, 0.0)),
        Point3::new(10.0, 10.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let nurbs = nb
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(nurbs, 2);
    let at = Point3::new(20.0, 20.0, 5.0);
    let want = carried(&b, edge_at(&b, at), 6.0).unwrap();
    let got = carried(&nb, edge_at(&nb, at), 6.0).unwrap();
    assert_eq!(got.len(), 2);
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.face, w.face);
        assert_eq!(g.ends, [0.0, 0.0]);
        assert_eq!(g.outline, w.outline);
        assert!((g.along - w.along).length() < 1e-9);
        assert!((g.across - w.across).length() < 1e-9);
        assert_eq!(g.other_side, w.other_side);
    }
}

/// Row `PF1379` (the pin's ops `plane_face_survives`, new at pin 303f928276): the L keeps a
/// face on each plane its inner edge's slabs carry on, read through the slab's own frame; a
/// plane 1 off, or facing the other way, holds no face of it. A frame not finite, or one
/// whose two directions span no plane, is refused. (The pin has no test of its own.)
#[test]
fn a_carried_face_is_found_on_its_plane_and_side() {
    let b = prism(&L, 10.0);
    let e = edge_at(&b, Point3::new(20.0, 20.0, 5.0));
    let survives = |o: Point3, a: Vec3, c: Vec3| {
        scx_blend::plane_face_survives(&b, o, a, c, &mut Budget::new(1_000_000), &Stop::new())
    };
    for c in carried(&b, e, 6.0).unwrap() {
        assert_eq!(survives(c.origin, c.along, c.across), Ok(true));
        let n = c.along.cross(c.across);
        assert_eq!(survives(c.origin + n, c.along, c.across), Ok(false));
        assert_eq!(survives(c.origin, c.along, -c.across), Ok(false));
    }
    let o = Point3::new(20.0, 20.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(survives(o, z, z * 2.0), Err(CarryError::Argument));
    assert_eq!(
        survives(o, Vec3::new(f64::NAN, 0.0, 0.0), z),
        Err(CarryError::Argument)
    );
}

/// The L's inner edge rounded at radius 3: the round's face as it leaves the face y = 20.
fn rounded_l() -> (Brep, Brep, Vec<(FaceId, EdgeId)>) {
    let b = prism(&L, 10.0);
    let e = edge_at(&b, Point3::new(20.0, 20.0, 5.0));
    let ask = scx_blend::BlendAsk {
        edges: vec![e],
        size: scx_blend::Size::Radius(mm(3.0)),
        section: scx_surface::blend::Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = scx_blend::blend(&b, &[ask], &mut cx).unwrap();
    let round = made.made[0].face();
    let rounded = made.done.body;
    let candidates = rounded
        .face(round)
        .unwrap()
        .uses()
        .map(|u| (round, u.edge().id()))
        .collect();
    (b, rounded, candidates)
}

/// The face of `b` on the plane through `p` whose normal has the larger y.
fn face_through(b: &Brep, p: Point3) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = Vec3::from(s.frame().z());
                n.y.abs() > 0.9 && (p - s.frame().origin()).dot(n).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// Row `PF1379` (the pin's ops `rolled_off_other_face`, new at pin 303f928276): the round of
/// the L's inner edge leaves the face y = 20 tangent along its rail at (23, 20), so it did not
/// roll off it. Against an L whose face there is turned 1 degree about the rail's line, the
/// round's normal turns past the pin's 0.25 degrees from that face's, and it rolled off;
/// turned 0.1 degree, it is within them. Only the rails (along z) are sampled: the round's
/// arcs at its ends are not. No candidates is no roll; an `along` not finite is refused. (The pin has no test of its own.)
#[test]
fn a_round_that_leaves_its_face_at_an_angle_rolled_off_it() {
    let (b, rounded, candidates) = rounded_l();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rolled = |body: &Brep, other: FaceId, c: &[(FaceId, EdgeId)], along: Vec3| {
        scx_blend::rolled_off_other_face(
            body,
            other,
            &rounded,
            c,
            along,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
    };
    let rail = Point3::new(23.0, 20.0, 5.0);
    assert_eq!(
        rolled(&b, face_through(&b, rail), &candidates, z),
        Ok(false)
    );
    let turned = |deg: f64| {
        let t = scx_num::fmath::tan(deg.to_radians());
        let pts = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 20.0 + 17.0 * t],
            [20.0, 20.0 - 3.0 * t],
            [20.0, 40.0],
            [0.0, 40.0],
        ];
        prism(&pts, 10.0)
    };
    let steep = turned(1.0);
    assert_eq!(
        rolled(&steep, face_through(&steep, rail), &candidates, z),
        Ok(true)
    );
    // the arcs at the round's ends run across z: sampled along x, nothing is read
    assert_eq!(
        rolled(
            &steep,
            face_through(&steep, rail),
            &candidates,
            Vec3::new(1.0, 0.0, 0.0)
        ),
        Ok(false)
    );
    let shallow = turned(0.1);
    assert_eq!(
        rolled(&shallow, face_through(&shallow, rail), &candidates, z),
        Ok(false)
    );
    assert_eq!(
        rolled(&steep, face_through(&steep, rail), &[], z),
        Ok(false)
    );
    assert_eq!(
        rolled(
            &b,
            face_through(&b, rail),
            &candidates,
            Vec3::new(f64::NAN, 0.0, 0.0)
        ),
        Err(CarryError::Argument)
    );
}

/// The signed area of the polygon `p`: positive where it runs counter-clockwise.
fn area(p: &[[f64; 2]]) -> f64 {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| 0.5 * (a[0] * b[1] - b[0] * a[1]))
        .sum()
}

/// A floor facing (0, 0, 1) and a wall facing (0, -0.8, 0.6) meet along x: the space behind
/// the wall starts a hair (1e-5 of the room) behind its plane and is as deep as the room and
/// twice as wide; along the edge it reaches the room past both ends. (The pin's
/// `the_space_behind_the_other_face_starts_at_its_plane`.)
#[test]
fn the_space_behind_the_other_face_starts_at_its_plane() {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let b = behind_other([x, y], 7.0, [-0.8, 0.6], None, 10.0).unwrap();
    assert_eq!((b.x, b.y), (y, Vec3::new(0.0, 0.0, 1.0)));
    assert_eq!(b.along, [-10.0, 17.0]);
    let off = b.outline.iter().map(|p| 0.6 * p[1] - 0.8 * p[0]);
    let nearest = off.clone().fold(f64::NEG_INFINITY, f64::max);
    let farthest = off.fold(f64::INFINITY, f64::min);
    assert!((nearest + 1e-4).abs() < 1e-12, "{nearest}");
    assert!((farthest + 10.0001).abs() < 1e-9, "{farthest}");
    assert!((area(&b.outline) - 200.0).abs() < 1e-9);
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let asked = behind_other([x, y], 7.0, [-0.8, 0.6], None, bad);
        assert_eq!(asked, Err(CarryError::Argument), "{bad}");
    }
}

/// The same wall, rounded from 3 off the edge's line on so that it stands up to 2 behind its
/// plane there: the space keeps a hair behind the plane below 3, and past it starts 2 deeper,
/// so it is smaller by 2 times what is left of the 10 past 3 (and the hair, 1e-4, below it).
/// Rounds that start past the room change nothing; one deeper than the room leaves nothing
/// past its start. Whichever way the wall faces, the outline runs counter-clockwise. (The pin's
/// `the_space_behind_a_wall_with_a_round_top_starts_deeper_there`.)
#[test]
fn the_space_behind_a_wall_with_a_round_top_starts_deeper_there() {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    for u in [-0.8_f64, 0.8] {
        let space = |turns: Option<[f64; 2]>| {
            let b = behind_other([x, y], 7.0, [u, 0.6], turns, 10.0).unwrap();
            for p in &b.outline {
                let back = -p[0] * u - p[1] * 0.6;
                let off = (p[1] * u - p[0] * 0.6) * u.signum();
                assert!((1e-4 - 1e-12..=10.0001 + 1e-9).contains(&back), "{back}");
                if let Some([from, deep]) = turns {
                    assert!(off < from || back > deep || from > 10.0, "{off}, {back}");
                }
            }
            area(&b.outline)
        };
        assert!((space(None) - 200.0).abs() < 1e-9);
        assert!((space(Some([3.0, 2.0])) - (200.0 - 2.0 * 7.0001)).abs() < 1e-9);
        assert!((space(Some([11.0, 2.0])) - 200.0).abs() < 1e-9);
        assert!((space(Some([3.0, 20.0])) - 10.0 * 12.9999).abs() < 1e-9);
    }
}

/// A step 10 long whose wall, from the floor at y = 20 up to y = 36, turns back at the top in a
/// quarter round of 4: seen from the floor's concave edge the wall runs on into a face that
/// starts 16 off and reaches 4 back. The floor runs into nothing smooth, and neither does a
/// wall whose top is sharp. (The pin's `a_wall_with_a_round_top_turns_back`.)
#[test]
fn a_wall_with_a_round_top_turns_back() {
    const STEP: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    let sharp = prism(&STEP, 10.0);
    let top = edge_at(&sharp, Point3::new(20.0, 40.0, 5.0));
    let rounded = crate::sc::round(&sharp, &[top], 4.0).unwrap();
    for (b, turns) in [(&sharp, None), (&rounded, Some([16.0, 4.0]))] {
        let e = edge_at(b, Point3::new(20.0, 20.0, 5.0));
        let found = carried(b, e, 6.0).unwrap();
        assert_eq!(found.len(), 2);
        for c in &found {
            assert!(c.other.is_some());
            let floor = c.along.cross(c.across).y > 0.5;
            turned(c.other_turns, if floor { turns } else { None }, 1e-9);
        }
    }
}

/// `got` is a turn from `want[0]` off the edge's line, `want[1]` deep, or none.
#[track_caller]
fn turned(got: OtherTurns, want: Option<[f64; 2]>, tol: f64) {
    match (got, want) {
        (OtherTurns::No, None) => {}
        (OtherTurns::Back { from, deep }, Some([f, d])) => assert!(
            (from - f).abs() < tol && (deep - d).abs() < tol,
            "{from}, {deep} against {want:?}"
        ),
        _ => panic!("{got:?} against {want:?}"),
    }
}

/// What the floor (the face facing +y) of the edge of `b` through `p` says of its wall.
fn floor_at(b: &Brep, p: Point3) -> CarriedFace {
    let found = carried(b, edge_at(b, p), 6.0).unwrap();
    *found
        .iter()
        .find(|c| c.along.cross(c.across).y > 0.5)
        .unwrap()
}

/// The L's upright wall x = 20 with a round hole square into it, 1.2 up from the inner edge and
/// halfway along it. Its mouth is rounded: the round leaves the wall on a circle of radius 1, so
/// it starts 0.2 up and turns 0.3 back. The answer is the same however the hole's own frame lies.
/// Turned by 45 degrees, the hull of that circle reaches 1.2 - √2 = -0.21, below the edge's line,
/// so a start read from it alone says nothing.
#[test]
fn a_rounded_mouth_of_a_hole_counts_from_its_lowest_point() {
    let l = prism(&L, 10.0);
    let up = Vec3::new(0.0, 1.0, 0.0);
    let mut lows = Vec::new();
    for deg in [0.0_f64, 45.0, 20.0] {
        let (c, s) = (
            scx_num::fmath::cos(deg.to_radians()),
            scx_num::fmath::sin(deg.to_radians()),
        );
        let into = Vec3::new(-1.0, 0.0, 0.0);
        let f = Frame::new(Point3::new(22.0, 21.2, 5.0), into, Vec3::new(0.0, c, s)).unwrap();
        let rod = made::cylinder(&f, mm(0.7), mm(8.0), &Document::default())
            .unwrap()
            .body;
        let bored = crate::sc::cut(&l, &rod);
        let mouth: Vec<EdgeId> = circles(&bored, 0.7, 20.0).iter().map(|e| e.0).collect();
        let lip = crate::sc::round(&bored, &mouth, 0.3).unwrap();
        let rim = circles(&lip, 1.0, 20.0);
        assert!(!rim.is_empty());
        lows.push(
            rim.iter()
                .map(|(_, low)| low - 20.0)
                .fold(f64::INFINITY, f64::min),
        );
        let floor = floor_at(&lip, Point3::new(20.0, 20.0, 5.0));
        turned(floor.other_turns, Some([0.2, 0.3]), 1e-6);
        let space = floor.behind_other(10.0).unwrap().unwrap();
        // 0.1 behind the wall: at 0.1 up it is in the space, at the hole's height it is not
        for (at, inside) in [(0.1, true), (0.5, false), (1.2, false), (3.0, false)] {
            let p = Point3::new(19.9, 20.0 + at, 5.0) - floor.origin;
            assert_eq!(
                holds(&space.outline, [p.dot(space.x), p.dot(space.y)]),
                inside,
                "{at} up, frame at {deg}"
            );
        }
        assert!((space.y - up).length() < 1e-9);
    }
    assert!(lows[0] > 0.1 && lows[1] < 0.0, "{lows:?}");
}

/// The circles of radius `r` in the plane x = `x` of `b`, each with the least y its hull reaches.
fn circles(b: &Brep, r: f64, x: f64) -> Vec<(EdgeId, f64)> {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let scx_curve::Curve::Circle(c) = curve else {
                return None;
            };
            let on = (c.radius().mm() - r).abs() < 1e-9 && (c.frame().origin().x - x).abs() < 1e-9;
            let (points, _) = curve.hull_points(interval.min(), interval.max())?;
            let low = points.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
            on.then_some((e.id(), low))
        })
        .collect()
}

/// Whether the polygon `p` holds `q` (not on its boundary).
fn holds(p: &[[f64; 2]], q: [f64; 2]) -> bool {
    let crossed = p.iter().zip(p.iter().cycle().skip(1)).filter(|(a, b)| {
        (a[1] > q[1]) != (b[1] > q[1])
            && q[0] < a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
    });
    crossed.count() % 2 == 1
}

/// A wall whose round runs on past the top: tangent to x = 20 at y = 30, radius 4 about (16, 30),
/// through 240 degrees, so it comes back down to 30 - 4 sin 60°, below the edge it shares with the
/// wall. It counts from there, 10 - 2√3 up from the inner edge at y = 20, and is 8 deep.
#[test]
fn a_round_that_comes_back_below_its_start_counts_from_its_lowest_point() {
    let half = 2.0 * 3.0_f64.sqrt();
    let end = [14.0, 30.0 - half];
    let pts = [
        end,
        [10.0, 24.0],
        [0.0, 24.0],
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 30.0],
    ];
    let mut outer: Vec<Segment> = pts
        .windows(2)
        .map(|w| Segment::line(Point2::new(w[0][0], w[0][1]), Point2::new(w[1][0], w[1][1])))
        .collect();
    outer.push(crate::sc::arc(
        [16.0, 30.0],
        4.0,
        0.0,
        240.0_f64.to_radians(),
    ));
    let b = crate::sc::extrude_xy(outer, vec![], 0.0, 10.0);
    let floor = floor_at(&b, Point3::new(20.0, 20.0, 5.0));
    turned(floor.other_turns, Some([10.0 - half, 8.0]), 1e-6);
}

/// A wall x = 20 wider than the floor it stands behind: it runs past both ends of the inner edge
/// and below it, and its two ends are rounded. Those rounds reach from below the edge's line to
/// the wall's top, but they lie past the edge's ends, where a round of the edge adds nothing, so
/// they take nothing from the space. A round of the wall's top edge as well still counts.
#[test]
fn rounds_past_the_edges_ends_take_nothing_from_the_space() {
    let wall = crate::sc::block([0.0, 0.0, -20.0], [20.0, 40.0, 50.0]);
    let b = crate::sc::union(
        &wall,
        &crate::sc::block([19.0, 5.0, 0.0], [21.0, 15.0, 10.0]),
    );
    let ends = crate::sc::edges_at(&b, &[[20.0, 30.0, -20.0], [20.0, 30.0, 30.0]]);
    let rounded = crate::sc::round(&b, &ends, 4.0).unwrap();
    let at = Point3::new(20.0, 20.0, 5.0);
    turned(floor_at(&rounded, at).other_turns, None, 0.0);
    let top = crate::sc::edges_at(&b, &[[20.0, 40.0, 5.0]]);
    let rounded = crate::sc::round(&b, &top, 4.0).unwrap();
    turned(floor_at(&rounded, at).other_turns, Some([16.0, 4.0]), 1e-6);
}

/// Where what the wall runs on into was not read, no space is given. A turn that starts below the
/// edge's line is refused.
#[test]
fn a_turn_that_is_not_known_gives_no_space() {
    let b = prism(&L, 10.0);
    let mut floor = floor_at(&b, Point3::new(20.0, 20.0, 5.0));
    assert!(floor.behind_other(10.0).unwrap().is_some());
    floor.other_turns = OtherTurns::Unread;
    assert_eq!(floor.behind_other(10.0), Ok(None));
    floor.other_turns = OtherTurns::Back {
        from: -1.0,
        deep: 2.0,
    };
    assert_eq!(floor.behind_other(10.0), Err(CarryError::Argument));
}

/// The L of legs 40, 5 thick and 20 wide, 35 of each free beside its inner edge at the origin.
const WIDE: [[f64; 2]; 6] = [
    [-5.0, -5.0],
    [35.0, -5.0],
    [35.0, 0.0],
    [0.0, 0.0],
    [0.0, 35.0],
    [-5.0, 35.0],
];

/// Row `PF12316` (#2624): `ask` of the inner edge of `b` as an application makes it that carries
/// `c`'s face on: the blend on the body with the slab joined on, what it adds cut back to the
/// face's `free`, joined to `b`. The volume, and whether it shows the warning signs, the carried
/// face gone and the round rolled off the other one: as `rolled_off_other_face` reads it, and as
/// the blend's own record says it ([`scx_blend::MadeBlend::OnEdge`]).
fn carried_on(b: &Brep, c: &CarriedFace, free: f64, ask: &scx_blend::BlendAsk) -> (f64, [bool; 2]) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let join = |a: &Brep, b: &Brep, op: BooleanOp| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let merge = scx_brep::op::MergeFaces::AcrossOperandEdges;
        scx_boolean::boolean_with(a, b, op, merge, &mut cx)
            .unwrap()
            .body
    };
    let segs = (0..4)
        .map(|i| {
            let (p, q) = (c.outline[i], c.outline[(i + 1) % 4]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let outline = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(c.origin, c.along.cross(c.across), c.along).unwrap();
    let span = Span::new(mm(c.depth[0]), mm(c.depth[1]));
    let slab = made::extrude(&outline, &frame, span, &doc).unwrap().body;
    let on = join(b, &slab, BooleanOp::Union);
    let edge = edge_at(&on, Point3::new(0.0, 0.0, 10.0));
    let asks = [scx_blend::BlendAsk {
        edges: vec![edge],
        ..ask.clone()
    }];
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let blended = scx_blend::blend(&on, &asks, &mut cx).unwrap();
    let rounded = &blended.done.body;
    let candidates: Vec<_> = blended
        .made
        .iter()
        .flat_map(|m| rounded.face(m.face()).unwrap().uses())
        .map(|u| (u.face().id(), u.edge().id()))
        .collect();
    let other = b
        .edge(ask.edges[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| *f != c.face)
        .unwrap();
    let grant = || Budget::new(1_000_000);
    let rolled = scx_blend::rolled_off_other_face(
        b,
        other,
        rounded,
        &candidates,
        c.along,
        &mut grant(),
        &stop,
    )
    .unwrap();
    let on_edge =
        (blended.made.iter()).any(|m| matches!(m.blend(), scx_blend::MadeBlend::OnEdge(_)));
    let fill = join(rounded, &on, BooleanOp::Subtract);
    // along the leg: away from the other leg's material
    let out = c.across * -c.other_side;
    let kept = cut(&fill, c.origin + out * free, out);
    let done = join(b, &kept, BooleanOp::Union);
    let survives =
        scx_blend::plane_face_survives(&done, c.origin, c.along, c.across, &mut grant(), &stop)
            .unwrap();
    let volume = scx_mass::volume(
        &done,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    (volume, [rolled && !survives, on_edge && !survives])
}

/// Row `PF12316` (#2624): the inside of an L whose legs are free for 35 each, blended with either
/// leg carried on. A round of 35 uses both faces up and is right. At 36 and 40 no ball touches
/// either face: the blend itself refuses them, and with a leg carried on the ball rolls on the other
/// leg's far edge, so the body that comes out ends on that edge and stands proud at the other
/// leg's end. Such a body shows both signs. A chamfer of 36 runs past both ends alike, 1 high at
/// each, and shows none. At 35.1 the round stands 0.16 degrees off the other leg, less than
/// the 0.25 `rolled_off_other_face` asks for, and only the blend's record tells it.
#[test]
fn a_round_past_both_legs_of_an_l_is_told_after_one_is_carried_on() {
    use scx_blend::{BlendAsk, Chamfer, Size};
    use scx_num::fmath;
    use scx_surface::blend::Section;
    let b = prism(&WIDE, 20.0);
    let e = edge_at(&b, Point3::new(0.0, 0.0, 10.0));
    let round = |r: f64| BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let chamfer = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(36.0))),
        section: Section::Chord,
    };
    // the area over a leg's 35 under the circle of `r` that touches the leg's plane and passes
    // through the other leg's far edge
    let under = |r: f64| {
        let far = (r * r - (r - 35.0) * (r - 35.0)).sqrt();
        let g = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
        35.0 * r - (g(far) - g(far - 35.0))
    };
    let square = 35.0 * 35.0;
    for (what, ask, reach, area, signs) in [
        ("round 35", round(35.0), 35.0, under(35.0), [false; 2]),
        ("round 35.1", round(35.1), 35.1, under(35.1), [false, true]),
        ("round 36", round(36.0), 36.0, under(36.0), [true; 2]),
        ("round 40", round(40.0), 40.0, under(40.0), [true; 2]),
        // the 36 by 36 triangle less the two of 1 past the legs' ends
        (
            "chamfer 36",
            chamfer,
            36.0,
            0.5 * 36.0 * 36.0 - 1.0,
            [false; 2],
        ),
    ] {
        assert!(area < square, "{what}: {area}");
        let found = carried(&b, e, reach).unwrap();
        assert_eq!(found.len(), 2, "{what}");
        for c in &found {
            let (volume, told) = carried_on(&b, c, 35.0, &ask);
            let expected = 7500.0 + 20.0 * area;
            assert!(
                (volume - expected).abs() <= 1e-9 * expected,
                "{what}: {volume} against {expected}"
            );
            assert_eq!(told, signs, "{what}, carried along {:?}", c.across);
        }
    }
    for r in [36.0, 40.0] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert!(
            matches!(
                scx_blend::blend(&b, &[round(r)], &mut cx),
                Err(scx_blend::InsertError::TooLarge { fits, .. }) if (fits - 35.0).abs() < 1e-9
            ),
            "round {r}"
        );
    }
}

/// Row `PF12316` (#2624): the signs alone do not make a body wrong. An L whose legs are free for 35
/// and `sqrt(1295)`, its inside rounded at 36 with the longer leg carried on: the circle about
/// `(sqrt(1295), 36)` touches the longer leg exactly at its real end and passes through the shorter
/// one's far edge. It uses the whole leg and nothing is cut back, so the body is the round asked
/// for, though the blend itself refuses it and the body shows both signs.
#[test]
fn a_round_that_ends_with_the_carried_leg_is_right_and_shows_the_same_signs() {
    use scx_num::fmath;
    let w = 1295f64.sqrt();
    let mut l = WIDE;
    (l[1][0], l[2][0]) = (w, w);
    let b = prism(&l, 20.0);
    let e = edge_at(&b, Point3::new(0.0, 0.0, 10.0));
    let ask = scx_blend::BlendAsk {
        edges: vec![e],
        size: scx_blend::Size::Radius(mm(36.0)),
        section: scx_surface::blend::Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        scx_blend::blend(&b, std::slice::from_ref(&ask), &mut cx),
        Err(scx_blend::InsertError::TooLarge { fits, .. }) if (fits - 35.0).abs() < 1e-9
    ));
    let found = carried(&b, e, 36.0).unwrap();
    let longer = (found.iter())
        .find(|c| (c.across * -c.other_side).x > 0.5)
        .unwrap();
    let (volume, signs) = carried_on(&b, longer, w, &ask);
    // the legs' section, and the area over the longer leg under the circle
    let under = 36.0 * w - 0.5 * (w + 1296.0 * fmath::asin(w / 36.0));
    let expected = 20.0 * (5.0 * (w + 40.0) + under);
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{volume} against {expected}"
    );
    assert_eq!(signs, [true; 2]);
}
