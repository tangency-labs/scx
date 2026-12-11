// Written for solidcorex. Apache-2.0.
//! Row `PF2725`: an island on a rod whose wall profile's lines and arcs meet within a crease
//! far below what the chamfer resolves, chamfered round its foot.
//!
//! The part is a rod of radius 19.75 about z with an island standing out of it along x: a
//! rounded rectangle 5 by 8 with corners of radius 1.5, extruded along x from the rod's axis
//! to x = 21. The floor loop, where the island's walls meet the rod, is eight edges. Each arc of
//! the profile starts `CREASE` radians round from the point where it would meet its line
//! tangent, so the wall's line and arc faces fold by that much along their side edges, as a
//! profile's endpoints rounded to a few `1e-8` leave them (SolidCraft's thin groove). A
//! chamfer of 0.3 cannot tell the fold from tangency: the balls either side stand within the
//! body's zone of each other, so the side edges read smooth and the chamfer runs round the
//! loop as it does on the tangent profile. Read sharp, the side edges joined the chamfers
//! across them on a plane that one wall's rail leaves its face before reaching, and the
//! chamfer was refused (`JoinUncrossed`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, TraceError, blend, sides};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The fold (radians) at each of the profile's four line-to-arc joins: SolidCraft's groove
/// walls fold by 3.7e-8 to 1.0e-7.
const CREASE: f64 = 4e-8;

/// The floor's radius.
const FLOOR: f64 = 19.75;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn extruded(segs: Vec<Segment>, frame: &Frame, from: f64, to: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// The island's profile, `(y, z)`, counter-clockwise: each arc runs from `crease` radians on
/// from its tangent point to `crease` radians short of the other, and the lines between them
/// meet its ends, folded by `crease` there.
fn profile(crease: f64) -> Vec<Segment> {
    let p = Point2::new;
    let r = 1.5;
    // each corner's centre and the angle (half turns) its arc starts at, were it tangent
    let corners = [
        (p(1.0, -2.5), -0.5),
        (p(1.0, 2.5), 0.0),
        (p(-1.0, 2.5), 0.5),
        (p(-1.0, -2.5), 1.0),
    ];
    let at = |c: Point2, turns: f64| {
        let a = turns * core::f64::consts::PI;
        p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a))
    };
    let off = crease / core::f64::consts::PI;
    let mut segs = Vec::new();
    for (k, (c, a0)) in corners.iter().enumerate() {
        let (next, b0) = corners[(k + 1) % 4];
        let end = at(*c, a0 + 0.5 - off);
        segs.push(Segment::arc(*c, at(*c, a0 + off), end, Sense::Forward));
        segs.push(Segment::line(end, at(next, b0 + off)));
    }
    segs
}

/// The rod with the island of `profile(crease)` on it.
fn part(crease: f64) -> Brep {
    // the rod's seam on its far side, away from the island
    let back = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let rod = extruded(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            FLOOR,
            Sense::Forward,
        )],
        &back,
        -10.0,
        10.0,
    );
    let across = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let island = extruded(profile(crease), &across, 0.0, 21.0);
    with_cx(|cx| boolean(&rod, &island, BooleanOp::Union, cx).unwrap().body)
}

/// Whether `e`'s faces are two, one of them the floor.
fn on_floor(body: &Brep, e: EdgeId) -> bool {
    let edge = body.edge(e).unwrap();
    let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
    let floor = |f| match body.face(f).unwrap().surface() {
        Surface::Cylinder(c) => (c.radius().mm() - FLOOR).abs() < 1e-9,
        _ => false,
    };
    let mid_z = match edge.shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z,
        EdgeShape::Collapsed => f64::INFINITY,
    };
    faces.len() == 2 && faces[0] != faces[1] && faces.iter().any(|f| floor(*f)) && mid_z.abs() < 5.0
}

/// The floor loop: the eight edges where the island's walls meet the rod.
fn floor_loop(body: &Brep) -> Vec<EdgeId> {
    let edges: Vec<_> = body
        .edges()
        .map(Edge::id)
        .filter(|e| on_floor(body, *e))
        .collect();
    assert_eq!(edges.len(), 8);
    edges
}

/// The island's side edges: where its walls' lines and arcs meet, along x.
fn side_edges(body: &Brep) -> Vec<EdgeId> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
            (b - a).normalized().is_some_and(|along| {
                along.as_vec().x.abs() > 1.0 - 1e-12 && a.z.abs() > 2.4 && a.y.abs() > 0.9
            })
        })
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 8, "four lines met at both ends of four arcs");
    edges
}

/// The volume and its estimated error.
fn vol(b: &Brep) -> (f64, f64) {
    let v = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// The part chamfered 0.3 round its floor loop, checked Full and Solid: the volume the
/// chamfer adds, and the most it may stand from the true one's by the measures' estimated
/// errors and what the kernel claims of the faces the chamfer made (each within its recorded
/// accuracy, at least the zone, of its true surface, moving the volume by that times its
/// area).
fn chamfer_added(part: &Brep) -> (f64, f64) {
    let asks = [BlendAsk {
        edges: floor_loop(part),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.3))),
        section: Section::Chord,
    }];
    let out = with_cx(|cx| blend(part, &asks, cx)).unwrap().done.body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    let zone = out.resolution().zone().mm();
    let mut claimed = 0.0;
    for f in out.faces().filter(|f| part.face(f.id()).is_none()) {
        let claim = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let area = face_area(
            f,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        claimed += claim * (area.value + area.error);
    }
    let ((after, e0), (before, e1)) = (vol(&out), vol(part));
    (after - before, e0 + e1 + claimed)
}

/// The side edges read as blended edges ([`sides`]) keep the knife-edge rule to rounding:
/// the fold of `CREASE` shows its sides at any size, so a round of such an edge builds or
/// refuses as it did; only a side edge beside or across a round reads it smooth.
#[test]
fn a_creased_edge_read_for_rounding_it_shows_its_sides() {
    let part = part(CREASE);
    for e in side_edges(&part) {
        for size in [0.3, 3000.0] {
            let read = sides(&part, e, size, &mut Budget::unlimited(), &Stop::new());
            assert!(read.is_ok(), "{e:?} at {size}: {read:?}");
        }
    }
}

/// A fold just past what the chamfer resolves, `ABOVE` (the bound at 0.3 is
/// `2 atan(1e-5 / 0.6)`, 3.33e-5): the side edges stay sharp, and the chamfer gives the
/// answer it gave before side edges were read to the round's size (checked by hand with the
/// reading turned off: the same refusal at the same corner).
#[test]
fn a_crease_just_past_the_chamfer_s_resolution_stays_sharp() {
    const ABOVE: f64 = 4e-5;
    let part = part(ABOVE);
    let asks = [BlendAsk {
        edges: floor_loop(&part),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.3))),
        section: Section::Chord,
    }];
    // today's answer, the same with side edges read to rounding: the Join across the sharp
    // side edge is refused as the groove's was, for its own row; this test holds that the fold
    // past the bound is not read smooth
    let err = with_cx(|cx| blend(&part, &asks, cx)).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::JoinUncrossed { .. },
                ..
            })
        ),
        "{err:?}"
    );
}

/// The chamfer round the creased island builds, Full-clean, and adds what it adds round the
/// tangent island, within both builds' claims: the creased profile stands within
/// `1.5 CREASE^2` of the tangent one, far below what they resolve.
#[test]
fn a_chamfer_round_a_creased_island_runs_on_as_round_a_tangent_one() {
    let (creased, e0) = chamfer_added(&part(CREASE));
    let (tangent, e1) = chamfer_added(&part(0.0));
    assert!(tangent > 0.9, "{tangent}");
    assert!(
        (creased - tangent).abs() <= e0 + e1,
        "{creased} against {tangent}, within {}",
        e0 + e1
    );
}
