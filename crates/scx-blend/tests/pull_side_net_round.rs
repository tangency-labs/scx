// Written for solidcorex. Apache-2.0.
//! What `scx_bodyq::pull_side_facts` says a round is tangent to when the round is stored as its
//! spline net, as an opened body often has it, or is a blend with no closed form: the faces it
//! was rolled along, as for the same round stored as a torus or a cylinder, and no face it meets
//! at an angle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{Pull, TangentFace, nurbs_twin_of, pull_side_facts};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Each face's tangent faces against a pull along z, in the body's face order.
fn tangents(b: &Brep) -> Vec<Vec<TangentFace>> {
    let pull = Pull {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vec3::Z,
        on_plane: 1e-9,
    };
    let facts = pull_side_facts(b, &pull, &mut Budget::new(200_000), &Stop::new()).unwrap();
    facts.into_iter().map(|f| f.tangent).collect()
}

fn pairs(b: &Brep) -> BTreeSet<(FaceId, FaceId)> {
    let of = b.faces().zip(tangents(b));
    of.flat_map(|(f, with)| {
        with.into_iter().map(move |t| {
            assert!(t.shares_edge, "{t:?}");
            (f.id(), t.face)
        })
    })
    .collect()
}

fn faces(b: &Brep, is: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    let found = b.faces().filter(|f| is(f.surface()));
    found.map(scx_brep::Face::id).collect()
}

/// `b` with the edges both `x` and `y` run along rounded.
fn rounded(b: &Brep, [x, y]: [FaceId; 2], radius: f64, section: Section) -> Brep {
    let on = |e: &scx_brep::Edge<'_>, f| e.fins().any(|fin| fin.face == f);
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| on(e, x) && on(e, y))
        .map(scx_brep::Edge::id)
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(radius)),
        section,
    };
    blend(b, &[ask], &mut cx).unwrap().done.body
}

/// The upward plane at `z`.
fn plane_at(b: &Brep, z: f64) -> FaceId {
    let at = |s: &Surface| {
        matches!(s, Surface::Plane(p) if p.frame().z().dot(Vec3::Z).abs() > 0.99
            && (p.frame().origin().z - z).abs() < 1e-9)
    };
    let found = faces(b, at);
    assert_eq!(found.len(), 1);
    found[0]
}

/// A rod of radius 15 and height 20 with its top edge rounded at 2: the round is tangent to the
/// wall and the top, as a torus or as its net, also with the wall a net too; the foot, which
/// meets the wall square, is tangent to nothing.
#[test]
fn a_round_stored_as_its_net_is_tangent_to_what_it_was_rolled_along() {
    let rod = made::cylinder(&Frame::WORLD, mm(15.0), mm(20.0), &Document::default())
        .unwrap()
        .body;
    let wall = faces(&rod, |s| matches!(s, Surface::Cylinder(_)))[0];
    let b = rounded(&rod, [wall, plane_at(&rod, 20.0)], 2.0, Section::Circle);
    let wall = faces(&b, |s| matches!(s, Surface::Cylinder(_)))[0];
    let round = faces(&b, |s| matches!(s, Surface::Torus(_)))[0];
    let top = plane_at(&b, 20.0);
    let want = BTreeSet::from([(round, wall), (wall, round), (round, top), (top, round)]);
    assert_eq!(pairs(&b), want);
    let as_torus = tangents(&b);
    for nets in [vec![round], vec![wall], vec![round, wall]] {
        let twin = nurbs_twin_of(&b, &nets).unwrap().body;
        for f in &nets {
            let s = twin.face(*f).unwrap().surface();
            assert!(matches!(s, Surface::Nurbs(_)), "{s:?}");
        }
        assert_eq!(tangents(&twin), as_torus, "{nets:?}");
    }
    // the plain rod's wall as a net meets both ends square
    let wall = faces(&rod, |s| matches!(s, Surface::Cylinder(_)));
    let twin = nurbs_twin_of(&rod, &wall).unwrap().body;
    assert!(pairs(&twin).is_empty());
}

/// A block's edge rounded by a conic is a blend with no closed form: tangent to the two faces it
/// was rolled along and not to the two it ends on.
#[test]
fn a_conic_round_is_tangent_to_the_two_faces_it_was_rolled_along() {
    let block = made::block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let top = plane_at(&block, 4.0);
    let side = faces(&block, |s| {
        matches!(s, Surface::Plane(p) if p.frame().z().dot(Vec3::Y).abs() > 0.99
            && p.frame().origin().y.abs() < 1e-9)
    })[0];
    let conic = Section::Conic(Rho::new(0.5).unwrap());
    let b = rounded(&block, [top, side], 1.0, conic);
    let round = faces(&b, |s| matches!(s, Surface::Procedural(_)))[0];
    let of_round: BTreeSet<FaceId> = pairs(&b)
        .into_iter()
        .filter_map(|(f, g)| (f == round).then_some(g))
        .collect();
    let side = faces(&b, |s| {
        matches!(s, Surface::Plane(p) if p.frame().z().dot(Vec3::Y).abs() > 0.99
            && p.frame().origin().y.abs() < 1e-9)
    })[0];
    assert_eq!(of_round, BTreeSet::from([plane_at(&b, 4.0), side]));
    assert_eq!(pairs(&b).len(), 4);
}

/// A rod of radius 15 with a flat cut `t` round from where a plane would touch it meets the flat
/// at the angle `t`. The closed form counts the two tangent up to 1e-7 of the radius, `t` =
/// 4.47e-4; the wall as a net is told the same on either side of that.
#[test]
fn a_net_is_held_to_the_angle_the_closed_form_is() {
    let doc = Document::default();
    for (t, touch) in [
        (3e-4, true),
        (4.4e-4, true),
        (4.55e-4, false),
        (2e-3, false),
    ] {
        let (s, c) = (15.0 * fmath::sin(t), 15.0 * fmath::cos(t));
        let (a, b) = (Point2::new(-s, c), Point2::new(s, c));
        let segs = vec![
            Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let rod = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
            .unwrap()
            .body;
        let wall = faces(&rod, |s| matches!(s, Surface::Cylinder(_)));
        let twin = nurbs_twin_of(&rod, &wall).unwrap().body;
        assert_eq!(pairs(&rod).len(), if touch { 2 } else { 0 }, "{t}");
        assert_eq!(pairs(&twin), pairs(&rod), "{t}");
    }
}
