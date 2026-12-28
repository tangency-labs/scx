// Written for solidcorex. Apache-2.0.
//! Heal a round clipped by two planes on a tilted cylinder. The
//! original cylinder rim is the independent target for the repair.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::b3::{chamfer_ask, close, full_clean, has_vertex, vol};
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Document, EdgeShape, op::PlainCx};
use scx_curve::Curve;
use scx_local::{
    DeleteUnsupported, LocalCause, LocalError, LocalRefusal, ReplaceRefusal, delete_faces,
};
use scx_num::{
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Surface, blend::Section};

#[test]
fn removing_the_round_and_its_end_faces_restores_the_original_rim() {
    let d = Document::default();
    for (alpha, radius) in [(0.05_f64, 0.5), (0.04, 0.4)] {
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&d);
        let (s, c) = scx_num::fmath::sin_cos(alpha);
        let mm = Length::from_mm;
        let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
        let frame = Frame::new(
            Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c),
            Vec3::new(-s, 0., c),
            Vec3::new(c, 0., s),
        )
        .unwrap();
        let drum = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
            .unwrap()
            .body;
        let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
            .unwrap()
            .body;
        let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let edge = stock.edges().find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z < -6. && v.point().y > 0. && v.point().x > 0.)
        });
        let edge = edge.unwrap();
        let ask = BlendAsk {
            edges: vec![edge.id()],
            size: Size::Radius(mm(radius)),
            section: Section::Circle,
        };
        let b = blend(&stock, &[ask], cx).unwrap().done.body;
        full_clean(&b, "rounded");
        let mut added = b
            .faces()
            .filter(|f| stock.face(f.id()).is_none())
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        assert_eq!(added.len(), 3);
        for _ in 0..2 {
            added.reverse();
            let healed = delete_faces(&b, &added, cx).unwrap().body;
            full_clean(&healed, "healed");
            assert_eq!(healed.faces().len(), stock.faces().len());
            assert_eq!(healed.edges().len(), stock.edges().len());
            assert_eq!(healed.vertices().len(), stock.vertices().len());
            for v in stock.vertices() {
                assert!(has_vertex(&healed, v.point(), 1e-8), "{:?}", v.point());
            }
            close(vol(&healed), vol(&stock), 1e-9, "healed volume");
        }
    }
}

/// An upright cone in the same block. Main gave two of its three lower arcs back as a crossed body
/// with a vertex up to 29 mm out, on a solid that reaches 15.7 mm.
#[test]
fn an_upright_cone_gets_each_arc_of_its_rim_back() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let cone = scx_make::cone(&at(-1., 1., -8.1), [mm(12.), mm(8.4)], mm(17.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&at(-10., -11.875, -9.5), [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &cone, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let arcs: Vec<_> = stock
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e.start().point().z < -8.
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(arcs.len(), 3);
    for edge in arcs {
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(1.3)),
            section: Section::Circle,
        };
        let b = blend(&stock, &[ask], cx).unwrap().done.body;
        let mut added = b
            .faces()
            .filter(|f| stock.face(f.id()).is_none())
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        for _ in 0..2 {
            added.reverse();
            let healed = delete_faces(&b, &added, cx).unwrap().body;
            full_clean(&healed, "healed cone");
            assert_eq!(healed.vertices().len(), stock.vertices().len());
            for v in stock.vertices() {
                assert!(has_vertex(&healed, v.point(), 1e-8), "{:?}", v.point());
            }
            close(vol(&healed), vol(&stock), 1e-9, "healed cone's volume");
        }
    }
}

/// A tilted cylinder with a square notch down its side, the top edge of one side of the notch
/// rounded by 2.5 mm. What is left of that side is a new face. Taken off alone it has no answer:
/// the ends of a spoke pass each other at the nearest place. A farther place gave a clean body of
/// 3656.5 mm3, closed round the far side of the cylinder.
#[test]
fn a_farther_place_does_not_stand_in_for_a_nearest_one_that_is_refused() {
    let (s, c) = scx_num::fmath::sin_cos(0.05_f64);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let base = Point3::new(10. * s, 0., -10. * c);
    let drum = Frame::new(base, Vec3::new(-s, 0., c), Vec3::new(c, 0., s)).unwrap();
    let drum = scx_make::cylinder(&drum, mm(8.), mm(20.), cx).unwrap().body;
    let corner = Frame::new(Point3::new(5., -3., -30.), Vec3::Z, Vec3::X).unwrap();
    let slot = scx_make::block(&corner, [mm(25.), mm(5.), mm(60.)], cx)
        .unwrap()
        .body;
    let stock = boolean(&drum, &slot, BooleanOp::Subtract, cx).unwrap().body;
    let edge = stock.edges().find(|e| {
        [e.start(), e.end()]
            .iter()
            .all(|v| (v.point().y + 3.).abs() < 1e-9 && v.point().z > 10.)
    });
    let ask = BlendAsk {
        edges: vec![edge.unwrap().id()],
        size: Size::Radius(mm(2.5)),
        section: Section::Circle,
    };
    let b = blend(&stock, &[ask], cx).unwrap().done.body;
    let side: Vec<_> = b
        .faces()
        .filter(|f| stock.face(f.id()).is_none() && matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(side.len(), 1);
    let refused = delete_faces(&b, &side, cx).map(|m| vol(&m.body));
    assert!(
        matches!(
            refused,
            Err(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::EndsPassed { .. }
            )))
        ),
        "{refused:?}"
    );
}

/// A tilted cone cut by a block, the rim of its top chamfered by 1.5 mm and the chamfer deleted.
/// The pair that closes the gap is found, but the cone's loop then winds round it and the closure
/// lays no seam edge: refused by name, on the cone in closed form and on nets.
fn tilted_cones_top_rim(on_nets: bool, comes_back: bool) {
    let (s, c) = scx_num::fmath::sin_cos(0.05_f64);
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let base = Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c);
    let cone = Frame::new(base, Vec3::new(-s, 0., c), Vec3::new(c, 0., s)).unwrap();
    let cone = scx_make::cone(&cone, [mm(12.), mm(8.4)], mm(17.), cx)
        .unwrap()
        .body;
    let corner = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&corner, [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    let exact = boolean(&block, &cone, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let (stock, what) = if on_nets {
        (scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body, "nets")
    } else {
        (exact, "closed form")
    };
    let stock = &stock;
    let rim: Vec<_> = stock
        .edges()
        .filter(|e| e.start().id() == e.end().id() && e.start().point().z > 8.)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 1, "{what}");
    let b = blend(stock, &[chamfer_ask(rim, 1.5)], cx)
        .unwrap()
        .done
        .body;
    let added: Vec<_> = b
        .faces()
        .filter(|f| stock.face(f.id()).is_none())
        .map(scx_brep::Face::id)
        .collect();
    let made = delete_faces(&b, &added, cx);
    if !comes_back {
        let e = made.unwrap_err();
        let LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::LoopSense { face })) = e
        else {
            panic!("{what}: {e:?}");
        };
        assert!(stock.face(face).is_some(), "{what}: {face:?}");
        return;
    }
    let healed = made.unwrap().body;
    full_clean(&healed, what);
    close(vol(&healed), vol(stock), 1e-9, what);
}

#[test]
fn a_tilted_cones_top_rim_is_refused_by_name() {
    for on_nets in [false, true] {
        tilted_cones_top_rim(on_nets, false);
    }
}

#[test]
#[ignore = "PF10420: the closure lays no seam edge"]
fn a_tilted_cones_top_rim_comes_back() {
    tilted_cones_top_rim(false, true);
}

#[test]
#[ignore = "PF10420: the closure lays no seam edge, on nets too"]
fn a_tilted_cones_top_rim_on_nets_comes_back() {
    tilted_cones_top_rim(true, true);
}
