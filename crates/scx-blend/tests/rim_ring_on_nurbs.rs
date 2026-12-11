// Written for solidcorex. Apache-2.0.
//! Row PF2838 slices 2-3: a cylinder cut by a slanted plane, its wall then a NURBS image of
//! one whole turn, and the rim rounded where it is one closed edge whose ends lie on the
//! wall's seam (the seam on the rim's highest or lowest point). The round's face meets the
//! wall tangentially all round the rim, so the check proves the joint by its band: the wall's
//! band along the rim is a tube that runs on across the rim's ends on the wall's periodic
//! cover, and the pair of pieces either side of the ends is read across the joint. The
//! result checks Full-clean, nothing undecided, and has the volume the analytic cylinder's
//! round has.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::pick_at;
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A cylinder of radius 5 and height 12, its seam `seam` degrees about z, less the half
/// space above the plane `z = 9 - s y`.
fn slanted(s: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let a = seam.to_radians();
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    )
    .unwrap();
    let body = made::cylinder(&at, mm(5.0), mm(12.0), &doc).unwrap().body;
    let n = Vec3::new(0.0, s, 1.0).normalized().unwrap().as_vec();
    let across = n.cross(Vec3::X).normalized().unwrap().as_vec();
    let o = Point3::new(0.0, 0.0, 9.0) - Vec3::X * 20.0 - across * 20.0;
    let block = made::block(&Frame::new(o, n, Vec3::X).unwrap(), [mm(40.0); 3], &doc)
        .unwrap()
        .body;
    boolean_with(
        &body,
        &block,
        BooleanOp::Subtract,
        MergeFaces::AcrossOperandEdges,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The body with its wall replaced by the wall's NURBS image over one whole turn.
fn on_nurbs(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let turn = wall.surface().domain().u.period().unwrap();
    let bx = wall.uv_box().unwrap();
    let over = Extent2d::from_bounds(0.0, bx.min().y, turn, bx.max().y).unwrap();
    let image = wall.surface().to_nurbs(&over).unwrap();
    draft.face_mut(wall.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The edge through `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let found = pick_at(
        b,
        &[q],
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    match found[0]
        .iter()
        .min_by(|x, y| x.distance.total_cmp(&y.distance))
        .map(|n| n.entity)
    {
        Some(Entity::Edge(e)) => e,
        other => panic!("no edge through {q:?}: {other:?}"),
    }
}

/// The body with its rim rounded at radius 1.
fn rounded(b: &Brep, s: f64) -> Brep {
    let y = 5.0 * 0.75_f64.sqrt();
    let rim = edge_at(b, Point3::new(-2.5, y, 9.0 - s * y));
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .done
        .body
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

#[test]
fn a_rim_round_on_a_nurbs_wall_with_the_seam_at_the_rims_ends_checks_clean() {
    for (s, seam) in [(0.3, 90.0), (0.3, -90.0), (0.05, 90.0)] {
        let truth = vol(&rounded(&slanted(s, 90.0), s));
        let b = on_nurbs(&slanted(s, seam));
        let built = rounded(&b, s);
        let found = scx_check::check(
            &built,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert_eq!(found.class, Class::Solid, "s {s} seam {seam}");
        assert!(found.list.is_empty(), "s {s} seam {seam}: {:?}", found.list);
        assert!(
            found.undecided.is_empty(),
            "s {s} seam {seam}: {:?}",
            found.undecided
        );
        // The round's traces on the NURBS wall are sampled at its seam (`TraceAtSeam`), and
        // the volume reads them to some parts in 1e8 of the analytic round's.
        let got = vol(&built);
        assert!(
            (got - truth).abs() <= 1e-7 * truth,
            "s {s} seam {seam}: {got} want {truth}"
        );
    }
}

/// A cylinder of radius 5 and height 12, its seam `seam` degrees about z, less the half
/// spaces above the planes `z = 8 - s y` and `z = 8 + s y`: a flat roof of two slopes.
fn roofed(s: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let a = seam.to_radians();
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    )
    .unwrap();
    let mut body = made::cylinder(&at, mm(5.0), mm(12.0), &doc).unwrap().body;
    for sign in [1.0, -1.0] {
        let n = Vec3::new(0.0, sign * s, 1.0).normalized().unwrap().as_vec();
        let across = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let o = Point3::new(0.0, 0.0, 8.0) - Vec3::X * 20.0 - across * 20.0;
        let block = made::block(
            &Frame::new(o, n, Vec3::X).unwrap(),
            [mm(40.0), mm(40.0), mm(20.0)],
            &doc,
        )
        .unwrap()
        .body;
        body = boolean_with(
            &body,
            &block,
            BooleanOp::Subtract,
            MergeFaces::AcrossOperandEdges,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    body
}

/// Row PF2838 slice 4: the flat roof's two rim edges rounded at radius 1 on the NURBS wall,
/// the wall's seam at -90 degrees. The round's faces pass a vertex of the wall's seam, where
/// the wall's two passes are one on its cover; the corner is read there and the body checks
/// Full-clean, nothing undecided.
#[test]
fn a_roof_rim_round_across_the_walls_seam_checks_clean() {
    let (s, seam) = (0.05, -90.0);
    let b = on_nurbs(&roofed(s, seam));
    let y = 5.0 * 0.75_f64.sqrt();
    let edges = [1.0, -1.0].map(|sign| edge_at(&b, Point3::new(-2.5, sign * y, 8.0 - s * y)));
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let built = blend(&b, &[ask], &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .done
        .body;
    let found = scx_check::check(
        &built,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// Row PF2890: the slanted rim rounded on the NURBS wall with the wall's seam off the rim's
/// ends. The rim is then two edges of one closed spring curve, cut where the wall's seam
/// meets it and where the round's own seam does; each face passes each cut from one piece
/// onto the next, and the ball about one cut reads the edge on through the other. The body
/// checks Full-clean, nothing undecided, at the analytic round's volume.
#[test]
fn a_rim_round_on_a_nurbs_wall_with_the_seam_off_the_rims_ends_checks_clean() {
    for (s, seam) in [(0.3, 0.0), (0.05, 135.0)] {
        let truth = vol(&rounded(&slanted(s, 90.0), s));
        let built = rounded(&on_nurbs(&slanted(s, seam)), s);
        let found = scx_check::check(
            &built,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert_eq!(found.class, Class::Solid, "s {s} seam {seam}");
        assert!(found.list.is_empty(), "s {s} seam {seam}: {:?}", found.list);
        assert!(
            found.undecided.is_empty(),
            "s {s} seam {seam}: {:?}",
            found.undecided
        );
        let got = vol(&built);
        assert!(
            (got - truth).abs() <= 1e-7 * truth,
            "s {s} seam {seam}: {got} want {truth}"
        );
    }
}
