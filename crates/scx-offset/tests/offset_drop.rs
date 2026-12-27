// Written for solidcorex. Apache-2.0.
//! The pin's executive collapsed-face drop (WR-346, WR-464): an inward shell past a round's
//! radius drops the round from the cavity's source. A boss whose rim is rounded by 1, shelled
//! inward by 2: the torus collapses, the cavity is the sharp boss's, and the shell is the
//! rounded body less it, against the closed form (the pin builds the same, 6880.2141).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class
}

/// A block 40 x 30 x 10 with a boss of radius 5 and height 10 on it, the boss's top rim
/// rounded by 1 (a torus of major radius 4 and tube 1).
fn boss() -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [40.0, 30.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let pin = with_cx(|cx| scx_make::cylinder(&at([20.0, 15.0, 10.0]), mm(5.0), mm(10.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let rim = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: rim,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    assert_eq!(
        made.faces()
            .filter(|f| matches!(f.surface(), Surface::Torus(_)))
            .count(),
        1
    );
    made
}

/// The sharp boss's volume less the rim's round: the corner square less its quarter disc,
/// turned about the axis (Pappus), `2 pi (25/6 - pi)`.
fn boss_volume() -> f64 {
    40.0 * 30.0 * 10.0 + PI * 25.0 * 10.0 - 2.0 * PI * (25.0 / 6.0 - PI)
}

fn bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().origin().z.abs() < 1e-9 && p.frame().z().z < -0.5)
        })
        .unwrap()
        .id()
}

#[test]
fn a_boss_rim_rounded_tighter_than_the_wall_is_dropped_from_the_cavity() {
    let b = boss();
    assert!((vol(&b) - boss_volume()).abs() <= 1e-8 * boss_volume());
    // Closed, inward by 2: the cavity is the sharp boss's offset, a block 36 x 26 x 6 and a
    // boss of radius 3 and height 10.
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = boss_volume() - (36.0 * 26.0 * 6.0 + PI * 9.0 * 10.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!((want - 6880.2141).abs() < 1e-4, "the pin's");
    assert_eq!(class(&made.body), Class::Solid);
    // The round stays on the outside: the shell keeps the body's faces.
    assert!(
        made.body
            .faces()
            .any(|f| matches!(f.surface(), Surface::Torus(_)))
    );
    // Open at the bottom: the cavity runs down through it, 36 x 26 x 8.
    let made = with_cx(|cx| shell(&b, &[bottom(&b)], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = boss_volume() - (36.0 * 26.0 * 8.0 + PI * 9.0 * 10.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn a_rim_round_the_wall_does_not_pass_is_kept() {
    // Inward by 0.5 the torus's tube stays 0.5: no drop, the round offset as it is.
    let b = boss();
    let made = with_cx(|cx| shell(&b, &[], mm(-0.5), Join::Extend, cx)).unwrap();
    // The cavity: a block 39 x 29 x 9 and a boss of radius 4.5, its rim the tube of 0.5
    // about the same circle, the corner square less its quarter disc turned about the axis.
    let rim = 2.0 * PI * (0.25 * 4.25 - PI / 16.0 * 4.0 - 1.0 / 24.0);
    let want = boss_volume() - (39.0 * 29.0 * 9.0 + PI * 4.5 * 4.5 * 10.0 - rim);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

/// A 30 x 20 x 10 block with every edge rounded by 2: twelve rounds and eight corner balls
/// about the core 26 x 16 x 6.
fn all_round() -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: block.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&block, &[ask], cx)).unwrap().done.body
}

/// The core 26 x 16 x 6 grown by 2 (Steiner).
fn all_round_volume() -> f64 {
    let (a, b, c, r) = (26.0, 16.0, 6.0, 2.0);
    a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r
}

fn planes(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn every_round_of_a_block_deleted_gives_the_block_back() {
    // No plane keeps an edge of its own: each takes a new outer loop, its sides the meets of
    // the planes the rounds stood between, its corners their points of three.
    let b = all_round();
    assert!((vol(&b) - all_round_volume()).abs() <= 1e-8 * all_round_volume());
    let keep = planes(&b);
    assert_eq!(keep.len(), 6);
    let rounds: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    assert_eq!(rounds.len(), 20);
    let made = with_cx(|cx| scx_local::delete_faces(&b, &rounds, cx)).unwrap();
    let got = vol(&made.body);
    assert!((got - 6000.0).abs() <= 1e-9 * 6000.0, "{got}");
    assert_eq!(
        [
            made.body.faces().len(),
            made.body.edges().len(),
            made.body.vertices().len()
        ],
        [6, 12, 8]
    );
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn a_block_rounded_all_round_shelled_past_its_rounds_drops_them() {
    // Inward by the radius or more, every round and ball collapses: the cavity is the sharp
    // block's offset, the shell the rounded body less it (the pin builds 3308.696 and
    // 4460.696).
    let b = all_round();
    for (t, inner, pin) in [
        (2.0, 26.0 * 16.0 * 6.0, 3308.696),
        (3.0, 24.0 * 14.0 * 4.0, 4460.696),
    ] {
        let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let want = all_round_volume() - inner;
        let got = vol(&made.body);
        assert!((got - want).abs() <= 1e-8 * want, "{t}: {got} vs {want}");
        assert!((want - pin).abs() < 1e-3, "the pin's");
        assert_eq!(class(&made.body), Class::Solid);
    }
    // Open at the top, inward by 2: the cavity runs up through the top's flat, 26 x 16 x 8.
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let made = with_cx(|cx| shell(&b, &[top], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = all_round_volume() - 26.0 * 16.0 * 8.0;
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

/// An L block, 30 x 10 x 10 and 10 x 30 x 10 joined, every edge rounded by 1: its one inside
/// edge takes a concave round, the rest convex rounds and ball corners.
fn l_block() -> Brep {
    let a = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 10.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| scx_make::block(&at([0.0; 3]), [10.0, 30.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let l = with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: l.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&l, &[ask], cx)).unwrap().done.body
}

/// The rounded L as its core grown by 1 (Steiner): the core is the L inset by 1 with its
/// inside corner rounded by 2 (reach 2, so the formula holds), a prism of profile area
/// `388 - pi`, perimeter `108 + pi` and height 8.
fn l_block_volume() -> f64 {
    let (a, l, h, r) = (388.0 - PI, 108.0 + PI, 8.0, 1.0);
    a * h + 2.0 * r * (a + l * h / 2.0) + PI * r * r * (l / 2.0 + h) + 4.0 / 3.0 * PI * r * r * r
}

/// The L's inward offset by `t` past its rounds: inset by `t`, its inside round grown to
/// `1 + t`.
fn l_cavity(t: f64) -> f64 {
    let w = 10.0 - 2.0 * t;
    let area = 2.0 * (30.0 - 2.0 * t) * w - w * w + (1.0 - PI / 4.0) * (1.0 + t) * (1.0 + t);
    area * w
}

#[test]
fn every_convex_round_of_an_l_block_deleted_keeps_its_inside_round() {
    // The two inner sides and the inside round between them keep their two shared edges: the
    // edges run on to the top and bottom, and the top and bottom meet the round on arcs.
    let b = l_block();
    assert!((vol(&b) - l_block_volume()).abs() <= 1e-9 * l_block_volume());
    let inside: FaceId = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c)
            if (c.frame().origin().x - 11.0).abs() < 1e-9
                && (c.frame().origin().y - 11.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let keep: BTreeSet<FaceId> = planes(&b).into_iter().chain([inside]).collect();
    assert_eq!(keep.len(), 9);
    let rounds: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    let made = with_cx(|cx| scx_local::delete_faces(&b, &rounds, cx)).unwrap();
    let want = (500.0 + 1.0 - PI / 4.0) * 10.0;
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert_eq!(
        [
            made.body.faces().len(),
            made.body.edges().len(),
            made.body.vertices().len()
        ],
        [9, 21, 14]
    );
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn an_l_block_rounded_all_round_shelled_past_its_rounds_drops_them() {
    // The convex rounds and balls collapse; the inside round does not, and grows in the
    // cavity. The pin builds the same three shells.
    let b = l_block();
    for (t, pin) in [
        (1.0, 1_862.751_892_849_432_8),
        (1.5, 2_629.230_321_269_353),
        (2.0, 3_274.030_652_444_176_7),
    ] {
        let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let want = l_block_volume() - l_cavity(t);
        let got = vol(&made.body);
        assert!((got - want).abs() <= 1e-8 * want, "{t}: {got} vs {want}");
        assert!((want - pin).abs() <= 1e-9 * want, "the pin's");
        assert_eq!(class(&made.body), Class::Solid);
    }
}

#[test]
fn an_l_block_rounded_all_round_shelled_open_at_its_top_past_its_rounds() {
    // The open top's cavity: the L inset by `t`, its inside round grown to `1 + t`, from
    // `z = t` up through the top plane (the top rim's rounds lie outside the inset).
    let b = l_block();
    let top: FaceId = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    for t in [1.0, 1.5, 2.0] {
        let made = with_cx(|cx| shell(&b, &[top], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let want = l_block_volume() - l_cavity(t) / (10.0 - 2.0 * t) * (10.0 - t);
        let got = vol(&made.body);
        assert!((got - want).abs() <= 1e-8 * want, "{t}: {got} vs {want}");
        assert_eq!(class(&made.body), Class::Solid);
    }
}

/// A disc of radius 10 and height 10 cut flat at x = 5, every edge rounded by 1: its top,
/// bottom and flat meet the side at the vertical lines x = 5, y = +-sqrt 75, so at each corner
/// two planes meet the cylinder (the pin's `edgeuse_across_collapsed_face`: the extended
/// edges are trimmed where the planes' line crosses the cylinder).
fn d_disc() -> Brep {
    let disc = with_cx(|cx| scx_make::cylinder(&at([0.0; 3]), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let cut =
        with_cx(|cx| scx_make::block(&at([-11.0, -11.0, -1.0]), [16.0, 22.0, 12.0].map(mm), cx))
            .unwrap()
            .body;
    let d = with_cx(|cx| boolean(&disc, &cut, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    // Every edge between two faces (not the side's seam, if it kept one).
    let edges = d
        .edges()
        .filter(|e| {
            let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
            faces.len() == 2
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&d, &[ask], cx)).unwrap().done.body
}

/// The D-disc's bottom: the plane at z = 0 facing along z.
fn d_bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().origin().z.abs() < 1e-9 && p.frame().z().z.abs() > 0.5)
        })
        .unwrap()
        .id()
}

/// The area of the disc of radius `r` cut flat `d` from its centre.
fn d_area(r: f64, d: f64) -> f64 {
    PI * r * r - (r * r * scx_num::fmath::acos(d / r) - d * (r * r - d * d).sqrt())
}

#[test]
fn a_d_shaped_disc_rounded_all_round_drops_its_rounds() {
    // Inward by 2 past the rounds: the cavity is the sharp D's offset, radius 8 cut at x = 3,
    // from z = 2 to 8 closed, and down through the bottom when it is open. The pin builds
    // 1617.193852351 and 1322.431944463.
    let b = d_disc();
    let body = vol(&b);
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = body - 6.0 * d_area(8.0, 3.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!((got - 1617.193852351).abs() <= 1e-8 * want, "the pin's");
    assert_eq!(class(&made.body), Class::Solid);
    let made = with_cx(|cx| shell(&b, &[d_bottom(&b)], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = body - 8.0 * d_area(8.0, 3.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!((got - 1322.431944463).abs() <= 1e-8 * want, "the pin's");
    assert_eq!(class(&made.body), Class::Solid);
}

/// A lens: the discs of radius 10 about (5, 0) and (-5, 0) in common, 10 high, every edge
/// rounded by 1. Its two sides are cylinders meeting at the vertical lines x = 0,
/// y = +-sqrt 75, so at each corner the top or bottom meets two cylinders: a junction of one
/// plane (the pin's `edgeuse_across_collapsed_face` trims the extended edge, the top's meet
/// with one side, where it crosses the other side).
fn lens() -> Brep {
    let a = with_cx(|cx| scx_make::cylinder(&at([5.0, 0.0, 0.0]), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| scx_make::cylinder(&at([-5.0, 0.0, 0.0]), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let l = with_cx(|cx| boolean(&a, &b, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let edges = l
        .edges()
        .filter(|e| {
            let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
            faces.len() == 2
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&l, &[ask], cx)).unwrap().done.body
}

/// The area the discs of radius `r` about centres `2 d` apart have in common.
fn lens_area(r: f64, d: f64) -> f64 {
    2.0 * (r * r * scx_num::fmath::acos(d / r) - d * (r * r - d * d).sqrt())
}

#[test]
fn every_round_of_a_lens_deleted_gives_the_lens_back() {
    // Each plane takes a new outer loop of two arcs, each side one of two arcs and two lines;
    // every corner is a plane's circle crossing the other cylinder.
    let b = lens();
    let keep: BTreeSet<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .filter(|f| !matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 5.0))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(keep.len(), 4);
    let rounds: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    let made = with_cx(|cx| scx_local::delete_faces(&b, &rounds, cx)).unwrap();
    let want = 10.0 * lens_area(10.0, 5.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert_eq!(made.body.faces().len(), 4);
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn a_lens_rounded_all_round_drops_its_rounds() {
    // Inward by 2 past the rounds: the cavity is the sharp lens's offset, the discs of radius
    // 8 about the same centres, from z = 2 to 8 closed, and down through the bottom when it
    // is open. The pin builds 896.5451956238 and 792.1549683641 (its rounded lens
    // 1209.7158774027).
    let b = lens();
    let body = vol(&b);
    assert!(
        (body - 1209.7158774027).abs() <= 1e-8 * body,
        "the pin's: {body}"
    );
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = body - 6.0 * lens_area(8.0, 5.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!(
        (got - 896.5451956238).abs() <= 1e-8 * want,
        "the pin's: {got}"
    );
    assert_eq!(class(&made.body), Class::Solid);
    let made = with_cx(|cx| shell(&b, &[d_bottom(&b)], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = body - 8.0 * lens_area(8.0, 5.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!(
        (got - 792.1549683641).abs() <= 1e-8 * want,
        "the pin's: {got}"
    );
    assert_eq!(class(&made.body), Class::Solid);
}

/// A block 30 x 20 x 10 with a through hole 10 x 6 in its middle, the hole's top rim rounded
/// by 1: four rounds mitred at the hole's corners, between the top's hole loop and the walls.
fn rimmed_hole() -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let hole = with_cx(|cx| scx_make::block(&at([10.0, 7.0, -1.0]), [10.0, 6.0, 12.0].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&block, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let edges = b
        .edges()
        .filter(|e| {
            let [v0, v1] = e.geometry().ends;
            [v0, v1].iter().all(|&v| {
                let p = b.vertex(v).unwrap().point();
                (p.z - 10.0).abs() < 1e-9 && p.x > 5.0 && p.x < 25.0 && p.y > 2.0 && p.y < 18.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

#[test]
fn a_hole_s_rounded_rim_shelled_past_its_round_is_dropped() {
    // Inward by 2: the cavity is the sharp-rimmed body's offset, the block inset by 2 less the
    // hole grown by 2, (26 x 16 - 14 x 10) x 6, so the shell is the rimmed block less 1656
    // (the pin's 3736.7492598692 of its rimmed block 5392.7492598692; scx's rimmed block
    // differs at the mitred corners, a blend matter reported apart).
    let b = rimmed_hole();
    let body = vol(&b);
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = body - (26.0 * 16.0 - 14.0 * 10.0) * 6.0;
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

/// A prism 10 high on a profile of three lines and a cubic, (0, 0), (20, 0), (20, 10), the
/// cubic over (15, 16) and (5, 16) to (0, 10), its top rim rounded by 1: its spline wall a
/// NURBS face beside the rounds, meeting the end walls at sharp vertical edges (the kept
/// edges run on to the top).
fn spline_prism() -> Brep {
    spline_prism_rounded(true, true)
}

/// The spline prism rounded by 1 on its top rim (`top_only`) or on every edge, the cubic's
/// edges among them only where `spline_too`.
fn spline_prism_rounded(top_only: bool, spline_too: bool) -> Brep {
    let prism = spline_prism_sharp();
    let ask = BlendAsk {
        edges: prism
            .edges()
            .filter(|e| !top_only || on_top(&prism, e))
            .filter(|e| spline_too || !spline_edge(e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&prism, &[ask], cx)).unwrap().done.body
}

/// Whether edge `e` of `b` runs along the top `z = 10`.
fn on_top(b: &Brep, e: &scx_brep::Edge) -> bool {
    e.geometry()
        .ends
        .iter()
        .all(|&v| (b.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
}

/// Whether edge `e` is one of the cubic's (a NURBS curve).
fn spline_edge(e: &scx_brep::Edge) -> bool {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(_),
            ..
        }
    )
}

/// The spline prism unrounded.
fn spline_prism_sharp() -> Brep {
    use scx_make::Span;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let p = |x: f64, y: f64| Point2::new(x, y);
    let doc = Document::default();
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(15.0, 16.0),
            c2: p(5.0, 16.0),
            end: p(0.0, 10.0),
        },
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// The area of the spline prism's profile inset by `d`: under the cubic's parallel curve at
/// `d` inside, between the inset end walls `x = d` and `x = 20 - d`, above `y = d` (the
/// parallel curve a graph over x there), by Simpson's rule over the cubic's parameter.
fn spline_inset_area(d: f64) -> f64 {
    let c = [[20.0, 10.0], [15.0, 16.0], [5.0, 16.0], [0.0, 10.0]];
    let at = |t: f64| -> ([f64; 2], [f64; 2]) {
        let u = 1.0 - t;
        let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let db = [
            -3.0 * u * u,
            3.0 * u * (u - 2.0 * t),
            3.0 * t * (2.0 * u - t),
            3.0 * t * t,
        ];
        let mut p = [0.0; 2];
        let mut v = [0.0; 2];
        for k in 0..4 {
            for j in 0..2 {
                p[j] += b[k] * c[k][j];
                v[j] += db[k] * c[k][j];
            }
        }
        (p, v)
    };
    // The parallel point (left of travel is inside) and its x speed.
    let q = |t: f64| -> [f64; 2] {
        let (p, v) = at(t);
        let s = (v[0] * v[0] + v[1] * v[1]).sqrt();
        [p[0] - d * v[1] / s, p[1] + d * v[0] / s]
    };
    let cross = |x: f64| -> f64 {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if q(mid)[0] > x { lo = mid } else { hi = mid }
        }
        0.5 * (lo + hi)
    };
    let (t0, t1) = (cross(20.0 - d), cross(d));
    // y dx along the curve (x falls), by Simpson with a central-difference dx/dt.
    let n = 20_000_u32;
    let h = (t1 - t0) / f64::from(n);
    let f = |t: f64| {
        let e = 1e-6;
        q(t)[1] * (q(t + e)[0] - q(t - e)[0]) / (2.0 * e)
    };
    let mut sum = f(t0) + f(t1);
    for i in 1..n {
        let t = t0 + h * f64::from(i);
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(t);
    }
    -sum * h / 3.0 - d * (20.0 - 2.0 * d)
}

#[test]
fn a_spline_prism_s_rim_rounded_shelled_past_its_rounds() {
    // Inward by 2: the cavity is the sharp prism's offset, its profile inset by 2 (the cubic's
    // parallel curve) from z = 2 to 8. The pin's cavity is the same to 1e-8 (1709.96565146352
    // of its rimmed prism 2622.6633666444864: 912.6977151810).
    let b = spline_prism();
    let body = vol(&b);
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let cavity = body - vol(&made.body);
    let want = 6.0 * spline_inset_area(2.0);
    assert!((cavity - want).abs() <= 1e-7 * want, "{cavity} vs {want}");
    assert!(
        (cavity - 912.6977151810).abs() <= 1e-7 * want,
        "the pin's: {cavity}"
    );
    assert_eq!(class(&made.body), Class::Solid);
}

/// The spline prism rounded 1 on every edge (the pin's 2599.4943393498), shelled 2 inward:
/// every round is no larger than the wall and drops, so the cavity is the sharp prism's
/// offset, its profile inset by 2 from z = 2 to 8, as for the top-rim prism. The pin's shell
/// is 1686.7966241689, a cavity of 912.6977151809.
#[test]
fn a_spline_prism_rounded_all_round_shelled_past_its_rounds() {
    let b = spline_prism_rounded(false, true);
    let body = vol(&b);
    assert!(
        (body - 2599.4943393498).abs() <= 1e-7 * body,
        "the body: {body}"
    );
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let cavity = body - vol(&made.body);
    let want = 6.0 * spline_inset_area(2.0);
    assert!((cavity - want).abs() <= 1e-7 * want, "{cavity} vs {want}");
    assert!(
        (vol(&made.body) - 1686.7966241689).abs() <= 1e-7 * want,
        "the pin's: {}",
        vol(&made.body)
    );
    assert_eq!(class(&made.body), Class::Solid);
}

/// The spline prism with only its three straight top edges rounded by 1 (the pin's and scx's
/// 2621.498066838149), shelled 2 inward (row PF1960). Each round runs out at the cubic's wall
/// onto it convex, not tangent nor concave; it still drops, its material lying in its
/// supports' corner outside every ball of radius 1 inside the sharp prism, so the cavity is
/// the sharp prism's offset, its profile inset by 2 from z = 2 to 8. Before, the rounds were
/// kept and refused as a chain. The pin shells it to 1708.8003516571837 (303f928276), a
/// cavity of 912.6977151809.
#[test]
fn a_spline_prism_s_straight_top_edges_rounded_shelled_past_their_rounds() {
    let b = spline_prism_rounded(true, false);
    let body = vol(&b);
    assert!(
        (body - 2621.498066838149).abs() <= 1e-9 * body,
        "the body: {body}"
    );
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let cavity = body - vol(&made.body);
    let want = 6.0 * spline_inset_area(2.0);
    assert!((cavity - want).abs() <= 1e-7 * want, "{cavity} vs {want}");
    assert!(
        (vol(&made.body) - 1708.8003516571837).abs() <= 1e-7 * want,
        "the pin's: {}",
        vol(&made.body)
    );
    assert_eq!(class(&made.body), Class::Solid);
}

/// A block 30 x 20 x 10 with a through hole in its middle, a 10 x 6 box (`square`) or a
/// cylinder of radius 3, rounded by 1 on every outer edge and its hole's top rim, and on the
/// hole's other edges too where `hole_all` (the bottom rim, and a square hole's four inner
/// corners). The top face then loses both its loops: its outer loop to the outer rounds and
/// its hole loop to the rim rounds.
fn holed_block_rounded(square: bool, hole_all: bool) -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let hole = if square {
        with_cx(|cx| scx_make::block(&at([10.0, 7.0, -1.0]), [10.0, 6.0, 12.0].map(mm), cx))
            .unwrap()
            .body
    } else {
        with_cx(|cx| scx_make::cylinder(&at([15.0, 10.0, -1.0]), mm(3.0), mm(12.0), cx))
            .unwrap()
            .body
    };
    let b = with_cx(|cx| boolean(&block, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let inner = |p: Point3| p.x > 5.0 && p.x < 25.0 && p.y > 2.0 && p.y < 18.0;
    let edges = b
        .edges()
        .filter(|e| {
            let ps: Vec<Point3> = e
                .geometry()
                .ends
                .iter()
                .map(|&v| b.vertex(v).unwrap().point())
                .collect();
            let top = ps.iter().all(|p| (p.z - 10.0).abs() < 1e-9);
            let seam = e.fins().map(|f| f.face).collect::<BTreeSet<_>>().len() < 2;
            !seam && (hole_all || top || !ps.iter().all(|p| inner(*p)))
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// Shelled 2 inward, every round of 1 drops: the cavity is the sharp body's offset, the block
/// inset by 2 (26 x 16) less the hole grown by 2, from z = 2 to 8. The hole grows to a 14 x 10
/// box, its inner corners rounded 3 where they were rounded 1 (concave, they grow), or to a
/// cylinder of radius 5. Before, the top face's dropped outer loop shifted its hole loop's
/// place, the hole loop's edit missed it, and the shell was a defect (an absent edge's
/// pcurve). The pin builds all four (303f928276), to the same cavities.
#[test]
fn a_holed_block_rounded_all_round_shelled_past_its_rounds() {
    let corner = (4.0 - PI) * 9.0;
    for (square, hole_all, grown, pin) in [
        (true, false, 140.0, 1656.0),
        (
            true,
            true,
            140.0 - corner,
            5344.818841481665 - 3642.4648447755126,
        ),
        (
            false,
            false,
            25.0 * PI,
            5662.745119800206 - 3637.9840178386758,
        ),
        (
            false,
            true,
            25.0 * PI,
            5658.398784924862 - 3633.637682963332,
        ),
    ] {
        let b = holed_block_rounded(square, hole_all);
        let body = vol(&b);
        let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
        let cavity = body - vol(&made.body);
        let want = (26.0 * 16.0 - grown) * 6.0;
        let case = (square, hole_all);
        assert!(
            (cavity - want).abs() <= 1e-8 * want,
            "{case:?}: {cavity} vs {want}"
        );
        assert!(
            (cavity - pin).abs() <= 1e-8 * want,
            "{case:?}: the pin's {pin}"
        );
        assert_eq!(class(&made.body), Class::Solid, "{case:?}");
    }
}

/// A 30 x 20 x 10 block, its front top edge (y = 0, z = 10) rounded by a G2 smooth section
/// of size `s` (the pin's `Blend::Curvature`), its other top edges by 1: `mode` 0 the G2
/// round first (the pin builds it: 5883.3238673023207, record order), 1 the rounds first, 2 in one call.
/// Shelled -2, the r1 rounds collapse beside the G2 round, a procedural neighbour of theirs
/// (`edgeuse_across_collapsed_face`); the pin's cavity is 2473.3334963843072 (row PF2002).
fn g2_front_block(s: f64, mode: u8) -> Result<Brep, String> {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let top = |b: &Brep, e: &scx_brep::Edge| {
        e.geometry()
            .ends
            .iter()
            .all(|&v| (b.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
    };
    let front = |b: &Brep, e: &scx_brep::Edge| {
        e.geometry()
            .ends
            .iter()
            .all(|&v| b.vertex(v).unwrap().point().y.abs() < 1e-9)
    };
    let near_front = |b: &Brep, e: &scx_brep::Edge| {
        e.geometry().ends.iter().all(|&v| {
            let p = b.vertex(v).unwrap().point();
            p.y < s + 1e-6 && p.z > 10.0 - s - 1e-6
        })
    };
    let g2 = |b: &Brep| BlendAsk {
        edges: b
            .edges()
            .filter(|e| top(b, e) && front(b, e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(s)),
        section: if std::env::var("LO36_CIRCLE").is_ok() {
            Section::Circle
        } else {
            Section::Smooth {
                order: scx_surface::blend::SmoothOrder::G2,
                fullness: scx_surface::blend::Fullness::EqualArea,
            }
        },
    };
    let r1 = |b: &Brep| BlendAsk {
        edges: b
            .edges()
            .filter(|e| {
                let side_arc = std::env::var("LO36_CHAIN").is_ok()
                    && e.geometry().ends.iter().all(|&v| {
                        let p = b.vertex(v).unwrap().point();
                        (p.x.abs() < 1e-9 || (p.x - 30.0).abs() < 1e-9)
                            && p.y < s + 1e-6
                            && p.z > 10.0 - s - 1e-6
                    })
                    && e.geometry()
                        .ends
                        .iter()
                        .any(|&v| b.vertex(v).unwrap().point().y > 1e-6);
                let xs: Vec<f64> = e
                    .geometry()
                    .ends
                    .iter()
                    .map(|&v| b.vertex(v).unwrap().point().x)
                    .collect();
                let side_arc = side_arc && (xs[0] - xs[1]).abs() < 1e-9;
                (top(b, e) && !near_front(b, e) && !front(b, e)) || side_arc
            })
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let run = |b: &Brep, asks: Vec<BlendAsk>| {
        if std::env::var("LO36_DUMP").is_ok() {
            for a in &asks {
                for &e in &a.edges {
                    let g = b.edge(e).unwrap().geometry();
                    let ps: Vec<_> = g
                        .ends
                        .iter()
                        .map(|&v| b.vertex(v).unwrap().point())
                        .collect();
                    println!("  ask {e:?} {ps:.3?}");
                }
            }
        }
        with_cx(|cx| blend(b, &asks, cx))
            .map(|d| d.done.body)
            .map_err(|e| format!("{e:?}"))
    };
    match mode {
        0 => {
            let one = run(&block, vec![g2(&block)])?;
            run(&one, vec![r1(&one)])
        }
        1 => {
            let one = run(&block, vec![r1(&block)])?;
            run(&one, vec![g2(&one)])
        }
        _ => run(&block, vec![g2(&block), r1(&block)]),
    }
}

/// Row PF2002: the G2 round first, then the r1 top rounds. At the front corners the r1
/// round's profile edge on the G2 face is flat to its third order (a G2 section's contact
/// with its support), so only its fourth-order term shows it turning into the G2 face: the
/// r1 round runs on past the G2 face and is trimmed by it, no cap (as the pin, whose fitted
/// cubic section reads it at the third order). Pin: 5883.3238673023207, 10 faces.
#[test]
fn a_g2_front_round_then_r1_rounds_runs_the_r1_round_on() {
    let b = g2_front_block(4.0, 0).unwrap();
    let body = vol(&b);
    let pin = 5883.3238673023207;
    assert!(
        (body - pin).abs() <= 1e-9 * pin,
        "{body} vs the pin's {pin}"
    );
    assert_eq!(b.faces().count(), 10);
    assert_eq!(class(&b), Class::Solid);
}

/// Row PF2002, the shell: the G2-first block shelled inward. The G2 round, asked itself, is
/// offset on its net (as the pin offsets its `ProceduralBlend`), the r1 rounds collapse and
/// their neighbours, the G2 face's offset among them, meet across them (a procedural face
/// that is exactly its net meets as that net). t 2: the pin's cavity 2473.3334963843072
/// (scx 2473.3334998061728, 1.4e-9 relative: both offset fitted nets). t 1.5: the pin refuses
/// `Collapses`; the block is convex, so its inner parallel body at 1.5 is a solid (no face's
/// least radius of curvature, the G2 face's 2.41 the least, is under 1.5), and scx builds it;
/// its cavity less t 2's is the inner surface swept over 0.5, between half the inner block's
/// areas less the rounds (1200) and with them (1534). t 3, past the G2 face's 2.41, both refuse
/// (the pin `WallFolds`).
#[test]
fn a_g2_front_block_shells_inward_on_the_g2_round_s_net() {
    let b = g2_front_block(4.0, 0).unwrap();
    let body = vol(&b);
    let cavity = |t: f64| {
        let m = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx)).unwrap();
        assert_eq!(class(&m.body), Class::Solid, "t {t}");
        body - vol(&m.body)
    };
    let (two, one_half) = (cavity(2.0), cavity(1.5));
    let pin = 2473.3334963843072;
    assert!((two - pin).abs() <= 1e-8 * pin, "{two} vs the pin's {pin}");
    let swept = one_half - two;
    assert!((600.0..767.0).contains(&swept), "{swept}");
    assert!(with_cx(|cx| shell(&b, &[], mm(-3.0), Join::Extend, cx)).is_err());
}

#[test]
#[ignore = "PF2002: modes 1 and 2 refuse in scx-blend"]
fn explore_lo36_g2_front_block() {
    for mode in [0, 1, 2] {
        let b = match g2_front_block(4.0, mode) {
            Ok(b) => b,
            Err(e) => {
                println!("mode {mode} blend refused {e}");
                continue;
            }
        };
        let body = vol(&b);
        let kinds: Vec<String> = b
            .faces()
            .map(|f| {
                format!(
                    "{:?}:{}",
                    f.id(),
                    match f.surface() {
                        Surface::Plane(_) => "plane",
                        Surface::Cylinder(_) => "cyl",
                        Surface::Torus(_) => "torus",
                        Surface::Sphere(_) => "sphere",
                        Surface::Nurbs(_) => "nurbs",
                        Surface::Procedural(_) => "proc",
                        _ => "other",
                    }
                )
            })
            .collect();
        println!("mode {mode} body {body:.13} faces {kinds:?}");
        if std::env::var("LO36_DUMP").is_ok() {
            for f in b.faces() {
                let pts: Vec<[f64; 3]> = f
                    .uses()
                    .map(|u| {
                        let p = u.edge().start().point();
                        [p.x, p.y, p.z]
                    })
                    .collect();
                let n = match f.surface() {
                    Surface::Plane(p) => format!("{:?}", p.frame().z()),
                    _ => String::new(),
                };
                println!("  {:?} {n} {pts:.3?}", f.id());
            }
        }
        for t in [1.5, 2.0, 3.0] {
            match with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx)) {
                Ok(m) => println!(
                    "  t {t} built cavity {:.13} class {:?}",
                    body - vol(&m.body),
                    class(&m.body)
                ),
                Err(e) => println!("  t {t} refused {e:?}"),
            }
        }
    }
}

/// Every face of `b` asked at `d`.
fn every(b: &Brep, d: f64) -> Vec<(FaceId, Length)> {
    b.faces().map(|f| (f.id(), mm(d))).collect()
}

/// A body by name, its closed-form inward offset, and the walls tried.
type Case<'a> = (&'static str, Brep, &'a dyn Fn(f64) -> f64, &'static [f64]);

#[test]
fn a_solid_offset_inward_past_its_rounds_drops_them() {
    // The pin's solid offset (`offset_solid`, extended) drops a face whose offset collapses
    // and mates its neighbours across it, as the shell's cavity does: the offset is the sharp
    // body's. scx refused these `Blend { Chain }` or `Collapses { Tube }` before (PF1090).
    // Each against its closed form; the pin builds the same (od4 probe, pin ba1011fe0d):
    // box 2496 and 1344, L 2312.388830351362 and 1667.5884991765377, boss 5898.74333882308.
    let l_inset = |t: f64| l_cavity(t);
    let d_inset = |t: f64| d_area(10.0 - t, 5.0 - t) * (10.0 - 2.0 * t);
    let boss_inset = |t: f64| {
        (40.0 - 2.0 * t) * (30.0 - 2.0 * t) * (10.0 - 2.0 * t) + PI * (5.0 - t) * (5.0 - t) * 10.0
    };
    let cases: [Case<'_>; 4] = [
        (
            "box",
            all_round(),
            &|t: f64| (30.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t),
            &[2.0, 3.0],
        ),
        ("l", l_block(), &l_inset, &[1.5, 2.0, 3.0]),
        ("boss", boss(), &boss_inset, &[1.5, 2.0, 3.0]),
        ("d", d_disc(), &d_inset, &[1.5, 2.0, 3.0]),
    ];
    for (name, b, inset, ts) in cases {
        for &t in ts {
            let made = with_cx(|cx| scx_offset::offset_faces(&b, &every(&b, -t), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{name} {t}: {e:?}"));
            let want = inset(t);
            let got = vol(&made.body);
            assert!(
                (got - want).abs() <= 1e-8 * want,
                "{name} {t}: {got} vs {want}"
            );
            assert_eq!(class(&made.body), Class::Solid, "{name} {t}");
        }
    }
    for (t, pin) in [(2.0, 2496.0), (3.0, 1344.0)] {
        let b = all_round();
        let made =
            with_cx(|cx| scx_offset::offset_faces(&b, &every(&b, -t), Join::Extend, cx)).unwrap();
        assert!((vol(&made.body) - pin).abs() <= 1e-8 * pin, "the pin's");
        assert_eq!(made.body.faces().len(), 6);
    }
    for (t, pin) in [(1.5, 2312.388830351362), (2.0, 1667.5884991765377)] {
        assert!((l_cavity(t) - pin).abs() <= 1e-9 * pin, "the pin's");
    }
    assert!((boss_inset(2.0) - 5898.74333882308).abs() <= 1e-9 * 5898.74333882308);
}

#[test]
fn a_solid_offset_short_of_its_rounds_keeps_them() {
    // Inward by 0.5 every round stays (radius 1.5 left on the box, 0.5 on the L's): no drop,
    // as before and as the pin (box 4853.429 by Steiner, L 3958.7440221884303).
    let b = all_round();
    let made =
        with_cx(|cx| scx_offset::offset_faces(&b, &every(&b, -0.5), Join::Extend, cx)).unwrap();
    assert_eq!(made.body.faces().len(), 26);
    let (a, bb, c, r) = (26.0, 16.0, 6.0, 1.5);
    let want = a * bb * c
        + 2.0 * r * (a * bb + bb * c + c * a)
        + PI * r * r * (a + bb + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    let b = l_block();
    let made =
        with_cx(|cx| scx_offset::offset_faces(&b, &every(&b, -0.5), Join::Extend, cx)).unwrap();
    assert_eq!(made.body.faces().len(), 38);
    let got = vol(&made.body);
    assert!(
        (got - 3958.7440221884303).abs() <= 1e-9 * 3958.7440221884303,
        "{got}"
    );
}

#[test]
fn a_plain_cylinder_offset_past_its_radius_is_still_refused() {
    // The pin's WR-346 golden: an r 1, h 4 cylinder's extended inset by 1 or 1.5 collapses its
    // side with no round beside it to mate across, refused `Collapses`. Its side has no rail
    // (no ruling meets a neighbour), so nothing is dropped and the refusal stands.
    let c = with_cx(|cx| scx_make::cylinder(&at([0.0; 3]), mm(1.0), mm(4.0), cx))
        .unwrap()
        .body;
    for t in [1.0, 1.5] {
        let got = with_cx(|cx| scx_offset::offset_faces(&c, &every(&c, -t), Join::Extend, cx));
        assert!(got.is_err(), "{t}: {:?}", got.map(|m| vol(&m.body)));
    }
}

/// A 40 cube less the cube 10..30, the cavity's edges rounded 2 (`inner`) or the outside's.
fn cavity_block(inner: bool) -> Brep {
    let a = with_cx(|cx| scx_make::block(&at([0.0; 3]), [40.0; 3].map(mm), cx))
        .unwrap()
        .body;
    let c = with_cx(|cx| scx_make::block(&at([10.0; 3]), [20.0; 3].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&a, &c, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let within = |p: Point3| [p.x, p.y, p.z].iter().all(|&x| x > 5.0 && x < 35.0);
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => within(curve.point(interval.mid())) == inner,
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

#[test]
fn a_solid_with_a_rounded_cavity_offset_past_its_rounds_drops_them() {
    // The pin offsets a solid with cavities shell by shell (PF1901) and drops collapsing faces
    // within each shell's offset. Grown by 3, the cavity's rounds of 2 collapse: the cavity is
    // the sharp cube 13..27 (pin 94592); shrunk by 3, the outside's do: 34^3 less the sharp
    // cavity 26^3 (pin 21728). Both were refused `Blend { Chain }`. Short of the rounds
    // nothing drops (pin 68301.014762423 and 44127.48079679251).
    for (inner, d, want) in [
        (true, 3.0, 46.0 * 46.0 * 46.0 - 14.0 * 14.0 * 14.0),
        (false, -3.0, 34.0 * 34.0 * 34.0 - 26.0 * 26.0 * 26.0),
        (true, 1.0, 68301.014762423),
        (false, -1.0, 44127.48079679251),
    ] {
        let b = cavity_block(inner);
        let made = with_cx(|cx| scx_offset::offset_faces(&b, &every(&b, d), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{inner} {d}: {e:?}"));
        let got = vol(&made.body);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{inner} {d}: {got} vs {want}"
        );
        assert_eq!(class(&made.body), Class::Solid, "{inner} {d}");
        if d.abs() > 2.0 {
            assert_eq!(made.body.faces().len(), 12, "{inner} {d}");
        }
    }
}

/// A prism 10 high on `outer` less `holes` (a hole's profile run through the whole height),
/// rounded 1 on every edge (`all`) or only on its holes' top rims (edges at z 10 in the
/// middle, `x` in (5, 25), `y` in (2, 18)).
fn holed_prism(
    outer: Vec<scx_planar::Segment>,
    holes: Vec<Vec<scx_planar::Segment>>,
    all: bool,
) -> Brep {
    use scx_make::Span;
    let doc = Document::default();
    let region = scx_planar::Region::new(outer, holes, doc.resolution()).unwrap();
    let b =
        with_cx(|cx| scx_make::extrude(&region, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx))
            .unwrap()
            .body;
    let edges = b
        .edges()
        .filter(|e| {
            all || e.geometry().ends.iter().all(|&v| {
                let p = b.vertex(v).unwrap().point();
                (p.z - 10.0).abs() < 1e-9 && p.x > 5.0 && p.x < 25.0 && p.y > 2.0 && p.y < 18.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// The 30 x 20 block's profile, or a profile of `points` (lines).
fn polygon(points: &[[f64; 2]]) -> Vec<scx_planar::Segment> {
    use scx_num::vector2d::Point2;
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    (0..points.len())
        .map(|i| scx_planar::Segment::line(p(points[i]), p(points[(i + 1) % points.len()])))
        .collect()
}

/// The hole shapes: a D (a half disc of radius 3 on a chord at y 10), a triangle (10, 6),
/// (20, 6), (15, 14), an obround slot (6 long, radius 3), and (`plate`) a plate whose back
/// wall is a cubic (a NURBS face), with a 8 x 6 box hole.
fn hole_case(name: &str) -> Brep {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    let p = Point2::new;
    let block = polygon(&[[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]);
    let arc = |c: Point2, s: Point2, e: Point2| Segment::Arc {
        centre: c,
        start: s,
        end: e,
        sense: Sense::Forward,
    };
    match name {
        "d" => holed_prism(
            block,
            vec![vec![
                Segment::line(p(12.0, 10.0), p(18.0, 10.0)),
                arc(p(15.0, 10.0), p(18.0, 10.0), p(12.0, 10.0)),
            ]],
            false,
        ),
        "tri" => holed_prism(
            block,
            vec![polygon(&[[10.0, 6.0], [20.0, 6.0], [15.0, 14.0]])],
            false,
        ),
        "slot" => holed_prism(
            block,
            vec![vec![
                Segment::line(p(12.0, 7.0), p(18.0, 7.0)),
                arc(p(18.0, 10.0), p(18.0, 7.0), p(18.0, 13.0)),
                Segment::line(p(18.0, 13.0), p(12.0, 13.0)),
                arc(p(12.0, 10.0), p(12.0, 13.0), p(12.0, 7.0)),
            ]],
            false,
        ),
        _ => holed_prism(
            vec![
                Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
                Segment::line(p(30.0, 0.0), p(30.0, 15.0)),
                Segment::Cubic {
                    start: p(30.0, 15.0),
                    c1: p(22.0, 22.0),
                    c2: p(8.0, 22.0),
                    end: p(0.0, 15.0),
                },
                Segment::line(p(0.0, 15.0), p(0.0, 0.0)),
            ],
            vec![polygon(&[
                [11.0, 5.0],
                [19.0, 5.0],
                [19.0, 11.0],
                [11.0, 5.0 + 6.0],
            ])],
            true,
        ),
    }
}

/// The area of the hole grown by `t` (sharp, its extended walls meeting): the D's circle of
/// radius 3 + t above its chord moved down by t; the triangle scaled about its incentre by
/// (r + t) / r; the slot's 6 x 2(3 + t) and its two half discs.
fn grown_hole(name: &str, t: f64) -> f64 {
    match name {
        "d" => {
            let r = 3.0 + t;
            PI * r * r - (r * r * scx_num::fmath::acos(t / r) - t * (r * r - t * t).sqrt())
        }
        "tri" => {
            let s = 0.5 * (10.0 + 2.0 * 89.0_f64.sqrt());
            let r = 40.0 / s;
            40.0 * ((r + t) / r) * ((r + t) / r)
        }
        _ => 12.0 * (3.0 + t) + PI * (3.0 + t) * (3.0 + t),
    }
}

/// Holes of other shapes than a box or a circle, their top rims rounded by 1 (or, for the
/// spline plate, every edge), shelled past their rounds: the top face's hole loop is lost
/// whole to the rim's rounds. The rebuild (`scx_local` `delete::rebuild`, the pin's
/// `edgeuse_across_collapsed_face`) declines a whole loop that is a hole on shape, and the
/// band closure (`banded`) closes the rim; the plate's outer loop goes to the rebuild, its
/// cubic wall meeting the end walls at junctions of three rounded faces. Each cavity is the
/// sharp body's offset: the closed form for the D, triangle and slot, and the pin's
/// (offset-drop-6 probe, pin ba1011fe0d) to 1e-8, the plate's to 1e-7 as the other spline
/// shells here (its offset cubic is a fit; the parallel-curve truth 1659.08185151 lies
/// 1.1e-8 from scx and 5.3e-8 from the pin).
#[test]
fn holes_of_other_shapes_rounded_shelled_past_their_rounds() {
    let inset = |t: f64| (30.0 - 2.0 * t) * (20.0 - 2.0 * t);
    for (name, t, pin) in [
        ("d", 2.0, 2143.6621157312),
        ("d", 1.5, 2897.6200115469),
        ("tri", 2.0, 1784.5805660383),
        ("slot", 2.0, 1664.7611019615),
        ("plate", 2.0, 1659.0817626441),
    ] {
        let b = hole_case(name);
        let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{name} {t}: {e:?}"));
        let cavity = vol(&b) - vol(&made.body);
        if matches!(name, "d" | "tri" | "slot") {
            let want = (inset(t) - grown_hole(name, t)) * (10.0 - 2.0 * t);
            assert!(
                (cavity - want).abs() <= 1e-8 * want,
                "{name} {t}: {cavity} vs {want}"
            );
        }
        let bar = if name == "plate" { 1e-7 } else { 1e-8 };
        assert!(
            (cavity - pin).abs() <= bar * pin,
            "{name} {t}: {cavity} vs the pin's {pin}"
        );
        assert_eq!(class(&made.body), Class::Solid, "{name} {t}");
    }
}

/// The triangle hole's rim rounded 1, shelled 3 inward: the hole grown by 3 puts its base on
/// the inset block's bottom wall (y = 3) and its apex past the top wall (y = 17), so the
/// cavity is two pieces, the inset block less the grown triangle, (336 - that part of the
/// triangle inside) x 4. The pin refuses `WallsTouch` (docs/12
/// `shell-hole-base-on-inset-wall-refused`); scx builds the closed form.
#[test]
fn a_triangle_hole_grown_onto_the_inset_wall_splits_the_cavity() {
    let t = 3.0;
    let b = hole_case("tri");
    let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx)).unwrap();
    let cavity = vol(&b) - vol(&made.body);
    // The grown triangle: height 8 (r + t) / r over its base at y 6 - t; the part above the
    // inset top wall y 17 is a similar triangle.
    let s = 0.5 * (10.0 + 2.0 * 89.0_f64.sqrt());
    let r = 40.0 / s;
    let k = (r + t) / r;
    let (area, height, base) = (40.0 * k * k, 8.0 * k, 6.0 - t);
    let above = (base + height - (20.0 - t)) / height;
    let want =
        ((30.0 - 2.0 * t) * (20.0 - 2.0 * t) - area * (1.0 - above * above)) * (10.0 - 2.0 * t);
    assert!((cavity - want).abs() <= 1e-8 * want, "{cavity} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}
