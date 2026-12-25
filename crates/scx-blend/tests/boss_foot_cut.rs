// Written for solidcorex. Apache-2.0.
//! A square boss with a rounded foot, cut by the boss's own box (PF8078).
//!
//! The foot's round goes about each upright edge of the boss as a torus whose two radii are equal
//! and whose axis is that edge: the edges of the box run along the axis and touch the torus at one
//! point, its pole. Volumes by hand: over the block's face the round fills `r^2 (1 - pi / 4)` for each
//! unit of a side, and at each corner a quarter turn of the same section about the edge,
//! `(pi / 2) r^3 (5 / 6 - pi / 4)`.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, Edge};
use scx_check::{Class, Finding, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Flaw;
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, moved};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

/// A turn about a leaning axis, and a shift.
fn far() -> Map {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    Map {
        name: "far off",
        affine: Affine::translation(Vec3::new(1000.0, -2000.0, 500.0)) * turn,
        scale: 1.0,
    }
}

/// The boss's box up to `top`.
fn tool(top: f64) -> Brep {
    block([-3.0, -3.0, -17.0], [3.0, 3.0, top])
}

/// A block of side 20 with the boss 7 out of its bottom, its foot rounded `r`.
fn bossed(r: f64) -> Brep {
    let solid = block([-10.0; 3], [10.0; 3]);
    let b = run(|cx| boolean(&solid, &tool(-10.0), BooleanOp::Union, cx));
    let b = b.unwrap().body;
    let foot = |p: Point3| (p.z + 10.0).abs() < 1e-9 && p.x.abs() < 4.0 && p.y.abs() < 4.0;
    let edges: Vec<_> = b
        .edges()
        .filter(|e| foot(e.start().point()) && foot(e.end().point()))
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let out = run(|cx| blend(&b, &[ask], cx)).unwrap();
    out.done.body.compact().0
}

fn round(r: f64) -> f64 {
    24.0 * r * r * (1.0 - PI / 4.0) + 2.0 * PI * r * r * r * (5.0 / 6.0 - PI / 4.0)
}

/// How many faces of `b`, clean to a Full check else, stand on a net with a row that is one point: a
/// torus's NURBS twin has the pole in it.
fn poled(b: &Brep, case: &str) -> usize {
    let report = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
    for f in &report.list {
        let row = matches!(
            f,
            Finding::SurfaceFlaw {
                flaw: Flaw::DegenerateRow { .. },
                ..
            }
        );
        assert!(row, "{case}: {f:?}");
    }
    report.list.len()
}

/// `a op b`, clean to a Full check and of volume `want`.
fn gives(a: &Brep, b: &Brep, op: BooleanOp, want: f64, case: &str) {
    let got = run(|cx| boolean(a, b, op, cx).map(|d| d.body));
    let got = got.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    // (None but the bodies' own.)
    assert!(
        poled(&got, case) <= poled(a, case) + poled(b, case),
        "{case}"
    );
    let v = volume(
        &got,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let v = v.unwrap().value;
    // (The foot's 30 mm^2 of round and the box's own 200 within the resolution.)
    assert!((v - want).abs() < 2.5e-3, "{case}: {v} for {want}");
}

const TOPS: [f64; 5] = [-11.5, -11.0, -10.5, -10.0, -4.0];

/// Each operation of the bossed block with the box, whose top is in the boss, level with the round's
/// tangent line, in the round's height, at the block's face and in the block.
fn all(a: &Brep, place: impl Fn(&Brep) -> Brep, r: f64, name: &str, tops: &[f64]) {
    let whole = 8000.0 + 252.0 + round(r);
    for &top in tops {
        let b = place(&tool(top));
        let cut = 36.0 * (top + 17.0);
        let case = |op: &str| format!("{name}, r {r}, top {top}: {op}");
        gives(a, &b, BooleanOp::Subtract, whole - cut, &case("less"));
        gives(a, &b, BooleanOp::Intersect, cut, &case("common"));
        gives(
            &b,
            a,
            BooleanOp::Intersect,
            cut,
            &case("common, turned about"),
        );
        gives(a, &b, BooleanOp::Union, whole, &case("both"));
        gives(&b, a, BooleanOp::Union, whole, &case("both, turned about"));
    }
}

#[test]
fn a_boss_with_a_rounded_foot_is_cut_off_by_its_own_box() {
    for r in [1.0, 0.7] {
        all(&bossed(r), Brep::clone, r, "as made", &TOPS);
    }
}

#[test]
fn a_boss_with_a_rounded_foot_is_cut_off_turned_and_far_from_the_origin() {
    let place = |b: &Brep| moved(b, &far()).unwrap();
    all(&place(&bossed(1.0)), place, 1.0, "far off", &TOPS);
}

/// The NURBS twins, up to the pole's height: past it, where the box's edge meets the pole inside the
/// edge, a twin is refused.
#[test]
fn a_boss_with_a_rounded_foot_is_cut_off_as_nurbs() {
    let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    let a = bossed(1.0);
    all(&twin(&a), Brep::clone, 1.0, "the block's twin", &TOPS[..2]);
    all(&a, twin, 1.0, "the box's twin", &TOPS[..2]);
}
