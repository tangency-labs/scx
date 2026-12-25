// Written for solidcorex. Apache-2.0.
//! PF7889, the pin's #37341 (tangency-labs/solidcraft#37179): two balls of one size on one centre,
//! each less a wedge about the centre's upright, joined. The first ball's poles lie level, so its
//! wedge's side runs through one of them and leaves a face that passes the pole twice, its
//! seam between. That was refused as a horn torus's pole is. Volumes are the ball's by angle.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, Operand, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, extrude, sphere};

/// The wedge of `wide` degrees from `from` about z, past the ball on every side.
fn wedge(from: f64, wide: f64) -> Brep {
    let doc = Document::default();
    let rim = |deg: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        Point2::new(1200.0 * c, 1200.0 * s)
    };
    let axis = Point2::new(0.0, 0.0);
    let [p, q, r] = [0.0, 0.5, 1.0].map(|k| rim(from + wide * k));
    let sides = [(axis, p), (p, q), (q, r), (r, axis)]
        .map(|(from, to)| Segment::line(from, to))
        .to_vec();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-600.0), Length::from_mm(1000.0));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Brep {
    traced(a, b, how, proofs).0
}

/// The clean solid `a how b`, each edge of it bounding a face, and what changed.
fn traced(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> (Brep, Changes) {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, how, &mut cx).unwrap_or_else(|e| panic!("{how:?} {proofs:?}: {e:?}"));
    let got = done.body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{how:?} {proofs:?}: {report:?}"
    );
    assert!(got.edges().all(|e| e.fins().next().is_some()), "{how:?}");
    (got, done.changes)
}

/// The ball of radius 120 less 270 to 360 degrees about z, its poles on x: a face passes the
/// pole at `x = 120` twice.
fn level(proofs: Proofs) -> Brep {
    let x = Vec3::new(0.0, FRAC_1_SQRT_2, -FRAC_1_SQRT_2);
    op(
        &ball(Vec3::X, x),
        &wedge(270.0, 90.0),
        BooleanOp::Subtract,
        proofs,
    )
}

fn ball(z: Vec3, x: Vec3) -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
    sphere(&f, Length::from_mm(120.0), &Document::default())
        .unwrap()
        .body
}

/// The collapsed edges of `b`.
fn passes(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| *e.shape() == EdgeShape::Collapsed)
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The first ball lacks 270 to 360 degrees, the second 210 to 270 and `over` more: the join lacks
/// the `over` both do, the common part 150, and each less the other what the other lacks alone.
#[test]
fn balls_cut_through_a_pole_join_meet_and_part() {
    let over = 6.466_183_944_991_77_f64;
    let (s, c) = 237.526_f64.to_radians().sin_cos();
    let upright = ball(Vec3::Z, Vec3::new(c, s, 0.0));
    let degree = 4.0 / 3.0 * PI * 120.0_f64.powi(3) / 360.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let a = level(proofs);
        let b = op(
            &upright,
            &wedge(210.0, 60.0 + over),
            BooleanOp::Subtract,
            proofs,
        );
        for (p, q, how, degrees) in [
            (&a, &b, BooleanOp::Union, 360.0 - over),
            (&b, &a, BooleanOp::Union, 360.0 - over),
            (&a, &b, BooleanOp::Intersect, 210.0),
            (&b, &a, BooleanOp::Intersect, 210.0),
            (&a, &b, BooleanOp::Subtract, 60.0),
            (&b, &a, BooleanOp::Subtract, 90.0 - over),
        ] {
            let (v, want) = (vol(&op(p, q, how, proofs)), degrees * degree);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{how:?} {proofs:?}: {v}, want {want}"
            );
        }
    }
}

/// Whether a face of `b` passes a pole twice.
fn passes_twice(b: &Brep) -> bool {
    b.faces().any(|f| {
        let mut at: Vec<_> = f
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| *e.shape() == EdgeShape::Collapsed)
            .map(|e| e.start().id())
            .collect();
        let n = at.len();
        at.sort_unstable();
        at.dedup();
        at.len() < n
    })
}

/// The ball and its NURBS twin, cut by the plane `z = 0` through both its poles, and by a block
/// clear of them: the lower half is 135 degrees of the ball, and a cut and its common part are
/// the whole.
#[test]
fn a_ball_and_its_twin_are_cut_through_the_pole_and_clear_of_it() {
    let doc = Document::default();
    let at = |p: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap();
        block(&f, size.map(Length::from_mm), &doc).unwrap().body
    };
    let above = at([-130.0, -130.0, 0.0], [260.0, 260.0, 130.0]);
    let clear = at([-10.0, 75.0, 75.0], [20.0, 30.0, 30.0]);
    let degree = 4.0 / 3.0 * PI * 120.0_f64.powi(3) / 360.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let ball = level(proofs);
        let twin = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
        for (name, b) in [("ball", &ball), ("twin", &twin)] {
            assert!(passes_twice(b), "{name} {proofs:?}: no pole passed twice");
            for how in [BooleanOp::Subtract, BooleanOp::Intersect] {
                let v = vol(&op(b, &above, how, proofs));
                assert!(
                    (v - 135.0 * degree).abs() <= 1e-9 * v,
                    "{name} {how:?} {proofs:?}: {} degrees",
                    v / degree
                );
            }
            let left = vol(&op(b, &clear, BooleanOp::Subtract, proofs));
            let common = vol(&op(&clear, b, BooleanOp::Intersect, proofs));
            assert!(common > 100.0, "{name}: {common}");
            assert!(
                (left + common - 270.0 * degree).abs() <= 1e-9 * left,
                "{name} {proofs:?}: {left} and {common}"
            );
        }
    }
}

/// A block cuts the face that passes the pole twice, clear of the pole: each pass keeps the
/// edge it had, whichever operand the ball is, and none is left over or made anew.
#[test]
fn a_cut_clear_of_the_pole_leaves_each_pass_its_own_edge() {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-10.0, 75.0, 75.0), Vec3::Z, Vec3::X).unwrap();
    let size = [20.0, 30.0, 30.0].map(Length::from_mm);
    let tool = block(&corner, size, &doc).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let a = level(proofs);
        let old = passes(&a);
        assert!(passes_twice(&a), "{proofs:?}: no face passes a pole twice");
        let (left, kept) = traced(&a, &tool, BooleanOp::Subtract, proofs);
        let (first, held) = traced(&a, &tool, BooleanOp::Union, proofs);
        let (second, made) = traced(&tool, &a, BooleanOp::Union, proofs);
        for (b, changes) in [(&left, &kept), (&first, &held)] {
            assert_eq!(passes(b), old, "{proofs:?}");
            for &e in &old {
                assert_eq!(changes.edges.kept(e), [e], "{proofs:?}");
            }
        }
        let new = passes(&second);
        assert_eq!(new.len(), old.len(), "{proofs:?}");
        for &e in &old {
            let from = Origin::Operand(Operand::from_raw(1), Entity::Edge(e));
            let of = |x: &&EdgeId| made.edges.origins(**x).is_some_and(|o| o.contains(from));
            assert_eq!(new.iter().filter(of).count(), 1, "{proofs:?} {e:?}");
        }
        let (whole, common) = (vol(&a), vol(&op(&a, &tool, BooleanOp::Intersect, proofs)));
        assert!(common > 100.0, "{common}");
        let solid = 20.0 * 30.0 * 30.0;
        for (b, want) in [
            (&left, whole - common),
            (&first, whole + solid - common),
            (&second, whole + solid - common),
        ] {
            assert!((vol(b) - want).abs() <= 1e-9 * want, "{proofs:?}");
        }
    }
}
