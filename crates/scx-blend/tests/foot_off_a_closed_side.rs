// Written for solidcorex. Apache-2.0.
//! A pipe's foot on the side of a disc with rounded rims, its round wide enough to roll off the
//! side onto the rims' rounds and back. The side is one closed face: its seam stands on the far
//! side of the disc, used once from each side, and the round's rails leave the face's loops to be
//! joined again through the seam's vertices. The round is local to the foot, so the disc with its
//! far part cut away (no seam left in the face) takes the same round, and the two differ by the
//! part cut away.
//!
//! Past both rims the blend parts the side, which then goes round no more: it is one face and has
//! no seam, wherever the seam stood.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `b` that `on` holds along.
fn along(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=16).all(|i| {
                let s = f64::from(i) / 16.0;
                on(curve.point(interval.min() + (interval.max() - interval.min()) * s))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, r: f64, edges: Vec<EdgeId>) -> Brep {
    try_rounded(b, r, edges).unwrap_or_else(|e| panic!("round {r}: {e:?}"))
}

fn try_rounded(b: &Brep, r: f64, edges: Vec<EdgeId>) -> Result<Brep, InsertError> {
    assert!(!edges.is_empty(), "no edge picked");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|made| made.done.body)
}

const fn is(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-5
}

/// The disc of radius 50 and height 40, both rims rounded 6: its side stands from 6 to 34.
fn disc() -> Brep {
    let body = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(50.0), mm(40.0), cx))
        .unwrap()
        .body;
    let rims = along(&body, |p| {
        is(fmath::hypot(p.x, p.y), 50.0) && (is(p.z, 0.0) || is(p.z, 40.0))
    });
    rounded(&body, 6.0, rims)
}

/// The disc without its part past `y = -10`, where the seam of its side is not.
fn near_part(disc: &Brep) -> Brep {
    let at = Frame::new(Point3::new(-60.0, -60.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let far = with_cx(|cx| scx_make::block(&at, [120.0, 50.0, 60.0].map(mm), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(disc, &far, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `disc` with the pipe of radius 12 along Y at `x = 35` and height `z`, its foot rounded `r`,
/// and the volume the round added.
fn piped(disc: &Brep, z: f64, r: f64) -> (Brep, f64) {
    try_piped(disc, z, r).unwrap_or_else(|e| panic!("z {z} round {r}: {e:?}"))
}

fn try_piped(disc: &Brep, z: f64, r: f64) -> Result<(Brep, f64), InsertError> {
    let at = Frame::new(Point3::new(35.0, 0.0, z), Vec3::Y, Vec3::X).unwrap();
    let pipe = with_cx(|cx| scx_make::cylinder(&at, mm(12.0), mm(90.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(disc, &pipe, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let foot = along(&body, |p| {
        is(fmath::hypot(p.x - 35.0, p.z - z), 12.0) && p.y > 10.0 && p.y < 60.0
    });
    let round = try_rounded(&body, r, foot)?;
    let added = volume_of(&round) - volume_of(&body);
    Ok((round, added))
}

/// What a round of `r` adds at the foot, by its section integrated along the foot: between walls
/// that open by `open` it fills `r² (cot(open / 2) - (π - open) / 2)`. The walls are taken flat
/// across each section, so this is near the volume, not it.
fn added_by_section(r: f64) -> f64 {
    let n = 4096;
    let foot = |t: f64| {
        let x = 35.0 + 12.0 * fmath::cos(t);
        Point3::new(x, (2500.0 - x * x).sqrt(), 12.0 * fmath::sin(t))
    };
    let half = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = half * f64::from(2 * i + 1);
            // the walls' outward normals: the pipe's about its axis, the side's about the disc's
            let open = fmath::acos(-fmath::cos(t) * foot(t).x / 50.0);
            let section = r * r * (1.0 / fmath::tan(open / 2.0) - (PI - open) / 2.0);
            section * foot(t - half).distance(foot(t + half))
        })
        .sum()
}

/// The round of `r` at the foot of the pipe at height `z`: built and clean on the whole disc, and
/// the whole disc holds what its near part does and the part cut away. The round adds about what its
/// section does along the foot, so it is there.
fn same_round_with_the_seam(z: f64, r: f64) {
    let disc = disc();
    let near = near_part(&disc);
    let ((whole, added), (part, _)) = (piped(&disc, z, r), piped(&near, z, r));
    let sound = with_cx(|cx| {
        assert!(scx_check::contract(&whole, cx, Contacts::Refused).is_ok());
        scx_check::check(&whole, cx, Scope::Full).unwrap()
    });
    assert_eq!(sound.class, Class::Solid);
    assert!(sound.is_clean(), "z {z} round {r}: {sound:?}");
    let expected = added_by_section(r);
    assert!(
        (added - expected).abs() <= 0.15 * expected,
        "z {z} round {r}: added {added}, by its section {expected}"
    );
    let far = volume_of(&disc) - volume_of(&near);
    let (got, want) = (volume_of(&whole), volume_of(&part) + far);
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "z {z} round {r}: {got} against {want}"
    );
}

/// Over both rims: the side falls apart at the foot and at its seam.
#[test]
fn a_foot_round_over_both_rims_of_a_closed_side() {
    same_round_with_the_seam(20.0, 3.0);
}

/// The same, wider.
#[test]
fn a_wider_foot_round_over_both_rims_of_a_closed_side() {
    same_round_with_the_seam(20.0, 4.0);
}

/// Over the upper rim alone: the side stays one face, its loop past the seam on both sides.
#[test]
fn a_foot_round_over_one_rim_of_a_closed_side() {
    same_round_with_the_seam(21.5, 2.0);
}

/// The disc with its side's seam `turn` degrees round from X, and the pipe at `z`, its foot blended.
fn turned_disc_piped(turn: f64, z: f64, size: Size, section: Section) -> Brep {
    let (y, x) = fmath::sin_cos(turn.to_radians());
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(x, y, 0.0)).unwrap();
    let body = with_cx(|cx| scx_make::cylinder(&at, mm(50.0), mm(40.0), cx))
        .unwrap()
        .body;
    let rims = along(&body, |p| {
        is(fmath::hypot(p.x, p.y), 50.0) && (is(p.z, 0.0) || is(p.z, 40.0))
    });
    let disc = rounded(&body, 6.0, rims);
    let pipe = Frame::new(Point3::new(35.0, 0.0, z), Vec3::Y, Vec3::X).unwrap();
    let pipe = with_cx(|cx| scx_make::cylinder(&pipe, mm(12.0), mm(90.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&disc, &pipe, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let edges = along(&body, |p| {
        is(fmath::hypot(p.x - 35.0, p.z - z), 12.0) && p.y > 10.0 && p.y < 60.0
    });
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// The faces of the disc's side, and how many of its edges it uses from both sides.
fn side_and_seams(b: &Brep) -> (usize, usize) {
    let on = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if is(c.radius().mm(), 50.0));
    let seams = |f: scx_brep::Face<'_>| {
        let used: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
        let twice = |e: &EdgeId| used.iter().filter(|x| *x == e).count() == 2;
        used.iter().filter(|e| twice(e)).count() / 2
    };
    let side: Vec<_> = b.faces().filter(on).collect();
    (side.len(), side.into_iter().map(seams).sum())
}

/// The foot over both rims, blended `size` with the seam at two places clear of it: the side is one
/// face with no seam, the body clean, its volume `want`.
fn parted_side_is_one_face(size: &Size, section: Section, want: f64) {
    for turn in [0.0, 105.0] {
        let b = turned_disc_piped(turn, 20.0, size.clone(), section);
        let found = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
        assert!(found.is_clean(), "{size:?}, seam at {turn}: {found:?}");
        assert_eq!(side_and_seams(&b), (1, 0), "{size:?}, seam at {turn}");
        assert_eq!(b.faces().len(), 12, "{size:?}, seam at {turn}");
        let got = volume_of(&b);
        assert!(
            (got - want).abs() < 2e-5,
            "{size:?}, seam at {turn}: {got} for {want}"
        );
    }
}

/// The volume is solidcore's, which has the side in two faces.
#[test]
fn a_side_the_round_parts_is_one_face_with_no_seam() {
    parted_side_is_one_face(&Size::Radius(mm(3.0)), Section::Circle, 334_687.841_683);
}

/// A round of 15 and a chamfer: the volumes are those of the disc with its
/// far part cut away, and that part.
#[test]
fn a_side_a_wide_round_or_a_chamfer_parts_is_one_face_with_no_seam() {
    parted_side_is_one_face(&Size::Radius(mm(15.0)), Section::Circle, 337_479.744_662);
    let size = Size::Chamfer(Chamfer::Equal(mm(3.0)));
    parted_side_is_one_face(&size, Section::Chord, 334_862.665_997);
}

/// Over one rim the side still goes all round below the foot, and keeps its seam. The volume is
/// solidcore's.
#[test]
fn a_side_the_round_only_notches_keeps_its_seam() {
    let b = turned_disc_piped(0.0, 21.5, Size::Radius(mm(3.0)), Section::Circle);
    let found = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(side_and_seams(&b), (1, 1));
    assert!((volume_of(&b) - 334_682.031_992).abs() < 2e-5);
}

/// The ball of 24 is regular along the foot, on the pipe and the side, and folds over itself where
/// it rolls on the rim's round: refused there by name, on the whole disc and on its near part, which
/// has no seam. The radius named builds clean, and so does 23, just under the fold.
#[test]
fn a_foot_round_that_folds_on_the_rims_round_is_refused() {
    let disc = disc();
    let near = near_part(&disc);
    let clean = |b: &Brep| {
        let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
        assert!(found.is_clean(), "{found:?}");
    };
    for body in [&disc, &near] {
        let refused = try_piped(body, 21.5, 24.0);
        let Err(InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::BallFolds {
                    radius,
                    fits: Some(fits),
                    ..
                },
            ..
        })) = refused
        else {
            panic!("a round that folds: {refused:?}");
        };
        assert!(is(radius, 24.0));
        assert!(fits > 22.0 && fits < 23.13, "{fits}");
        clean(&piped(body, 21.5, fits).0);
    }
    let (whole, _) = piped(&disc, 21.5, 23.0);
    clean(&whole);
    assert!((volume_of(&whole) - 339_940.756_517).abs() < 2e-5);
}
