// Written for solidcorex. Apache-2.0.
//! A pipe's foot on the side of a disc with rounded rims, its round wide enough to roll off the
//! side onto the rims' rounds and back. The side is one closed face: its seam stands on the far
//! side of the disc, used once from each side, and the round's rails leave the face's loops to be
//! joined again through the seam's vertices. The round is local to the foot, so the disc with its
//! far part cut away (no seam left in the face) takes the same round, and the two differ by the
//! part cut away.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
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
    assert!(!edges.is_empty(), "no edge picked");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(b, &[ask], cx));
    made.unwrap_or_else(|e| panic!("round {r}: {e:?}"))
        .done
        .body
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
    let round = rounded(&body, r, foot);
    let added = volume_of(&round) - volume_of(&body);
    (round, added)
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
