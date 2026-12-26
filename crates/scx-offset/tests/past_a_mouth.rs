// Written for solidcorex. Apache-2.0.
//! A flat face raised past the mouth of a bore in a wall beside it (row PF8491).
//! The wall is then two faces: what is left of it over the moved face, and the end of the bore,
//! which looks the other way. A round pocket's wall was kept as one face with the mouths outside
//! its outline: the volume right, the body not clean. A flat wall was refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Motion, move_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run(Proofs::Prove, f)
}

fn at([x, y, z]: [f64; 3], way: Vec3, along: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), way, along).unwrap()
}

/// An upright cylinder of radius `r` from the middle of its foot.
fn rod(foot: [f64; 3], r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(foot, Vec3::Z, Vec3::X), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(o, Vec3::Z, Vec3::X), size.map(mm), cx))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn less(a: &Brep, tools: &[Brep]) -> Brep {
    tools
        .iter()
        .fold(a.clone(), |a, t| joined(&a, t, BooleanOp::Subtract))
}

/// The flat face at the height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    let all: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(all.len(), 1, "{z}");
    all[0]
}

fn clean_volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A rod along x at `y` 20 and the height `z`.
fn bar(x: f64, z: f64, r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at([x, 20., z], Vec3::X, Vec3::Y), mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// The plate 40 x 40 x 20 less the pocket `pocket` and a bore r 2 through both at the height 14.
fn plate(pocket: &Brep) -> Brep {
    less(
        &block([0.; 3], [40., 40., 20.]),
        &[pocket.clone(), bar(-5., 14., 2., 50.)],
    )
}

/// What a bore r `a` takes in a cylinder r `b` it crosses at a right angle, axis through axis: the
/// integral over the bore's angle, whose equal steps converge faster than any power.
fn crossed(a: f64, b: f64) -> f64 {
    let n = 64;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = f64::from(i) * step;
            4. * a * a * cos(t) * cos(t) * (b * b - a * a * sin(t) * sin(t)).sqrt() * step
        })
        .sum()
}

type Made = Result<(f64, usize), String>;

/// `picks` moved up by `by`, by Offset Face, the direct move and the plain one, under both proof
/// modes: the volume and the faces of each clean body.
fn all(b: &Brep, picks: &[FaceId], by: f64) -> Vec<(&'static str, Made)> {
    let up = Motion::Translate(Vec3::Z * by);
    let mut out = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let asks: Vec<_> = picks.iter().map(|&f| (f, mm(by))).collect();
        let read = |b: &Brep, cx: &mut Cx<'_>| (clean_volume(b, cx), b.faces().count());
        out.push((
            "offset",
            run(proofs, |cx| {
                match offset_faces(b, &asks, Join::Extend, cx) {
                    Ok(m) => Ok(read(&m.body, cx)),
                    Err(e) => Err(format!("{e:?}")),
                }
            }),
        ));
        out.push((
            "direct",
            run(proofs, |cx| match direct::move_faces(b, picks, up, cx) {
                Ok(m) => Ok(read(&m.body, cx)),
                Err(e) => Err(format!("{e:?}")),
            }),
        ));
        out.push((
            "plain",
            run(proofs, |cx| match move_faces(b, picks, up, cx) {
                Ok(m) => Ok(read(&m.body, cx)),
                Err(e) => Err(format!("{e:?}")),
            }),
        ));
    }
    out
}

fn builds(b: &Brep, picks: &[FaceId], by: f64, volume: f64, faces: usize) {
    let all = all(b, picks, by);
    let right = |m: &Made| matches!(m, Ok((v, n)) if (v - volume).abs() < 1e-5 && *n == faces);
    assert!(
        all.iter().all(|(_, m)| right(m)),
        "{by}: {all:?} for {volume}, {faces}"
    );
}

/// Short of the bore, to its middle, past it, and out past the rim.
#[test]
fn a_round_pockets_floor_raised_past_a_bore_ends_the_bore_at_the_wall() {
    let b = plate(&rod([20., 20., 10.], 6., 20.));
    let bore = PI * 4. * 40. - crossed(2., 6.);
    let volume = |z: f64| 32000. - bore - PI * 36. * (20. - z);
    for (by, faces) in [(1., 10), (4., 12), (8., 12), (15., 12)] {
        builds(&b, &[level(&b, 10.)], by, volume(10. + by), faces);
    }
}

#[test]
fn a_square_pockets_floor_raised_past_a_bore_ends_the_bore_at_the_walls() {
    let b = plate(&block([15., 15., 10.], [10., 10., 20.]));
    let volume = |z: f64| 32000. - PI * 4. * 30. - 100. * (20. - z);
    for (by, faces) in [(1., 13), (4., 15), (8., 15), (15., 15)] {
        builds(&b, &[level(&b, 10.)], by, volume(10. + by), faces);
    }
}

/// The lower face of a step raised past a bore in its riser, short of the riser's top.
#[test]
fn a_steps_lower_face_raised_past_a_bore_in_its_riser_ends_the_bore() {
    let step = joined(
        &block([0.; 3], [40., 40., 20.]),
        &block([0., 0., 20.], [20., 40., 20.]),
        BooleanOp::Union,
    );
    let b = less(&step, &[bar(-5., 30., 3., 50.)]);
    let volume = 48000. + 800. * 15. - PI * 9. * 20.;
    builds(&b, &[level(&b, 20.)], 15., volume, 10);
}

/// Two pockets on one bore, both floors raised past it.
#[test]
fn two_floors_raised_past_one_bore_leave_it_in_three() {
    let b = less(
        &block([0.; 3], [40., 40., 20.]),
        &[
            rod([12., 20., 10.], 6., 20.),
            rod([28., 20., 10.], 6., 20.),
            bar(-5., 14., 2., 50.),
        ],
    );
    let floors: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - 10.).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(floors.len(), 2);
    let bore = PI * 4. * 40. - 2. * crossed(2., 6.);
    builds(&b, &floors, 8., 32000. - bore - 2. * PI * 36. * 2., 17);
}

/// The other way about: a boss's top lowered past a pin through it would leave the pin's two ends in
/// the air. They stood as holes outside the outline of the boss's wall.
#[test]
fn a_boss_lowered_past_a_pin_through_it_is_refused() {
    let part = |boss: &Brep| {
        let b = joined(&block([0.; 3], [40., 40., 20.]), boss, BooleanOp::Union);
        joined(&b, &bar(10., 34., 2., 20.), BooleanOp::Union)
    };
    for boss in [
        rod([20., 20., 20.], 6., 20.),
        block([15., 15., 20.], [10., 10., 20.]),
    ] {
        let b = part(&boss);
        let all = all(&b, &[level(&b, 40.)], -12.);
        assert!(all.iter().all(|(_, m)| m.is_err()), "{all:?}");
    }
}
