// Written for solidcorex. Apache-2.0.
//! Offset Face on bodies of planes with a distance of its own for each face (row PF9262). Only the end
//! places count: a hole, a boss or a void whose own walls have passed each other is gone, and counts
//! for nothing where something else ends up at the same place; a face that is only passed does
//! nothing. The volumes are those of the boxes at their end places, by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

/// A box, low and high along each axis.
type Bx = [[f64; 2]; 3];

/// The block most bodies here are cut from: 72000 mm3.
const PLATE: Bx = [[0., 60.], [0., 40.], [0., 30.]];
/// A hole 6 x 6 through it.
const HOLE: Bx = [[27., 33.], [17., 23.], [0., 30.]];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(b: Bx) -> Brep {
    let at = Frame::new(Point3::new(b[0][0], b[1][0], b[2][0]), Vec3::Z, Vec3::X).unwrap();
    let size = b.map(|s| mm(s[1] - s[0]));
    run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

fn with(b: &Brep, tool: Bx, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(b, &block(tool), op, cx))
        .unwrap()
        .body
}

fn less(b: &Brep, tool: Bx) -> Brep {
    with(b, tool, BooleanOp::Subtract)
}

/// `b` narrower by `x` and `y` on each side.
fn narrow(b: Bx, x: f64, y: f64) -> Bx {
    [[b[0][0] + x, b[0][1] - x], [b[1][0] + y, b[1][1] - y], b[2]]
}

fn slid(b: Bx, x: f64) -> Bx {
    [[b[0][0] + x, b[0][1] + x], b[1], b[2]]
}

/// The asks that take each side of a box to its place in the second one. A face on sides of two boxes
/// goes with the last.
fn asks(b: &Brep, goes: &[(Bx, Bx)]) -> Vec<(FaceId, Length)> {
    let mut out = Vec::new();
    for f in b.faces() {
        let pts: Vec<[f64; 3]> = f
            .uses()
            .map(|u| u.start().point())
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let near = |p: f64, q: f64| (p - q).abs() < 1e-9;
        let a = (0..3)
            .find(|&a| pts.iter().all(|p| near(p[a], pts[0][a])))
            .unwrap();
        let Surface::Plane(pl) = f.surface() else {
            panic!("a face that is no plane")
        };
        let z = pl.frame().z().as_vec();
        let back = f.shell(FaceSide::Back).region().is_solid();
        let n = [z.x, z.y, z.z][a] * if back { 1. } else { -1. };
        let within = |b: &Bx| {
            let on = |p: &[f64; 3], k: usize| p[k] >= b[k][0] - 1e-9 && p[k] <= b[k][1] + 1e-9;
            (0..3).all(|k| k == a || pts.iter().all(|p| on(p, k)))
        };
        let by = goes
            .iter()
            .filter(|(from, _)| within(from))
            .flat_map(|(from, to)| [0, 1].map(|s| (from[a][s], to[a][s])))
            .filter(|&(from, _)| near(from, pts[0][a]))
            .map(|(from, to)| to - from)
            .next_back()
            .unwrap();
        if by != 0. {
            out.push((f.id(), mm(by * n)));
        }
    }
    out
}

fn volume(b: &Brep) -> f64 {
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

fn turned(b: &Brep, by: Vec3) -> Brep {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &doc).unwrap();
    draft.transform(&Affine::translation(by), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// `goes` made on `b`, as it stands and turned, under both proof modes: checked in full, in `lumps`
/// lumps with `faces` faces, and the volume.
fn builds(b: &Brep, goes: &[(Bx, Bx)], want: f64, lumps: usize, faces: usize) {
    let asks = asks(b, goes);
    for b in [b.clone(), turned(b, Vec3::ZERO)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            run(proofs, |cx| {
                let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
                let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean(), "{goes:?}: {check:?}");
                let got = volume(&made);
                assert!((got - want).abs() < 1e-5, "{goes:?}: {got} for {want}");
                assert_eq!(made.lumps().count(), lumps, "{goes:?}");
                assert_eq!(made.faces().count(), faces, "{goes:?}");
            });
        }
    }
}

/// A hole moved out of its solid takes nothing from the one beside it, whether that stands or moves:
/// 60 x 40 x 30 whole, and 27 x 40 x 30 grown by 0, 1 and -1 along x and y.
#[test]
fn a_hole_moved_out_of_its_solid_cuts_no_neighbour() {
    let next: Bx = [[63., 90.], [0., 40.], [0., 30.]];
    let b = with(&less(&block(PLATE), HOLE), next, BooleanOp::Union);
    for (by, volume) in [(0., 32400.), (1., 29. * 42. * 30.), (-1., 25. * 38. * 30.)] {
        for far in [36., 45.] {
            let goes = [
                (PLATE, PLATE),
                (HOLE, slid(HOLE, far)),
                (next, narrow(next, -by, -by)),
            ];
            builds(&b, &goes, 72000. + volume, 2, 12);
        }
    }
}

/// A face pushed in past the far side of its arm takes nothing from a block under the arm. The arm goes, the
/// block it is on is 19 x 20 x 9 after its own sides moved by 1, and the one beside is 6 x 10 x 8.
#[test]
fn a_face_takes_nothing_from_a_solid_beside_its_own() {
    let main: Bx = [[0., 20.], [0., 20.], [10., 20.]];
    let arm: Bx = [[20., 30.], [0., 20.], [10., 14.]];
    let under: Bx = [[22., 28.], [5., 15.], [0., 8.]];
    let b = with(&block(main), arm, BooleanOp::Union);
    let b = with(&b, under, BooleanOp::Union);
    // The sides the arm shares with its block stay.
    let both: Bx = [[0., 30.], main[1], main[2]];
    let goes = [
        (both, both),
        (arm, [arm[0], arm[1], [10., 5.]]),
        (main, [[1., 20.], main[1], [10., 19.]]),
        (under, under),
    ];
    builds(&b, &goes, 3420. + 480., 2, 12);
}
