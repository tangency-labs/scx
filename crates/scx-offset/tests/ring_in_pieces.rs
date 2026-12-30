// Written for solidcorex. Apache-2.0.
//! A ring or a ball whose one face is cut in pieces, every piece moved out together (issue #1252): the pieces
//! go by one surface, so the edges between them stay on it. The direct move gives what the offset gives,
//! whose volume is the whole ring's or ball's.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn all(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Every face of `b` cut by the plane through the origin square to `n`.
fn split(b: &Brep, n: Vec3) -> Brep {
    let x = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let s = Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, x).unwrap()));
    run(|cx| split_faces(b, &all(b), &[Tool::Surface(&s)], cx))
        .unwrap()
        .body
}

/// `b` passes the full check, has the faces of `was` and the volume `want`.
fn is(b: &Brep, was: &Brep, want: f64, name: &str) {
    let checked = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < 1e-5, "{name}: {v} not {want}");
    assert_eq!(all(b), all(was), "{name}");
}

/// Every face of `b` moved out by `by`, by the offset and by the direct move, to the volume `want`.
fn moved(b: &Brep, by: f64, want: f64, name: &str) {
    for promoted in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(!promoted);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let name = format!("{name} by {by}, promoted {promoted}, {proofs:?}");
            let asks: Vec<_> = all(b).into_iter().map(|f| (f, mm(by))).collect();
            let offset = offset_faces(b, &asks, Join::Extend, cx);
            is(&offset.unwrap().body, b, want, &format!("offset {name}"));
            let moved = direct::move_faces(b, &all(b), Motion::Offset(mm(by)), cx);
            is(&moved.unwrap().body, b, want, &format!("move {name}"));
        }
    }
}

fn ring() -> Brep {
    run(|cx| scx_make::torus(&Frame::WORLD, mm(10.), mm(3.), cx))
        .unwrap()
        .body
}

/// The volume of a ring of tube radius `r` about a circle of radius 10 (Pappus).
fn of_ring(r: f64) -> f64 {
    2. * PI * PI * 10. * r * r
}

/// The tube cut across, its seam on the cut and beside it, and the ring cut round its middle.
#[test]
fn a_ring_in_pieces_is_moved_as_the_whole_ring() {
    let ring = ring();
    let turned = Vec3::new(0.8, 0.6, 0.);
    for (n, name) in [
        (Vec3::X, "across"),
        (Vec3::Y, "along the seam"),
        (turned, "turned"),
        (Vec3::Z, "round"),
    ] {
        let b = split(&ring, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), name);
        }
    }
}

/// A ball in two halves, cut through its poles and round its middle.
#[test]
fn a_ball_in_pieces_is_moved_as_the_whole_ball() {
    let ball = run(|cx| scx_make::sphere(&Frame::WORLD, mm(5.), cx))
        .unwrap()
        .body;
    for (n, name) in [(Vec3::X, "through the poles"), (Vec3::Z, "round")] {
        let b = split(&ball, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, 4. / 3. * PI * powi(5. + by, 3), name);
        }
    }
}

/// One piece alone is refused by both: its new surface runs beside the others' and meets none of them.
#[test]
fn one_piece_of_a_ring_alone_is_refused() {
    let b = split(&ring(), Vec3::X);
    let f = all(&b)[0];
    assert!(run(|cx| offset_faces(&b, &[(f, mm(0.5))], Join::Extend, cx)).is_err());
    assert!(run(|cx| direct::move_faces(&b, &[f], Motion::Offset(mm(0.5)), cx)).is_err());
}
