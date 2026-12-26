// Written for solidcorex. Apache-2.0.
//! PF8675: a circle of radius 1 leaning out of square to a line, swept 20 along it, joined to
//! the ball of radius 1 at the line's end. The end's circle is a great circle of the ball, so
//! the wall meets the ball along it and along its mirror image in the plane square to the line.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{
    LawFault, Made, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, Wall, sphere,
    sweep,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The circle of radius 1 in `plane`, swept along the lines through `points`.
fn swept(plane: &Frame, points: &[Point3]) -> Result<Made<SweepFaces>, MakeError> {
    let doc = Document::default();
    let circle = Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward);
    let lines: Vec<Piece> = points
        .windows(2)
        .map(|w| Piece::Line {
            from: w[0],
            to: w[1],
        })
        .collect();
    sweep(
        &Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap(),
        plane,
        &Path::new(&lines, doc.resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
}

/// The plane at `at` leaning `deg` from square to x.
fn leaning(deg: f64, at: Point3) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Frame::new(at, Vec3::new(c, s, 0.0), Vec3::Z).unwrap()
}

/// The circle about `at` leaning `deg` from square to x, swept along x from 0 to 20.
fn tube(deg: f64, at: Point3) -> Brep {
    let line = [Point3::ORIGIN, Point3::new(20.0, 0.0, 0.0)];
    swept(&leaning(deg, at), &line).unwrap().body
}

/// The tube's volume and the ball's less what they share. With `p` a unit vector of the
/// circle's plane, a point of the tube is `rho p + t x`, `rho <= 1`, `t <= 0` from the ball's
/// centre; with `q = p . x` it is in the ball where `t^2 + 2 rho t q + rho^2 <= 1`, a length of
/// `sqrt(1 - rho^2 (1 - q^2)) + rho q`. The second term adds to nothing over a turn; the first,
/// with the volume element `cos(deg) rho`, gives `cos(deg) (1 - |q|^3) / (3 (1 - q^2))` at each
/// angle, `|q| = sin(deg) |sin h|`.
fn joined(deg: f64) -> f64 {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let n = 4000_u32;
    let h = TAU / f64::from(n);
    let shared: f64 = (0..n)
        .map(|i| {
            let q = (s * fmath::sin(f64::from(i) * h)).abs();
            c * (1.0 + q + q * q) / (3.0 * (1.0 + q)) * h
        })
        .sum();
    20.0 * PI * c + 4.0 * PI / 3.0 - shared
}

/// The wall of a leaning circle along one line is the oblique prism of its exact form, not the
/// procedural sweep's net fitted to the resolution: started on the line or beside it, each
/// section square to x is the circle's shadow, so the volume is `20 pi cos(deg)`.
#[test]
fn a_leaning_circle_along_a_line_is_its_exact_oblique_prism() {
    for (deg, at) in [
        (0.5, Point3::ORIGIN),
        (30.0, Point3::ORIGIN),
        (30.0, Point3::new(0.0, 5.0, 3.0)),
    ] {
        let b = tube(deg, at);
        let walls: Vec<bool> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .collect();
        assert_eq!(walls, [true], "{deg} {at:?}");
        let want = 20.0 * PI * fmath::cos(deg.to_radians());
        let got = volume(&b);
        assert!((got - want).abs() < 1e-9 * want, "{deg}: {got}, not {want}");
    }
}

/// Joined to the ball in either order. On the fitted wall, 3e-6 off the ball all round, half a
/// degree and one had no answer in minutes and two degrees was refused.
fn joins(proofs: Proofs) {
    let doc = Document::default();
    let at = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, Length::from_mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for deg in [0.5, 1.0, 2.0, 5.0] {
        let t = tube(deg, Point3::ORIGIN);
        let want = joined(deg);
        for (order, x, y) in [("tube first", &t, &ball), ("ball first", &ball, &t)] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(x, y, BooleanOp::Union, cx)
                .unwrap_or_else(|e| panic!("{deg} {proofs:?} {order}: {e}"));
            let got = volume(&done.body);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "{deg} {proofs:?} {order}: {got}, not {want}"
            );
            assert_eq!(done.body.faces().len(), 3, "{deg} {proofs:?} {order}");
        }
    }
}

#[test]
fn a_leaning_swept_tube_joins_the_ball_at_its_end_sampled() {
    joins(Proofs::Sample);
}

#[test]
fn a_leaning_swept_tube_joins_the_ball_at_its_end_proved() {
    joins(Proofs::Prove);
}

/// The law a sweep was refused by.
fn fault(made: Result<Made<SweepFaces>, MakeError>) -> LawFault {
    match made.map(|m| volume(&m.body)) {
        Err(MakeError::Refused(Refusal::Law(fault))) => fault,
        other => panic!("{other:?}"),
    }
}

/// A line lying in the plane of a disc far beside it sweeps nothing. Moved to the disc's centre
/// its ends round to `1.1000000000000227` by `1.1`, which seems to leave the plane: the line as
/// given decides, whichever way it runs.
#[test]
fn a_line_in_a_far_discs_plane_is_refused_as_given() {
    let at = Point3::new(-1024.0, 0.0, 0.0);
    let plane = Frame::new(at, Vec3::new(1.0, -1.0, 0.0), Vec3::Z).unwrap();
    for end in [1.1, -1.1] {
        let made = swept(&plane, &[Point3::ORIGIN, Point3::new(end, end, 0.0)]);
        assert_eq!(fault(made), LawFault::InPathPlane, "{end}");
    }
}

/// Two lines that join into one within the resolution, the first in the disc's plane: the
/// joined line leaves the plane and the first does not, so the first decides.
#[test]
fn a_run_whose_first_line_lies_in_the_discs_plane_is_refused() {
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let run = [
        Point3::ORIGIN,
        Point3::new(500.0, 0.0, 0.0),
        Point3::new(1000.0, 0.0, 4e-6),
    ];
    let stop = scx_make::Stop::At(0.0);
    assert_eq!(fault(swept(&plane, &run)), LawFault::Crossing { stop });
}

/// A line given in two halves: one wall, named once for each half.
#[test]
fn a_leaning_circle_along_a_split_line_names_its_wall_for_each_piece() {
    let halves = [0.0, 10.0, 20.0].map(|x| Point3::new(x, 0.0, 0.0));
    let made = swept(&leaning(30.0, Point3::ORIGIN), &halves).unwrap();
    let want = 20.0 * PI * fmath::cos(30.0_f64.to_radians());
    let got = volume(&made.body);
    assert!((got - want).abs() < 1e-6 * want, "{got}, not {want}");
    assert_eq!(made.body.faces().len(), 3);
    let walls = &made.faces.walls;
    assert_eq!(walls.len(), 2, "{walls:?}");
    assert_eq!(walls[0], walls[1]);
    assert!(matches!(walls[0][0][0], Wall::Face(_)), "{walls:?}");
}
