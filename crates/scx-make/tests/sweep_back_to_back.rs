// Written for solidcorex. Apache-2.0.
//! A plain sweep whose path comes back onto the plane it left (the pin's #25022, #24777): a
//! triangle at the top outer corner of a strip, swept along the strip's outer curve of two half
//! circles, comes back onto its plane 0.22 nearer the axis, heading the way it set out. With a
//! leg of 0.3 the two caps share a triangle; swept in one piece both caps covered it, two faces
//! bounding nothing. Judged against the pin test's closed forms (Pappus).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, Span, SweepFaces, prism, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The triangle with legs `leg` (along the start plane's -x) and 0.7, swept round the strip's
/// outer curve at z = 12, each half circle as `arcs` equal arcs.
fn corner_swept_round_the_strip(
    arcs: u32,
    leg: f64,
) -> Result<(Brep, SweepFaces), scx_make::MakeError> {
    let d = doc();
    let tri = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(-leg, 0.0)),
            Segment::line(p(-leg, 0.0), p(0.0, 0.7)),
            Segment::line(p(0.0, 0.7), p(0.0, 0.0)),
        ],
        vec![],
        d.resolution(),
    )
    .unwrap();
    // the plane x = 0 at the path's start, heading -x; its x axis +y and y axis -z
    let plane = Frame::new(
        Point3::new(0.0, 1.25, 12.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let z: UnitVec3 = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let turn = PI / f64::from(arcs);
    let mut pieces = Vec::new();
    for (from, c) in [
        (Point3::new(0.0, 1.25, 12.0), Point3::new(0.0, 0.0, 12.0)),
        (Point3::new(0.0, -1.25, 12.0), Point3::new(0.0, -0.11, 12.0)),
    ] {
        for i in 0..arcs {
            let (s, co) = scx_num::fmath::sin_cos(turn * f64::from(i));
            let r = from - c;
            let start = c + Vec3::new(r.x * co - r.y * s, r.x * s + r.y * co, 0.0);
            pieces.push(Piece::Arc {
                centre: c,
                axis: z,
                start,
                angle: turn,
            });
        }
    }
    let path = Path::new(&pieces, d.resolution()).unwrap();
    sweep(
        &tri,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&d),
    )
    .map(|m| (m.body, m.faces))
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

fn sound(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

#[test]
fn a_sweep_ending_back_to_back_on_its_start_bounds_one_solid() {
    // Pappus about each arc's centre: the triangle's area times half a turn at its centroid,
    // a third of the short leg in from the path.
    let section = 0.5 * 0.3 * 0.7;
    let volume = PI * section * ((1.25 - 0.1) + (1.14 - 0.1));
    let slant = (0.3f64 * 0.3 + 0.7 * 0.7).sqrt();
    let walls =
        |r: f64| PI * (0.5 * (r * r - (r - 0.3) * (r - 0.3)) + r * 0.7 + (r - 0.15) * slant);
    // the caps share what of the start triangle lies within 0.3 - 0.22 of its inner corner
    let shared = 0.5 * 0.08 * (0.08 * 0.7 / 0.3);
    let area = walls(1.25) + walls(1.14) + 2.0 * (section - shared);
    for arcs in [1, 2] {
        let (b, faces) = corner_swept_round_the_strip(arcs, 0.3).unwrap();
        sound(&b);
        let m = measure(&b);
        close(m.volume, volume, "volume");
        close(m.area, area, "area");
        // what is left of each cap is named, a plane face; every wall is named
        for cap in [&faces.start, &faces.end] {
            assert!(
                !cap.is_empty(),
                "each cap keeps the area the other does not cover"
            );
            for &f in cap {
                assert!(
                    matches!(b.face(f).unwrap().surface(), Surface::Plane(_)),
                    "{arcs}"
                );
            }
        }
        assert_eq!(faces.walls.len(), 2 * arcs as usize);
    }
}

#[test]
fn a_sweep_whose_ends_lie_apart_in_one_plane_is_swept_in_one_piece() {
    // The triangle 0.2 across: the ends lie in one plane 0.02 apart and share nothing, so
    // nothing is joined: six walls and two caps.
    let (b, _) = corner_swept_round_the_strip(1, 0.2).unwrap();
    assert_eq!(b.faces().len(), 8);
    sound(&b);
    close(
        measure(&b).volume,
        PI * (0.5 * 0.2 * 0.7) * ((1.25 - 0.2 / 3.0) + (1.14 - 0.2 / 3.0)),
        "volume",
    );
}

/// The strip 0.17 wide between two curves of two half circles each (radius 1.25 about the
/// origin then 1.14 about (0, -0.11) outside, 1.08 and 0.97 inside), from z = -12 to 12.
fn spiral_strip() -> Brep {
    let d = doc();
    let outer = vec![
        Segment::arc(p(0.0, 0.0), p(0.0, 1.25), p(0.0, -1.25), Sense::Forward),
        Segment::arc(p(0.0, -0.11), p(0.0, -1.25), p(0.0, 1.03), Sense::Forward),
        Segment::line(p(0.0, 1.03), p(0.0, 0.86)),
        Segment::arc(p(0.0, -0.11), p(0.0, 0.86), p(0.0, -1.08), Sense::Reversed),
        Segment::arc(p(0.0, 0.0), p(0.0, -1.08), p(0.0, 1.08), Sense::Reversed),
        Segment::line(p(0.0, 1.08), p(0.0, 1.25)),
    ];
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-12.0), Length::from_mm(12.0));
    prism(&[region], &frame, span, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

#[test]
fn a_cut_swept_back_onto_its_start_cuts_the_whole_curve() {
    // #24777: in the pin the cut failed in the boolean, which found two edges of the tool on
    // the strip's edge from (0, 1.03, 12) to (0, 0.95, 12), one of each cap. Round each arc of
    // outer radius r the cut takes what of the triangle lies in the strip's 0.17.
    let whole = 24.0 * FRAC_PI_2 * ((1.25 * 1.25 - 1.08 * 1.08) + (1.14 * 1.14 - 0.97 * 0.97));
    let taken = |r: f64| {
        let (a, c) = (r - 0.17, r - 0.3);
        PI * 0.7 / 0.3 * ((r * r * r - a * a * a) / 3.0 - c * (r * r - a * a) / 2.0)
    };
    let want = whole - taken(1.25) - taken(1.14);
    assert!(
        (want - 27.854_492_662).abs() < 1e-8,
        "the closed form of the issue: {want}"
    );
    let strip = spiral_strip();
    let d = doc();
    for arcs in [1, 2] {
        let (tool, _) = corner_swept_round_the_strip(arcs, 0.3).unwrap();
        let cut = boolean(
            &strip,
            &tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&d),
        )
        .unwrap();
        sound(&cut.body);
        close(
            measure(&cut.body).volume,
            want,
            "the strip less the swept corner",
        );
    }
}
