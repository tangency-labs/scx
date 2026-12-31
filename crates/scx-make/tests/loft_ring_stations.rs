// Written for solidcorex. Apache-2.0.
//! Row `PF5847` (diagnosis of PF5846 gap 4, "loft makes an edge ring at every section"): 28
//! circles of radius 1 square to a quarter arc of radius 20 (the rotation-minimising frame of a
//! planar arc: x radial, y the arc's axis), lofted. A skin through matched sections is one wall
//! per profile curve and is cut only at a crease along the sections (`loft/build.rs`,
//! `cuts`, a split of the U parameter, which makes an edge running lengthwise); a ring at a
//! station is a split of V. So the body of one circle swept is 1 wall and 2 caps: 3 faces, 3
//! edges (the lengthwise seam and the two end circles), 2 vertices.
//!
//! The cases are the sections' seams fixed in the frame, and rotated `7 k` degrees at section `k`
//! (circles built as `Segment::circle_seamed_at`), each counted by the real B-rep edges and their
//! direction (both ends in one section's plane: a ring; in two: lengthwise). The pin on the same
//! 28 sections (`loft_with_rails`, probe `sweep-diag-tests-1`, pin `6b3886e7c2`, every fix on)
//! gives, for both: 3 faces, 3 edges, 2 vertices, no ring at an inner section, one lengthwise
//! edge from section 0 to 27, volume 98.69604337. The torus (quarter, `2 pi^2 R r^2 / 4`) is a
//! convergence reference only: a loft interpolates its sections and nothing bounds it against
//! the continuous torus, so it is held to 1e-6 and not offered as a bound.
//!
//! The intentional C0 station is `Loft::with_corners`: the one case where a ring is asked for.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

const SECTIONS: usize = 28;
const RADIUS: f64 = 20.0;

fn theta(k: usize) -> f64 {
    FRAC_PI_2 * k as f64 / (SECTIONS - 1) as f64
}

/// Section `k`: the unit circle in the plane square to the arc at angle `theta(k)`, its seam at
/// `seam_degrees * k` from the frame's x (radial).
fn section(k: usize, seam_degrees: f64) -> Section {
    let (c, s) = (fmath::cos(theta(k)), fmath::sin(theta(k)));
    let frame = Frame::new(
        Point3::new(RADIUS * c, RADIUS * s, 0.0),
        Vec3::new(s, -c, 0.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let a = (seam_degrees * k as f64).to_radians();
    let circle = Segment::circle_seamed_at(
        Point2::new(0.0, 0.0),
        1.0,
        Point2::new(fmath::cos(a), fmath::sin(a)),
        Sense::Forward,
    )
    .unwrap();
    Section::new(frame, vec![circle])
}

/// The section a point of the body lies in (its polar angle about the arc's axis), if any.
fn station(p: Point3) -> Option<usize> {
    let a = fmath::atan2(p.y, p.x);
    (0..SECTIONS).find(|&k| (a - theta(k)).abs() < 1e-6)
}

/// The body's edges by direction.
#[derive(Debug, PartialEq)]
struct Edges {
    /// Rings in the first or last section.
    end_rings: usize,
    /// Rings in an inner section, by section.
    inner_rings: Vec<usize>,
    /// Lengthwise edges, by the sections of their ends.
    lengthwise: Vec<(usize, usize)>,
    /// Edges with an end in no section.
    other: usize,
}

fn edges(b: &Brep) -> Edges {
    let mut out = Edges {
        end_rings: 0,
        inner_rings: Vec::new(),
        lengthwise: Vec::new(),
        other: 0,
    };
    for e in b.edges() {
        match (station(e.start().point()), station(e.end().point())) {
            (Some(i), Some(j)) if i == j && (i == 0 || i == SECTIONS - 1) => out.end_rings += 1,
            (Some(i), Some(j)) if i == j => out.inner_rings.push(i),
            (Some(i), Some(j)) => out.lengthwise.push((i.min(j), i.max(j))),
            _ => out.other += 1,
        }
    }
    out.inner_rings.sort_unstable();
    out.lengthwise.sort_unstable();
    out
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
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

fn made(seam_degrees: f64, how: &Loft) -> Brep {
    let doc = scx_brep::Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let sections: Vec<Section> = (0..SECTIONS).map(|k| section(k, seam_degrees)).collect();
    loft(&sections, how, &mut cx).unwrap().body
}

fn torus() -> f64 {
    2.0 * PI * PI * RADIUS / 4.0
}

/// Fixed seams and seams rotated 7 degrees a section: one wall, two caps, the seam running
/// from the first section to the last, no ring at an inner section (the pin's answer).
#[test]
fn matched_circles_make_one_wall_with_no_ring_at_a_station() {
    for (what, seam) in [("fixed seams", 0.0), ("seams rotated 7 deg", 7.0)] {
        let b = made(seam, &Loft::new(LoftRules::as_saved()));
        let got = edges(&b);
        let want = Edges {
            end_rings: 2,
            inner_rings: Vec::new(),
            lengthwise: vec![(0, SECTIONS - 1)],
            other: 0,
        };
        assert_eq!(
            (b.faces().len(), b.edges().len(), b.vertices().len()),
            (3, 3, 2),
            "{what}: faces, edges, vertices; edges {got:?}"
        );
        assert_eq!(got, want, "{what}");
        let v = volume(&b);
        assert!(
            (v - torus()).abs() <= 1e-6 * torus(),
            "{what}: volume {v} against the torus {} (a convergence reference)",
            torus()
        );
    }
}

/// An intentional C0 station (`Loft::with_corners`) is a ring where it is asked for: the wall
/// is two faces, cut at the station by one circle edge, and the seam is two edges.
#[test]
fn a_requested_corner_makes_one_ring_at_its_station() {
    for (what, seam) in [("fixed seams", 0.0), ("seams rotated 7 deg", 7.0)] {
        let b = made(
            seam,
            &Loft::new(LoftRules::as_saved()).with_corners(vec![13]),
        );
        let got = edges(&b);
        assert_eq!(b.faces().len(), 4, "{what}: faces; edges {got:?}");
        assert_eq!(got.end_rings, 2, "{what}: {got:?}");
        assert_eq!(got.inner_rings, vec![13], "{what}: {got:?}");
        assert_eq!(got.lengthwise, vec![(0, 13), (13, SECTIONS - 1)], "{what}");
        assert_eq!(got.other, 0, "{what}: {got:?}");
        let v = volume(&b);
        assert!(
            (v - torus()).abs() <= 1e-6 * torus(),
            "{what}: volume {v} against the torus {} (a convergence reference)",
            torus()
        );
    }
}
