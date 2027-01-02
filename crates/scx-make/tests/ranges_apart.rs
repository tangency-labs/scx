// Written for solidcorex. Apache-2.0.
//! Two enclosures of one volume with no common part are an error, not a range the wrong way
//! round. The body has a very thin band of a ball, a face in one loop: where that face is read
//! as the whole ball, the closed forms and the cells enclose two volumes.
//!
//! **Truth.** The volumes in closed form: a cylinder and a zone of a ball, and a bar under a
//! hollow band. The widths are so narrow that both enclosures are made. The test asks only that
//! no answer is wrong, so a face read right, which gives the volume, passes too.

#![allow(clippy::unwrap_used, clippy::panic)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_mass::{MassDefect, MassError, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The outline through `pts`, closed on the axis, its third side an arc about the height `mid`.
fn turned(pts: [(f64, f64); 5], mid: f64, sense: Sense) -> Brep {
    let doc = Document::default();
    let [a, b, c, d, e] = pts.map(|(x, y)| Point2::new(x, y));
    let outline = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::arc(Point2::new(0.0, mid), c, d, sense),
        Segment::line(d, e),
        Segment::line(e, a),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    // The profile's second axis along `z`.
    let place = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(&region, &place, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The enclosure of `b` holds `want`, or is the error that the two enclosures it is made of
/// contradict each other.
fn no_wrong_answer(b: &Brep, want: f64, what: &str) {
    let slack = 1e-9 * want;
    for width in [1e-6, 1e-9] {
        match enclose_volume(b, width * want, &mut Budget::unlimited(), &Stop::new()) {
            Ok(e) => assert!(
                e.lo - slack <= want && want <= e.hi + slack,
                "{what}, width {width}: [{}, {}] does not hold {want}",
                e.lo,
                e.hi
            ),
            Err(e) => assert!(
                matches!(e, MassError::Defect(MassDefect::RangesApart)),
                "{what}, width {width}: {e}"
            ),
        }
    }
}

#[test]
fn a_bar_with_a_thin_ball_band_gets_its_volume_or_an_error() {
    for (r, step) in [(100.0_f64, 1e-7), (100.0, 4e-7), (1e3, 1e-7), (100.0, 1e-6)] {
        let (z1, z2) = (0.3 * r, (0.3 + step) * r);
        let (r1, r2) = ((r * r - z1 * z1).sqrt(), (r * r - z2 * z2).sqrt());
        let pts = [(0.0, -r), (r1, -r), (r1, z1), (r2, z2), (0.0, z2)];
        let b = turned(pts, 0.0, Sense::Forward);
        let zone = |z: f64| PI * (r * r * z - z * z * z / 3.0);
        let want = PI * r1 * r1 * (z1 + r) + zone(z2) - zone(z1);
        no_wrong_answer(&b, want, &format!("R {r} step {step}"));
    }
}

#[test]
fn a_bar_with_a_thin_hollow_ball_band_gets_its_volume_or_an_error() {
    for (r, rim, step) in [
        (100.0_f64, 10.0_f64, 4e-7),
        (100.0, 50.0, 1e-7),
        (1e3, 10.0, 1e-7),
        (100.0, 10.0, 1e-5),
    ] {
        let (r1, r2) = (rim, rim - r * step);
        let low = |x: f64| rim + r - (r * r - x * x).sqrt();
        let (z1, z2) = (low(r1), low(r2));
        let pts = [(0.0, 0.0), (r1, 0.0), (r1, z1), (r2, z2), (0.0, z2)];
        let b = turned(pts, rim + r, Sense::Reversed);
        // The band is flat to `step^2`, so the ring under it is its mean height.
        let want = PI * (r2 * r2 * z2 + (r1 * r1 - r2 * r2) * 0.5 * (z1 + z2));
        no_wrong_answer(&b, want, &format!("R {r} rim {rim} step {step}"));
    }
}
