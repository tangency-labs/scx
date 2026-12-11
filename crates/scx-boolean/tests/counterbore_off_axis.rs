// Written for solidcorex. Apache-2.0.
//! A counterbore over its pilot hole, its bore off the hole's axis by as much as it is wider
//! (PF2749). Everything is judged against closed forms; nothing is read from the pin.
//!
//! A 2.5 thick plate with a radius 1.5 pilot hole, less a ring (radius 3 out, `1.5 + o` in,
//! 1 deep from the top) whose inner wall is `o` off the hole's axis: the two walls are
//! internally tangent along one line, and the crescent of plate between them is `o (1 +
//! cos theta)` thick, from nothing on the line to `2 o`. On main two causes gave defects:
//!
//! - the closed form took the two walls for one surface all round once the bore was snapped
//!   onto the hole's axis, even where they stood up to `2 o` (past the 1e-5 tolerance) apart,
//!   and the build was left with an edge of one face: `Defect(Build)` at seam angles 0 and 45
//!   from `o = 6e-6`. A snapped pair is now one surface only where the meridians stay one
//!   within the tolerance less the snap's move (`scx_ssi` coaxial);
//! - a window of the bore's bottom rim from the tangent point round to the bore's seam vertex
//!   was proved within the coincidence plus that vertex's gap of the hole, though the vertex
//!   is the operand's own and records no gap: the window round the far side (1.2e-5 off) was
//!   read as lying on the hole and the loop writer refused it, `Defect(Loops)` at 60, 75, 285
//!   and 300 at `o = 6e-6`. The window is now held to the gap its ends' vertices record.
//!
//! Every case now builds, its contract held with the tangent line an edge of four fins in
//! radial order (`BO31b`) and its volume the plate's less the ring's plus the crescent's (or,
//! where the crescent is thinner than the resolution everywhere, opened with its thickness
//! recorded as a raised accuracy: PF2784), or is refused with a typed cause: `ThinnerThanResolution` where the crescent is within the
//! zone (PF506), `NonManifold` where the tangent line cannot be kept as a slit. Never a
//! defect.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// A frame at `c` along z, its x axis (a cylinder's seam) turned `psi` degrees about z.
fn turned(c: [f64; 3], psi: f64) -> Frame {
    let (sin, cos) = psi.to_radians().sin_cos();
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap()
}

fn cyl(c: [f64; 3], r: f64, h: f64, psi: f64) -> Brep {
    cylinder(
        &turned(c, psi),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default())).map(|d| d.body)
}

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// The plate with its pilot hole, seam at angle 0.
fn plate() -> Brep {
    let slab = block(
        &turned([-10.0, -10.0, 0.0], 0.0),
        [20.0, 20.0, 2.5].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    run(
        &slab,
        &cyl([0.0, 0.0, -1.0], 1.5, 5.0, 0.0),
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// The ring, its seams turned `psi` degrees, its bore `o` off axis and `o` wider.
fn ring(o: f64, psi: f64) -> Brep {
    run(
        &cyl([0.0, 0.0, 1.5], 3.0, 2.0, psi),
        &cyl([o, 0.0, 1.0], 1.5 + o, 3.0, psi),
        BooleanOp::Subtract,
    )
    .unwrap()
}

/// The case judged: built, its contract held under radial contacts and its volume the
/// plate's less the ring's plus the crescent's (and, where `full`, the full check clean); or
/// refused with a typed cause. Anything else is pushed to `wrong`.
fn judged(plate: &Brep, whole: f64, o: f64, psi: f64, full: bool, wrong: &mut Vec<String>) -> bool {
    // The ring's material within the plate on axis, 1 deep, radius 3 less 1.5, less the
    // crescent kept between the walls, 1 high.
    let want = PI * (9.0 - 2.25) - PI * ((1.5 + o) * (1.5 + o) - 2.25);
    match boolean(
        plate,
        &ring(o, psi),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    ) {
        Ok(done) => {
            // A crescent thinner than the resolution everywhere (`2 o` under the zone) may
            // be opened (Brett's sub-resolution ruling, PF2784): the ring's whole material
            // lost, the move recorded as an accuracy of at least the crescent's thickness.
            let opened = done
                .report
                .raised
                .iter()
                .any(|r| r.after.length().mm() >= 2.0 * o * (1.0 - 1e-6));
            let want = if opened { PI * (9.0 - 2.25) } else { want };
            let body = done.body;
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            if let Err(e) = scx_check::contract(&body, &mut cx, Contacts::Radial) {
                wrong.push(format!("{o} {psi}: contract {e:?}"));
            }
            if full {
                let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                if !found.is_clean() {
                    wrong.push(format!("{o} {psi}: {:?} {:?}", found.list, found.undecided));
                }
            }
            let lost = whole - volume(&body);
            if (lost - want).abs() > 1e-9 * want {
                wrong.push(format!("{o} {psi}: lost {lost} against {want}"));
            }
            true
        }
        Err(
            BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
            | BooleanError::Unsupported(BooleanUnsupported::NonManifold { .. }),
        ) => false,
        Err(e) => {
            wrong.push(format!("{o} {psi}: {e:?}"));
            false
        }
    }
}

/// The bore 1e-6 to 2e-5 off axis and as much wider, its seams turned 0 to 345 degrees in
/// steps of 15: built clean (the full check too) or refused, never a defect. On main
/// `Defect(Build)` at 0 and 45 from 6e-6, and `Defect(Loops)` at 60, 75, 285 and 300 at
/// 6e-6 (a window round the rim's far side read as lying on the hole).
#[test]
fn a_counterbore_tangent_inside_its_pilot_hole_builds_clean_or_is_refused() {
    let plate = plate();
    let whole = volume(&plate);
    let mut wrong = Vec::new();
    for o in [1e-6, 2e-6, 4e-6, 5e-6, 6e-6, 8e-6, 1e-5, 1.5e-5, 2e-5] {
        for step in 0..24 {
            judged(&plate, whole, o, 15.0 * f64::from(step), true, &mut wrong);
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A bore well wide of the zone builds all round, the tangent line an edge of four fins
/// (`BO31b`). The full check is not asked: it leaves the hole's wall and the counterbore's
/// floor, which meet only at the line's foot, undecided (`FacesCross`, its search exhausted,
/// about 30 s a case).
#[test]
fn a_counterbore_tangent_inside_its_pilot_hole_wide_of_the_zone_builds() {
    let plate = plate();
    let whole = volume(&plate);
    let mut wrong = Vec::new();
    for o in [1e-4, 1e-3] {
        for step in 0..8 {
            let psi = 45.0 * f64::from(step);
            if !judged(&plate, whole, o, psi, false, &mut wrong) {
                wrong.push(format!("{o} {psi}: refused"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
