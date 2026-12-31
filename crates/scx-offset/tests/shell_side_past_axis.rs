// Written for solidcorex. Apache-2.0.
//! Row PF12326: a revolved side moved in so far that its offset passes the axis near its rims,
//! where the cavity does not reach. The cavity's side is cut where the offset crosses the axis; it
//! was then grown back to the old face's box, through the axis, and kept that crossing inside its
//! net (the full check's `InternalPole`), at the right volume. The volumes here are closed forms.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

/// The barrel's side: an arc of this radius, its centre `PAST` past the axis at mid height.
const RADIUS: f64 = 20.0;
const PAST: f64 = 10.0;
const HIGH: f64 = 20.0;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The barrel standing at `at` on the z axis's direction, its seam at `seam` degrees.
fn barrel(at: Point3, seam: f64) -> Brep {
    let p = Point2::new;
    let end = (RADIUS * RADIUS - 0.25 * HIGH * HIGH).sqrt() - PAST;
    let profile = vec![
        Segment::line(p(0.0, 0.0), p(end, 0.0)),
        Segment::arc(
            p(-PAST, 0.5 * HIGH),
            p(end, 0.0),
            p(end, HIGH),
            Sense::Forward,
        ),
        Segment::line(p(end, HIGH), p(0.0, HIGH)),
        Segment::line(p(0.0, HIGH), p(0.0, 0.0)),
    ];
    let turn = seam.to_radians();
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let frame = Frame::new(at, x.cross(Vec3::new(0.0, 0.0, 1.0)), x).unwrap();
    run(Proofs::Prove, |cx| {
        let region = Region::new(profile, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &frame, Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// What the side moved in by `wall` holds within `h` of mid height, `pi ∫ (sqrt(r^2 - z^2) -
/// PAST)^2 dz`, no farther than where it meets the axis.
fn within(wall: f64, h: f64) -> f64 {
    let r = RADIUS - wall;
    let h = h.min((r * r - PAST * PAST).sqrt());
    let arc = h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r);
    2.0 * PI * ((r * r + PAST * PAST) * h - h * h * h / 3.0 - PAST * arc)
}

/// The barrel's flat ends, the lower one first, and its side.
fn faces(b: &Brep) -> ([FaceId; 2], FaceId) {
    let (flat, side): (Vec<_>, Vec<_>) = b
        .faces()
        .partition(|f| matches!(f.surface(), Surface::Plane(_)));
    let mut ends: Vec<(f64, FaceId)> = flat
        .iter()
        .map(|f| {
            let e = b.edges().find(|e| e.fins().any(|x| x.face == f.id()));
            (e.unwrap().start().point().z, f.id())
        })
        .collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    ([ends[0].1, ends[1].1], side[0].id())
}

#[track_caller]
fn holds(b: &Brep, faces: usize, want: f64, tol: f64, at: &str) {
    let found = run(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{at}: {found:?}");
    assert_eq!(b.faces().len(), faces, "{at}");
    let made = volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((made - want).abs() <= tol, "{at}: {made} for {want}");
}

/// The side's offset passes the axis at the old rims from a wall of 8.453 on. The cavity ends at
/// the moved flats, clear of that, up to where the two meet, and then on the axis.
#[test]
fn a_side_past_the_axis_at_its_rims_leaves_no_crossing_in_the_cavity() {
    let half = 0.5 * HIGH;
    let whole = within(0.0, half);
    assert!((within(9.0, 1.0) - (whole - 5_273.167_560_241)).abs() < 1e-6);
    for seam in [0.0, 35.128_042, 90.0, 180.0] {
        let b = barrel(Point3::ORIGIN, seam);
        let (ends, _) = faces(&b);
        // every wall with one seam, one wall with the others
        let walls: &[f64] = if seam == 0.0 {
            &[8.0, 8.4, 8.5, 9.0, 9.5]
        } else {
            &[9.0]
        };
        for &wall in walls {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let at = format!("wall {wall}, seam {seam}, {proofs:?}");
                let make = |open: &[FaceId]| {
                    run(proofs, |cx| {
                        shell(&b, open, Length::from_mm(-wall), Join::Extend, cx)
                    })
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                    .body
                };
                // far over what the fit of the meridian leaves (1e-10 of the volume)
                let tol = 1e-8 * whole;
                let closed = whole - within(wall, half - wall);
                holds(&make(&[]), 6, closed, tol, &at);
                // the side meets the axis short of the floor, so a floor picked to open is covered
                // and keeps its whole wall (PF11994)
                assert!((RADIUS - wall) * (RADIUS - wall) < PAST * PAST + half * half);
                holds(&make(&ends[..1]), 6, closed, tol, &format!("{at}, open"));
            }
        }
    }
}

/// The same side and flats moved in as faces: the core that is left is the shell's cavity. Far out
/// the pole the side ends in is one point only to a rounding, and the side it faces is not read there.
#[test]
fn the_faces_moved_in_past_the_axis_leave_the_core() {
    let far = Point3::new(1e5, 7e4, -3e4);
    for (at, seam) in [(Point3::ORIGIN, 0.0), (far, 0.0), (far, 90.0)] {
        let b = barrel(at, seam);
        let (ends, side) = faces(&b);
        for wall in [8.4, 8.5, 9.5] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let asks = [ends[0], ends[1], side].map(|f| (f, Length::from_mm(-wall)));
                let core = run(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx))
                    .unwrap_or_else(|e| panic!("{wall}: {e:?}"))
                    .body;
                let want = within(wall, 0.5 * HIGH - wall);
                holds(&core, 3, want, 1e-3, &format!("core {wall} at {at:?}"));
            }
        }
    }
}
