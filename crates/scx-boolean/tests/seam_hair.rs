// Written for solidcorex. Apache-2.0.
//! Seams a hair apart (area classify slice 1): the pin's cases for a point on the seam of a
//! face that closes on itself (WR-537, pin `point_class::one_point` and
//! `periodic_trim_witness`), for a cut that ends beside another face's seam (#24933, pin
//! `CurveClassification::seam_ends_at_neighbor`) and for a thin face beside a seam (#24637,
//! pin `CurveClassification::has_near_misses`).
//!
//! - **WR-537** (pin tests `wr_537_pin_a_hair_off_a_seam.rs`, `fork_577f7be_hair_off_pin_seam.rs`):
//!   a 40 x 40 x 10 plate less an r 3 hole, intersected with a pin of the hole's radius. On the
//!   hole's axis the intersection is empty. A micrometre off, with both seams at one angle (the
//!   seams 1e-6 apart), the two share a crescent at most 1e-6 thick, thinner than the
//!   resolution: gone (Brett 12-12, PF3173), so the intersection is empty as the pin answers,
//!   named by a removal warning and recorded over the crescent's closed form.
//! - **#24933** (pin `solidcore-ops` test `a_tilted_extrusion_cuts_the_tube_just_off_its_seam`):
//!   a tube (r 6 to 12, 9 long along x) less a tilted r 2.5 extrusion cut close to the tube's
//!   seam, over offsets of 0 to 30 micrometres and two seam angles of the cutter. The pin's
//!   closed form (each axial interval through the radial wall, clipped where the cutter starts
//!   inside the wall, integrated over the cutter's disk) is 2932.707733 mm^3 throughout. The
//!   offset of exactly the reach builds since PF1109 (below).
//! - **#24637** (pin test `a_thin_face_beside_a_spheres_seam_reports_a_near_miss`): a ball less a
//!   box whose face leaves the ball's seam by 15 nm, against an independent closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude, sphere};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b`, its contract checked unless it is empty: the body, or why there is none.
fn op(a: &Brep, b: &Brep, o: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    op_done(a, b, o, doc).map(|d| d.body)
}

/// As [`op`], with the report.
fn op_done(a: &Brep, b: &Brep, o: BooleanOp, doc: Document) -> Result<Done<NoItems>, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, o, &mut cx)?;
    if done.body.faces().count() > 0 {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{o:?}: contract {e:?}"));
    }
    Ok(done)
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The plate with its r 3 hole, intersected with a pin of the hole's radius `off` along x
/// from the hole's axis, the pin's seam at the hole's.
fn plate_and_pin(off: f64) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let plate = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(40.0), mm(40.0), mm(10.0)],
        &doc,
    )
    .unwrap()
    .body;
    let hole = cylinder(
        &frame([20.0, 20.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    let holed = op(&plate, &hole, BooleanOp::Subtract, doc)?;
    let pin = cylinder(
        &frame([20.0 + off, 20.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        mm(20.0),
        &doc,
    )
    .unwrap()
    .body;
    op_done(&holed, &pin, BooleanOp::Intersect, doc)
}

#[test]
fn a_pin_on_its_holes_axis_shares_nothing_with_the_plate() {
    let b = plate_and_pin(0.0).unwrap();
    assert_eq!(b.body.faces().count(), 0);
    assert_eq!(crate::x::removed_named(&b), 0);
}

/// A micrometre off, the plate and the pin share a crescent at most 1e-6 thick, under the
/// resolution: gone (PF3173), the intersection empty as the pin answers, named, and recorded
/// with a bound no less than the crescent's `10 x 2 r |off|` (over-read by `off³ / r`).
#[test]
fn a_pin_a_hair_off_its_holes_seam_is_a_crescent_thinner_than_the_resolution() {
    for off in [1e-6_f64, -1e-6] {
        let got = plate_and_pin(off).unwrap_or_else(|e| panic!("off {off}: {e:?}"));
        crate::x::gone(&got, 10.0 * 2.0 * 3.0 * off.abs(), &format!("off {off}"));
    }
}

/// The pin's closed-form volume of the cut tube (#24933).
const CUT_TUBE: f64 = 2_932.707_732_997;

/// The tube r 6 to 12 about the x axis from x = -4 to 5, its seam on +y.
fn tube(doc: Document) -> Brep {
    let o = Point2::new(0.0, 0.0);
    let region = Region::new(
        vec![Segment::circle(o, 12.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 6.0, Sense::Reversed)]],
        doc.resolution(),
    )
    .unwrap();
    extrude(
        &region,
        &frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Span::new(mm(0.0), mm(9.0)),
        &doc,
    )
    .unwrap()
    .body
}

/// The tilted r 2.5 cutter, 8 long, `offset` along z, its seam `seam` radians from its
/// reference direction about its axis.
fn cutter(offset: f64, seam: f64, doc: Document) -> Brep {
    let length = (0.984_808_f64 * 0.984_808 + 0.173_648_f64 * 0.173_648).sqrt();
    let (s, c) = (0.173_648 / length, 0.984_808 / length);
    let axis = Vec3::new(s, c, 0.0);
    let reference = Vec3::new(c, -s, 0.0);
    let x = reference * fmath::cos(seam) + axis.cross(reference) * fmath::sin(seam);
    let centre = [0.910_402 - 1.939_873 * c, 5.163_145 + 1.939_873 * s, offset];
    cylinder(
        &frame(centre, [axis.x, axis.y, axis.z], [x.x, x.y, x.z]),
        mm(2.5),
        mm(8.0),
        &doc,
    )
    .unwrap()
    .body
}

/// The cut tube at `(offset, seam)`, or what is wrong with it.
fn cut_tube(offset: f64, seam: f64) -> Result<(), String> {
    let doc = Document::default();
    match op(
        &tube(doc),
        &cutter(offset, seam, doc),
        BooleanOp::Subtract,
        doc,
    ) {
        Ok(b) => {
            let v = volume(&b);
            if solids(&b) != 1 || (v - CUT_TUBE).abs() > 1e-6 {
                return Err(format!(
                    "offset {offset}, seam {seam}: {} solids, volume {v}",
                    solids(&b)
                ));
            }
            Ok(())
        }
        Err(e) => Err(format!("offset {offset}, seam {seam}: {e:?}")),
    }
}

#[test]
fn a_tilted_cut_just_off_a_tubes_seam_gives_the_closed_form_solid() {
    let failures: Vec<String> = [
        (0.0, 0.0),
        (5e-6, 0.0),
        (20e-6, 0.0),
        (30e-6, 0.0),
        (12e-6, 0.0),
        (15e-6, 0.0),
        (-12e-6, 0.0),
        (-15e-6, 0.0),
        (12e-6, 0.6131),
        (15e-6, 0.6131),
        (20e-6, 0.6131),
    ]
    .into_iter()
    .filter_map(|(offset, seam)| cut_tube(offset, seam).err())
    .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// PF1109: the pin's offset 1e-5 (and its mirror), where the cutter's seam ruling and the
/// tube's two seam lines are skew at exactly the coincidence reach. On the outer wall the two
/// contacts merge into one point; on the inner wall they stay two points 1.00000000004e-5
/// apart, and the section piece between them (1e-5 long, across the seam) is judged to run
/// along the tube's seam edge and dropped, so two components meet: `Defect(Seeds)`. The same
/// piece is a section at 1.001e-5 and 9.99e-6, where the cut is exact. Built since the piece
/// joining two points farther apart than the reach is a curve (`faceface::sections`, PF1109).
#[test]
fn a_tilted_cut_with_its_seam_the_reach_off_a_tubes_seam_gives_the_closed_form_solid() {
    let failures: Vec<String> = [(10e-6, 0.0), (-10e-6, 0.0)]
        .into_iter()
        .filter_map(|(offset, seam)| cut_tube(offset, seam).err())
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The volume of the unit ball about the origin less the 4 x 2 x 1 box of #24637, turned by
/// `tilt` about the x axis through `(0, 0, -1/2)`: in the box's own frame the ball's centre is
/// `(0, sin(tilt) / 2, (cos(tilt) - 1) / 2)`, and the box takes the ball's part with
/// `y <= 0` and `-1/2 <= z <= 1/2` (its other faces lie outside the ball). Each section
/// `z` is a disk of radius `rho` cut by a chord `cy` from its centre, of area
/// `rho^2 acos(cy / rho) - cy sqrt(rho^2 - cy^2)`; Simpson's rule over `z` on a smooth
/// integrand, far below the test's tolerance.
fn ball_less_tilted_box(tilt: f64) -> f64 {
    let (cy, cz) = (0.5 * fmath::sin(tilt), 0.5 * (fmath::cos(tilt) - 1.0));
    let area = |z: f64| {
        let rho2 = 1.0 - (z - cz) * (z - cz);
        let rho = rho2.sqrt();
        rho2 * fmath::acos(cy / rho) - cy * (rho2 - cy * cy).sqrt()
    };
    let n = 20_000;
    let h = 1.0 / f64::from(n);
    let mut sum = area(-0.5) + area(0.5);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * area(-0.5 + f64::from(i) * h);
    }
    4.0 * core::f64::consts::PI / 3.0 - sum * h / 3.0
}

/// #24637 (pin test `a_thin_face_beside_a_spheres_seam_reports_a_near_miss`): a unit ball
/// less a box whose face runs from the ball's seam at `z = -1/2`, turned 1.5e-5 about the x
/// axis there, so it leaves the seam by about 15 nm over the box's height. The pin builds a
/// thin strip beside the seam and its own check fails the face ("Face Near missing Seam").
/// scx builds the closed-form solid with its contract holding.
#[test]
fn a_cut_leaving_a_balls_seam_by_a_hair_gives_the_closed_form_solid() {
    let tilt = 1.5e-5_f64;
    let doc = Document::default();
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(tilt);
    let corner = [-2.0, -2.0 * c, -0.5 - 2.0 * s];
    let cutter = block(
        &frame(corner, [0.0, -s, c], [1.0, 0.0, 0.0]),
        [mm(4.0), mm(2.0), mm(1.0)],
        &doc,
    )
    .unwrap()
    .body;
    let b = op(&ball, &cutter, BooleanOp::Subtract, doc).unwrap();
    let want = ball_less_tilted_box(tilt);
    let v = volume(&b);
    assert_eq!(solids(&b), 1);
    assert!((v - want).abs() < 1e-9, "volume {v} against {want}");
}

/// The volume a round notch of radius `r` takes out of a torus of ring radius `ring` and tube
/// radius `tube` (#25023): the notch's axis is parallel to the torus's and passes through its
/// outer equator, and it is cut from the equator's plane down, deeper than the tube. At the
/// distance `rho` from the torus's axis it covers the angle
/// `2 acos((rho^2 + b^2 - r^2) / (2 rho b))`, `b = ring + tube`, over the tube's half height
/// `sqrt(tube^2 - (rho - ring)^2)`. The midpoint rule in `t`, `rho = b - r (1 - cos t) / 2`,
/// which takes the square roots at both ends; it is unchanged at 2e5 and 2e6 points
/// (12.789677116915373 left of the torus).
fn notch_in_a_torus_equator(ring: f64, tube: f64, r: f64) -> f64 {
    let b = ring + tube;
    let n = 20_000;
    let mut v = 0.0;
    for i in 0..n {
        let t = (f64::from(i) + 0.5) * core::f64::consts::PI / f64::from(n);
        let rho = b - r * (1.0 - fmath::cos(t)) / 2.0;
        let cover = 2.0 * fmath::acos(((rho * rho + b * b - r * r) / (2.0 * rho * b)).min(1.0));
        let height = (tube * tube - (rho - ring) * (rho - ring)).max(0.0).sqrt();
        v += height * rho * cover * r * fmath::sin(t) / 2.0;
    }
    v * core::f64::consts::PI / f64::from(n)
}

/// #25023 (pin `solidcore-ops` test `a_notch_whose_wall_passes_a_torus_s_seam_within_the_tolerance_is_cut`):
/// a torus of radii 1.8 and 0.6 about -z (its seams the meridian in the xz plane on +x and the
/// outer equator), less a round notch of radius 0.07 from 0.3 under the equator's plane up to
/// it, its axis through the outer equator at the arc length `0.07 + d` from the seam, on
/// either side. The notch's wall lies `d - 9.93e-6` from the seam meridian's plane: it crosses
/// the seam for d = 1e-6 and 5e-6 and passes it 7.14e-8, 1.01e-5 and 4.0e-5 away for d = 1e-5,
/// 2e-5 and 5e-5. The pin took the seam's nearest point to the wall for a point of the
/// section and its check refused the result ("Face crosses Seam"). The notch is deeper than
/// the tube under its whole footprint, so the cut is the torus less
/// [`notch_in_a_torus_equator`] wherever it is: 12.789677117, three faces.
fn notch_beside_a_torus_seam(ds: &[f64]) -> Vec<String> {
    let (ring, tube, r, depth) = (1.8, 0.6, 0.07, 0.3);
    let rim = ring + tube;
    let pi = core::f64::consts::PI;
    let want = 2.0 * pi * pi * ring * tube * tube - notch_in_a_torus_equator(ring, tube, r);
    assert!((want - 12.789_677_116_9).abs() < 1e-9, "{want}");
    let doc = Document::default();
    let torus = scx_testkit::bodies::made::torus(
        &frame([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        mm(ring),
        mm(tube),
        &doc,
    )
    .unwrap()
    .body;
    let mut failures = Vec::new();
    for &d in ds {
        for side in [1.0, -1.0] {
            let (sin, cos) = fmath::sin_cos((r + d) / rim);
            let notch = cylinder(
                &frame(
                    [rim * cos, side * rim * sin, -depth],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                ),
                mm(r),
                mm(depth),
                &doc,
            )
            .unwrap()
            .body;
            match op(&torus, &notch, BooleanOp::Subtract, doc) {
                Ok(b) => {
                    let v = volume(&b);
                    if solids(&b) != 1 || b.faces().count() != 3 || (v - want).abs() > 1e-8 * want {
                        failures.push(format!(
                            "d {d} side {side}: {} solids, {} faces, volume {v}",
                            solids(&b),
                            b.faces().count()
                        ));
                    }
                }
                Err(e) => failures.push(format!("d {d} side {side}: {e:?}")),
            }
        }
    }
    failures
}

/// #25023 where the notch passes the seam beyond the reach: the closed form.
#[test]
fn a_notch_whose_wall_passes_a_torus_seam_beyond_the_reach_is_cut() {
    let failures = notch_beside_a_torus_seam(&[2e-5, 5e-5]);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// #25023 at d = 1e-5, the pin's own case: the rim meets the equator 7.5e-6 from the torus's
/// vertex and is merged into it, and the section leaves the vertex tangent to the seam
/// meridian on its +y side, its own end 7.5e-6 off the vertex. It turns towards the meridian
/// without crossing it and parts from it on the +y side: imprint reads the tie there, where
/// the two part by more than the zone (PF1114), and the closed form builds. Read close in,
/// by its own curvature, it lay on the other side and the loop wound round the torus.
#[test]
fn a_notch_whose_rim_meets_the_equator_beside_the_torus_vertex_is_cut() {
    let failures = notch_beside_a_torus_seam(&[1e-5]);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// #25023 at d = 1e-6 and 5e-6: the wall crosses the seam meridian at z = -0.0506 at
/// 1.3e-3 rad, the meridian 8.93e-6 off the wall between its two crossings. The cut crosses
/// the seam and comes back beside it, leaving the torus a sliver no wider than the
/// coincidence beside the seam: refused as thinner than the resolution (PF1115, docs/12
/// `thin-lens-intersection-empty`), where the pin builds the sliver.
#[test]
fn a_notch_whose_wall_crosses_a_torus_seam_within_the_reach_is_thinner_than_the_resolution() {
    for d in [1e-6, 5e-6] {
        let failures = notch_beside_a_torus_seam(&[d]);
        assert_eq!(failures.len(), 2, "d {d}: {failures:#?}");
        for failure in failures {
            assert!(
                failure.contains("ThinnerThanResolution"),
                "d {d}: {failure}"
            );
        }
    }
}
