// Written for solidcorex. Apache-2.0.
//! SolidCraft's coil, loft-to-a-point-on-rails and closed-path sweep tests (PF3018 batch B14),
//! restated on this crate's entries: `sweep_helix` (SolidCraft's `helix.rs`), the coil cut in
//! two (`display_plan_tests.rs`), `loft_to_point_with_rails` (`loft_rails_tests.rs`, the
//! tests to an apex) and the sweeps of issues #12126 and #2005 (`issue_12126_tests.rs`,
//! `issue_2005_tests.rs`) on `sweep_point_path`. Each test names its SolidCraft source (under
//! `crates/kernel-solidcore/src/`); every figure is a closed form, an exact count or a named
//! refusal, as the SolidCraft test has it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, PathFrame, RailFit, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    Helix, HelixCause, PathPiece, PathSeg, PointPath, loft_to_point, loft_to_point_with_rails,
    sweep_helix, sweep_point_path,
};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn clean(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

/// A screw sweep's body is clean: the Full check finds nothing, and every use lifts onto its
/// edge within the resolution's `approx`. A helical path is its walls' net row, recorded on
/// each wall within the net's certified bound of the definition (under `approx`, PF2389), so
/// it is read at `approx`, as `scx-make`'s screw tests read it; [`clean`]'s 1e-7 is for
/// exact edges (PF3074).
fn screw_clean(b: &Brep) {
    let d = doc();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&d), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(found.class, scx_check::Class::Solid);
    let tol = Tolerance {
        space: d.resolution().approx().mm(),
        ..Tolerance::default()
    };
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// SolidCraft's `Plane { origin, x, y }` as a frame (its normal `x × y`).
fn plane(origin: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(origin, x.cross(y), x).unwrap()
}

/// The plane through the origin whose x is world X and y world Z (SolidCraft's `XZ`-like
/// `Plane { origin: 0, x: X, y: Z }`).
fn meridian() -> Frame {
    plane(Point3::ORIGIN, v3(1.0, 0.0, 0.0), v3(0.0, 0.0, 1.0))
}

fn xy() -> Frame {
    plane(Point3::ORIGIN, v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0))
}

fn polygon(c: &[(f64, f64)]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn disc(c: (f64, f64), r: f64) -> Region {
    region(
        vec![Segment::circle(Point2::new(c.0, c.1), r, Sense::Forward)],
        Vec::new(),
    )
}

fn coil(
    profile: &Region,
    plane: &Frame,
    origin: Point3,
    axis: Vec3,
    pitch: f64,
    turns: f64,
) -> Result<Brep, HelixCause> {
    sweep_helix(
        profile,
        plane,
        origin,
        axis,
        &Helix {
            pitch,
            turns,
            law: &[],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx).unwrap().body)
}

// ---------------------------------------------------------------------------------------
// helix.rs
// ---------------------------------------------------------------------------------------

/// `helix.rs::coil_volume_is_section_times_helix_length`: a 2 mm circle on a plane through
/// the Z axis, 20 mm out, 3 turns of pitch 8, sweeps `pi r^2 * 2 pi R * turns` as one smooth
/// wall and two caps. At pitch 3, below the section's 4, the turns overlap and the solid is
/// their union: in every half-plane one disc and two crescents (each disc less the lens of the
/// pair, `L = 8 acos(3/4) - 1.5 sqrt 7`), Pappus over the turns `2 pi * 20 * area`. An axis
/// of no length is refused.
#[test]
fn coil_volume_is_section_times_helix_length() {
    let r = disc((20.0, 0.0), 2.0);
    let z = v3(0.0, 0.0, 1.0);
    let b = coil(&r, &meridian(), Point3::ORIGIN, z, 8.0, 3.0).unwrap();
    assert_eq!(b.faces().len(), 3, "one smooth wall and two caps");
    near(volume(&b), PI * 4.0 * TAU * 20.0 * 3.0, 1e-3, "coil");
    let disc_area = 4.0 * PI;
    let union_area =
        disc_area + 2.0 * (disc_area - (8.0 * fmath::acos(0.75) - 1.5 * 7.0_f64.sqrt()));
    let overlapping = coil(&r, &meridian(), Point3::ORIGIN, z, 3.0, 3.0).unwrap();
    near(
        volume(&overlapping),
        TAU * 20.0 * union_area,
        1e-9,
        "overlapping turns",
    );
    assert_eq!(
        coil(&r, &meridian(), Point3::ORIGIN, Vec3::ZERO, 8.0, 3.0).unwrap_err(),
        HelixCause::Axis
    );
}

/// `helix.rs::a_coil_of_half_turns_plus_a_sliver_builds_the_same_volume_as_the_half_turns`:
/// a 1 x 1 square 10 out on a plane through the Z axis, pitch 0.5 (the turns overlap): 3.5
/// turns and 3.5 + 1e-8 turns hold the same volume to 1e-6.
#[test]
fn a_coil_of_half_turns_plus_a_sliver_builds_the_same_volume_as_the_half_turns() {
    let r = region(
        polygon(&[(10.0, -0.5), (11.0, -0.5), (11.0, 0.5), (10.0, 0.5)]),
        Vec::new(),
    );
    let z = v3(0.0, 0.0, 1.0);
    let exact = coil(&r, &meridian(), Point3::ORIGIN, z, 0.5, 3.5).unwrap();
    let sliver = coil(&r, &meridian(), Point3::ORIGIN, z, 0.5, 3.5 + 1e-8).unwrap();
    near(volume(&sliver), volume(&exact), 1e-6, "a sliver more");
}

/// `helix.rs::a_coil_cut_wider_than_its_pitch_removes_the_union_of_its_turns`: a tube
/// (radius 7 to 12, 10 long along X) cut by a coil whose V section is 1.7 wide at radius 6 and
/// 0.6 at radius 8, pitch 1.6, 8 turns: the turns overlap and the cut removes their union. In
/// the wall the groove is `5 - 0.55 r` wide, so it removes `(2 pi / 1.6) 10 * int_7^8
/// (5 - 0.55 r) r dr`.
#[test]
fn a_coil_cut_wider_than_its_pitch_removes_the_union_of_its_turns() {
    // The tube: the rectangle radius 7..12 by 0..10 along X, revolved about X (the frame's y).
    let about_x = plane(Point3::ORIGIN, v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0));
    let ring = region(
        polygon(&[(7.0, 0.0), (12.0, 0.0), (12.0, 10.0), (7.0, 10.0)]),
        Vec::new(),
    );
    let tube = scx_make::revolve(
        &ring,
        &about_x,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    near(volume(&tube), PI * (144.0 - 49.0) * 10.0, 1e-12, "tube");
    let v = region(
        polygon(&[(-1.3, 8.0), (-0.7, 8.0), (-0.15, 6.0), (-1.85, 6.0)]),
        Vec::new(),
    );
    let groove = coil(
        &v,
        &meridian(),
        p3(-1.0, 0.0, 0.0),
        v3(1.0, 0.0, 0.0),
        1.6,
        8.0,
    )
    .unwrap();
    let cut = combine(&tube, &groove, BooleanOp::Subtract);
    let want = PI * (144.0 - 49.0) * 10.0
        - (TAU / 1.6) * 10.0 * (2.5 * (64.0 - 49.0) - (0.55 / 3.0) * (512.0 - 343.0));
    near(volume(&cut), want, 1e-9, "grooved tube");
}

/// `helix.rs::a_coil_of_more_than_200_turns_builds` (#22577): a V 1 wide at radius 8.5 with
/// its point at 7.2, on the XZ plane about the X axis from x = -1, 202 turns of pitch 1.25.
/// Its top line runs along the axis, so its three walls come in 404 half turns between two
/// caps; Pappus gives the volume, within twice the mass's ask. The mass is asked to 1e-9:
/// past about 100 turns 1e-11 and finer stop on the cylinder face's step control (row PF3351;
/// docs/88 "PF3298 as built").
#[test]
fn a_coil_of_more_than_200_turns_builds() {
    let v = region(
        polygon(&[(-1.5, 8.5), (-0.5, 8.5), (-1.0, 7.2)]),
        Vec::new(),
    );
    let (pitch, turns) = (1.25, 202.0);
    let b = coil(
        &v,
        &meridian(),
        p3(-1.0, 0.0, 0.0),
        v3(1.0, 0.0, 0.0),
        pitch,
        turns,
    )
    .unwrap();
    clean(&b);
    // Pappus, 6654.8566620502825; the mass is asked 1e-9 and meets it (1.8e-12 measured), so the
    // bound is twice the ask.
    let want = 0.5 * 1.3 * TAU * (7.2 + 8.5 + 8.5) / 3.0 * turns;
    let bound = 2e-9 * want;
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let got = mass(
        &b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    assert!(
        (got - want).abs() <= bound,
        "{got} vs {want} within {bound}"
    );
}

/// `helix.rs::a_radial_law_whose_turns_overlap_is_refused_as_running_into_itself`: a disc 4
/// tall at pitch 3 with a radial law (held at offset 0) runs into itself: refused.
#[test]
fn a_radial_law_whose_turns_overlap_is_refused_as_running_into_itself() {
    let e = sweep_helix(
        &disc((20.0, 0.0), 2.0),
        &meridian(),
        Point3::ORIGIN,
        v3(0.0, 0.0, 1.0),
        &Helix {
            pitch: 3.0,
            turns: 3.0,
            law: &[(0.0, 0.0), (3.0, 0.0)],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(matches!(e, HelixCause::Make(_)), "{e:?}");
    assert_eq!(
        scx_paths::Caused::kind(&e),
        scx_num::error::ErrorKind::Refused
    );
}

/// `helix.rs::a_section_plane_5e7_off_the_axis_judged_like_solidcore_refuses_overlapping_turns`:
/// a section whose plane is 5e-7 off the axis (above SolidCraft's resolution, within this
/// document's zone of 1e-5, so `scx_make::screw` takes the axis as in the plane), its turns
/// overlapping (a disc 4 tall at pitch 3). The pin refuses it (it unions overlapping turns
/// only on the axial plane). A refusal passes; a body must be what the refusal guarded
/// against getting wrong: clean and the union of the turns, as on the axial plane
/// (`coil_volume_is_section_times_helix_length`), to the offset's order.
#[test]
fn a_section_plane_5e7_off_the_axis_judged_like_solidcore_refuses_overlapping_turns() {
    let off = plane(p3(0.0, 5e-7, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 0.0, 1.0));
    let e = coil(
        &disc((20.0, 0.0), 2.0),
        &off,
        Point3::ORIGIN,
        v3(0.0, 0.0, 1.0),
        3.0,
        3.0,
    );
    let Ok(e) = e else {
        return;
    };
    screw_clean(&e);
    let disc_area = 4.0 * PI;
    let union_area =
        disc_area + 2.0 * (disc_area - (8.0 * fmath::acos(0.75) - 1.5 * 7.0_f64.sqrt()));
    near(
        volume(&e),
        TAU * 20.0 * union_area,
        1e-6,
        "the union of the turns",
    );
}

/// `helix.rs::a_screw_section_is_refused_only_where_it_folds`: SolidCraft's precheck
/// (`require_unfolded_screw_section`) restated on the sweep itself, one turn of pitch 8 about
/// Z. A circle on XY (across the axis) sweeps; so does one on the axial plane moved 5 mm off
/// the axis, 20 mm along it either way, and one on the axial plane itself. The off plane with
/// the circle on the line nearest the axis, and a plane tilted 45 degrees whose speed passes
/// zero inside the circle, fold: refused.
#[test]
fn a_screw_section_is_refused_only_where_it_folds() {
    let z = v3(0.0, 0.0, 1.0);
    let go = |pl: &Frame, x: f64| coil(&disc((x, 0.0), 2.0), pl, Point3::ORIGIN, z, 8.0, 1.0);
    let off = plane(p3(0.0, 5.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 0.0, 1.0));
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let tilted = plane(Point3::ORIGIN, v3(1.0, 0.0, 0.0), v3(0.0, s, s));
    for (what, pl, x) in [
        ("off the axis", off, 20.0),
        ("off the axis, the other way", off, -20.0),
        ("on the axis", meridian(), 20.0),
        ("across the axis", xy(), 20.0),
    ] {
        let b = go(&pl, x).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        screw_clean(&b);
        assert!(volume(&b) > 0.0, "{what}");
    }
    for (what, pl) in [("on the nearest line", off), ("tilted", tilted)] {
        let e = go(&pl, 0.0);
        assert!(e.is_err(), "{what}: built a folding sweep");
    }
}

/// `helix.rs::cone_from_a_circle_to_a_point` (solidcraft #11216): a circle of radius 20
/// lofted to a point 30 above its centre is the cone, `pi r^2 h / 3`, as one wall over the
/// disc (at most three faces). (`helix.rs::pyramid` is covered by `helix.rs`'s
/// `a_pyramid_and_a_cone_have_their_volumes_from_either_side` and
/// `a_loft_to_a_point_is_refused_by_cause`.)
#[test]
fn cone_from_a_circle_to_a_point() {
    let b = run(|cx| {
        loft_to_point(
            &[Segment::circle(Point2::new(0.0, 0.0), 20.0, Sense::Forward)],
            &xy(),
            p3(0.0, 0.0, 30.0),
            cx,
            &mut Budget::unlimited(),
        )
    })
    .unwrap()
    .body;
    near(volume(&b), PI * 400.0 * 10.0, 1e-6, "cone");
    assert!(b.faces().len() <= 3, "faces {}", b.faces().len());
}

// ---------------------------------------------------------------------------------------
// display_plan_tests.rs
// ---------------------------------------------------------------------------------------

/// `display_plan_tests.rs::the_halves_of_a_split_smlib_coil_measure_as_the_whole` (#793): a
/// coil (a 1 mm wire 20 out, six turns of pitch 4) cut in two across its axis by the box
/// above z = 12.5: the whole and the two halves each measure `pi r^2 * 2 pi R * turns`.
#[test]
fn the_halves_of_a_split_smlib_coil_measure_as_the_whole() {
    let pl = plane(Point3::ORIGIN, v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0));
    let wire = coil(
        &disc((20.0, 0.0), 1.0),
        &pl,
        Point3::ORIGIN,
        v3(0.0, 0.0, 1.0),
        4.0,
        6.0,
    )
    .unwrap();
    let top = scx_make::block(
        &plane(p3(-30.0, -30.0, 12.5), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)),
        [
            Length::from_mm(60.0),
            Length::from_mm(60.0),
            Length::from_mm(30.0),
        ],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let analytic = PI * TAU * 20.0 * 6.0;
    near(volume(&wire), analytic, 1e-3, "the whole coil");
    screw_clean(&wire);
    let upper = combine(&wire, &top, BooleanOp::Intersect);
    let lower = combine(&wire, &top, BooleanOp::Subtract);
    screw_clean(&upper);
    screw_clean(&lower);
    near(
        volume(&upper) + volume(&lower),
        analytic,
        1e-3,
        "the halves",
    );
}

// ---------------------------------------------------------------------------------------
// loft_rails_tests.rs: lofts to a point on rails
// ---------------------------------------------------------------------------------------

/// SolidCraft's `RailLoft::relative(1e-4)` on these 20 mm sections.
fn rail_tol() -> Accuracy {
    Accuracy::new(Length::from_mm(2e-3)).unwrap()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[(-h, -h), (h, -h), (h, h), (-h, h)])
}

fn apex() -> Point3 {
    p3(0.0, 0.0, 30.0)
}

/// A rail in the XZ plane at `x(z)` from z = 0 to the apex (SolidCraft's `rail_to_apex`).
fn rail_to_apex(x: impl Fn(f64) -> f64) -> Vec<Point3> {
    (0..=60)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| p3(if z >= 30.0 { 0.0 } else { x(z) }, 0.0, z))
        .collect()
}

/// A rail from `(x, y, 0)` to the apex, `r(t)` of the way out at `t = z / 30`.
fn to_apex_from(x: f64, y: f64, r: impl Fn(f64) -> f64) -> Vec<Point3> {
    (0..=60)
        .map(|i| f64::from(i) / 60.0)
        .map(|t| p3(x * r(t), y * r(t), 30.0 * t))
        .collect()
}

fn to_apex(segs: &[Segment], rails: &[Vec<Point3>], fit: RailFit) -> Result<Brep, HelixCause> {
    run(|cx| {
        loft_to_point_with_rails(
            segs,
            &xy(),
            apex(),
            rails,
            fit,
            rail_tol(),
            cx,
            &mut Budget::unlimited(),
        )
    })
    .map(|m| m.body)
}

/// How far `p` is from the nearest face's surface of `b`.
fn off(b: &Brep, p: Point3) -> f64 {
    b.faces()
        .map(|f| {
            f.surface()
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .foot()
                .distance
        })
        .fold(f64::INFINITY, f64::min)
}

fn worst_off<'a>(b: &Brep, points: impl IntoIterator<Item = &'a Point3>) -> f64 {
    points.into_iter().map(|p| off(b, *p)).fold(0.0, f64::max)
}

fn top_z(b: &Brep) -> (f64, f64) {
    let e = run(|cx| scx_bodyq::tight_body_box(b, cx)).unwrap();
    (e.min().z, e.max().z)
}

/// `loft_rails_tests.rs::a_straight_rail_to_the_apex_leaves_the_cone`: a circle of radius 20
/// lofted to a point 30 above its centre along a straight rail up the cone's side: the cone,
/// `4000 pi`, from z = 0 to 30, the rail on it.
#[test]
fn a_straight_rail_to_the_apex_leaves_the_cone() {
    let r = rail_to_apex(|z| 20.0 * (1.0 - z / 30.0));
    let b = to_apex(&circle(20.0), core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    near(volume(&b), 4000.0 * PI, 1e-4, "cone");
    let (lo, hi) = top_z(&b);
    assert!(lo.abs() < 1e-4 && (hi - 30.0).abs() < 1e-4, "{lo} {hi}");
    let w = worst_off(&b, &r);
    assert!(w < 1e-3, "the rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::a_curved_rail_to_the_apex_makes_the_solid_of_revolution_of_the_rail`:
/// a rail curving in, `r = 20 (1 - (z/30)^2)`, makes its solid of revolution, `6400 pi`.
#[test]
fn a_curved_rail_to_the_apex_makes_the_solid_of_revolution_of_the_rail() {
    let r = rail_to_apex(|z| 20.0 * (1.0 - (z / 30.0) * (z / 30.0)));
    let b = to_apex(&circle(20.0), core::slice::from_ref(&r), RailFit::Scale).unwrap();
    clean(&b);
    near(volume(&b), 6400.0 * PI, 1e-3, "solid of revolution");
    let w = worst_off(&b, &r);
    assert!(w < 1e-2, "the rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::a_stretching_rail_to_the_apex_widens_one_way_and_a_scaling_one_both`:
/// a square of half side 10 to the apex along a rail from the middle of one side, `x = 10 (1 -
/// t^2)`: stretched, `12000 int (1 - t^2)(1 - t) = 5000`; scaled, `12000 int (1 - t^2)^2 =
/// 6400`; y stays within 10 and the top at 30.
#[test]
fn a_stretching_rail_to_the_apex_widens_one_way_and_a_scaling_one_both() {
    let r = rail_to_apex(|z| 10.0 * (1.0 - (z / 30.0) * (z / 30.0)));
    for (fit, want) in [(RailFit::Stretch, 5000.0), (RailFit::Scale, 6400.0)] {
        let b = to_apex(&square(10.0), core::slice::from_ref(&r), fit).unwrap();
        clean(&b);
        near(volume(&b), want, 1e-3, &format!("{fit:?}"));
        let e = run(|cx| scx_bodyq::tight_body_box(&b, cx)).unwrap();
        assert!(
            (e.max().y - 10.0).abs() < 1e-4 && (e.max().z - 30.0).abs() < 1e-4,
            "{fit:?}: {e:?}"
        );
    }
}

/// `loft_rails_tests.rs::a_spline_profile_follows_a_straight_rail_to_the_apex`: a closed loop
/// of two cubic Beziers to the apex along a straight rail from one of its points: the rail is
/// on the cone over the loop, so the loft is the plain loft to the point, `area * h / 3`.
#[test]
fn a_spline_profile_follows_a_straight_rail_to_the_apex() {
    let (a, b) = (Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0));
    let lp = vec![
        Segment::cubic(a, Point2::new(-10.0, 12.0), Point2::new(10.0, 12.0), b),
        Segment::cubic(b, Point2::new(10.0, -12.0), Point2::new(-10.0, -12.0), a),
    ];
    let r: Vec<Point3> = (0..=60)
        .map(|i| f64::from(i) / 60.0)
        .map(|t| p3(10.0 * (1.0 - t), 0.0, 30.0 * t))
        .collect();
    let railed = to_apex(&lp, &[r], RailFit::Scale).unwrap();
    clean(&railed);
    // Each cubic bounds `int y dx = int 36 t (1 - t) * 120 t (1 - t) dt = 144` against the
    // chord, so the loop holds 288 and the cone over it `288 * 30 / 3`.
    let want = 288.0 * 30.0 / 3.0;
    near(volume(&railed), want, 1e-6, "the cone over the loop");
}

/// `loft_rails_tests.rs::a_rail_that_misses_the_apex_is_refused`: a rail ending beside the
/// apex does not reach the point the loft goes to: refused.
#[test]
fn a_rail_that_misses_the_apex_is_refused() {
    let r: Vec<Point3> = (0..=60)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| p3(20.0 - z * 0.5, 0.0, z))
        .collect();
    let e = to_apex(&circle(20.0), &[r], RailFit::Scale).unwrap_err();
    assert_eq!(
        scx_paths::Caused::kind(&e),
        scx_num::error::ErrorKind::Refused,
        "{e:?}"
    );
}

/// `loft_rails_tests.rs::four_rails_to_the_apex_of_a_pyramid` (#20985): straight rails up all
/// four corners of a square of half side 10 to the apex: the pyramid, `20^2 * 30 / 3 = 4000`.
#[test]
fn four_rails_to_the_apex_of_a_pyramid() {
    let rails: Vec<Vec<Point3>> = [(10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0), (10.0, -10.0)]
        .iter()
        .map(|&(x, y)| to_apex_from(x, y, |t| 1.0 - t))
        .collect();
    let b = to_apex(&square(10.0), &rails, RailFit::Scale).unwrap();
    clean(&b);
    near(volume(&b), 4000.0, 1e-4, "pyramid");
    let w = worst_off(&b, rails.iter().flatten());
    assert!(w < 1e-3, "a rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::four_curved_rails_to_the_apex_shape_every_station`: four rails
/// curving in up the corners, `1 - t^2` of the way out: each station the square of half side
/// `10 (1 - t^2)`, volume `12000 int (1 - t^2)^2 = 6400`.
#[test]
fn four_curved_rails_to_the_apex_shape_every_station() {
    let rails: Vec<Vec<Point3>> = [(10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0), (10.0, -10.0)]
        .iter()
        .map(|&(x, y)| to_apex_from(x, y, |t| 1.0 - t * t))
        .collect();
    let b = to_apex(&square(10.0), &rails, RailFit::Scale).unwrap();
    clean(&b);
    near(volume(&b), 6400.0, 1e-3, "curved pyramid");
    let w = worst_off(&b, rails.iter().flatten());
    assert!(w < 1e-2, "a rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::three_rails_up_a_cone_leave_the_cone`: three straight rails a third of
/// a turn apart up a cone of radius 20 and height 30: the cone, `4000 pi`.
#[test]
fn three_rails_up_a_cone_leave_the_cone() {
    let rails: Vec<Vec<Point3>> = (0..3)
        .map(|i| TAU * f64::from(i) / 3.0)
        .map(|a| {
            let (s, c) = fmath::sin_cos(a);
            to_apex_from(20.0 * c, 20.0 * s, |t| 1.0 - t)
        })
        .collect();
    let b = to_apex(&circle(20.0), &rails, RailFit::Scale).unwrap();
    clean(&b);
    near(volume(&b), 4000.0 * PI, 1e-4, "cone");
    let w = worst_off(&b, rails.iter().flatten());
    assert!(w < 1e-3, "a rail is {w} mm off the loft");
}

/// `loft_rails_tests.rs::three_rails_two_from_one_point_are_refused`: three rails to the apex,
/// two from the same corner of the base, cannot be told apart there: refused.
#[test]
fn three_rails_two_from_one_point_are_refused() {
    let rails: Vec<Vec<Point3>> = [(10.0, 10.0), (10.0, 10.0), (-10.0, -10.0)]
        .iter()
        .map(|&(x, y)| to_apex_from(x, y, |t| 1.0 - t))
        .collect();
    let e = to_apex(&square(10.0), &rails, RailFit::Scale).unwrap_err();
    assert_eq!(
        scx_paths::Caused::kind(&e),
        scx_num::error::ErrorKind::Refused,
        "{e:?}"
    );
}

// ---------------------------------------------------------------------------------------
// issue_12126_tests.rs: a profile past the centre of a bend
// ---------------------------------------------------------------------------------------

fn swept(region: &Region, plane: &Frame, path: Vec<PathSeg>) -> Result<Brep, String> {
    swept_by(region, plane, path, Shape::PLAIN)
}

fn swept_by(
    region: &Region,
    plane: &Frame,
    path: Vec<PathSeg>,
    shape: Shape,
) -> Result<Brep, String> {
    let path = PointPath {
        pieces: vec![PathPiece::Segs(path)],
    };
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            &path,
            &PathFrame::Shaped(shape),
            cx,
            &mut Budget::unlimited(),
        )
    })
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

/// A straight run along X, then a quarter turn of `radius` towards +Y.
fn line_then_bend(radius: f64) -> Vec<PathSeg> {
    vec![
        PathSeg::Line {
            a: Point3::ORIGIN,
            b: p3(20.0, 0.0, 0.0),
        },
        PathSeg::Arc {
            a: p3(20.0, 0.0, 0.0),
            centre: p3(20.0, radius, 0.0),
            axis: v3(0.0, 0.0, 1.0),
            angle: FRAC_PI_2,
        },
    ]
}

/// The square path of side `side` about the Z axis with corners of radius `r` (sharp at 0),
/// from `(side / 2, 0, 0)` counter-clockwise.
fn rounded_square(side: f64, r: f64) -> Vec<PathSeg> {
    let h = side / 2.0;
    let start = p3(h, 0.0, 0.0);
    let dirs = [
        v3(0.0, 1.0, 0.0),
        v3(-1.0, 0.0, 0.0),
        v3(0.0, -1.0, 0.0),
        v3(1.0, 0.0, 0.0),
    ];
    let centres = [
        p3(h - r, h - r, 0.0),
        p3(r - h, h - r, 0.0),
        p3(r - h, r - h, 0.0),
        p3(h - r, r - h, 0.0),
    ];
    let out = |d: Vec3| v3(d.y, -d.x, 0.0);
    let mut path = Vec::new();
    let mut at = start;
    for (i, (d, c)) in dirs.iter().zip(centres).enumerate() {
        let end = c + out(*d) * r;
        path.push(PathSeg::Line { a: at, b: end });
        if r > 0.0 {
            path.push(PathSeg::Arc {
                a: end,
                centre: c,
                axis: v3(0.0, 0.0, 1.0),
                angle: FRAC_PI_2,
            });
        }
        at = c + out(dirs[(i + 1) % 4]) * r;
    }
    path.push(PathSeg::Line { a: at, b: start });
    path
}

/// A 2 mm tall bar across the path's start at `(side / 2, 0, 0)`, from 1 mm outside the path
/// to `inward` mm inside it.
fn bar_across(side: f64, inward: f64) -> (Frame, Region) {
    let pl = plane(
        p3(side / 2.0, 0.0, 0.0),
        v3(-1.0, 0.0, 0.0),
        v3(0.0, 0.0, 1.0),
    );
    let r = region(
        polygon(&[(-1.0, -1.0), (inward, -1.0), (inward, 1.0), (-1.0, 1.0)]),
        Vec::new(),
    );
    (pl, r)
}

fn rounded_square_area(side: f64, r: f64) -> f64 {
    side * side - (4.0 - PI) * r * r
}

/// `issue_12126_tests.rs::a_profile_past_the_centre_of_a_bend_sweeps_round_it`: a 4 mm square
/// across the start reaches 2 mm towards a bend whose centre is 1.5 mm away. The run is a 4 x
/// 4 x 20 box; the bend adds a quarter turn of the 3.5 mm the square reaches beyond the axis
/// on the path's side (4 high); what it reaches past the axis turns back inside the box.
#[test]
fn a_profile_past_the_centre_of_a_bend_sweeps_round_it() {
    let pl = plane(Point3::ORIGIN, v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0));
    let sq = region(
        polygon(&[(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]),
        Vec::new(),
    );
    let b = swept(&sq, &pl, line_then_bend(1.5)).unwrap();
    clean(&b);
    near(
        volume(&b),
        320.0 + FRAC_PI_2 / 2.0 * 3.5 * 3.5 * 4.0,
        1e-3,
        "line then tight bend",
    );
}

/// `issue_12126_tests.rs::a_sweep_clear_of_its_bends_is_swept_whole`: a bar 2 mm in from a
/// 40 mm square path's 3 mm corners: the frame `2 (A(42, 4) - A(36, 1))`. (SolidCraft's count
/// of unions taken is the app's own and is not restated.)
#[test]
fn a_sweep_clear_of_its_bends_is_swept_whole() {
    let (pl, bar) = bar_across(40.0, 2.0);
    let b = swept(&bar, &pl, rounded_square(40.0, 3.0)).unwrap();
    clean(&b);
    near(
        volume(&b),
        2.0 * (rounded_square_area(42.0, 4.0) - rounded_square_area(36.0, 1.0)),
        1e-3,
        "frame",
    );
}

/// `issue_12126_tests.rs::a_sweep_round_a_closed_path_past_its_corners_keeps_its_hole`: 5 mm in
/// from 3 mm corners, past their centres; a 30 mm square hole stays (the inward offset of the
/// path has sharp corners).
#[test]
#[ignore = "PF3469: a bar to one side of a closed path past its bends or across lines whose mitres meet is refused until the notch semantics are settled (PF3072, sweep-review-4)"]
fn a_sweep_round_a_closed_path_past_its_corners_keeps_its_hole() {
    let (pl, bar) = bar_across(40.0, 5.0);
    let b = swept(&bar, &pl, rounded_square(40.0, 3.0)).unwrap();
    clean(&b);
    near(
        volume(&b),
        2.0 * (rounded_square_area(42.0, 4.0) - 30.0 * 30.0),
        1e-3,
        "frame past its corners",
    );
}

/// The planar faces of `b` on the plane `z` with a normal along Z.
fn flats_at(b: &Brep, z: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
                (o.z - z).abs() < 1e-9 && n.x.abs() < 1e-9 && n.y.abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

/// `issue_12126_tests.rs::a_sweep_round_a_closed_path_whose_sides_meet_comes_out_filled`: a bar
/// reaching 25 mm in from each side of a 40 mm square with 3 mm corners: the sides meet, and
/// the result is the solid inside the path's 1 mm outward offset, `2 A(42, 4)`, with one flat
/// face on top and one underneath. (SolidCraft's face-origin strings are the app's history.)
#[test]
#[ignore = "PF3469: a bar to one side of a closed path past its bends or across lines whose mitres meet is refused until the notch semantics are settled (PF3072, sweep-review-4)"]
fn a_sweep_round_a_closed_path_whose_sides_meet_comes_out_filled() {
    let (pl, bar) = bar_across(40.0, 25.0);
    let b = swept(&bar, &pl, rounded_square(40.0, 3.0)).unwrap();
    clean(&b);
    near(
        volume(&b),
        2.0 * rounded_square_area(42.0, 4.0),
        1e-3,
        "filled rounded square",
    );
    for z in [-1.0, 1.0] {
        assert_eq!(flats_at(&b, z), 1, "faces at z = {z}");
    }
}

/// `issue_12126_tests.rs::a_sweep_round_a_sharp_closed_path_whose_sides_meet_comes_out_filled`:
/// the same round a sharp-cornered square: the filled 42 mm square, 2 high. The bar is to one
/// side (not mirror symmetric): its lines' mitres meet inside the section, so every corner is
/// cut and the four sides united (PF3073's route, widened to hole-free sections by PF3982).
#[test]
fn a_sweep_round_a_sharp_closed_path_whose_sides_meet_comes_out_filled() {
    let (pl, bar) = bar_across(40.0, 25.0);
    let b = swept(&bar, &pl, rounded_square(40.0, 0.0)).unwrap();
    clean(&b);
    near(volume(&b), 2.0 * 42.0 * 42.0, 1e-3, "filled square");
}

// ---------------------------------------------------------------------------------------
// issue_2005_tests.rs: a closed sweep joins its end to its start
// ---------------------------------------------------------------------------------------

/// SolidCraft's profile plane, the XZ plane through `(30, 0, 0)`, with its normal along the
/// path's start tangent (`+Y`): SolidCraft's sweep takes the plane either way round, scx's
/// wants the frame's z along the path (the squares are symmetric, so the mirror is the same).
fn profile_plane() -> Frame {
    plane(p3(30.0, 0.0, 0.0), v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0))
}

/// The circle of radius 30 about Z as a sketch circle reaches the kernel: two half arcs.
fn circle_path() -> Vec<PathSeg> {
    let z = v3(0.0, 0.0, 1.0);
    vec![
        PathSeg::Arc {
            a: p3(30.0, 0.0, 0.0),
            centre: Point3::ORIGIN,
            axis: z,
            angle: PI,
        },
        PathSeg::Arc {
            a: p3(-30.0, 0.0, 0.0),
            centre: Point3::ORIGIN,
            axis: z,
            angle: PI,
        },
    ]
}

fn twisted(twist: f64, end_scale: f64) -> Shape {
    Shape {
        orientation: Orientation::Perpendicular,
        twist,
        end_scale,
    }
}

/// `issue_2005_tests.rs::closed_holed_sweep_joins_every_loop`: an 8 mm square with a 4 mm
/// square hole, twisted half a turn round a circle of radius 30: two toroidal shells, the
/// inner bounding the cavity, `48 * 2 pi * 30` (Pappus) within 2%, `V + F = E` (two tori).
#[test]
fn closed_holed_sweep_joins_every_loop() {
    let holed = region(square(4.0), vec![square(2.0)]);
    let b = swept_by(&holed, &profile_plane(), circle_path(), twisted(PI, 1.0)).unwrap();
    clean(&b);
    near(volume(&b), 48.0 * TAU * 30.0, 0.02, "holed tube");
    let (v, e, f) = (b.vertices().len(), b.edges().len(), b.faces().len());
    assert_eq!(v + f, e, "V {v} E {e} F {f}");
}

/// `issue_2005_tests.rs::closed_sweep_refuses_an_end_section_that_does_not_match`: round a
/// closed path, a twist of an eighth of a turn or an end scale of 2 leaves the last section
/// off the first: refused.
#[test]
fn closed_sweep_refuses_an_end_section_that_does_not_match() {
    let sq = region(square(4.0), Vec::new());
    for shape in [twisted(PI / 4.0, 1.0), twisted(0.0, 2.0)] {
        let e = swept_by(&sq, &profile_plane(), circle_path(), shape);
        let e = e.expect_err("built a closed sweep whose ends do not meet");
        assert!(e.contains("ClosedTurned"), "{e}");
    }
}

/// `issue_2005_tests.rs::half_turn_sweep_cuts_a_torus`: the torus (R 30, r 8) less an 8 mm
/// square twisted half a turn round its core circle: `(64 pi - 64) 2 pi 30` within 1.5%.
#[test]
fn half_turn_sweep_cuts_a_torus() {
    let base = scx_make::torus(
        &xy(),
        Length::from_mm(30.0),
        Length::from_mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let sq = region(square(4.0), Vec::new());
    let tool = swept_by(&sq, &profile_plane(), circle_path(), twisted(PI, 1.0)).unwrap();
    let cut = combine(&base, &tool, BooleanOp::Subtract);
    clean(&cut);
    near(
        volume(&cut),
        (PI * 64.0 - 64.0) * TAU * 30.0,
        0.015,
        "torus less its core",
    );
}
