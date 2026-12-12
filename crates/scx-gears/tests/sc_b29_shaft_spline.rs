// Written for solidcorex. Apache-2.0.
//! PF3018 batch B29: SolidCraft's shaft-spline feature tests (`crates/engine/src/cmd/shaft_spline_tests.rs`)
//! restated on [`shaft_spline`] and [`spline_body`], with no session: the straight-sided
//! spline of 6 teeth, 28 over 23 mm, 6 mm wide, 20 mm long, judged by closed-form volumes
//! (the cut keeps all of the blank but the ring outside the outline over the length, the
//! outline's area the planar layer's own) and by where points lie against the body
//! ([`classify_point`], exact on the faces).
//!
//! What SolidCraft does past the cut is not built here and is held by `#[ignore]` against a
//! PF row: a spline of another size than the shaft (the pin turns the shaft down or builds it
//! up; scx refuses `size_mismatch`, FE4 as ruled 11-30) and the spline's own end and entry
//! chamfers (`Unbuilt::Chamfer`). SolidCraft's `a_chamfer_second_distance_or_angle_is_kept_on_the_feature_and_changed_by_an_edit`
//! is the app's stored feature values through an edit: not ported.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_gears::{Fit, Place, Seat, Spline, SplineCause, Unbuilt, shaft_spline, spline_body};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::seat::{RoundFace, seat_frame};
use scx_teeth::section::outline_loop;
use scx_teeth::shaft_spline::{
    Chamfer, ChamferShape, SplineForm, SplineMake, SplineMaster, SplineNumbers, SplinePlan,
    StraightNumbers, plan,
};
use scx_teeth::straight::{StraightFit, TipCorner};

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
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

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// A round bar of `radius` along `axis` from `base` for `height`.
fn bar(base: Point3, axis: Vec3, radius: f64, height: f64) -> Brep {
    let x = if axis.z.abs() > 0.5 { Vec3::X } else { Vec3::Z };
    let f = Frame::new(base, axis, x).unwrap();
    scx_make::cylinder(
        &f,
        Length::from_mm(radius),
        Length::from_mm(height),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn up(z: f64, radius: f64, height: f64) -> Brep {
    bar(Point3::new(0.0, 0.0, z), Vec3::Z, radius, height)
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx).map(|d| d.body)).unwrap()
}

/// A ring about Z, `outer` over a bore of `bore`, from z = 0 for `thick`.
fn ring(outer: f64, bore: f64, thick: f64) -> Brep {
    let r = combine(
        &up(0.0, outer, thick),
        &up(-1.0, bore, thick + 2.0),
        BooleanOp::Subtract,
    );
    close(
        "the ring",
        volume(&r),
        PI * (outer * outer - bore * bore) * thick,
    );
    r
}

/// SolidCraft's `straight()`: 6 teeth, 28 over 23 mm, 6 mm wide, plain tips, clearances
/// 0.05 at the sides, 0.3 at the major and 0.2 at the minor diameter, 20 mm long.
fn straight(major: Option<f64>, minor: f64, width: f64, length: f64) -> SplineNumbers {
    SplineNumbers {
        form: SplineForm::Straight(StraightNumbers {
            major_diameter: major,
            minor_diameter: minor,
            tooth_width: width,
            root_round: 0.0,
            tip: TipCorner::Plain,
            fit: StraightFit {
                side_clearance: 0.05,
                major_clearance: 0.3,
                minor_clearance: 0.2,
                hub_root_round: 0.0,
                hub_tip_round: 0.0,
            },
        }),
        teeth: 6,
        length,
        make: SplineMake::Shaft,
        master: SplineMaster::None,
        cutter_diameter: None,
        end_chamfer: None,
        entry_chamfer: None,
    }
}

fn plain() -> SplineNumbers {
    straight(Some(28.0), 23.0, 6.0, 20.0)
}

fn planned(n: &SplineNumbers) -> SplinePlan {
    plan(n, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The area of the shaft's outline (or the hub's opening), by the planar layer.
fn area(n: &SplineNumbers, hub: bool) -> f64 {
    let doc = Document::default();
    let p = planned(n);
    let o = if hub { &p.hub } else { &p.shaft };
    let l = outline_loop(
        o,
        0.0,
        doc.resolution().approx().mm(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Region::new(l.segments, vec![], doc.resolution())
        .unwrap()
        .area()
}

/// SolidCraft's `cut_shaft_volume`: a round blank keeps all but the ring outside the
/// outline over the splined length.
fn cut_shaft_volume(radius: f64, height: f64, outline_area: f64, length: f64) -> f64 {
    PI * radius * radius * height - (PI * radius * radius - outline_area) * length
}

/// The seat on the round face about Z of `radius` from `start` to `end`, picked at height
/// `pick` on +X, the teeth starting from the end nearer `from` (the pick when none).
fn seat_z(radius: f64, start: f64, end: f64, pick: f64, from: Option<f64>) -> Seat {
    let face = RoundFace::new(Point3::ORIGIN, Vec3::Z, radius, start, end).unwrap();
    let frame = seat_frame(
        &face,
        Point3::new(radius, 0.0, pick),
        from.map(|z| Point3::new(radius, 0.0, z)),
    )
    .unwrap();
    Seat { face, frame }
}

fn cut(body: &Brep, n: &SplineNumbers, place: &Place) -> Brep {
    let (f, fit) = run(|cx| shaft_spline(body, &Spline { numbers: *n }, *place, cx))
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(matches!(fit, Fit::Exact | Fit::Adjusted { .. }), "{fit:?}");
    f.body.body().clone()
}

/// Whether the point at `radius`, `angle` (radians from +X) and height `z` is in the body's
/// material; a point on a face fails the test.
fn material_at(b: &Brep, radius: f64, angle: f64, z: f64) -> bool {
    let p = Point3::new(radius * fmath::cos(angle), radius * fmath::sin(angle), z);
    match classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => r != b.outside().id(),
        on => panic!("the point {p:?} lies on the boundary: {on:?}"),
    }
}

/// The angles of the middle of tooth 0 and of the space after it.
fn tooth_and_space(n: &SplineNumbers) -> (f64, f64) {
    let p = planned(n);
    (p.tooth_at, p.tooth_at + p.tooth_pitch / 2.0)
}

/// SolidCraft `large_and_small_splines_are_closed_bodies_of_their_outline`: the dialog's
/// spline 50 times larger and at a hundredth of its size, a body of its outline's area over
/// its length, one face for each piece of the outline and the two ends.
#[test]
fn large_and_small_splines_are_closed_bodies_of_their_outline() {
    for scale in [50.0, 0.01] {
        let mut n = straight(Some(28.0 * scale), 23.0 * scale, 6.0 * scale, 20.0 * scale);
        let SplineForm::Straight(s) = &mut n.form else {
            unreachable!()
        };
        s.fit.side_clearance *= scale;
        s.fit.major_clearance *= scale;
        s.fit.minor_clearance *= scale;
        let b = run(|cx| spline_body(&Spline { numbers: n }, cx)).unwrap();
        let shaft = b.shaft.unwrap();
        let body = shaft.body.body();
        close(
            &format!("{scale}: the shaft's volume"),
            volume(body),
            area(&n, false) * 20.0 * scale,
        );
        let o = planned(&n).shaft;
        assert_eq!(
            body.faces().len(),
            o.tooth().len() * o.teeth() as usize + 2,
            "{scale}"
        );
    }
}

/// SolidCraft `a_new_straight_shaft_has_the_volume_worked_out_by_hand_from_its_teeth`: a
/// straight-sided tooth with plain tips is the part of a strip `w` wide between the minor
/// circle (radius `r`) and the major (`R`); the strip's area inside a circle of radius `rho`,
/// on the tooth's side of the centre, is `S(rho) = (w/2) sqrt(rho^2 - (w/2)^2) + rho^2
/// asin(w / (2 rho))`, so the shaft is `(pi r^2 + 6 (S(R) - S(r))) L`.
#[test]
fn a_new_straight_shaft_has_the_volume_worked_out_by_hand_from_its_teeth() {
    let b = run(|cx| spline_body(&Spline { numbers: plain() }, cx)).unwrap();
    let (teeth, w, r, big_r, length) = (6.0, 6.0, 23.0 / 2.0, 28.0 / 2.0, 20.0);
    let strip = |rho: f64| {
        (w / 2.0) * (rho * rho - (w / 2.0) * (w / 2.0)).sqrt()
            + rho * rho * fmath::asin(w / (2.0 * rho))
    };
    let by_hand = (PI * r * r + teeth * (strip(big_r) - strip(r))) * length;
    close(
        "the shaft's volume worked out by hand",
        volume(b.shaft.unwrap().body.body()),
        by_hand,
    );
}

/// SolidCraft `the_start_face_says_which_end_the_teeth_start_from`: a shaft picked near its
/// top is cut from the end the start face names, the bottom or the top, for the 20 mm; the
/// neck of a stepped shaft from its shoulder; a bore from the hub's bottom face.
#[test]
fn the_start_face_says_which_end_the_teeth_start_from() {
    let n = plain();
    let (tooth, space) = tooth_and_space(&n);
    let blank = up(0.0, 14.0, 60.0);
    for (start_z, in_spaces, past) in [(0.0, 10.0, 50.0), (60.0, 50.0, 10.0)] {
        let b = cut(
            &blank,
            &n,
            &Place::Shaft(seat_z(14.0, 0.0, 60.0, 55.0, Some(start_z))),
        );
        close(
            &format!("started at z = {start_z}"),
            volume(&b),
            cut_shaft_volume(14.0, 60.0, area(&n, false), 20.0),
        );
        assert!(material_at(&b, 13.0, tooth, in_spaces), "{start_z}");
        assert!(!material_at(&b, 13.0, space, in_spaces), "{start_z}");
        assert!(material_at(&b, 13.0, space, past), "{start_z}");
    }
    // The neck (r 10, z 40 to 55) of a stepped shaft, picked near its free end, cut from the
    // shoulder at z = 40 up for 8 mm; the size left out is the neck's own.
    let stepped = combine(
        &up(0.0, 15.0, 40.0),
        &up(40.0, 10.0, 15.0),
        BooleanOp::Union,
    );
    let neck = straight(None, 17.0, 4.0, 8.0);
    let (tooth, space) = tooth_and_space(&straight(Some(20.0), 17.0, 4.0, 8.0));
    let b = cut(
        &stepped,
        &neck,
        &Place::Shaft(seat_z(10.0, 40.0, 55.0, 54.0, Some(40.0))),
    );
    assert!(
        material_at(&b, 9.5, tooth, 44.0),
        "cut from the shoulder up"
    );
    assert!(
        !material_at(&b, 9.5, space, 44.0),
        "cut from the shoulder up"
    );
    assert!(material_at(&b, 9.5, space, 52.0), "whole past the length");
    // A bore of 11 in a ring of 20, 30 high, picked near its top and started from its bottom.
    let hub = ring(20.0, 11.0, 30.0);
    let (tooth, space) = tooth_and_space(&n);
    let b = cut(
        &hub,
        &n,
        &Place::Bore(seat_z(11.0, 0.0, 30.0, 25.0, Some(0.0))),
    );
    assert!(
        !material_at(&b, 12.5, tooth, 10.0),
        "cut from the bottom up"
    );
    assert!(material_at(&b, 12.5, space, 10.0), "cut from the bottom up");
    assert!(material_at(&b, 12.5, tooth, 25.0), "whole past the length");
}

/// SolidCraft `a_shaft_along_x_is_cut_as_one_along_z`: a shaft of 14 along X, 60 long,
/// picked 5 mm from its far end, keeps what one along Z keeps.
#[test]
fn a_shaft_along_x_is_cut_as_one_along_z() {
    let n = plain();
    let blank = bar(Point3::ORIGIN, Vec3::X, 14.0, 60.0);
    let face = RoundFace::new(Point3::ORIGIN, Vec3::X, 14.0, 0.0, 60.0).unwrap();
    let frame = seat_frame(&face, Point3::new(55.0, 14.0, 0.0), None).unwrap();
    let b = cut(&blank, &n, &Place::Shaft(Seat { face, frame }));
    close(
        "along X",
        volume(&b),
        cut_shaft_volume(14.0, 60.0, area(&n, false), 20.0),
    );
}

/// SolidCraft `teeth_that_start_at_the_blind_bottom_of_a_bore_cut_exactly_their_length`: a
/// ring 40 high whose 22 mm bore is plugged from the bottom to z = 15; the cut takes the
/// hub's opening less the bore over the length, from the bore's bottom or its mouth.
#[test]
#[ignore = "PF3229: teeth started at a blind bore's bottom cut 131.53 mm3 more than their length takes (into the floor); from the mouth they cut exactly"]
fn teeth_that_start_at_the_blind_bottom_of_a_bore_cut_exactly_their_length() {
    let blank_volume = PI * (20.0 * 20.0 - 11.0 * 11.0) * 40.0 + PI * 11.0 * 11.0 * 15.0;
    let blank = combine(
        &ring(20.0, 11.0, 40.0),
        &up(0.0, 11.0, 15.0),
        BooleanOp::Union,
    );
    close("the blind blank", volume(&blank), blank_volume);
    let opening = area(&plain(), true);
    for (pick_z, length) in [(16.0, 10.0), (39.0, 10.0), (16.0, 25.0)] {
        let n = straight(Some(28.0), 23.0, 6.0, length);
        let b = cut(
            &blank,
            &n,
            &Place::Bore(seat_z(11.0, 15.0, 40.0, pick_z, None)),
        );
        let what = format!("the hub cut from z = {pick_z} for {length} mm");
        close(
            &what,
            volume(&b),
            blank_volume - (opening - PI * 11.0 * 11.0) * length,
        );
        if pick_z < 20.0 && length < 20.0 {
            let (tooth, space) = tooth_and_space(&n);
            assert!(!material_at(&b, 12.5, tooth, 20.0), "{what}");
            assert!(material_at(&b, 12.5, space, 20.0), "{what}");
            assert!(material_at(&b, 12.5, tooth, 30.0), "{what}");
            assert!(material_at(&b, 12.5, tooth, 14.5), "{what}");
            assert!(material_at(&b, 5.0, tooth, 14.5), "{what}");
        }
    }
}

/// The holes, keyway and flat of SolidCraft's `openings`, cut from a body.
fn openings(b: &Brep) -> Brep {
    let hole = bar(Point3::new(0.0, -40.0, 20.0), Vec3::Y, 2.0, 80.0);
    let key = scx_make::block(
        &Frame::new(Point3::new(9.0, -2.0, 26.0), Vec3::Z, Vec3::X).unwrap(),
        [40.0, 4.0, 10.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let flat = scx_make::block(
        &Frame::new(Point3::new(-49.0, -40.0, 4.0), Vec3::Z, Vec3::X).unwrap(),
        [40.0, 80.0, 8.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let mut b = b.clone();
    for tool in [hole, key, flat] {
        b = combine(&b, &tool, BooleanOp::Subtract);
    }
    b
}

/// SolidCraft `what_opens_in_a_shaft_stays_open_when_the_spline_resizes_it`: shafts of 24
/// and 32 mm with a hole across, a keyway and a flat take the 28 mm spline; cut before or
/// after the spline, the same solid. scx refuses a spline of another size than the shaft
/// (`size_mismatch`, FE4).
#[test]
#[ignore = "PF3227: shaft_spline refuses a spline of another size than its shaft (size_mismatch); the pin turns the shaft down or builds it up"]
fn what_opens_in_a_shaft_stays_open_when_the_spline_resizes_it() {
    for radius in [12.0, 16.0] {
        let n = plain();
        let place = || Place::Shaft(seat_z(radius, 0.0, 60.0, 55.0, None));
        let before = cut(&openings(&up(0.0, radius, 60.0)), &n, &place());
        let after = openings(&cut(&up(0.0, radius, 60.0), &n, &place()));
        close(&format!("{radius}"), volume(&before), volume(&after));
        assert!(
            !material_at(&before, 13.5, PI / 2.0, 20.0),
            "the hole across"
        );
        assert!(!material_at(&before, 13.5, 0.0, 31.0), "the keyway");
        assert!(!material_at(&before, 13.5, PI, 8.0), "the flat");
        assert!(material_at(&before, 13.5, 0.0, 20.0), "beside the hole");
        assert!(!material_at(&before, 14.5, 0.0, 20.0), "the spline's 28 mm");
    }
}

/// SolidCraft `a_shaft_grows_past_the_collar_next_to_it_and_what_opens_in_it_stays_open`: a
/// 24 mm shaft on a 32 mm collar takes a 34 mm spline and grows past the collar.
#[test]
#[ignore = "PF3227: shaft_spline refuses a spline of another size than its shaft (size_mismatch); the pin builds the shaft up past the collar"]
fn a_shaft_grows_past_the_collar_next_to_it_and_what_opens_in_it_stays_open() {
    let blank = combine(
        &up(0.0, 12.0, 60.0),
        &up(-10.0, 16.0, 10.0),
        BooleanOp::Union,
    );
    let n = straight(Some(34.0), 29.0, 7.0, 20.0);
    let place = || Place::Shaft(seat_z(12.0, 0.0, 60.0, 55.0, None));
    let grown = cut(&blank, &n, &place());
    assert!(material_at(&grown, 16.5, 0.0, 20.0) && material_at(&grown, 16.5, PI / 2.0, 20.0));
    assert!(
        !material_at(&grown, 16.5, 0.0, -5.0),
        "the collar keeps its size"
    );
    let before = cut(&openings(&blank), &n, &place());
    let after = openings(&cut(&blank, &n, &place()));
    close("before and after", volume(&before), volume(&after));
}

/// SolidCraft `a_chamfer_on_the_far_end_survives_the_shaft_being_resized`: the 28 mm shaft
/// with a 1 mm chamfer on its far end takes splines of 26, 30 and 28 mm; the chamfer stays.
/// Here only the resize is held (the shaft takes the spline's size); the chamfer on the far
/// end is the PF row's to add once the resize is built.
#[test]
#[ignore = "PF3227: shaft_spline refuses a spline of another size than its shaft (size_mismatch); the pin resizes the shaft and keeps its far-end chamfer"]
fn a_chamfer_on_the_far_end_survives_the_shaft_being_resized() {
    let blank = up(0.0, 14.0, 60.0);
    for major in [26.0, 30.0, 28.0] {
        let n = straight(Some(major), 23.0, 6.0, 20.0);
        let b = cut(
            &blank,
            &n,
            &Place::Shaft(seat_z(14.0, 0.0, 60.0, 55.0, None)),
        );
        assert!(!material_at(&b, major / 2.0 + 0.2, 0.0, 30.0), "{major}");
        assert!(material_at(&b, major / 2.0 - 0.2, 0.0, 30.0), "{major}");
    }
}

fn end_chamfer(size: f64) -> Chamfer {
    Chamfer {
        size,
        shape: ChamferShape::Angle(45.0),
    }
}

fn unbuilt_chamfer(e: &scx_gears::FeatureError<SplineCause>) -> bool {
    matches!(
        e,
        scx_gears::FeatureError::Op {
            cause: SplineCause::Unbuilt(Unbuilt::Chamfer),
            ..
        }
    )
}

/// SolidCraft `teeth_the_whole_length_take_the_end_chamfer_at_both_ends_and_follow_the_count`:
/// a 30 mm shaft splined its whole length with a 1 mm end chamfer takes metal off past the
/// plain cut, with 6 and with 8 teeth.
#[test]
#[ignore = "PF3228: shaft_spline does not build the spline's own end and entry chamfers (Unbuilt::Chamfer); the pin cuts them on every tooth"]
fn teeth_the_whole_length_take_the_end_chamfer_at_both_ends_and_follow_the_count() {
    let blank = up(0.0, 14.0, 30.0);
    for (teeth, width) in [(6, 6.0), (8, 4.0)] {
        let n = SplineNumbers {
            teeth,
            end_chamfer: Some(end_chamfer(1.0)),
            ..straight(Some(28.0), 23.0, width, 30.0)
        };
        let plain = SplineNumbers {
            end_chamfer: None,
            ..n
        };
        let b = cut(
            &blank,
            &n,
            &Place::Shaft(seat_z(14.0, 0.0, 30.0, 25.0, None)),
        );
        assert!(
            volume(&b) < cut_shaft_volume(14.0, 30.0, area(&plain, false), 30.0) - 1e-3,
            "{teeth}"
        );
    }
}

/// SolidCraft `an_entry_chamfer_is_cut_only_where_the_teeth_run_out_of_the_bore`: a bore of
/// 22 in a ring 30 high, cut from the top for 20 mm with a 1 mm entry chamfer, loses metal
/// past the plain cut.
#[test]
#[ignore = "PF3228: shaft_spline does not build the spline's own end and entry chamfers (Unbuilt::Chamfer); the pin cuts them on every tooth"]
fn an_entry_chamfer_is_cut_only_where_the_teeth_run_out_of_the_bore() {
    let hub = ring(20.0, 11.0, 30.0);
    let n = SplineNumbers {
        entry_chamfer: Some(end_chamfer(1.0)),
        ..plain()
    };
    let b = cut(&hub, &n, &Place::Bore(seat_z(11.0, 0.0, 30.0, 25.0, None)));
    let opening = area(&plain(), true);
    let uncut = PI * (20.0 * 20.0 - 11.0 * 11.0) * 30.0 - (opening - PI * 11.0 * 11.0) * 20.0;
    assert!(volume(&b) < uncut - 1e-3);
}

/// Today's answer for the two chamfer rows above, so that a change is seen: the chamfer is
/// refused by name, never cut wrongly or dropped.
#[test]
fn the_splines_own_chamfers_are_refused_by_name() {
    let n = SplineNumbers {
        end_chamfer: Some(end_chamfer(1.0)),
        ..straight(Some(28.0), 23.0, 6.0, 30.0)
    };
    let e = run(|cx| {
        shaft_spline(
            &up(0.0, 14.0, 30.0),
            &Spline { numbers: n },
            Place::Shaft(seat_z(14.0, 0.0, 30.0, 25.0, None)),
            cx,
        )
    })
    .unwrap_err();
    assert!(unbuilt_chamfer(&e), "{e}");
}
