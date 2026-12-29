// Written for solidcorex. Apache-2.0.
//! A ball inscribed in a cone within the resolution (PF3112): a 45-degree frustum about z
//! (base radius 12 at z = 0, top radius 2 at z = 10) and a cone to its apex (base 10, height
//! 10), less a ball on their axis at z = 5 of the inscribed radius (`7 / sqrt 2`, `5 / sqrt 2`)
//! plus `dr`. Under the 1e-5 resolution.
//!
//! A ball larger by `dr` crosses the wall in two circles `2 sqrt(2 r dr)`-ish apart along it,
//! a band of the ball outside the cone between them: the shell less the ball falls into two
//! pieces. scx read the line into the ball's circle no deeper than the tolerance as one touch
//! and built the two pieces joined along it, Full-dirty (`VertexNotManifold`,
//! `EdgesWithinCoincidence`). The pin intersects the cone's boundary line with the ball's
//! great circle with no contact tolerance (`Sphere::intersect_with_cone`): two circles, two
//! pieces, valid. A ball smaller by `dr` (or exactly inscribed) touches the wall along one
//! circle, a wall under the resolution pinched to an edge of four fins (PF3319): scx refused
//! it `ThinnerThanResolution` (its spread along a circle was unbounded) and, once built, left
//! the four-fin circle's order undecided (a ball's collapsed pole edge stopped the tie
//! reading). The pin builds it valid at the cone's volume less the ball's.
//!
//! Volumes: the pin's answers where the ball stands out (1e-9 relative, the pin's to 13
//! digits); the closed form `V_cone - V_ball` where it is inside.
//!
//! A ball of the inscribed radius a hair off the axis (PF4383): within the approximation
//! tolerance (half the resolution) the pin reads it in the plane of the axis and the cone's
//! seam line (`Sphere::intersect_with_cone`). Off towards the seam it stands out of the wall
//! there and crosses it in two circles, a band of each surface between them within the
//! tolerance of the other; scx moved the ball onto the axis, read one touch, and built the
//! difference Full-dirty or refused it. Each band takes the class of the material just past it
//! (the pin's `band_witness`). Off along the seam's square, or past the approximation
//! tolerance, it meets the wall as one on the axis: the pin refuses that difference
//! (`Status(1001)`); scx builds it within the half tolerance and refuses it past.
//!
//! Not covered: a wall exactly the resolution thick (`dr = -1e-5`, refused as at the
//! resolution; the pin pinches it), and a ball off towards the seam past the approximation
//! tolerance (the pin's general intersector builds 5e-5 valid, 1e-5 not; scx refuses the
//! difference as thinner than the resolution).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, sphere};

fn frame(c: Point3) -> Frame {
    Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The frustum (`apex` false) or the apex cone less the ball `dr` past inscribed: Full-clean
/// at `want` (`None`: the closed form, the ball wholly inside, its wall pinched to a circle
/// of four fins).
fn less_ball(apex: bool, dr: f64, want: Option<f64>) {
    with_ball(apex, [0.0, 0.0], dr, BooleanOp::Subtract, want);
}

/// The frustum (`apex` false) or the apex cone `op` the ball `dr` past inscribed, its centre
/// `off` from the axis along x and y: Full-clean at `want` (`None`: the closed form, the ball
/// wholly inside, the difference's wall pinched to a circle of four fins).
fn with_ball(apex: bool, off: [f64; 2], dr: f64, op: BooleanOp, want: Option<f64>) {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let (radii, inscribed) = if apex {
        ([10.0, 0.0], 5.0)
    } else {
        ([12.0, 2.0], 7.0)
    };
    let shell = cone(
        &frame(Point3::ORIGIN),
        radii.map(Length::from_mm),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let r = inscribed / 2f64.sqrt() + dr;
    let ball = sphere(
        &frame(Point3::new(off[0], off[1], 5.0)),
        Length::from_mm(r),
        &doc,
    )
    .unwrap()
    .body;
    let [b, t] = radii;
    let (shell_volume, ball_volume) = (
        PI * 10.0 / 3.0 * (b * b + b * t + t * t),
        4.0 / 3.0 * PI * r * r * r,
    );
    let closed = match op {
        BooleanOp::Union => shell_volume,
        BooleanOp::Intersect => ball_volume,
        BooleanOp::Subtract => shell_volume - ball_volume,
    };
    let pinched = want.is_none() && op == BooleanOp::Subtract;
    let want = want.unwrap_or(closed);
    let tag = format!("apex {apex} off {off:?} dr {dr:e} {op:?}");
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done =
        boolean(&shell, &ball, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
    let body = &done.body;
    let contacts = if pinched {
        Contacts::Radial
    } else {
        Contacts::Refused
    };
    scx_check::contract(body, &mut cx, contacts)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: {:?} {:?}",
        found.list,
        found.undecided
    );
    let v = volume(body);
    assert!((v - want).abs() <= 1e-9 * want, "{tag}: {v} against {want}");
}

#[test]
fn a_cone_less_a_ball_a_hair_past_inscribed_falls_in_two() {
    for (apex, dr, pin) in [
        (false, 1e-7, 1293.2101413440166),
        (false, 1e-6, 1293.2098643448217),
        (false, 3e-6, 1293.2092489792835),
        (false, 1e-5, 1293.2070962790735),
        (true, 3e-6, 862.0769578234241),
    ] {
        less_ball(apex, dr, Some(pin));
    }
}

#[test]
fn a_cone_less_a_ball_a_hair_inside_keeps_its_wall_pinched_to_a_circle() {
    // The pin: 1293.2104800047255, 1293.2110957563884, 1293.2101721287083, 862.0779000118307.
    for (apex, dr) in [(false, -1e-6), (false, -3e-6), (false, 0.0), (true, -3e-6)] {
        less_ball(apex, dr, None);
    }
}

/// PF4383: the ball of the inscribed radius off towards the cone's seam (along x) by 1e-6,
/// 4e-6 and 5e-6 crosses the wall in two circles: each operation at the pin's volume. (The
/// pin's union keeps the cone's band and scx the ball's: the volumes agree to 2e-10.)
#[test]
fn a_ball_a_hair_off_a_cones_axis_towards_its_seam_crosses_it_in_a_band() {
    use BooleanOp::{Intersect, Subtract, Union};
    for (apex, off, op, pin) in [
        (false, 1e-6, Union, 1801.1797880581476),
        (false, 1e-6, Intersect, 507.9696159568679),
        (false, 1e-6, Subtract, 1293.2101721012798),
        (false, 4e-6, Union, 1801.1797880581471),
        (false, 4e-6, Intersect, 507.9696161488623),
        (false, 4e-6, Subtract, 1293.2101719092861),
        (false, 5e-6, Subtract, 1293.2101718220561),
        (true, 1e-6, Union, 1047.1975511965975),
        (true, 1e-6, Intersect, 185.1201224398229),
        (true, 1e-6, Subtract, 862.0774287567746),
        (true, 4e-6, Union, 1047.1975511965973),
        (true, 4e-6, Intersect, 185.1201225557264),
        (true, 4e-6, Subtract, 862.0774286408708),
    ] {
        with_ball(apex, [off, 0.0], 0.0, op, Some(pin));
    }
}

/// PF4383: the ball off along the seam's square (y), or away from the seam (-x), within the
/// approximation tolerance meets the wall as one on the axis: inside it, touching it along a
/// circle. The pin builds the union and the intersection and refuses the difference
/// (`Status(1001)`); scx builds all three, the closed forms.
#[test]
fn a_ball_a_hair_off_a_cones_axis_away_from_its_seam_touches_it_in_a_circle() {
    for (apex, off) in [
        (false, [0.0, 1e-6]),
        (false, [0.0, 4e-6]),
        (false, [-1e-6, 0.0]),
        (true, [0.0, 1e-6]),
        (true, [-5e-6, 0.0]),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            with_ball(apex, off, 0.0, op, None);
        }
    }
}

/// PF11324: a ball 2e-6 past the inscribed radius with its centre 9e-6 off the cone's axis stands out of
/// the wall by more than that on one side and inside it on the other. The section puts it on the axis, and
/// each operation is right for the ball moved there, by less than the resolution. (Off towards the seam or
/// away from it by more than half the resolution the cut fails before any band is read.)
#[test]
fn a_ball_farther_off_the_axis_than_it_stands_out_is_the_ball_on_the_axis() {
    use BooleanOp::{Intersect, Subtract, Union};
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let shell = cone(
        &frame(Point3::ORIGIN),
        [12.0, 2.0].map(Length::from_mm),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let r = 7.0 / 2f64.sqrt() + 2e-6;
    let run = |off: [f64; 2], op: BooleanOp| {
        let at = frame(Point3::new(off[0], off[1], 5.0));
        let ball = sphere(&at, Length::from_mm(r), &doc).unwrap().body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&shell, &ball, op, &mut cx)
            .unwrap_or_else(|e| panic!("{off:?} {op:?}: {e:?}"))
            .body;
        let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "{off:?} {op:?}: {:?}", found.list);
        volume(&body)
    };
    // the wall's ring the two disagree on, a resolution thick
    let ring = 2.0 * PI * r * 2.0 * (2.0 * r * 1.1e-5).sqrt() * 1e-5;
    for op in [Union, Intersect, Subtract] {
        let on = run([0.0, 0.0], op);
        for off in [[0.0, 9e-6], [0.0, -9e-6]] {
            let got = run(off, op);
            assert!((got - on).abs() <= ring, "{off:?} {op:?}: {got} for {on}");
        }
    }
}

/// PF10201: a ball of radius 5000 a hair past a rod of its radius crosses it in two circles
/// `sqrt(2 r past)` to either side of the one they touch along, 1e-3 to 0.2 here, and each operation
/// keeps an edge on both. The check follows the body on both.
#[test]
fn a_ball_a_hair_past_a_rod_of_its_radius_is_followed_on_both_circles() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let (r, mm) = (5000.0, Length::from_mm);
    for past in [1e-10, 1e-8, 5e-6] {
        let rod = scx_testkit::bodies::made::cylinder(
            &frame(Point3::new(0.0, 0.0, -2.0 * r)),
            mm(r),
            mm(4.0 * r),
            &doc,
        )
        .unwrap()
        .body;
        let ball = sphere(&frame(Point3::ORIGIN), mm(r + past), &doc)
            .unwrap()
            .body;
        let (all, round) = (4.0 * PI * r * r * r, 4.0 / 3.0 * PI * r * r * r);
        for (op, want) in [
            (BooleanOp::Union, all),
            (BooleanOp::Intersect, round),
            (BooleanOp::Subtract, all - round),
        ] {
            let tag = format!("past {past:e} {op:?}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done =
                boolean(&rod, &ball, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
            let half = (past * (2.0 * r + past)).sqrt();
            for side in [-half, half] {
                let on = |e: scx_brep::Edge<'_>| {
                    matches!(e.shape(), scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(c), ..
                    } if (c.frame().origin().z - side).abs() < 1e-3 * half)
                };
                assert!(done.body.edges().any(on), "{tag}: no edge at {side}");
            }
            let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
            assert!(
                found.is_clean() && found.undecided.is_empty(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let v = volume(&done.body);
            assert!((v - want).abs() <= 1e-8 * want, "{tag}: {v} against {want}");
        }
    }
}

/// PF11324: a hollow ball, its inner wall close under the bands it crosses the cone in. Each operation
/// is the whole ball's but for the hollow. The cone's band was classified by a point 2e-3 mm inside the
/// ball, past an inner wall nearer than that.
#[test]
fn a_hollow_ball_crosses_a_cone_in_a_band_however_thin_its_wall() {
    use BooleanOp::{Intersect, Subtract, Union};
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let mm = Length::from_mm;
    let run = |a: &Brep, b: &Brep, op: BooleanOp| {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(a, b, op, &mut cx)
            .map_err(|e| format!("{e:?}"))?
            .body;
        let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        if found.is_clean() {
            Ok(volume(&body))
        } else {
            Err(format!("{:?} {:?}", found.list, found.undecided))
        }
    };
    let shell = cone(&frame(Point3::ORIGIN), [mm(12.0), mm(2.0)], mm(10.0), &doc)
        .unwrap()
        .body;
    let mut wrong = Vec::new();
    for (off, dr) in [(1e-6, 0.0), (4e-6, 0.0), (0.0, 1e-6), (0.0, 3e-6)] {
        let at = frame(Point3::new(off, 0.0, 5.0));
        let r = 7.0 / 2f64.sqrt() + dr;
        let ball = sphere(&at, mm(r), &doc).unwrap().body;
        for wall in [1e-4, 5e-4, 1e-3, 1.9e-3, 3e-3] {
            let core = sphere(&at, mm(r - wall), &doc).unwrap().body;
            let hollow = boolean(
                &ball,
                &core,
                Subtract,
                &mut Cx::new(
                    &doc,
                    &Settings::new(),
                    &mut Scratch::new(),
                    &Stop::new(),
                    &NoTrace,
                ),
            )
            .unwrap()
            .body;
            let inner = volume(&core);
            for (op, sign) in [(Union, 0.0), (Intersect, -1.0), (Subtract, 1.0)] {
                let want = run(&shell, &ball, op).unwrap() + sign * inner;
                match run(&shell, &hollow, op) {
                    Ok(v) if (v - want).abs() <= 1e-7 => {}
                    got => wrong.push(format!(
                        "off {off:e} dr {dr:e} wall {wall:e} {op:?}: {got:?} for {want}"
                    )),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}
