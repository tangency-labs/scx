// Written for solidcorex. Apache-2.0.
//! A lens thinner than the resolution at a touch point that a Boolean leaves out is named and
//! recorded (PF2819; the 12-10 sub-resolution ruling (a), (d)), as PF2783's films are: the
//! faces at the touch carry a [`WarningKind::FeatureRemoved`] warning, and the result records
//! the lens's footprint area and the bound `area x resolution` it puts on the volume
//! ([`Brep::removed`]). Every volume and area is judged against a closed form, never the pin.
//!
//! The tool is two lumps: one held whole inside the part, and one dipping `h` (1e-6, 5e-6)
//! into the part's surface at a touch. Their common part is the first lump and a lens `h`
//! thick, which stage 4 reads as the surfaces touching; the first lump keeps solid of the
//! lens's kind in the result, so the guard passes it, and the lens is left out (`Opened`).
//!
//! - A plate and a ball r 2 dipping into its top: the lens's footprint is the cap's,
//!   `2 pi r h`; the result is the inner ball, off the truth by the cap's volume
//!   `pi h^2 (3r - h) / 3`, within the bound.
//! - A cylinder r 3 and a cylinder r 2 crossing square above it, dipping into it: the
//!   relative curvature differs by direction (`1 / r_b` along the part's axis, `1 / r_a`
//!   along the tool's), so the footprint is an ellipse, to second order of area
//!   `2 pi h sqrt(r_a r_b)`.
//! - The same crossing at 30 degrees between the axes (PF2874): the footprint is the ellipse
//!   of the form `n_a n_a^T / r_a + n_b n_b^T / r_b` (`n` each rod's normal across its axis in
//!   the tangent plane), of determinant `sin^2(30) / (r_a r_b)`, so of area
//!   `2 pi h sqrt(r_a r_b) / sin 30`. Stage 4 refused it `Unresolved` before.
//! - A torus (10, 3) and a ball r 2 dipping into its outer equator from outside: the torus's
//!   curvatures there are `1 / 3` along the tube and `1 / 13` around the axis, so the
//!   footprint is `2 pi h / sqrt(k1 k2)` with `k1 = 1 / 2 + 1 / 3`, `k2 = 1 / 2 + 1 / 13`. And
//!   into its inner equator from the hole (PF2875), where the torus curves away around the
//!   axis: `k2 = 1 / 2 - 1 / 7`. There the ball's seam and the torus's seam meridian both run
//!   through the touch, which stage 4 dropped as their stage-3 point, losing the lens unread.
//! - Alone, with no first lump to keep the result's solid, a lens of crossed rods at any
//!   angle, or of the ball at the torus's inner equator, is all the intersection is: gone
//!   (Brett 12-12, PF3173; refused `ThinnerThanResolution` under the 12-10 ruling's (c) until
//!   then), so the intersection is empty, the lens named and recorded with a bound covering
//!   its volume, to second order half its footprint times `h`; apart by a hair, the
//!   intersection is empty and nothing is named. United or one less the other, the
//!   inner-equator ball builds the closed forms' volumes.
//! - Standing `h` apart (no lens), or overlapping past the resolution (the lens built),
//!   nothing is recorded.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere, torus};

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(
        &frame(c, Vec3::Z, Vec3::X),
        Length::from_mm(r),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn rod(o: [f64; 3], along: Vec3, r: f64, h: f64) -> Brep {
    let side = along.cross(Vec3::Z);
    let x = if side.length() > 0.0 { side } else { Vec3::X };
    cylinder(
        &frame(o, along, x),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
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

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    done
}

/// The two lumps of the tool, united.
fn lumps(inner: &Brep, dipping: &Brep) -> Brep {
    run(inner, dipping, BooleanOp::Union).body
}

/// The one lens recorded: `Opened`, its area within `rel` of `area` and not under it less
/// that, its bound `area x zone`, covering `lost` (the lens's volume); the faces named.
fn one_lens(done: &Done<NoItems>, area: f64, rel: f64, lost: f64, tag: &str) {
    let zone = Document::default().resolution().zone().mm();
    let [r] = done.body.removed() else {
        panic!("{tag}: removed {:?}", done.body.removed());
    };
    assert_eq!(r.how, Removal::Opened, "{tag}");
    assert!(
        (r.area - area).abs() <= rel * area,
        "{tag}: area {} against {area}",
        r.area
    );
    assert!((r.bound - r.area * zone).abs() <= 1e-15 * r.bound, "{tag}");
    assert!(
        lost <= r.bound,
        "{tag}: lens {lost} against bound {}",
        r.bound
    );
    let named: Vec<Removal> = done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect();
    assert!(
        !named.is_empty() && named.iter().all(|&h| h == Removal::Opened),
        "{tag}: {named:?}"
    );
}

#[test]
fn a_lens_left_out_at_a_ball_dipping_into_a_plate_is_recorded() {
    let plate = block(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        [20.0, 10.0, 5.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let r = 2.0;
    let inner_v = 4.0 / 3.0 * PI * r * r * r;
    for h in [1e-6, 5e-6] {
        let tool = lumps(
            &ball([5.0, 5.0, 2.5], r),
            &ball([12.0, 5.0, 5.0 + r - h], r),
        );
        let cap = PI * h * h * (3.0 * r - h) / 3.0;
        for (a, b, tag) in [
            (&plate, &tool, "plate * tool"),
            (&tool, &plate, "tool * plate"),
        ] {
            let done = run(a, b, BooleanOp::Intersect);
            let v = volume(&done.body);
            assert!((v - inner_v).abs() <= 1e-9 * inner_v, "{tag} {h}: {v}");
            one_lens(&done, 2.0 * PI * r * h, 1e-6, cap, &format!("{tag} {h}"));
        }
    }
}

#[test]
fn a_lens_left_out_between_crossed_cylinders_is_recorded() {
    // Square to each other, both turned 30 degrees about z off the axes, so the relative
    // curvature is read off no axis of the tangent plane's frame.
    let (ra, rb, turn) = (3.0, 2.0, PI / 6.0);
    let along_a = Vec3::new(turn.cos(), turn.sin(), 0.0);
    let along_b = Vec3::new(-turn.sin(), turn.cos(), 0.0);
    let part = rod([-5.0 * along_a.x, -5.0 * along_a.y, 0.0], along_a, ra, 10.0);
    for h in [1e-6, 5e-6] {
        let z = ra + rb - h;
        let o = [-2.0 * along_b.x, -2.0 * along_b.y, z];
        let tool = lumps(&ball([0.0; 3], 1.0), &rod(o, along_b, rb, 4.0));
        // Second order the gap is `h - u^2 / (2 rb) - w^2 / (2 ra)`, `u` along the part's
        // axis and `w` along the tool's: the footprint is that ellipse, of area
        // `2 pi h sqrt(ra rb)`, and the lens the paraboloid's volume, half its area times `h`.
        let area = 2.0 * PI * h * (ra * rb).sqrt();
        let lens = 0.5 * area * h;
        let done = run(&part, &tool, BooleanOp::Intersect);
        let v = volume(&done.body);
        let ball_v = 4.0 / 3.0 * PI;
        assert!((v - ball_v).abs() <= 1e-9 * ball_v, "{h}: {v}");
        one_lens(&done, area, 1e-6, lens, &format!("crossed {h}"));
    }
}

#[test]
fn a_lens_left_out_where_a_ball_dips_into_a_torus_is_recorded() {
    let ring = ring();
    let rb = 2.0;
    let inner_v = 4.0 / 3.0 * PI;
    for h in [1e-6, 5e-6] {
        let tool = lumps(
            &ball([-10.0, 0.0, 0.0], 1.0),
            &ball([13.0 + rb - h, 0.0, 0.0], rb),
        );
        let (k1, k2) = (1.0 / rb + 1.0 / 3.0, 1.0 / rb + 1.0 / 13.0);
        let area = 2.0 * PI * h / (k1 * k2).sqrt();
        let done = run(&ring, &tool, BooleanOp::Intersect);
        let v = volume(&done.body);
        assert!((v - inner_v).abs() <= 1e-9 * inner_v, "{h}: {v}");
        one_lens(&done, area, 1e-6, 0.5 * area * h, &format!("torus {h}"));
    }
}

#[test]
fn surfaces_apart_or_a_lens_past_the_resolution_record_nothing() {
    let plate = block(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        [20.0, 10.0, 5.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let r = 2.0;
    // Apart by a hair: no lens; dipping 2e-5: the lens is built.
    for h in [-1e-6, -5e-6, 2e-5] {
        let tool = lumps(
            &ball([5.0, 5.0, 2.5], r),
            &ball([12.0, 5.0, 5.0 + r - h], r),
        );
        let done = run(&plate, &tool, BooleanOp::Intersect);
        assert!(
            done.body.removed().is_empty(),
            "{h}: {:?}",
            done.body.removed()
        );
    }
    // Two balls a hair apart or overlapping, united or one less the other: no lens left
    // out (the overlap's lens is solid beside solid, a face moved within the resolution).
    // United while overlapping, they are welded (PF2785) and the weld records the crevice it
    // closes round the neck, one `Closed` removal (thin_lens
    // `a_weld_names_and_records_the_crevice_it_closes`), not a lens.
    for g in [1e-6, -1e-6] {
        let a = ball([0.0; 3], 5.0);
        let b = ball([10.0 + g, 0.0, 0.0], 5.0);
        for op in [BooleanOp::Union, BooleanOp::Subtract] {
            let done = run(&a, &b, op);
            let removed = done.body.removed();
            if g < 0.0 && op == BooleanOp::Union {
                assert!(
                    matches!(removed, [r] if r.how == Removal::Closed),
                    "{g} {op:?}: {removed:?}"
                );
            } else {
                assert!(removed.is_empty(), "{g} {op:?}");
            }
        }
    }
}

#[test]
fn a_lens_left_out_between_cylinders_crossed_at_a_slant_is_recorded() {
    let (ra, rb, slant) = (3.0, 2.0, PI / 6.0);
    let along_b = Vec3::new(slant.cos(), slant.sin(), 0.0);
    let part = rod([-5.0, 0.0, 0.0], Vec3::X, ra, 10.0);
    for h in [1e-6, 5e-6] {
        let z = ra + rb - h;
        let o = [-4.0 * along_b.x, -4.0 * along_b.y, z];
        let tool = lumps(&ball([0.0; 3], 1.0), &rod(o, along_b, rb, 8.0));
        let area = 2.0 * PI * h * (ra * rb).sqrt() / slant.sin();
        let done = run(&part, &tool, BooleanOp::Intersect);
        let v = volume(&done.body);
        let ball_v = 4.0 / 3.0 * PI;
        assert!((v - ball_v).abs() <= 1e-9 * ball_v, "{h}: {v}");
        one_lens(&done, area, 1e-6, 0.5 * area * h, &format!("slant {h}"));
    }
}

fn ring() -> Brep {
    torus(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        Length::from_mm(10.0),
        Length::from_mm(3.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

#[test]
fn a_lens_left_out_where_a_ball_dips_into_a_torus_from_its_hole_is_recorded() {
    let rb = 2.0;
    let inner_v = 4.0 / 3.0 * PI;
    for h in [1e-6, 5e-6] {
        let tool = lumps(
            &ball([-10.0, 0.0, 0.0], 1.0),
            &ball([7.0 - rb + h, 0.0, 0.0], rb),
        );
        let (k1, k2) = (1.0 / rb + 1.0 / 3.0, 1.0 / rb - 1.0 / 7.0);
        let area = 2.0 * PI * h / (k1 * k2).sqrt();
        let done = run(&ring(), &tool, BooleanOp::Intersect);
        let v = volume(&done.body);
        assert!((v - inner_v).abs() <= 1e-9 * inner_v, "{h}: {v}");
        one_lens(&done, area, 1e-6, 0.5 * area * h, &format!("inner {h}"));
    }
}

/// `a ∩ b` is a lens alone, gone (PF3173): empty, named, recorded over `lost`.
fn lens_gone(a: &Brep, b: &Brep, lost: f64, tag: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done =
        boolean(a, b, BooleanOp::Intersect, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    crate::x::gone(&done, lost, tag);
}

#[test]
fn a_lens_alone_is_gone_at_any_crossing_or_from_the_hole() {
    let (ra, rb) = (3.0, 2.0);
    let part = rod([-10.0, 0.0, 0.0], Vec3::X, ra, 20.0);
    for deg in [10.0_f64, 30.0, 45.0, 60.0, 90.0] {
        let t = deg.to_radians();
        let along = Vec3::new(t.cos(), t.sin(), 0.0);
        for h in [1e-6, 5e-6, -1e-6] {
            let o = [-10.0 * along.x, -10.0 * along.y, ra + rb - h];
            let tool = rod(o, along, rb, 20.0);
            if h > 0.0 {
                // The footprint `2 pi h sqrt(ra rb) / sin t`, the lens half that times `h`.
                let area = 2.0 * PI * h * (ra * rb).sqrt() / t.sin();
                lens_gone(&part, &tool, 0.5 * area * h, &format!("rods {deg} {h}"));
            } else {
                let done = run_raw(&part, &tool);
                assert_eq!(done, 0, "rods {deg} {h}");
            }
        }
    }
    let torus_v = 2.0 * PI * PI * 10.0 * 9.0;
    let ball_v = 4.0 / 3.0 * PI * 8.0;
    // The ball's seam through the touch (its frame's x along the torus's), and turned off it.
    for x in [Vec3::X, Vec3::Y] {
        for h in [1e-6, 5e-6, -1e-6] {
            let b = sphere(
                &frame([7.0 - rb + h, 0.0, 0.0], Vec3::Z, x),
                Length::from_mm(rb),
                &Document::default(),
            )
            .unwrap()
            .body;
            let tag = format!("inner {x:?} {h}");
            if h > 0.0 {
                let (k1, k2) = (1.0 / rb + 1.0 / 3.0, 1.0 / rb - 1.0 / 7.0);
                let area = 2.0 * PI * h / (k1 * k2).sqrt();
                lens_gone(&ring(), &b, 0.5 * area * h, &tag);
            } else {
                assert_eq!(run_raw(&ring(), &b), 0, "{tag}");
            }
            let united = volume(&run(&ring(), &b, BooleanOp::Union).body);
            assert!(
                (united - torus_v - ball_v).abs() <= 1e-9 * torus_v,
                "{tag}: {united}"
            );
            let less = volume(&run(&ring(), &b, BooleanOp::Subtract).body);
            assert!((less - torus_v).abs() <= 1e-9 * torus_v, "{tag}: {less}");
        }
    }
}

/// The faces of an intersection that may be empty (no contract: an empty body breaks it).
fn run_raw(a: &Brep, b: &Brep) -> usize {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
        .faces()
        .count()
}
