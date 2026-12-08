// Written for solidcorex. Apache-2.0.
//! Row PF2305 (found for PF1972): a boss of radius 6 and height `h` stands on a 60 x 60 x 10
//! plate's corner, its axis on the corner's vertical edge (30, 30), so a quarter of it stands on
//! the plate. Its foot on the plate is a quarter arc ending on the plate's sides `x = 30` and
//! `y = 30`, planes through the axis. A concave round of radius `r > h` there is wider than the
//! boss is tall: the pin rolls its ball on the plate and the boss's sharp top rim (its edge
//! support, the edge roll of `on_edge`), the centre `(6 + sqrt(r^2 - (r - h)^2), r)` in the
//! meridian, the round the torus the ball's arc from its foot on the plate to the rim sweeps,
//! the wall under it taken whole, the round ended on the plate's sides. The face records what
//! the ball touches: the plate and the rim edge (`MadeBlend::OnEdge`, ruled 12-08).
//!
//! Truth: what is added is the section between the wall, the plate and the ball's arc turned
//! a quarter turn, `pi / 4 \int ((rc - sqrt(r^2 - u^2))^2 - 6^2) du` over the depth `u` below
//! the ball's centre from `r - h` to `r` (Pappus; the closed form below). The pin's answers
//! (3.805276946543 and 16.005807842179 added, 11 faces, check valid) agree with it to 1e-11.
//! The whole boss (the boss's foot a closed circle) is `foot_past_top`'s, where scx departs from
//! the pin's refusal (PF1865).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, MadeBlend, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{ExactRound, Section};
use scx_testkit::bodies::made;

const BOSS: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate with the boss of height `h` on its corner, and the boss's foot on the plate.
fn boss_on_the_corner(h: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let f = Frame::new(Point3::new(30.0, 30.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let boss = made::cylinder(&f, mm(BOSS), mm(h), &doc).unwrap().body;
    let body = boolean(
        &plate,
        &boss,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the foot: the arc at the plate's top through the quarter's middle
    let a = 225.0_f64.to_radians();
    let q = Point3::new(
        30.0 + BOSS * fmath::cos(a),
        30.0 + BOSS * fmath::sin(a),
        0.0,
    );
    let foot: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            matches!(curve, Curve::Circle(_))
                && (0..=64).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                    (curve.point(t) - q).length() < 1e-9
                })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(foot.len(), 1, "one foot arc");
    (body, foot[0])
}

/// What the round adds (module docs).
fn added(h: f64, r: f64) -> f64 {
    let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
    let (a, b) = (r - h, r);
    // the integral of sqrt(r^2 - u^2)
    let f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    0.25 * PI
        * ((rc * rc + r * r - BOSS * BOSS) * (b - a)
            - (b * b * b - a * a * a) / 3.0
            - 2.0 * rc * (f(b) - f(a)))
}

#[test]
fn the_pin_s_answers_for_what_the_rim_roll_adds_hold() {
    // the pin's volumes less its part's (12-08, pin ba1011fe0d)
    for (h, r, pin) in [
        (1.0, 1.5, 36116.902612475773 - 36113.097335529237),
        (2.0, 3.0, 36242.200478900646 - 36226.194671058460),
    ] {
        let truth = added(h, r);
        assert!(
            (truth - pin).abs() < 1e-10,
            "h {h} r {r}: {truth} against the pin's {pin}"
        );
    }
}

#[test]
fn a_root_round_past_a_corner_boss_s_height_rolls_on_its_rim() {
    let doc = Document::default();
    for (h, r) in [(1.0, 1.5), (2.0, 3.0)] {
        let (body, foot) = boss_on_the_corner(h);
        let before = vol(&body);
        let ask = BlendAsk {
            edges: vec![foot],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = blend(&body, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
        let out = &got.done.body;
        let report = scx_check::check(out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "h {h} r {r}: {report:?}");
        assert!(report.list.is_empty(), "h {h} r {r}: {report:?}");
        let (truth, diff) = (added(h, r), vol(out) - before);
        assert!(
            (diff - truth).abs() < 1e-9,
            "h {h} r {r}: added {diff}, truth {truth}"
        );
        // the pin's 11 less its wall split at the cylinder's seam
        assert_eq!(out.faces().count(), 10, "h {h} r {r}");
        // the face's definition: the ball on the plate and the boss's top rim
        let [m] = got.made.as_slice() else {
            panic!("h {h} r {r}: {:?}", got.made);
        };
        let MadeBlend::OnEdge(roll) = m.blend() else {
            panic!("h {h} r {r}: {:?}", m.blend());
        };
        assert!(m.blend().rolled().is_none());
        let Curve::Circle(rim) = roll.rim_curve() else {
            panic!("h {h} r {r}: {:?}", roll.rim_curve());
        };
        assert!((rim.radius().mm() - BOSS).abs() < 1e-12);
        assert!((rim.frame().origin().z - h).abs() < 1e-12);
        let ExactRound::Torus(t) = roll.round() else {
            panic!("h {h} r {r}: {:?}", roll.round());
        };
        let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
        assert!((t.major().mm() - rc).abs() < 1e-9, "{t:?}");
        assert!((t.minor().mm() - r).abs() < 1e-12, "{t:?}");
        assert!(matches!(
            roll.support().surface(),
            scx_surface::Surface::Plane(_)
        ));
    }
}
