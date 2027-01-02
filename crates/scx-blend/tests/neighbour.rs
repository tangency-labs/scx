// Written for solidcorex. Apache-2.0.
//! Row `BL28`'s truth: a round whose section reaches a face that is not one of its supports
//! is refused past the size where it first does, and a round that ends on a curved face (one
//! no plane parts from the round) builds without a crossing: `round` asks every pair of the
//! result, the round's neighbours too, which the room check leaves out (row `PF13345`).
//!
//! The slot: a 1 x 1 slot cut 2 mm into the end face `x = 20` of a 20 x 10 x 10 block, its
//! section the square `y` in [1, 2], `z` in [8.5, 9.5]; the round is on the top front edge
//! (`y = 0`, `z = 10`). The ball's centre runs `C(r) = (r, 10 - r)` in the section and the
//! arc first reaches the slot's corner `q = (1, 9.5)` at `|C(r) - q| = r`, the larger root of
//! `r^2 - 3 r + 1.25 = 0`: `r = 2.5`. Below it the round misses the slot, and the volume is
//! the block's less the slot's and the round's section `(1 - pi/4) r^2` over its 20 mm.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Breaker, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bx(lo: [f64; 3], d: [f64; 3]) -> Brep {
    made::block(
        &frame(lo),
        [mm(d[0]), mm(d[1]), mm(d[2])],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The edge on the line `y = 0`, `z = 10` that starts at `x = 0`.
fn front_top(body: &Brep) -> EdgeId {
    let found: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.y.abs() < 1e-9 && (m.z - 10.0).abs() < 1e-9).then_some((m.x, e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    found
        .iter()
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .expect("no top front edge")
        .1
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What a round of radius `r` on `edge` answers: the body built (checked against the
/// contract and for crossings) or the refusal.
fn round(b: &Brep, edge: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = [BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = blend(b, &ask, &mut cx)?.done.body;
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    let f = scx_check::faces_cross(&out, &mut cx).unwrap();
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    Ok(out)
}

fn slotted() -> Brep {
    minus(
        &bx([0.0, 0.0, 0.0], [20.0, 10.0, 10.0]),
        &bx([18.0, 1.0, 8.5], [3.0, 1.0, 1.0]),
    )
}

#[test]
fn a_round_whose_section_reaches_a_slot_in_its_end_face_is_refused_past_the_closed_form() {
    let body = slotted();
    let edge = front_top(&body);
    let fit = (3.0 + 2.0) / 2.0;
    let area = |r: f64| (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    // under the fit the round misses the slot and builds, its volume in closed form
    let r = fit - 0.1;
    let built = round(&body, edge, r).unwrap();
    let want = 2000.0 - 2.0 - 20.0 * area(r);
    assert!(
        (vol(&built) - want).abs() < 1e-6 * want,
        "{} {want}",
        vol(&built)
    );
    // past it the section cuts the slot's faces: refused by name, with the size that fits
    for r in [fit + 0.1, 3.0] {
        let Err(InsertError::BreaksThrough(b)) = round(&body, edge, r) else {
            panic!("r = {r}: not refused as breaking through");
        };
        assert!(matches!(b.by(), Breaker::Round { edge: e, ask: 0 } if e == edge));
        let got = b.opens().expect("a closed-form fit").mm();
        assert!((got - fit).abs() < 1e-9, "fit {got}");
        // named less the pin's fit margin, a thousand zones (row PF4725)
        let named = b.fit().expect("a named fit").mm();
        assert!((got - named - 1000.0 * 1e-5).abs() < 1e-12, "named {named}");
        let at = b.at();
        assert!(at.x > 18.0 - 1e-9 && at.x < 20.0 + 1e-9, "{at:?}");
        assert_eq!(InsertError::BreaksThrough(b).name(), "blend_breaks_through");
    }
}

#[test]
fn a_round_that_ends_on_a_hole_wall_is_asked_against_it_and_builds() {
    // a blind hole of radius 2 centred (10, 1) from z = 8 up cuts the top front edge; the
    // round on its left part ends on the hole's wall, a cylinder the half-space test cannot
    // part from the round, so the pair goes to the crossing test and is decided clear
    let hole = made::cylinder(
        &frame([10.0, 1.0, 8.0]),
        mm(2.0),
        mm(3.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let body = minus(&bx([0.0, 0.0, 0.0], [20.0, 10.0, 10.0]), &hole);
    let edge = front_top(&body);
    let built = round(&body, edge, 1.5).unwrap();
    // the round takes less than its full 10 - sqrt 3 mm run and more than its run to the
    // hole's nearest point (x = 8)
    let taken = vol(&body) - vol(&built);
    let a = (1.0 - std::f64::consts::FRAC_PI_4) * 1.5 * 1.5;
    assert!(
        taken < a * (10.0 - 3f64.sqrt()) && taken > a * 8.0,
        "{taken}"
    );
}
