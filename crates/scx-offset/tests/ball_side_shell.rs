// Written for solidcorex. Apache-2.0.
//! A ball standing on the side of a block, joined or cut, shelled inward (the pin's
//! `a_ball_on_the_side_of_a_block_shells_to_its_closed_form`,
//! `a_shell_moves_a_balls_rim_past_its_poles` and
//! `a_ball_on_the_corner_of_a_block_is_refused_naming_its_gap`, solidcraft#31454): the ball's
//! poles lie on the rim where it meets the side, or beside it, and the shell places its sphere
//! about the rim's axis (the pin's `Clearance::SpherePoles`, `poles_clear_of_rims`).
//!
//! Closed form, the centre `s` out from the side (into the block for a negative `s`), wall w.
//! Joined, the part is the block and the ball's cap past the side, h = r + s high, and the
//! cavity the block's, (60 - 2w)(40 - 2w)(30 - 2w) or (30 - w) high when open, and the ball
//! r - w past the plane w inside the side: h = (r - w) + s + w = r + s too. Cut, the part is the
//! block less the cap h = r - s deep, and the cavity the block's less the ball r + w past that
//! plane, h = (r + w) - s - w = r - s. A cap is pi h^2 (3 r - h) / 3.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

const R: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

/// A cap of a ball of radius `r`, `h` high.
fn cap(r: f64, h: f64) -> f64 {
    PI * h * h * (3.0 * r - h) / 3.0
}

/// The 60 x 40 x 30 block from (-30, -20, 0) with a ball r 5 at `at` joined to it or cut from it.
fn part(op: BooleanOp, at: [f64; 3]) -> Brep {
    let doc = Document::default();
    let block = scx_make::block(
        &Frame::new(Point3::new(-30.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [60.0, 40.0, 30.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(
        &Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap(),
        mm(R),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&block, &ball, op, cx)).unwrap().body
}

/// The block's top face, z = 30.
fn top(b: &Brep) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => {
                p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                    && (p.frame().origin().z - 30.0).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

/// The closed form of the part `op` makes with the ball's centre `s` out from the side, shelled
/// `w` inward, open at the top or closed.
fn want(op: BooleanOp, s: f64, w: f64, open: bool) -> f64 {
    let floors = if open { 1.0 } else { 2.0 };
    let room = (60.0 - 2.0 * w) * (40.0 - 2.0 * w) * (30.0 - floors * w);
    match op {
        BooleanOp::Union => 72000.0 + cap(R, R + s) - room - cap(R - w, R + s),
        _ => 72000.0 - cap(R, R - s) - room + cap(R + w, R - s),
    }
}

/// `b` shelled `w` inward, open at its top where `open`: its closed-form volume `want`, and
/// a solid with no finding, also read back from its record (as the app's check reads it).
fn shells_to(b: &Brep, open: bool, w: f64, want: f64, what: &str) {
    let opened = if open { vec![top(b)] } else { vec![] };
    let done = with_cx(|cx| shell(b, &opened, mm(-w), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}, wall {w}: {e:?}"));
    let v = vol(&done.body);
    assert!(
        ((v - want) / want).abs() < 1e-9,
        "{what}, wall {w}: {v} {want}"
    );
    let class = |b: &Brep| with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class);
    assert_eq!(class(&done.body), Class::Solid, "{what}, wall {w}");
    let bytes = scx_record::encode(&done.body).unwrap();
    let read =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    assert_eq!(class(&read), Class::Solid, "{what}, wall {w}, read back");
}

/// The ball's centre on the side y = -20 (or `s` out from it), or on the side x = 30.
fn on_y(s: f64) -> [f64; 3] {
    [5.0, -20.0 - s, 15.0]
}

fn on_x(s: f64) -> [f64; 3] {
    [30.0 + s, 0.0, 15.0]
}

/// The pin's `a_ball_on_the_side_of_a_block_shells_to_its_closed_form` (solidcraft#31454): the
/// ball's poles on the rim where it meets the side, or beside it. Refused with the centre on the
/// side, and joined with it inside, though the same ball on the top, its rim round its axis,
/// builds.
#[test]
fn a_ball_on_the_side_of_a_block_shells_to_its_closed_form() {
    for op in [BooleanOp::Union, BooleanOp::Subtract] {
        let mut cases: Vec<([f64; 3], f64, f64, bool)> = Vec::new();
        for w in [0.2, 1.0, 2.0] {
            cases.push((on_y(0.0), 0.0, w, false));
            cases.push((on_x(0.0), 0.0, w, false));
        }
        cases.push((on_y(0.0), 0.0, 1.0, true));
        cases.push((on_x(0.0), 0.0, 1.0, true));
        for s in [-4.0, -0.1] {
            cases.push((on_y(s), s, 1.0, false));
        }
        for (at, s, w, open) in cases {
            let b = part(op, at);
            let what = format!("{op:?} at {at:?}, open {open}");
            shells_to(&b, open, w, want(op, s, w, open), &what);
        }
    }
}

/// The pin's `a_shell_moves_a_balls_rim_past_its_poles`: the ball's centre less than the wall
/// inside the side, so its rim lies on one side of its poles and the rim's offset on the other.
#[test]
fn a_shell_moves_a_balls_rim_past_its_poles() {
    for op in [BooleanOp::Union, BooleanOp::Subtract] {
        for (s, w, open) in [
            (-0.5, 1.0, false),
            (-0.5, 2.0, true),
            (-0.01, 1.0, true),
            (-0.01, 2.0, false),
        ] {
            let b = part(op, on_y(s));
            let what = format!("{op:?} at {s}, open {open}");
            shells_to(&b, open, w, want(op, s, w, open), &what);
        }
    }
}

/// Such a shell on every budget up to the least it is built on. The first try is refused at the ball's poles, and
/// the one that builds comes after it: where the budget ends in that one, it is told, and not the first refusal.
#[test]
fn a_ball_on_the_side_short_of_budget_says_so() {
    for (op, s) in [(BooleanOp::Union, 0.0), (BooleanOp::Subtract, -0.5)] {
        let b = part(op, on_y(s));
        let (doc, mut limit, mut wrong) = (Document::default(), 0, Vec::new());
        let body = loop {
            let mut short = PlainCx::with_budget(limit);
            match shell(&b, &[], mm(-1.0), Join::Extend, &mut short.cx(&doc)) {
                Ok(done) => break done.body,
                Err(e) if e.kind() == ErrorKind::Exhausted => {}
                Err(e) => wrong.push((limit, e)),
            }
            limit += 1;
            assert!(limit < 2_000);
        };
        let (first, last) = (wrong.first(), wrong.last());
        assert!(
            wrong.is_empty(),
            "{op:?}: {} of {limit}, {first:?} to {last:?}",
            wrong.len()
        );
        assert!(limit > 50, "{limit}");
        let (got, want) = (vol(&body), want(op, s, 1.0, false));
        assert!((got - want).abs() < 1e-9 * want, "{op:?}: {got} {want}");
    }
}

/// The pin's `a_ball_on_the_corner_of_a_block_is_refused_naming_its_gap`: a ball r 5 centred on
/// a corner of the block, joined. Its rim is three arcs on three planes, about no one axis, so
/// its sphere is not placed again; the pin refuses the shell. Here the ball's seam is laid again
/// where the rim comes to lie (row `PF12021`, `ball_on_an_edge_shell.rs`).
///
/// By hand the cavity is the block 58 x 38 x 28 and a ball r 4 about a point 1 off each of the
/// three sides at its corner, which share 7.342830159573 (the part of the ball past x, y and z = 1,
/// by Simpson's rule).
#[test]
fn a_ball_on_the_corner_of_a_block_is_shelled() {
    let b = part(BooleanOp::Union, [30.0, -20.0, 30.0]);
    assert!(
        with_cx(|cx| scx_local::poles_off_rims(&b, cx))
            .unwrap()
            .is_none()
    );
    let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    let room = 58.0 * 38.0 * 28.0 + ball(4.0) - 7.342830159573;
    let want = 72000.0 + 7.0 / 8.0 * ball(5.0) - room;
    shells_to(&b, false, 1.0, want, "on the corner");
}

/// The pin's `shell_seams` test of `Clearance::SpherePoles` (#31454): a ball r 5 joined to the
/// block with its centre on each side, or 1 inside one, is placed about the side's normal, the
/// same point set; placed again, nothing moves. On the top its rim already runs round its axis
/// (the pin's `Leave::AlreadyClear`). The pin's sphere on the side x = 30 is two faces, each
/// placed; scx's is one.
#[test]
fn a_balls_sphere_is_placed_about_its_rims_axis() {
    let (x, y) = (Vec3::X, Vec3::Y);
    for (at, along) in [
        ([5.0, -20.0, 15.0], Some(y)),
        ([5.0, 20.0, 15.0], Some(y)),
        ([30.0, 0.0, 15.0], Some(x)),
        ([-30.0, 0.0, 15.0], Some(x)),
        ([5.0, -19.0, 15.0], Some(y)),
        ([5.0, 0.0, 30.0], None),
    ] {
        let b = part(BooleanOp::Union, at);
        let placed = with_cx(|cx| scx_local::poles_off_rims(&b, cx)).unwrap();
        let Some(along) = along else {
            assert!(placed.is_none(), "{at:?}");
            continue;
        };
        let (p, _, faces) = placed.unwrap_or_else(|| panic!("{at:?}"));
        assert_eq!(faces.len(), 1, "{at:?}");
        let axis = p
            .faces()
            .find_map(|f| match f.surface() {
                scx_surface::Surface::Sphere(s) => Some(s.frame().z().as_vec()),
                _ => None,
            })
            .unwrap();
        assert!(axis.cross(along).length() < 1e-12, "{at:?}: {axis:?}");
        assert!(((vol(&p) - vol(&b)) / vol(&b)).abs() < 1e-12, "{at:?}");
        let class = with_cx(|cx| scx_check::check(&p, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "{at:?}");
        assert!(
            with_cx(|cx| scx_local::poles_off_rims(&p, cx))
                .unwrap()
                .is_none(),
            "{at:?}"
        );
    }
}
