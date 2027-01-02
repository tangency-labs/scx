// Written for solidcorex. Apache-2.0.
//! `scx_weld::beads` (research 86 WE2) on a tee of two plates and on a block standing on a
//! plate. Volumes are closed forms (area times length, the circular segment), every body
//! passes `scx_check` at import scope, and the refusals are read as typed causes.
//!
//! The pin's 15 `solidcore-ops` bead rows as outcomes here (every expectation derived, never
//! the pin's printed numbers):
//! - `a_flat_bead_is_its_triangle_along_the_edge_and_leaves_the_tee`: [`flat_bead_is_its_triangle`];
//! - `a_convex_bead_adds_its_segment_and_a_concave_one_takes_it`: [`convex_adds_and_concave_takes_the_segment`];
//! - `beads_come_back_in_the_order_of_their_joints`, `one_call_lays_beads_on_two_bodies_and_leaves_both`
//!   (a body to a call, so two calls, each bead the same bytes as alone): [`beads_come_back_in_pick_order`],
//!   [`a_bead_is_the_same_whatever_else_is_picked`];
//! - `the_first_leg_runs_along_the_face_named`, `each_joint_s_along_orders_its_own_legs_only`:
//!   [`the_first_leg_runs_along_the_face_named`], [`each_joints_along_orders_its_own_legs_only`];
//! - `a_leg_past_its_face_is_refused_with_the_leg_that_fits_and_its_face`,
//!   `a_leg_far_past_a_narrow_face_is_refused_with_the_leg_that_fits` (the room exact, no
//!   halving): [`a_leg_past_its_face_names_the_room`], [`a_leg_far_past_a_narrow_face_names_its_room`];
//! - `a_face_narrower_than_the_body_s_resolution_leaves_no_room`, `a_fit_of_zero_is_no_room`:
//!   [`a_face_under_the_zone_has_no_room`], [`a_fit_is_a_size_only_above_the_zone`];
//! - `a_sagitta_past_its_bound_is_refused_with_the_sagitta_that_builds`,
//!   `a_sagitta_too_large_for_several_joints_is_refused_with_the_smallest_fit`:
//!   [`a_sagitta_past_its_bound_names_the_fit`], [`one_crown_too_large_names_the_smallest_fit`];
//! - `beads_meeting_at_a_vertex_are_refused_and_the_part_left` (the pin now builds the
//!   corner): [`beads_round_an_outside_corner_are_one_wrapped_weld`];
//! - `bad_arguments_are_refused`, `the_kernel_s_refusals_of_its_input_come_through_with_its_reasons`:
//!   [`bad_arguments_are_refused`], [`the_refusals_of_the_input_come_through_typed`].

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Outcome;
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    Bead, BeadEnd, BeadError, BeadJoint, BeadRefusal, BeadRun, BeadsError, Crown, FaceJoint,
    HoleUnder, Joint, JointError, JointFailure, Legs, Weld, bead, beads, between_angle,
    holes_under, is_tee, joints_between, joints_found_between, meet_angle, meet_read,
};
use scx_weld::{JointRead, JointStretches, stretches};

const LEG: f64 = 6.0;
const LENGTH: f64 = 100.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn legs(a: f64, b: f64) -> Legs {
    Legs::Distances([mm(a), mm(b)])
}

fn doc() -> Document {
    Document::default()
}

/// A box with a corner at `o`, sized `s`.
fn slab(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = doc();
    let seg = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    };
    let r = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]];
    let outer = (0..4).map(|i| seg(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(s[2])),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

/// A web 10 thick and 50 high on a base 100 wide and 10 thick: inside corners along y at
/// x = 45 and x = 55, z = 10.
fn tee() -> Brep {
    union(
        &slab([0.0; 3], [100.0, LENGTH, 10.0]),
        &slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]),
    )
}

/// A 20 block standing on a 100 plate: inside corners meet at the block's four foot corners.
fn block_on_plate() -> Brep {
    union(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([40.0, 40.0, 10.0], [20.0, 20.0, 20.0]),
    )
}

/// The straight edge through `q` (its midpoint).
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = e.shape()
        {
            let d = (l.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The face of `edge` whose plane passes through `q`.
fn face_on(body: &Brep, edge: EdgeId, q: [f64; 3]) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edge(edge)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| match f.surface() {
            Surface::Plane(p) => (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn joint(edge: EdgeId, a: f64, b: f64) -> Joint {
    Joint {
        edge,
        legs: legs(a, b),
        along: None,
        across: None,
    }
}

/// The welds' beads where no joint meets another at a corner (each weld alone).
fn alone(r: Result<Vec<Weld>, BeadsError>) -> Result<Vec<Bead>, BeadsError> {
    r.map(|ws| {
        ws.into_iter()
            .map(|w| match w {
                Weld::Alone { bead, .. } => bead,
                Weld::Corners { joints, .. } => panic!("joints {joints:?} meet at a corner"),
            })
            .collect()
    })
}

fn run(body: &Brep, joints: &[Joint], crown: Crown) -> Result<Vec<Bead>, BeadsError> {
    alone(run_welds(body, joints, crown))
}

fn run_welds(body: &Brep, joints: &[Joint], crown: Crown) -> Result<Vec<Weld>, BeadsError> {
    run_welds_on(body, joints, crown, &BeadRun::whole())
}

fn run_welds_on(
    body: &Brep,
    joints: &[Joint],
    crown: Crown,
    along: &BeadRun,
) -> Result<Vec<Weld>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = joints
        .iter()
        .map(|&joint| BeadJoint::Edge { part: 0, joint })
        .collect();
    beads(&[body], &joints, crown, along, &mut cx)
}

fn class(b: &Brep) -> Class {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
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

fn solid(bs: &[Bead]) -> Vec<f64> {
    bs.iter()
        .map(|b| {
            assert_eq!(class(&b.done.body), Class::Solid);
            volume(&b.done.body)
        })
        .collect()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// The circular segment between a chord `c` and its arc at height `h` over its middle.
fn segment_area(c: f64, h: f64) -> f64 {
    let r = (c * c / 4.0 + h * h) / (2.0 * h);
    r * r * fmath::asin(c / (2.0 * r)) - (c / 2.0) * (r - h)
}

fn bytes(b: &Bead) -> Vec<u8> {
    scx_record::encode(&b.done.body).unwrap()
}

fn bounds(b: &Bead) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in b.done.body.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    (lo, hi)
}

#[test]
fn flat_bead_is_its_triangle() {
    let t = tee();
    let before = scx_record::encode(&t).unwrap();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let got = run(&t, &[joint(e, LEG, LEG)], Crown::Flat).unwrap();
    assert_eq!(got.len(), 1);
    close(solid(&got)[0], LEG * LEG / 2.0 * LENGTH);
    assert_eq!(scx_record::encode(&t).unwrap(), before);
}

#[test]
fn convex_adds_and_concave_takes_the_segment() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let triangle = LEG * LEG / 2.0;
    let segment = segment_area(LEG * 2.0_f64.sqrt(), 1.0);
    for (crown, area) in [
        (Crown::Convex(mm(1.0)), triangle + segment),
        (Crown::Concave(mm(1.0)), triangle - segment),
    ] {
        let got = run(&t, &[joint(e, LEG, LEG)], crown).unwrap();
        close(solid(&got)[0], area * LENGTH);
    }
}

#[test]
fn beads_come_back_in_pick_order() {
    let t = tee();
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    for picks in [[right, left], [left, right]] {
        let js = picks.map(|e| joint(e, LEG, LEG));
        let got = run(&t, &js, Crown::Flat).unwrap();
        for (b, e) in got.iter().zip(picks) {
            let (lo, hi) = bounds(b);
            if e == right {
                close(lo[0], 55.0);
                close(hi[0], 55.0 + LEG);
            } else {
                close(lo[0], 45.0 - LEG);
                close(hi[0], 45.0);
            }
        }
    }
}

#[test]
fn a_bead_is_the_same_whatever_else_is_picked() {
    let t = tee();
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    let (jl, jr) = (joint(left, LEG, LEG), joint(right, 4.0, 8.0));
    let crown = Crown::Convex(mm(1.0));
    let alone = run(&t, &[jl], crown).unwrap();
    let alone_r = run(&t, &[jr], crown).unwrap();
    let ab = run(&t, &[jl, jr], crown).unwrap();
    let ba = run(&t, &[jr, jl], crown).unwrap();
    assert_eq!(bytes(&ab[0]), bytes(&alone[0]));
    assert_eq!(bytes(&ba[1]), bytes(&alone[0]));
    assert_eq!(bytes(&ab[1]), bytes(&alone_r[0]));
    assert_eq!(bytes(&ba[0]), bytes(&alone_r[0]));
    // a second body, picked in a call of its own, is built the same
    let u = tee();
    let again = run(&u, &[jr, jl], crown).unwrap();
    assert_eq!(bytes(&again[0]), bytes(&ba[0]));
    assert_eq!(bytes(&again[1]), bytes(&ba[1]));
}

#[test]
fn the_first_leg_runs_along_the_face_named() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let base = face_on(&t, e, [0.0, 50.0, 10.0]);
    let web = face_on(&t, e, [45.0, 50.0, 30.0]);
    for (along, reach) in [
        (base, [45.0 - 4.0, 10.0 + 8.0]),
        (web, [45.0 - 8.0, 10.0 + 4.0]),
    ] {
        let j = Joint {
            edge: e,
            legs: legs(4.0, 8.0),
            along: Some(along),
            across: None,
        };
        let got = run(&t, &[j], Crown::Flat).unwrap();
        let (lo, hi) = bounds(&got[0]);
        close(lo[0], reach[0]);
        close(hi[2], reach[1]);
    }
}

#[test]
fn each_joints_along_orders_its_own_legs_only() {
    let p = block_on_plate();
    let (front, back) = (
        edge_at(&p, [50.0, 40.0, 10.0]),
        edge_at(&p, [50.0, 60.0, 10.0]),
    );
    let top = face_on(&p, front, [0.0, 0.0, 10.0]);
    let side = face_on(&p, back, [50.0, 60.0, 20.0]);
    let j = |edge, along| Joint {
        edge,
        legs: legs(4.0, 8.0),
        along: Some(along),
        across: None,
    };
    // the two feet share no vertex: the front and the back edge of the block
    let got = run(&p, &[j(front, top), j(back, side)], Crown::Flat).unwrap();
    let (lo, hi) = bounds(&got[0]);
    close(lo[1], 36.0);
    close(hi[2], 18.0);
    let (_, hi) = bounds(&got[1]);
    close(hi[1], 68.0);
    close(hi[2], 14.0);
}

#[test]
fn a_leg_past_its_face_names_the_room() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let base = face_on(&t, e, [0.0, 50.0, 10.0]);
    let j = Joint {
        edge: e,
        legs: legs(60.0, LEG),
        along: Some(base),
        across: None,
    };
    let Err(BeadsError::Joints(all)) = run(&t, &[j], Crown::Flat) else {
        panic!()
    };
    let [JointFailure { joint, error }] = &all[..] else {
        panic!()
    };
    assert_eq!(*joint, 0);
    let BeadError::Refused(r @ BeadRefusal::LegPastFace { face, room, .. }) = error else {
        panic!("{error:?}")
    };
    assert_eq!(*face, base);
    // the base reaches 45 from the joint: exact, with no halving
    close(room.mm(), 45.0);
    let fit = r.largest_leg(mm(1e-5)).unwrap();
    let ok = Joint {
        legs: Legs::Distances([fit, mm(LEG)]),
        ..j
    };
    run(&t, &[ok], Crown::Flat).unwrap();
}

/// A plate with a block standing on it whose side ends `w` short of the plate's end.
fn narrow_top(w: f64) -> (Brep, EdgeId, FaceId) {
    let part = union(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([40.0, 0.0, 10.0], [60.0 - w, 100.0, 10.0]),
    );
    let e = edge_at(&part, [100.0 - w, 50.0, 10.0]);
    let top = face_on(&part, e, [100.0, 50.0, 10.0]);
    (part, e, top)
}

fn along_top(e: EdgeId, top: FaceId, leg: f64) -> Joint {
    Joint {
        edge: e,
        legs: legs(leg, 1.0),
        along: Some(top),
        across: None,
    }
}

fn leg_room(r: Result<Vec<Bead>, BeadsError>) -> BeadRefusal {
    let Err(BeadsError::Joints(all)) = r else {
        panic!("{r:?}")
    };
    let BeadError::Refused(r) = &all[0].error else {
        panic!("{all:?}")
    };
    *r
}

#[test]
fn a_leg_far_past_a_narrow_face_names_its_room() {
    let (part, e, top) = narrow_top(0.05);
    let r = leg_room(run(&part, &[along_top(e, top, 1e6)], Crown::Flat));
    let BeadRefusal::LegPastFace { room, .. } = r else {
        panic!("{r:?}")
    };
    close(room.mm(), 0.05);
    let ok = along_top(e, top, r.largest_leg(mm(1e-5)).unwrap().mm());
    run(&part, &[ok], Crown::Flat).unwrap();
}

#[test]
fn a_face_under_the_zone_has_no_room() {
    // 5e-5 wide, 5 zones: the pin's eight-times floor refuses every leg; here a leg of the
    // room itself is above the zone and builds (truth over pin: the bead is a valid body)
    let (part, e, top) = narrow_top(5e-5);
    for leg in [1.0, 1e6] {
        let r = leg_room(run(&part, &[along_top(e, top, leg)], Crown::Flat));
        let BeadRefusal::LegPastFace { room, .. } = r else {
            panic!("{r:?}")
        };
        close(room.mm(), 5e-5);
    }
    // a leg of the room builds a body that passes the check
    let got = run(&part, &[along_top(e, top, 5e-5)], Crown::Flat).unwrap();
    assert_eq!(class(&got[0].done.body), Class::Solid);
}

#[test]
fn a_fit_is_a_size_only_above_the_zone() {
    let (floor, face) = (mm(1e-5), FaceId::from_raw(0));
    for size in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e-5] {
        let leg = BeadRefusal::LegPastFace {
            face,
            leg: mm(1.0),
            room: mm(size),
        };
        let crown = BeadRefusal::BeadCutsFace {
            asked: mm(1.0),
            fit: mm(size),
        };
        assert!(leg.largest_leg(floor).is_none(), "{size}");
        assert!(crown.largest_sagitta(floor).is_none(), "{size}");
    }
    let leg = BeadRefusal::LegPastFace {
        face,
        leg: mm(1.0),
        room: mm(2e-5),
    };
    assert_eq!(leg.largest_leg(floor), Some(mm(2e-5)));
}

/// The bounds on the tee's corner of legs 6 and 6: the toes at 45 degrees, convex below
/// `(c / 2) tan 67.5`, concave below `(c / 2) tan 22.5`.
#[test]
fn a_sagitta_past_its_bound_names_the_fit() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let half = 3.0 * 2.0_f64.sqrt();
    for (crown, bound) in [
        (Crown::Convex(mm(20.0)), half + 6.0),
        (Crown::Concave(mm(5.0)), 6.0 - half),
    ] {
        let err = run(&t, &[joint(e, LEG, LEG)], crown).unwrap_err();
        let fit = err.largest_sagitta(mm(1e-5)).unwrap();
        close(fit.mm(), bound);
        let retry = if matches!(crown, Crown::Convex(_)) {
            Crown::Convex(fit)
        } else {
            Crown::Concave(fit)
        };
        run(&t, &[joint(e, LEG, LEG)], retry).unwrap();
    }
}

#[test]
fn one_crown_too_large_names_the_smallest_fit() {
    let t = tee();
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let big = Crown::Convex(mm(20.0));
    let fit_of = |js: &[Joint]| {
        run(&t, js, big)
            .unwrap_err()
            .largest_sagitta(mm(1e-5))
            .unwrap()
    };
    let wide = fit_of(&[joint(left, LEG, LEG)]);
    let narrow = fit_of(&[joint(right, 4.0, 8.0)]);
    assert!(narrow.mm() < wide.mm());
    // whichever joint is first, the refusal is the same set and the same fit
    let a = [joint(left, LEG, LEG), joint(right, 4.0, 8.0)];
    let b = [a[1], a[0]];
    let (ea, eb) = (run(&t, &a, big).unwrap_err(), run(&t, &b, big).unwrap_err());
    let (BeadsError::Joints(fa), BeadsError::Joints(fb)) = (&ea, &eb) else {
        panic!("{ea:?}")
    };
    let causes = |f: &[JointFailure]| f.iter().map(|f| f.error.clone()).collect::<Vec<_>>();
    let mut back = causes(fb);
    back.reverse();
    assert_eq!(causes(fa), back);
    assert_eq!(ea.largest_sagitta(mm(1e-5)), eb.largest_sagitta(mm(1e-5)));
    assert_eq!(
        ea.largest_sagitta(mm(1e-5)).unwrap().mm().to_bits(),
        narrow.mm().to_bits()
    );
    let ok = run(&t, &a, Crown::Convex(narrow)).unwrap();
    assert_eq!(ok.len(), 2);
}

/// The pin's `beads_meeting_at_a_vertex_are_refused_and_the_part_left`, now that the pin
/// builds the corner (`corner_beads`): two beads round the block's outside foot corner are
/// one weld, the two triangles along the block's 20 sides and the end section turned a
/// quarter about the corner's upright (Pappus, its centroid `LEG / 3` from the axis); the
/// same in either order and with a third bead, whose corner with the second wraps too.
#[test]
fn beads_round_an_outside_corner_are_one_wrapped_weld() {
    let p = block_on_plate();
    let before = scx_record::encode(&p).unwrap();
    let a = edge_at(&p, [50.0, 40.0, 10.0]);
    let b = edge_at(&p, [40.0, 50.0, 10.0]);
    let far = edge_at(&p, [50.0, 60.0, 10.0]);
    let flat = 0.5 * LEG * LEG;
    let wrap = flat * (LEG / 3.0) * core::f64::consts::FRAC_PI_2;
    let one = |ws: Vec<Weld>| {
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        (w.joints().to_vec(), volume(w.body()))
    };
    let (js, v) =
        one(run_welds(&p, &[joint(a, LEG, LEG), joint(b, LEG, LEG)], Crown::Flat).unwrap());
    assert_eq!(js, [0, 1]);
    close_to(v, 2.0 * flat * 20.0 + wrap, 1e-8);
    let (js, v3) = one(run_welds(
        &p,
        &[joint(b, LEG, LEG), joint(far, LEG, LEG), joint(a, LEG, LEG)],
        Crown::Flat,
    )
    .unwrap());
    assert_eq!(js, [0, 1, 2]);
    close_to(v3, 3.0 * flat * 20.0 + 2.0 * wrap, 1e-8);
    // two opposite feet share no corner: two welds
    assert_eq!(
        run(&p, &[joint(a, LEG, LEG), joint(far, LEG, LEG)], Crown::Flat)
            .unwrap()
            .len(),
        2
    );
    assert_eq!(scx_record::encode(&p).unwrap(), before);
}

/// Beads of different legs round the block's outside foot corner wrap too (the pin's Q06, its
/// blended revolve): the wrap's section blends from one bead's into the other's, and lies
/// between the two sections' own quarter revolves. Each leg in turn: the wall's, then the
/// floor's. A bead's cap plane is tangent to the wrap's crown at its corner, where both rim
/// edges lie on the plane (row PF1858): the corner is read from the edges' exact distance
/// from the plane, not the field's rounding, which blurs it to about 5.6e-6 mm. The volumes
/// are the pin's for the same welds (its `bead_body`, legs `[6, 4]` and `[4, 6]` on the
/// second edge: 647.123889803847 and 638.840704496667).
#[test]
fn beads_of_different_legs_round_an_outside_corner_blend_their_sections() {
    let p = block_on_plate();
    let a = edge_at(&p, [50.0, 40.0, 10.0]);
    let b = edge_at(&p, [40.0, 50.0, 10.0]);
    let flat = 0.5 * LEG * LEG;
    let q = core::f64::consts::FRAC_PI_2;
    for (other, pin) in [
        (joint(b, LEG, 4.0), 647.123_889_803_847),
        (joint(b, 4.0, LEG), 638.840_704_496_667),
    ] {
        let ws = run_welds(&p, &[joint(a, LEG, LEG), other], Crown::Flat).unwrap();
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        assert_eq!(w.joints().to_vec(), [0, 1]);
        let blended = volume(w.body()) - (flat + 0.5 * LEG * 4.0) * 20.0;
        let ends = [LEG * LEG * LEG, LEG * LEG * 4.0, 16.0 * LEG].map(|m| q * m / 6.0);
        let (lo, hi) = (
            ends.iter().copied().fold(f64::INFINITY, f64::min),
            ends.iter().copied().fold(0.0, f64::max),
        );
        assert!(blended > lo && blended < hi, "{lo} {blended} {hi}");
        close_to(volume(w.body()), pin, 1e-8);
    }
}

/// PF590: spans and shaped ends apply to every joint (the pin's `beads_together`): on the
/// tee's two joints a middle half is the triangle along half the length, and with tapered
/// ends each bead is the bytes `bead` makes on its own with the same run.
#[test]
fn spans_and_ends_run_along_every_joint() {
    let t = tee();
    let js = [55.0, 45.0].map(|x| joint(edge_at(&t, [x, 50.0, 10.0]), LEG, LEG));
    let half = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    let got = alone(run_welds_on(&t, &js, Crown::Flat, &half)).unwrap();
    for v in solid(&got) {
        assert!((v - 0.5 * LEG * LEG * 0.5 * LENGTH).abs() < 1e-6 * v, "{v}");
    }
    let tapered = BeadRun::new(&[(0.1, 0.4), (0.6, 0.9)], [BeadEnd::Taper; 2]).unwrap();
    let got = alone(run_welds_on(&t, &js, Crown::Convex(mm(1.0)), &tapered)).unwrap();
    let d = doc();
    for (b, j) in got.iter().zip(js) {
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let one = bead(&t, j, Crown::Convex(mm(1.0)), &tapered, &mut cx).unwrap();
        assert_eq!(bytes(b), bytes(&one));
    }
}

/// PF590 between parts: a joint of faces takes the run too, a middle half the triangle
/// along half the side.
#[test]
fn faces_joints_take_spans() {
    let p = parts();
    let west = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let half = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    let ws = run_parts_on(&p, &[west], &half).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    close_to(volume(w.body()), 0.5 * LEG * LEG * 10.0, 1e-6);
}

#[test]
fn bad_arguments_are_refused() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let ok = joint(e, LEG, LEG);
    assert_eq!(run(&t, &[], Crown::Flat).err(), Some(BeadsError::NoJoints));
    assert_eq!(
        run(&t, &[ok, ok], Crown::Flat).err(),
        Some(BeadsError::TwiceListed { part: 0, edge: e })
    );
    let bad = |js: &[Joint], crown| {
        let Err(BeadsError::Joints(all)) = run(&t, js, crown) else {
            panic!()
        };
        all
    };
    // each as a typed cause on the joint
    let name = |all: &[JointFailure]| all[0].error.name();
    assert_eq!(
        name(&bad(&[joint(e, 0.0, LEG)], Crown::Flat)),
        "below_resolution"
    );
    assert_eq!(
        name(&bad(&[joint(e, LEG, f64::INFINITY)], Crown::Flat)),
        "size"
    );
    assert_eq!(name(&bad(&[ok], Crown::Convex(mm(f64::NAN)))), "crown");
    assert_eq!(name(&bad(&[ok], Crown::Concave(mm(0.0)))), "crown");
    let gone = EdgeId::from_raw(u32::MAX);
    assert_eq!(name(&bad(&[joint(gone, LEG, LEG)], Crown::Flat)), "no_edge");
    let off = Joint {
        along: Some(FaceId::from_raw(u32::MAX)),
        across: None,
        ..ok
    };
    assert_eq!(name(&bad(&[off], Crown::Flat)), "along_not_on_edge");
}

#[test]
fn the_refusals_of_the_input_come_through_typed() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let top = edge_at(&t, [45.0, 50.0, 60.0]);
    let web = face_on(&t, e, [45.0, 50.0, 30.0]);
    let off = Joint {
        edge: right,
        legs: legs(LEG, LEG),
        along: Some(web),
        across: None,
    };
    let all = |js: Vec<Joint>| {
        let Err(BeadsError::Joints(all)) = run(&t, &js, Crown::Flat) else {
            panic!()
        };
        all
    };
    // several at once: the set, sorted by joint, the same causes whatever the order picked
    let picks = vec![off, joint(top, LEG, LEG), joint(e, 1e-9, LEG)];
    let a = all(picks.clone());
    let b = all(picks.iter().rev().copied().collect());
    assert_eq!(a.len(), 3);
    assert!(a.windows(2).all(|w| w[0].joint < w[1].joint));
    for (fa, fb) in a.iter().zip(b.iter().rev()) {
        assert_eq!(fa.joint, 2 - fb.joint);
        assert_eq!(fa.error, fb.error);
    }
    let named = |edge| {
        let i = picks.iter().position(|j| j.edge == edge).unwrap();
        a.iter().find(|f| f.joint == i).unwrap().error.name()
    };
    assert_eq!(named(top), "not_inside_corner");
    assert_eq!(named(right), "along_not_on_edge");
    assert_eq!(named(e), "below_resolution");
}

#[test]
fn a_stopped_call_returns_no_beads() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        beads(
            &[&t],
            &[BeadJoint::Edge {
                part: 0,
                joint: joint(e, LEG, LEG)
            }],
            Crown::Flat,
            &BeadRun::whole(),
            &mut cx
        )
        .err(),
        Some(BeadsError::Stopped)
    );
}

/// The planar face of `body` through `q` with its plane's normal along `n` (either way).
fn face_at(body: &Brep, q: [f64; 3], n: Vec3) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (q - p.frame().origin()).dot(z).abs() < 1e-9 && z.cross(n).length() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// A plate and a block standing on it as two parts: the plate's top (z = 10) and the
/// block's faces at x = 40 and y = 40.
struct Parts {
    plate: Brep,
    block: Brep,
    top: FaceId,
    west: FaceId,
    south: FaceId,
}

fn parts() -> Parts {
    let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let block = slab([40.0, 40.0, 10.0], [20.0, 20.0, 20.0]);
    let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
    let west = face_at(&block, [40.0, 0.0, 0.0], Vec3::X);
    let south = face_at(&block, [0.0, 40.0, 0.0], Vec3::Y);
    Parts {
        plate,
        block,
        top,
        west,
        south,
    }
}

/// The joint between `faces` of parts 1 (the block) and 0 (the plate) along the straight
/// line from `a` to `b`.
fn between(faces: [FaceId; 2], a: [f64; 3], b: [f64; 3], leg: f64) -> BeadJoint {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    BeadJoint::Faces {
        parts: [1, 0],
        faces,
        legs: legs(leg, leg),
        curve: Curve::Line(scx_curve::Line::through(a, b).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

fn run_parts(p: &Parts, joints: &[BeadJoint]) -> Result<Vec<Bead>, BeadsError> {
    alone(run_parts_welds(p, joints))
}

fn run_parts_welds(p: &Parts, joints: &[BeadJoint]) -> Result<Vec<Weld>, BeadsError> {
    run_parts_on(p, joints, &BeadRun::whole())
}

fn run_parts_on(p: &Parts, joints: &[BeadJoint], along: &BeadRun) -> Result<Vec<Weld>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    beads(&[&p.plate, &p.block], joints, Crown::Flat, along, &mut cx)
}

/// Every edge of `b` with a recorded accuracy owes the faces joint's proofs.
fn owes_faces_joint(b: &Bead) {
    let mut sampled = 0;
    for e in b.done.body.edges() {
        if let Some(r) = e.accuracy() {
            assert_eq!(
                r.basis,
                scx_num::cert::Basis::Sampled {
                    owed: scx_num::cert::Owed::FacesJoint
                }
            );
            sampled += 1;
        }
    }
    assert!(sampled > 0);
}

#[test]
fn a_bead_between_two_parts_is_its_triangle_as_on_their_union() {
    let p = parts();
    let j = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let got = run_parts(&p, &[j]).unwrap();
    let [v] = solid(&got)[..] else { panic!() };
    // the right triangle of legs 6 along the 20 of the block's side
    close_to(v, 0.5 * LEG * LEG * 20.0, 1e-6);
    owes_faces_joint(&got[0]);
    let (lo, hi) = bounds(&got[0]);
    close_to(lo[0], 40.0 - LEG, 1e-6);
    close_to(hi[2], 10.0 + LEG, 1e-6);
    // the same joint as an edge of the parts' union
    let u = union(&p.plate, &p.block);
    let e = edge_at(&u, [40.0, 50.0, 10.0]);
    let on_union = run(&u, &[joint(e, LEG, LEG)], Crown::Flat).unwrap();
    close_to(v, solid(&on_union)[0], 1e-6);
}

fn close_to(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// Two joints running on share one square end: one weld, the two beads joined as they are
/// (the pin's `corner_beads` joins them), the triangle along the whole 20.
#[test]
fn faces_joints_that_run_on_are_one_weld() {
    let p = parts();
    let a = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 50.0, 10.0], LEG);
    let b = between([p.west, p.top], [40.0, 50.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let whole = |ws: Vec<Weld>| {
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        close_to(volume(w.body()), 0.5 * LEG * LEG * 20.0, 1e-6);
    };
    whole(run_parts_welds(&p, &[a.clone(), b.clone()]).unwrap());
    // the second listed the other way along: still running on
    let back = between([p.west, p.top], [40.0, 60.0, 10.0], [40.0, 50.0, 10.0], LEG);
    whole(run_parts_welds(&p, &[a, back]).unwrap());
    assert_eq!(run_parts(&p, &[b]).unwrap().len(), 1);
}

/// Beads between two parts round the block's outside corner wrap as on the parts' union.
#[test]
fn faces_joints_round_an_outside_corner_wrap_as_on_the_union() {
    let p = parts();
    let west = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let south = between(
        [p.south, p.top],
        [40.0, 40.0, 10.0],
        [60.0, 40.0, 10.0],
        LEG,
    );
    let ws = run_parts_welds(&p, &[west.clone(), south.clone()]).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    let flat = 0.5 * LEG * LEG;
    let want = 2.0 * flat * 20.0 + flat * (LEG / 3.0) * core::f64::consts::FRAC_PI_2;
    close_to(volume(w.body()), want, 1e-6);
    // each alone builds
    run_parts(&p, &[west]).unwrap();
    run_parts(&p, &[south]).unwrap();
}

#[test]
fn faces_joints_refuse_typed() {
    let p = parts();
    let ok = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let name = |j: BeadJoint| {
        let r = run_parts(&p, &[j]);
        let Err(BeadsError::Joints(all)) = r else {
            panic!("{r:?}")
        };
        all[0].error.name()
    };
    let with = |f: &dyn Fn(&mut BeadJoint)| {
        let mut j = ok.clone();
        f(&mut j);
        j
    };
    // a part not given is refused before anything is read
    let r = run_parts(
        &p,
        &[with(&|j| {
            if let BeadJoint::Faces { parts, .. } = j {
                parts[1] = 5;
            }
        })],
    );
    assert_eq!(r.err(), Some(BeadsError::NoPart { joint: 0, part: 5 }));
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { parts, faces, .. } = j {
                *parts = [0, 0];
                *faces = [p.top, p.top];
            }
        })),
        "same_face"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { faces, .. } = j {
                faces[0] = FaceId::from_raw(u32::MAX);
            }
        })),
        "no_face"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { legs, .. } = j {
                *legs = Legs::DistanceAngle {
                    distance: mm(LEG),
                    angle: 0.5,
                };
            }
        })),
        "faces_legs"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { interval, .. } = j {
                *interval = Extent1d::new(1.0, 1.0).unwrap();
            }
        })),
        "joint_curve"
    );
    // a line 2 above the plate is off its top
    assert_eq!(
        name(between(
            [p.west, p.top],
            [40.0, 40.0, 12.0],
            [40.0, 60.0, 12.0],
            LEG
        )),
        "joint_off_face"
    );
    // the plate's top and its own side at x = 0 meet at an outside edge
    let side = face_at(&p.plate, [0.0, 0.0, 0.0], Vec3::X);
    let outside = BeadJoint::Faces {
        parts: [0, 0],
        faces: [side, p.top],
        legs: legs(LEG, LEG),
        curve: Curve::Line(
            scx_curve::Line::through(Point3::new(0.0, 20.0, 10.0), Point3::new(0.0, 80.0, 10.0))
                .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    assert_eq!(name(outside), "faces_not_inside_corner");
}

// The strip from the root to each toe of a bead between two parts, proved on its face over
// the whole joint (the pin's `FootBlend::toes_on_bodies`, #15130, its tests in
// `foot_blend_two_bodies`): a hole or a pocket under the strip between the check stations is
// refused with the leg that fits, small legs are proved, and a curved face's edge beyond
// the root is told off the strip by the strip's enclosure.

/// The pin's halving bracket on a leg's fit near `leg`.
fn bracket(leg: f64) -> f64 {
    1e-7 * (1.0 + leg)
}

/// The resolution's zone, mm.
fn zone() -> f64 {
    doc().resolution().zone().mm()
}

/// The fit the bead is built to (the pin's `WELD_FIT_TOLERANCE`), the strip's margin.
const SLACK: f64 = 0.01;

/// `joints` on `parts`, flat, whole: the beads, or the refusal.
fn run_on(parts: &[&Brep], joints: &[BeadJoint]) -> Result<Vec<Bead>, BeadsError> {
    run_on_along(parts, joints, &BeadRun::whole())
}

/// `joints` on `parts`, flat, over `run`: the beads, or the refusal.
fn run_on_along(
    parts: &[&Brep],
    joints: &[BeadJoint],
    run: &BeadRun,
) -> Result<Vec<Bead>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    alone(beads(parts, joints, Crown::Flat, run, &mut cx))
}

/// The holes [`holes_under`] tells for `joints` on `parts` over `run`.
fn holes_told(parts: &[&Brep], joints: &[BeadJoint], run: &BeadRun) -> Vec<HoleUnder> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    holes_under(parts, joints, run, &cx).unwrap()
}

fn difference(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The tee as two parts: a web 10 thick and 50 high standing at x = 45 on a base 100 by
/// 100, 10 thick, with `cut` taken from the base. The joint between the web's face at x =
/// 45 (parts[0]) and the base's top (parts[1]) along y, legs `legs`.
fn tee_parts(cut: Option<Brep>, legs_: [f64; 2]) -> (Brep, Brep, BeadJoint) {
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]);
    let mut base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    if let Some(c) = cut {
        base = difference(&base, &c);
    }
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, top],
        legs: legs(legs_[0], legs_[1]),
        curve: Curve::Line(
            scx_curve::Line::through(Point3::new(45.0, 0.0, 10.0), Point3::new(45.0, 100.0, 10.0))
                .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    (web, base, joint)
}

/// A hole through the base (x from 40 to 44, y from 41 to 49) under the bead's strip on it,
/// between the check stations: the toes at x = 39 are on the base's top and the root beside
/// it, and the strip runs over the hole. The hole doesn't cross the joint, so the bead is
/// built over it (#29090), the triangle of legs 6 along the 100 (1800), and the base is told.
/// The pin's `a_hole_under_the_strip_is_built_over` (before #29090 refused with the leg
/// that fits).
#[test]
fn a_hole_under_the_strip_is_built_over() {
    let hole = slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, LEG]);
    let got = run_on(&[&web, &base], core::slice::from_ref(&joint)).unwrap();
    close_to(solid(&got)[0], 0.5 * LEG * LEG * 100.0, 1e-9);
    assert_eq!(
        holes_told(&[&web, &base], &[joint], &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 1 }]
    );
}

/// The hole under the strip of [`a_hole_under_the_strip_is_built_over`] (y from 41 to 49)
/// between two spans of the bead, y from 0 to 30 and from 60 to 100: the strip is proved over
/// the spans only, the bead lies nowhere over the hole, and it builds, a prism of section 18
/// (legs 6 by 6) and length 70, 1260, with no hole told under it. A span over the hole is
/// built over it too (#29090), 540, and the hole is told. The pin's `toes_on_bodies` over the
/// weld's spans (its #22284 review) and `a_hole_past_the_weld_s_span_does_not_refuse_it`.
#[test]
fn a_hole_between_the_spans_is_not_under_the_bead() {
    let hole = slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, LEG]);
    let parts = [&web, &base];
    let apart = BeadRun::new(&[(0.0, 0.3), (0.6, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let got = run_on_along(&parts, core::slice::from_ref(&joint), &apart).unwrap();
    close_to(solid(&got)[0], 0.5 * LEG * LEG * 70.0, 1e-6);
    assert_eq!(
        holes_told(&parts, core::slice::from_ref(&joint), &apart),
        []
    );
    let over = BeadRun::new(&[(0.3, 0.6)], [BeadEnd::Square; 2]).unwrap();
    let got = run_on_along(&parts, core::slice::from_ref(&joint), &over).unwrap();
    close_to(solid(&got)[0], 0.5 * LEG * LEG * 30.0, 1e-6);
    assert_eq!(
        holes_told(&parts, &[joint], &over),
        [HoleUnder { joint: 0, part: 1 }]
    );
}

/// Which toe lies over a hole (#29090): the whole tee has none, and the hole under the strip
/// of [`a_hole_under_the_strip_is_built_over`] is under the base's toe (the second part),
/// not the web's. Spans that meet are one span to the query as to the build: a narrow hole
/// across the top under the toe at y = 50 (49.996 to 50.004), the weld in two spans meeting
/// there, is told as for the whole joint, no end margin between them clearing it. The pin's
/// `the_hole_under_the_strip_is_found_on_its_side`, `spans_that_meet_tell_a_hole_where_they_meet`
/// and `holes_under_names_the_part_with_a_hole_under_its_toe`.
#[test]
fn the_hole_under_the_strip_is_told_on_its_side() {
    let (web, base, joint) = tee_parts(None, [LEG, LEG]);
    assert_eq!(holes_told(&[&web, &base], &[joint], &BeadRun::whole()), []);
    let hole = slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, LEG]);
    let before = scx_record::encode(&base).unwrap();
    assert_eq!(
        holes_told(&[&web, &base], &[joint], &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 1 }]
    );
    assert_eq!(scx_record::encode(&base).unwrap(), before, "a part changed");
    let narrow = slab([40.0, 49.996, -1.0], [4.0, 0.008, 12.0]);
    let (web, base, joint) = tee_parts(Some(narrow), [LEG, LEG]);
    let told = [HoleUnder { joint: 0, part: 1 }];
    let whole = BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Square; 2]).unwrap();
    assert_eq!(
        holes_told(&[&web, &base], core::slice::from_ref(&joint), &whole),
        told
    );
    let meet = BeadRun::new(&[(0.0, 0.5), (0.5, 1.0)], [BeadEnd::Square; 2]).unwrap();
    assert_eq!(holes_told(&[&web, &base], &[joint], &meet), told);
}

/// The hole query answers parts with no face of more than one loop at once, its joints not
/// read, which every weld may ask (#29090): the web's side and the base's bottom, which don't
/// meet, tell none where building the weld is refused. Spans that meet, and the whole joint,
/// are answered on a plain tee; spans that overlap are refused when the run is made, before
/// any query ([`BeadRun::new`]). A joint naming a part not given is refused. The pin's
/// `holes_under_answers_none_at_once_for_parts_with_no_hole` and
/// `the_hole_query_refuses_overlapping_spans_on_a_part_with_no_hole` (its spans checked in
/// the query; here a run is checked once, when made).
#[test]
fn the_hole_query_answers_none_at_once_for_parts_with_no_hole() {
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]);
    let base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let bottom = face_at(&base, [0.0, 0.0, 0.0], -Vec3::Z);
    let apart = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, bottom],
        legs: legs(LEG, LEG),
        curve: Curve::Line(
            scx_curve::Line::through(Point3::new(45.0, 0.0, 10.0), Point3::new(45.0, 100.0, 10.0))
                .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    assert!(run_on(&[&web, &base], core::slice::from_ref(&apart)).is_err());
    assert_eq!(
        holes_told(
            &[&web, &base],
            core::slice::from_ref(&apart),
            &BeadRun::whole()
        ),
        []
    );
    let (web, base, joint) = tee_parts(None, [LEG, LEG]);
    let meet = BeadRun::new(&[(0.0, 0.5), (0.5, 1.0)], [BeadEnd::Square; 2]).unwrap();
    assert_eq!(
        holes_told(&[&web, &base], core::slice::from_ref(&joint), &meet),
        []
    );
    assert!(BeadRun::new(&[(0.0, 0.7), (0.5, 1.0)], [BeadEnd::Square; 2]).is_err());
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        holes_under(&[&web], &[joint], &BeadRun::whole(), &cx),
        Err(BeadsError::NoPart { joint: 0, part: 1 })
    );
    assert_eq!(
        holes_under(&[&web, &base], &[], &BeadRun::whole(), &cx),
        Err(BeadsError::NoJoints)
    );
}

/// A round hole through the base on the joint (radius 5 about x = 45, y = 50) cuts it: the
/// web's foot lies on the base from y = 0 to 45 and from 55 to 100, two stretches. A hole
/// that cuts the joint is a gap, not a hole under the toe (one hole, one notice): each
/// stretch's bead is built, and no toe is told to lie over a hole. The pin's
/// `a_hole_cutting_the_joint_is_a_gap_not_a_hole_under_the_toe` (#29090).
#[test]
fn a_hole_cutting_the_joint_is_a_gap_not_a_hole_under_the_toe() {
    let d = doc();
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]);
    let frame = Frame::new(Point3::new(45.0, 50.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&frame, mm(5.0), mm(12.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let base = difference(&slab([0.0; 3], [100.0, 100.0, 10.0]), &rod);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let found = joints_found_between([&web, &base], [side, top], &cx).unwrap();
    assert_eq!(found.len(), 2, "{found:?}");
    for j in &found {
        let joint = BeadJoint::Faces {
            parts: [0, 1],
            faces: [side, top],
            legs: legs(LEG, LEG),
            curve: j.joint.curve.clone(),
            interval: j.joint.interval,
        };
        run_on(&[&web, &base], core::slice::from_ref(&joint)).unwrap();
        assert_eq!(holes_told(&[&web, &base], &[joint], &BeadRun::whole()), []);
    }
}

/// A hole through the base (x from 38 to 44, y from 44 to 56) that a station's toe, at x =
/// 39, lands in: the toe is over the hole, on the face once its holes are left out, and the
/// bead is built over it, the triangle along the 100. The pin's
/// `a_toe_inside_a_hole_at_a_station_is_built_over` (#29090).
#[test]
fn a_toe_inside_a_hole_at_a_station_is_built_over() {
    let hole = slab([38.0, 44.0, -1.0], [6.0, 12.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, LEG]);
    let got = run_on(&[&web, &base], core::slice::from_ref(&joint)).unwrap();
    close_to(solid(&got)[0], 0.5 * LEG * LEG * 100.0, 1e-9);
    assert_eq!(
        holes_told(&[&web, &base], &[joint], &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 1 }]
    );
}

/// A boss standing on the base on the strip (x from 40 to 44, y from 41 to 49, 5 high): its
/// rim on the base's top is concave, so it is no hole, and the bead, which would run into it,
/// is still refused with the leg that fits, no hole told. The pin's
/// `a_boss_on_the_strip_is_still_refused` (#29090).
#[test]
fn a_boss_on_the_strip_is_still_refused() {
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]);
    let base = union(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([40.0, 41.0, 10.0], [4.0, 8.0, 5.0]),
    );
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [side, top],
        [45.0, 0.0, 10.0],
        [45.0, 100.0, 10.0],
        [LEG, LEG],
    );
    let r = leg_room(run_on(&[&web, &base], core::slice::from_ref(&joint)));
    let Some(fit) = r.largest_leg(mm(zone())) else {
        panic!("no leg named: {r:?}")
    };
    assert!(fit.mm() <= 1.0 + zone() + SLACK, "{fit:?}: {r:?}");
    assert_eq!(holes_told(&[&web, &base], &[joint], &BeadRun::whole()), []);
}

/// A rod only 3 high standing on the plate, legs 6: the toe up the rod runs past its top. The
/// rod's side has its top circle as a loop too, but that loop runs round the cylinder, not a
/// hole, so the toe past it is still off the face and the bead is refused, with a leg no
/// longer than the rod. The pin's `a_toe_past_a_short_rod_s_end_is_still_refused` (#29090).
#[test]
fn a_toe_past_a_short_rod_s_end_is_still_refused() {
    let d = doc();
    let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let frame = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&frame, mm(15.0), mm(3.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let side = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .unwrap();
    let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
    let circle = scx_curve::Circle::new(frame, mm(15.0), scx_num::frame::Sense::Forward).unwrap();
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, top],
        legs: legs(LEG, LEG),
        curve: Curve::Circle(circle),
        interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
    };
    let r = leg_room(run_on(&[&rod, &plate], &[joint]));
    let Some(fit) = r.largest_leg(mm(zone())) else {
        panic!("no leg named: {r:?}")
    };
    assert!(fit.mm() <= 3.0 + zone() + SLACK, "{fit:?}: {r:?}");
}

/// A hole in the piece a toe runs on onto past a split of its face lies under the toe too
/// (#29090): one body, the tee's base top split 3 from the joint ([`split_at_42`]), a hole
/// through the next piece at x from 39.5 to 41.5 under the toe at legs 6 (x = 39), and one
/// with the toe inside it (x from 38 to 41, y from 45 to 55). The bead is built over each,
/// the triangle along the 100, and the hole is told as one on the face the joint lies on is.
/// The pin's `a_hole_past_a_split_of_the_toe_s_face_is_told` and
/// `a_toe_inside_a_hole_past_a_split_of_its_face_builds_over_it`.
#[test]
fn a_hole_past_a_split_of_the_toe_s_face_is_built_over_and_told() {
    for hole in [
        slab([39.5, 41.0, -1.0], [2.0, 8.0, 12.0]),
        slab([38.0, 45.0, -1.0], [3.0, 10.0, 12.0]),
    ] {
        let t = split_at_42(&difference(&tee(), &hole));
        let edge = edge_at(&t, [45.0, 50.0, 10.0]);
        let got = run(&t, &[joint(edge, LEG, LEG)], Crown::Flat).unwrap();
        close_to(solid(&got)[0], 0.5 * LEG * LEG * LENGTH, 1e-9);
        let joints = [BeadJoint::Edge {
            part: 0,
            joint: joint(edge, LEG, LEG),
        }];
        assert_eq!(
            holes_told(&[&t], &joints, &BeadRun::whole()),
            [HoleUnder { joint: 0, part: 0 }]
        );
    }
}

/// One body whose station toe lands inside a hole (x from 38 to 44, y from 44 to 56): the
/// exact bead's own room ignores the hole too, so the exact bead is built, not refused or
/// left to the fitted one. A convex crown 1 high tells them apart: over the hole it is the
/// same bead as on the body with no hole, to rounding, and the body is told. The pin's
/// `one_body_keeps_its_exact_bead_over_a_hole` and the one-body half of
/// `holes_under_names_the_part_with_a_hole_under_its_toe` (#29090).
#[test]
fn one_body_keeps_its_exact_bead_over_a_hole() {
    let body = |hole: bool| {
        let mut base = slab([0.0; 3], [100.0, LENGTH, 10.0]);
        if hole {
            base = difference(&base, &slab([38.0, 44.0, -1.0], [6.0, 12.0, 12.0]));
        }
        union(&slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]), &base)
    };
    let crowned = |one: &Brep| {
        let edge = edge_at(one, [45.0, 50.0, 10.0]);
        let got = run(one, &[joint(edge, LEG, LEG)], Crown::Convex(mm(1.0))).unwrap();
        (solid(&got)[0], edge)
    };
    let holed = body(true);
    let ((with, edge), (without, _)) = (crowned(&holed), crowned(&body(false)));
    close_to(with, without, 1e-9);
    let joints = [BeadJoint::Edge {
        part: 0,
        joint: joint(edge, LEG, LEG),
    }];
    assert_eq!(
        holes_told(&[&holed], &joints, &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 0 }]
    );
}

/// A notch cut into the base from its edge to behind the web (x from -1 to 30, y from 40 to
/// 60): a leg of 20 along the base puts the toes in it. The notch is part of the top's outer
/// boundary, not a hole the bead could be built over (#29090). Refused with the largest leg
/// whose toes stay on the top, 15 (to the notch's side at x = 30), which builds. The pin's
/// `a_toe_in_a_notch_of_the_other_body_s_face_is_refused_with_the_leg_that_fits`.
#[test]
fn a_toe_in_a_notch_of_the_other_part_s_face_names_the_leg_that_fits() {
    let notch = || slab([-1.0, 40.0, -1.0], [31.0, 20.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(notch()), [LEG, 20.0]);
    let r = leg_room(run_on(&[&web, &base], &[joint]));
    let BeadRefusal::ToeOffFace { room, .. } = r else {
        panic!("{r:?}")
    };
    let fit = room.mm();
    assert!(
        fit >= 15.0 - bracket(15.0) - zone() && fit <= 15.0 + zone() + SLACK,
        "{fit}"
    );
    let (web, base, joint) = tee_parts(Some(notch()), [LEG, fit]);
    run_on(&[&web, &base], &[joint]).unwrap();
}

/// Small legs on the tee, down to a tenth of a millimetre: the strip's proof starts from the
/// edges' and the joint's spans and halves only where it needs to, so it finishes as the
/// leg shrinks. The pin's `small_legs_on_the_tee_are_proved_on_the_faces`.
#[test]
fn small_legs_on_the_tee_are_proved_on_the_faces() {
    for leg in [0.5, 0.2, 0.1] {
        let (web, base, joint) = tee_parts(None, [leg, leg]);
        let got = run_on(&[&web, &base], &[joint]).unwrap_or_else(|e| panic!("leg {leg}: {e}"));
        close_to(solid(&got)[0], 0.5 * leg * leg * 100.0, 1e-6);
    }
}

/// A rod of radius 15 about (50, 50) from `from` to z = 60, with `cut` taken from it, on a
/// plate 100 by 100, 10 thick, as two parts: the joint round the rod's foot at z = 10
/// between the rod's face (parts[0]) and the plate's top (parts[1]), legs `legs_`.
fn rod_parts(from: f64, cut: Option<Brep>, legs_: [f64; 2]) -> (Brep, Brep, BeadJoint) {
    let d = doc();
    let axis = Frame::new(Point3::new(50.0, 50.0, from), Vec3::Z, Vec3::X).unwrap();
    let made =
        scx_make::cylinder(&axis, mm(15.0), mm(60.0 - from), &mut PlainCx::new().cx(&d)).unwrap();
    let mut rod = made.body;
    let mut side = made.faces.wall;
    if let Some(cut) = cut {
        rod = difference(&rod, &cut);
        side = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .unwrap();
    }
    let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
    let frame = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let circle = scx_curve::Circle::new(frame, mm(15.0), scx_num::frame::Sense::Forward).unwrap();
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, top],
        legs: legs(legs_[0], legs_[1]),
        curve: Curve::Circle(circle),
        interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
    };
    (rod, plate, joint)
}

/// A rod sunk 2 into the plate (its foot at z = 8): the rod's face goes on past the joint on
/// the side away from the bead, and its bottom edge lies 2 below the root, inside the leg's
/// reach but not on the strip. On a curved support that edge is told off the strip by the
/// strip's enclosure, not refused. The pin's
/// `an_edge_of_a_curved_face_beyond_the_root_is_not_on_the_strip`.
#[test]
fn an_edge_of_a_curved_face_beyond_the_root_is_not_on_the_strip() {
    let (rod, plate, joint) = rod_parts(8.0, None, [LEG, LEG]);
    run_on(&[&rod, &plate], &[joint]).unwrap();
}

/// A pocket cut into the rod's face on the strip (x from 48 to 52, y from 62 to 68, z from
/// `bottom` to 14): its rim on the rod's face is convex all along, a hole in the face that
/// doesn't cross the joint, so the bead is built over it (#29090): the same bead as on the
/// rod with no pocket, near the ring's section (legs 6 by 6, its centroid 2 out from the
/// rod's face at radius 17) turned about the rod's axis, 18 · 2π · 17 by Pappus, and the
/// rod's part is told.
fn pocket_built_over(bottom: f64) {
    let pocket = slab([48.0, 62.0, bottom], [4.0, 6.0, 14.0 - bottom]);
    let (rod, plate, joint) = rod_parts(10.0, Some(pocket), [LEG, LEG]);
    let got = run_on(&[&rod, &plate], core::slice::from_ref(&joint)).unwrap();
    let (plain, plate, whole) = rod_parts(10.0, None, [LEG, LEG]);
    let want = solid(&run_on(&[&plain, &plate], &[whole]).unwrap())[0];
    close_to(solid(&got)[0], want, 1e-9);
    let pappus = 0.5 * LEG * LEG * core::f64::consts::TAU * (15.0 + LEG / 3.0);
    close_to(want, pappus, 1e-3);
    assert_eq!(
        holes_told(&[&rod, &plate], &[joint], &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 0 }]
    );
}

/// A dimple and a pocket of the same depth in the rod's side on the strip: a ball of radius 2
/// about (50, 66, 13) cut into it (its rim between the rod's side and the ball, both curved)
/// and a box at the same place (x from 48 to 52, y from 63 to 67, z from 11.27 to 14.73, its
/// rim beside planes). Each is a hole whose rim is proved convex all along, so the bead is
/// built over it, the same ring as on the plain rod, and the rod's part is told. The pin
/// (22ba5d37ce, `weld_among`) builds the pocket's ring (1922.6414, the hole told) but refuses
/// the dimple with a leg of 1.268 that it says does not build, telling no hole: its
/// `rim_falls_away` needs a planar face beside the rim (`weld-dimple-rim-not-a-hole`, docs/12).
#[test]
fn a_dimple_in_a_curved_face_on_the_strip_is_built_over_as_a_pocket_is() {
    let d = doc();
    let centre = Frame::new(Point3::new(50.0, 66.0, 13.0), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&centre, mm(2.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let pocket = slab([48.0, 63.0, 11.27], [4.0, 4.0, 3.46]);
    let (plain, plate, whole) = rod_parts(10.0, None, [LEG, LEG]);
    let want = solid(&run_on(&[&plain, &plate], &[whole]).unwrap())[0];
    for cut in [ball, pocket] {
        let (rod, plate, joint) = rod_parts(10.0, Some(cut), [LEG, LEG]);
        let got = run_on(&[&rod, &plate], core::slice::from_ref(&joint)).unwrap();
        close_to(solid(&got)[0], want, 1e-9);
        assert_eq!(
            holes_told(&[&rod, &plate], &[joint], &BeadRun::whole()),
            [HoleUnder { joint: 0, part: 0 }]
        );
    }
}

/// The pocket of [`a_pocket_in_a_curved_face_on_the_strip_is_built_over`] (a
/// quarter turn round the rod, about 0.229 to 0.271 of it) between two spans that meet
/// across the rod's seam, 0 to 0.2 and 0.3 to 1 of the turn: no margin at the seam, the
/// strip proved over the spans only, and the bead builds, the ring's section (legs 6 by 6,
/// its centroid 2 out from the rod's face at radius 17) swept over 0.9 of the turn,
/// 18 · 2π · 17 · 0.9 by Pappus. The pin's `toes_on_bodies` over the weld's spans.
#[test]
fn a_pocket_between_spans_across_the_seam_is_not_under_the_bead() {
    let pocket = slab([48.0, 62.0, 11.0], [4.0, 6.0, 3.0]);
    let (rod, plate, joint) = rod_parts(10.0, Some(pocket), [LEG, LEG]);
    let apart = BeadRun::new(&[(0.0, 0.2), (0.3, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let got = run_on_along(&[&rod, &plate], &[joint], &apart).unwrap();
    let want = 0.5 * LEG * LEG * core::f64::consts::TAU * (15.0 + LEG / 3.0) * 0.9;
    close_to(solid(&got)[0], want, 1e-4);
}

/// The pocket's lower edge 1 from the root. The pin's
/// `a_pocket_in_a_curved_face_on_the_strip_is_built_over` (#29090; before it refused with
/// the leg that fits).
#[test]
fn a_pocket_in_a_curved_face_on_the_strip_is_built_over() {
    pocket_built_over(11.0);
}

/// The pocket's lower edge 2.99 from the root, where the strip's proof at the first leg the
/// fit's search tried (3) did not finish: built over too, no search run. The pin's
/// `a_pocket_at_the_first_leg_tried_is_built_over` (#29090).
#[test]
fn a_pocket_at_the_first_leg_tried_is_built_over() {
    pocket_built_over(12.99);
}

// ---- one entry picks the build per bead (PF86, #25102) ----------------------------------

/// The plate with a rod (radius 15 about (50, 50)) and a 20 block (from (10, 10)) standing
/// on it, one part: the rod's foot a circle, the block's feet straight between planes.
fn rod_and_block_on_plate() -> Brep {
    let d = doc();
    let axis = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&axis, mm(15.0), mm(40.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let part = union(&slab([0.0; 3], [100.0, 100.0, 10.0]), &rod);
    union(&part, &slab([10.0, 10.0, 10.0], [20.0, 20.0, 20.0]))
}

/// The rod's foot on the plate: the circle edge at z = 10.
fn rod_foot(body: &Brep) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && (e.start().point().z - 10.0).abs() < 1e-9
        })
        .unwrap()
        .id()
}

/// The build is chosen per bead: in one call a straight joint between two planes (the
/// block's foot) is the closed form's bead while the rod's foot is built by the toes, each
/// the same body as when built alone, flat, legs 6: the block's foot a plane crown and the
/// triangle along its 20, the rod's the section turned about its axis. The pin's
/// `a_planar_and_a_curved_bead_in_one_call_are_each_built_as_alone`.
#[test]
fn a_planar_and_a_curved_bead_in_one_call_are_each_built_as_alone() {
    let part = rod_and_block_on_plate();
    let round = rod_foot(&part);
    let straight = edge_at(&part, [20.0, 10.0, 10.0]);
    let l = 6.0;
    let both = run(
        &part,
        &[joint(straight, l, l), joint(round, l, l)],
        Crown::Flat,
    )
    .unwrap();
    for (bead, edge) in both.iter().zip([straight, round]) {
        let alone = run(&part, &[joint(edge, l, l)], Crown::Flat).unwrap();
        assert_eq!(bytes(bead), bytes(&alone[0]), "{edge:?} not as alone");
    }
    assert_eq!(both[0].faces.crowns.len(), 1);
    assert!(matches!(
        both[0]
            .done
            .body
            .face(both[0].faces.crowns[0])
            .unwrap()
            .surface(),
        Surface::Plane(_)
    ));
    close(volume(&both[0].done.body), l * l / 2.0 * 20.0);
    let ring = l * l / 2.0 * 2.0 * core::f64::consts::PI * (15.0 + l / 3.0);
    let got = volume(&both[1].done.body);
    assert!((got - ring).abs() < 1e-3 * ring, "{got} {ring}");
}

/// A span over the whole edge, square at both ends, is the whole run: the same bead as no
/// span, the closed form's where the joint is straight between planes. On a face narrower
/// than the leg both name the room exactly. The pin (#25102) builds a named whole-edge span
/// by its foot blend instead, refused there with no toe at the leg; the closed form is the
/// exact bead, so scx keeps it (the pin's
/// `a_face_narrower_than_the_body_s_resolution_leaves_no_room`, its #25102 part).
#[test]
fn a_span_over_the_whole_edge_is_the_whole_bead() {
    let (part, e, top) = narrow_top(0.05);
    let whole = BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Square; 2]).unwrap();
    assert!(whole.is_whole());
    let named = alone(run_welds_on(
        &part,
        &[along_top(e, top, 1.0)],
        Crown::Flat,
        &whole,
    ));
    for r in [run(&part, &[along_top(e, top, 1.0)], Crown::Flat), named] {
        let BeadRefusal::LegPastFace { room, .. } = leg_room(r) else {
            panic!("not the closed form's room")
        };
        close(room.mm(), 0.05);
    }
}

/// A crown too large for both a planar and a curved bead in one call names the smallest
/// fit over both: legs 4, a sagitta of 3, the straight bead's bound the planar section's
/// and the rod's its overhang bound, `(c / 2) tan(22.5°)` (1.1716), which is the smaller.
/// Built at that fit, both beads are made. The pin's #25102 follow-up (the planar group's
/// fit named over the foot blend's joints too).
#[test]
fn a_crown_too_large_for_a_planar_and_a_curved_bead_names_the_smaller_fit() {
    let part = rod_and_block_on_plate();
    let js = [
        joint(edge_at(&part, [20.0, 10.0, 10.0]), 4.0, 4.0),
        joint(rod_foot(&part), 4.0, 4.0),
    ];
    let err = run(&part, &js, Crown::Convex(mm(3.0))).unwrap_err();
    let fit = err.largest_sagitta(mm(1e-5)).unwrap().mm();
    let bound = 0.5 * f64::sqrt(32.0) * fmath::tan(core::f64::consts::FRAC_PI_8);
    assert!(fit <= bound && fit >= bound - 2e-4, "{fit} {bound}");
    let ok = run(&part, &js, Crown::Convex(mm(fit))).unwrap();
    assert_eq!(ok.len(), 2);
}

// ---- a branch tube on a main tube (#23874) ------------------------------------------------

/// A main tube of diameter 40 along z from z = -60 to 60, and a branch of diameter 20 from its
/// axis along x, 60 long, united: the joint line is the edges lying on both cylinders, in
/// order along it. The pin's `tubes(branch_on_main(10, x))`, where the joint is one edge;
/// here the union cuts it at the tubes' seams into three edges that run on.
fn branch_on_main() -> (Brep, Vec<EdgeId>) {
    branch_on_main_of(60.0)
}

/// [`branch_on_main`] with a branch `length` long.
fn branch_on_main_of(length: f64) -> (Brep, Vec<EdgeId>) {
    let d = doc();
    let main = Frame::new(Point3::new(0.0, 0.0, -60.0), Vec3::Z, Vec3::X).unwrap();
    let main = scx_make::cylinder(&main, mm(20.0), mm(120.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let branch = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let branch = scx_make::cylinder(&branch, mm(10.0), mm(length), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let part = union(&main, &branch);
    let joints: Vec<EdgeId> = part
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (fmath::hypot(p.x, p.y) - 20.0).abs() < 1e-5
                && (fmath::hypot(p.y, p.z) - 10.0).abs() < 1e-5
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(joints.len(), 3, "{joints:?}");
    (part, joints)
}

/// The joint's face on the main tube (`main`) or on the branch.
fn tube_face(part: &Brep, e: EdgeId, main: bool) -> FaceId {
    part.edge(e)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c)
                if ((c.radius().mm() - 20.0).abs() < 1e-9) == main)
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// Every joint of the tee, legs `leg` along the main tube's face (`main`) or the branch's,
/// and 4 along the other.
fn tee_joints(part: &Brep, es: &[EdgeId], main: bool, leg: f64) -> Vec<Joint> {
    es.iter()
        .map(|&e| Joint {
            edge: e,
            legs: legs(leg, 4.0),
            along: Some(tube_face(part, e, main)),
            across: None,
        })
        .collect()
}

/// Round the tee the flat bead with 4 mm legs is one weld of the joint's three edges, of
/// 526.83 mm3: the pin's `a_bead_body_runs_round_a_tube_joint` (526.83, against 526.847 by
/// independent slices of its true section times the step of its centroid along the joint).
/// The three edges run on along one curve, so they are one bead, as the pin's one edge:
/// the same body whichever order they are picked in.
#[test]
fn a_bead_body_runs_round_a_tube_joint() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let welds = run_welds(&part, &js, Crown::Flat).unwrap();
    let [weld] = &welds[..] else {
        panic!("{} welds", welds.len())
    };
    assert_eq!(weld.joints().as_ref(), &[0, 1, 2]);
    let got = volume(weld.body());
    assert!((got - 526.83).abs() <= 0.05, "{got}");
    let turned: Vec<Joint> = js.iter().rev().copied().collect();
    let again = run_welds(&part, &turned, Crown::Flat).unwrap();
    let [w] = &again[..] else {
        panic!("{} welds", again.len())
    };
    assert_eq!(
        scx_record::encode(w.body()).unwrap(),
        scx_record::encode(weld.body()).unwrap()
    );
}

/// A crown too large for the tee names the lower end of its bound enclosed over the whole
/// joint (the pin's `bound_over`), and a bead at it builds: concave and convex, legs 4. The
/// pin's `the_bound_enclosed_over_a_joint_is_below_the_bound_at_every_parameter` (its tee),
/// through the refusal; its check against the bound at 2001 parameters reads the foot blend's
/// own bound, which scx does not expose, and the rod's case is `bead`'s
/// `rod_bead_sagitta_past_its_bound_names_the_fit`.
#[test]
fn a_crown_too_large_for_a_tee_names_the_bound_enclosed_over_it() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    for crown in [Crown::Concave as fn(Length) -> Crown, Crown::Convex] {
        let err = run_welds(&part, &js, crown(mm(5.0))).unwrap_err();
        let fit = err
            .largest_sagitta(mm(1e-5))
            .unwrap_or_else(|| panic!("{err:?}"))
            .mm();
        assert!(fit > 0.0 && fit < 5.0, "{fit}");
        let welds =
            run_welds(&part, &js, crown(mm(fit))).unwrap_or_else(|e| panic!("{fit}: {e:?}"));
        assert_eq!(welds.len(), 1);
        println!("tee fit {fit}");
    }
}

/// The joint's three edges at `leg` along the main tube's face (`main`) or the branch's.
fn tee_welds(part: &Brep, es: &[EdgeId], main: bool, leg: f64) -> Result<Vec<Weld>, BeadsError> {
    run_welds(part, &tee_joints(part, es, main, leg), Crown::Flat)
}

/// A leg is named only where that side's feet are proved at it, and "no toe at the leg"
/// only where the face's section is proved not to reach the leg (#23874). Along the main
/// tube no point of its face in some station's plane is 45 from the root (its section across
/// the joint's side is a circle whose far side is 40 from it), so a leg of 45 is refused as
/// `NoToe` for the joint (each of its three edges), naming the main tube's face and a leg
/// below 45, and the bead at the leg named builds. Along the branch the toe at 45 lies past
/// its end, 40 from the root on top: scx refuses that as `ToeOffFace` with a room of 40 (the
/// pin's foot solve does not reach a toe on the face there and names `NoToeAtLeg`). The
/// pin's `a_leg_too_large_on_a_tee_names_a_leg_whose_feet_are_proved`.
#[test]
fn a_leg_too_large_on_a_tee_names_a_leg_whose_feet_are_proved() {
    let (part, es) = branch_on_main();
    let Err(BeadsError::Joints(all)) = tee_welds(&part, &es, true, 45.0) else {
        panic!("a leg of 45 along the main tube is not refused per joint")
    };
    assert_eq!(all.iter().map(|f| f.joint).collect::<Vec<_>>(), [0, 1, 2]);
    let BeadError::Refused(BeadRefusal::NoToe {
        face,
        fit: Some(fit),
        ..
    }) = all[0].error
    else {
        panic!("{all:?}")
    };
    assert!(all.iter().all(|f| f.error == all[0].error), "{all:?}");
    assert_eq!(face, tube_face(&part, es[0], true));
    let fit = fit.mm();
    assert!(fit > 0.0 && fit < 45.0, "{fit}");
    if let Err(r) = tee_welds(&part, &es, true, fit) {
        panic!("the bead at the leg named, {fit}: {r:?}");
    }
    let Err(BeadsError::Joints(all)) = tee_welds(&part, &es, false, 45.0) else {
        panic!("a leg of 45 along the branch is not refused per joint")
    };
    assert_eq!(all.len(), 3, "{all:?}");
    let BeadError::Refused(BeadRefusal::ToeOffFace { face, room, .. }) = all[0].error else {
        panic!("{all:?}")
    };
    assert_eq!(face, tube_face(&part, es[0], false));
    assert!(room.mm() > 40.0 - 1e-4 && room.mm() <= 40.0, "{room:?}");
}

/// A leg the face reaches is never refused for having no toe (#23874): round the tee every
/// station's section of each face reaches at least 40 from the root, so a leg of 22 has a
/// toe on both faces all along the joint. Whatever refuses it, it is not `NoToe`. Along the
/// branch a leg of 22 is past the joint's radius of curvature at its saddles (17.3), so the
/// toe runs back against the stations there and the bead is refused as `ToeFolds` on the
/// branch's face (row PF1580: the crown built before folded, and `scx_check` rejected it);
/// the pin refuses it too, as `NotCertified`. The pin's
/// `a_leg_both_faces_of_a_tee_reach_is_not_refused_for_no_toe`.
#[test]
fn a_leg_both_faces_of_a_tee_reach_is_not_refused_for_no_toe() {
    let (part, es) = branch_on_main();
    let e = tee_welds(&part, &es, false, 22.0).unwrap_err();
    assert!(!format!("{e:?}").contains("NoToe"), "{e:?}");
    assert_eq!(
        folds_on(&e, 22.0),
        Some(tube_face(&part, es[0], false)),
        "{e:?}"
    );
    let e = tee_welds(&part, &es, true, 22.0).unwrap_err();
    assert!(!format!("{e:?}").contains("NoToe"), "{e:?}");
}

/// The face every joint's refusal names as the one whose toe runs back against the
/// stations (`ToeFolds`), with the leg asked and the toe named, checked: the leg is
/// `leg` and the toe lies on the branch tube (radius 10 about x).
fn folds_on(e: &BeadsError, leg: f64) -> Option<FaceId> {
    let BeadsError::Joints(all) = e else {
        return None;
    };
    let mut faces = all.iter().map(|f| match f.error {
        BeadError::Refused(BeadRefusal::ToeFolds {
            face,
            leg: asked,
            at,
        }) => {
            assert!((asked.mm() - leg).abs() < 1e-12, "{asked:?}");
            assert!((fmath::hypot(at.y, at.z) - 10.0).abs() < 1e-6, "{at:?}");
            Some(face)
        }
        _ => None,
    });
    let first = faces.next()??;
    faces.all(|f| f == Some(first)).then_some(first)
}

/// Row PF1580: each edge of the tee's joint alone, with a leg of 22 along the branch, is
/// refused as `ToeFolds` on the branch's face, decided before any of it is built. Before,
/// each built a bead whose crown crossed its own end plane and came back (`scx_check` at full
/// scope: `SurfaceFlaw { Folds }` on the crown, `RadialOrder`, `FacesCross`). The toe it
/// names lies on the branch, 22 from the joint. At a leg of 16, below the joint's least
/// radius of curvature towards the branch (17.3, at the saddles), the joint's bead builds
/// as one solid.
#[test]
fn a_leg_past_the_joints_curvature_folds_its_toe_and_is_refused() {
    let (part, es) = branch_on_main();
    let branch = tube_face(&part, es[0], false);
    for &e in &es {
        let err = tee_welds(&part, &[e], false, 22.0).unwrap_err();
        assert_eq!(folds_on(&err, 22.0), Some(branch), "{err:?}");
    }
    let welds = tee_welds(&part, &es, false, 16.0).unwrap();
    let [weld] = &welds[..] else {
        panic!("{} welds", welds.len())
    };
    assert_eq!(class(weld.body()), Class::Solid);
}

/// A refusal's size is searched over the whole weld, not the failed piece's alone: round the
/// tee the concave bound changes along the joint, and a stitch of three short spans that is
/// too deep names the least depth any of its spans names alone, to the bit, and at exactly
/// that depth the stitch builds. Both ways round the joint, so that in one the first span
/// is not the tightest. The pin's `a_stitch_too_deep_names_the_least_depth_of_its_spans`.
#[test]
fn a_stitch_too_deep_names_the_least_depth_of_its_spans() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let bead = |spans: &[(f64, f64)], h: f64| {
        let along = BeadRun::new(spans, [BeadEnd::Square; 2]).unwrap();
        run_welds_on(&part, &js, Crown::Concave(mm(h)), &along)
    };
    for stitch in [
        [(0.02, 0.08), (0.10, 0.16), (0.18, 0.24)],
        [(0.76, 0.82), (0.84, 0.90), (0.92, 0.98)],
    ] {
        // a depth of 1.3 is too deep for every span here: each call is refused with a depth
        let depth = |spans: &[(f64, f64)]| {
            let Err(e) = bead(spans, 1.3) else {
                panic!("{spans:?} was built at a depth of 1.3")
            };
            e.largest_sagitta(mm(zone())).map_or_else(
                || panic!("{spans:?} refused without a depth: {e:?}"),
                Length::mm,
            )
        };
        let alone: Vec<f64> = stitch.iter().map(|&s| depth(&[s])).collect();
        let least = alone.iter().copied().fold(f64::INFINITY, f64::min);
        let together = depth(&stitch);
        println!("spans alone {alone:?}, together {together}");
        assert_eq!(
            together.to_bits(),
            least.to_bits(),
            "{together} against {alone:?}"
        );
        assert!(bead(&stitch, together).is_ok(), "{together}");
    }
}

/// Shaped ends round the tee (#18495): two spans of the joint, each with a taper at its start
/// and a round at its end, build as solids holding less than the square-ended spans and more
/// than half of them, flat and convex. A span too short for its two ends is refused as
/// `SpanShort` round the tube, and between the plates for either shape. The pin's
/// `shaped_ends_are_built_round_a_tube_and_short_spans_are_refused` (its face counts read the
/// pin's procedural definitions, which scx's bead faces do not carry: the volumes stand in).
#[test]
fn shaped_ends_are_built_round_a_tube_and_short_spans_are_refused() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let spans = [(0.1, 0.4), (0.6, 0.9)];
    let shaped = BeadRun::new(&spans, [BeadEnd::Taper, BeadEnd::Round]).unwrap();
    let square = BeadRun::new(&spans, [BeadEnd::Square; 2]).unwrap();
    let total = |welds: &[Weld]| -> f64 {
        welds
            .iter()
            .map(|w| {
                assert_eq!(class(w.body()), Class::Solid);
                volume(w.body())
            })
            .sum()
    };
    let short = BeadRun::new(&[(0.5, 0.52)], [BeadEnd::Taper, BeadEnd::Round]).unwrap();
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let got = total(&run_welds_on(&part, &js, crown, &shaped).unwrap());
        let full = total(&run_welds_on(&part, &js, crown, &square).unwrap());
        assert!(got < full && got > 0.5 * full, "{crown:?}: {got} of {full}");
        let err = run_welds_on(&part, &js, crown, &short).unwrap_err();
        assert!(
            format!("{err:?}").contains("SpanShort"),
            "{crown:?}: {err:?}"
        );
    }
    let t = tee();
    let j = [joint(edge_at(&t, [55.0, 50.0, 10.0]), LEG, LEG)];
    for e in [BeadEnd::Taper, BeadEnd::Round] {
        let short = BeadRun::new(&[(0.5, 0.52)], [e; 2]).unwrap();
        let err = run_welds_on(&t, &j, Crown::Convex(mm(1.0)), &short).unwrap_err();
        assert!(format!("{err:?}").contains("SpanShort"), "{e:?}: {err:?}");
    }
}

// ---- joints between two parts' faces (PF1393) ------------------------------------------

/// A web standing on a base, two parts: the web's side meets the base's top along the web's
/// foot, one joint whichever face is named first, the line at x = 45, z = 10 over the web's
/// length. The web's other side meets it at x = 55; the web's top meets it nowhere. The
/// pin's `joints_between` on its web-on-a-base case.
#[test]
fn a_web_on_a_base_meets_it_along_its_foot() {
    let (web, base, _) = tee_parts(None, [LEG, LEG]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let other = face_at(&web, [55.0, 0.0, 0.0], Vec3::X);
    let roof = face_at(&web, [0.0, 0.0, 60.0], Vec3::Z);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let foot = |j: &FaceJoint, x: f64| {
        let a = j.curve.point(j.interval.min());
        let b = j.curve.point(j.interval.max());
        let on = |q: Point3| (q.x - x).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9;
        on(a) && on(b) && ((a.y - b.y).abs() - LENGTH).abs() < 1e-9
    };
    for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
        let got = joints_between(parts, faces, &cx).unwrap();
        assert_eq!(got.len(), 1, "{faces:?}: {got:?}");
        assert!(foot(&got[0], 45.0), "{got:?}");
    }
    let got = joints_between([&web, &base], [other, top], &cx).unwrap();
    assert!(got.len() == 1 && foot(&got[0], 55.0), "{got:?}");
    assert_eq!(
        joints_between([&web, &base], [roof, top], &cx).unwrap(),
        Vec::new()
    );
    assert_eq!(
        joints_between([&web, &web], [side, side], &cx),
        Err(JointError::SameFace { face: side })
    );
}

/// A rod standing on a plate, two parts, meets it along its foot's circle (radius 15 at
/// z = 10). A base ending at x = 45 under a web standing beyond it: the base's top edge and
/// the web's foot lie on one line, found from both faces as one joint in either order. The
/// pin's `joints_between` rod case and the first half of
/// `joints_overlapping_only_in_part_are_refused_in_either_order`.
#[test]
fn a_rod_meets_its_plate_round_its_foot_and_a_shared_line_is_one_joint() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let (rod, plate, joint) = rod_parts(10.0, None, [LEG, LEG]);
    let BeadJoint::Faces { faces, .. } = joint else {
        panic!("{joint:?}")
    };
    let got = joints_between([&rod, &plate], faces, &cx).unwrap();
    assert_eq!(got.len(), 1, "{got:?}");
    let Curve::Circle(c) = &got[0].curve else {
        panic!("{got:?}")
    };
    assert!((c.radius().mm() - 15.0).abs() < 1e-9, "{c:?}");
    assert!(
        (c.frame().origin() - Point3::new(50.0, 50.0, 10.0)).length() < 1e-9,
        "{c:?}"
    );

    let base = slab([0.0; 3], [45.0, LENGTH, 10.0]);
    let web = slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    for (parts, faces) in [([&web, &base], [side, top]), ([&base, &web], [top, side])] {
        let got = joints_between(parts, faces, &cx).unwrap();
        assert_eq!(got.len(), 1, "one joint found from both faces: {got:?}");
    }
}

/// The angle between two parts' faces where they meet: square for a web on a base and a rod
/// on a plate, at the first joint found or along a joint given; `None` for faces that meet
/// nowhere. The pin's `meet_angle` and `between_angle`.
#[test]
fn the_angle_where_two_parts_meet_is_read_at_their_joint() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let square = |a: f64| (a - core::f64::consts::FRAC_PI_2).abs() < 1e-9;
    let (web, base, _) = tee_parts(None, [LEG, LEG]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let roof = face_at(&web, [0.0, 0.0, 60.0], Vec3::Z);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let got = meet_angle([&web, &base], [side, top], &cx).unwrap();
    assert!(got.is_some_and(square), "{got:?}");
    assert_eq!(meet_angle([&web, &base], [roof, top], &cx).unwrap(), None);
    let joint = joints_between([&base, &web], [top, side], &cx)
        .unwrap()
        .remove(0);
    let got = between_angle([&base, &web], [top, side], &joint, &cx).unwrap();
    assert!(square(got), "{got}");
    assert_eq!(
        between_angle([&web, &base], [roof, top], &joint, &cx),
        Err(JointError::NotJoint)
    );
    let (rod, plate, j) = rod_parts(10.0, None, [LEG, LEG]);
    let BeadJoint::Faces { faces, .. } = j else {
        panic!("{j:?}")
    };
    let got = meet_angle([&rod, &plate], faces, &cx).unwrap();
    assert!(got.is_some_and(square), "{got:?}");
}

/// A leg along the branch proved at its room (#23874). The tee's branch is 60 long, so
/// along it a leg is stopped by the joint's curvature (`ToeFolds` past 17.3) long before the
/// branch's end, and no branch leg reaches its room. With the branch 25 long its face ends at
/// x = 25, and its joint runs from x = 17.3 (at the sides) to x = 20 (top and bottom), so the
/// leg that reaches the end is least at the top, where the station's plane is the plane of
/// the branch's axis: exactly `25 - 20 = 5`. A leg of 45 is refused as `ToeOffFace`, naming
/// that room, on each edge of the joint; a bead at the room builds one solid, and at a
/// hundredth more is refused with the same room.
#[test]
fn a_branch_leg_at_its_room_is_built() {
    let (part, es) = branch_on_main_of(25.0);
    let Err(BeadsError::Joints(all)) = tee_welds(&part, &es, false, 45.0) else {
        panic!("a leg of 45 along the short branch is not refused per joint")
    };
    assert_eq!(all.len(), 3, "{all:?}");
    let BeadError::Refused(BeadRefusal::ToeOffFace { face, room, .. }) = all[0].error else {
        panic!("{all:?}")
    };
    assert!(all.iter().all(|f| f.error == all[0].error), "{all:?}");
    assert_eq!(face, tube_face(&part, es[0], false));
    let room = room.mm();
    assert!((room - 5.0).abs() <= 1e-5, "{room}");
    let welds = tee_welds(&part, &es, false, room).unwrap_or_else(|e| panic!("at {room}: {e:?}"));
    let [weld] = &welds[..] else {
        panic!("{} welds", welds.len())
    };
    assert_eq!(class(weld.body()), Class::Solid);
    assert!(volume(weld.body()) > 0.0);
    let Err(BeadsError::Joints(past)) = tee_welds(&part, &es, false, room + 0.01) else {
        panic!("a leg a hundredth past the room is not refused")
    };
    let BeadError::Refused(BeadRefusal::ToeOffFace { room: again, .. }) = past[0].error else {
        panic!("{past:?}")
    };
    assert!((again.mm() - room).abs() <= 1e-5, "{again:?}");
}

// ---- the pin's two-body corners (#15130, `foot_blend_two_bodies`; row TG109) -----------------
//
// The pin's nine two-body tests, as outcomes here. Already covered above: the plate on a plate
// (`a_bead_between_two_parts_is_its_triangle_as_on_their_union`), a hole under the strip and a
// toe in a notch (`a_hole_under_the_strip_is_built_over`,
// `a_toe_in_a_notch_of_the_other_part_s_face_names_the_leg_that_fits`), small legs, the sunk rod
// and the pocket in the rod's face. Added here: the lapped plate, the rod's closed joint
// (Pappus), the two plates butted flush, the pocket's and the cavity's floors, a joint over a
// hole, a face leaving the joint away from the corner, a station with no toe, and parts left
// as they were.
//
// Not ported: `a_face_on_a_region_the_kernel_is_unsure_of_is_refused` (a region marked unsure
// has no scx form: a region is solid or void, `Region::is_solid`, set by the body's shells),
// and `the_same_face_twice_is_refused` (`faces_joints_refuse_typed`'s `same_face`).

/// A joint of `faces` (of `parts`) along the straight line from `a` to `b`, legs `legs_`.
fn line_joint(
    parts: [usize; 2],
    faces: [FaceId; 2],
    a: [f64; 3],
    b: [f64; 3],
    legs_: [f64; 2],
) -> BeadJoint {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    BeadJoint::Faces {
        parts,
        faces,
        legs: legs(legs_[0], legs_[1]),
        curve: Curve::Line(scx_curve::Line::through(a, b).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// The one bead of `joint` on `parts`, flat.
fn the_bead(parts: &[&Brep], joint: BeadJoint) -> Bead {
    let mut beads = run_on(parts, &[joint]).unwrap();
    assert_eq!(beads.len(), 1);
    beads.remove(0)
}

/// The vertices of `b` lie within `SLACK` of the box `lo..hi` (the bead stays in its
/// corner).
fn in_corner(b: &Bead, lo: [f64; 3], hi: [f64; 3]) {
    let (got_lo, got_hi) = bounds(b);
    for i in 0..3 {
        assert!(
            got_lo[i] >= lo[i] - SLACK && got_hi[i] <= hi[i] + SLACK,
            "axis {i}: {got_lo:?}..{got_hi:?} outside {lo:?}..{hi:?}"
        );
    }
}

/// The refusal's stable name for a call of one joint.
fn refused_as(parts: &[&Brep], joint: BeadJoint) -> &'static str {
    let r = run_on(parts, &[joint]);
    let Err(BeadsError::Joints(all)) = r else {
        panic!("{r:?}")
    };
    all[0].error.name()
}

/// A plate lapped on a plate: a lower 100 x 50 x 10 and an upper from y = 40, the upper's
/// front face meeting the lower's top along y = 40, z = 10. The flat bead is the triangle of
/// legs 6 along 100, 1800, in the corner (y from 34 to 40, z from 10 to 16). The pin's
/// `a_plate_lapped_on_a_plate_gets_its_bead_in_the_corner`.
#[test]
fn a_plate_lapped_on_a_plate_gets_its_bead_in_the_corner() {
    let lower = slab([0.0; 3], [100.0, 50.0, 10.0]);
    let upper = slab([0.0, 40.0, 10.0], [100.0, 50.0, 10.0]);
    let front = face_at(&upper, [0.0, 40.0, 0.0], Vec3::Y);
    let top = face_at(&lower, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [front, top],
        [0.0, 40.0, 10.0],
        [100.0, 40.0, 10.0],
        [LEG, LEG],
    );
    let bead = the_bead(&[&upper, &lower], joint);
    assert_eq!(class(&bead.done.body), Class::Solid);
    close_to(volume(&bead.done.body), 0.5 * LEG * LEG * 100.0, 1e-9);
    in_corner(&bead, [0.0, 34.0, 10.0], [100.0, 40.0, 16.0]);
}

/// The rod's foot is a closed joint: the bead runs round it in one piece, its volume the
/// triangle's 18 mm^2 swept round radius 17 (Pappus). The section's hypotenuse is fitted
/// within `SLACK` of the exact cone, so the volume is within that times the face's area
/// (6 sqrt 2 swept round radius 18), and the integration's accuracy asked. The pin's
/// `a_rod_standing_on_a_plate_gets_its_bead_round_its_foot`.
#[test]
fn a_rod_standing_on_a_plate_gets_its_bead_round_its_foot() {
    let (rod, plate, joint) = rod_parts(10.0, None, [LEG, LEG]);
    let bead = the_bead(&[&rod, &plate], joint);
    assert_eq!(class(&bead.done.body), Class::Solid);
    let tau = core::f64::consts::TAU;
    let pappus = 18.0 * tau * 17.0;
    let face = 6.0 * core::f64::consts::SQRT_2 * tau * 18.0;
    let bound = SLACK * face + 1e-6 * pappus;
    let got = volume(&bead.done.body);
    assert!(
        (got - pappus).abs() <= bound,
        "{got} against {pappus}, {bound}"
    );
    // in the corner: radius 15 to 21 about (50, 50), z from 10 to 16
    in_corner(&bead, [29.0, 29.0, 10.0], [71.0, 71.0, 16.0]);
}

/// Two plates butted flush, tops level: the joint lies on both tops, but no foot heads to
/// the other face's outer side, so there is no corner for a bead. The pin's
/// `plates_butted_flush_meet_in_no_corner`.
#[test]
fn plates_butted_flush_meet_in_no_corner() {
    let a = slab([0.0; 3], [50.0, 100.0, 10.0]);
    let b = slab([50.0, 0.0, 0.0], [50.0, 100.0, 10.0]);
    let ta = face_at(&a, [0.0, 0.0, 10.0], Vec3::Z);
    let tb = face_at(&b, [50.0, 0.0, 10.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [ta, tb],
        [50.0, 0.0, 10.0],
        [50.0, 100.0, 10.0],
        [LEG, LEG],
    );
    assert_eq!(refused_as(&[&a, &b], joint), "faces_not_inside_corner");
}

/// A web 10 thick standing at x = 45 on a pocket's floor (a base 100 by 100, 10 thick, with a
/// pocket 60 by 60, 5 deep, its floor at z = 5, x and y from 20 to 80), over the pocket's
/// length. The floor is the cutter's face, its outer use against its surface. The bead is the
/// triangle of legs 6 along 60, 1080, on the web's near side (x from 39 to 45, z from 5 to
/// 11). The pin's `a_plate_standing_on_a_pocket_floor_gets_its_bead_in_the_corner`.
#[test]
fn a_plate_standing_on_a_pocket_floor_gets_its_bead_in_the_corner() {
    let base = difference(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([20.0, 20.0, 5.0], [60.0, 60.0, 6.0]),
    );
    let web = slab([45.0, 20.0, 5.0], [10.0, 60.0, 30.0]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let floor = face_at(&base, [0.0, 0.0, 5.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [side, floor],
        [45.0, 20.0, 5.0],
        [45.0, 80.0, 5.0],
        [LEG, LEG],
    );
    let bead = the_bead(&[&web, &base], joint);
    assert_eq!(class(&bead.done.body), Class::Solid);
    close_to(volume(&bead.done.body), 0.5 * LEG * LEG * 60.0, 1e-9);
    in_corner(&bead, [39.0, 20.0, 5.0], [45.0, 80.0, 11.0]);
}

/// A web on the floor of a cavity: a block 100 by 100, 50 high, with a closed cavity 60 by 60,
/// 30 high inside it (its floor at z = 10), a web 10 thick at x = 45 over the cavity's length.
/// The floor's outer use bounds a void that is not the outside: it has an outer side. The
/// bead is 1080 again. The pin's
/// `a_plate_standing_on_a_cavity_floor_gets_its_bead_in_the_corner`.
#[test]
fn a_plate_standing_on_a_cavity_floor_gets_its_bead_in_the_corner() {
    let base = difference(
        &slab([0.0; 3], [100.0, 100.0, 50.0]),
        &slab([20.0, 20.0, 10.0], [60.0, 60.0, 30.0]),
    );
    assert!(
        base.regions().any(|r| !r.is_solid()) && base.regions().count() == 3,
        "the cavity is a void region of its own"
    );
    let web = slab([45.0, 20.0, 10.0], [10.0, 60.0, 20.0]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let floor = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [side, floor],
        [45.0, 20.0, 10.0],
        [45.0, 80.0, 10.0],
        [LEG, LEG],
    );
    let bead = the_bead(&[&web, &base], joint);
    assert_eq!(class(&bead.done.body), Class::Solid);
    close_to(volume(&bead.done.body), 0.5 * LEG * LEG * 60.0, 1e-9);
    in_corner(&bead, [39.0, 20.0, 10.0], [45.0, 80.0, 16.0]);
}

/// A hole under the web's foot (x from 40 to 50, y from 40 to 60): the joint crosses it, so
/// the base's top holds neither side of the root there. The pin's
/// `a_joint_over_a_hole_in_one_of_the_faces_is_refused`.
#[test]
fn a_joint_over_a_hole_in_one_of_the_faces_is_refused() {
    let (web, base, joint) = tee_parts(
        Some(slab([40.0, 40.0, -1.0], [10.0, 20.0, 12.0])),
        [LEG, LEG],
    );
    assert_eq!(refused_as(&[&web, &base], joint), "joint_off_face");
}

/// A block hanging beside the base (x from 100 to 110, z from -40 to 10), its face at x = 100
/// meeting the base's top along the top's edge: that face leaves the joint downward, away
/// from the top's outer side, so the two faces meet in an outside corner, not an inside one.
/// The pin's `a_face_leaving_the_joint_away_from_the_corner_is_refused`.
#[test]
fn a_face_leaving_the_joint_away_from_the_corner_is_refused() {
    let base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let hang = slab([100.0, 0.0, -40.0], [10.0, 100.0, 50.0]);
    let face = face_at(&hang, [100.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = line_joint(
        [0, 1],
        [face, top],
        [100.0, 0.0, 10.0],
        [100.0, 100.0, 10.0],
        [LEG, LEG],
    );
    assert_eq!(
        refused_as(&[&hang, &base], joint),
        "faces_not_inside_corner"
    );
}

/// A web only 3 high on the base, legs 6: up the web's face the toe at 6 lies past its top, so
/// no toe is found there. Refused with the leg that fits: the web's height, 3 (the largest leg
/// whose toe is on the face), to the pin's halving bracket and the face's tolerance; that leg
/// builds. scx names the cause `ToeOffFace` (the pin's `NoToeAtLeg`). The pin's
/// `a_station_with_no_toe_is_refused_with_the_leg_that_fits`. The search tries 3 itself
/// (half of 6, where scx's feet are found on the unbounded plane; the pin's start at 3, its
/// plane bounded at the face): the toe on the web's top edge, whose strip is proved (row
/// PF1845; it named 2.99414 when that strip was left not proved).
#[test]
fn a_station_with_no_toe_names_the_leg_that_fits() {
    let base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 3.0]);
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let on = |legs_: [f64; 2]| {
        line_joint(
            [0, 1],
            [side, top],
            [45.0, 0.0, 10.0],
            [45.0, 100.0, 10.0],
            legs_,
        )
    };
    let refusal = leg_room(run_on(&[&web, &base], &[on([LEG, LEG])]));
    let Some(fit) = refusal.largest_leg(mm(zone())) else {
        panic!("no leg named: {refusal:?}")
    };
    let fit = fit.mm();
    assert!(
        fit >= 3.0 - bracket(3.0) - zone() && fit <= 3.0 + zone(),
        "{fit}: {refusal:?}"
    );
    let bead = the_bead(&[&web, &base], on([fit, LEG]));
    close_to(volume(&bead.done.body), 0.5 * fit * LEG * 100.0, 1e-9);
}

/// Two parts made by booleans, an L of walls (x in [0, 50], y in [0, 10] and x in [0, 10], y in
/// [0, 50], 40 high) standing on a separate floor ([-60, 60]^2 x [-10, 0], with a stub [40,
/// 60]^2 x [0, 5] on its top). The walls' face at y = 10 and the floor's top meet along y = 10,
/// z = 0. Both parts keep their record bytes whether the bead is built (x from 20 to 45) or
/// refused (the joint run on to x = 70, past the walls' end). The call takes the parts by `&`,
/// so a change is not expressible; the bytes are the test of the pin's
/// `parts_made_by_booleans_are_only_read_whether_the_bead_is_built_or_refused`.
#[test]
fn parts_made_by_booleans_are_only_read_whether_the_bead_is_built_or_refused() {
    let walls = union(
        &slab([0.0; 3], [50.0, 10.0, 40.0]),
        &slab([0.0; 3], [10.0, 50.0, 40.0]),
    );
    let floor = union(
        &slab([-60.0, -60.0, -10.0], [120.0, 120.0, 10.0]),
        &slab([40.0, 40.0, 0.0], [20.0, 20.0, 5.0]),
    );
    let side = face_at(&walls, [30.0, 10.0, 0.0], Vec3::Y);
    let top = face_at(&floor, [0.0, -60.0, 0.0], Vec3::Z);
    let before = (
        scx_record::encode(&walls).unwrap(),
        scx_record::encode(&floor).unwrap(),
    );
    let built = line_joint(
        [0, 1],
        [side, top],
        [20.0, 10.0, 0.0],
        [45.0, 10.0, 0.0],
        [LEG, LEG],
    );
    let bead = the_bead(&[&walls, &floor], built);
    close_to(volume(&bead.done.body), 0.5 * LEG * LEG * 25.0, 1e-9);
    let past = line_joint(
        [0, 1],
        [side, top],
        [20.0, 10.0, 0.0],
        [70.0, 10.0, 0.0],
        [LEG, LEG],
    );
    let r = run_on(&[&walls, &floor], &[past]);
    assert!(matches!(r, Err(BeadsError::Joints(_))), "{r:?}");
    let after = (
        scx_record::encode(&walls).unwrap(),
        scx_record::encode(&floor).unwrap(),
    );
    assert!(before == after, "a part changed");
}

/// Pin `a_bead_on_a_turned_tee_is_the_bead_in_place` (the foot at the edge of its face,
/// `rim_foot`): the tee turned by 37 degrees about z, about x, and about (1, 2, 3) with a
/// shift, then written and read back as a moved part is held, takes the bead it takes in
/// place: a solid of the triangle's area along the joint. Read back, the joint's ends may sit
/// off their faces by the turn's rounding. scx's planes have no rim (their domain is
/// endless), so the tee never reaches `rim_foot` here; its own test is on a NURBS patch
/// (`foot::rim_tests`).
#[test]
fn a_bead_on_a_turned_tee_is_the_bead_in_place() {
    let d = doc();
    let angle = 37f64.to_radians();
    let triangle = LEG * LEG / 2.0;
    for (name, axis, shift) in [
        ("z", Vec3::Z, Vec3::ZERO),
        ("x", Vec3::X, Vec3::ZERO),
        (
            "(1, 2, 3)",
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(10.0, -20.0, 5.0),
        ),
    ] {
        let turn =
            Affine::translation(shift) * Affine::rotation(Point3::ORIGIN, axis, angle).unwrap();
        let mut e = tee().edit();
        e.transform(&turn, &d).unwrap();
        let moved = e.finish(&d).unwrap().0;
        let bytes = scx_record::encode(&moved).unwrap();
        let back = scx_record::decode(&bytes, &d, scx_record::Limits::default()).unwrap();
        let q = turn.apply(Point3::new(45.0, 50.0, 10.0));
        let edge = edge_at(&back, [q.x, q.y, q.z]);
        let got = run(&back, &[joint(edge, LEG, LEG)], Crown::Flat)
            .unwrap_or_else(|err| panic!("{name}: {err:?}"));
        let [b] = &got[..] else {
            panic!("{name}: {} beads", got.len())
        };
        assert_eq!(class(&b.done.body), Class::Solid, "{name}");
        let v = volume(&b.done.body);
        assert!((v - triangle * LENGTH).abs() <= 1e-5, "{name}: {v}");
    }
}

/// A ball of radius 10 standing on the plate as a part of its own (its centre at (50, 50,
/// 10), so its equator is the joint, a circle of radius 10 on the plate's top), with a pocket
/// cut into its face just above the joint (x from 59.8 to 61, y from 48 to 52, z from 10.3 to
/// 10.45). Up the ball the meridian from the root (60, 50, 10) is at chord `20 sin(phi / 2)`
/// at height `10 + 10 sin phi`, so the pocket's lower edge, z = 10.3, is
/// `20 sin(asin(0.03) / 2) = 0.30003376` from the root. A leg of 25 up the ball is past its
/// reach (no point of it is farther than 20 from the root): "no toe". The leg its feet are
/// found and proved at, and the bead's flat face clear of the ball at, is `20 sin(t / 2)` with
/// `cos t = 10 / 16`, where the face touches the ball (the ball without the pocket names it,
/// and builds at it): it puts the ball's strip over the pocket, named alone it is refused again. The leg
/// named is searched on the faces too, from it down, so it is the one whose strip holds, the
/// pocket's lower edge to the halving's bracket, and a bead at it builds. The pocket straddles
/// the ball's seam, so its rim is part of the face's one loop, not a hole (#29090 leaves it
/// in the face, as the pin's loops do). (The pin's
/// `toes_held` on two bodies, #25512; its `a_station_with_no_toe_names_a_leg_the_faces_hold`
/// on a web, which scx refuses as a toe off its face, below).
#[test]
fn no_toe_on_a_ball_names_a_leg_its_strip_holds() {
    let edge = 20.0 * fmath::sin(0.5 * fmath::asin(0.03));
    let mut fits = [0.0; 2];
    for (k, pocket) in [false, true].into_iter().enumerate() {
        let d = doc();
        let centre = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let mut ball = scx_make::sphere(&centre, mm(10.0), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        if pocket {
            ball = difference(&ball, &slab([59.8, 48.0, 10.3], [1.2, 4.0, 0.15]));
        }
        let side = ball
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .unwrap();
        let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
        let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
        let frame = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let circle =
            scx_curve::Circle::new(frame, mm(10.0), scx_num::frame::Sense::Forward).unwrap();
        let on = |up: f64| BeadJoint::Faces {
            parts: [0, 1],
            faces: [side, top],
            legs: legs(up, LEG),
            curve: Curve::Circle(circle),
            interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
        };
        let refusal = leg_room(run_on(&[&ball, &plate], &[on(25.0)]));
        let BeadRefusal::NoToe {
            fit: Some(named), ..
        } = refusal
        else {
            panic!("pocket {pocket}: {refusal:?}")
        };
        if pocket {
            // the leg the feet alone name puts the strip over the pocket
            assert!(run_on(&[&ball, &plate], &[on(fits[0])]).is_err());
        }
        fits[k] = named.mm();
        let bead = the_bead(&[&ball, &plate], on(fits[k]));
        assert_eq!(class(&bead.done.body), Class::Solid, "pocket {pocket}");
    }
    let [feet, strip] = fits;
    let touches = 20.0 * fmath::sin(0.5 * fmath::acos(10.0 / 16.0));
    assert!(
        feet < touches && feet > touches * (1.0 - 1e-4),
        "{feet} {touches}"
    );
    assert!(
        strip <= edge && strip >= edge - bracket(feet) - zone(),
        "{strip} against {edge}"
    );
}

/// A web only 3 high on the base with a hole through it from 1 to 2 above the base (y from
/// 41 to 49), legs 6: up the web the toe at 6 lies past its top, so scx refuses it as a toe
/// off its face (the pin, whose foot solve finds no toe there, as `NoToeAtLeg`), and the leg
/// named is the one the faces hold. The leg its toes hold at, 3, puts the web's strip over
/// the hole, which doesn't cross the joint, so the strip is built over it (#29090): 3, within
/// the halving's bracket and the zone, and a bead at it builds, the web's part told. The
/// pin's `a_station_with_no_toe_names_a_leg_the_faces_hold` (#25512, #29090).
#[test]
fn a_toe_past_a_low_web_with_a_hole_names_a_leg_the_faces_hold() {
    let base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let web = difference(
        &slab([45.0, 0.0, 10.0], [10.0, 100.0, 3.0]),
        &slab([44.0, 41.0, 11.0], [12.0, 8.0, 1.0]),
    );
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let on = |legs_: [f64; 2]| {
        line_joint(
            [0, 1],
            [side, top],
            [45.0, 0.0, 10.0],
            [45.0, 100.0, 10.0],
            legs_,
        )
    };
    let refusal = leg_room(run_on(&[&web, &base], &[on([LEG, LEG])]));
    let Some(fit) = refusal.largest_leg(mm(zone())) else {
        panic!("no leg named: {refusal:?}")
    };
    let fit = fit.mm();
    assert!(
        fit >= 3.0 - bracket(3.0) - zone() - SLACK && fit <= 3.0 + zone() + SLACK,
        "{fit}: {refusal:?}"
    );
    let bead = the_bead(&[&web, &base], on([fit, LEG]));
    close_to(volume(&bead.done.body), 0.5 * fit * LEG * 100.0, 1e-9);
    assert_eq!(
        holes_told(&[&web, &base], &[on([fit, LEG])], &BeadRun::whole()),
        [HoleUnder { joint: 0, part: 0 }]
    );
}

/// `body` with the edges of a block from x = -5 to 42 (z from 5 to 15, past the body along y)
/// imprinted on it: a top at z = 10 from x = 0 is split in two along x = 42.
fn split_at_42(body: &Brep) -> Brep {
    let d = doc();
    let block = slab([-5.0, -1.0, 5.0], [47.0, LENGTH + 2.0, 10.0]);
    let done = scx_boolean::imprint(
        body,
        &block,
        scx_boolean::Imprint::Edges,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    assert!(!done.changes.is_empty(), "the imprint split no face");
    done.body
}

/// The turns of the split-face cases (the pin's `SPLIT_TURNS`, T205): none, 37 degrees about
/// z, and 37 degrees about (1, 2, 3) with a shift.
fn split_turns() -> [(&'static str, Affine); 3] {
    let deg37 = 37.0_f64.to_radians();
    [
        ("in place", Affine::IDENTITY),
        (
            "z",
            Affine::rotation(Point3::ORIGIN, Vec3::Z, deg37).unwrap(),
        ),
        (
            "(1, 2, 3)",
            Affine::translation(Vec3::new(10.0, -20.0, 5.0))
                * Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), deg37).unwrap(),
        ),
    ]
}

/// `body` moved by `turn` and read back from its record, as SolidCraft holds a moved part
/// (the pin's `turned`, T216).
fn turned(body: &Brep, turn: &Affine) -> Brep {
    let d = doc();
    let mut e = body.edit();
    e.transform(turn, &d).unwrap();
    let moved = e.finish(&d).unwrap().0;
    let bytes = scx_record::encode(&moved).unwrap();
    scx_record::decode(&bytes, &d, scx_record::Limits::default()).unwrap()
}

/// The planar face of `body` through `q` with normal `n` (either way round) that holds `q`.
fn face_through(body: &Brep, q: Point3, n: Vec3) -> FaceId {
    let mut budget = Budget::unlimited();
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (q - p.frame().origin()).dot(z).abs() < 1e-9
                    && z.cross(n).length() < 1e-9
                    && scx_bodyq::face_contains(body, f.id(), q, &mut budget, &Stop::new()).unwrap()
            }
            _ => false,
        })
        .map_or_else(|| panic!("no face at {q:?}"), scx_brep::Face::id)
}

/// Pin #27211 T205 (`a_toe_across_a_split_face_runs_on_onto_the_next_piece`): a toe that
/// crosses a split of its face runs on onto the next piece. The tee's base top beside the web
/// is split 3 mm from the joint (an imprint along x = 42): a bead of legs 6 is the triangle on
/// the whole top, and a leg past the whole top is refused with the room on it, 45 (exact, as
/// on a top of one face, [`a_leg_past_its_face_names_the_room`]). The same on the tee turned by
/// 37 degrees about z and about (1, 2, 3) and read back from its record, where the pieces'
/// planes agree only to the turn's rounding; the part is only read.
#[test]
fn a_toe_across_a_split_face_runs_on_onto_the_next_piece() {
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let t = turned(&split_at_42(&tee()), &turn);
        let before = scx_record::encode(&t).unwrap();
        let q = at(45.0, 50.0, 10.0);
        let e = edge_at(&t, [q.x, q.y, q.z]);
        let base = face_through(&t, at(44.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
        let j = |a: f64, b: f64| Joint {
            along: Some(base),
            ..joint(e, a, b)
        };
        let got = run(&t, &[j(LEG, LEG)], Crown::Flat).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        for v in solid(&got) {
            close_to(v, LEG * LEG / 2.0 * LENGTH, 1e-9);
        }
        let Err(BeadsError::Joints(all)) = run(&t, &[j(60.0, LEG)], Crown::Flat) else {
            panic!("{name}")
        };
        let BeadError::Refused(BeadRefusal::LegPastFace { face, room, .. }) = &all[0].error else {
            panic!("{name}: {all:?}")
        };
        assert_eq!(*face, base, "{name}");
        assert!((room.mm() - 45.0).abs() <= zone(), "{name}: room {room:?}");
        assert_eq!(
            scx_record::encode(&t).unwrap(),
            before,
            "{name}: the tee changed"
        );
    }
}

/// Pin #27211 T205 between two parts (`a_weld_between_two_parts_runs_on_across_a_split_face`):
/// a web standing on a base whose top is split 3 mm beside the web (an imprint along x = 42),
/// the web's side and the base's top piece under the web welded along x = 45. The toe along
/// the base crosses the split onto the other piece: the bead is the triangle along the joint
/// (40 inside it, 38 past its toe), and a leg past the whole top is refused with the leg that
/// fits on it, 45 within the resolution's zone (the toe on the top's far edge). In place and
/// with both parts turned by 37 degrees about z and about (1, 2, 3) and read back from their
/// records; neither part changes.
#[test]
fn a_weld_between_two_parts_runs_on_across_a_split_face() {
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let web = turned(&slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]), &turn);
        let base = turned(&split_at_42(&slab([0.0; 3], [100.0, LENGTH, 10.0])), &turn);
        let side = face_through(&web, at(45.0, 50.0, 35.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(70.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
        let before = [
            scx_record::encode(&web).unwrap(),
            scx_record::encode(&base).unwrap(),
        ];
        let (a, b) = (at(45.0, 0.0, 10.0), at(45.0, LENGTH, 10.0));
        let j = |l: [f64; 2]| line_joint([0, 1], [side, top], [a.x, a.y, a.z], [b.x, b.y, b.z], l);
        let got =
            run_on(&[&web, &base], &[j([LEG, LEG])]).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let [bead] = &got[..] else { panic!("{name}") };
        assert_eq!(class(&bead.done.body), Class::Solid, "{name}");
        let v = volume(&bead.done.body);
        assert!((v - LEG * LEG / 2.0 * LENGTH).abs() <= 1e-5, "{name}: {v}");
        let solid_at = |p: Point3| {
            let got = scx_bodyq::classify_point(
                &bead.done.body,
                p,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            match got {
                scx_bodyq::PointClass::In(r) => r != scx_brep::RegionId::OUTSIDE,
                other => panic!("{name}: {p:?} {other:?}"),
            }
        };
        assert!(solid_at(at(40.0, 50.0, 10.5)), "{name}: inside the toe");
        assert!(!solid_at(at(38.0, 50.0, 10.5)), "{name}: past the toe");
        let Err(BeadsError::Joints(all)) = run_on(&[&web, &base], &[j([LEG, 60.0])]) else {
            panic!("{name}")
        };
        let BeadError::Refused(BeadRefusal::ToeOffFace { face, room, .. }) = &all[0].error else {
            panic!("{name}: {all:?}")
        };
        assert_eq!(*face, top, "{name}");
        assert!(
            (room.mm() - 45.0).abs() <= zone(),
            "{name}: fits at {room:?}"
        );
        assert_eq!(
            [
                scx_record::encode(&web).unwrap(),
                scx_record::encode(&base).unwrap()
            ],
            before,
            "{name}: a part changed"
        );
    }
}

/// SolidCraft's `an_intermittent_fillet_between_two_parts...` and `an_intermittent_fillet_on_a_web_
/// longer_than_its_base...`: two lengths of 10 at a pitch of 25 on the joint of a base 40 long and
/// a web as long as it, or running 100 past one of its ends. They are measured along the joint, so
/// both webs get the same two pieces, each the triangle of legs 5 along 10.
#[test]
fn intermittent_lengths_between_two_parts_lie_along_their_joint() {
    let d = doc();
    let base = slab([-30.0, 0.0, 0.0], [60.0, 40.0, 8.0]);
    let spans = [(0.0, 0.25), (0.625, 0.875)];
    let run = BeadRun::new(&spans, [BeadEnd::Square; 2]).unwrap();
    for from in [0.0, -100.0] {
        let web = slab([-4.0, from, 8.0], [8.0, 40.0 - from, 32.0]);
        let side = face_through(&web, Point3::new(4.0, 20.0, 20.0), Vec3::X);
        let top = face_through(&base, Point3::new(15.0, 20.0, 8.0), Vec3::Z);
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let found = joints_found_between([&web, &base], [side, top], &cx).unwrap();
        let [f] = &found[..] else {
            panic!("{from}: {found:?}")
        };
        assert_eq!(f.cut_short.is_some(), from < 0.0, "{from}: {found:?}");
        // the joint found, run from its end at y = 0
        let ends = [f.joint.interval.min(), f.joint.interval.max()].map(|t| f.joint.curve.point(t));
        let [lo, hi] = if ends[0].y < ends[1].y {
            ends
        } else {
            [ends[1], ends[0]]
        };
        assert!(lo.y.abs() <= zone() && (hi.y - 40.0).abs() <= zone());
        let j = line_joint(
            [0, 1],
            [side, top],
            [lo.x, lo.y, lo.z],
            [hi.x, hi.y, hi.z],
            [5.0; 2],
        );
        let got = run_on_along(&[&web, &base], &[j], &run).unwrap();
        // to the zone the cut joint's ends are found within
        let slack = 12.5 * 4.0 * zone();
        let v: f64 = solid(&got).iter().sum();
        assert!((v - 250.0).abs() <= slack.max(1e-6), "{from}: {v}");
        let [bead] = &got[..] else {
            panic!("{from}: {} beads", got.len())
        };
        let pieces = bead.done.body.regions().filter(|r| r.is_solid()).count();
        assert_eq!(pieces, 2, "{from}");
        let (low, high) = bounds(bead);
        for (got, want) in [
            (low[1], 0.0),
            (high[1], 35.0),
            (high[0], 9.0),
            (high[2], 13.0),
        ] {
            assert!(
                (got - want).abs() <= 1e-6 + zone(),
                "{from}: {got}, not {want}"
            );
        }
    }
}

/// Pin #27265 (`a_weld_stops_where_the_part_under_it_ends`): a web standing on a base and
/// running 20 past both its ends (y from -20 to 120 on a base 100 long) meets the base along
/// the stretch of its foot over the base, cut short: one joint 100 long (closed form, to the
/// zone; the pin to 1e-4) on an edge 140 long, both its ends where the base ends, found in
/// closed form (owed nothing). A web as long as the base meets it along its whole foot, not
/// cut short. The faces meet square, and a bead of legs 6 along the joint found is the
/// triangle over the base's length (the pin's 1e-3), ending with the base (solid at y = 99,
/// not at 101). In place and with both parts turned by 37 degrees about z and about
/// (1, 2, 3) and read back from their records; neither part changes.
#[test]
fn a_weld_stops_where_the_part_under_it_ends() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let base = turned(&slab([0.0; 3], [100.0, LENGTH, 10.0]), &turn);
        for (from, to) in [(-20.0, 120.0), (0.0, LENGTH)] {
            let web = turned(&slab([45.0, from, 10.0], [10.0, to - from, 50.0]), &turn);
            let side = face_through(&web, at(45.0, 50.0, 35.0), turn.apply_vec(Vec3::X));
            let top = face_through(&base, at(30.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
            let before = [
                scx_record::encode(&web).unwrap(),
                scx_record::encode(&base).unwrap(),
            ];
            let found = joints_found_between([&web, &base], [side, top], &cx)
                .unwrap_or_else(|e| panic!("{name} {from}: {e:?}"));
            let [f] = &found[..] else {
                panic!("{name} {from}: {found:?}")
            };
            let angle = meet_angle([&web, &base], [side, top], &cx)
                .unwrap()
                .unwrap();
            assert!(
                (angle - core::f64::consts::FRAC_PI_2).abs() <= 1e-9,
                "{name} {from}: {angle}"
            );
            let read = meet_read([&web, &base], [side, top], &cx)
                .unwrap_or_else(|e| panic!("{name} {from}: {e:?}"))
                .unwrap_or_else(|| panic!("{name} {from}: no joint found"));
            assert_eq!(read.angle, angle, "{name} {from}");
            assert_eq!(read.joints, 1, "{name} {from}");
            assert_eq!(read.cut_short, f.cut_short.into_iter().collect::<Vec<_>>());
            // the joint runs over the base's length, ending where it ends (to the zone where
            // cut short, the stretch's ends; else the edge's own)
            let ends = [at(45.0, 0.0, 10.0), at(45.0, LENGTH, 10.0)];
            let off = |[p, q]: [Point3; 2]| p.distance(ends[0]).max(q.distance(ends[1]));
            let reach = if from < 0.0 { zone() } else { 1e-9 };
            assert!(
                off(read.ends).min(off([read.ends[1], read.ends[0]])) <= reach,
                "{name} {from}: {:?}",
                read.ends
            );
            assert!(
                (read.length - read.ends[0].distance(read.ends[1])).abs() <= 1e-9,
                "{name} {from}: {}",
                read.length
            );
            assert!(
                (read.length - LENGTH).abs() <= reach,
                "{name} {from}: {}",
                read.length
            );
            if from < 0.0 {
                let Some(c) = f.cut_short else {
                    panic!("{name}: {f:?}")
                };
                assert!((c.length - LENGTH).abs() <= zone(), "{name}: {c:?}");
                assert!((c.edge_length - (to - from)).abs() <= 1e-9, "{name}: {c:?}");
                assert_eq!(c.ends, [true, true], "{name}");
                // both ends where the base ends, neither at a gap (#28970)
                assert_eq!(c.gaps, [false, false], "{name}");
                assert_eq!(c.owed, None, "{name}");
            } else {
                assert_eq!(f.cut_short, None, "{name}");
            }
            let (p, q) = (
                f.joint.curve.point(f.joint.interval.min()),
                f.joint.curve.point(f.joint.interval.max()),
            );
            let j = line_joint(
                [0, 1],
                [side, top],
                [p.x, p.y, p.z],
                [q.x, q.y, q.z],
                [LEG; 2],
            );
            let got =
                run_on(&[&web, &base], &[j]).unwrap_or_else(|e| panic!("{name} {from}: {e:?}"));
            let [bead] = &got[..] else { panic!("{name}") };
            assert_eq!(class(&bead.done.body), Class::Solid, "{name} {from}");
            let v = volume(&bead.done.body);
            assert!(
                (v - LEG * LEG / 2.0 * LENGTH).abs() <= 1e-3,
                "{name} {from}: {v}"
            );
            let solid_at = |p: Point3| {
                let got = scx_bodyq::classify_point(
                    &bead.done.body,
                    p,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                match got {
                    scx_bodyq::PointClass::In(r) => r != scx_brep::RegionId::OUTSIDE,
                    other => panic!("{name}: {p:?} {other:?}"),
                }
            };
            assert!(solid_at(at(43.0, 99.0, 12.0)), "{name} {from}: inside");
            assert!(!solid_at(at(43.0, 101.0, 12.0)), "{name} {from}: past");
            assert_eq!(
                [
                    scx_record::encode(&web).unwrap(),
                    scx_record::encode(&base).unwrap()
                ],
                before,
                "{name} {from}: a part changed"
            );
        }
    }
}

/// Pin #27265 / #27563 (`MeetRead::joints`): a web standing across a square opening in the
/// plate under it (the opening 20 by 20, the web's foot crossing its middle) meets the
/// plate along two stretches of its foot, each cut short at the opening (40 of the foot's
/// 100, closed form to the zone): [`meet_read`] counts both, gives the first one's ends
/// (40 apart, one where the foot starts, one at the opening) and its length, square. A web
/// standing off the plate meets it along no edge: no read. In place and turned.
#[test]
fn meet_read_counts_the_stretches_round_an_opening() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let plate = slab([0.0; 3], [100.0, LENGTH, 10.0]);
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let opened = boolean(
            &plate,
            &slab([40.0, 40.0, -5.0], [20.0, 20.0, 20.0]),
            BooleanOp::Subtract,
            &mut cx,
        )
        .unwrap()
        .body;
        let base = turned(&opened, &turn);
        let web = turned(&slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]), &turn);
        let side = face_through(&web, at(45.0, 50.0, 35.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(30.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
        let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let read = meet_read([&web, &base], [side, top], &cx)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .unwrap_or_else(|| panic!("{name}: no joint found"));
        assert_eq!(read.joints, 2, "{name}: {read:?}");
        assert!(
            (read.angle - core::f64::consts::FRAC_PI_2).abs() <= 1e-9,
            "{name}: {}",
            read.angle
        );
        let [a, b] = &read.cut_short[..] else {
            panic!("{name}: {read:?}")
        };
        for c in [a, b] {
            assert!((c.length - 40.0).abs() <= zone(), "{name}: {c:?}");
            assert!((c.edge_length - LENGTH).abs() <= 1e-9, "{name}: {c:?}");
            assert_eq!(c.owed, None, "{name}");
            // one end at the foot's own end, the other at the opening, a gap (#28970)
            assert_eq!(c.gaps.iter().filter(|&&g| g).count(), 1, "{name}: {c:?}");
        }
        assert_eq!(read.each.len(), 2, "{name}: {read:?}");
        assert!(
            (read.length - 40.0).abs() <= zone(),
            "{name}: {}",
            read.length
        );
        let [p, q] = read.ends;
        assert!(
            (p.distance(q) - read.length).abs() <= 1e-9,
            "{name}: {:?}",
            read.ends
        );
        // one end where the foot starts or ends, the other at the opening's near side
        let foot = [at(45.0, 0.0, 10.0), at(45.0, LENGTH, 10.0)];
        let opening = [at(45.0, 40.0, 10.0), at(45.0, 60.0, 10.0)];
        let near = |p: Point3, set: [Point3; 2]| set.iter().any(|e| p.distance(*e) <= zone());
        assert!(
            (near(p, foot) && near(q, opening)) || (near(q, foot) && near(p, opening)),
            "{name}: {:?}",
            read.ends
        );
        let apart = turned(&slab([200.0, 0.0, 10.0], [10.0, LENGTH, 50.0]), &turn);
        let far_side = face_through(&apart, at(200.0, 50.0, 35.0), turn.apply_vec(Vec3::X));
        assert_eq!(
            meet_read([&apart, &base], [far_side, top], &cx),
            Ok(None),
            "{name}"
        );
    }
}

/// A web standing at x = 45 on a base's top (z = 10), 10 thick and 8 high, its side flat up
/// to z = 15 and then turning over a round of radius 3 (centre x = 48, z = 15) into its top
/// at z = 18: the profile extruded along y over [`LENGTH`], its round an exact cylinder.
fn rounded_web() -> Brep {
    let d = doc();
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(45.0, 10.0), p(55.0, 10.0)),
        Segment::line(p(55.0, 10.0), p(55.0, 18.0)),
        Segment::line(p(55.0, 18.0), p(48.0, 18.0)),
        Segment::arc(
            p(48.0, 15.0),
            p(48.0, 18.0),
            p(45.0, 15.0),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(p(45.0, 15.0), p(45.0, 10.0)),
    ];
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    // x along x, y along z: the frame's z is -y, so the extrusion runs from y = LENGTH to 0
    let frame = Frame::new(Point3::new(0.0, LENGTH, 0.0), -Vec3::Y, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(LENGTH)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The section of the flat bead of legs [`LEG`] at the foot of [`rounded_web`]: the leg up
/// the web runs on over the round, its toe on it [`LEG`] from the root. Its area: the
/// quadrilateral root, toe on the base, toe on the round, the round's start, less the
/// round's segment under its chord (the pin's `section_over_the_round`, its halving kept as
/// the independent oracle).
fn section_over_the_round() -> f64 {
    let (a, r) = (5.0_f64, 3.0_f64);
    let toe = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        [45.0 + r * (1.0 - c), 10.0 + a + r * s]
    };
    let reach = |phi: f64| {
        let [x, z] = toe(phi);
        fmath::hypot(x - 45.0, z - 10.0)
    };
    let (mut lo, mut hi) = (0.0, core::f64::consts::FRAC_PI_2);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if reach(mid) < LEG {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let phi = 0.5 * (lo + hi);
    let corners = [[45.0, 10.0], [39.0, 10.0], toe(phi), [45.0, 15.0]];
    let mut twice = 0.0;
    for (i, p) in corners.iter().enumerate() {
        let q = corners[(i + 1) % corners.len()];
        twice += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * f64::abs(twice) - 0.5 * r * r * (phi - fmath::sin_cos(phi).0)
}

/// Pin #27217 / T201 (`a_leg_past_a_rounded_edge_runs_on_over_the_round`, its one-part
/// half): the rounded web united with a base, welded at its foot with legs 6: the leg up the
/// web runs past the flat side (5) and on over the round, instead of being refused. The bead
/// is [`section_over_the_round`] along the joint (the pin's 1e-6 relative; here the section
/// is exact, so to the mass's accuracy), solid and Full-check clean; a point above where a
/// leg of 5 ends is inside, one of the round's material under the chord to the toe is not
/// (the bead follows the round). A leg of 10 (past the round, at most sqrt(3^2 + 8^2) = 8.54
/// from the root) is refused with the room on the flat side, 5. In a batch with a second
/// joint at the foot of a sharp-topped web 4 high asked for legs of 10, the refusal is the
/// second's, with its own room (4). The part never changes.
#[test]
fn a_leg_past_a_rounded_edge_runs_on_over_the_round() {
    let want = section_over_the_round() * LENGTH;
    let t = union(&slab([0.0; 3], [100.0, LENGTH, 10.0]), &rounded_web());
    let before = scx_record::encode(&t).unwrap();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let j = BeadJoint::Edge {
        part: 0,
        joint: joint(e, LEG, LEG),
    };
    let got = alone(beads(&[&t], &[j], Crown::Flat, &BeadRun::whole(), &mut cx)).unwrap();
    // the round's trim (lines along the axis, circles at the joint's ends) is read in
    // closed form: nothing owed
    let owed: Vec<_> = cx
        .scratch
        .take_owed(mark)
        .into_iter()
        .map(|o| o.owed)
        .collect();
    assert!(owed.is_empty(), "{owed:?}");
    let [bead] = &got[..] else { panic!("{got:?}") };
    let body = &bead.done.body;
    assert_eq!(class(body), Class::Solid);
    let full = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{full:?}");
    let v = volume(body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
    let solid_at = |q: [f64; 3]| {
        let got = scx_bodyq::classify_point(
            body,
            Point3::new(q[0], q[1], q[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        match got {
            scx_bodyq::PointClass::In(r) => r != scx_brep::RegionId::OUTSIDE,
            other => panic!("{q:?} {other:?}"),
        }
    };
    assert!(solid_at([43.0, 50.0, 12.0]));
    assert!(solid_at([44.5, 50.0, 15.2]));
    assert!(!solid_at([45.06, 50.0, 15.5]));
    // which of the bead's faces lie on the round: one wall per leg's strip, one on the round
    assert_eq!(bead.faces.crowns.len(), 1);
    assert_eq!(
        bead.faces.sides.iter().map(Vec::len).sum::<usize>(),
        3,
        "{:?}",
        bead.faces
    );
    // legs of 10 (the one up the web past the round): refused with the flat side's room
    let past = run(&t, &[joint(e, 10.0, 10.0)], Crown::Flat);
    let web_side = face_on(&t, e, [45.0, 50.0, 12.0]);
    let mut room = None;
    if let Err(BeadsError::Joints(f)) = &past
        && let [
            JointFailure {
                error: BeadError::Refused(BeadRefusal::LegPastFace { face, room: r, .. }),
                ..
            },
        ] = &f[..]
    {
        assert_eq!(*face, web_side);
        room = Some(r.mm());
    }
    let Some(room) = room else {
        panic!("a leg past the round gave {past:?}")
    };
    assert!((room - 5.0).abs() <= zone(), "fits at {room}");
    // a batch: that joint carries, a second at a sharp-topped web 4 high blocks with its own
    let two = union(&t, &slab([80.0, 0.0, 10.0], [5.0, LENGTH, 4.0]));
    let a = edge_at(&two, [45.0, 50.0, 10.0]);
    let b = edge_at(&two, [80.0, 50.0, 10.0]);
    match run(
        &two,
        &[joint(a, LEG, LEG), joint(b, 10.0, 10.0)],
        Crown::Flat,
    ) {
        Err(BeadsError::Joints(f)) => {
            let [
                JointFailure {
                    joint: 1,
                    error: BeadError::Refused(BeadRefusal::LegPastFace { room, .. }),
                },
            ] = &f[..]
            else {
                panic!("batch: {f:?}")
            };
            assert!((room.mm() - 4.0).abs() <= zone(), "batch: fits at {room:?}");
        }
        got => panic!("batch: {:?}", got.map(|_| "beads")),
    }
    assert_eq!(scx_record::encode(&t).unwrap(), before, "the part changed");
}

/// Pin #27217 / T201 (`a_leg_past_a_rounded_edge_runs_on_over_the_round`, its two-part
/// half): the rounded web and the base as two parts, welded where the web's side meets the
/// base's top with legs 6: the foot blend refuses the toe off the web's flat side and the
/// pin's own carry builds the bead over the round instead (owed `PinRetry`, RD83), the same
/// section as on one part (exact, to the mass's accuracy), solid and Full-check clean, the
/// point under the chord over the round outside it. Legs of 10 (past the round) stay refused,
/// owing nothing. In place and turned by 37 degrees about z and about (1, 2, 3), read back
/// from their records; neither part changes.
#[test]
fn a_leg_past_a_rounded_edge_runs_on_over_the_round_between_two_parts() {
    let want = section_over_the_round() * LENGTH;
    let d = doc();
    let settings = Settings::new();
    let stop = Stop::new();
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let web = turned(&rounded_web(), &turn);
        let base = turned(&slab([0.0; 3], [100.0, LENGTH, 10.0]), &turn);
        let before = [
            scx_record::encode(&web).unwrap(),
            scx_record::encode(&base).unwrap(),
        ];
        let side = face_through(&web, at(45.0, 50.0, 12.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(30.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
        let [p, q] = [at(45.0, 0.0, 10.0), at(45.0, LENGTH, 10.0)];
        let j = |l: [f64; 2]| line_joint([0, 1], [side, top], [p.x, p.y, p.z], [q.x, q.y, q.z], l);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let mark = cx.scratch.owed_mark();
        let got = alone(beads(
            &[&web, &base],
            &[j([LEG; 2])],
            Crown::Flat,
            &BeadRun::whole(),
            &mut cx,
        ))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let owed: Vec<_> = cx
            .scratch
            .take_owed(mark)
            .into_iter()
            .map(|o| o.owed)
            .collect();
        assert_eq!(owed, [scx_num::cert::Owed::PinRetry], "{name}");
        let [bead] = &got[..] else {
            panic!("{name}: {got:?}")
        };
        let body = &bead.done.body;
        assert_eq!(class(body), Class::Solid, "{name}");
        let full = scx_check::check(body, &mut cx, Scope::Full).unwrap();
        assert!(full.is_clean(), "{name}: {full:?}");
        let v = volume(body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{name}: {v} against {want}"
        );
        let solid_at = |p: Point3| match scx_bodyq::classify_point(
            body,
            p,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        {
            scx_bodyq::PointClass::In(r) => r != scx_brep::RegionId::OUTSIDE,
            other => panic!("{name}: {p:?} {other:?}"),
        };
        assert!(solid_at(at(44.5, 50.0, 15.2)), "{name}");
        assert!(!solid_at(at(45.06, 50.0, 15.5)), "{name}");
        // legs of 10 up the web: past the round, refused, nothing carried or owed
        let mark = cx.scratch.owed_mark();
        let past = beads(
            &[&web, &base],
            &[j([10.0, LEG])],
            Crown::Flat,
            &BeadRun::whole(),
            &mut cx,
        );
        assert!(
            matches!(&past, Err(BeadsError::Joints(f)) if matches!(f[..], [JointFailure {
                error: BeadError::Refused(
                    BeadRefusal::ToeOffFace { .. } | BeadRefusal::LegPastFace { .. }
                ),
                ..
            }])),
            "{name}: {past:?}"
        );
        assert!(cx.scratch.take_owed(mark).is_empty(), "{name}");
        assert_eq!(
            [
                scx_record::encode(&web).unwrap(),
                scx_record::encode(&base).unwrap()
            ],
            before,
            "{name}: a part changed"
        );
    }
}

/// Every owed kind the call recorded since `mark`, in order.
fn owed_since(cx: &mut Cx<'_>, mark: scx_brep::op::OwedMark) -> Vec<scx_num::cert::Owed> {
    cx.scratch
        .take_owed(mark)
        .into_iter()
        .map(|o| o.owed)
        .collect()
}

/// Whether `q` is in a solid region of `body`.
fn solid_at(body: &Brep, q: Point3) -> bool {
    match scx_bodyq::classify_point(body, q, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::In(r) => r != scx_brep::RegionId::OUTSIDE,
        other => panic!("{q:?} {other:?}"),
    }
}

/// PF2273 (pin #27217's `carried_beads` over spans): the rounded web's foot welded in two
/// spans, `[0.1, 0.3]` and `[0.7, 0.9]` of the joint (either way along it, y in [10, 30]
/// and [70, 90]), legs 6: as the pin, each span's bead is
/// carried over the round (the foot blend's toes refused off the web's flat side, then the
/// pin's carry, owed `PinRetry`, RD83), one body of two lumps: the volume is
/// [`section_over_the_round`] times the spans' length (0.4 of [`LENGTH`]), solid and
/// Full-check clean, two crowns, three side faces and two end caps per span. A point over
/// the round inside a span is the bead's, one in the gap between the spans is not, and the
/// round's material under the chord is not. On one part and between the web and the base as
/// two parts, turned too; legs of 10 (past the round) stay refused owing nothing; no part
/// changes.
#[test]
fn intermittent_beads_run_on_over_the_round() {
    let want = section_over_the_round() * 0.4 * LENGTH;
    let spans = BeadRun::new(&[(0.1, 0.3), (0.7, 0.9)], [BeadEnd::Square; 2]).unwrap();
    let d = doc();
    let settings = Settings::new();
    let stop = Stop::new();
    let check = |name: &str,
                 got: Result<Vec<Bead>, BeadsError>,
                 at: &dyn Fn(f64, f64, f64) -> Point3,
                 cx: &mut Cx<'_>| {
        let [bead] = &got.unwrap_or_else(|e| panic!("{name}: {e:?}"))[..] else {
            panic!("{name}: not one bead")
        };
        let body = &bead.done.body;
        assert_eq!(class(body), Class::Solid, "{name}");
        assert_eq!(body.lumps().count(), 2, "{name}");
        let full = scx_check::check(body, cx, Scope::Full).unwrap();
        assert!(full.is_clean(), "{name}: {full:?}");
        let v = volume(body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{name}: {v} against {want}"
        );
        assert_eq!(bead.faces.crowns.len(), 2, "{name}");
        assert_eq!(
            bead.faces.sides.iter().map(Vec::len).sum::<usize>(),
            6,
            "{name}"
        );
        assert_eq!(bead.faces.ends.len(), 4, "{name}");
        assert!(solid_at(body, at(44.5, 20.0, 15.2)), "{name}");
        assert!(solid_at(body, at(44.5, 80.0, 15.2)), "{name}");
        assert!(!solid_at(body, at(44.5, 50.0, 15.2)), "{name}: the gap");
        assert!(
            !solid_at(body, at(45.06, 80.0, 15.5)),
            "{name}: under the chord"
        );
    };
    // one part
    let t = union(&slab([0.0; 3], [100.0, LENGTH, 10.0]), &rounded_web());
    let before = scx_record::encode(&t).unwrap();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let j = BeadJoint::Edge {
        part: 0,
        joint: joint(e, LEG, LEG),
    };
    let got = alone(beads(&[&t], &[j], Crown::Flat, &spans, &mut cx));
    assert_eq!(owed_since(&mut cx, mark), [scx_num::cert::Owed::PinRetry]);
    check("one part", got, &|x, y, z| Point3::new(x, y, z), &mut cx);
    let mark = cx.scratch.owed_mark();
    let past = BeadJoint::Edge {
        part: 0,
        joint: joint(e, 10.0, 10.0),
    };
    let refused = beads(&[&t], &[past], Crown::Flat, &spans, &mut cx);
    assert!(
        matches!(&refused, Err(BeadsError::Joints(f)) if matches!(f[..], [JointFailure {
            error: BeadError::Refused(BeadRefusal::ToeOffFace { .. } | BeadRefusal::LegPastFace { .. }),
            ..
        }])),
        "{refused:?}"
    );
    assert!(owed_since(&mut cx, mark).is_empty());
    assert_eq!(scx_record::encode(&t).unwrap(), before, "the part changed");
    // two parts, in place and turned
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let web = turned(&rounded_web(), &turn);
        let base = turned(&slab([0.0; 3], [100.0, LENGTH, 10.0]), &turn);
        let side = face_through(&web, at(45.0, 50.0, 12.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(30.0, 50.0, 10.0), turn.apply_vec(Vec3::Z));
        let [p, q] = [at(45.0, 0.0, 10.0), at(45.0, LENGTH, 10.0)];
        let j = |l: [f64; 2]| line_joint([0, 1], [side, top], [p.x, p.y, p.z], [q.x, q.y, q.z], l);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let mark = cx.scratch.owed_mark();
        let got = alone(beads(
            &[&web, &base],
            &[j([LEG; 2])],
            Crown::Flat,
            &spans,
            &mut cx,
        ));
        assert_eq!(
            owed_since(&mut cx, mark),
            [scx_num::cert::Owed::PinRetry],
            "{name}"
        );
        check(name, got, &at, &mut cx);
        let mark = cx.scratch.owed_mark();
        let past = beads(
            &[&web, &base],
            &[j([10.0, LEG])],
            Crown::Flat,
            &spans,
            &mut cx,
        );
        assert!(past.is_err(), "{name}: {:?}", past.map(|_| "beads"));
        assert!(owed_since(&mut cx, mark).is_empty(), "{name}");
    }
}

/// The rounded web with a slot across its top over y in [40, 60], its floor the plane at the
/// height of the round's point 45 degrees from the side: the round keeps its band from the
/// side up to there, and its trim now has arcs square to the axis at y = 40 and 60, inside
/// the joint (and a line at 45 degrees between them).
fn slotted_rounded_web() -> Brep {
    let floor = 15.0 + 3.0 * fmath::sin_cos(core::f64::consts::FRAC_PI_4).0;
    difference(
        &rounded_web(),
        &slab([40.0, 40.0, floor], [20.0, 20.0, 5.0]),
    )
}

/// Test gap #27217 / PF2151 (`carry::band_held`'s station fallback, Owed 171): on the slotted
/// rounded web the round's trim has circles inside the joint's length, which the closed form
/// does not read, so the band from the side to the toe (about 19 degrees round, under the
/// slot's 45) is read at the pin's stations: the bead is built as on the plain web (the
/// same volume, solid, Full-check clean) and owes `CarriedRoundSampled`. Over spans that keep
/// clear of the slot's arcs (`[0.0, 0.3]` and `[0.7, 1.0]`) the closed form reads it and
/// nothing is owed but the carry's `PinRetry`.
#[test]
fn a_round_trimmed_inside_the_joint_is_read_at_stations() {
    let t = union(
        &slab([0.0; 3], [100.0, LENGTH, 10.0]),
        &slotted_rounded_web(),
    );
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let d = doc();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let j = || BeadJoint::Edge {
        part: 0,
        joint: joint(e, LEG, LEG),
    };
    let mark = cx.scratch.owed_mark();
    let got = alone(beads(
        &[&t],
        &[j()],
        Crown::Flat,
        &BeadRun::whole(),
        &mut cx,
    ))
    .unwrap();
    assert_eq!(
        owed_since(&mut cx, mark),
        [scx_num::cert::Owed::CarriedRoundSampled]
    );
    let [bead] = &got[..] else { panic!("{got:?}") };
    let body = &bead.done.body;
    assert_eq!(class(body), Class::Solid);
    let full = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{full:?}");
    let want = section_over_the_round() * LENGTH;
    let v = volume(body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
    // spans clear of the slot: the closed form
    let clear = BeadRun::new(&[(0.0, 0.3), (0.7, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let mark = cx.scratch.owed_mark();
    let got = alone(beads(&[&t], &[j()], Crown::Flat, &clear, &mut cx)).unwrap();
    assert_eq!(owed_since(&mut cx, mark), [scx_num::cert::Owed::PinRetry]);
    let [bead] = &got[..] else { panic!("{got:?}") };
    let want = section_over_the_round() * 0.6 * LENGTH;
    let v = volume(&bead.done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}

#[test]
fn a_web_inside_its_plate_is_a_tee_and_one_on_its_end_a_corner() {
    // pin #27600: a T where one part's foot ends inside the other's face, either way round;
    // at a corner joint the other part ends past the foot too.
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let plate = slab([0.0; 3], [100.0, LENGTH, 10.0]);
    let top = face_through(&plate, Point3::new(30.0, 50.0, 10.0), Vec3::Z);
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    for (x0, tee) in [(45.0, true), (90.0, false), (0.0, false)] {
        let web = slab([x0, 0.0, 10.0], [10.0, LENGTH, 50.0]);
        // the web's side facing the plate's middle at the joint
        let (wx, n) = if x0 > 50.0 {
            (x0, -Vec3::X)
        } else {
            (x0 + 10.0, Vec3::X)
        };
        let side = face_through(&web, Point3::new(wx, 50.0, 35.0), n);
        let at = Point3::new(wx, 50.0, 10.0);
        for (parts, faces) in [([&web, &plate], [side, top]), ([&plate, &web], [top, side])] {
            let got = is_tee(parts, faces, at, mm(1.0), &mut cx).unwrap();
            assert_eq!(got, tee, "web at {x0}");
        }
    }
    // a point off the faces by more than the reach is no T; a reach of 0 is refused
    let web = slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]);
    let side = face_through(&web, Point3::new(45.0, 50.0, 35.0), -Vec3::X);
    let off = Point3::new(45.0, 50.0, 30.0);
    assert!(!is_tee([&web, &plate], [side, top], off, mm(1.0), &mut cx).unwrap());
    assert_eq!(
        is_tee([&web, &plate], [side, top], off, mm(0.0), &mut cx),
        Err(JointError::BadReach)
    );
}

/// The base 100 by [`LENGTH`] by 10 with a slot through it from x = 40 to 60 and y = 30 to 50
/// (the pin's #28970 tests), turned by `turn` and read back from its record.
fn slotted_base(turn: &Affine) -> Brep {
    let d = doc();
    let mut cx = PlainCx::new();
    let slotted = boolean(
        &slab([0.0; 3], [100.0, LENGTH, 10.0]),
        &slab([40.0, 30.0, -1.0], [20.0, 20.0, 12.0]),
        BooleanOp::Subtract,
        &mut cx.cx(&d),
    )
    .unwrap()
    .body;
    turned(&slotted, turn)
}

/// Pin #28970 (`a_meet_read_gives_every_joint_and_its_gap`, #24180 W19): a web from y = 0 to
/// 100 on a base with a slot through it from y = 30 to 50 under the web. [`meet_read`] gives
/// both joints, each with its ends and its length (30 and 50, closed form to the zone), and
/// says each was cut at a gap at the slot, not where the base ends. In place and turned.
#[test]
fn a_meet_read_gives_every_joint_and_its_gap() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    for (name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let base = slotted_base(&turn);
        let web = turned(&slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]), &turn);
        let side = face_through(&web, at(45.0, 50.0, 35.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(20.0, 10.0, 10.0), turn.apply_vec(Vec3::Z));
        let read = meet_read([&web, &base], [side, top], &cx)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .unwrap_or_else(|| panic!("{name}: no joint found"));
        assert_eq!(read.joints, 2, "{name}: {read:?}");
        assert_eq!(read.each.len(), 2, "{name}: {read:?}");
        assert_eq!(read.each[0].ends, read.ends, "{name}");
        assert_eq!(read.each[0].length, read.length, "{name}");
        let mut lengths: Vec<f64> = read.each.iter().map(|j| j.length).collect();
        lengths.sort_by(f64::total_cmp);
        assert!(
            (lengths[0] - 30.0).abs() <= zone() && (lengths[1] - 50.0).abs() <= zone(),
            "{name}: {lengths:?}"
        );
        for joint in &read.each {
            let [p, q] = joint.ends;
            assert!(
                (p.distance(q) - joint.length).abs() <= 1e-9,
                "{name}: {joint:?}"
            );
        }
        assert_eq!(read.cut_short.len(), 2, "{name}: {read:?}");
        for cut in &read.cut_short {
            assert_eq!(
                [0, 1].map(|i| cut.ends[i] && !cut.gaps[i]),
                [false; 2],
                "{name}: {cut:?}"
            );
            assert!(cut.gaps.iter().any(|&g| g), "{name}: {cut:?}");
        }
        // two stretches apart at the slot, 80 in all
        let JointStretches { count, length } = stretches(&read.each, zone());
        assert_eq!(count, 2, "{name}");
        assert!((length - 80.0).abs() <= 2.0 * zone(), "{name}: {length}");
    }
}

/// Pin #28970 (`a_joint_cut_at_a_slot_tells_the_gap_from_the_part_s_end`, #24180 W19): a gap
/// in a joint is told from a part's end. A web from y = 0 to 140 on a base from y = 0 to 100
/// with a slot through it under the web's foot (y from 30 to 50): the web's foot lies on the
/// base from y = 0 to 30 and from 50 to 100, two joints cut short. The ends at the slot face
/// another stretch of the same edge: a gap. The end at y = 100 is where the base ends, and
/// y = 0 is the web's own end, neither a gap. Either face first, in place and turned.
#[test]
fn a_joint_cut_at_a_slot_tells_the_gap_from_the_part_s_end() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    for (turn_name, turn) in split_turns() {
        let at = |x: f64, y: f64, z: f64| turn.apply(Point3::new(x, y, z));
        let base = slotted_base(&turn);
        let web = turned(&slab([45.0, 0.0, 10.0], [10.0, 140.0, 50.0]), &turn);
        let side = face_through(&web, at(45.0, 70.0, 35.0), turn.apply_vec(Vec3::X));
        let top = face_through(&base, at(20.0, 10.0, 10.0), turn.apply_vec(Vec3::Z));
        // y along the web's foot, read back from the turn
        let back = turn.inverse().unwrap();
        for (name, found) in [
            (
                "web first",
                joints_found_between([&web, &base], [side, top], &cx).unwrap(),
            ),
            (
                "base first",
                joints_found_between([&base, &web], [top, side], &cx).unwrap(),
            ),
        ] {
            assert_eq!(found.len(), 2, "{turn_name} {name}: {found:?}");
            for joint in &found {
                let Some(cut) = joint.cut_short else {
                    panic!("{turn_name} {name}: cut short: {joint:?}");
                };
                let FaceJoint { curve, interval } = &joint.joint;
                let ys = [interval.min(), interval.max()].map(|t| back.apply(curve.point(t)).y);
                let at_slot = ys.map(|y| (y - 30.0).abs() < 1.0 || (y - 50.0).abs() < 1.0);
                let at_base_end = ys.map(|y| (y - 100.0).abs() < 1.0);
                assert_eq!(cut.gaps, at_slot, "{turn_name} {name}: {ys:?} {cut:?}");
                let part_ends = [0, 1].map(|i| cut.ends[i] && !cut.gaps[i]);
                assert_eq!(part_ends, at_base_end, "{turn_name} {name}: {ys:?} {cut:?}");
            }
        }
    }
}

/// Pin #28970 (`faces_split_by_a_notch_are_flush`, #24180 W19): a notch splits a face of one
/// body in two. A web joined onto a base, with a notch cut from the base's edge to under the
/// web's foot (y from 45 to 55). The base's top beside the web is two faces, each flush with
/// the other: [`scx_bodyq::faces_flush_with`] gives the other piece, and neither the web's
/// side, the base's bottom (the plane turned the other way) nor the top past the web (its
/// own plane, but not among those asked).
#[test]
fn faces_split_by_a_notch_are_flush() {
    let d = doc();
    let notched = boolean(
        &tee(),
        &slab([-1.0, 45.0, -1.0], [48.0, 10.0, 12.0]),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let near = face_through(&notched, at(20.0, 20.0, 10.0), Vec3::Z);
    let far = face_through(&notched, at(20.0, 80.0, 10.0), Vec3::Z);
    let side = face_through(&notched, at(45.0, 20.0, 30.0), Vec3::X);
    let bottom = face_through(&notched, at(80.0, 20.0, 0.0), Vec3::Z);
    assert_ne!(near, far, "the notch splits the top");
    let flush = scx_bodyq::faces_flush_with(&notched, near, &[near, far, side, bottom]).unwrap();
    assert_eq!(flush, [far]);
}

/// Pin #28970 (`joints_meeting_end_to_end_are_one_stretch`, and `cad_geom::chain`'s
/// `curves_meeting_end_to_end_are_one_stretch`): joints whose ends meet are one stretch, and
/// the gap between two that do not is told; their length is the sum of theirs. A ring of arcs
/// meeting at both ends is one stretch.
#[test]
fn joints_meeting_end_to_end_are_one_stretch() {
    let joint = |a: f64, b: f64| JointRead {
        ends: [Point3::new(0.0, a, 0.0), Point3::new(0.0, b, 0.0)],
        length: b - a,
    };
    // 0 to 30 and 30 to 45 meet; 55 to 100 stands apart
    let s = stretches(
        &[joint(0.0, 30.0), joint(55.0, 100.0), joint(30.0, 45.0)],
        1e-6,
    );
    assert_eq!(s.count, 2);
    assert!((s.length - 90.0).abs() < 1e-12, "{s:?}");
    assert_eq!(
        stretches(&[joint(0.0, 100.0)], 1e-6),
        JointStretches {
            count: 1,
            length: 100.0
        }
    );
    assert_eq!(
        stretches(&[], 1e-6),
        JointStretches {
            count: 0,
            length: 0.0
        }
    );
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let ring = [
        JointRead {
            ends: [p(1.0, 0.0), p(-1.0, 0.0)],
            length: 3.0,
        },
        JointRead {
            ends: [p(-1.0, 0.0), p(1.0, 0.0)],
            length: 3.0,
        },
    ];
    assert_eq!(stretches(&ring, 1e-6).count, 1);
    let three = [
        JointRead {
            ends: [p(1.0, 0.0), p(0.0, 1.0)],
            length: 1.0,
        },
        JointRead {
            ends: [p(0.0, 1.0), p(-1.0, 0.0)],
            length: 1.0,
        },
        JointRead {
            ends: [p(-1.0, 0.0), p(1.0, 0.0)],
            length: 2.0,
        },
    ];
    assert_eq!(stretches(&three, 1e-6).count, 1);
}

/// The joint line of a web on a base (x = 45, z = 10, y from 0 to 100), one or both of the
/// edges along it in two pieces. Pieces that end at the same places are one joint each; those
/// that end elsewhere share a stretch without being one joint, and are refused, whichever part
/// comes first: weld beads along both would run twice over that stretch. A piece that lies
/// along a longer one of the other part is that joint, found once.
#[test]
fn joints_overlapping_only_in_part_are_refused() {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    // `body` with its edge along the line cut at each of `at` (in y)
    let split = |body: &Brep, at: &[f64]| {
        at.iter().fold(body.clone(), |b, &y| {
            let (e, t) = body_edge(&b, y);
            let mut draft = b.edit();
            draft.split_edge(e, t).unwrap();
            draft.finish(&d).unwrap().0
        })
    };
    let base = slab([0.0; 3], [45.0, LENGTH, 10.0]);
    let web = slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]);
    // the cuts of the web's edge and of the base's (in y), and where one joint found ends and
    // the next begins, or none
    for (on_web, on_base, want) in [
        (&[][..], &[][..], Some(&[][..])),
        (&[30.0][..], &[30.0][..], Some(&[30.0][..])),
        (
            &[30.0, 70.0][..],
            &[30.0, 70.0][..],
            Some(&[30.0, 70.0][..]),
        ),
        (&[30.0][..], &[60.0][..], None),
        (&[30.0][..], &[][..], Some(&[][..])),
        (&[][..], &[30.0][..], Some(&[][..])),
        (&[30.0, 70.0][..], &[30.0][..], Some(&[30.0][..])),
        (&[30.0, 70.0][..], &[70.0][..], Some(&[70.0][..])),
    ] {
        let (w, b) = (split(&web, on_web), split(&base, on_base));
        let side = face_at(&w, [45.0, 0.0, 0.0], Vec3::X);
        let top = face_at(&b, [0.0, 0.0, 10.0], Vec3::Z);
        for (parts, faces) in [([&w, &b], [side, top]), ([&b, &w], [top, side])] {
            let got = joints_between(parts, faces, &cx);
            let Some(between) = want else {
                assert_eq!(
                    got.err(),
                    Some(JointError::OverlapInPart),
                    "{on_web:?} {on_base:?}"
                );
                continue;
            };
            // one joint for each piece, end to end over the whole line
            let mut spans: Vec<[f64; 2]> = got
                .unwrap()
                .iter()
                .map(|c| {
                    let [a, b] = [c.interval.min(), c.interval.max()].map(|t| c.curve.point(t).y);
                    [a.min(b), a.max(b)]
                })
                .collect();
            spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
            assert_eq!(spans.len(), between.len() + 1, "{on_web:?} {on_base:?}");
            let stops: Vec<f64> = [0.0]
                .into_iter()
                .chain(between.iter().copied())
                .chain([LENGTH])
                .collect();
            for (span, stop) in spans.iter().zip(stops.windows(2)) {
                assert!(
                    (span[0] - stop[0]).abs() < 1e-9 && (span[1] - stop[1]).abs() < 1e-9,
                    "{span:?} {stop:?}"
                );
            }
        }
    }
}

/// The edge of `body` along x = 45, z = 10 that runs over `y`, and its parameter there.
fn body_edge(body: &Brep, y: f64) -> (EdgeId, f64) {
    body.edges()
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let on = |q: Point3| (q.x - 45.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9;
            let s = (y - a.y) / (b.y - a.y);
            (on(a) && on(b) && s > 0.0 && s < 1.0).then(|| (e.id(), interval.evaluate(s)))
        })
        .unwrap()
}
