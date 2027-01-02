// Written for solidcorex. Apache-2.0.
//! `offset_faces` where the topology changes (research 80 `OF3b`): bodies of planes whose
//! offset faces cross, vanish or part from a coplanar neighbour, held to closed-form
//! volumes, the check and equal record bytes on a second run; a body that is not convex and
//! is offset past its last solid is `NoSolid`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, offset_faces, offset_sheet};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn off(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

/// Offsets, then holds the result to its volume, the check and a second run's bytes.
fn offset(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> Brep {
    let done = off(b, asks).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = off(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

/// A profile region from its corners, in the frame's (x, y).
fn region(pts: &[[f64; 2]]) -> Region {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    Region::new(segs, vec![], doc().resolution()).unwrap()
}

/// The profile (x, z) extruded 20 along y: the body, its two caps, and its walls in the
/// profile's order.
fn side_profile(pts: &[[f64; 2]]) -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = scx_make::extrude(
        &region(pts),
        &frame,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let caps = vec![made.faces.start, made.faces.end];
    (made.body, caps, made.faces.walls[0].clone())
}

#[test]
fn a_split_top_moves_one_half_out_and_in() {
    // 30 x 10 in (x, z), the top split at x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    offset(&b, &[(w[2], 2.0)], 6000.0 + 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], -2.0)], 6000.0 - 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], 2.0), (w[3], 2.0)], 6000.0 + 30.0 * 2.0 * 20.0);
    // One half up, the other down: a step face 4 high joins them.
    offset(&b, &[(w[2], 2.0), (w[3], -2.0)], 6000.0);
}

#[test]
fn a_tread_moved_past_its_riser_turns_the_riser_over() {
    // A step: 30 wide, 8 high on the right, 10 high on the left of x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [15.0, 8.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    // The tread up 3 passes the top by 1: the riser now faces the other way, 1 high.
    offset(&b, &[(w[2], 3.0)], (15.0 * 10.0 + 15.0 * 11.0) * 20.0);
    // Up 2 it meets the top: the riser vanishes and the two faces are one.
    let flush = offset(&b, &[(w[2], 2.0)], 30.0 * 10.0 * 20.0);
    assert_eq!(flush.faces().len(), 6);
}

#[test]
fn a_slot_narrower_than_twice_the_offset_closes() {
    // 30 x 10 in (x, z) with a slot 4 wide and 3 deep at x = 13..17; 20 deep.
    let (b, caps, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [17.0, 10.0],
        [17.0, 7.0],
        [13.0, 7.0],
        [13.0, 10.0],
        [0.0, 10.0],
    ]);
    let mut faces = caps;
    faces.extend(w);
    let closed = offset(&b, &all(&faces, 3.0), 36.0 * 16.0 * 26.0);
    assert_eq!(closed.faces().len(), 6);
    // Out 1 the slot stays open, 2 wide and 3 deep (no change of topology).
    offset(&b, &all(&faces, 1.0), 32.0 * 12.0 * 22.0 - 2.0 * 3.0 * 22.0);
}

#[test]
fn an_l_offset_inward_past_its_short_arm_keeps_the_long_one() {
    // The L of 30 x 20, arms 4 and 10 wide, 8 high: inward past 2 the short arm is gone.
    let made = scx_make::extrude(
        &region(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 4.0],
            [10.0, 4.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    let left = offset(&made.body, &all(&faces, -3.0), 4.0 * 14.0 * 2.0);
    assert_eq!(left.faces().len(), 6);
    offset(&made.body, &all(&faces, -2.5), 5.0 * 15.0 * 3.0);
    // Past 4 nothing is left, and the L is not convex: no overshoot is measured.
    assert!(matches!(
        off(&made.body, &all(&faces, -5.0)),
        Err(OffsetError::NoRoom { .. })
    ));
}

/// The same L, 20 deep, its ends in by more than half of that and both sides of its short arm by more
/// than half of its 4: both ways the faces have passed each other, so the raw offset's block between
/// them winds once, as a solid does. It is none: nothing of the L lies between its ends.
#[test]
fn a_block_turned_inside_out_both_ways_is_no_solid() {
    let (b, caps, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 4.0],
        [10.0, 4.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    for (ends, sides) in [(-10.5, -5.0), (-10.1, -4.5)] {
        let mut asks = all(&caps, ends);
        asks.extend([(w[0], sides), (w[2], sides)]);
        assert!(off(&b, &asks).is_err(), "{ends}, {sides}");
    }
}

/// An arm's upper side, falling 1 in 5 toward a riser that leans, in past the floor at its inner end
/// first: a wedge is left at the arm's end, then nothing. The riser's plane runs on down to the
/// floor, through the points square under the upper side, and the body behind it stays.
#[test]
fn an_arm_pushed_through_the_floor_leaves_the_body_behind_a_leaning_riser() {
    let arm = [
        [0.0, 0.0],
        [26.0, 0.0],
        [26.0, 3.0],
        [21.0, 2.0],
        [20.5, 2.5],
        [0.0, 2.5],
    ];
    let mirrored: Vec<_> = arm.iter().rev().map(|p| [26.0 - p[0], p[1]]).collect();
    let ((b, _, w), (m, _, v)) = (side_profile(&arm), side_profile(&mirrored));
    for (b, upper) in [(b, w[2]), (m, v[2])] {
        // The riser's line, `x + z = 23`, down to the floor: 23 and 20.5 wide, 2.5 high. The upper side
        // `down` lower is at `(x - 11) / 5 - down`: 0 at 24 and 0.4 at the arm's end for 2.6.
        for (down, wedge, faces) in [(2.6, 0.5 * 2.0 * 0.4, 11), (3.2, 0.0, 6)] {
            let by = [(upper, -down / 1.04_f64.sqrt())];
            let made = offset(&b, &by, (0.5 * (23.0 + 20.5) * 2.5 + wedge) * 20.0);
            assert_eq!(made.faces().len(), faces, "{down}");
        }
    }
}

/// A post of 6 x 8 on a plate, its four sides in by 5: both ways they have passed each other.
#[test]
fn a_post_turned_inside_out_both_ways_is_gone() {
    let block = |o: [f64; 3], s: [f64; 3]| {
        let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&frame, s.map(mm), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let plate = block([0.0; 3], [30.0, 30.0, 5.0]);
    let post = block([10.0, 10.0, 5.0], [6.0, 8.0, 10.0]);
    let b = with_cx(|cx| {
        scx_boolean::boolean(&plate, &post, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let upright = |f: &scx_brep::Face<'_>| {
        let z =
            |g: fn(f64, f64) -> f64, from: f64| f.uses().map(|u| u.start().point().z).fold(from, g);
        (z(f64::min, 9.0), z(f64::max, 0.0)) == (5.0, 15.0)
    };
    let sides: Vec<FaceId> = b.faces().filter(upright).map(scx_brep::Face::id).collect();
    assert_eq!(sides.len(), 4);
    offset(&b, &all(&sides, -2.0), 4500.0 + 2.0 * 4.0 * 10.0);
    // No post stands on the plate again: the plate is left, and what became of the post is said.
    let plain = offset(&b, &all(&sides, -5.0), 4500.0);
    assert_eq!(plain.faces().len(), 6);
    let report = off(&b, &all(&sides, -5.0)).unwrap().report;
    assert!(
        !report.warnings.is_empty() || !report.closed.is_empty(),
        "{report:?}"
    );
}

/// A block 40 x 30 x 10 less a pocket 4 x 10 x 5 deep from its top, `wall` from its side
/// `x = 40`, and the block's top: a Boolean's body, whose pocket faces have their material on
/// their surfaces' normal side.
fn pocketed(wall: f64) -> (Brep, FaceId) {
    let block = |o: [f64; 3], s: [f64; 3]| {
        let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&frame, s.map(mm), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let right = 40.0 - wall;
    let b = with_cx(|cx| {
        scx_boolean::boolean(
            &block([0.0; 3], [40.0, 30.0, 10.0]),
            &block([right - 4.0, 10.0, 5.0], [4.0, 10.0, 10.0]),
            scx_boolean::BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(p)
                if (p.frame().origin().z - 10.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5)
        })
        .unwrap()
        .id();
    (b, top)
}

/// The pocketed block's faces but its top moved in by 1.5: the pocket grows to 7 x 13, its
/// side meeting the block's side moved in (a wall of 3, twice the distance) or passing it (a
/// wall of 2). The winding route reads each turned pocket face round its outward normal;
/// before, its polygons ran the wrong way round and the raw offset did not close
/// (`TopologyChanges`). The volume is the moved block's less the grown pocket's within it.
#[test]
fn a_pocket_grown_to_and_past_the_moved_side_of_a_boolean_body() {
    for (wall, grown) in [(3.0, 7.0), (2.0, 6.0)] {
        let (b, top) = pocketed(wall);
        let asks: Vec<(FaceId, f64)> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .map(|f| (f, -1.5))
            .collect();
        offset(&b, &asks, 37.0 * 27.0 * 8.5 - grown * 13.0 * 6.5);
        let shell =
            with_cx(|cx| scx_offset::shell(&b, &[top], mm(-1.5), Join::Extend, cx)).unwrap();
        close(
            vol(&shell.body),
            11800.0 - (37.0 * 27.0 * 8.5 - grown * 13.0 * 6.5),
        );
        assert_eq!(class(&shell.body), Class::Solid);
    }
}

/// A cylinder of radius 10 and height 20 whose top rim is cut by the plane `z ∓ x = 29`
/// (`side` the sign of `x` at the cut): a lens face of a line on the top and an ellipse arc
/// on the cylinder, which at `+x` the cylinder's seam splits.
fn rim_cut_at(side: f64) -> Brep {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let n = Vec3::new(side, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, -side) * core::f64::consts::FRAC_1_SQRT_2;
    let corner = Point3::new(14.5 * side, 0.0, 14.5) - u * 50.0 - Vec3::Y * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::boolean(&cylinder, &cutter, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`rim_cut_at`] away from the cylinder's seam.
fn rim_cut() -> Brep {
    rim_cut_at(-1.0)
}

/// The rim-cut cylinder moved in by `d` past `1 / (2 - √2)`: the lens's offset plane
/// `z - x = 29 - √2 d` misses the moved cylinder and top, whose corner reaches only
/// `z - x = 30 - 2d`, so the lens is gone and the offset is the cylinder of radius `10 - d`
/// and height `20 - 2d`, three faces. Before, refused `TopologyChanges`.
#[test]
fn a_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = rim_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    // At `1 / (2 - √2)` the lens's offset is a point, gone too (the pin's
    // `empty::collapsed`).
    for d in [1.0 / (2.0 - core::f64::consts::SQRT_2), 1.8, 2.0, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
}

/// The lens across the cylinder's seam (three edges, the seam's vertex inside its run on
/// the cylinder) goes the same way.
#[test]
fn a_rim_cut_lens_across_the_seam_moved_in_past_its_offset_goes() {
    let b = rim_cut_at(1.0);
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [1.8, 2.0, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
}

/// The cylinder with its top rim cut at both `-x` and `+x` ([`rim_cut_at`]), two lenses, the
/// one at `+x` across the seam.
fn rim_cut_twice() -> Brep {
    let once = rim_cut_at(-1.0);
    let other = rim_cut_at(1.0);
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // The `+x` cut is the cylinder less `rim_cut_at(1.0)`, taken off the `-x` one.
    let cut =
        with_cx(|cx| scx_boolean::boolean(&cylinder, &other, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    with_cx(|cx| scx_boolean::boolean(&once, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Both lenses go at once: each moved in past `1 / (2 - √2)`, the offset is the cylinder of
/// radius `10 - d` and height `20 - 2d`, three faces. Short of it both stay, five faces.
#[test]
fn two_rim_cut_lenses_moved_in_past_their_offsets_go() {
    let b = rim_cut_twice();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 5);
    for d in [1.8, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 5);
    assert_eq!(class(&done.body), Class::Solid);
}

/// Short of that the lens's offset is a face of the result, by the face-by-face offset, as
/// before.
#[test]
fn a_rim_cut_lens_moved_in_short_of_its_offset_stays() {
    let b = rim_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A block 40 x 30 x 10 with its top edge at `y = 30` chamfered by the plane `y + z = 39` and
/// a hole of radius 5 through it at (20, 15) (a curved face, so the winding route does not
/// take it).
fn chamfered() -> Brep {
    let block = scx_make::block(
        &plain(),
        [mm(40.0), mm(30.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let n = Vec3::new(0.0, 1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let v = Vec3::new(0.0, 1.0, -1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let corner = Point3::new(-10.0, 19.5, 19.5) - v * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, Vec3::X).unwrap(),
        [mm(60.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let hole = scx_make::cylinder(
        &Frame::new(Point3::new(20.0, 15.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let minus = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    minus(&minus(&block, &cutter), &hole)
}

/// The chamfered block moved in by `d` to or past `1 / (2 - √2)`: the chamfer's offset plane
/// `y + z = 39 - √2 d` misses the moved side and top, whose edge reaches only
/// `y + z = 40 - 2d`, so the chamfer is gone and the offset is the block shrunk by `d` less
/// the hole grown by `d`, nine faces. Before, refused.
#[test]
fn a_chamfer_moved_in_past_its_offset_goes() {
    let b = chamfered();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 8);
    // At `1 / (2 - √2)` the chamfer's offset is a line, gone too (the pin's
    // `empty::collapsed`).
    for d in [1.0 / (2.0 - core::f64::consts::SQRT_2), 1.8, 2.0, 3.0] {
        let h = 10.0 - 2.0 * d;
        let want = (40.0 - 2.0 * d) * (30.0 - 2.0 * d) * h
            - core::f64::consts::PI * (5.0 + d) * (5.0 + d) * h;
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 7);
    }
}

/// Short of that the chamfer's offset is a face of the result, as before.
#[test]
fn a_chamfer_moved_in_short_of_its_offset_stays() {
    let b = chamfered();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 8);
    assert_eq!(class(&done.body), Class::Solid);
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A block whose bottom face lies in the plane through `p` with normal `n`, beyond which it
/// takes everything within 50 of `p`.
fn beyond(p: Point3, n: Vec3, u: Vec3) -> Brep {
    let v = n.cross(u);
    scx_make::block(
        &Frame::new(p - u * 50.0 - v * 50.0, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cylinder of radius 10 mitred by the plane `z = 20 + x / 2`, its rim at the low side cut
/// by the plane `z - x = 24.5`: a lens of a line on the mitre and an ellipse arc on the
/// cylinder, whose neighbours meet in an ellipse.
fn mitred_cut() -> Brep {
    let tall = scx_make::cylinder(&plain(), mm(10.0), mm(30.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let m = Vec3::new(-0.5, 0.0, 1.0) * (1.0 / 1.25_f64.sqrt());
    let mu = Vec3::new(1.0, 0.0, 0.5) * (1.0 / 1.25_f64.sqrt());
    let mitred = subtract(&tall, &beyond(Point3::new(0.0, 0.0, 20.0), m, mu));
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&mitred, &beyond(Point3::new(-12.25, 0.0, 12.25), n, u))
}

/// The mitred cylinder moved in by `d`: the moved cylinder (radius `10 - d`) meets the moved
/// mitre `z = 20 + x / 2 - d √1.25` in an ellipse whose greatest `z - x` is
/// `25 - (1/2 + √1.25) d`, at or below the moved lens's `24.5 - √2 d` from `d ≈ 2.45`. Past
/// it the lens goes, and the offset is the cylinder of radius `10 - d` from `z = d` to the
/// moved mitre, `π (10 - d)² (20 - √1.25 d - d)`, three faces. Short of it, at `d = 1`, the
/// lens stays (four faces). Before, the ellipse had no closed form and the offset was
/// refused.
#[test]
fn a_mitred_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = mitred_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [3.0, 4.0] {
        let want =
            core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 1.25_f64.sqrt() * d - d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A frustum from radius 10 at `z = 0` to 6 at `z = 20`, mitred by the plane
/// `z = 14 + x / 4`, its rim at the low side cut by the plane `z - x = 19.4`: a lens of a line
/// on the mitre and an arc on the cone, whose neighbours meet in an ellipse.
fn mitred_frustum_cut() -> Brep {
    let frustum = scx_make::cone(
        &plain(),
        [mm(10.0), mm(6.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let m = Vec3::new(-0.25, 0.0, 1.0) * (1.0 / 1.0625_f64.sqrt());
    let mu = Vec3::new(1.0, 0.0, 0.25) * (1.0 / 1.0625_f64.sqrt());
    let mitred = subtract(&frustum, &beyond(Point3::new(0.0, 0.0, 14.0), m, mu));
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&mitred, &beyond(Point3::new(-9.7, 0.0, 9.7), n, u))
}

/// The volume of a right circular cone of half-angle `atan t`, from its apex to a plane
/// whose height over the apex along the axis is `c + s x` (`x` across the axis):
/// `π t² c³ / (3 (1 - t² s²)^(3/2))`, the ellipse's area times a third of the apex's
/// distance from the plane.
fn cone_to_plane(t: f64, c: f64, s: f64) -> f64 {
    let g = 1.0 - t * t * s * s;
    core::f64::consts::PI * t * t * c * c * c / (3.0 * g * g.sqrt())
}

/// The mitred frustum moved in by `d`. The cone moves to radius `10 - 0.2 z - √1.04 d`, its
/// apex at `H = (10 - √1.04 d) / 0.2`, and the mitre to `z = 14 + x / 4 - √1.0625 d`. Their
/// ellipse's greatest `z - x` falls below the moved lens's `19.4 - √2 d` between `d = 1` and
/// `1.5` (the lens's neighbours reach 18.01 against 17.99 at `d = 1`). Past it the lens goes,
/// and the offset is the cone from its apex down to `z = d` less the cone from its apex down
/// to the moved mitre, three faces. Short of it, at `d = 0.5`, the lens stays (four faces).
/// Before, the cone's ellipse had no closed form and the offset was refused.
#[test]
fn a_mitred_frustum_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = mitred_frustum_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [2.0, 3.0] {
        let apex = (10.0 - 1.04_f64.sqrt() * d) / 0.2;
        let want = cone_to_plane(0.2, apex - d, 0.0)
            - cone_to_plane(0.2, apex - 14.0 + 1.0625_f64.sqrt() * d, 0.25);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -0.5)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A frustum from radius 10 at `z = 0` to 6 at `z = 20` whose top rim is cut by the plane
/// `z - x = 25`: a lens of a line on the top and an arc on the cone.
fn frustum_cut() -> Brep {
    let frustum = scx_make::cone(
        &plain(),
        [mm(10.0), mm(6.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&frustum, &beyond(Point3::new(-12.5, 0.0, 12.5), n, u))
}

/// The frustum moved in by `d`: its side, slope `k = -1/5`, moves in by `d √(1 + k²)` in
/// radius, so the moved top rim at `z = 20 - d` has radius `ρ = 6 + d/5 - d √1.04`. The lens's
/// moved plane `z - x = 25 - √2 d` lies above that rim's top `20 - d + ρ` from
/// `d = 1 / (2 + √2 - 1/5 - √1.04 - 1) ≈ 2.47` on, the lens goes, and the offset is the
/// frustum from `10 - d/5 - d √1.04` at `z = d` to `ρ` at `z = 20 - d`, three faces.
#[test]
fn a_frustum_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = frustum_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [3.0, 4.0] {
        let grow = d * 1.04_f64.sqrt();
        let (r0, r1) = (10.0 - d / 5.0 - grow, 6.0 + d / 5.0 - grow);
        let h = 20.0 - 2.0 * d;
        let want = core::f64::consts::PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    // Short of it the lens's offset stays a face.
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A dome, the half ball of radius 10 above `z = 0`, its rim cut by the plane `z - 2x = 19`:
/// a lens from `x = -9.5` on the base, clear of the ball's seam (on `y = 0, x > 0`).
fn dome_cut() -> (Brep, FaceId) {
    let ball = scx_make::sphere(&plain(), mm(10.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let dome = subtract(&ball, &beyond(Point3::ORIGIN, -Vec3::Z, Vec3::X));
    let n = Vec3::new(-2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let u = Vec3::new(1.0, 0.0, 2.0) * (1.0 / 5.0_f64.sqrt());
    let b = subtract(&dome, &beyond(Point3::new(-7.6, 0.0, 3.8), n, u));
    // The lens: the plane face off the base.
    let lens = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(_))
                && f.bounding_box().unwrap().max().z > 1.0
        })
        .unwrap()
        .id();
    (b, lens)
}

/// The dome with its ball and base moved in by `d` and the lens kept: the moved ball (radius
/// `10 - d`) meets the moved base `z = d` in the circle of radius `√(100 - 20d)`, whose top
/// along the lens's normal, `(d + 2√(100 - 20d)) / √5`, is below the lens's `19 / √5` from
/// `d ≈ 0.95` on. The lens goes and the offset is the cap of the ball of radius `10 - d`
/// above `z = d`, of height `h = 10 - 2d`: `π h² (3(10 - d) - h) / 3`, two faces. (The
/// moved ball reaches `10 - d` along the normal, below `19 / √5` too.)
#[test]
fn a_dome_rim_cut_lens_its_neighbours_move_past_goes() {
    let (b, lens) = dome_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 3);
    let others: Vec<FaceId> = faces.iter().copied().filter(|&f| f != lens).collect();
    for d in [2.0, 4.0] {
        let h = 10.0 - 2.0 * d;
        let want = core::f64::consts::PI * h * h * (3.0 * (10.0 - d) - h) / 3.0;
        let done = offset(&b, &all(&others, -d), want);
        assert_eq!(done.faces().len(), 2);
    }
}

/// A cylinder of radius 10 and height 20 cut to `cutter`'s inside: a big ball or cylinder
/// about a centre or an axis at `(c, *, -c)`, `c = 79.5 / √2`, reaching past the top rim only
/// near `(-10, 0, 20)` (as the plane `z - x = 29` does in [`rim_cut_at`]): a lens face on the
/// cutter, of a circle arc on the top and a curve on the cylinder.
fn round_cut(cutter: &Brep) -> Brep {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    with_cx(|cx| scx_boolean::boolean(&cylinder, cutter, scx_boolean::BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// A named cutter of a given radius.
type Cutter = (&'static str, fn(f64) -> Brep);

const CUT: f64 = 79.5 * core::f64::consts::FRAC_1_SQRT_2;

/// The ball of radius `r` about `(c, 0, -c)`.
fn cut_ball(r: f64) -> Brep {
    let f = Frame::new(Point3::new(CUT, 0.0, -CUT), Vec3::Z, Vec3::X).unwrap();
    scx_make::sphere(&f, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The cylinder of radius `r` about the axis along `y` through `(c, 0, -c)`, from `y = -50`
/// to `50`.
fn cut_cylinder(r: f64) -> Brep {
    let f = Frame::new(Point3::new(CUT, -50.0, -CUT), Vec3::Y, Vec3::X).unwrap();
    scx_make::cylinder(&f, mm(r), mm(100.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The round-cut cylinders moved in by `d` past `d* ≈ 2.3407`, where the moved top's circle
/// (radius `10 - d` at `z = 20 - d`) comes within the moved cutter (radius `100 - d`): its
/// farthest point from the centre or axis is `√((c + 10 - d)² + (c + 20 - d)²)` for both. The
/// lens goes and the offset is the cylinder of radius `10 - d` and height `20 - 2d`, three
/// faces. Before, refused `TopologyChanges`. Short of it (`d = 2`) the lens stays, four faces,
/// the body cut by the moved cutter (an independent construction).
#[test]
fn a_round_cut_lens_moved_in_past_its_offset_goes() {
    let cutters: [Cutter; 2] = [("ball", cut_ball), ("cylinder", cut_cylinder)];
    for (name, cutter) in cutters {
        let b = round_cut(&cutter(100.0));
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        assert_eq!(faces.len(), 4, "{name}");
        for d in [2.35, 2.5, 3.0] {
            let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
            let done = offset(&b, &all(&faces, -d), want);
            assert_eq!(done.faces().len(), 3, "{name} {d}");
        }
        let d = 2.0;
        let core = scx_make::cylinder(
            &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
            mm(10.0 - d),
            mm(20.0 - 2.0 * d),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let want = with_cx(|cx| {
            scx_boolean::boolean(
                &core,
                &cutter(100.0 - d),
                scx_boolean::BooleanOp::Intersect,
                cx,
            )
        })
        .unwrap()
        .body;
        let done = offset(&b, &all(&faces, -d), vol(&want));
        assert_eq!(done.faces().len(), 4, "{name} {d}");
    }
}

/// The cylinder-cut body shelled closed (no open face) past `d*`: the cavity is the moved
/// cylinder alone, so the shell is the body less it, `7` faces. Refused `TopologyChanges` on
/// main; the pin builds it (`shell` with no open faces, at 2.5: volume 3627.1393663505587,
/// seven faces), as here to 1e-15.
#[test]
fn a_cylinder_cut_rim_lens_shelled_past_its_offset_goes() {
    let b = round_cut(&cut_cylinder(100.0));
    let whole = vol(&b);
    for d in [2.5, 3.0] {
        let cavity = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 7);
    }
}

/// The cone about the vertical through `(100, 0)`, radius `119.5 - z / 2` (120 at `z = -1`,
/// 109 at `z = 21`), moved along its outward normal by `g`: its radius at each height `g √1.25`
/// more (less for `g` negative).
fn cut_cone(g: f64) -> Brep {
    let f = Frame::new(Point3::new(100.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let k = g * 1.25_f64.sqrt();
    scx_make::cone(
        &f,
        [mm(120.0 + k), mm(109.0 + k)],
        mm(22.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The cylinder of radius 10 and height 20 cut by [`cut_cone`]: a lens on the cone, its
/// material inside, off the top rim at `x = -10`. Shelled closed past `d*` (between 1 and 2)
/// the lens goes and the cavity is the moved cylinder alone; short of it, the moved cylinder
/// cut by the cone moved in by `d` (an independent construction). The pin builds the same:
/// 1701.886959502 at 1, 3065.315593162 at 2, 3631.587668972 at 2.5, 4127.173910075 at 3.
/// Refused `TopologyChanges` on main from 2.
#[test]
fn a_cone_cut_rim_lens_shelled_past_its_offset_goes() {
    let b = round_cut(&cut_cone(0.0));
    let whole = vol(&b);
    for (d, pin) in [
        (2.0, 3065.315593162),
        (2.5, 3631.587668972),
        (3.0, 4127.173910075),
    ] {
        let cavity = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert!(
            (vol(&done.body) - pin).abs() <= 1e-9 * pin,
            "the pin's at {d}"
        );
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 7);
    }
    let d = 1.0;
    let core = scx_make::cylinder(
        &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
        mm(10.0 - d),
        mm(20.0 - 2.0 * d),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let cavity = with_cx(|cx| {
        scx_boolean::boolean(&core, &cut_cone(-d), scx_boolean::BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
    close(vol(&done.body), whole - vol(&cavity));
    assert!(
        (vol(&done.body) - 1701.886959502).abs() <= 1e-9 * 1701.9,
        "the pin's"
    );
    assert_eq!(class(&done.body), Class::Solid);
}

/// The cylinder of radius 10 and height 20 less the ball of radius 14.5 about `(-20, 0, 30)`:
/// a concave lens, its material outside, off the top rim at `x = -10`. Shelled closed, the
/// cavity is the moved cylinder less the grown ball (an independent construction). The pin
/// builds it at 0.5 (895.868353368) and refuses from 1 (`LoopGapUncertified`); the volumes
/// here hold to a quadrature of the closed form too (1702.43697221 at 1).
#[test]
fn a_ball_cut_rim_lens_with_its_material_outside_shells() {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let ball = |r: f64| {
        let f = Frame::new(Point3::new(-20.0, 0.0, 30.0), Vec3::Z, Vec3::X).unwrap();
        scx_make::sphere(&f, mm(r), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let b = with_cx(|cx| {
        scx_boolean::boolean(&cylinder, &ball(14.5), scx_boolean::BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let whole = vol(&b);
    for d in [0.5, 1.0, 2.0] {
        let core = scx_make::cylinder(
            &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
            mm(10.0 - d),
            mm(20.0 - 2.0 * d),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let cavity = with_cx(|cx| {
            scx_boolean::boolean(&core, &ball(14.5 + d), scx_boolean::BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body;
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - vol(&cavity));
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// The cone about the vertical through `(-30, 0)` of radius `b + z / 2`, from `z = -1` to
/// `23`, moved along its outward normal by `g` (its radius `g √1.25` more at each height).
fn outside_cone(b: f64, g: f64) -> Brep {
    let f = Frame::new(Point3::new(-30.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let k = g * 1.25_f64.sqrt();
    scx_make::cone(
        &f,
        [mm(b - 0.5 + k), mm(b + 11.5 + k)],
        mm(24.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The cylinder of radius 10 and height 20 less [`outside_cone`]: a concave lens on the cone,
/// its material outside, off the top rim at `x = -10` (`b = 10.5`), or a band down its side
/// (`b = 19`). Shelled closed short of where the lens's offset goes, the cavity is the moved
/// cylinder less the cone moved out by `d` (an independent construction). The moved section
/// of the cylinder and the cone (parallel axes) is traced as a closed loop split at its lowest
/// point, which the lens's edge runs through: the two pieces are joined there
/// (`scx_local::replace`). Refused `TopologyChanges` on main; the pin builds the same:
/// 895.654624344 and 1702.072660045, 829.543329808 and 1571.814554329.
#[test]
fn a_cone_cut_rim_lens_with_its_material_outside_shells() {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for (b, pins) in [
        (10.5, [895.654624344, 1702.072660045]),
        (19.0, [829.543329808, 1571.814554329]),
    ] {
        let body = with_cx(|cx| {
            scx_boolean::boolean(
                &cylinder,
                &outside_cone(b, 0.0),
                scx_boolean::BooleanOp::Subtract,
                cx,
            )
        })
        .unwrap()
        .body;
        let whole = vol(&body);
        for (d, pin) in [0.5, 1.0].into_iter().zip(pins) {
            let core = scx_make::cylinder(
                &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
                mm(10.0 - d),
                mm(20.0 - 2.0 * d),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body;
            let cavity = with_cx(|cx| {
                scx_boolean::boolean(
                    &core,
                    &outside_cone(b, d),
                    scx_boolean::BooleanOp::Subtract,
                    cx,
                )
            })
            .unwrap()
            .body;
            let done =
                with_cx(|cx| scx_offset::shell(&body, &[], mm(-d), Join::Extend, cx)).unwrap();
            close(vol(&done.body), whole - vol(&cavity));
            assert!(
                (vol(&done.body) - pin).abs() <= 1e-9 * pin,
                "{b} {d}: the pin's"
            );
            assert_eq!(class(&done.body), Class::Solid);
        }
    }
}

/// [`outside_cone`] with `b = 10.5`, shelled closed past where the lens's offset goes: the
/// moved rim's point nearest the cone's axis, `(-(10 - d), 0, 20 - d)`, leaves the cone grown
/// by `d` (its radius `10.5 + z/2 + d √1.25`) from `d = 0.5/(1.5 - √1.25) ≈ 1.309`. The
/// cavity is then the moved cylinder alone, the shell seven faces (`scx_offset::lens`'s round
/// lens with its material outside, decided up front and proved on the offset by the grown
/// cone's tangent plane). Refused `TopologyChanges` on main; the pin builds the same:
/// 2159.251090258 at 1.31, 3065.505751269 at 2, 3631.777827079 at 2.5, 4127.364068183 at 3.
#[test]
fn a_cone_cut_rim_lens_with_its_material_outside_shelled_past_its_offset_goes() {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = with_cx(|cx| {
        scx_boolean::boolean(
            &cylinder,
            &outside_cone(10.5, 0.0),
            scx_boolean::BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    assert_eq!(body.faces().len(), 4);
    let whole = vol(&body);
    for (d, pin) in [
        (1.31, 2159.251090257972),
        (2.0, 3065.505751269157),
        (2.5, 3631.777827078718),
        (3.0, 4127.364068182507),
    ] {
        let cavity = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = with_cx(|cx| scx_offset::shell(&body, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert!(
            (vol(&done.body) - pin).abs() <= 1e-9 * pin,
            "{d}: the pin's"
        );
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 7, "{d}");
        let again = with_cx(|cx| scx_offset::shell(&body, &[], mm(-d), Join::Extend, cx)).unwrap();
        assert_eq!(
            scx_record::encode(&done.body).unwrap(),
            scx_record::encode(&again.body).unwrap()
        );
    }
}

/// The cylinder of radius 10 and height 20 with its top rim cut by a torus about the vertical
/// through `(cx, 0)`, its tube's circle at height `zc`: less the torus (major 19, minor 2 about
/// `(-30, 0, 20)`, a lens with its material outside) or meeting it (major 30, minor 28 about
/// `(-25, 0, -6)`, a lens with its material inside). The torus's offset by `d` is the torus of
/// minor `rho ± d`.
fn torus_cut(inside: bool, grow: f64) -> Brep {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let (c, major, minor, op) = if inside {
        (
            [-25.0, 0.0, -6.0],
            30.0,
            28.0 - grow,
            scx_boolean::BooleanOp::Intersect,
        )
    } else {
        (
            [-30.0, 0.0, 20.0],
            19.0,
            2.0 + grow,
            scx_boolean::BooleanOp::Subtract,
        )
    };
    let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
    let t = scx_make::torus(&f, mm(major), mm(minor), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let core = if grow == 0.0 {
        cylinder
    } else {
        scx_make::cylinder(
            &Frame::new(Point3::new(0.0, 0.0, grow), Vec3::Z, Vec3::X).unwrap(),
            mm(10.0 - grow),
            mm(20.0 - 2.0 * grow),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    with_cx(|cx| scx_boolean::boolean(&core, &t, op, cx))
        .unwrap()
        .body
}

/// [`torus_cut`] shelled closed (ledger-offset-28, the offset-19 leftover "torus lenses"):
/// short of where the lens's offset goes, the cavity is the moved cylinder cut by the torus
/// moved by `d` (an independent construction), and the shell is the pin's (303f928276) to
/// 1e-9. Past it (the moved rim inside the moved tube: `d > 3` outside, `d > 5.9` inside) the
/// pin refuses too (`OffsetRefused LoopGapUncertified`), so scx's typed `TopologyChanges`
/// there is parity, not a port gap (scx's lens route takes spheres, cylinders, cones and NURBS
/// faces; a torus lens would go beyond the pin).
#[test]
fn a_torus_cut_rim_lens_shells_as_the_pin() {
    for (inside, built, past) in [
        (
            false,
            &[
                (0.5, 894.4324089307388),
                (1.0, 1699.5714173593144),
                (2.0, 3061.237630309453),
            ][..],
            &[3.5, 4.0][..],
        ),
        (
            true,
            &[
                (0.5, 887.6376297642397),
                (2.0, 3039.4519720733797),
                (5.0, 5458.688278293337),
            ][..],
            &[6.0, 7.0][..],
        ),
    ] {
        let b = torus_cut(inside, 0.0);
        let whole = vol(&b);
        for &(d, pin) in built {
            let cavity = vol(&torus_cut(inside, d));
            let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
            close(vol(&done.body), whole - cavity);
            assert!(
                (vol(&done.body) - pin).abs() <= 1e-9 * pin,
                "{inside} {d}: the pin's {pin}, scx {}",
                vol(&done.body)
            );
            assert_eq!(class(&done.body), Class::Solid);
        }
        for &d in past {
            let got = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx));
            assert!(
                matches!(
                    got,
                    Err(OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{inside} {d}: {got:?}"
            );
        }
    }
}

/// The cylinder of radius 10 and height 20, moved in by `d`, less the cylinder of radius
/// `4 + d` along `y` through `(-12, 0, 22)`: a notch across the top rim, its lens with the
/// material outside on a cylinder whose axis crosses the rim's square to it.
fn rim_notched(d: f64) -> Brep {
    let core = scx_make::cylinder(
        &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
        mm(10.0 - d),
        mm(20.0 - 2.0 * d),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let f = Frame::new(Point3::new(-12.0, -40.0, 22.0), Vec3::Y, Vec3::X).unwrap();
    let tool = scx_make::cylinder(&f, mm(4.0 + d), mm(80.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    with_cx(|cx| scx_boolean::boolean(&core, &tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`rim_notched`] shelled closed (ledger-offset-34): the moved rim's point nearest the notch's
/// axis, `(-(10 - d), 0, 20 - d)`, is `(2 + d) √2` from it and leaves the notch grown by `d`
/// from `d = (4 - 2√2)/(√2 - 1) ≈ 2.828`. Short of that the cavity is the moved cylinder less
/// the grown notch (an independent construction, eight faces); past it the moved cylinder alone
/// (seven faces: the lens deleted before the offset, decided up front by the circle's least
/// distance from an axis square to it, `scx_offset::lens`). Past it main refused
/// `TopologyChanges`; the pin (303f928276) builds every case, to 1e-9.
#[test]
fn a_rim_notched_square_to_its_axis_shelled_past_its_offset_goes() {
    let b = rim_notched(0.0);
    assert_eq!(b.faces().len(), 4);
    let whole = vol(&b);
    for (d, pin, faces) in [
        (1.0, 1697.7561603787617, 8),
        (2.0, 3059.036249077406, 8),
        (2.5, 3625.0012494381253, 8),
        (2.8, 3930.500601697557, 8),
        (2.9, 4026.8657424005505, 7),
        (3.0, 4120.554318515906, 7),
        (4.0, 4918.518852527713, 7),
        (5.0, 5490.288715481054, 7),
    ] {
        let cavity = if faces == 8 {
            vol(&rim_notched(d))
        } else {
            core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d)
        };
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert!(
            (vol(&done.body) - pin).abs() <= 1e-9 * pin,
            "{d}: the pin's {pin}, scx {}",
            vol(&done.body)
        );
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), faces, "{d}");
    }
}

/// The cylinder of radius 10 and height 20, moved in by `d`, less the cone about the line along
/// `y` through `(-12, 0, 22)` of radius `4 - y/20`, moved out by `d` (its radius `d √1.0025`
/// more at each `y`): a notch across the top rim, its lens on a cone whose axis crosses the
/// rim's square to it.
fn rim_coned(d: f64) -> Brep {
    let core = scx_make::cylinder(
        &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
        mm(10.0 - d),
        mm(20.0 - 2.0 * d),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let g = d * 1.0025_f64.sqrt();
    let f = Frame::new(Point3::new(-12.0, 40.0, 22.0), -Vec3::Y, Vec3::X).unwrap();
    let tool = scx_make::cone(
        &f,
        [mm(2.0 + g), mm(6.0 + g)],
        mm(80.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::boolean(&core, &tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`rim_coned`] shelled closed (ledger-offset-34 slice 2): short of where the lens's offset
/// goes the cavity is the moved cylinder less the grown cone (an independent construction,
/// eight faces); past it the moved cylinder alone (seven faces: the lens deleted before the
/// offset, decided up front by a certified least level of the moved rim from the cone's axis,
/// `scx_offset::lens`). Past it main refused `TopologyChanges`; the pin (303f928276, its cone
/// the mirror image in `y`, the same volumes) builds every case, to 1e-9.
#[test]
fn a_rim_notched_by_a_cone_square_to_its_axis_shelled_past_its_offset_goes() {
    let b = rim_coned(0.0);
    assert_eq!(b.faces().len(), 4);
    let whole = vol(&b);
    for (d, pin, faces) in [
        (1.0, 1697.6542139108499, 8),
        (2.0, 3058.8502329341536, 8),
        (2.5, 3624.7860596490686, 8),
        (3.0, 4120.328583134172, 7),
        (3.5, 4549.941378512575, 7),
        (4.0, 4918.293117145979, 7),
        (5.0, 5490.062980099321, 7),
    ] {
        let cavity = if faces == 8 {
            vol(&rim_coned(d))
        } else {
            core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d)
        };
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert!(
            (vol(&done.body) - pin).abs() <= 1e-9 * pin,
            "{d}: the pin's {pin}, scx {}",
            vol(&done.body)
        );
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), faces, "{d}");
    }
}

/// The cylinder of radius 10 and height 20, moved in by `d`, less the cylinder of radius
/// `4 + d` whose axis runs through `(-12, 0, 22)` along `(0, -sin 80°, cos 80°)`: a notch
/// across the top rim, its lens on a cylinder whose axis is at a slant to the rim's.
fn rim_slant_notched(d: f64) -> Brep {
    rim_notched_at(80.0, d)
}

/// [`rim_slant_notched`] with the notch's axis at `ang` degrees to the rim's.
fn rim_notched_at(ang: f64, d: f64) -> Brep {
    let core = scx_make::cylinder(
        &Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap(),
        mm(10.0 - d),
        mm(20.0 - 2.0 * d),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let (s, c) = scx_num::fmath::sin_cos(ang.to_radians());
    let w = Vec3::new(0.0, -s, c);
    let f = Frame::new(Point3::new(-12.0, 0.0, 22.0) - w * 40.0, w, Vec3::X).unwrap();
    let tool = scx_make::cylinder(&f, mm(4.0 + d), mm(80.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    with_cx(|cx| scx_boolean::boolean(&core, &tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`rim_slant_notched`] shelled closed (ledger-offset-34 slice 3): short of where the lens's
/// offset goes the cavity is the moved cylinder less the grown notch (an independent
/// construction, eight faces); past it the moved cylinder alone (seven faces: the lens deleted
/// before the offset, decided up front by a certified least distance of the moved rim from the
/// slanted axis, `scx_offset::lens`). Past it main refused `TopologyChanges`; the pin
/// (303f928276) builds every case, to 1e-9.
#[test]
fn a_rim_notched_at_a_slant_shelled_past_its_offset_goes() {
    let b = rim_slant_notched(0.0);
    assert_eq!(b.faces().len(), 4);
    let whole = vol(&b);
    for (d, pin, faces) in [
        (1.0, 1697.363505566107, 8),
        (2.5, 3623.8886096315878, 8),
        (3.0, 4119.3238566897535, 8),
        (3.5, 4548.933926372229, 7),
        (4.0, 4917.285665005632, 7),
        (5.0, 5489.055527958974, 7),
        (6.0, 5872.3298316969285, 7),
    ] {
        let cavity = if faces == 8 {
            vol(&rim_slant_notched(d))
        } else {
            core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d)
        };
        let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
        close(vol(&done.body), whole - cavity);
        assert!(
            (vol(&done.body) - pin).abs() <= 1e-9 * pin,
            "{d}: the pin's {pin}, scx {}",
            vol(&done.body)
        );
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), faces, "{d}");
    }
}

/// [`rim_notched_at`] 60° and 70° shelled closed (PF2001): every depth is the body less the
/// moved cylinder less the grown notch, built independently (past the event, where the grown
/// notch misses the moved cylinder at 60° from `d ≈ 5.0869` and at 70° from `d ≈ 3.9105`, the
/// moved cylinder `π (10 - d)² (20 - 2d)`); scx builds each to it, Solid. The pin (303f928276)
/// builds to 3.5 (its volumes here, to 1e-9) and refuses past it at both angles (60°:
/// `EdgeVanishes` at 4 and 5, `LoopGapUncertified` at 6; 70°: `LoopGapUncertified` at 4, 5 and 6:
/// docs/12 `slanted-rim-notch-shell-refused`). Just short of each event (60° at 5 to 5.08, 70°
/// at 3.85 and 3.9) the lens is thin and its edge on the side turns past square to the way it
/// ran: scx keeps its side of the two faces (PF2011).
#[test]
fn a_rim_notched_at_60_and_70_degrees_shelled_past_its_offset_goes() {
    for (ang, cases) in [
        (
            60.0,
            &[
                (3.5, Some(4541.045968476216), 8),
                (4.0, None, 8),
                (4.5, None, 8),
                (4.9, None, 8),
                (5.0, None, 8),
                (5.05, None, 8),
                (5.08, None, 8),
                (5.5, None, 7),
                (6.0, None, 7),
            ][..],
        ),
        (
            70.0,
            &[
                (3.5, Some(4545.49480856831), 8),
                (3.85, None, 8),
                (3.9, None, 8),
                (4.0, None, 7),
                (5.0, None, 7),
                (6.0, None, 7),
            ][..],
        ),
    ] {
        let b = rim_notched_at(ang, 0.0);
        assert_eq!(b.faces().len(), 4);
        let whole = vol(&b);
        for &(d, pin, faces) in cases {
            let cavity = if faces == 8 {
                vol(&rim_notched_at(ang, d))
            } else {
                core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d)
            };
            let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
            close(vol(&done.body), whole - cavity);
            if let Some(pin) = pin {
                assert!(
                    (vol(&done.body) - pin).abs() <= 1e-9 * pin,
                    "{ang} {d}: the pin's {pin}, scx {}",
                    vol(&done.body)
                );
            }
            assert_eq!(class(&done.body), Class::Solid);
            assert_eq!(done.body.faces().len(), faces, "{ang} {d}");
        }
    }
}

/// [`tilted_notched_on`] the frustum of radius `10 - z/20`, notched about `(-12, 0, 23)`, shelled
/// closed (ledger-offset-37 slice 3): the top meets the side in an ellipse off the frustum's
/// axis. Every depth is the body less the moved frustum less the grown notch, built
/// independently; scx builds each to it, Solid. The lens goes between `d = 2.5` and `3`. The
/// pin (303f928276) builds the cylinder and cone notches at every depth (its volumes here, to
/// 1e-9) and the ball to 2.5, refusing it from 3 (`LoopGapUncertified`, docs/12
/// `slanted-rim-notch-shell-refused`).
#[test]
fn a_frustum_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes() {
    let at = Point3::new(-12.0, 0.0, 23.0);
    for (notch, pins) in [
        (
            Notch::Cylinder,
            [
                1593.6476422218343,
                2856.8410710889502,
                3376.657767994591,
                3828.110152078319,
                4215.787116169847,
                5044.669015824893,
            ],
        ),
        (
            Notch::Cone,
            [
                1593.5645647441966,
                2856.695170378406,
                3376.492037720497,
                3827.940765733768,
                4215.617729825295,
                5044.499629480341,
            ],
        ),
        (
            Notch::Ball,
            [
                1595.953641772111,
                2860.0493392061217,
                3379.958318095887,
                f64::NAN,
                f64::NAN,
                f64::NAN,
            ],
        ),
    ] {
        let b = tilted_notched_on(0.05, at, notch, 0.0);
        assert_eq!(b.faces().len(), 4);
        let whole = vol(&b);
        for (d, pin) in [1.0, 2.0, 2.5, 3.0, 3.5, 5.0].into_iter().zip(pins) {
            let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{notch:?} {d}: {e:?}"));
            let v = vol(&done.body);
            close(v, whole - vol(&tilted_notched_on(0.05, at, notch, d)));
            if !pin.is_nan() {
                assert!(
                    (v - pin).abs() <= 1e-9 * pin,
                    "{notch:?} {d}: the pin's {pin}, scx {v}"
                );
            }
            assert_eq!(class(&done.body), Class::Solid);
            assert_eq!(
                done.body.faces().len(),
                if d < 2.75 { 8 } else { 7 },
                "{notch:?} {d}"
            );
        }
    }
}

/// The tool notching the rim of [`tilted_notched`]: a cylinder of radius 4 along `y`, the cone
/// of radius `4 - y/20` about the same line, or the ball of radius 4, all about `(-13, 0, 24)`.
#[derive(Clone, Copy, Debug)]
enum Notch {
    Cylinder,
    Cone,
    Ball,
}

/// The cylinder of radius 10 about `z` from `z = 0`, cut by the plane through `(0, 0, 20)`
/// tilted by 20° about `y` (normal `(sin 20°, 0, cos 20°)`), all moved in by `d`, less the
/// `notch` grown by `d` (the cone's radius by `d √1.0025`): a notch in the rim where the top
/// meets the side in an ellipse, not a circle (ledger-offset-37).
fn tilted_notched(notch: Notch, d: f64) -> Brep {
    tilted_notched_on(0.0, Point3::new(-13.0, 0.0, 24.0), notch, d)
}

/// [`tilted_notched`] on the frustum of radius `10 - k z` (`k = 0`, the cylinder), the notch
/// about `at`; moved in by `d`, the frustum's radius shrinks by `d √(1 + k²)`.
fn tilted_notched_on(k: f64, at: Point3, notch: Notch, d: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 0.0, d), Vec3::Z, Vec3::X).unwrap();
    let sink = d * (1.0 + k * k).sqrt();
    let cyl = if k == 0.0 {
        scx_make::cylinder(
            &frame,
            mm(10.0 - d),
            mm(40.0 - 2.0 * d),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    } else {
        scx_make::cone(
            &frame,
            [mm(10.0 - k * d - sink), mm(10.0 - k * (40.0 - d) - sink)],
            mm(40.0 - 2.0 * d),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    let (s, c) = scx_num::fmath::sin_cos(20.0_f64.to_radians());
    let (n, u) = (Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s));
    let corner = Point3::new(0.0, 0.0, 20.0) - n * d - u * 50.0 - Vec3::Y * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(60.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let core =
        with_cx(|cx| scx_boolean::boolean(&cyl, &cutter, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    let tool = match notch {
        Notch::Cylinder => {
            scx_make::cylinder(
                &Frame::new(at + Vec3::Y * 40.0, -Vec3::Y, Vec3::X).unwrap(),
                mm(4.0 + d),
                mm(80.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body
        }
        Notch::Cone => {
            let g = d * 1.0025_f64.sqrt();
            scx_make::cone(
                &Frame::new(at + Vec3::Y * 40.0, -Vec3::Y, Vec3::X).unwrap(),
                [mm(2.0 + g), mm(6.0 + g)],
                mm(80.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body
        }
        Notch::Ball => {
            scx_make::sphere(
                &Frame::new(at, Vec3::Z, Vec3::X).unwrap(),
                mm(4.0 + d),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body
        }
    };
    with_cx(|cx| scx_boolean::boolean(&core, &tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`tilted_notched`] shelled closed (ledger-offset-37 slice 1): the lens on the notch has
/// neighbours (the tilted top and the side) that meet in an ellipse. Every depth is the body
/// less the moved body less the grown notch, built independently: eight faces short of the
/// event, seven past it (the lens deleted before the offset, decided up front by the certified
/// search of the moved ellipse, `scx_offset::lens`). Before, past the event scx refused
/// `TopologyChanges`. The pin (303f928276) builds the cylinder and cone notches at every depth
/// (its volumes here, to 1e-9) and refuses the ball notch past the event, `LoopGapUncertified`
/// (docs/12 `slanted-rim-notch-shell-refused`).
#[test]
fn a_rim_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes() {
    for (notch, pins) in [
        (
            Notch::Cylinder,
            [
                1714.168844107477,
                3085.772414649432,
                3654.587352710364,
                4151.458923982308,
                4948.818596738513,
                5516.757671739708,
            ],
        ),
        (
            Notch::Cone,
            [
                1714.075505668068,
                3085.6207237473936,
                3654.4339870561444,
                4151.305558328088,
                4948.665231084294,
                5516.604306085488,
            ],
        ),
        (
            Notch::Ball,
            [
                1716.501329820133,
                3088.6239218150704,
                f64::NAN,
                f64::NAN,
                f64::NAN,
                f64::NAN,
            ],
        ),
    ] {
        let b = tilted_notched(notch, 0.0);
        assert_eq!(b.faces().len(), 4);
        let whole = vol(&b);
        for (d, pin) in [1.0, 2.0, 2.5, 3.0, 4.0, 5.0].into_iter().zip(pins) {
            let cavity = tilted_notched(notch, d);
            let faces = if cavity.faces().len() == 4 { 8 } else { 7 };
            assert_eq!(faces, if d < 2.5 { 8 } else { 7 }, "{notch:?} {d}");
            let done = with_cx(|cx| scx_offset::shell(&b, &[], mm(-d), Join::Extend, cx)).unwrap();
            close(vol(&done.body), whole - vol(&cavity));
            if !pin.is_nan() {
                assert!(
                    (vol(&done.body) - pin).abs() <= 1e-9 * pin,
                    "{notch:?} {d}: the pin's {pin}, scx {}",
                    vol(&done.body)
                );
            }
            assert_eq!(class(&done.body), Class::Solid);
            assert_eq!(done.body.faces().len(), faces, "{notch:?} {d}");
        }
    }
}

/// The cylinder of radius 10 and height 20 less a loft of degree 2 through three circles about the
/// vertical through `(-30, 0)`, of radius 11 at `z = -1`, 15 at 11 and 23 at 23: a lens on the loft's
/// net off the top rim, its material outside.
fn rim_lofted() -> Brep {
    let circles = [(-1.0, 11.0), (11.0, 15.0), (23.0, 23.0)].map(|(z, r)| {
        let at = Frame::new(Point3::new(-30.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Section::new(at, crate::sc_b11::circle([0.0; 2], r))
    });
    let core = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()));
    let core = core.unwrap().body;
    with_cx(|cx| {
        let tool = loft(&circles, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&core, &tool, scx_boolean::BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// A notch in a rim whose lens goes as every face moves in: the search for it, and for a net the check of
/// what is made without it, are in the work the offset says, which is the least limit that makes it.
#[test]
fn a_rims_lens_goes_on_the_work_the_offset_says() {
    let doc = doc();
    for (b, d) in [
        (rim_coned(0.0), 4.0),
        (rim_slant_notched(0.0), 4.0),
        (rim_lofted(), 2.0),
    ] {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-d))).collect();
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
            made.map(|Done { body, report, .. }| (body.faces().len(), report.work))
                .map_err(|e| e.kind())
        };
        let (faces, work) = run(u64::MAX).unwrap();
        // the lens is gone
        assert_eq!((b.faces().len(), faces), (4, 3));
        assert_eq!(run(work), Ok((faces, work)));
        assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
    }
}

/// So it is where the whole body is moved as one ([`offset_sheet`]): the cut that takes the lens out is held to the
/// limit with the look and the move, and told with them.
#[test]
fn a_rims_lens_goes_from_a_whole_body_on_the_work_it_says() {
    let doc = doc();
    for (b, d) in [
        (rim_coned(0.0), 4.0),
        (rim_slant_notched(0.0), 4.0),
        (rim_lofted(), 2.0),
    ] {
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_sheet(&b, mm(-d), Join::Extend, &mut own.cx(&doc));
            let made = made.map(|Done { body, report, .. }| (body.faces().len(), report.work));
            (made.map_err(|e| e.kind()), own.charged())
        };
        let (made, charged) = run(u64::MAX);
        let (faces, work) = made.unwrap();
        // the lens is gone
        assert_eq!((b.faces().len(), faces), (4, 3));
        assert_eq!(work, charged);
        assert_eq!(run(work).0, Ok((faces, work)));
        assert_eq!(run(work - 1).0, Err(ErrorKind::Exhausted));
    }
}

/// And where the cavity of a closed shell loses it.
#[test]
fn a_rims_lens_goes_from_a_shells_cavity_on_the_work_it_says() {
    let (doc, b) = (doc(), rim_coned(0.0));
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = scx_offset::shell(&b, &[], mm(-4.0), Join::Extend, &mut own.cx(&doc));
        made.map(|Done { body, report, .. }| (body.faces().len(), report.work))
            .map_err(|e| e.kind())
    };
    let (faces, work) = run(u64::MAX).unwrap();
    // the four of the body, and a cavity of three
    assert_eq!(faces, 7);
    assert_eq!(run(work), Ok((faces, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}
