// Written for solidcorex. Apache-2.0.
//! Unions of solids touching along a line within the resolution (PF2957, Brett's Q4-A 12-11).
//!
//! A cylinder of radius 5 and height 10 standing beside a block's face, its wall `g` off the
//! face. For an overlap up to the resolution, an exact touch, or a gap strictly under it, the
//! cell between the wall and the face beside the contact line is a void thinner than the
//! resolution between two solids. Where the solids are joined elsewhere, the sub-resolution
//! ruling (a) closes it: the union is one manifold solid, joined along the mouth's two lines
//! (where the surfaces part by the zone), its ends closed along the cylinder's rims, its volume
//! the exact union's (the block and the cylinder less the lens they share) plus the closed
//! crevice, which the result records as closed with a bound on the volume. Where the line is
//! the sole link between the two (a free cylinder beside the face), the union is two solids
//! sharing the line's edge of four fins (D5, PF3404 by PF3356's rule; valid only under
//! `Contacts::Radial`; one solid, the crevice closed, on PF2957 to PF3407); the pin builds two
//! solids sharing nothing. A gap of exactly the resolution is not closed (clause (e)).
//!
//! Two cylinders on parallel axes touching along a line (PF2995, PF2957 slice 2) are the same:
//! side by side, or a rod lying in a block's bore against its wall, the crevice about the line
//! is closed along the mouth on the smaller cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::op::{Removal, Removed, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, LinePiece};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn frame(at: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cylinder(at: [f64; 3], doc: Document) -> Brep {
    made::cylinder(
        &frame(at),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body
}

/// The block `[-10, 0] x [-10, 10] x [-10, 20]` and a cylinder of radius 5 and height 10
/// standing beside its face `x = 0`, its wall `g` off the face.
fn cylplane(g: f64, doc: Document) -> (Brep, Brep) {
    (
        made::block(
            &frame([-10.0, -10.0, -10.0]),
            [10.0, 20.0, 30.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body,
        cylinder([5.0 + g, 0.0, 0.0], doc),
    )
}

const R: f64 = 5.0;
const H: f64 = 10.0;

fn union(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Union)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn run_named(a: &Brep, b: &Brep, what: &str) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn contract(body: &Brep, contacts: Contacts) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, contacts)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The exact union's volume at gap `g`: the block and the cylinder less the lens of depth
/// `-g` they share (a circular segment over the height).
fn exact(g: f64) -> f64 {
    let o = (-g).max(0.0);
    let segment =
        R * R * scx_num::fmath::acos((R - o) / R) - (R - o) * (2.0 * R * o - o * o).sqrt();
    6000.0 + core::f64::consts::PI * R * R * H - segment * H
}

/// Overlaps up to the resolution (inside the coincidence, a line touch by the 12-12 depth
/// ruling), exact touches and gaps under it, the cylinder free beside the face: the line is
/// the sole link between the two, so two solids sharing its edge of four fins (D5, PF3404),
/// nothing removed, the summed volume within the shared lens, in both orders.
#[test]
fn a_free_cylinder_within_the_resolution_of_a_face_shares_its_line() {
    let doc = Document::default();
    for g in [-1e-5, -5e-6, -1e-6, -1e-9, 0.0, 1e-9, 1e-6, 5e-6, 9e-6] {
        let (a, b) = cylplane(g, doc);
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            let what = format!("g {g:e} {order}");
            assert_at_line(&union(x, y), exact(0.0), exact(0.0) - exact(g), &what);
        }
    }
}

/// The same cylinder beside the face, but joined to the block elsewhere: a post standing out
/// of the block's face (`[-2, 12] x [-10, -3]`, the block's height) runs through the
/// cylinder's side, so the line is no sole link and the crevice beside it is closed (Q4-A,
/// PF2957): one manifold solid, closed records, the exact union's volume plus no more than
/// the bound, in both orders.
#[test]
fn a_cylinder_beside_a_face_joined_elsewhere_closes_its_crevice() {
    let doc = Document::default();
    let post = made::block(
        &frame([-2.0, -10.0, -10.0]),
        [14.0, 7.0, 30.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    // the block and the post overlap over [-2, 0] x [-10, -3] x [-10, 20]
    let held = 6000.0 + 14.0 * 7.0 * 30.0 - 2.0 * 7.0 * 30.0;
    // the post holds the cylinder's circular segment past y = -3 over its height
    let in_post = (R * R * scx_num::fmath::acos(3.0 / R) - 3.0 * (R * R - 9.0).sqrt()) * H;
    for g in [-5e-6, 0.0, 5e-6] {
        let (block, c) = cylplane(g, doc);
        let a = union(&block, &post);
        let want = exact(g) - 6000.0 + held - in_post;
        for (x, y, order) in [(&a, &c, "a b"), (&c, &a, "b a")] {
            let what = format!("g {g:e} {order}");
            assert_joined(&union(x, y), want, &what);
        }
    }
}

/// A gap of exactly the resolution is not closed (clause (e)): the two solids share the
/// contact's edge of four fins, as before, at the summed volume.
#[test]
fn a_cylinder_the_resolution_off_a_face_is_not_joined() {
    let doc = Document::default();
    let (a, b) = cylplane(1e-5, doc);
    let body = union(&a, &b);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2);
    contract(&body, Contacts::Radial).unwrap();
    assert!(body.removed().is_empty());
    let (got, want) = (volume(&body), exact(1e-5));
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// The cylinder past the block's ends (over both, its foot below, its top above): the mouth's
/// lines would end on the block's edges, not the cylinder's rims; the line is still the sole
/// link, so two solids sharing its edge of four fins as above (PF3404), the lens shared only
/// over the block's height.
#[test]
fn a_cylinder_overhanging_a_face_within_the_resolution_shares_its_line() {
    let doc = Document::default();
    for (z, h) in [(-15.0, 40.0), (-15.0, 20.0), (5.0, 20.0)] {
        // the block spans z in [-10, 20]
        let shared = f64::min(z + h, 20.0) - f64::max(z, -10.0);
        for g in [-5e-6, 0.0, 5e-6] {
            let block = made::block(
                &frame([-10.0, -10.0, -10.0]),
                [10.0, 20.0, 30.0].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let c = made::cylinder(
                &frame([5.0 + g, 0.0, z]),
                Length::from_mm(R),
                Length::from_mm(h),
                &doc,
            )
            .unwrap()
            .body;
            let what = format!("z {z} h {h} g {g:e}");
            let o = (-g).max(0.0);
            let segment =
                R * R * scx_num::fmath::acos((R - o) / R) - (R - o) * (2.0 * R * o - o * o).sqrt();
            let sum = 6000.0 + core::f64::consts::PI * R * R * h;
            assert_at_line(&union(&block, &c), sum, segment * shared, &what);
        }
    }
}

/// The block `[-10, 0] x [-20, 20] x [-10, 20]` and a cylinder of radius `r` standing beside
/// its face `x = 0` from `z = 0` up by `h`, its axis at `x`.
fn cylplane_r(r: f64, x: f64, h: f64, doc: Document) -> (Brep, Brep) {
    (
        made::block(
            &frame([-10.0, -20.0, -10.0]),
            [10.0, 40.0, 30.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body,
        made::cylinder(
            &frame([x, 0.0, 0.0]),
            Length::from_mm(r),
            Length::from_mm(h),
            &doc,
        )
        .unwrap()
        .body,
    )
}

/// Gaps just under the resolution (linejoin-review-1), the cylinder free: whatever the
/// mouth's half-width `sqrt(2 r (res - g))`, the line is the sole link between the two, so
/// the four-fin edge of two solids stays (valid under `Contacts::Radial`; PF3404, where
/// PF2957 closed the crevice wherever the mouth was wider than the coincidence and the zone
/// together). At radii 0.1 to 100, and radius 100 at an exact touch.
#[test]
fn a_free_cylinder_a_hair_under_the_resolution_off_a_face_keeps_its_line() {
    let doc = Document::default();
    let res = 1e-5;
    let pi = core::f64::consts::PI;
    for r in [0.1, 1.0, 5.0, 100.0] {
        let mut axes: Vec<(f64, String)> = [1e-7, 1e-8, 1e-9, 1e-10]
            .into_iter()
            .map(|s| (r + (res - s), format!("res - {s:e}")))
            .collect();
        axes.push(((r + res).next_down(), "one step under r + res".into()));
        if r == 100.0 {
            axes.push((r, "touch".into()));
        }
        for (x, label) in axes {
            let (a, b) = cylplane_r(r, x, 10.0, doc);
            let g = x - r;
            let o = (-g).max(0.0);
            let segment =
                r * r * scx_num::fmath::acos((r - o) / r) - (r - o) * (2.0 * r * o - o * o).sqrt();
            let want = 12000.0 + pi * r * r * 10.0 - segment * 10.0;
            for (p, q, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("r {r} {label} {order}");
                assert_at_line(&union(p, q), want, 0.0, &what);
            }
        }
    }
}

/// A cylinder of radius `r` on the z axis through `[x, 0]`, from `z` up by `h`.
fn rod(x: f64, r: f64, z: f64, h: f64, doc: Document) -> Brep {
    made::cylinder(
        &frame([x, 0.0, z]),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

/// The area two circles of radii `r1` and `r2`, centres `d` apart, share.
fn shared_area(r1: f64, r2: f64, d: f64) -> f64 {
    use scx_num::fmath::acos;
    if d >= r1 + r2 {
        return 0.0;
    }
    if d <= (r1 - r2).abs() {
        let r = r1.min(r2);
        return core::f64::consts::PI * r * r;
    }
    // Each circle's segment past the radical line, `x` from its centre.
    let segment = |r: f64, x: f64| r * r * acos(x / r) - x * ((r - x) * (r + x)).sqrt();
    let x1 = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
    segment(r1, x1) + segment(r2, d - x1)
}

/// Checks a joined union `body`: one manifold solid, every removal closed (or a vertex's
/// disc collapsed), its volume the exact `want` plus no more than the recorded bound.
fn assert_joined(body: &Brep, want: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
    let removed = body.removed();
    assert!(!removed.is_empty(), "{what}: nothing recorded");
    // Closed crevices, and the disc of a vertex holding a section's end (PF3406)
    assert!(
        removed.iter().any(|r| r.how == Removal::Closed)
            && removed
                .iter()
                .all(|r| matches!(r.how, Removal::Closed | Removal::Collapsed)),
        "{what}: {removed:?}"
    );
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let got = volume(body);
    assert!(
        got >= want - 1e-9 * want.max(1.0) && got <= want + bound + 1e-9 * want.max(1.0),
        "{what}: volume {got} against {want}, bound {bound}"
    );
}

/// Two free cylinders side by side on parallel axes, their walls `g` apart (an overlap under
/// the resolution, a touch, a gap under it), radii 1:1 and 1:100 (an overlap of the zone
/// itself crosses, PF6232: [`acid_4_s_two_cylinders_overlapping_by_the_resolution_cross`]): the line is the sole link
/// between the two, so the union is two solids sharing its edge of four fins (D5, PF3356,
/// as PF3056; one solid, the crevice closed, on line-join-3 to 13), valid under
/// `Contacts::Radial`, in both orders. The smaller is the shorter, standing inside the
/// larger's heights, and the other way round.
#[test]
fn two_free_cylinders_side_by_side_within_the_resolution_share_their_line() {
    let doc = Document::default();
    for (r1, r2) in [(5.0, 5.0), (0.1, 10.0), (10.0, 0.1)] {
        for ((z1, h1), (z2, h2)) in [((0.0, 10.0), (-5.0, 20.0)), ((-5.0, 20.0), (0.0, 10.0))] {
            for g in [-9.99e-6, -5e-6, 0.0, 5e-6, 9e-6] {
                let d = r1 + r2 + g;
                let a = rod(0.0, r1, z1, h1, doc);
                let b = rod(d, r2, z2, h2, doc);
                let shared = f64::min(z1 + h1, z2 + h2) - f64::max(z1, z2);
                let pi = core::f64::consts::PI;
                let want = pi * (r1 * r1 * h1 + r2 * r2 * h2) - shared_area(r1, r2, d) * shared;
                let lens = shared_area(r1, r2, d) * shared;
                for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                    let what = format!("r {r1}:{r2} h {h1}:{h2} g {g:e} {order}");
                    assert_at_line(&union(x, y), want + lens, lens, &what);
                }
            }
        }
    }
}

/// Gaps just under the resolution between two free cylinders, beside each other and one
/// inside the other (linejoin-review-1, as for a cylinder on a face): whatever the mouth's
/// half-width `sqrt(2 k (res - g))`, the line is the sole link between the two, so the
/// four-fin edge of two solids stays (valid under `Contacts::Radial`; PF3356, where
/// line-join-3 to 13 closed the crevice wherever the mouth was wider than the coincidence
/// and the zone together). Radius 100 pairs also at an exact touch.
#[test]
fn two_free_cylinders_a_hair_under_the_resolution_apart_keep_their_line() {
    let doc = Document::default();
    let res = 1e-5;
    let pi = core::f64::consts::PI;
    let block = made::block(
        &frame([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let bored = run(&block, &rod(0.0, 5.0, -5.0, 30.0, doc), BooleanOp::Subtract);
    for (r1, r2) in [(5.0, 5.0), (0.1, 10.0), (100.0, 100.0), (1.0, 100.0)] {
        let mut gaps: Vec<(f64, String)> = [1e-7, 1e-8, 1e-9, 1e-10]
            .into_iter()
            .map(|s| (res - s, format!("res - {s:e}")))
            .collect();
        gaps.push((
            ((r1 + r2) + res).next_down() - (r1 + r2),
            "one step under".into(),
        ));
        if r2 == 100.0 {
            gaps.push((0.0, "touch".into()));
        }
        for (g, label) in gaps {
            let d = r1 + r2 + g;
            let (a, b) = (rod(0.0, r1, 0.0, 10.0, doc), rod(d, r2, -5.0, 20.0, doc));
            let want = pi * (r1 * r1 * 10.0 + r2 * r2 * 20.0) - shared_area(r1, r2, d) * 10.0;
            for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("r {r1}:{r2} {label} {order}");
                assert_at_line(&union(x, y), want, 0.0, &what);
            }
        }
    }
    for s in [1e-7, 1e-8, 1e-9, 1e-10] {
        let g = res - s;
        let d = 3.0 - g;
        let inner = rod(d, 2.0, 5.0, 10.0, doc);
        let want = 8000.0 - pi * 25.0 * 20.0 + shared_area(5.0, 2.0, d) * 10.0;
        for (x, y, order) in [(&bored, &inner, "a b"), (&inner, &bored, "b a")] {
            let what = format!("bore res - {s:e} {order}");
            assert_at_line(&union(x, y), want, 0.0, &what);
        }
    }
}

/// Checks a union `body` of two free solids touching along a line (PF3356): two solids
/// sharing the line's edge of four fins, valid under `Contacts::Radial`, their volumes' sum
/// `sum` within `lens` (the sliver an overlap under the tolerance shares, read as a touch).
/// An overlap (`lens` past 0) is the neck between the two solids the line stands for,
/// collapsed into it: recorded as such with a bound no less than the lens (PF6251); a touch
/// or a gap removes nothing.
fn assert_at_line(body: &Brep, sum: f64, lens: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
    assert_eq!(
        body.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "{what}: edges of four fins"
    );
    contract(body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_neck(body, lens, what);
    let got = volume(body);
    assert!(
        (got - sum).abs() <= lens + 1e-9 * sum,
        "{what}: volume {got} against {sum}, lens {lens}"
    );
}

/// Checks what `body` records of the neck a union's touch line stands for (PF6251): where
/// the two solids overlap (`lens` past 0) the neck collapsed into the line, every record so
/// and their bounds summing to no less than the lens; else nothing removed.
fn assert_neck(body: &Brep, lens: f64, what: &str) {
    let removed = body.removed();
    if lens > 0.0 {
        assert!(
            !removed.is_empty() && removed.iter().all(|r| r.how == Removal::Collapsed),
            "{what}: {removed:?}"
        );
        let bound: f64 = removed.iter().map(|r| r.bound).sum();
        assert!(bound >= lens, "{what}: bound {bound} < lens {lens}");
    } else {
        assert!(removed.is_empty(), "{what}: {removed:?}");
    }
}

/// The volume two equal circles of radius `r`, centres `d` apart, share over height `h`: two
/// circular segments, `x = d / 2` from each centre, of half-chord `q = sqrt((r - x)(r + x))`
/// (no cancellation in `r^2 - x^2`), each `r^2 atan2(q, x) - x q`.
fn equal_lens(r: f64, d: f64, h: f64) -> f64 {
    let x = 0.5 * d;
    let q = ((r - x) * (r + x)).sqrt();
    2.0 * (r * r * scx_num::fmath::atan2(q, x) - x * q) * h
}

/// Checks a union `body` of two cylinders of radius `r` on parallel axes along z whose walls
/// cross (PF6232): one manifold solid, valid (`Contacts::Refused`), nothing removed, joined
/// along two distinct straight crossing lines `2 q` apart (`q` the lens's half-chord), and its
/// volume the exact union's `want` within a tenth of the `lens` it shares: the lens counted
/// twice (two solids, or one touching at a line) fails.
fn assert_crossed(body: &Brep, want: f64, lens: f64, q: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    assert!(body.edges().all(|e| e.fins().len() == 2), "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.removed().is_empty(), "{what}: {:?}", body.removed());
    let lines: Vec<Point3> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            } => Some(l.origin()),
            _ => None,
        })
        .collect();
    assert_eq!(lines.len(), 2, "{what}: crossing lines {lines:?}");
    let apart = scx_num::fmath::hypot(lines[0].x - lines[1].x, lines[0].y - lines[1].y);
    assert!(
        (apart - 2.0 * q).abs() <= 1e-6 * q,
        "{what}: lines {apart} apart, chord {}",
        2.0 * q
    );
    let got = volume(body);
    assert!(
        (got - want).abs() <= 0.1 * lens,
        "{what}: volume {got} against {want}, lens {lens}"
    );
}

/// Acid-4 stage 4's pair: two cylinders of radius 5 at x 26 and 35.99999, both z -30 to 30,
/// overlapping by the resolution as written (`1.0000000003e-5` in floats). A lens at the zone
/// is a true crossing (the 12-12 point touch-vs-crossing ruling and its PF3404 clarification,
/// PF6232; read as one touch by PF1179's reach, two solids at the summed volume, on main):
/// one solid joined along the two crossing lines `1.414e-2` apart, its volume the two
/// cylinders less their lens once, `9424.777955112526` (the lens `5.657e-6`), in both
/// orders. The same moved far from the origin, the overlap the zone to the float (the
/// rounding of the axes' offset is the closed form's), and at a coarser resolution, `1e-4`.
#[test]
fn acid_4_s_two_cylinders_overlapping_by_the_resolution_cross() {
    for (res, t) in [
        (1e-5, [0.0; 3]),
        (1e-5, [1000.0, -777.0, 333.0]),
        (1e-4, [0.0; 3]),
    ] {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap());
        let (xa, mut xb) = (26.0 + t[0], 36.0 - res + t[0]);
        while 10.0 - (xb - xa) < res {
            xb = xb.next_down();
        }
        let at = |x: f64| {
            made::cylinder(
                &frame([x, t[1], -30.0 + t[2]]),
                Length::from_mm(5.0),
                Length::from_mm(60.0),
                &doc,
            )
            .unwrap()
            .body
        };
        let (a, b) = (at(xa), at(xb));
        let d = xb - xa;
        let lens = equal_lens(5.0, d, 60.0);
        let want = core::f64::consts::PI * 25.0 * 120.0 - lens;
        let q = ((5.0 - 0.5 * d) * (5.0 + 0.5 * d)).sqrt();
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            let what = format!("res {res:e} at {t:?} overlap {:e} {order}", 10.0 - d);
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(x, y, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            assert_crossed(&body, want, lens, q, &what);
            assert!(body.removed().is_empty(), "{what}: {:?}", body.removed());
        }
    }
    // The stated closed form for the acid pair itself.
    let d = 35.99999 - 26.0;
    let v = core::f64::consts::PI * 25.0 * 120.0 - equal_lens(5.0, d, 60.0);
    assert!((v - 9424.777955112526).abs() <= 1e-9, "{v}");
}

/// Acid-4's pair held as NURBS nets (row PF8248), about the zone as the cylinders are: at the zone and
/// past it one valid solid less the lens once, under it two that touch along a line. With the seams on
/// that line and turned off it, in both orders, whether or not the operation may read the nets as the
/// cylinders they are.
#[test]
fn acid_4_s_pair_as_nets_touches_under_the_zone_and_crosses_from_it() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for x_axis in [[1.0, 0.0], [0.8178681931579774, 0.5754056122601738]] {
        let at = |x: f64| {
            let frame = Frame::new(
                Point3::new(x, 0.0, -30.0),
                Vec3::Z,
                Vec3::new(x_axis[0], x_axis[1], 0.0),
            )
            .unwrap();
            let (r, h) = (Length::from_mm(5.0), Length::from_mm(60.0));
            let made = made::cylinder(&frame, r, h, &doc).unwrap();
            scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body
        };
        for (zones, solids) in [(0.5, 2), (0.999, 2), (1.0, 1), (1.001, 1), (2.0, 1)] {
            let xb = 36.0 - zones * 1e-5;
            let (a, b) = (at(26.0), at(xb));
            let lens = equal_lens(5.0, xb - 26.0, 60.0);
            let sum = core::f64::consts::PI * 25.0 * 120.0;
            // a touch stands for the lens, which both solids then hold
            let want = if solids == 1 { sum - lens } else { sum };
            for plain in [false, true] {
                for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                    let what = format!("{zones} zones, x axis {x_axis:?}, plain {plain}, {order}");
                    let settings = Settings::new().with_geometry_promotion_disabled(plain);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let body = match boolean(x, y, BooleanOp::Union, &mut cx) {
                        Ok(done) => done.body,
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            continue;
                        }
                    };
                    let contacts = if solids == 1 {
                        Contacts::Refused
                    } else {
                        Contacts::Radial
                    };
                    let (n, got) = (
                        body.regions().filter(|r| r.is_solid()).count(),
                        volume(&body),
                    );
                    let near = (got - want).abs()
                        <= if solids == 1 {
                            0.1 * lens
                        } else {
                            lens + 1e-9 * sum
                        };
                    let valid = contract(&body, contacts);
                    if n != solids || !near || valid.is_err() {
                        wrong.push(format!(
                            "{what}: {n} solids, off by {:e}, lens {lens:e}, {valid:?}",
                            got - want
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The controls about the zone for acid-4's pair (PF6232): an overlap a hair under the zone
/// (`0.999` of it), half of it and an exact touch read as one touch (two solids sharing its
/// line's edge of four fins, D5), as a gap of the zone does; one and a half zones cross. Also
/// far from the origin.
#[test]
fn acid_4_s_overlaps_about_the_resolution_touch_under_it_and_cross_past_it() {
    let doc = Document::default();
    for t in [[0.0; 3], [1000.0, -777.0, 333.0]] {
        for depth in [0.999e-5, 0.5e-5, 0.0, -1e-5, 1.5e-5] {
            let (xa, xb) = (26.0 + t[0], 36.0 - depth + t[0]);
            let at = |x: f64| {
                made::cylinder(
                    &frame([x, t[1], -30.0 + t[2]]),
                    Length::from_mm(5.0),
                    Length::from_mm(60.0),
                    &doc,
                )
                .unwrap()
                .body
            };
            let (a, b) = (at(xa), at(xb));
            let d = xb - xa;
            let sum = core::f64::consts::PI * 25.0 * 120.0;
            let lens = if d < 10.0 {
                equal_lens(5.0, d, 60.0)
            } else {
                0.0
            };
            for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("at {t:?} overlap {:e} {order}", 10.0 - d);
                let body = run_named(x, y, &what);
                if depth > 1e-5 {
                    let q = ((5.0 - 0.5 * d) * (5.0 + 0.5 * d)).sqrt();
                    assert_crossed(&body, sum - lens, lens, q, &what);
                } else {
                    assert_at_line(&body, sum, lens, &what);
                }
            }
        }
    }
}

/// Acid-4's rods sunk into one another under the zone (PF6251), `0.999` and half of it: the
/// touch line stands for a lens past what the operands cannot tell apart, gone (Brett's 12-12
/// sub-resolution ruling) and never silently. The union's two solids meet along the line, the
/// neck between them collapsed into it; each difference is its operand whole, the groove the
/// other would cut unmade (the 12-14 PF4056 ruling, as the pin answers); each names the faces
/// beside the line ([`WarningKind::FeatureRemoved`]) and records a bound no less than the
/// lens's closed form. An exact touch (the walls the float apart, `d = 10`) removes nothing
/// and names nothing. Both orders.
#[test]
fn acid_4_s_rods_sunk_under_the_resolution_name_the_lens_they_lose() {
    let doc = Document::default();
    let at = |x: f64| {
        made::cylinder(
            &frame([x, 0.0, -30.0]),
            Length::from_mm(5.0),
            Length::from_mm(60.0),
            &doc,
        )
        .unwrap()
        .body
    };
    let whole = core::f64::consts::PI * 25.0 * 60.0;
    for depth in [0.999e-5, 0.5e-5, 0.0] {
        let (a, b) = (at(26.0), at(36.0 - depth));
        let d = 36.0 - depth - 26.0;
        let lens = if d < 10.0 {
            equal_lens(5.0, d, 60.0)
        } else {
            0.0
        };
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            for (op, how) in [
                (BooleanOp::Union, Removal::Collapsed),
                (BooleanOp::Subtract, Removal::Closed),
            ] {
                let what = format!("overlap {:e} {op:?} {order}", 10.0 - d);
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(x, y, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let body = &done.body;
                let named = done
                    .report
                    .warnings
                    .iter()
                    .filter(
                        |w| matches!(w.kind, WarningKind::FeatureRemoved { how: h } if h == how),
                    )
                    .count();
                let removed = body.removed();
                let bound: f64 = removed.iter().map(|r| r.bound).sum();
                if lens > 0.0 {
                    assert!(named > 0, "{what}: {:?}", done.report.warnings);
                    assert!(removed.iter().all(|r| r.how == how), "{what}: {removed:?}");
                    assert!(bound >= lens, "{what}: bound {bound} < lens {lens}");
                } else {
                    assert_eq!(named, 0, "{what}: {:?}", done.report.warnings);
                    assert!(removed.is_empty(), "{what}: {removed:?}");
                }
                let got = volume(body);
                if op == BooleanOp::Union {
                    assert_at_line(body, 2.0 * whole, lens, &what);
                } else {
                    // The operand whole, within the rounding of the mass.
                    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
                    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!(
                        (got - whole).abs() <= 1e-9 * whole,
                        "{what}: {got} against {whole}"
                    );
                }
            }
        }
    }
}

/// Checks the one record of `body`: a neck collapsed, its area no less than `area` and its
/// bound no less than `volume`, the lens's own, and the area no more than `loose` times it.
fn assert_bounds(body: &Brep, area: f64, volume: f64, loose: f64, what: &str) {
    let [r] = body.removed() else {
        panic!("{what}: {:?}", body.removed());
    };
    assert_eq!(r.how, Removal::Collapsed, "{what}");
    assert!(
        area <= r.area && r.area <= loose * area,
        "{what}: area {} against {area}",
        r.area
    );
    assert!(volume <= r.bound, "{what}: {} against {volume}", r.bound);
}

/// A record bounds the whole lens, not the line's piece of it (PF6251): one rod's top is
/// slanted 45 degrees down towards the other, so its wall stands higher either side of the
/// touch line than on it and the lens runs past the line's end. With `p` half the lens's arc
/// about the rod's axis, its side on the slanted rod is `2 r (p h + r (p - sin p))`, `h` the
/// line's length. The record reads the rod's whole height, `h + 2 r`. Both orders.
#[test]
fn a_neck_past_a_slanted_caps_end_is_bounded_whole() {
    let doc = Document::default();
    let (r, h) = (5.0, 20.0);
    let half = core::f64::consts::FRAC_1_SQRT_2;
    // The half space over the plane `z = h - (x - r)`.
    let over = made::block(
        &Frame::new(
            Point3::new(r - 30.0 * half, -30.0, h + 30.0 * half),
            Vec3::new(half, 0.0, half),
            Vec3::new(half, 0.0, -half),
        )
        .unwrap(),
        [60.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let slanted = run(&rod(0.0, r, 0.0, 40.0, doc), &over, BooleanOp::Subtract);
    for depth in [0.5e-5, 0.2e-5] {
        let d = 10.0 - depth;
        let other = rod(d, r, -10.0, 60.0, doc);
        let q = ((r - 0.5 * d) * (r + 0.5 * d)).sqrt();
        let p = scx_num::fmath::atan2(q, 0.5 * d);
        let area = 2.0 * r * (p * h + r * (p - q / r));
        for (x, y, order) in [(&slanted, &other, "a b"), (&other, &slanted, "b a")] {
            let what = format!("overlap {depth:e} {order}");
            // The volume: the square-ended lens, at least.
            assert_bounds(&union(x, y), area, equal_lens(r, d, h), 1.51, &what);
        }
    }
}

/// A record bounds a lens whose depth varies along its line (PF6251): one rod leans by
/// `4e-6` over its height, the overlap running from `5e-6` to `9e-6`. The lens's area and
/// volume are its sections' summed along the height (midpoints; the arc is concave and the
/// segment convex in the depth, so each sum is within `1e-6` of itself). Both orders.
#[test]
fn a_neck_deepening_along_its_line_is_bounded_whole() {
    let doc = Document::default();
    let (r, h, lean) = (5.0, 60.0, 4e-6 / 60.0);
    let (top, foot) = (9e-6, 5e-6);
    let straight = rod(0.0, r, 0.0, h, doc);
    let leaning = made::cylinder(
        &Frame::new(
            Point3::new(10.0 - foot, 0.0, 0.0),
            Vec3::new(-lean, 0.0, 1.0),
            Vec3::new(1.0, 0.0, lean),
        )
        .unwrap(),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body;
    let n = 2000;
    let (mut area, mut volume) = (0.0, 0.0);
    for i in 0..n {
        let s = foot + (top - foot) * (f64::from(i) + 0.5) / f64::from(n);
        let d = 10.0 - s;
        let q = ((r - 0.5 * d) * (r + 0.5 * d)).sqrt();
        let dz = h / f64::from(n);
        area += 2.0 * r * scx_num::fmath::atan2(q, 0.5 * d) * dz;
        volume += equal_lens(r, d, dz);
    }
    for (x, y, order) in [(&straight, &leaning, "a b"), (&leaning, &straight, "b a")] {
        let body = union(x, y);
        assert_bounds(
            &body,
            area * (1.0 - 1e-6),
            volume * (1.0 - 1e-6),
            1.5,
            order,
        );
    }
}

/// The area of the lens's side on one of two rods of radius `r`, `depth` into one another over
/// `h` of a common line.
fn side_area(r: f64, depth: f64, h: f64) -> f64 {
    let d = 2.0 * r - depth;
    let q = ((r - 0.5 * d) * (r + 0.5 * d)).sqrt();
    2.0 * r * scx_num::fmath::atan2(q, 0.5 * d) * h
}

/// A rod of radius 3 over the valley between rods 1 and 2 of [`row`], clear of both, whose box
/// meets both of theirs: a union with it takes the row apart at its lines and reads each again.
fn over_the_valley(doc: Document) -> Brep {
    let on = frame([5.0, 7.0, 0.0]);
    made::cylinder(&on, Length::from_mm(3.0), Length::from_mm(20.0), &doc)
        .unwrap()
        .body
}

/// The `i`th of a row of rods of radius 5 and height 20 along x, each `depth` into the next.
fn row(i: u8, depth: f64, doc: Document) -> Brep {
    rod(f64::from(i) * (10.0 - depth), 5.0, 0.0, 20.0, doc)
}

/// `body` with `r` noted, collapsed into the line `along`, or into none named.
fn noted(body: &Brep, r: Removed, along: Option<EdgeId>, doc: Document) -> Brep {
    let mut d = body.edit();
    match along {
        Some(e) => d.note_removed_along(r, piece_of(body, e), [e]),
        None => d.note_removed(r),
    }
    d.finish(&doc).unwrap().0
}

/// The straight edge `e` of `body`, end to end.
fn piece_of(body: &Brep, e: EdgeId) -> LinePiece {
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        panic!("{e}: no curve");
    };
    LinePiece::of(curve, *interval).unwrap()
}

/// The edges of four fins of `body`.
fn lines(body: &Brep) -> Vec<EdgeId> {
    let four = body.edges().filter(|e| e.fins().len() == 4);
    four.map(scx_brep::Edge::id).collect()
}

/// A union that takes an operand apart at its lines replaces the record of a line it reads
/// again, by the contact it came from and once (PF6251). Two rods touching exactly record
/// nothing, before and after a third body is united over their valley. A small neck the
/// operand records elsewhere, naming no line, stays as it is, though the exact line's own
/// figure (the rounding's) is near its area. A neck recorded on the line itself, which the step
/// reads as exact, stays with its bound. Both orders.
#[test]
fn an_exact_line_read_again_keeps_the_necks_recorded_beside_it() {
    let doc = Document::default();
    let clear = over_the_valley(doc);
    let pair = union(&row(0, 0.0, doc), &row(1, 0.0, doc));
    assert!(pair.removed().is_empty(), "{:?}", pair.removed());
    let line = lines(&pair);
    assert_eq!(line.len(), 1);
    // The areas an exact line's own rounding gives, a half of it, and a neck's of 5e-6.
    for area in [1e-6, 5e-7, 1e-4, side_area(5.0, 5e-6, 20.0)] {
        let small = Removed {
            how: Removal::Collapsed,
            area,
            bound: area * 1e-5,
            owed: None,
        };
        for along in [None, Some(line[0])] {
            let held = noted(&pair, small, along, doc);
            for (x, y, order) in [(&held, &clear, "a b"), (&clear, &held, "b a")] {
                let what = format!("area {area:e} on {along:?} {order}");
                let body = union(x, y);
                assert_eq!(body.removed(), [small], "{what}");
                assert_eq!(lines(&body).len(), 1, "{what}");
                let named = body.removed_along(0).count();
                assert_eq!(named, along.iter().count(), "{what}");
            }
        }
    }
    for (x, y) in [(&pair, &clear), (&clear, &pair)] {
        let body = union(x, y);
        assert!(body.removed().is_empty(), "{:?}", body.removed());
    }
}

/// Two necks of one area, one of them read again (PF6251): two rods 5e-6 into each other
/// record the neck on their line; the body records another of the very same figures that names
/// no line. United with a rod over the valley, the line's record is replaced by the step's and
/// the other stays: two, never one or three. So is a body saved and reloaded. Both orders.
#[test]
fn of_two_equal_necks_only_the_one_read_again_is_replaced() {
    let doc = Document::default();
    let depth = 5e-6;
    let clear = over_the_valley(doc);
    let pair = union(&row(0, depth, doc), &row(1, depth, doc));
    let area = side_area(5.0, depth, 20.0);
    assert_bounds(
        &pair,
        area,
        equal_lens(5.0, 10.0 - depth, 20.0),
        1.5,
        "pair",
    );
    assert_eq!(pair.removed_along(0).collect::<Vec<_>>(), lines(&pair));
    let own = pair.removed()[0];
    let held = noted(&pair, own, None, doc);
    let limits = scx_record::Limits::default();
    let saved = scx_record::encode(&held).unwrap();
    let back = scx_record::decode(&saved, &doc, limits).unwrap();
    for (held, what) in [(&held, "made"), (&back, "reloaded")] {
        for (x, y, order) in [(held, &clear, "a b"), (&clear, held, "b a")] {
            let body = union(x, y);
            let what = format!("{what} {order}: {:?}", body.removed());
            assert_eq!(body.removed().len(), 2, "{what}");
            assert!(body.removed().iter().all(|r| r.area >= area), "{what}");
            assert!(body.removed().contains(&own), "{what}");
            let named = (0..2).filter(|&i| body.removed_along(i).next().is_some());
            assert_eq!(named.count(), 1, "{what}");
        }
    }
}

/// `body`'s records of what may be missing at a filled neck's ends: those that name no contact.
fn ends_alone(body: &Brep) -> Vec<Removed> {
    let all = body.removed().iter().enumerate();
    all.filter(|&(i, _)| body.removed_on(i).is_none())
        .map(|(_, &r)| r)
        .collect()
}

/// `body`'s record of each neck that names a contact: that contact, on `on`'s z, and its area.
fn necks_at(body: &Brep, on: &Frame, what: &str) -> Vec<([f64; 2], f64)> {
    let mut out: Vec<([f64; 2], f64)> = Vec::new();
    for (i, r) in body.removed().iter().enumerate() {
        assert_eq!(r.how, Removal::Collapsed, "{what}");
        let Some(piece) = body.removed_on(i) else {
            continue;
        };
        let named: Vec<EdgeId> = body.removed_along(i).collect();
        assert!(!named.is_empty(), "{what}");
        for e in named {
            let on = piece.shared_with(&piece_of(body, e), 1e-5);
            assert!(on.is_some(), "{what}: edge {e} off its contact");
        }
        let [p, q] = piece.ends().map(|p| on.to_local(p).z);
        out.push(([p.min(q), p.max(q)], r.area));
    }
    out.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
    out
}

/// Checks `body`'s necks against `want`: each contact's ends along z and its depth, no other.
fn assert_necks(body: &Brep, want: &[([f64; 2], f64)], what: &str) {
    let got = necks_at(body, &frame([0.0; 3]), what);
    assert_eq!(got.len(), want.len(), "{what}: {got:?}");
    for ((at, area), (span, depth)) in got.iter().zip(want) {
        let off = (at[0] - span[0]).abs().max((at[1] - span[1]).abs());
        assert!(off <= 1e-9, "{what}: {at:?} against {span:?}");
        let least = side_area(5.0, *depth, span[1] - span[0]);
        // The bound reads the rods' whole height, 10, whatever is left of the line.
        let most = 1.5 * side_area(5.0, *depth, 10.0);
        assert!(
            least <= *area && *area <= most,
            "{what}: {area} against {least}"
        );
    }
}

/// Two pairs of rods in two height bands, `[0, 10]` and `[20, 30]`, their contacts on one
/// generator, one rod of each pair in each operand: each sunk by its own depth, or touching
/// exactly.
fn bands(low: f64, high: f64, turned: bool, doc: Document) -> Brep {
    let two = |x: [f64; 2]| {
        let [p, q] = [
            rod(x[0], 5.0, 0.0, 10.0, doc),
            rod(x[1], 5.0, 20.0, 10.0, doc),
        ];
        if turned { union(&q, &p) } else { union(&p, &q) }
    };
    let (a, b) = (two([0.0; 2]), two([10.0 - low, 10.0 - high]));
    if turned { union(&b, &a) } else { union(&a, &b) }
}

/// Two contacts on one generator are two (PF6251, t2's height bands): each record names its own
/// band's contact and edge alone, whichever pair is sunk and by how much. A block over one
/// band fills that contact. Past its rods' ends all its record goes; flush with them the filler
/// is not proved to hold the last of it, and a record of the ends alone, a fiftieth of its
/// bound at most, takes its place. The other's stays, read again. So on the body as made and saved and reloaded; both operand and height orders.
#[test]
fn two_contacts_on_one_generator_keep_their_own_records() {
    let doc = Document::default();
    let spans = [[0.0, 10.0], [20.0, 30.0]];
    for depths in [[5e-6, 0.0], [0.0, 5e-6], [8e-6, 3e-6], [3e-6, 8e-6]] {
        let want = |but: Option<usize>| -> Vec<([f64; 2], f64)> {
            let all = spans.into_iter().zip(depths).enumerate();
            all.filter(|&(i, (_, d))| d > 0.0 && Some(i) != but)
                .map(|(_, x)| x)
                .collect()
        };
        for turned in [false, true] {
            let what = format!("{depths:?} turned {turned}");
            let made = bands(depths[0], depths[1], turned, doc);
            assert_eq!(lines(&made).len(), 2, "{what}");
            assert_necks(&made, &want(None), &what);
            let saved = scx_record::encode(&made).unwrap();
            let limits = scx_record::Limits::default();
            let back = scx_record::decode(&saved, &doc, limits).unwrap();
            for (body, how) in [(&made, "made"), (&back, "reloaded")] {
                assert_necks(body, &want(None), &format!("{what} {how}"));
                for (i, span) in spans.into_iter().enumerate() {
                    let flush = slab([2.0, -2.0, span[0]], [6.0, 4.0, 10.0], doc);
                    let past = slab([2.0, -2.0, span[0] - 1.0], [6.0, 4.0, 12.0], doc);
                    for (x, y, order) in [
                        (body, &flush, "a b"),
                        (&flush, body, "b a"),
                        (body, &past, "a b past"),
                        (&past, body, "b a past"),
                    ] {
                        let what = format!("{what} {how} over {span:?} {order}");
                        let got = union(x, y);
                        assert_eq!(lines(&got).len(), 1, "{what}");
                        let solids = got.regions().filter(|r| r.is_solid()).count();
                        assert_eq!(solids, 3, "{what}");
                        assert_necks(&got, &want(Some(i)), &what);
                        let ends = ends_alone(&got);
                        let left = usize::from(depths[i] > 0.0 && !order.ends_with("past"));
                        assert_eq!(ends.len(), left, "{what}: {ends:?}");
                        let own = 1.5 * side_area(5.0, depths[i], 10.0) * 1e-5;
                        assert!(
                            ends.iter().all(|r| r.bound <= 0.02 * own),
                            "{what}: {ends:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A record goes only where all its contact is answered for (PF6251): two rods 5e-6 into each
/// other, a block over the lower half of their line. The lower half is in the solid; the upper
/// is read again no deeper than the line's own edge records, so nothing new is known of it. The
/// operand's record stays whole, its bound still one, on the edge left: the upper half alone.
/// So does the same record on two rods that touch exactly. Both orders.
#[test]
fn a_neck_half_filled_keeps_its_whole_record() {
    let doc = Document::default();
    let over = slab([2.0, -2.0, 0.0], [6.0, 4.0, 5.0], doc);
    let pair = |depth: f64| {
        union(
            &rod(0.0, 5.0, 0.0, 10.0, doc),
            &rod(10.0 - depth, 5.0, 0.0, 10.0, doc),
        )
    };
    let sunk = pair(5e-6);
    let own = sunk.removed()[0];
    let exact = pair(0.0);
    let exact = noted(&exact, own, Some(lines(&exact)[0]), doc);
    for (held, how) in [(&sunk, "sunk"), (&exact, "exact")] {
        for (x, y, order) in [(held, &over, "a b"), (&over, held, "b a")] {
            let what = format!("{how} {order}");
            let got = union(x, y);
            assert_eq!(got.removed(), [own], "{what}");
            let on = necks_at(&got, &frame([0.0; 3]), &what)[0].0;
            assert_eq!(on, [0.0, 10.0], "{what}");
            let left = lines(&got);
            assert_eq!(got.removed_along(0).collect::<Vec<_>>(), left, "{what}");
            assert_eq!(left.len(), 1, "{what}");
            let mut ends = piece_of(&got, left[0]).ends().map(|p| p.z);
            ends.sort_by(f64::total_cmp);
            assert_eq!(ends, [5.0, 10.0], "{what}");
        }
    }
}

/// A neck filled but for a gap keeps what the gap loses (PF6251, t2's `[0, 4]` and
/// `[4 + g, 10]`): two blocks over the line of two rods 5e-6 into each other, one after the
/// other. A gap past the resolution leaves the whole record; under it (the blocks then meet)
/// the figures left are no less than the lens over the gap. Both orders of the blocks.
#[test]
fn a_neck_filled_but_for_a_gap_answers_for_the_gap() {
    let doc = Document::default();
    let sunk = union(
        &rod(0.0, 5.0, 0.0, 10.0, doc),
        &rod(10.0 - 5e-6, 5.0, 0.0, 10.0, doc),
    );
    let own = sunk.removed()[0];
    for g in [0.5e-5, 3e-5, 0.1] {
        let low = slab([2.0, -2.0, 0.0], [6.0, 4.0, 4.0], doc);
        let high = slab([2.0, -2.0, 4.0 + g], [6.0, 4.0, 6.0 - g], doc);
        for (one, two, order) in [(&low, &high, "up"), (&high, &low, "down")] {
            let what = format!("gap {g:e} {order}");
            let got = union(&union(&sunk, one), two);
            let necks = got.removed().iter().filter(|r| r.how == Removal::Collapsed);
            let bound: f64 = necks.map(|r| r.bound).sum();
            let lost = equal_lens(5.0, 10.0 - 5e-6, g);
            assert!(bound >= lost, "{what}: {bound} against {lost}");
            if g > 1e-5 {
                assert!(got.removed().contains(&own), "{what}: {:?}", got.removed());
            }
        }
    }
}

/// Two necks on one piece of a line from different walls each keep their record (PF6251): two
/// rods 8e-6 into each other, and the same two moved to 3e-6. Each operand has a record of its
/// own on the line. Neither answers for the other, whichever is deeper. Both orders.
#[test]
fn necks_of_different_walls_on_one_line_each_keep_their_record() {
    let doc = Document::default();
    let pair = |depth: f64| {
        union(
            &rod(0.5 * depth, 5.0, 0.0, 10.0, doc),
            &rod(10.0 - 0.5 * depth, 5.0, 0.0, 10.0, doc),
        )
    };
    let (deep, thin) = (pair(8e-6), pair(3e-6));
    for (x, y, order) in [(&deep, &thin, "deep first"), (&thin, &deep, "thin first")] {
        let got = union(x, y);
        for own in [x, y].map(|b| b.removed()[0]) {
            assert!(
                got.removed().contains(&own),
                "{order}: {own:?} of {:?}",
                got.removed()
            );
        }
    }
}

/// The x of the axes of the cylinders at the edges `body`'s `i`th removed feature names, ascending,
/// each once.
fn axes_at(body: &Brep, i: usize) -> Vec<f64> {
    let faces = body
        .removed_along(i)
        .flat_map(|e| body.edge(e).unwrap().fins().map(|f| f.face));
    let mut out: Vec<f64> = faces
        .filter_map(|f| match body.face(f).unwrap().surface() {
            scx_surface::Surface::Cylinder(c) => Some(c.frame().origin().x),
            _ => None,
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// PF6251: the two necks of different walls on one line, taken apart again and again, each time
/// from the saved body: a rod over the valley, which fills neither. Both records stay every
/// time, so the bound is no less than the two necks' own, and one that names a contact names
/// edges between its own two rods alone. Both orders.
#[test]
fn necks_of_different_walls_read_again_from_a_saved_body_name_only_their_own() {
    let doc = Document::default();
    let at = |depth: f64| [0.5 * depth, 10.0 - 0.5 * depth];
    let pair = |depth: f64| {
        let [p, q] = at(depth).map(|x| rod(x, 5.0, 0.0, 10.0, doc));
        union(&p, &q)
    };
    let (deep, thin) = (pair(8e-6), pair(3e-6));
    let own = [(deep.removed()[0], at(8e-6)), (thin.removed()[0], at(3e-6))];
    let reload = |b: &Brep| {
        let saved = scx_record::encode(b).unwrap();
        scx_record::decode(&saved, &doc, scx_record::Limits::default()).unwrap()
    };
    let clear = over_the_valley(doc);
    for (x, y, order) in [(&deep, &thin, "deep first"), (&thin, &deep, "thin first")] {
        let mut body = union(x, y);
        for turn in 0..3 {
            let what = format!("{order} {turn}: {:?}", body.removed());
            let total: f64 = body.removed().iter().map(|r| r.bound).sum();
            assert!(total >= own[0].0.bound + own[1].0.bound, "{what}");
            for (r, axes) in &own {
                let i = body.removed().iter().position(|x| x == r).expect(&what);
                let named = axes_at(&body, i);
                assert!(named.is_empty() || named == axes, "{what}: {named:?}");
            }
            body = union(&reload(&body), &clear);
        }
    }
}

/// PF6251: two rods 5e-6 into each other, scaled and saved. The record is of the lens as it then
/// stands. A block over the line three times as wide as the figures gave before the scale does not
/// take the record away: the lens is twice that wide now, and half a width past it is not proved to
/// hold all of it. One far past it does. Both orders. (That a block the lens stands out of does not
/// hold it is `filled`'s own test: the union with such a sliver is a defect, records or none.)
#[test]
fn a_neck_scaled_with_its_body_is_filled_only_by_what_holds_it_now() {
    let doc = Document::default();
    let depth = 5e-6;
    let pair = union(&row(0, depth, doc), &row(1, depth, doc));
    for s in [2.0, 2000.0] {
        let up = scx_num::math::Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), s).unwrap();
        let mut d = pair.edit();
        d.transform(&up, &doc).unwrap();
        let scaled = d.finish(&doc).unwrap().0;
        let saved = scx_record::encode(&scaled).unwrap();
        let back = scx_record::decode(&saved, &doc, scx_record::Limits::default()).unwrap();
        let chord = s * (5.0 * depth).sqrt();
        for (held, how) in [(&scaled, "made"), (&back, "reloaded")] {
            let what = format!("{s} {how}");
            let area = s * s * side_area(5.0, depth, 20.0);
            let lens = s * s * s * equal_lens(5.0, 10.0 - depth, 20.0);
            assert_bounds(held, area, lens, 1.5, &what);
            assert!(held.removed_on(0).is_some(), "{what}");
            let own = held.removed()[0];
            for (half, holds) in [(1.5 * chord, false), (2.0 * s, true)] {
                let over = slab([2.0 * s, -half, -s], [6.0 * s, 2.0 * half, 22.0 * s], doc);
                for (x, y, order) in [(held, &over, "a b"), (&over, held, "b a")] {
                    let what = format!("{what} half {half} {order}");
                    let got = union(x, y);
                    let kept = got.removed().contains(&own);
                    assert_eq!(kept, !holds, "{what}: {:?}", got.removed());
                }
            }
        }
    }
}

/// The work of answering for an operand's necks is the union's (PF6251): it is in the report,
/// a budget of just that much is enough, and one unit less runs out of the operation's limit.
/// Two rods 5e-6 into each other under a block that fills their line.
#[test]
fn the_work_of_a_filled_neck_is_the_union_s() {
    let doc = Document::default();
    let sunk = union(
        &rod(0.0, 5.0, 0.0, 10.0, doc),
        &rod(10.0 - 5e-6, 5.0, 0.0, 10.0, doc),
    );
    let bare = {
        let mut d = sunk.edit();
        d.retain_removed(|_| false);
        d.finish(&doc).unwrap().0
    };
    let over = slab([2.0, -2.0, -1.0], [6.0, 4.0, 12.0], doc);
    let with = |a: &Brep, limit: u64| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, &over, BooleanOp::Union, &mut cx)
    };
    let limit = Settings::new().budget().limit();
    let work = with(&sunk, limit).unwrap().report.work;
    let least = with(&bare, limit).unwrap().report.work;
    assert!(work > least, "{work} against {least}");
    assert_eq!(with(&sunk, work).unwrap().report.work, work);
    let out = with(&sunk, work - 1).unwrap_err();
    assert!(
        matches!(out, scx_boolean::BooleanError::Exhausted { limit } if limit == work - 1),
        "{out:?}"
    );
}

/// Three rods in a row, each into the next, united in every order and then with a rod over the
/// first valley, which takes the row apart and reads both lines again (PF6251): the result
/// records two necks, each on its own line and of its own depth, whatever the order; three rods
/// touching exactly record none. Upright and 20 long, and 100 long about (1, 1, 1), the row
/// along (1, -1, 0): there the box of either line holds the other's middle, 10 away, and the
/// deeper neck's record must not hide the lesser.
#[test]
fn three_rods_in_a_row_record_each_neck_once_in_every_order() {
    let doc = Document::default();
    let up = frame([0.0; 3]);
    let slanted = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap();
    for (on, h, depths) in [
        (&up, 20.0, [5e-6, 5e-6]),
        (&up, 20.0, [0.0, 0.0]),
        (&slanted, 100.0, [8e-6, 3e-6]),
        (&slanted, 100.0, [3e-6, 8e-6]),
        (&slanted, 100.0, [0.0, 0.0]),
    ] {
        let along = |x: f64, y: f64, r: f64| {
            let at = Frame::new(
                on.to_world(Point3::new(x, y, 0.0)),
                on.z().as_vec(),
                on.x().as_vec(),
            )
            .unwrap();
            made::cylinder(&at, Length::from_mm(r), Length::from_mm(h), &doc)
                .unwrap()
                .body
        };
        let far = [0.0, 10.0 - depths[0], 20.0 - depths[0] - depths[1]];
        let clear = along(5.0, 7.0, 3.0);
        for [i, j, k] in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let at = |i: usize| along(far[i], 0.0, 5.0);
            let two = union(&at(i), &at(j));
            for (rods, side) in [(union(&two, &at(k)), "a"), (union(&at(k), &two), "b")] {
                let last = [union(&rods, &clear), union(&clear, &rods)];
                for (n, body) in core::iter::once(&rods).chain(&last).enumerate() {
                    let removed = body.removed();
                    let what = format!("{h} {depths:?} {i}{j}{k} {side} {n}: {removed:?}");
                    let lines = lines(body);
                    assert_eq!(lines.len(), 2, "{what}");
                    if depths == [0.0; 2] {
                        assert!(removed.is_empty(), "{what}");
                        continue;
                    }
                    assert_eq!(removed.len(), 2, "{what}");
                    let mut named = Vec::new();
                    for (i, r) in removed.iter().enumerate() {
                        let piece = body.removed_on(i).unwrap();
                        assert!((piece.length() - h).abs() <= 1e-9 * h, "{what}");
                        let x = on.to_local(piece.at(0.5 * h)).x;
                        let area = side_area(5.0, depths[usize::from(x > 10.0)], h);
                        assert!(area <= r.area && r.area <= 1.5 * area, "{what}: {area}");
                        named.extend(body.removed_along(i));
                    }
                    named.sort_unstable();
                    assert_eq!(named, lines, "{what}");
                }
            }
        }
    }
}

/// A gap of exactly the resolution between two cylinders is not closed (clause (e)): two
/// solids sharing the line's edge of four fins, at the summed volume.
#[test]
fn two_cylinders_the_resolution_apart_are_not_joined() {
    let doc = Document::default();
    let (a, b) = (
        rod(0.0, 5.0, 0.0, 10.0, doc),
        rod(10.0 + 1e-5, 5.0, -5.0, 20.0, doc),
    );
    let body = union(&a, &b);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2);
    contract(&body, Contacts::Radial).unwrap();
    assert!(body.removed().is_empty());
    let want = core::f64::consts::PI * 25.0 * 30.0;
    let got = volume(&body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// A free rod of radius 2 lying in a block's bore of radius 5 against its wall, `g` in from it
/// (PF2995, one cylinder inside the other): the line is the sole link between the rod and the
/// block, so two solids sharing its edge of four fins (PF3356; one solid, the crevice closed,
/// on line-join-3 to 13), in both orders.
#[test]
fn a_free_rod_in_a_bore_within_the_resolution_of_its_wall_shares_its_line() {
    let doc = Document::default();
    let block = made::block(
        &frame([-10.0, -10.0, 0.0]),
        [20.0, 20.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let bored = run(&block, &rod(0.0, 5.0, -5.0, 30.0, doc), BooleanOp::Subtract);
    let pi = core::f64::consts::PI;
    for g in [-9.99e-6, -5e-6, 0.0, 5e-6, 9e-6] {
        let d = 3.0 - g;
        let inner = rod(d, 2.0, 5.0, 10.0, doc);
        // The rod's part in the bore, and the block less the bore.
        let (sum, part) = (
            8000.0 - pi * 25.0 * 20.0 + pi * 4.0 * 10.0,
            shared_area(5.0, 2.0, d),
        );
        // An overlap reads as a touch: the rod's sliver past the bore's wall, at most.
        let lens = (pi * 4.0 - part) * 10.0;
        for (x, y, order) in [(&bored, &inner, "a b"), (&inner, &bored, "b a")] {
            let what = format!("g {g:e} {order}");
            assert_at_line(&union(x, y), sum, lens, &what);
        }
    }
}

/// Two touching pins r 0.07 tilted together about y by `t` (axes `(sin t, 0, cos t)`, square
/// caps at z -0.14), each joined to the block `[-2, 2]^2 x [0, 1]` through its bottom in turn
/// (linejoin review 3): the block's bottom cuts each pin in an ellipse, and the crevice
/// between the pins is closed up to that face, one solid. At 0.5 the second union was
/// `Defect(LooseSection)`: the mouth line on the first pin was clipped by its face's uv box,
/// past where it leaves the face through the ellipse.
#[test]
fn touching_pins_tilted_through_a_blocks_face_join_into_one_solid() {
    let doc = Document::default();
    let r = 0.07;
    for t in [0.2_f64, 0.3, 0.5] {
        let axis = Vec3::new(scx_num::fmath::sin(t), 0.0, scx_num::fmath::cos(t));
        let mut body = made::block(
            &frame([-2.0, -2.0, 0.0]),
            [4.0, 4.0, 1.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        for y in [-r, r] {
            let on =
                Frame::new(Point3::new(1.5, y, -0.14), axis, Vec3::new(0.0, 1.0, 0.0)).unwrap();
            let pin = made::cylinder(&on, Length::from_mm(r), Length::from_mm(0.3), &doc)
                .unwrap()
                .body;
            body = union(&body, &pin);
        }
        let disc = core::f64::consts::PI * r * r;
        assert_joined(
            &body,
            16.0 + 2.0 * disc * 0.14 / scx_num::fmath::cos(t),
            &format!("tilt {t}"),
        );
    }
}

/// Two touching pins r 0.07 tilted together about x by `t` (axes `(0, sin t, cos t)`, side by
/// side along y, their axes `2r / cos t` apart there so the walls touch), each joined to the
/// block `[-2, 2]^2 x [0, 1]` through its bottom in turn (linejoin review 4): the touch line
/// runs up the block's bottom's slope, and the crevice is closed up to that face, one solid.
/// From about 0.87 each pin's top cap dips below the block's bottom too, so the pin's part
/// outside the block is clipped by both caps ([`tilted_pin_below`]); the pin builds the same
/// volumes. From 0.7 to 0.86 pin 2's section of the block's face is cut at the touch vertex
/// between the mouth's feet, the two walls' curves stand 1.3 zones apart there with their
/// directions crossed, and the walk orders them by where they stand, proved a lens by the
/// opened pair (line-join-12); the block's face between the feet and the touch, and pin 2's
/// wall sliver it bounds, go with the closed crevice, their area in its removal. Mirrored
/// (-0.7 to -0.86) the two walls end on different curves (pin 1's rim, pin 2's own section of
/// the block's face), so they are no strip; pin 2's wall is read as one place with pin 1's by
/// its inside point before the seeds (line-join-13), where it was `Defect(Seeds)`.
#[test]
fn touching_pins_tilted_across_their_touch_through_a_blocks_face_join_into_one_solid() {
    let doc = Document::default();
    let r = 0.07;
    for t in [
        0.3_f64, 0.5, 0.68, 0.7, 0.76, 0.8, 0.86, 0.88, 0.9, -0.5, -0.7, -0.76, -0.8, -0.86, -0.9,
        1.0,
    ] {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        let axis = Vec3::new(0.0, s, c);
        let mut body = made::block(
            &frame([-2.0, -2.0, 0.0]),
            [4.0, 4.0, 1.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        for y in [-r / c, r / c] {
            let on =
                Frame::new(Point3::new(1.5, y, -0.14), axis, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let pin = made::cylinder(&on, Length::from_mm(r), Length::from_mm(0.3), &doc)
                .unwrap()
                .body;
            body = run_named(&body, &pin, &format!("tilt {t}"));
        }
        assert_joined(
            &body,
            16.0 + 2.0 * tilted_pin_below(r, 0.14, 0.3, t),
            &format!("tilt {t}"),
        );
        // The closed crevice's area, roof and all, is reported.
        assert!(
            body.removed()
                .iter()
                .all(|x| x.area > 0.0 && x.area.is_finite()),
            "tilt {t}: {:?}",
            body.removed()
        );
    }
}

/// The volume below `z = 0` of a cylinder of radius `r` and length `h` whose axis leans `t`
/// from z, its bottom cap's centre at depth `depth`: over the disc, each line along the axis
/// is `(depth + v sin |t|) / cos t` long below the plane (`v` across the disc, toward the
/// lean), up to the length `h`, past which the top cap dips below the plane too.
fn tilted_pin_below(r: f64, depth: f64, h: f64, t: f64) -> f64 {
    let (s, c) = (scx_num::fmath::sin(t.abs()), scx_num::fmath::cos(t));
    let full = depth / c * core::f64::consts::PI * r * r;
    // The `v` past which a line runs the whole length `h` below the plane.
    let v = (h * c - depth) / s;
    if v >= r {
        return full;
    }
    let w = (r * r - v * v).sqrt();
    let segment = r * r * scx_num::fmath::acos(v / r) - v * w;
    let moment = 2.0 / 3.0 * w * w * w;
    full - s / c * (moment - v * segment)
}

/// A block `at` of `size`.
fn slab(at: [f64; 3], size: [f64; 3], doc: Document) -> Brep {
    made::block(&frame(at), size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

/// The unions of `bodies` in turn, left to right.
fn in_turn(bodies: &[&Brep]) -> Brep {
    let (first, rest) = bodies.split_first().unwrap();
    rest.iter()
        .fold((*first).clone(), |acc, b| run_named(&acc, b, "in turn"))
}

/// Two pins of radius 0.07 standing through a block's bottom, touching side by side (walls
/// `g` apart), united in every order (PF3407; crevice-review-1 (c)). The crevice is closed
/// whichever comes first: the pins united first share their line (two solids, D5), and the
/// block then joins the line's sides elsewhere, so that union closes it as the block-first
/// order does. Main kept the four-fin edge in every order; line-join-14 closed it only where
/// the block came before the second pin (the edge left, Full failing, after `p1 u p2`).
#[test]
fn pins_united_first_then_their_block_close_the_crevice_in_every_order() {
    let doc = Document::default();
    let r = 0.07;
    for g in [-5e-6, 0.0, 5e-6] {
        let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
        let pin = |y: f64| {
            made::cylinder(
                &frame([1.5, y, -0.14]),
                Length::from_mm(r),
                Length::from_mm(0.3),
                &doc,
            )
            .unwrap()
            .body
        };
        let (p1, p2) = (pin(-r), pin(r + g));
        let want = 16.0 + core::f64::consts::PI * 2.0 * r * r * 0.14
            - shared_area(r, r, 2.0 * r + g) * 0.14;
        let pair = union(&p1, &p2);
        assert_at_line(
            &pair,
            2.0 * core::f64::consts::PI * r * r * 0.3,
            shared_area(r, r, 2.0 * r + g) * 0.3,
            &format!("g {g:e} p1 u p2"),
        );
        for (what, body) in [
            ("blk p1 p2", in_turn(&[&blk, &p1, &p2])),
            ("(p1 u p2) u blk", union(&pair, &blk)),
            ("blk u (p1 u p2)", union(&blk, &pair)),
            ("p2 p1 blk", in_turn(&[&p2, &p1, &blk])),
        ] {
            assert_joined(&body, want, &format!("g {g:e} {what}"));
        }
    }
}

/// A pin on each of two blocks set apart, the pins touching side by side: their union is two
/// solids sharing the line (D5, the line the sole link). A third block under both then joins
/// the two sides elsewhere: the union closes the crevice (one solid, Full clean), as the
/// bridge-first order does, at the same volume (PF3407; crevice-review-1 P4).
#[test]
fn a_bridge_under_two_pinned_blocks_closes_their_pins_crevice() {
    let doc = Document::default();
    let pin = |y: f64| {
        made::cylinder(
            &frame([1.5, y, 0.5]),
            Length::from_mm(0.1),
            Length::from_mm(1.5),
            &doc,
        )
        .unwrap()
        .body
    };
    let (p1, p2) = (pin(-0.1), pin(0.1));
    let b1 = slab([-2.0, -2.0, 0.0], [4.0, 1.85, 1.0], doc);
    let b2 = slab([-2.0, 0.15, 0.0], [4.0, 1.85, 1.0], doc);
    let bridge = slab([-2.0, -2.0, -0.5], [4.0, 4.0, 0.6], doc);
    let (a, b) = (in_turn(&[&b1, &p1]), in_turn(&[&b2, &p2]));
    let apart = union(&a, &b);
    assert_eq!(apart.regions().filter(|r| r.is_solid()).count(), 2, "apart");
    assert_eq!(apart.edges().filter(|e| e.fins().len() == 4).count(), 1);
    contract(&apart, Contacts::Radial).unwrap();
    let first = in_turn(&[&b1, &b2, &bridge, &p1, &p2]);
    let want = volume(&first);
    assert_joined(&first, want, "bridge first");
    for (what, body) in [
        ("then bridge", union(&apart, &bridge)),
        ("bridge u", union(&bridge, &apart)),
    ] {
        assert_joined(&body, want, what);
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got} against {want}"
        );
    }
}

/// Two pins united first share their line (D5); a block that cuts the first pin only, its
/// box reaching the second's, joins nothing of the second: the line is still the sole link,
/// so two solids at the edge of four fins in both orders (PF3407: asked a part at a time, the
/// same rule decides).
#[test]
fn a_block_on_one_of_two_pins_keeps_their_line() {
    let doc = Document::default();
    let r = 0.07;
    let pin = |y: f64| {
        made::cylinder(
            &frame([1.5, y, -0.14]),
            Length::from_mm(r),
            Length::from_mm(0.3),
            &doc,
        )
        .unwrap()
        .body
    };
    let pair = union(&pin(-r), &pin(r));
    let q = slab([1.0, -0.3, -0.1], [0.44, 0.3, 0.2], doc);
    for (what, body) in [
        ("pair u q", union(&pair, &q)),
        ("q u pair", union(&q, &pair)),
    ] {
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
        assert_eq!(
            body.edges().filter(|e| e.fins().len() == 4).count(),
            1,
            "{what}"
        );
        contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    }
}

/// A pin of radius 0.07 standing in a block's bottom at `[1.5, y]`, from `z` up by `h`.
fn pin_at(y: f64, z: f64, h: f64, doc: Document) -> Brep {
    made::cylinder(
        &frame([1.5, y, z]),
        Length::from_mm(0.07),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

/// Two pins standing through a block's bottom, apart, and a third hanging below the block
/// between them, touching each along a line (walls `g` apart): the block joins the two
/// standing pins, but nothing joins the hanging one to them but the lines, so the union keeps
/// both as edges of four fins (two solids, D5) in every order (crevice-review-2 FIX 1). On
/// PF3407 as first built, the pins united first and then the block closed one line and kept
/// the other (one solid, Full failing): the first part's own four-fin edge was read as
/// joining the hanging pin to the rest.
#[test]
fn a_pin_below_a_block_touching_two_pins_in_it_keeps_both_lines_in_every_order() {
    let doc = Document::default();
    let (pi, r) = (core::f64::consts::PI, 0.07);
    for g in [0.0, 5e-6] {
        let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
        let p1 = pin_at(-2.0 * r - g, -0.14, 0.3, doc);
        let p3 = pin_at(2.0 * r + g, -0.14, 0.3, doc);
        let q2 = pin_at(0.0, -0.5, 0.4, doc);
        let lens = shared_area(r, r, 2.0 * r + g);
        let want = 16.0 + 0.14 * 2.0 * pi * r * r + 0.4 * pi * r * r - 2.0 * 0.04 * lens;
        let hung = union(&union(&p1, &q2), &p3);
        for (what, body) in [
            ("blk p1 p3 q2", in_turn(&[&blk, &p1, &p3, &q2])),
            ("blk p1 q2 p3", in_turn(&[&blk, &p1, &q2, &p3])),
            ("((p1 u q2) u p3) u blk", union(&hung, &blk)),
            ("blk u ((p1 u q2) u p3)", union(&blk, &hung)),
        ] {
            let what = format!("g {g:e} {what}");
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
            assert_eq!(
                body.edges().filter(|e| e.fins().len() == 4).count(),
                2,
                "{what}"
            );
            assert!(body.removed().is_empty(), "{what}: {:?}", body.removed());
            contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
            let got = volume(&body);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{what}: volume {got} against {want}"
            );
        }
    }
}

/// Three pins in a row standing through a block's bottom, each touching the next (walls `g`
/// apart), united first (two lines, three solids) and then with the block: both crevices
/// close, one solid, Full clean, as the block-first order (crevice-review-2 FIX 2). The middle
/// pin's wall, split along both lines, is one face again in its part, so each line lies
/// inside a face or on its seam, as a pin's own; split, neither mouth lay on one face and the
/// union kept both four-fin edges.
#[test]
fn three_pins_in_a_row_united_first_then_their_block_close_both_crevices() {
    let doc = Document::default();
    let (pi, r) = (core::f64::consts::PI, 0.07);
    for g in [0.0, 5e-6] {
        let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
        let p1 = pin_at(-2.0 * r - g, -0.14, 0.3, doc);
        let p2 = pin_at(0.0, -0.14, 0.3, doc);
        let p3 = pin_at(2.0 * r + g, -0.14, 0.3, doc);
        let want = 16.0 + 0.14 * (3.0 * pi * r * r - 2.0 * shared_area(r, r, 2.0 * r + g));
        let p13 = union(&p1, &p3);
        for (what, body) in [
            ("blk p1 p2 p3", in_turn(&[&blk, &p1, &p2, &p3])),
            (
                "((p1 u p2) u p3) u blk",
                union(&union(&union(&p1, &p2), &p3), &blk),
            ),
            (
                "blk u ((p1 u p2) u p3)",
                union(&blk, &union(&union(&p1, &p2), &p3)),
            ),
            (
                "(p1 u (p2 u p3)) u blk",
                union(&union(&p1, &union(&p2, &p3)), &blk),
            ),
            ("((p1 u p3) u p2) u blk", union(&union(&p13, &p2), &blk)),
        ] {
            assert_joined(&body, want, &format!("g {g:e} {what}"));
        }
    }
}

/// An operand that carries closed crevices of its own (two pins in a small block, a third
/// pin touching the second, free: D5) taken apart for a union with a block over all three
/// pins: its records come once in the result, as when its first part and the block come in
/// turn (crevice-review-2 FIX 3; PF3407 as first built listed them again with every part).
#[test]
fn an_operand_taken_apart_carries_its_records_once() {
    let doc = Document::default();
    let (r, pi) = (0.07, core::f64::consts::PI);
    let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
    let s = slab([1.0, -0.5, -0.5], [1.0, 1.0, 0.1], doc);
    let x = in_turn(&[
        &s,
        &pin_at(-r, -0.6, 0.76, doc),
        &pin_at(r, -0.6, 0.76, doc),
    ]);
    let p3 = pin_at(3.0 * r, -0.14, 0.3, doc);
    let a = union(&x, &p3);
    assert_eq!(a.regions().filter(|r| r.is_solid()).count(), 2);
    let turn = in_turn(&[&x, &blk, &p3]);
    // The areas: a record's bound counts what the walls beside its film add, and which walls are
    // beside it goes with the order (PF7541), a pin touching the film's rod along its rim or not.
    let area = |b: &Brep| b.removed().iter().map(|r| r.area).sum::<f64>();
    let zone = doc.resolution().zone().mm();
    for (what, body) in [("A u blk", union(&a, &blk)), ("blk u A", union(&blk, &a))] {
        assert_joined(&body, volume(&turn), what);
        assert_eq!(body.removed().len(), turn.removed().len(), "{what}");
        assert!(
            (area(&body) - area(&turn)).abs() <= 1e-3 * area(&turn),
            "{what}: area {} against {}",
            area(&body),
            area(&turn)
        );
        // A film between two touching pins has the other pin for a wall, read over all of the pins
        // above the small block, z -0.4 to 0.16: on each side an arc within 8 zones of touching, the
        // two no longer than `pi (8 zone r)^(1/2)`. Past that only the zones' share of the radius.
        let beside = pi * (8.0 * zone * r).sqrt() * 0.56;
        for gone in body.removed().iter().chain(turn.removed()) {
            let least = gone.area * zone;
            let most = (least + beside * zone) * (1.0 + 16.0 * zone / r);
            assert!(
                gone.bound >= least && gone.bound <= most,
                "{what}: {gone:?}, at most {most}"
            );
        }
    }
}

/// Three pins of radius 0.07 in a row through a block's bottom, walls 5e-6 apart, the outer
/// two united first (apart), then the middle pin (touching both: one union holds both
/// lines), then the block: the step that closes both crevices records each with its own
/// bound, two records as in turn, and the summed bound covers the volume the closing adds
/// (crevice-review-3 FIX 2: one record, its bound under the added volume, when both
/// crevices' pieces were read as the first pair's).
#[test]
fn one_step_closing_two_crevices_records_each() {
    let doc = Document::default();
    let (pi, r, g) = (core::f64::consts::PI, 0.07, 5e-6);
    let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
    let p1 = pin_at(-2.0 * r - g, -0.14, 0.3, doc);
    let p2 = pin_at(0.0, -0.14, 0.3, doc);
    let p3 = pin_at(2.0 * r + g, -0.14, 0.3, doc);
    let want = 16.0 + 0.14 * (3.0 * pi * r * r - 2.0 * shared_area(r, r, 2.0 * r + g));
    let turn = in_turn(&[&blk, &p1, &p2, &p3]);
    for (what, body) in [
        ("blk p1 p2 p3", turn.clone()),
        (
            "((p1 u p3) u p2) u blk",
            union(&union(&union(&p1, &p3), &p2), &blk),
        ),
    ] {
        assert_joined(&body, want, what);
        assert_eq!(body.removed().len(), 2, "{what}: {:?}", body.removed());
        let bound: f64 = body.removed().iter().map(|r| r.bound).sum();
        assert!(volume(&body) - want <= bound, "{what}: bound {bound}");
    }
}

/// A pin of radius 0.07 united first with a small block it touches along a line (walls
/// 5e-6 apart, free: two solids, D5), then a block both stand in, then two more pins in a
/// row: every step builds (crevice-review-3 FIX 1: the block's face beside the pin, split
/// along the line and merged again in its part, made `blk u (p3 u q)` refuse,
/// Defect(Build)). The pin's two-cylinder crevices close as in turn; the plane-cylinder
/// line inside the taken-apart operand is kept as an edge of four fins, as before PF3407's
/// merge (Radial-valid; closing it there is PF3407's open limit, 88).
#[test]
fn a_pin_and_a_block_beside_it_united_first_then_their_block_builds() {
    let doc = Document::default();
    let (r, g) = (0.07, 5e-6);
    let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
    let p1 = pin_at(-2.0 * r - g, -0.14, 0.3, doc);
    let p2 = pin_at(0.0, -0.14, 0.3, doc);
    let p3 = pin_at(2.0 * r + g, -0.14, 0.3, doc);
    let q = slab(
        [1.5 + r + 5e-6, 2.0 * r + g - 0.05, -0.14],
        [0.1, 0.1, 0.3],
        doc,
    );
    let p3q = union(&p3, &q);
    assert_eq!(p3q.regions().filter(|r| r.is_solid()).count(), 2);
    for (what, body) in [
        ("blk u p3q", union(&blk, &p3q)),
        ("p3q u blk", union(&p3q, &blk)),
        ("blk p3q p2 p1", in_turn(&[&blk, &p3q, &p2, &p1])),
    ] {
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
        contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    }
}

/// Three pins united in a row first (two lines, three solids), then a block over them, the
/// pins second: each pin face the union keeps (every one reaching below the block) is named
/// by an origin in the result, the middle pin's wall face that its part's merge absorbed
/// too (crevice-review-3 FIX 3: the merge's `took` reached only the first operand's parts).
#[test]
fn a_second_operand_taken_apart_names_every_face_it_keeps() {
    use scx_brep::{Entity, Operand, Origin};
    let doc = Document::default();
    let r = 0.07;
    let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
    let pins = union(
        &union(
            &pin_at(-2.0 * r, -0.14, 0.3, doc),
            &pin_at(0.0, -0.14, 0.3, doc),
        ),
        &pin_at(2.0 * r, -0.14, 0.3, doc),
    );
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&blk, &pins, BooleanOp::Union, &mut cx).unwrap();
    let named: std::collections::BTreeSet<scx_brep::FaceId> = done
        .changes
        .faces
        .created
        .iter()
        .flat_map(|(_, o)| o.iter().copied())
        .filter_map(|o| match o {
            Origin::Operand(k, Entity::Face(f)) if k == Operand::from_raw(1) => Some(f),
            _ => None,
        })
        .collect();
    for f in pins.faces() {
        let below = f.bounding_box().is_some_and(|b| b.min().z < -1e-3);
        assert!(!below || named.contains(&f.id()), "{:?} unnamed", f.id());
    }
}

/// A block beside one of two touching pins, touching it along a plane-cylinder line, the
/// three united first (`(W u p1) u p2`: three solids, two lines), then a block they all stand
/// in: every origin the result's faces name is a face of its operand, the block's faces as
/// operand 1 and the pins' and the side block's as the edited body's own (PF3531,
/// crevice-review-3 D3: a part of the first operand taken as a step's tool named its faces
/// by its own ids, read against the step's body, so one face came out as the block's
/// `FaceId(17)`, which the block does not have).
#[test]
fn a_first_operand_taken_apart_names_only_its_operands_faces() {
    use scx_brep::{Entity, Operand, Origin};
    let doc = Document::default();
    let r = 0.07;
    let blk = slab([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0], doc);
    let w = slab([1.3, -1.0, -0.14], [0.4, 1.0 - 2.0 * r, 0.3], doc);
    let a = union(
        &union(&w, &pin_at(-r, -0.14, 0.3, doc)),
        &pin_at(r, -0.14, 0.3, doc),
    );
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&a, &blk, BooleanOp::Union, &mut cx).unwrap();
    let mut seen = 0;
    for (id, origins) in &done.changes.faces.created {
        for o in origins {
            let ok = match *o {
                Origin::Operand(k, Entity::Face(f)) => {
                    k == Operand::from_raw(1) && blk.face(f).is_some()
                }
                Origin::Face(f) => a.face(f).is_some(),
                Origin::Free => true,
                _ => false,
            };
            assert!(ok, "{id:?}: {o:?} names no face of its operand");
            seen += 1;
        }
    }
    assert!(seen > 0);
}

/// A frame for a scene: a rotation `m` (rows) and an origin `o`, so a scene is built the same
/// in the axis frame and turned and moved far off (where rounding is 1e-11).
struct Placed {
    m: [[f64; 3]; 3],
    o: [f64; 3],
}

impl Placed {
    /// The axis frame.
    const AXES: Self = Self {
        m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        o: [0.0; 3],
    };

    /// Turned 0.7 about (1, 2, 3) and moved to (1e5, -1e5, 1e5).
    fn far() -> Self {
        let n = 14f64.sqrt();
        let k = [1.0 / n, 2.0 / n, 3.0 / n];
        let (c, s) = (scx_num::fmath::cos(0.7), scx_num::fmath::sin(0.7));
        let kx = [[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]];
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = if i == j { c } else { 0.0 } + (1.0 - c) * k[i] * k[j] + s * kx[i][j];
            }
        }
        Self {
            m,
            o: [1e5, -1e5, 1e5],
        }
    }

    fn turn(&self, v: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|i| self.m[i][0] * v[0] + self.m[i][1] * v[1] + self.m[i][2] * v[2])
    }

    fn frame(&self, at: [f64; 3]) -> Frame {
        let (p, z, x) = (
            self.turn(at),
            self.turn([0.0, 0.0, 1.0]),
            self.turn([1.0, 0.0, 0.0]),
        );
        Frame::new(
            Point3::new(self.o[0] + p[0], self.o[1] + p[1], self.o[2] + p[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    fn block(&self, at: [f64; 3], size: [f64; 3]) -> Brep {
        made::block(
            &self.frame(at),
            size.map(Length::from_mm),
            &Document::default(),
        )
        .unwrap()
        .body
    }

    fn cylinder(&self, at: [f64; 3], r: f64, h: f64) -> Brep {
        made::cylinder(
            &self.frame(at),
            Length::from_mm(r),
            Length::from_mm(h),
            &Document::default(),
        )
        .unwrap()
        .body
    }
}

/// The cylinder beside the block's face at gaps of the resolution either way, and two
/// cylinders side by side the resolution apart, offset along their axes, turned and moved far
/// off as in the axis frame: two solids sharing the line's edge of four fins (D5), in both
/// orders. Far off the contact line stands the resolution plus the copy's rounding (1.6e-11)
/// off the face that keeps it as a slit, past the writer's reach; it records that certified
/// distance and is fitted, as a loops writer records any edge it finds off a face within
/// the coincidence (PF606). Main refused all six `Unsupported(NonManifold)` far off.
#[test]
fn line_contacts_the_resolution_off_share_their_line_far_off() {
    for place in [Placed::AXES, Placed::far()] {
        for g in [-1e-5, 1e-5] {
            let block = place.block([-10.0, -10.0, -10.0], [10.0, 20.0, 30.0]);
            let c = place.cylinder([5.0 + g, 0.0, 0.0], R, H);
            for (x, y, order) in [(&block, &c, "a b"), (&c, &block, "b a")] {
                let what = format!("{:?} face g {g:e} {order}", place.o);
                let body = union(x, y);
                assert_at_line(&body, exact(0.0), exact(0.0) - exact(g), &what);
                assert_line_near(&body, &what);
            }
        }
        let g = 1e-5;
        let (a, b) = (
            place.cylinder([0.0, 0.0, 0.0], R, H),
            place.cylinder([2.0 * R + g, 0.0, 5.0], R, H),
        );
        let sum = 2.0 * core::f64::consts::PI * R * R * H;
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            let what = format!("{:?} side by side {order}", place.o);
            let body = union(x, y);
            assert_at_line(&body, sum, 0.0, &what);
            assert_line_near(&body, &what);
        }
    }
}

/// The four-fin edge of `body` records no more than the resolution and the rounding of a
/// copy far off: its gap, not a search's width past it.
fn assert_line_near(body: &Brep, what: &str) {
    for e in body.edges().filter(|e| e.fins().len() == 4) {
        let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        assert!(acc <= 1e-5 + 1e-9, "{what}: the line records {acc:e}");
    }
}

/// `body` with the edges where `tool`'s faces cross it imprinted: a user's split.
fn split_by(body: &Brep, tool: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::imprint(body, tool, scx_boolean::Imprint::Edges, &mut cx)
        .unwrap()
        .body
}

/// The edges of `body` between two faces on one surface: a user's split kept.
fn splits(body: &Brep) -> usize {
    body.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().filter_map(|f| body.face(f.face)).collect();
            matches!(faces.as_slice(), [a, b] if a.id() != b.id() && a.surface() == b.surface())
        })
        .count()
}

/// A rod of radius 0.5 lying along a block's face `x = 0.5` (an exact line touch), a bridge
/// over both: the union closes the crevice (PF3404, PF3407). Here the user first split the
/// face along the touch line (as long as the rod, or past its end), or across it
/// (PF3561, PF3562; crevice-review-4 `SP B4 par`, `SP B4 perp`). The split face closes the
/// crevice as the unsplit one does, in every order, in the axis frame and far off: one solid,
/// Full clean, the exact volume within the closed crevice's bound; the rod and the block
/// alone still share the line (D5). The split's pieces off the closed strip are kept. Main
/// kept the four-fin edge in one solid (along) or refused `Defect(Build)` far off (across).
#[test]
fn a_crevice_along_a_face_the_user_split_closes_in_every_order() {
    let r = 0.5;
    // The rod's disc within the bridge's width |y| <= 0.2.
    let band = 4.0 * (0.1 * 0.21f64.sqrt() + 0.125 * scx_num::fmath::asin(0.4));
    for place in [Placed::AXES, Placed::far()] {
        for (lh, bz) in [(2.0, 1.9), (1.5, 1.4)] {
            let rod = place.cylinder([0.0, 0.0, 0.0], r, lh);
            let side = place.block([0.5, -1.0, 0.0], [1.0, 2.0, 2.0]);
            let bridge = place.block([-1.2, -0.2, bz], [2.2, 0.4, 0.5]);
            let pi = core::f64::consts::PI;
            let alone = pi * r * r * lh + 4.0;
            let want = alone + 0.44 - 0.5 * 0.4 * (2.0 - bz).min(0.5) - band * (lh - bz);
            for (how, cut) in [
                ("along", place.block([0.4, 0.0, -1.0], [2.0, 3.0, 4.0])),
                ("across", place.block([0.4, -2.0, 1.0], [2.0, 4.0, 3.0])),
            ] {
                let s = split_by(&side, &cut);
                let what = format!("{:?} lh {lh} {how}", place.o);
                assert_at_line_any(&union(&rod, &s), alone, &format!("{what} rod u side"));
                let pair = union(&rod, &s);
                let mut faces = Vec::new();
                for (order, body) in [
                    ("(rod u side) u bridge", union(&pair, &bridge)),
                    ("bridge u (rod u side)", union(&bridge, &pair)),
                    ("rod bridge side", in_turn(&[&rod, &bridge, &s])),
                    ("side bridge rod", in_turn(&[&s, &bridge, &rod])),
                ] {
                    let what = format!("{what} {order}");
                    assert_joined(&body, want, &what);
                    assert!(splits(&body) > 0, "{what}: the user's split is gone");
                    faces.push(body.faces().count());
                }
                assert!(faces.windows(2).all(|w| w[0] == w[1]), "{what}: {faces:?}");
            }
        }
    }
}

/// [`assert_at_line`] for a line that may lie along an edge already there (a split face on
/// the line holds its pieces' fins too): two solids, edges of four fins along the line only,
/// valid under `Contacts::Radial`, nothing removed, the volumes' sum `sum`.
fn assert_at_line_any(body: &Brep, sum: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
    assert!(
        body.edges().any(|e| e.fins().len() == 4),
        "{what}: no edge of four fins"
    );
    contract(body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.removed().is_empty(), "{what}");
    let got = volume(body);
    assert!(
        (got - sum).abs() <= 1e-9 * sum,
        "{what}: volume {got} against {sum}"
    );
}

/// Two touching pins through a block's bottom and a post `5e-6` off the first pin's wall
/// (a crevice under the resolution), the post's face split by the user along the crevice's
/// line and past the pin's ends (PF3561; crevice-review-4 `SP C1 qy`): every order closes
/// both crevices, one solid, Full clean, the exact volume within the bound, in the axis frame
/// and far off. Main kept the post's line as an edge of four fins in one solid.
#[test]
fn a_post_split_along_a_pins_crevice_closes_it_in_every_order() {
    let (r, g) = (0.07, 5e-6);
    let want = 16.0 + 0.14 * 2.0 * core::f64::consts::PI * r * r + 0.1 * 0.1 * 0.2;
    for place in [Placed::AXES, Placed::far()] {
        let blk = place.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        let p1 = place.cylinder([1.5, -r, -0.14], r, 0.3);
        let p2 = place.cylinder([1.5, r, -0.14], r, 0.3);
        let x = 1.5 + r + g;
        let post = split_by(
            &place.block([x, -r - 0.05, -0.2], [0.1, 0.1, 0.4]),
            &place.block([x - 0.05, -r, -1.0], [1.0, 1.0, 2.0]),
        );
        let p1q = union(&p1, &post);
        let a = union(&p1q, &p2);
        for (order, body) in [
            ("A u blk", union(&a, &blk)),
            ("blk u A", union(&blk, &a)),
            ("blk (p1 u q) p2", in_turn(&[&blk, &p1q, &p2])),
            ("blk q p1 p2", in_turn(&[&blk, &post, &p1, &p2])),
            ("blk p1 p2 q", in_turn(&[&blk, &p1, &p2, &post])),
        ] {
            let what = format!("{:?} {order}", place.o);
            assert_joined(&body, want, &what);
            assert!(splits(&body) > 0, "{what}: the user's split is gone");
        }
    }
}

/// Row PF9176: a notch cut by a net tool whose flat side runs a hair (`8e-10`) beside the block's, on
/// either side of it, a little nearer it above the block. The sides are one place, so the notch opens
/// the block's side: one solid of `1000 - 5 x 4 x 2`, with no wall left standing there. The two sides
/// were read as nothing met, their nearest ruling being past the block's top, and the cut was refused.
#[test]
fn a_net_tool_s_side_a_hair_beside_the_block_s_opens_it() {
    let doc = Document::default();
    let size = |x: f64, y: f64, z: f64| [x, y, z].map(Length::from_mm);
    let block = made::block(&frame([0.0; 3]), size(10.0, 10.0, 10.0), &doc)
        .unwrap()
        .body;
    for off in [8e-10, -8e-10] {
        // leaning toward the block's side by 1e-13 a millimetre going up
        let z = Vec3::new(-1e-13 * f64::signum(off), 0.0, 1.0);
        let at = Frame::new(Point3::new(off, 3.0, 8.0), z, Vec3::X).unwrap();
        let tool = made::block(&at, size(5.0, 4.0, 4.0), &doc).unwrap().body;
        let tool = scx_bodyq::nurbs_twin(&tool, &[]).unwrap().body;
        for plain in [false, true] {
            let settings = Settings::new().with_geometry_promotion_disabled(plain);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&block, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{off:e}, plain {plain}: {e:?}"))
                .body;
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
            contract(&body, Contacts::Refused).unwrap();
            let got = volume(&body);
            assert!((got - 960.0).abs() <= 1e-6, "{off:e}, plain {plain}: {got}");
        }
    }
}
