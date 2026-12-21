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
use scx_brep::op::Removal;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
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
/// sharing the line's edge of four fins, valid under `Contacts::Radial`, nothing removed,
/// their volumes' sum `sum` within `lens` (the sliver an overlap under the tolerance shares,
/// read as a touch).
fn assert_at_line(body: &Brep, sum: f64, lens: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
    assert_eq!(
        body.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "{what}: edges of four fins"
    );
    contract(body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.removed().is_empty(), "{what}");
    let got = volume(body);
    assert!(
        (got - sum).abs() <= lens + 1e-9 * sum,
        "{what}: volume {got} against {sum}, lens {lens}"
    );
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
        }
    }
    // The stated closed form for the acid pair itself.
    let d = 35.99999 - 26.0;
    let v = core::f64::consts::PI * 25.0 * 120.0 - equal_lens(5.0, d, 60.0);
    assert!((v - 9424.777955112526).abs() <= 1e-9, "{v}");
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
    let r = 0.07;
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
    let bound = |b: &Brep| b.removed().iter().map(|r| r.bound).sum::<f64>();
    for (what, body) in [("A u blk", union(&a, &blk)), ("blk u A", union(&blk, &a))] {
        assert_joined(&body, volume(&turn), what);
        assert_eq!(body.removed().len(), turn.removed().len(), "{what}");
        assert!(
            (bound(&body) - bound(&turn)).abs() <= 1e-3 * bound(&turn),
            "{what}: bound {} against {}",
            bound(&body),
            bound(&turn)
        );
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
