// Written for solidcorex. Apache-2.0.
//! Unions of solids touching along a line within the resolution (PF2957, Brett's Q4-A 12-11).
//!
//! A cylinder of radius 5 and height 10 standing beside a block's face, its wall `g` off the
//! face. For an overlap up to the resolution, an exact touch, or a gap strictly under it, the
//! cell between the wall and the face beside the contact line is a void thinner than the
//! resolution between two solids, which the sub-resolution ruling (a) closes: the union is one
//! manifold solid, joined along the mouth's two lines (where the surfaces part by the zone),
//! its ends closed along the cylinder's rims. Its volume is the exact union's (the block and
//! the cylinder less the lens they share) plus the closed crevice, which the result records as
//! closed with a bound on the volume. Main built two lumps sharing an edge of four fins (valid
//! only under `Contacts::Radial`); the pin builds two solids sharing nothing. A gap of exactly
//! the resolution is not closed (clause (e)): the four-fin body as before.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Removal;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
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
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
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

/// Overlaps up to the resolution, exact touches and gaps under it: one manifold solid, the
/// exact union's volume plus no more than the recorded closed crevice, in both orders.
#[test]
fn a_cylinder_within_the_resolution_of_a_face_joins_it_into_one_solid() {
    let doc = Document::default();
    for g in [-1e-5, -5e-6, -1e-6, -1e-9, 0.0, 1e-9, 1e-6, 5e-6, 9e-6] {
        let (a, b) = cylplane(g, doc);
        for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
            let what = format!("g {g:e} {order}");
            let body = union(x, y);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
            let removed = body.removed();
            assert!(!removed.is_empty(), "{what}: nothing recorded");
            assert!(
                removed.iter().all(|r| r.how == Removal::Closed),
                "{what}: {removed:?}"
            );
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let (got, want) = (volume(&body), exact(g));
            // The crevice is closed, never opened: the volume rises by no more than the bound.
            assert!(
                got >= want - 1e-9 && got <= want + bound + 1e-9,
                "{what}: volume {got} against {want}, bound {bound}"
            );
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
/// lines end on the block's edges, not the cylinder's rims, and the union is one solid as
/// above, the lens shared only over the block's height.
#[test]
fn a_cylinder_overhanging_a_face_within_the_resolution_joins_it_into_one_solid() {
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
            let body = union(&block, &c);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
            let removed = body.removed();
            assert!(!removed.is_empty(), "{what}: nothing recorded");
            assert!(
                removed.iter().all(|r| r.how == Removal::Closed),
                "{what}: {removed:?}"
            );
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let o = (-g).max(0.0);
            let segment =
                R * R * scx_num::fmath::acos((R - o) / R) - (R - o) * (2.0 * R * o - o * o).sqrt();
            let want = 6000.0 + core::f64::consts::PI * R * R * h - segment * shared;
            let got = volume(&body);
            assert!(
                got >= want - 1e-9 && got <= want + bound + 1e-9,
                "{what}: volume {got} against {want}, bound {bound}"
            );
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

/// Gaps just under the resolution (linejoin-review-1): the mouth narrows as the gap nears the
/// resolution (its half-width `sqrt(2 r (res - g))`). Wider than the coincidence and the zone
/// together it builds one solid, the crevice closed, in both orders; narrower, its lines would
/// be one place with the contact, so it is no mouth and the union keeps the four-fin edge of
/// two solids as before PF2957 (valid under `Contacts::Radial`), decided from the width. So
/// at radii 0.1 to 100, and radius 100 at an exact touch, where the lines' ends stand
/// exactly the zone off the face.
#[test]
fn a_cylinder_a_hair_under_the_resolution_off_a_face_joins_it_or_keeps_its_line() {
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
            let half = (2.0 * r * (res - g)).sqrt();
            for (p, q, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what = format!("r {r} {label} {order}");
                let body = union(p, q);
                if half > 2.0 * res {
                    assert_joined(&body, want, &what);
                } else {
                    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{what}");
                    contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!(body.removed().is_empty(), "{what}");
                }
            }
        }
    }
}

/// Checks a joined union `body`: one manifold solid, every removal closed, its volume the
/// exact `want` plus no more than the recorded bound.
fn assert_joined(body: &Brep, want: f64, what: &str) {
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    contract(body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(body.edges().all(|e| e.fins().len() <= 2), "{what}");
    let removed = body.removed();
    assert!(!removed.is_empty(), "{what}: nothing recorded");
    assert!(
        removed.iter().all(|r| r.how == Removal::Closed),
        "{what}: {removed:?}"
    );
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let got = volume(body);
    assert!(
        got >= want - 1e-9 * want.max(1.0) && got <= want + bound + 1e-9 * want.max(1.0),
        "{what}: volume {got} against {want}, bound {bound}"
    );
}
