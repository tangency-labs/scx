// Written for solidcorex. Apache-2.0.
//! What a short slide of a ring leaves of its hole (PF8279): what the hole shares with itself
//! moved stays open, so two tori of one size meet a hundredth of it apart. Which slides built
//! turned on the last bits of the direction.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Motion, Turn, revolve, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The revolve of a ring's half disc filled to the axis (`out`) or of its hole run on
/// past both ends, about `b`, the seam along `e`.
fn turned(big: f64, r: f64, b: Vec3, e: Vec3, out: bool, doc: Document) -> Brep {
    let z = e.cross(b);
    let frame = Frame::new(Point3::ORIGIN, z, e).unwrap();
    let past = if out { 0.0 } else { big + r };
    let p = |x: f64, y: f64| Point2::new(x, y);
    let mut s = Vec::new();
    s.push(Segment::line(p(0.0, r + past), p(0.0, -r - past)));
    s.push(Segment::line(p(0.0, -r - past), p(big, -r - past)));
    if !out {
        s.push(Segment::line(p(big, -r - past), p(big, -r)));
    }
    let sense = if out { Sense::Forward } else { Sense::Reversed };
    s.push(Segment::arc(p(big, 0.0), p(big, -r), p(big, r), sense));
    if !out {
        s.push(Segment::line(p(big, r), p(big, r + past)));
    }
    s.push(Segment::line(p(big, r + past), p(0.0, r + past)));
    let region = Region::new(s, Vec::new(), doc.resolution()).unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn image(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// What a ring of radii `big` and `r` slid `l` in its own plane fills, `l` shorter than its hole
/// is wide everywhere: each slice's outer disc met by its move, a stadium, less the lens the
/// hole's disc shares with itself moved by `l` (Simpson over the tube's angle).
fn slid(big: f64, r: f64, l: f64) -> f64 {
    let slice = |w: f64| {
        let (out, hole) = (big + r * w, big - r * w);
        let lens = 2.0 * hole * hole * acos(l / (2.0 * hole))
            - l / 2.0 * (4.0 * hole * hole - l * l).sqrt();
        PI * out * out + 2.0 * out * l - lens
    };
    let n = 2000;
    let step = PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|k| {
            let c = sin(step * f64::from(k));
            let weight = f64::from(if k == 0 || k == n { 1 } else { 2 + 2 * (k % 2) });
            weight * slice(c) * c
        })
        .sum();
    sum * r * step / 3.0
}

/// Slides the ring of radii `big` and `r` about `b` by `v`, its seam `seam` from square to the
/// way: the pit is cut from the filled sweep, and what is left is whole and has its volume.
fn slides(big: f64, r: f64, b: Vec3, v: Vec3, seam: f64, net: bool) {
    let what = format!("{big} / {r} about {b:?} by {v:?}, seam {seam}, net {net}");
    let doc = Document::default();
    let dir = v.normalized().unwrap().as_vec();
    let across = dir.cross(b);
    let e = across * cos(seam) + dir * sin(seam);
    let form = |x: Brep| {
        if net {
            scx_bodyq::nurbs_twin(&x, &[]).unwrap().body
        } else {
            x
        }
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let hole = form(turned(big, r, b, e, false, doc));
    let on = image(&hole, &Affine::translation(v));
    let pit = boolean_all(&hole, &[&on], BooleanOp::Intersect, cx)
        .unwrap_or_else(|e| panic!("{what}: the pit: {e:?}"))
        .body;
    let full = sweep_solid(&turned(big, r, b, e, true, doc), &Motion::Translate(v), cx)
        .unwrap_or_else(|e| panic!("{what}: the filled sweep: {e:?}"))
        .body;
    let done = boolean_all(&form(full), &[&pit], BooleanOp::Subtract, cx)
        .unwrap_or_else(|e| panic!("{what}: the cut: {e:?}"))
        .body;
    let got = scx_mass::volume(
        &done,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = slid(big, r, v.length());
    assert!((got / want - 1.0).abs() <= 1e-9, "{what}: {got} not {want}");
    let full = scx_check::check(&done, cx, Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
}

/// The ring about `x` slid by `l` at the angle `a` from `y`.
fn standing(big: f64, r: f64, l: f64, a: f64, seam: f64, net: bool) {
    let v = Vec3::new(0.0, l * cos(a), l * sin(a));
    slides(big, r, Vec3::X, v, seam, net);
}

/// The slide first reported, then others of its length, the seam to either side.
#[test]
fn a_ring_slid_a_hundredth_any_way() {
    let v = Vec3::new(0.0, 0.02154, 0.02872);
    slides(3.0, 1.172, Vec3::X, v, 0.0, false);
    for (k, seam) in [(2, 0.0), (5, 0.0), (8, 1.0), (9, -1.0), (11, 2.0)] {
        standing(3.0, 1.172, 0.0359, 0.1 + 0.53 * f64::from(k), seam, false);
    }
}

/// From a slide of 1e-3 to one near the hole's width, both sides of the tube's own.
#[test]
fn a_ring_slid_less_than_its_hole_is_wide() {
    for l in [0.001, 0.01, 0.1, 1.0, 2.3, 2.4, 3.6] {
        standing(3.0, 1.172, l, 0.1, 0.0, false);
    }
    for (big, r, l) in [(2.0, 0.865, 0.0276), (0.2, 0.05, 0.05), (40.0, 15.0, 0.4)] {
        standing(big, r, l, 0.1, 0.0, false);
    }
}

/// About an axis along no axis of the frame's: nothing is level to the last bit.
#[test]
fn a_leaning_ring_slid() {
    let b = Vec3::new(0.0, 0.6, 0.8);
    let e = b.cross(Vec3::new(0.3, 0.2, -0.9));
    let e = e.normalized().unwrap().as_vec();
    for l in [0.0359, 0.5] {
        slides(3.0, 1.172, b, e * l, 0.0, false);
    }
}

/// The same slides with the bodies' faces as NURBS patches.
#[test]
fn a_ring_of_nets_slid() {
    for l in [0.0359, 0.5] {
        standing(3.0, 1.172, l, 0.1, 0.0, true);
    }
}
