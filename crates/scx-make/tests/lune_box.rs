// Written for solidcorex. Apache-2.0.
//! A sphere lune (a half disc turned part way about its diameter) is boxed to its closed form,
//! with no search on its sphere face.
//!
//! The partial-sphere part of the pin's `sphere_faces_keep_the_box_of_every_entity_without_re_solving_edges`
//! (#24893, from #24861: the pin's `create_partial_sphere` from 0 to 150 degrees, boxed with
//! no `face_directed_max`). scx has no sphere-sector maker; the same body is the revolve of a
//! half disc about its diameter. The truth is the lune's own extent, not the pin's output.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{tight_body_box, tight_box_charged};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, Entity};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The half disc of radius `r` about the origin on `x >= 0`, its diameter on the axis (`y`).
fn half_disc(r: f64) -> Region {
    let p = Point2::new;
    Region::new(
        vec![
            Segment::arc(p(0.0, 0.0), p(0.0, -r), p(0.0, r), Sense::Forward),
            Segment::line(p(0.0, r), p(0.0, -r)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

/// The least and greatest of `f` over `[a, b]` and 0 (the caps reach the axis), `f` being
/// `cos` or `-sin`, whose extremes inside lie at multiples of a quarter turn.
fn range(f: impl Fn(f64) -> f64, a: f64, b: f64) -> (f64, f64) {
    let mut at = vec![a, b];
    let first = (a / FRAC_PI_2).ceil() as i64;
    let last = (b / FRAC_PI_2).floor() as i64;
    at.extend((first..=last).map(|k| k as f64 * FRAC_PI_2));
    at.iter()
        .map(|&t| f(t))
        .fold((0.0_f64, 0.0_f64), |(lo, hi), v| (lo.min(v), hi.max(v)))
}

/// Lunes of radius 5 about the world `y` axis over several turns (radians, right-handed about
/// `y`, so the region's `x` turns to `(cos t, 0, -sin t)`): the body's tight box is the lune's
/// closed-form extent within twice the zone, and boxing its faces runs no search (at most 100
/// units of work, as a whole sphere's).
#[test]
fn a_sphere_lune_is_boxed_to_its_closed_form_without_a_search() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let r = 5.0;
    let world = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (from, to) in [
        (0.0, 150.0_f64.to_radians()),
        (30.0_f64.to_radians(), 200.0_f64.to_radians()),
        (-40.0_f64.to_radians(), 10.0_f64.to_radians()),
    ] {
        let m = revolve(
            &half_disc(r),
            &world,
            Turn::Partial { from, to },
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let (x0, x1) = range(fmath::cos, from, to);
        let (z0, z1) = range(|t| -fmath::sin(t), from, to);
        let truth = [r * x0, -r, r * z0, r * x1, r, r * z1];
        let got = tight_body_box(&m.body, &mut PlainCx::new().cx(&doc)).unwrap();
        let (l, h) = (got.min(), got.max());
        let sides = [l.x, l.y, l.z, h.x, h.y, h.z];
        for i in 0..6 {
            // The box holds the lune and is past it by at most twice the zone.
            let past = if i < 3 {
                truth[i] - sides[i]
            } else {
                sides[i] - truth[i]
            };
            assert!(
                (0.0..=2.0 * zone).contains(&(past + 1e-12)),
                "turn {from}..{to} side {i}: {sides:?} vs {truth:?}"
            );
        }
        let stop = Stop::new();
        let mut scratch = Scratch::new();
        let mut budget = Budget::unlimited();
        for f in m.body.faces() {
            tight_box_charged(
                &m.body,
                Entity::Face(f.id()),
                &mut scratch,
                &mut budget,
                &stop,
            )
            .unwrap();
        }
        assert!(
            budget.used() <= 100,
            "turn {from}..{to}: {} units",
            budget.used()
        );
    }
}
