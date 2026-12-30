// Written for solidcorex. Apache-2.0.
//! A periodic spoke whose new end passes its far end as a face is deleted (row PF3477).
//!
//! `delete_faces` runs each spoke on to its new junction through `Work::edge`, which takes a
//! periodic curve on from its new start to the next turn of its end: a crossed arc comes back
//! the long way round. The passed-ends test every replacement runs (`Work::passed_ends`,
//! PF1747, the pin's `Winds`) now runs on the spokes too, so a crossed spoke is refused
//! `EndsPassed` before anything is built.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, mm, plain, with_cx};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_check::Class;
use scx_local::{LocalError, LocalRefusal, ReplaceRefusal, delete_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, atan2, cos};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

const R: f64 = 10.0;
const B: f64 = 8.0;
const H: f64 = 10.0;

/// The area of the disc of radius `r` with `x <= a` and `y <= b`.
fn area(r: f64, a: f64, b: f64) -> f64 {
    let seg = |c: f64| r * r * acos(c / r) - c * (r * r - c * c).sqrt();
    let mut area = core::f64::consts::PI * r * r - seg(a) - seg(b);
    if a * a + b * b < r * r {
        let f = |x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * asin(x / r)) - b * x;
        area += f((r * r - b * b).sqrt()) - f(a);
    }
    area
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The disc of radius 10 cut by `y <= 8`, with a notch on its right: the wall `x = g` from the
/// rim up to `(g, 6.5)`, then a face to the rim at 45 degrees, and the short arc from there to
/// `(6, 8)`; extruded 10. The notch's upper face (returned with the body) is the one deleted.
fn notched(g: f64) -> (Brep, scx_brep::FaceId) {
    let p = Point2::new;
    let c = p(0.0, 0.0);
    let s = core::f64::consts::FRAC_1_SQRT_2 * R;
    let (b0, pg, v0, v1, h) = (
        p(g, -(R * R - g * g).sqrt()),
        p(g, 6.5),
        p(s, s),
        p(6.0, B),
        p(-6.0, B),
    );
    let segs = vec![
        Segment::line(b0, pg),
        Segment::line(pg, v0),
        Segment::arc(c, v0, v1, Sense::Forward),
        Segment::line(v1, h),
        Segment::arc(c, h, b0, Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(H)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = m.faces.walls[0][1];
    (m.body, f)
}

fn passed(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::EndsPassed { .. }))
    )
}

/// The notch's upper face deleted: the wall `x = g` runs on up to the rim and the short arc
/// (a spoke) runs on back to meet it. Where the wall meets the rim before the arc's far end
/// `(6, 8)` (the arc grows, `g` 7.5, or shrinks, `g` 6.5 and `k` 3, 1.5, 1.02 zones short of
/// the far end) the body is the disc with `x <= g`, `y <= 8`, exact (6 faces). Where it meets
/// the rim past the far end (`g` 5.5 and 5, and `k` 1.02 to 10 zones past), the arc's new
/// ends passed each other: the true body (`x <= g` meeting `y <= 8` directly, the arc gone)
/// changes the topology, which the heal does not make, and it is refused `EndsPassed` before
/// anything is built. On main the spoke ran the long way round and the patch was refused
/// later, as meeting another face. The pin (ba1011fe0d, SolidCraft's `delete_faces`) builds
/// most crossed ones as a 6-face body its own check fails, and refuses `g` 6.5 and the arcs
/// a few zones either side of the far end (docs/12 `delete-crossed-spoke-invalid-body`).
#[test]
fn a_spoke_arc_whose_ends_cross_is_refused_before_it_runs_the_long_way_round() {
    let zone = doc().resolution().zone().mm();
    let phi1 = atan2(B, 6.0);
    let at = |k: f64| R * cos(phi1 - k * zone / R);
    let mut gs: Vec<(f64, bool)> = vec![(7.5, true), (6.5, true), (5.5, false), (5.0, false)];
    gs.extend([3.0, 1.5, 1.02].map(|k| (at(k), true)));
    gs.extend([-1.02, -1.5, -3.0, -10.0].map(|k| (at(k), false)));
    for (g, builds) in gs {
        let (body, f) = notched(g);
        let got = with_cx(|cx| delete_faces(&body, &[f], cx));
        if builds {
            let d = got.unwrap_or_else(|e| panic!("g {g}: {e:?}"));
            assert_eq!(d.body.faces().len(), 6, "g {g}");
            let f = with_cx(|cx| scx_check::check(&d.body, cx, scx_check::Scope::Full)).unwrap();
            assert!(f.is_clean(), "g {g}: {:?} {:?}", f.list, f.undecided);
            assert_eq!(f.class, Class::Solid, "g {g}");
            let (v, truth) = (vol(&d.body), area(R, g, B) * H);
            assert!((v - truth).abs() <= 1e-12 * truth, "g {g}: {v} {truth}");
        } else {
            assert!(got.as_ref().is_err_and(passed), "g {g}: {got:?}");
        }
    }
}

use scx_num::{
    frame::Frame,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}
fn sliver(at: f64, slope: f64, phase: f64, cx: &mut scx_brep::op::Cx<'_>) -> Brep {
    let mut b = scx_make::block(&frame(-6., -1.6, -6.), [mm(12.), mm(0.6), mm(12.)], cx)
        .unwrap()
        .body;
    for side in [-1., 1.] {
        let f = Frame::new(
            Point3::new(8. * side, 0., -8.),
            Vec3::Z,
            Vec3::new(cos(phase), scx_num::fmath::sin(phase), 0.),
        )
        .unwrap();
        let c = scx_make::cylinder(&f, mm(10.), mm(16.), cx).unwrap().body;
        b = scx_boolean::boolean(&b, &c, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
    }
    for s in [-1., 1.] {
        let n = Vec3::new(0., slope, s);
        let f = Frame::new(
            Point3::new(-8., at, 0.) - Vec3::new(0., s, -slope) * 16.,
            n,
            Vec3::X,
        )
        .unwrap();
        let c = scx_make::block(&f, [mm(16.), mm(32.), mm(16.)], cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&b, &c, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    b
}

// The walls of the lens meet at y = -6 and +6. A short arc through
// the nearer meeting runs backwards. A ridge between the two planes
// is valid only if it ends before the other meeting.
#[test]
fn the_second_meeting_of_two_walls_can_cross_a_repaired_end() {
    with_cx(|cx| {
        let slope = 0.25;
        for phase in [0., 1.4, core::f64::consts::PI] {
            for at in [2.5, 8.] {
                let b = sliver(at, slope, phase, cx);
                let id = b
                    .faces()
                    .find(|f| {
                        let Surface::Plane(p) = f.surface() else {
                            return false;
                        };
                        p.frame().z().as_vec().y.abs() > 0.99999
                            && (p.frame().origin().y + 1.).abs() < 1e-8
                    })
                    .unwrap()
                    .id();
                let result = delete_faces(&b, &[id], cx);
                if at > 6. {
                    assert!(result.as_ref().is_err_and(passed));
                    continue;
                }
                let body = result.unwrap().body;
                let check = scx_check::check(&body, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean() && check.class == Class::Solid);
                // Integrate the product of width 2(sqrt(100-y²)-8)
                // and height 2 slope (at-y) from -1.6 to at.
                let integral = |y: f64| {
                    let r = (100. - y * y).sqrt();
                    4. * slope
                        * (at * (0.5 * (y * r + 100. * asin(y / 10.)) - 8. * y)
                            + r * r * r / 3.
                            + 4. * y * y)
                };
                assert!((vol(&body) - (integral(at) - integral(-1.6))).abs() < 1e-8);
            }
        }
    });
}
