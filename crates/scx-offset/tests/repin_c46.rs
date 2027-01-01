// Written for solidcorex. Apache-2.0.
//! Shells and moved faces of the pin's repin-c46 range (b30d8bc706), held to their closed forms:
//! solidcore #38513 (a tab too thin to hollow), #41272 (the end of a part turned with an almost
//! straight wall) and #45105 (a round wall beside a lid). This kernel built them before the pin
//! moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::repin_c34::{frame, holds, mm, op, rod, slab, up};

/// The level face of `b` at the height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            let f = s.frame();
            f.z().as_vec().dot(Vec3::new(0.0, 0.0, 1.0)).abs() > 1.0 - 1e-12
                && (f.origin() - Point3::new(0.0, 0.0, z)).z.abs() < 1e-9
        })
        .unwrap()
        .id()
}

/// A box 44 by 28 by 16 with a tab 5 thick at its side, level with the bottom. A wall of half the
/// tab or more leaves no room in the tab: it stays solid, with the box open at the top or below.
#[test]
fn a_tab_level_with_the_bottom_stays_solid_in_a_shell() {
    let body = op(
        &slab([0.0; 3], [44.0, 28.0, 16.0]),
        &slab([44.0, 11.0, 0.0], [9.0, 5.0, 10.0]),
        Union,
    );
    for wall in [2.6, 4.0] {
        for (what, open) in [("top", 16.0), ("bottom", 0.0)] {
            let made = shell(
                &body,
                &[level(&body, open)],
                mm(-wall),
                Join::Extend,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            let hollow = (44.0 - 2.0 * wall) * (28.0 - 2.0 * wall) * (16.0 - wall);
            let want = 44.0 * 28.0 * 16.0 + 9.0 * 5.0 * 10.0 - hollow;
            holds(&format!("wall {wall}, {what}"), &made, 15, want, 1e-6);
        }
    }
}

/// A part turned about z, 9 in radius at both ends of a side 7 high that bulges by a hair, cut off
/// at 5. Its end moves in, out, and out past the side's own end. Not held here: a move that ends
/// exactly there, where the body is right and its full check undecided (`PcurveOffEdge`).
#[test]
fn the_end_of_a_part_with_an_almost_straight_side_moves() {
    let doc = Document::default();
    let (r, tall, cut_at) = (9.0, 7.0, 5.0);
    let p = Point2::new;
    for bulge in [1e-4_f64, 1e-2] {
        let big = (tall * tall / 4.0 + bulge * bulge) / (2.0 * bulge);
        let section = Region::new(
            vec![
                Segment::line(p(0.0, 0.0), p(r, 0.0)),
                Segment::arc(
                    p(r + bulge - big, tall / 2.0),
                    p(r, 0.0),
                    p(r, tall),
                    Sense::Forward,
                ),
                Segment::line(p(r, tall), p(0.0, tall)),
                Segment::line(p(0.0, tall), p(0.0, 0.0)),
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let whole = revolve(&section, &stands, Turn::Full, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let body = op(
            &whole,
            &slab([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0 + cut_at]),
            Intersect,
        );
        for by in [-1.0, 1.3, 3.0] {
            let end = cut_at + by;
            let made = offset_faces(
                &body,
                &[(level(&body, cut_at), mm(by))],
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            // Simpson's rule over the square of the side's radius
            let n = 2000_u32;
            let step = end / f64::from(n);
            let sum: f64 = (0..=n)
                .map(|i| {
                    let off = step * f64::from(i) - tall / 2.0;
                    let side = r + bulge - off * off / (big + (big * big - off * off).sqrt());
                    let weight = match i {
                        0 => 1.0,
                        _ if i == n => 1.0,
                        _ if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    };
                    weight * side * side
                })
                .sum();
            let want = PI * sum * step / 3.0;
            holds(
                &format!("bulge {bulge:e}, by {by}"),
                &made,
                3,
                want,
                1e-6 * want,
            );
        }
    }
}

/// A drum of radius 25 with a bay cut into its side and filled again by a round stop, lower than
/// the drum, with a lid over both. The drum's wall moves in past the corner of the lid.
#[test]
fn a_drum_s_wall_moves_in_beside_a_lid_over_a_stop() {
    let (big, r, tall, stop, in_by) = (25.0_f64, 3.5_f64, 12.0, 10.0, 0.3);
    let doc = Document::default();
    let drum = rod(&up([0.0; 3]), big, tall);
    let bay = rod(&up([0.0, big, -1.0]), r, tall + 2.0);
    let post = rod(&up([0.0, big - in_by, 0.0]), r, stop);
    let lid = op(
        &rod(&up([0.0, 0.0, stop]), big, tall - stop),
        &rod(&up([0.0, big, stop]), r, tall - stop),
        Intersect,
    );
    let body = op(&op(&op(&drum, &bay, Subtract), &post, Union), &lid, Union);
    let wall = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - big).abs() < 1e-9),
        )
        .map(|f| (f.id(), mm(-0.4)))
        .collect::<Vec<_>>();
    let made = offset_faces(&body, &wall, Join::Extend, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the part of a disc of radius `a` over `h` from its middle
    let cap = |a: f64, h: f64| a * a * fmath::acos(h / a) - h * (a * a - h * h).sqrt();
    let (now, off) = (big - 0.4, big - in_by);
    let h = (off * off + now * now - r * r) / (2.0 * off);
    let shared = cap(now, h) + cap(r, off - h);
    let want = PI * now * now * tall + stop * (PI * r * r - shared);
    // the top, the bottom, the wall, and the side and the top of the stop that now stands out
    holds("the drum", &made, 5, want, 1e-4);
}
