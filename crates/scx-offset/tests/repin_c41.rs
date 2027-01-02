// Written for solidcorex. Apache-2.0.
//! The domed top of a ring turned part of the way moves as that of the whole ring does (solidcore
//! #36701), held to Pappus's rule. This kernel moved it before the pin did.

#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;

use crate::in_plane::offset_faces;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::repin_c34::{frame, holds, mm};

/// A ring from 18 to 32 about the z axis, 10 high at both walls, its top a dome of radius 11. The
/// dome moved by `d` is one of radius `11 + d` about the same circle. The section is symmetric
/// about that circle, 25 from the axis, so it sweeps its area times the way round of it.
#[test]
fn a_domed_top_moves_on_a_part_turn_as_on_the_whole() {
    let (mid, half, tall, dome) = (25.0, 7.0, 10.0, 11.0_f64);
    let centre = tall - (dome * dome - half * half).sqrt();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let doc = Document::default();
    let section = Region::new(
        vec![
            Segment::line(p(mid - half, 0.0), p(mid + half, 0.0)),
            Segment::line(p(mid + half, 0.0), p(mid + half, tall)),
            Segment::arc(
                p(mid, centre),
                p(mid + half, tall),
                p(mid - half, tall),
                Sense::Forward,
            ),
            Segment::line(p(mid - half, tall), p(mid - half, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // the section stands in the x, z plane, the axis along z
    let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    for angle in [0.9, 2.0, 4.0, TAU] {
        let (turn, faces) = if angle < TAU {
            (
                Turn::Partial {
                    from: 0.0,
                    to: angle,
                },
                6,
            )
        } else {
            (Turn::Full, 4)
        };
        let ring = revolve(&section, &stands, turn, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let top = ring
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        for d in [-2.0, -0.4, 0.4, 2.0] {
            let r = dome + d;
            let area = 2.0 * half * centre
                + r * r * fmath::asin(half / r)
                + half * (r * r - half * half).sqrt();
            let moved = offset_faces(
                &ring,
                &[(top, mm(d))],
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            holds(
                &format!("turned {angle}, moved {d}"),
                &moved,
                faces,
                area * mid * angle,
                1e-6,
            );
        }
    }
}
