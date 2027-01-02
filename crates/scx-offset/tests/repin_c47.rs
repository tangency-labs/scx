// Written for solidcorex. Apache-2.0.
//! Shapes of the pin's repin-c47 range (f449fcde2c), held to their closed forms: #39275, a part
//! hollowed by more than the chamfer on its rim takes off, and #45889, a turned wall with a groove
//! beside its flat end, moved in. This kernel built them before the pin moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::PlainCx;
use scx_brep::{Document, Edge, EdgeId};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::repin_c34::{frame, holds, mm, on_edge};

/// A block 24 wide and 10 high with half a drum on top, 30 long, chamfered round one end, all but
/// the bottom. Hollowed without an opening: the wall is thick enough to hold the chamfer whole,
/// so the hollow is the plain arch's.
#[test]
fn an_arch_hollowed_thicker_than_its_chamfer_has_the_plain_hollow() {
    let doc = Document::default();
    let (wide, tall, long) = (24.0, 10.0, 30.0);
    let p = Point2::new;
    let outline = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(wide, 0.0)),
            Segment::line(p(wide, 0.0), p(wide, tall)),
            Segment::arc(
                p(wide / 2.0, tall),
                p(wide, tall),
                p(0.0, tall),
                Sense::Forward,
            ),
            Segment::line(p(0.0, tall), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let arch = extrude(
        &outline,
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        Span::new(mm(0.0), mm(long)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim: Vec<EdgeId> = arch
        .edges()
        .map(Edge::id)
        .filter(|&e| {
            on_edge(&arch, e, |p| p.y.abs() < 1e-9) && !on_edge(&arch, e, |p| p.z.abs() < 1e-9)
        })
        .collect();
    assert_eq!(rim.len(), 3);
    // the arch's section with its sides in by `side` and its bottom up by `foot`
    let section = |side: f64, foot: f64| {
        let half = wide / 2.0 - side;
        2.0 * half * (tall - foot) + PI * half * half / 2.0
    };
    for (size, wall) in [(1.0, 2.2), (1.0, 3.5), (1.4, 2.6)] {
        assert!(2.0 * wall >= size + wall * 2.0_f64.sqrt());
        let ask = BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(size))),
            section: Section::Chord,
        };
        let cx = &mut PlainCx::new();
        let body = blend_with(&arch, &[ask], &BlendOptions::default(), &mut cx.cx(&doc))
            .unwrap()
            .done
            .body;
        // Simpson's rule is exact here: the section's area is a square in the depth
        let end = section(size, 0.0) + 4.0 * section(size / 2.0, 0.0) + section(0.0, 0.0);
        let whole = section(0.0, 0.0) * (long - size) + end * size / 6.0;
        let want = whole - section(wall, wall) * (long - 2.0 * wall);
        let made = shell(&body, &[], mm(-wall), Join::Extend, &mut cx.cx(&doc))
            .unwrap()
            .body;
        holds(
            &format!("chamfer {size}, wall {wall}"),
            &made,
            15,
            want,
            1e-4,
        );
    }
}

/// A part turned about z whose wall, one cubic, dips under its flat top beside it and comes up to
/// it again. Moved in, the wall no longer reaches the top: it goes on as the same curve, drawn
/// longer, and meets the top nearer the axis, not at the groove's other side.
#[test]
fn a_turned_wall_with_a_groove_beside_its_top_moves_in() {
    let doc = Document::default();
    let p = Point2::new;
    let (at, top) = (
        [p(20.0, 0.0), p(15.0, 19.0), p(14.5, 10.6), p(11.0, 11.0)],
        11.0,
    );
    let section = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), at[0]),
            Segment::cubic(at[0], at[1], at[2], at[3]),
            Segment::line(at[3], p(0.0, top)),
            Segment::line(p(0.0, top), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let body = revolve(&section, &stands, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let wall = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let [a, b, c, d] = at.map(|q| [q.x, q.y]);
    for by in [0.05, 0.2, 0.5] {
        // the curve moved in by `by` at `t`: how far from the axis, and how high
        let moved = |t: f64| {
            let u = 1.0 - t;
            let [x, z] = [0, 1]
                .map(|k| u * u * u * a[k] + 3.0 * u * t * (u * b[k] + t * c[k]) + t * t * t * d[k]);
            let [dx, dz] = [0, 1].map(|k| {
                u * u * (b[k] - a[k]) + 2.0 * u * t * (c[k] - b[k]) + t * t * (d[k] - c[k])
            });
            let speed = (dx * dx + dz * dz).sqrt();
            [x - by * dz / speed, z + by * dx / speed]
        };
        let rises_to = |z: f64, mut lo: f64, mut hi: f64| {
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if moved(mid)[1] < z {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let (from, to) = (rises_to(0.0, -0.1, 0.1), rises_to(top, 1.0, 1.2));
        // the cones between 20000 points of it
        let n = 20_000;
        let mut want = 0.0;
        let mut last = moved(from);
        for i in 1..=n {
            let next = moved(from + (to - from) * f64::from(i) / f64::from(n));
            let squares = last[0] * last[0] + last[0] * next[0] + next[0] * next[0];
            want += PI / 3.0 * (next[1] - last[1]) * squares;
            last = next;
        }
        let made = offset_faces(
            &body,
            &[(wall, mm(-by))],
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        holds(&format!("in by {by}"), &made, 3, want, 1e-4);
    }
}
