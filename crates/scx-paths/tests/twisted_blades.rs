// Written for solidcorex. Apache-2.0.
//! Row PF11538: every edge of four thin blades about a ring, swept up under a quarter turn, rounded
//! at once. The blend is refused, and no two bands between opposite walls meet to name a size for
//! it: that is told before any pair of the caps' edges is searched beside the twisted walls. The
//! search of them all took more than twenty million units of work, for the same answer; the blend
//! itself takes under five.
#![allow(clippy::unwrap_used)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_make::{Orientation, PathFrame, Shape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// A blade's two sides are arcs of this radius about a point this far from the middle: it is 4
/// wide there and comes to a point at 10.
const R: f64 = 26.0;
const AWAY: f64 = 24.0;
/// The ring's outer radius.
const RING: f64 = 6.0;

/// `p` turned by `k` quarters.
fn turned(p: [f64; 2], k: usize) -> Point2 {
    let [x, y] = (0..k).fold(p, |[x, y], _| [-y, x]);
    Point2::new(x, y)
}

fn blades(doc: Document) -> Region {
    // where a side crosses the ring, and where two blades' sides cross
    let x = (AWAY * AWAY + RING * RING - R * R) / (-2.0 * AWAY);
    let y = (RING * RING - x * x).sqrt();
    let a = ((2.0 * R * R - AWAY * AWAY).sqrt() - AWAY) / 2.0;
    let arc = |about, from, to, k, sense| {
        Segment::arc(turned(about, k), turned(from, k), turned(to, k), sense)
    };
    let (left, right, tip) = ([-AWAY, 0.0], [AWAY, 0.0], [0.0, 10.0]);
    let outer = (0..4).flat_map(|k| {
        [
            arc(left, [x, y], tip, k, Sense::Forward),
            arc(right, tip, [-x, y], k, Sense::Forward),
            arc([0.0; 2], [-x, y], [-y, x], k, Sense::Forward),
        ]
    });
    let hole = (0..4)
        .rev()
        .map(|k| arc(right, [-a, -a], [-a, a], k, Sense::Reversed));
    Region::new(outer.collect(), vec![hole.collect()], doc.resolution()).unwrap()
}

#[test]
fn a_blend_refused_beside_twisted_walls_is_not_searched_for_a_size_it_cannot_have() {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(10_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let up = PathSeg::Line {
        a: Point3::ORIGIN,
        b: Point3::new(0.0, 0.0, 10.0),
    };
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![up])],
    };
    let twist = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: FRAC_PI_2,
        end_scale: 1.0,
    });
    let region = blades(doc);
    let mut budget = Budget::unlimited();
    let body = sweep_point_path(&region, &Frame::WORLD, &path, &twist, cx, &mut budget)
        .unwrap()
        .body;
    assert_eq!(body.edges().count(), 48);
    let ask = BlendAsk {
        edges: body.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let refused = blend(&body, &[ask], cx).unwrap_err();
    assert!(
        matches!(refused, InsertError::Unrolled { .. }),
        "{refused:?}"
    );
}
