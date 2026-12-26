// Written for solidcorex. Apache-2.0.
//! Row PF6495: a small round's side rail that runs on over a bevel gap, on a side face that takes
//! the gap in as one face. The rail's image on the side was traced only to the sharp edge, and
//! was read on past its end, where it is its last short span's cubic: its points there are known
//! to no better than 1e-5 of the wall, and the use's bound had been proved to the sharp edge
//! alone. Four of the hole's rails here were read 8e-3 past their images' 1.0.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve2;
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The sweeps' height.
const L: f64 = 10.0;

/// The outline `segs` less the outlines `holes`, swept `L` up Z, turning `twist` degrees.
fn twisted(segs: Vec<Segment>, holes: Vec<Vec<Segment>>, twist: f64) -> Brep {
    let doc = Document::default();
    let profile = Region::new(segs, holes, doc.resolution()).unwrap();
    let line = Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, L),
    };
    let path = Path::new(&[line], doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    let mut plain = PlainCx::new();
    sweep(&profile, &plane, &path, &frame, &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// The end cap's edges whose middle lies within `reach` of the axis.
fn cap_edges(b: &Brep, reach: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [p, q, m] =
                [interval.min(), interval.max(), interval.mid()].map(|t| curve.point(t));
            [p, q].iter().all(|p| (p.z - L).abs() < 1e-6) && fmath::hypot(m.x, m.y) < reach
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `edges` of `b` rounded at `r`: every use's image covers the edge's whole interval and lies
/// off the edge by no more than the use says, or the edge where the use says nothing, all along,
/// and the Full check ends with a solid.
fn images_hold(b: &Brep, edges: &[EdgeId], r: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let done = blend_with(b, &asks, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
            .done
            .body;
        for f in done.faces() {
            for u in f.uses() {
                let UseGeom::Pcurve {
                    curve: on,
                    interval,
                } = &u.record().geom
                else {
                    continue;
                };
                let edge = done.edge(u.record().edge).unwrap();
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    continue;
                };
                let at = format!("{proofs:?}, {:?} on {:?}", edge.id(), f.id());
                if let Curve2::Nurbs(c) = on {
                    let over = c.domain();
                    assert!(
                        interval.is_contained_by(&over, 1e-12),
                        "{at}: {interval:?} read past the image's {over:?}"
                    );
                }
                let own = u.bound().map(|r| r.acc.length().mm());
                let acc = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
                let gap = (0..=256)
                    .map(|k| {
                        let t = interval.min() + f64::from(k) / 256.0 * interval.length();
                        f.surface().point(on.point(t)).distance(curve.point(t))
                    })
                    .fold(0.0, f64::max);
                // 1e-12: the rounding of the two evaluations at 10 mm
                let says = own.unwrap_or(acc);
                assert!(gap <= says + 1e-12, "{at}: {gap:e} over {says:e}");
            }
        }
        let checked = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(checked.class, Class::Solid, "{proofs:?}: {checked:?}");
    }
}

/// The end cap's rim of a hole through a twisted rod, a square whose sides bow out (arcs of
/// radius 26 about points 24 off the axis).
#[test]
fn a_twisted_holes_rails_have_images_all_along() {
    let (big, c) = (26.0_f64, 24.0);
    let s = (-c + (2.0 * big * big - c * c).sqrt()) / 2.0;
    let p = Point2::new;
    let hole: Vec<Segment> = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
        .iter()
        .map(|&[x, y]| {
            Segment::arc(
                p(-c * x, -c * y),
                p(s * (x + y), s * (y - x)),
                p(s * (x - y), s * (y + x)),
                Sense::Forward,
            )
        })
        .collect();
    let rod = vec![
        Segment::arc(p(0.0, 0.0), p(6.0, 0.0), p(-6.0, 0.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(-6.0, 0.0), p(6.0, 0.0), Sense::Forward),
    ];
    let b = twisted(rod, vec![hole], 90.0);
    let rim = cap_edges(&b, 4.0);
    assert_eq!(rim.len(), 4);
    images_hold(&b, &rim, 0.2);
}
