// Written for solidcorex. Apache-2.0.
//! A loft's wall that bulges between its sections is boxed to the bulge (pin
//! `query/face/p3.rs` `closed_tube_with_a_bulge`, solidcore#23133, from solidcraft#23004:
//! the pin decided a B-spline face closed in a way on a whole-domain solve and left a ridge
//! inside the face out of its box).
//!
//! Circles of radii 10, 11, 10.5 and 9 at heights 0, 5, 10 and 15, their seams at 45 degrees,
//! lofted: the wall is one face closed around the axis, and its greatest x is reached inside
//! the face, between the second and third sections, where the interpolating wall swells past
//! r 11; no edge holds it (the rims reach 10 and 9, the seam r cos 45). The tight box's
//! greatest x is judged against the face's own points sampled densely over its domain: never
//! below them (a box leaving the bulge out is the pin's defect), and within the sampling's
//! bound above them.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::tight_box;
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, Entity};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The sampling grid's steps along each parameter.
const N: usize = 600;

#[test]
fn a_loft_wall_bulging_between_its_sections_is_boxed_to_the_bulge() {
    let doc = Document::default();
    let sections: Vec<Section> = [(0.0, 10.0), (5.0, 11.0), (10.0, 10.5), (15.0, 9.0)]
        .iter()
        .map(|&(z, r)| {
            let at = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 1.0, 0.0),
            )
            .unwrap();
            Section::new(
                at,
                vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
            )
        })
        .collect();
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(m.faces.walls.len(), 1);
    let wall = m.body.face(m.faces.walls[0]).unwrap();
    // The face's points over its domain, densely.
    let uv = wall.uv_box().unwrap();
    let (lo, hi) = (uv.min(), uv.max());
    let mut sampled = f64::MIN;
    for i in 0..=N {
        for j in 0..=N {
            let p = wall.surface().point(Point2::new(
                lo.x + (hi.x - lo.x) * i as f64 / N as f64,
                lo.y + (hi.y - lo.y) * j as f64 / N as f64,
            ));
            sampled = sampled.max(p.x);
        }
    }
    // The bulge is past every edge's reach: the rims are at 10 and 9, the second section 11.
    assert!(sampled > 11.0, "the wall bulges past r 11: {sampled}");
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = tight_box(&m.body, Entity::Face(wall.id()), &mut cx)
        .unwrap()
        .max()
        .x;
    // A step h of the grid moves a point of a surface of reach R by at most R h^2 / 2 off
    // the sampled extreme, which bounds the sampling's shortfall.
    let h = (hi.x - lo.x).max(hi.y - lo.y) / N as f64;
    let slack = 2.0 * doc.resolution().zone().mm() + 40.0 * h * h + 1e-9;
    assert!(
        got >= sampled - 1e-9,
        "the box leaves the bulge out: {got} < {sampled}"
    );
    assert!(
        got <= sampled + slack,
        "the box is loose: {got} vs {sampled} (slack {slack:e})"
    );
}
