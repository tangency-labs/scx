// Written for solidcorex. Apache-2.0.
//! A loft through arches joined to its own mirror image, in either order and with either proofs
//! (PF12562). The corner of each half's sloping foot lies on the side of the other half's underside,
//! and with exact proofs the slope beside the corner was read as lying on that underside.
//!
//! **Truth.** The joined body is twice the half.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// A loft's arches: where they stand, the first one's half width and height, how much each falls by a
/// millimetre along the loft, and the scale.
type Arches = (&'static [f64], [f64; 2], [f64; 2], f64);

/// Exact proofs refused each of these joins, in either order.
const LOFTS: [Arches; 4] = [
    (
        &[0.0, 30.0, 60.0, 90.0, 120.0, 140.0],
        [250.0, 80.0],
        [0.6, 0.35],
        1.0,
    ),
    (
        &[0.0, 25.0, 50.0, 80.0, 105.0, 125.0],
        [200.0, 60.0],
        [0.7, 0.4],
        1.0,
    ),
    (
        &[0.0, 140.0 / 3.0, 280.0 / 3.0, 140.0],
        [250.0, 80.0],
        [0.6, 0.35],
        1.0,
    ),
    (
        &[0.0, 140.0 / 3.0, 280.0 / 3.0, 140.0],
        [250.0, 80.0],
        [0.6, 0.35],
        1000.0,
    ),
];

/// The arch of half width `w` and height `h` at `x`, leaning by `lean` degrees, every length times
/// `scale`: a parabola over a foot 3 deep whose ends slope out.
fn arch([x, w, h]: [f64; 3], lean: f64, scale: f64) -> Section {
    let p = |y: f64, z: f64| Point2::new(scale * y, scale * z);
    let up = |s: f64| 2.0 + (h - 2.0) * (1.0 - s * s);
    let mut edges: Vec<Segment> = [1.0, 0.5, 0.0, -0.5]
        .into_iter()
        .map(|a| {
            let third = -0.5 / 3.0;
            let b = a - 0.5;
            let past = |at: f64, by: f64| p(w * (at + by), up(at) - 2.0 * (h - 2.0) * at * by);
            Segment::Cubic {
                start: p(w * a, up(a)),
                c1: past(a, third),
                c2: past(b, -third),
                end: p(w * b, up(b)),
            }
        })
        .collect();
    let foot = [p(-w, 2.0), p(-w - 3.0, -1.0), p(w + 3.0, -1.0), p(w, 2.0)];
    edges.extend(foot.windows(2).map(|q| Segment::line(q[0], q[1])));
    let lean = lean.to_radians();
    let normal = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
    let at = Frame::new(Point3::new(scale * x, 0.0, 0.0), normal, Vec3::Y).unwrap();
    Section::new(at, edges).with_joins(vec![false, true, true, true])
}

fn vol(b: &Brep) -> f64 {
    let tight = RelAccuracy::new(1e-10).unwrap();
    let all = &mut Budget::unlimited();
    volume(b, tight, &mut Scratch::new(), all, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_loft_joins_its_mirror_image_with_either_proofs() {
    let (doc, stop) = (Document::default(), Stop::new());
    for (at, [w, h], [narrows, sinks], scale) in LOFTS {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let last = at.len() - 1;
            let sections: Vec<Section> = (at.iter().enumerate())
                .map(|(i, x)| {
                    let lean = if i == last { 2.0 } else { 0.0 };
                    arch([*x, w - narrows * x, h - sinks * x], lean, scale)
                })
                .collect();
            let half = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                .unwrap()
                .body;
            let mut other = half.edit();
            let over = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
            other.transform(&over, &doc).unwrap();
            let other = other.finish(&doc).unwrap().0;
            let twice = 2.0 * vol(&half);
            for (order, [a, b]) in [[&half, &other], [&other, &half]].into_iter().enumerate() {
                let what = format!("{at:?} times {scale} {proofs:?}, order {order}");
                let done =
                    boolean(a, b, BooleanOp::Union, cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let r = scx_check::check(&done.body, cx, Scope::Full).unwrap();
                assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
                let v = vol(&done.body);
                assert!((v - twice).abs() <= 1e-9 * twice, "{what}: {v} {twice}");
            }
        }
    }
}
