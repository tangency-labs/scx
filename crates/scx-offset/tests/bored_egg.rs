// Written for solidcorex. Apache-2.0.
//! Row PF12382 (issue 2875): turned bodies whose side is a spline, a rim of it rounded, shelled inward by 1.5.
//! The moved round and the moved side are fitted nets that touch all along a circle about the axis.
//!
//! - The egg: an ellipse 32 by 44 turned about its long axis, with a hole of radius 6 along it, the hole's rims rounded.
//! - The vase: 26 high on a flat foot of radius 12, its side the cubic `(12, 0), (17, 8), (9, 18), (12, 26)`, the
//!   foot's edge rounded.
//!
//! The volumes are integrals over the section, by Simpson's rule on 20,000 steps: the side moved inward along its
//! normals, the round's arc about the same centre with its radius 1.5 less, and the straight walls moved by 1.5.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_blend::Size;
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::Proofs;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::vector2d::Point2;
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::foot_over_a_seam::{stands, under};
use crate::sc_b11::{blended, cut, cylinder, frame, mm, with_cx};

const WALL: f64 = 1.5;
/// The sides are fitted to a few parts in ten million of the volume.
const FIT: f64 = 3e-7;

fn turned(outline: Vec<Segment>) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// `b` with its edge circles of radius `rho` about z that `at` takes by their height rounded by `r`.
fn rounded(b: &Brep, rho: f64, at: impl Fn(f64) -> bool, r: f64) -> Brep {
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..5).all(|k| {
                let p = curve.point(interval.min() + interval.length() * f64::from(k) / 5.0);
                (scx_num::fmath::hypot(p.x, p.y) - rho).abs() < 1e-4 && at(p.z)
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    blended(b, edges, Size::Radius(mm(r)), Section::Circle)
}

fn egg(r: f64, both: bool) -> Brep {
    let p = Point2::new;
    let quarter = |a, b, c| Segment::conic(a, b, c, std::f64::consts::FRAC_1_SQRT_2).unwrap();
    let whole = turned(vec![
        quarter(p(0.0, -22.0), p(16.0, -22.0), p(16.0, 0.0)),
        quarter(p(16.0, 0.0), p(16.0, 22.0), p(0.0, 22.0)),
        Segment::line(p(0.0, 22.0), p(0.0, -22.0)),
    ]);
    let hole = cylinder([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 6.0, 60.0);
    rounded(&cut(&whole, &hole), 6.0, |z| both || z > 0.0, r)
}

fn vase(r: f64) -> Brep {
    let p = Point2::new;
    let side = [p(12.0, 0.0), p(17.0, 8.0), p(9.0, 18.0), p(12.0, 26.0)];
    let whole = turned(vec![
        Segment::line(p(0.0, 0.0), side[0]),
        Segment::Cubic {
            start: side[0],
            c1: side[1],
            c2: side[2],
            end: side[3],
        },
        Segment::line(side[3], p(0.0, 26.0)),
        Segment::line(p(0.0, 26.0), p(0.0, 0.0)),
    ]);
    rounded(&whole, 12.0, |z| z.abs() < 1e-6, r)
}

/// `b` shelled holds `want` and passes the full check.
fn shelled(b: &Brep, want: f64, proofs: Proofs, tag: &str) -> Brep {
    let made = under(proofs, |cx| shell(b, &[], mm(-WALL), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    assert!(stands(&made.body, want, FIT, tag).is_clean(), "{tag}");
    made.body
}

/// The egg of the issue: nine tenths of its shell went into one pair of faces.
#[test]
fn an_egg_with_a_rounded_rim_is_shelled() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        shelled(&egg(2.0, false), 7_346.722_421, proofs, "egg 2");
    }
}

/// Another body whose round touches a spline side on a circle. The full check finds nothing on its shell as made, and on the
/// shell's spline copy.
#[test]
fn a_vase_with_a_rounded_foot_is_shelled() {
    let want = 3_961.010_995;
    let made = shelled(&vase(2.0), want, Proofs::Sample, "vase");
    let faces: Vec<FaceId> = made.faces().map(scx_brep::Face::id).collect();
    let copy = nurbs_twin_of(&made, &faces).unwrap().body;
    assert!(stands(&copy, want, FIT, "copy").is_clean());
    shelled(&vase(2.0), want, Proofs::Prove, "vase");
}
