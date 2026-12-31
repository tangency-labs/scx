// Written for solidcorex. Apache-2.0.
//! SolidCraft's boundary-network tests of PF3018 batch B31
//! (`crates/kernel-solidcore/src/boundary_network.rs`) as [`boundary_surface`]:
//!
//! - `coons_patch_of_lines_is_a_hyperbolic_paraboloid`: four lines on `z = x y / 10` bound a
//!   patch every point of which lies on it;
//! - `tangent_on_a_curve_and_a_cross_curve_that_meet_at_a_corner` (#23840): the square notch
//!   of an L-shaped flat sheet, held G1 to the sheet along a curve and a cross curve that meet
//!   at its corner, is the flat square that fills it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_make::{EndOrder, Made, PatchSide, sheet};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(
            Curve::Line(Line::new(a, b - a).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

fn built(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("boundary surface: {e:?}"));
    assert_eq!(m.body.faces().len(), 1);
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

/// The face's points on an 11 by 11 grid over its uv box, with their unit normals.
fn grid(made: &Made<FaceId>) -> Vec<(Point3, Vec3)> {
    let f = made.body.face(made.faces).unwrap();
    let b = f.uv_box().unwrap();
    let mut out = Vec::new();
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = b.evaluate(f64::from(i) / 10.0, f64::from(j) / 10.0);
            let s = f.surface();
            let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
            out.push((s.point(uv), n));
        }
    }
    out
}

/// SolidCraft `coons_patch_of_lines_is_a_hyperbolic_paraboloid`.
#[test]
fn coons_patch_of_lines_is_a_hyperbolic_paraboloid() {
    let q = |x: f64, y: f64| p(x, y, x * y / 10.0);
    let made = built(
        &[
            line(q(0.0, 0.0), q(10.0, 0.0)),
            line(q(0.0, 10.0), q(10.0, 10.0)),
        ],
        &[
            line(q(0.0, 0.0), q(0.0, 10.0)),
            line(q(10.0, 0.0), q(10.0, 10.0)),
        ],
    );
    for (q, _) in grid(&made) {
        assert!((q.z - q.x * q.y / 10.0).abs() < 1e-9, "{q:?}");
    }
}

/// The edge of `b` whose middle is `at`.
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge through {at:?}"))
        .id()
}

/// SolidCraft `tangent_on_a_curve_and_a_cross_curve_that_meet_at_a_corner` (#23840): the L of
/// (0, 0)-(40, 0)-(40, 20)-(20, 20)-(20, 40)-(0, 40) on z = 0; its notch edges at y = 20 and
/// x = 20 held G1, closed by the lines y = 40 and x = 40. The patch is flat on z = 0, fills
/// [20, 40] squared (its uv box's corners are the notch's) and its normal is the sheet's.
#[test]
fn tangent_on_a_curve_and_a_cross_curve_that_meet_at_a_corner() {
    let c = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 20.0),
        (20.0, 20.0),
        (20.0, 40.0),
        (0.0, 40.0),
    ];
    let segs = (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let l = sheet(&[region], &Frame::WORLD, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let held = |at: Point3| BoundaryCurve {
        source: CurveSource::Edge {
            body: l.clone(),
            edge: edge_at(&l, at),
        },
        order: EndOrder::G1,
        strength: None,
    };
    let made = built(
        &[
            held(p(30.0, 20.0, 0.0)),
            line(p(20.0, 40.0, 0.0), p(40.0, 40.0, 0.0)),
        ],
        &[
            held(p(20.0, 30.0, 0.0)),
            line(p(40.0, 20.0, 0.0), p(40.0, 40.0, 0.0)),
        ],
    );
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for (q, n) in grid(&made) {
        assert!(q.z.abs() < 1e-9, "{q:?} off the sheet's plane");
        assert!(n.cross(Vec3::Z).length() < 1e-6, "{n:?} at {q:?}");
        let inside = |c: f64| (20.0 - 1e-6..=40.0 + 1e-6).contains(&c);
        assert!(inside(q.x) && inside(q.y), "{q:?} outside the notch");
        lo = [lo[0].min(q.x), lo[1].min(q.y)];
        hi = [hi[0].max(q.x), hi[1].max(q.y)];
    }
    assert!(
        lo.iter().all(|c| (c - 20.0).abs() < 1e-6) && hi.iter().all(|c| (c - 40.0).abs() < 1e-6),
        "sampled extent {lo:?} to {hi:?}"
    );
}
