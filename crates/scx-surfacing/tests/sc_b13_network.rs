// Written for solidcorex. Apache-2.0.
//! SolidCraft's boundary-network tests (`crates/kernel-solidcore/src/boundary_network.rs`) as
//! [`boundary_surface`]: a three-sided loop with a tangent corner is its flat face (the area of
//! the half disc and the triangle), and a surface held G2 to a cylinder's open edge takes the
//! cylinder's curvature across it, the far curve sheared along the edge or not.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Bound, EndOrder, Made, PatchSide, face};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn side(curve: Curve, lo: f64, hi: f64, order: EndOrder) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, Extent1d::new(lo, hi).unwrap())),
        order,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    side(
        Curve::Line(Line::new(a, b - a).unwrap()),
        0.0,
        1.0,
        EndOrder::G0,
    )
}

fn built(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("boundary surface: {e:?}"));
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

/// SolidCraft `a_three_sided_loop_with_a_tangent_corner_is_its_flat_face` (#23407): the half
/// circle below [0, 10] on the x axis, the line up from its end (10, 0) to (10, 8) that runs
/// on from it (a tangent corner), and the line back to (0, 0); the side across from the half
/// circle collapses to the apex (10, 8). The flat face of the loop: area `40 + 12.5 pi`
/// (the half disc and the triangle), within SolidCraft's 0.25.
#[test]
fn a_three_sided_loop_with_a_tangent_corner_is_its_flat_face() {
    // The half circle from (0, 0) through (5, -5) to (10, 0): about (5, 0), its frame's x
    // along -X and the turn about +Z.
    let f = Frame::new(p(5.0, 0.0, 0.0), Vec3::Z, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
    let low = Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap();
    let low = side(Curve::Circle(low), 0.0, PI, EndOrder::G0);
    let apex = BoundaryCurve {
        source: CurveSource::Point(p(10.0, 8.0, 0.0)),
        order: EndOrder::G0,
        strength: None,
    };
    let back = line(p(10.0, 8.0, 0.0), p(0.0, 0.0, 0.0));
    let up = line(p(10.0, 0.0, 0.0), p(10.0, 8.0, 0.0));
    let m = built(&[low, apex], &[back, up]);
    let got = area(
        &m.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 40.0 + 12.5 * PI;
    assert!((got - want).abs() < 0.25, "area {got} vs {want}");
}

/// The quarter cylinder of radius `r` about the x axis, 10 long, from (0, 0, -r) round to
/// (0, r, 0): its open edge there is the line `y = r, z = 0`, its outward normal +Y.
fn quarter_about_x(r: f64) -> Brep {
    // Angle 0 at -Z, a quarter turn about +X to +Y.
    let frame = Frame::new(p(0.0, 0.0, 0.0), Vec3::X, Vec3::new(0.0, 0.0, -1.0)).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, FRAC_PI_2 * r).unwrap(),
        Extent1d::new(0.0, 10.0).unwrap(),
    ));
    face(
        &Surface::Cylinder(cyl),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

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

/// The patch's unit normal and its normal curvature along Z (square to the edge, which runs
/// along X) at `(u, w)`.
fn across(made: &Made<FaceId>, u: f64, w: f64) -> (Vec3, f64) {
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let uv = Point2::new(u, w);
    let sides = [Approach::Above; 2];
    let n = s.normal(uv, sides).unwrap().as_vec();
    (n, s.normal_curvature(uv, sides, Vec3::Z).unwrap().along)
}

/// SolidCraft `g2_matches_a_cylinder_across_its_edge`: a surface from the open edge of a
/// cylinder of radius 10 (the face below the edge) to the line 12 above it at y = 3, held G2:
/// along the edge its normal is the cylinder's (+Y) and its normal curvature across is the
/// cylinder's, `-1/R` about the outward normal, within 0.1 %, also with the far line sheared
/// 5 along the edge so that the surface's own cross direction leans. Held G1 alone, it is not.
#[test]
fn g2_matches_a_cylinder_across_its_edge() {
    let r = 10.0;
    let cyl = quarter_about_x(r);
    let rim = edge_at(&cyl, p(5.0, r, 0.0));
    let made = |order: EndOrder, shear: f64| {
        let edge = BoundaryCurve {
            source: CurveSource::Edge {
                body: cyl.clone(),
                edge: rim,
            },
            order,
            strength: None,
        };
        let top = line(p(shear, 3.0, 12.0), p(10.0 + shear, 3.0, 12.0));
        built(&[edge, top], &[])
    };
    let worst = |m: &Made<FaceId>| {
        let mut worst: f64 = 0.0;
        for i in 1..=9 {
            let u = f64::from(i) / 10.0;
            let (n, bend) = across(m, u, 0.0);
            assert!(n.cross(Vec3::Y).length() <= 1e-6, "normal {n:?}");
            let k = bend * n.dot(Vec3::Y).signum();
            worst = worst.max((k + 1.0 / r).abs());
        }
        worst
    };
    for shear in [0.0, 5.0] {
        let g2 = worst(&made(EndOrder::G2, shear));
        assert!(g2 < 1e-3 / r, "shear {shear}: curvature off by {g2}");
    }
    let g1 = worst(&made(EndOrder::G1, 0.0));
    assert!(g1 > 0.1 / r, "G1 alone carried the curvature to {g1}");
}
