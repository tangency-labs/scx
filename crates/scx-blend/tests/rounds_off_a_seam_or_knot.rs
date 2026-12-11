// Written for solidcorex. Apache-2.0.
//! Three Boolean parts whose rounds were Ok but failed the Full check or looked wrong (row
//! `PF2841`, the sct-review-1 probes).
//!
//! - A sphere `R 10` less a coaxial hole `r 3`, the sphere's own axis turned square to the hole
//!   and its seam turned so the seam's meridian dips `0.0167` past where the round's rail
//!   leaves the sphere: the rail crosses the seam twice, `0.036` rad off square to the seam's
//!   plane. The seam is cut across the hole the band leaves (`scx_brep::seam::cut_across_holes`),
//!   once its crossings of the plane are proved at that angle (`Curve::plane_crossings`); before,
//!   the seam stayed whole across the rail (`LoopsCross`). The volume is the closed form of the
//!   axisymmetric part.
//! - A cone to its apex less a cylinder across it, the cone tilted 20 degrees: the Boolean
//!   splits its intersection curve at a vertex one rounding past the curve's knot there, and
//!   the round's spine broke at both (a span `2e-14` long: `SurfaceFlaw` `Crease`, `TrimShape`
//!   `Sharp`, `CurveShape`). The trace reads the edge's end as the knot (`own_piece`).
//! - The same cone, upright, the cylinder at `z = 8`: the cylinder cuts the apex off (the cone's
//!   radius `2 (25 - z) / 3` and the cylinder's half width `sqrt(100 - (z - 8)^2)` leave no
//!   material between `z = 10.46` and `z = 18`), so two solids are the answer, before the round
//!   and after.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The Full check's findings, none expected.
fn clean(b: &Brep, case: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{case}: {:?}", found.list);
}

/// A frame at `o` whose z is `base_z` tilted `tilt` degrees toward `toward` (unit, square to
/// it), its x turned `seam` degrees about the new z from a reference square to it.
fn tilted(o: Point3, base_z: Vec3, toward: Vec3, tilt: f64, seam: f64) -> Frame {
    let t = tilt.to_radians();
    let z = base_z * fmath::cos(t) + toward * fmath::sin(t);
    let z = z * (1.0 / z.length());
    let refv = if z.cross(Vec3::new(1.0, 0.0, 0.0)).length() > 0.3 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x0 = refv - z * refv.dot(z);
    let x0 = x0 * (1.0 / x0.length());
    let y0 = z.cross(x0);
    let s = seam.to_radians();
    Frame::new(o, z, x0 * fmath::cos(s) + y0 * fmath::sin(s)).unwrap()
}

/// The edges of `b` whose middles `pick` holds.
fn edges_where(b: &Brep, pick: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => pick(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The sphere `R` less the coaxial hole `b`, both rims rounded at `r`: twice the upper half,
/// `2 pi` times the integral of `rho z(rho)` from the hole out, `z` the round's arc to its
/// contact with the sphere at `rho = (b + r) R / (R - r)` and the sphere's cap beyond.
fn hole_round_volume(big: f64, b: f64, r: f64) -> f64 {
    let rc = b + r;
    let zc = ((big - r) * (big - r) - rc * rc).sqrt();
    let rt = rc * big / (big - r);
    let arc = |rho: f64| {
        let s = rho - rc;
        let q = (r * r - s * s).max(0.0);
        zc * rho * rho / 2.0 - fmath::powf(q, 1.5) / 3.0
            + rc * (s / 2.0 * q.sqrt() + r * r / 2.0 * fmath::asin((s / r).clamp(-1.0, 1.0)))
    };
    let cap = |rho: f64| -fmath::powf((big * big - rho * rho).max(0.0), 1.5) / 3.0;
    4.0 * core::f64::consts::PI * ((arc(rt) - arc(b)) + (cap(big) - cap(rt)))
}

#[test]
fn a_round_whose_rail_crosses_a_spheres_seam_twice_cuts_the_seam() {
    let (big, b) = (10.0, 3.0);
    for seam in [200.0, 160.0, 20.0, 340.0] {
        let f = tilted(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            90.0,
            seam,
        );
        let ball = with_cx(|cx| scx_make::sphere(&f, mm(big), cx))
            .unwrap()
            .body;
        let axis = Frame::new(
            Point3::new(0.0, 0.0, -20.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let hole = with_cx(|cx| scx_make::cylinder(&axis, mm(b), mm(40.0), cx))
            .unwrap()
            .body;
        let part = with_cx(|cx| boolean(&ball, &hole, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let rims = edges_where(&part, |p| {
            ((p - Point3::ORIGIN).length() - big).abs() < 1e-6
                && (fmath::hypot(p.x, p.y) - b).abs() < 1e-6
        });
        for r in [3.3, 3.45] {
            let case = format!("seam {seam}, r {r}");
            let out = rounded(&part, rims.clone(), r);
            clean(&out, &case);
            let (v, want) = (vol(&out), hole_round_volume(big, b, r));
            assert!((v - want).abs() < 1e-8 * want, "{case}: {v}, want {want}");
        }
    }
}

/// The cone of base radius 30 at `z = -20` to its apex at `z = 25` on `frame` (tilted `tilt`
/// toward x, seam turned `seam`), less the cylinder radius 10 along y at height `h`: the part
/// and the edges where the cone meets the cylinder.
fn cone_less_cylinder(h: f64, tilt: f64, seam: f64) -> (Brep, Vec<EdgeId>) {
    let (rb, height) = (30.0, 45.0);
    let f = tilted(
        Point3::new(0.0, 0.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        tilt,
        seam,
    );
    let cone = with_cx(|cx| scx_make::cone(&f, [mm(rb), mm(0.0)], mm(height), cx))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, -40.0, h),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let bar = with_cx(|cx| scx_make::cylinder(&axis, mm(10.0), mm(80.0), cx))
        .unwrap()
        .body;
    let part = with_cx(|cx| boolean(&cone, &bar, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (o, zdir) = (f.origin(), Vec3::from(f.z()));
    let edges = edges_where(&part, |p| {
        let q = p - o;
        let z = q.dot(zdir);
        let on_cone = ((q - zdir * z).length() - rb * (1.0 - z / height)).abs() < 1e-6;
        on_cone && (fmath::hypot(p.x, p.z - h) - 10.0).abs() < 1e-6
    });
    (part, edges)
}

#[test]
fn a_round_along_an_edge_split_a_rounding_off_its_curves_knot_has_no_crease() {
    let (part, edges) = cone_less_cylinder(5.0, 20.0, 90.0);
    clean(&part, "the part");
    // every radius 0.5 to 3 creased at the knot on main; one keeps the test short
    let out = rounded(&part, edges, 1.0);
    clean(&out, "r 1");
    assert_eq!(solids(&out), 1);
    // every rounded edge is convex: the round only takes material off
    assert!(vol(&out) < vol(&part));
}

/// The upright cone less the cylinder at `z = 8`, by quadrature in `z` of the cone's disc less
/// the cylinder's strip (`pi R^2 - 2 (w sqrt(R^2 - w^2) + R^2 asin(w / R))`, the strip's half
/// width `w = sqrt(100 - (z - 8)^2)`): 36200.0827, to about 1e-3 (Simpson's rule split where
/// the strip leaves the disc).
const APEX_CUT_OFF: f64 = 36_200.082_7;

#[test]
fn a_cylinder_that_cuts_a_cones_apex_off_leaves_two_solids_and_their_round_too() {
    let (part, edges) = cone_less_cylinder(8.0, 0.0, 90.0);
    clean(&part, "the part");
    assert_eq!(solids(&part), 2);
    let v0 = vol(&part);
    // the Boolean's intersection curves are fitted within the zone over a cut of about 2000
    // mm^2, the quadrature good to 1e-3
    assert!((v0 - APEX_CUT_OFF).abs() < 2e-2, "{v0}");
    let out = rounded(&part, edges, 2.0);
    clean(&out, "r 2");
    assert_eq!(solids(&out), 2);
    assert!(vol(&out) < v0);
}
