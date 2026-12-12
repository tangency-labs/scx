// Written for solidcorex. Apache-2.0.
//! SolidCraft's boundary patch crown test (`crates/kernel-solidcore/src/boundary_tests.rs`,
//! PF3018 batch B17), restated over `scx_surfacing::bridge::boundary_patch`: the crown moves the
//! middle of a two-sided G2 patch and leaves every boundary condition as it was, each read back
//! off the surface the patch made (finite differences across the boundary, as SolidCraft reads
//! them), not from the construction.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{EndOrder, SectionFrame};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surfacing::bridge::{Boundary, Bridged, boundary_patch};

/// The normal angle a side may be off by, in degrees (SolidCraft's `ANGLE_TOL`).
const ANGLE_TOL: f64 = 0.01;
/// How much of the wall's own curvature a side must repeat, relative to it (`CURV_TOL`).
const CURV_TOL: f64 = 1e-3;

fn at(out: &Bridged, u: f64, w: f64) -> Point3 {
    Point3::from_array(out.surface.point([u, w], [Approach::Above; 2]).unwrap())
}

/// The stations' parameters: `n` of them, evenly spread.
fn stations(n: usize) -> Vec<f64> {
    (0..n).map(|i| i as f64 / (n - 1) as f64).collect()
}

/// Two walls 20 mm apart, each leaving towards the other, both walls of one cylinder of radius
/// `r` (SolidCraft's `two_walls`).
fn two_walls(n: usize, r: f64) -> (Vec<SectionFrame>, Vec<SectionFrame>) {
    stations(n)
        .into_iter()
        .map(|t| {
            let y = 20.0 * t;
            (
                SectionFrame {
                    p: Point3::new(0.0, y, 0.0),
                    leave: Vec3::new(0.0, 1.0, 0.0),
                    bend: Vec3::new(0.0, 0.0, 1.0 / r),
                    bend_change: Vec3::new(0.0, -1.0 / (r * r), 0.0),
                },
                SectionFrame {
                    p: Point3::new(0.0, y + 20.0, 0.0),
                    leave: Vec3::new(0.0, -1.0, 0.0),
                    bend: Vec3::new(0.0, 0.0, 1.0 / r),
                    bend_change: Vec3::new(0.0, 1.0 / (r * r), 0.0),
                },
            )
        })
        .unzip()
}

/// Across a boundary at `w`: five samples a step `h` apart from `u0` along `du`, read back as
/// the position, the unit tangent and the curvature vector along that direction.
fn across(out: &Bridged, u0: f64, du: f64, w: f64, h: f64) -> (Point3, Vec3, Vec3) {
    let q: Vec<Vec3> = (0..5)
        .map(|k| at(out, u0 + du * f64::from(k) * h, w).to_vec())
        .collect();
    let d1 = (q[0] * -25.0 + q[1] * 48.0 + q[2] * -36.0 + q[3] * 16.0 + q[4] * -3.0)
        * (1.0 / (12.0 * h));
    let d2 = (q[0] * 35.0 + q[1] * -104.0 + q[2] * 114.0 + q[3] * -56.0 + q[4] * 11.0)
        * (1.0 / (12.0 * h * h));
    let s = d1.length();
    let t = d1 * (1.0 / s);
    let bend = (d2 - t * d2.dot(t)) * (1.0 / (s * s));
    (Point3::ORIGIN + q[0], t, bend)
}

fn angle_deg(a: Vec3, b: Vec3) -> f64 {
    let c = a.dot(b) / (a.length() * b.length());
    fmath::acos(c.clamp(-1.0, 1.0)).to_degrees()
}

/// One G2 side at every station: on its boundary, leaving along its tangent with its wall's
/// curvature.
fn check_side(out: &Bridged, frames: &[SectionFrame], u0: f64, du: f64) {
    for (f, w) in frames.iter().zip(stations(frames.len())) {
        let (p, t, bend) = across(out, u0, du, w, 1e-3);
        let gap = p.distance(f.p);
        assert!(gap < 1e-9, "station {w}: {p:?} vs {:?} ({gap:.2e})", f.p);
        let a = angle_deg(t, f.leave);
        assert!(
            a < ANGLE_TOL,
            "station {w}: leaves {t:?}, not {:?}",
            f.leave
        );
        let off = (bend - f.bend).length() / f.bend.length();
        assert!(
            off < CURV_TOL,
            "station {w}: curvature {bend:?} vs the wall's {:?}",
            f.bend
        );
    }
}

/// SolidCraft's `a_crown_shapes_the_middle_without_touching_the_boundary_rows`
/// (`crates/kernel-solidcore/src/boundary_tests.rs`): two G2 walls of a cylinder of radius 10,
/// 20 mm apart, bridged at crowns -0.5, 0, 1 and 2. The interior stays between the walls (finite,
/// y within the band), the middle sits midway, each side keeps its point, tangent and curvature,
/// and every fuller crown moves the middle.
#[test]
fn a_crown_shapes_the_middle_without_touching_the_boundary_rows() {
    let (n, r) = (9, 10.0);
    let (a, b) = two_walls(n, r);
    let mut middles = Vec::new();
    for crown in [-0.5, 0.0, 1.0, 2.0] {
        let out = boundary_patch(
            &[
                Boundary {
                    frames: a.clone(),
                    order: EndOrder::G2,
                },
                Boundary {
                    frames: b.clone(),
                    order: EndOrder::G2,
                },
            ],
            crown,
            n,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        for i in 0..9 {
            for j in 0..9 {
                let q = at(&out, f64::from(i) / 8.0, f64::from(j) / 8.0);
                assert!(
                    q.x.is_finite() && q.z.is_finite() && (-2.0..=42.0).contains(&q.y),
                    "crown {crown}: the interior stays between the walls: {q:?}"
                );
            }
        }
        let mid = at(&out, 0.5, 0.5);
        assert!(
            (18.0..=22.0).contains(&mid.y),
            "crown {crown}: the middle sits midway in the 20 mm band: {mid:?}"
        );
        middles.push(mid.z);
        check_side(&out, &a, 0.0, 1.0);
        check_side(&out, &b, 1.0, -1.0);
    }
    assert!(
        middles.windows(2).all(|w| (w[1] - w[0]).abs() > 1e-9),
        "a fuller crown moves the middle: {middles:?}"
    );
}
