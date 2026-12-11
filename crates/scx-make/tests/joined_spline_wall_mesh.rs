// Written for solidcorex. Apache-2.0.
//! A closed profile of three lines and a 30-span spline, extruded 5 mm along +z with the
//! spline's spans as one joined wall (row `PF2856`, SolidCraft's
//! `the_issue_spline_is_drawn_with_its_knots`; the profile is in `data/knots_spline_profile.txt`,
//! one segment a line: `line x0 y0 x1 y1` or `cubic x0 y0 x1 y1 x2 y2 x3 y3`). The body was right
//! but its display plan at chord 1e-3 left both caps out (a duplicate point in their boundary),
//! so it enclosed only two thirds of it: the wall's parameter steps ended a few ulps short of a
//! knot where a rim's plan piece ended, and the sliver between held two samples at one point.
//! With the spans as 30 walls it was right.
//!
//! Truth by Cavalieri: every section is the profile, of area `A` by Green's theorem over its
//! pieces (`x y' - y x'` is of degree 5 on a cubic, so three-point Gauss is exact), so the
//! volume is `5 A`. The mesh holds it within its chord times the body's area.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::Span;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{TessSpec, display_plan};
use scx_testkit::mesh as oracle;

const DEPTH: f64 = 5.0;
const CHORD: f64 = 1e-3;

/// The profile's pieces, each its control points (two for a line, four for a cubic).
fn pieces() -> Vec<Vec<Point2>> {
    include_str!("data/knots_spline_profile.txt")
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut w = l.split_whitespace();
            let kind = w.next().unwrap();
            let v: Vec<f64> = w.map(|x| x.parse().unwrap()).collect();
            let p: Vec<Point2> = v.chunks(2).map(|c| Point2::new(c[0], c[1])).collect();
            assert_eq!(p.len(), if kind == "line" { 2 } else { 4 }, "{l}");
            p
        })
        .collect()
}

/// The area inside the pieces, by Green's theorem, exact by three-point Gauss.
fn section_area(pieces: &[Vec<Point2>]) -> f64 {
    let g = 0.6_f64.sqrt();
    let mut a = 0.0;
    for p in pieces {
        if p.len() == 2 {
            a += 0.5 * (p[0].x * p[1].y - p[1].x * p[0].y);
            continue;
        }
        for (t, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
            let t = 0.5 * (t + 1.0);
            let s = 1.0 - t;
            let bw = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            let dw = [
                -3.0 * s * s,
                3.0 * s * (s - 2.0 * t),
                3.0 * t * (2.0 * s - t),
                3.0 * t * t,
            ];
            let at = |c: &[f64; 4], f: fn(&Point2) -> f64| (0..4).map(|i| c[i] * f(&p[i])).sum();
            let (x, y): (f64, f64) = (at(&bw, |q| q.x), at(&bw, |q| q.y));
            let (dx, dy): (f64, f64) = (at(&dw, |q| q.x), at(&dw, |q| q.y));
            // Half the Gauss weight for [0, 1], half for Green's 1/2.
            a += 0.25 * w * (x * dy - y * dx);
        }
    }
    a
}

/// The profile extruded from z = 0 to `DEPTH`; the spline's spans one wall when `joined`.
fn body(joined: bool) -> Brep {
    let doc = Document::default();
    let p = pieces();
    let segs: Vec<Segment> = p
        .iter()
        .map(|q| match q.len() {
            2 => Segment::line(q[0], q[1]),
            _ => Segment::cubic(q[0], q[1], q[2], q[3]),
        })
        .collect();
    // The spline starts at segment 3; each span after its first goes on its curve.
    let joins = if joined {
        vec![(0..segs.len()).map(|i| i > 3).collect::<Vec<bool>>()]
    } else {
        Vec::new()
    };
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    scx_make::extrude_joined(
        &r,
        &joins,
        &f,
        Span::new(Length::from_mm(0.0), Length::from_mm(DEPTH)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn a_joined_spline_wall_meshes_to_the_body_volume() {
    let truth = DEPTH * section_area(&pieces());
    let acc = RelAccuracy::new(1e-9).unwrap();
    let mut failed = Vec::new();
    for joined in [true, false] {
        let b = body(joined);
        let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
        let v = volume(&b, acc, &mut s, &mut budget, &stop).unwrap().value;
        let a = area(&b, acc, &mut s, &mut budget, &stop).unwrap().value;
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "joined {joined}: {v} vs {truth}"
        );
        let spec = TessSpec::new(Length::from_mm(CHORD), b.resolution()).unwrap();
        let (p, stats) = display_plan(&b, &spec, Proofs::Prove, &mut budget, &stop).unwrap();
        assert!(stats.unmeshed.is_empty(), "joined {joined}: {stats:?}");
        let m = p.mesh();
        let o = oracle::Mesh {
            vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: m.triangles.clone(),
        };
        let gap = oracle::volume_gap(&o, truth, oracle::chord_bound(CHORD, a));
        if !gap.holds() {
            failed.push(format!("joined {joined}: {gap:?}"));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
