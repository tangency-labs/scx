// Written for solidcorex. Apache-2.0.
//! A round rod whose seam isn't one straight line: up from its foot, along a circle of the wall, and up
//! again, as other systems write a pipe. The wall's box in uv is then wider than one turn, and no seam
//! lies along the whole of a side of it. A seam bounds no material, so each operation gives what it
//! gives on the rod with a straight seam.
//!
//! A bore of radius `r` straight across a rod of radius `R`, its axis `y` beside the rod's, takes
//! `4 r^2` times the integral of `cos(t)^2 sqrt(R^2 - (y + r sin t)^2)` over a half turn.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_check::{Findings, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::cylinder;

/// The rod's radius and height.
const R: f64 = 10.0;
const H: f64 = 40.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The rod about z from 0 to [`H`], its seam up at the angle 0 to `z`, round by `by`, and up.
fn rod(z: f64, by: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let on = |angle: f64, z: f64| Point3::new(R * fmath::cos(angle), R * fmath::sin(angle), z);
    let ends = [on(0.0, 0.0), on(0.0, z), on(by, z), on(by, H)];
    let [a, b, c, e] = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let circle = |z: f64, x: f64, up: Vec3| {
        let x = Vec3::new(fmath::cos(x), fmath::sin(x), 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
        Curve::Circle(Circle::new(frame, mm(R), Sense::Forward).unwrap())
    };
    let line = |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap());
    let turn = 2.0 * PI;
    let way = if by > 0.0 { Vec3::Z } else { -Vec3::Z };
    let mut edge = |curve, to: f64, ends| {
        let interval = Extent1d::new(0.0, to).unwrap();
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let foot = edge(circle(0.0, 0.0, Vec3::Z), turn, [a, a]);
    let head = edge(circle(H, by, Vec3::Z), turn, [e, e]);
    let low = edge(line(ends[0], ends[1]), 1.0, [a, b]);
    let bend = edge(circle(z, 0.0, way), by.abs(), [b, c]);
    let high = edge(line(ends[2], ends[3]), 1.0, [c, e]);
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let level = |z: f64, up: Vec3| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::X).unwrap();
        (Surface::Plane(Plane::new(frame)), frame)
    };
    let wall = Cylinder::new(level(0.0, Vec3::Z).1, mm(R), Sense::Forward).unwrap();
    let seam = [(low, f), (bend, f), (high, f)];
    let mut around = vec![(foot, f)];
    around.extend(seam);
    around.push((head, r));
    around.extend(seam.iter().rev().map(|&(e, _)| (e, r)));
    for (surface, uses) in [
        (Surface::Cylinder(wall), around),
        (level(0.0, -Vec3::Z).0, vec![(foot, r)]),
        (level(H, Vec3::Z).0, vec![(head, f)]),
    ] {
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [outer, inner], loops))
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A bore of radius `r` across the rod at the height `z`, its axis toward the angle `to` and `y` beside
/// the rod's.
fn bore(r: f64, z: f64, y: f64, to: f64) -> Brep {
    let (s, c) = (fmath::sin(to), fmath::cos(to));
    let from = Point3::new(-30.0 * c - y * s, -30.0 * s + y * c, z);
    let frame = Frame::new(from, Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0)).unwrap();
    cylinder(&frame, mm(r), mm(60.0), &Document::default())
        .unwrap()
        .body
}

/// What the bore takes of the rod.
fn taken(r: f64, y: f64) -> f64 {
    let n = 400_u32;
    let w = PI / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * w - FRAC_PI_2;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            c * c * (R * R - (y + r * s) * (y + r * s)).sqrt()
        })
        .sum();
    4.0 * r * r * sum * w
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full(b: &Brep) -> Findings {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

/// Both cuts, the common part and the join of `rod` and `bore`, in both orders, against the volumes by
/// hand of a bore `r` thick and 60 long that takes `v` of the rod.
fn all_ways(rod: &Brep, bore: &Brep, (r, v): (f64, f64), proofs: Proofs, case: &str) {
    let (whole, tool) = (PI * R * R * H, PI * r * r * 60.0);
    for (a, b, op, want) in [
        (rod, bore, BooleanOp::Subtract, whole - v),
        (bore, rod, BooleanOp::Subtract, tool - v),
        (rod, bore, BooleanOp::Intersect, v),
        (bore, rod, BooleanOp::Union, whole + tool - v),
    ] {
        let body = run(a, b, op, proofs).unwrap_or_else(|e| panic!("{case} {op:?}: {e}"));
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{case} {op:?}: {got}, by hand {want}"
        );
        let found = full(&body);
        assert!(found.is_clean(), "{case} {op:?}: {found:?}");
    }
}

/// Bores that cross the line the seam's foot would make if it ran on up, far above the bend and at
/// it, and one on the seam's corners. They were refused (`LooseSection`): the wall's box starts on
/// that line, and a section was cut there as if the seam ran all along it.
#[test]
fn a_bore_across_the_line_a_seam_has_left_is_built() {
    for (z, by) in [(5.0, 2.0), (5.0, -2.0), (20.0, 2.0)] {
        let rod = rod(z, by);
        for (r, at, y, to) in [
            (3.0, 20.0, 0.0, 0.0),
            (1.0, 25.0, 2.0, 0.0),
            (3.0, 5.0, 0.0, 0.0),
            (3.0, 20.0, 0.0, 2.0),
        ] {
            let bore = bore(r, at, y, to);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("bend {z} {by}, bore {r} {at} {y} {to}, {proofs:?}");
                all_ways(&rod, &bore, (r, taken(r, y)), proofs, &case);
            }
        }
    }
}

/// Bores whose mouth crosses the bend above or below its middle. They were refused (`Build`): the
/// bend bounds the wall's strip in uv on both sides, in one row, and the check's rounding between the
/// two read that row as a stretch covered twice.
#[test]
fn a_bore_over_the_bend_is_built() {
    for by in [2.0, -2.0] {
        let rod = rod(5.0, by);
        for (dz, y, to) in [
            (-1.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (2.0, 3.0, 0.5),
            (2.9, 1.0, 1.5),
        ] {
            let bore = bore(3.0, 5.0 + dz, y, by.signum() * to);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("bend {by}, bore {dz} {y} {to}, {proofs:?}");
                all_ways(&rod, &bore, (3.0, taken(3.0, y)), proofs, &case);
            }
        }
    }
}

/// The rod leaning and away from the origin, and its copy as nets: the same bodies.
#[test]
fn a_leaning_rod_and_a_net_of_it_are_bored_alike() {
    let lean = Affine::from_axes(
        Vec3::new(0.6, 0.64, 0.48),
        Vec3::new(-0.8, 0.48, 0.36),
        Vec3::new(0.0, -0.6, 0.8),
        Point3::new(120.0, -70.0, 33.0),
    );
    let doc = Document::default();
    let moved = |b: &Brep| {
        let mut draft = b.edit();
        draft.transform(&lean, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    let plain = rod(5.0, 2.0);
    let net = nurbs_twin(&plain, &[]).unwrap().body;
    for (z, to) in [(20.0, 0.0), (6.0, 1.0)] {
        let bore = bore(3.0, z, 0.0, to);
        let size = (3.0, taken(3.0, 0.0));
        let case = format!("bore {z} {to}");
        all_ways(
            &moved(&plain),
            &moved(&bore),
            size,
            Proofs::Sample,
            &format!("leaning, {case}"),
        );
        all_ways(&net, &bore, size, Proofs::Sample, &format!("net, {case}"));
    }
}
