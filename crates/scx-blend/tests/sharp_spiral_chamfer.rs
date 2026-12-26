// Written for solidcorex. Apache-2.0.
//! An equal chamfer on a helical edge (row `PF5465`, Brett's SolidCraft design `sharp_spiral`,
//! its cause C4), built here from plain values: the ellipse `(5 cos t, 10 sin t)` swept 10 up
//! Z turning 270 degrees (a helicoid, `k` = 27 degrees per mm), less the r 6 cylinder on Z,
//! leaves two congruent blades. Each blade's inner edges, where the cylinder meets the
//! helicoid, are helices (r 6, pitch 13.333) whose faces both bend in the plane square to the
//! edge, at a constant dihedral.
//!
//! Ruling D59 measures a chamfer's distance on a bending face along the face's own section
//! by the plane square to the edge. The blade, its edge and such a chamfer are each carried to
//! themselves by the sweep's screw motion, so the chamfer takes 10 times the area it removes
//! from one horizontal slice; the slice's area is the section's segment between the two feet
//! carried back to `z = 0` by the screw (`truth` below, by the feet solved on each section and
//! the slice's boundary integrated; the peer's own derivation agrees to 1e-6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The two blades: the twisted elliptic sweep less the r 6 cylinder.
fn blades() -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let (top, bottom) = (q(0.0, 10.0), q(0.0, -10.0));
    let half = |a: Point2, b: Point2| {
        Segment::ellipse(
            q(0.0, 0.0),
            Vec2::new(0.0, 10.0),
            0.5,
            [a, b],
            Sense::Forward,
        )
    };
    let profile = Region::new(
        vec![half(top, bottom), half(bottom, top)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: 270.0_f64.to_radians(),
        ..Shape::PLAIN
    });
    let swept = sweep(
        &profile,
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let bore = cylinder(
        &Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap(),
        mm(6.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&swept, &bore, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The edge through `at`, `None` if none.
fn edge_at(b: &Brep, at: Point3) -> Option<EdgeId> {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                (curve.point(t) - at).length() < 1e-2
            })
        })
        .map(scx_brep::Edge::id)
}

/// The inner edge whose start, at `z = 0`, is `(x0, y0)` on the r 6 circle, carried by the
/// screw (either sense: the sweep's twist sense is the kernel's): its edges in order, more
/// than one where a seam's vertex splits it (as SolidCraft's tangent chain picks them).
fn inner(b: &Brep, x0: f64, y0: f64) -> Vec<EdgeId> {
    let turn = 270.0_f64.to_radians() / 10.0;
    let along = |sense: f64| -> Vec<EdgeId> {
        let mut out: Vec<EdgeId> = Vec::new();
        for z in [0.5, 2.5, 5.0, 7.5, 9.5] {
            let (s, c) = fmath::sin_cos(sense * turn * z);
            if let Some(e) = edge_at(b, Point3::new(c * x0 - s * y0, s * x0 + c * y0, z))
                && !out.contains(&e)
            {
                out.push(e);
            }
        }
        out
    };
    let up = along(1.0);
    if up.is_empty() { along(-1.0) } else { up }
}

/// Edge A of the blade on `+y` at `z = 0` (from `(4.6188, 3.8297, 0)`), or its twin on the
/// other blade (`other`), turned a half turn about Z.
fn edge_a(b: &Brep, other: bool) -> Vec<EdgeId> {
    let (x0, y0) = ((64.0_f64 / 3.0).sqrt(), (44.0_f64 / 3.0).sqrt());
    if other {
        inner(b, -x0, -y0)
    } else {
        inner(b, x0, y0)
    }
}

/// Edge B of the blade on `+y` (from `(-4.6188, 3.8297, 0)`).
fn edge_b(b: &Brep) -> Vec<EdgeId> {
    let (x0, y0) = ((64.0_f64 / 3.0).sqrt(), (44.0_f64 / 3.0).sqrt());
    inner(b, -x0, y0)
}

fn chamfer(b: &Brep, e: Vec<EdgeId>, d: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: e,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .map(|d| d.done.body)
        .map_err(|e| format!("{e}"))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class == Class::Solid
}

/// Both blades' volume, twice the one blade's `272.6228735` (the peer's, and scx's own).
const BLADES: f64 = 2.0 * 272.622_873_5;

/// D59's truth: one blade less the chamfer `d` on one inner edge, at `d` 0.25, 0.5 and 1
/// (module docs; the peer's 271.815824, 269.342826, 259.104659). The pin's law, which scx
/// built before (the chain wedge's fixed offsets, feet 0.471 and 0.462 of a 0.5), takes
/// 271.875994, 269.774106 and 261.995446: 2.2e-4 to 1.1e-2 of the volume away.
const TRUTH: [(f64, f64); 3] = [(0.25, 271.815_825), (0.5, 269.342_827), (1.0, 259.104_660)];

fn truth(d: f64) -> f64 {
    TRUTH
        .iter()
        .find(|(x, _)| (x - d).abs() < 1e-12)
        .map(|(_, v)| *v)
        .unwrap()
}

/// The chamfer on edge `e` at `d` takes the truth's volume from its blade, within 2e-7 of the
/// whole (1.1e-4 mm^3: the truth's own quadrature is good to 1e-6, the sampled net's fit
/// to about 1e-5 per mm^3 taken), and the result is a solid.
fn takes_truth(b: &Brep, e: Vec<EdgeId>, d: f64, proofs: Proofs) {
    let done = chamfer(b, e, d, proofs).unwrap();
    let v = vol(&done);
    let want = BLADES - 272.622_873_5 + truth(d);
    assert!((v - want).abs() <= 2e-7 * want, "{v} against {want}");
    assert!(solid(&done));
}

#[test]
fn sharp_spiral_blades() {
    let v = vol(&blades());
    assert!((v - BLADES).abs() <= 1e-8 * BLADES, "{v}");
}

#[test]
fn sharp_spiral_chamfer_a_quarter() {
    let b = blades();
    takes_truth(&b, edge_a(&b, false), 0.25, Proofs::Sample);
}

#[test]
fn sharp_spiral_chamfer_a_half() {
    let b = blades();
    takes_truth(&b, edge_a(&b, false), 0.5, Proofs::Sample);
}

#[test]
fn sharp_spiral_chamfer_b_quarter() {
    let b = blades();
    takes_truth(&b, edge_b(&b), 0.25, Proofs::Sample);
}

#[test]
fn sharp_spiral_chamfer_other_a_one() {
    let b = blades();
    takes_truth(&b, edge_a(&b, true), 1.0, Proofs::Sample);
}

#[test]
fn sharp_spiral_chamfer_a_half_prove() {
    let b = blades();
    takes_truth(&b, edge_a(&b, false), 0.5, Proofs::Prove);
}
