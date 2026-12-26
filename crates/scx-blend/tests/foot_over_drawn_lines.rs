// Written for solidcorex. Apache-2.0.
//! Row PF9587: a boss on a cube whose top is cut into pieces by lines drawn round the boss (two
//! squares), the boss's foot rounded over the lines. The lines part the top's faces and nothing
//! else, so the solid is the uncut cube's, whose round adds `2 pi (R + c) A` (Pappus: the
//! section's area `A = r^2 (1 - pi/4)`, its centroid `c = r (10 - 3 pi) / (3 (4 - pi))` off the
//! wall), and what the round leaves of the lines is still there.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const BOSS: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn frame(o: [f64; 3]) -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn edges(body: &Brep, keep: impl Fn(&Curve, Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => keep(curve, curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The cube of 20 on `z = 0`, the boss 10 high on its top.
fn cube() -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
    let boss = made::cylinder(&frame([0.0, 0.0, 20.0]), mm(BOSS), mm(10.0), &doc).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &boss.body, BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// The faces of the cube's top.
fn tops(body: &Brep) -> Vec<FaceId> {
    body.faces()
        .filter(|f| {
            f.uses().all(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0]
                    .iter()
                    .all(|&s| (curve.point(interval.evaluate(s)).z - 20.0).abs() < 1e-6),
                EdgeShape::Collapsed => false,
            })
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// `body` with the squares of half-widths `halves` about the axis drawn on its top.
fn drawn(body: &Brep, halves: &[f64]) -> Brep {
    let mut cuts = Vec::new();
    for h in halves {
        let c = [[-h, -h], [*h, -h], [*h, *h], [-h, *h]].map(|[x, y]| Point3::new(x, y, 20.0));
        for i in 0..4 {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            let over = Extent1d::new(0.0, (b - a).length()).unwrap();
            let line = Line::new(a, (b - a) * (1.0 / (b - a).length())).unwrap();
            cuts.push(Cut::over(Curve::Line(line), over));
        }
    }
    let &[top] = tops(body).as_slice() else {
        panic!("one top");
    };
    with_cx(Proofs::Prove, |cx| imprint_curves(body, top, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// The contact is the circle of radius `6 + r`. Squares of half-widths 6.5 and 8.5, whose corners
/// lie 9.192 and 12.021 off the axis: at 1 it crosses the inner square alone, whose corners are
/// left, and at 3 both: the inner square's corners are left, the ring between the squares falls into
/// four, and with the top outside, 9 faces. At 3.5 it is past the whole inner square: 5.
#[test]
fn a_foot_round_over_lines_drawn_on_its_floor_is_the_uncut_floors() {
    let cube = cube();
    let cut = drawn(&cube, &[6.5, 8.5]);
    assert_eq!(tops(&cut).len(), 3);
    let foot = edges(&cut, |c, m| {
        matches!(c, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
            && (m.z - 20.0).abs() < 1e-9
    });
    let mut failed = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, pieces) in [(1.0, 6), (3.0, 9), (3.5, 5)] {
            let ask = BlendAsk {
                edges: foot.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let made = with_cx(proofs, |cx| {
                blend_with(&cut, &[ask], &BlendOptions::default(), cx)
            });
            let body = match made {
                Ok(b) => b.done.body,
                Err(e) => {
                    failed.push(format!("{proofs:?} {r}: {e}"));
                    continue;
                }
            };
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&body, cx, Scope::Full).unwrap().class
            });
            let centroid = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
            let ring = 2.0 * PI * (BOSS + centroid) * r * r * (1.0 - PI / 4.0);
            let (v, want) = (vol(&body), 8000.0 + PI * BOSS * BOSS * 10.0 + ring);
            let found = tops(&body).len();
            if class != Class::Solid || (v - want).abs() > 1e-6 || found != pieces {
                failed.push(format!(
                    "{proofs:?} {r}: {class:?}, {v} for {want}, {found} top faces for {pieces}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
