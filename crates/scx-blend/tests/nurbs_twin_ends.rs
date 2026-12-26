// Written for solidcorex. Apache-2.0.
//! Blends on the NURBS twin of a body that built a valid body of the wrong shape there, where
//! the body's own faces built the right one: the rule that ends the blend read the kind of a
//! face, or stopped a rail short of its crossing. Each against its closed form, on both forms.
//! Geometry promotion is disabled, as the case lab runs a twin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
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

/// `f` under `proofs`, geometry promotion disabled.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    within(Proofs::Prove, |cx| {
        scx_make::block(&at(o), size.map(mm), cx)
    })
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    within(Proofs::Prove, |cx| boolean(a, b, how, cx))
        .unwrap()
        .body
}

/// The edges whose nine points along them all pass `on`.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8)
                .all(|i| on(curve.point(interval.min() + interval.length() * f64::from(i) / 8.0))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `body`'s blend of `size` on `edges` under `proofs`: Full clean, its volume within `room` of
/// `want`, with `faces` faces where given.
fn holds(
    what: &str,
    body: &Brep,
    ask: BlendAsk,
    (want, room, faces): (f64, f64, Option<usize>),
    proofs: Proofs,
) {
    let got = within(proofs, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e}"))
        .done
        .body;
    let report = within(proofs, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what} {proofs:?}: {:?}",
        report.list.first()
    );
    let v = volume(
        &got,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - want).abs() <= room,
        "{what} {proofs:?}: {v} against {want}"
    );
    if let Some(faces) = faces {
        assert_eq!(got.faces().len(), faces, "{what} {proofs:?}");
    }
}

/// The front edge of a notch's floor rounded by all that is left of the front face below it (row
/// `PF6884`): a 100 x 100 x 50 block with a notch 20 wide, 50 deep and 20 high open at the front
/// and the top, its floor's front edge, 30 above the bottom, rounded 30. The round comes down
/// onto the block's bottom front edge and takes `(1 - pi / 4) 30^2` off along the notch's 20; the
/// front face is left in two pieces beside it. On the nets a second edge was once
/// laid over that edge; the insert makes the two one (`Insert::rest_on_edges`, row `PF6447`).
#[test]
fn a_round_down_to_the_bottom_edge_ends_on_it_on_nets() {
    let body = op(
        &block([0.0; 3], [100.0, 100.0, 50.0]),
        &block([40.0, -10.0, 30.0], [20.0, 60.0, 30.0]),
        BooleanOp::Subtract,
    );
    let twin = nurbs_twin(&body, &[]).unwrap().body;
    let want = 480_000.0 - (1.0 - PI / 4.0) * 900.0 * 20.0;
    for (form, b) in [("own", &body), ("twin", &twin)] {
        let front = edges(b, |p| p.y.abs() < 1e-9 && (p.z - 30.0).abs() < 1e-9);
        assert_eq!(front.len(), 1);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = BlendAsk {
                edges: front.clone(),
                size: Size::Radius(mm(30.0)),
                section: Section::Circle,
            };
            holds(form, b, ask, (want, 1e-6, Some(12)), proofs);
        }
    }
}

/// A slot's half-round end and one straight side chamfered in one chain (row `PF6877`): the slot
/// 1.8 wide through a 20 x 20 x 10 block, its end's arc of radius `r = 0.9` about `(0, 8)`, the
/// chamfer 1. At its open end the arc is tangent to the side left as it is, `x = -0.9`, and the
/// chamfer's top rail, the circle of radius `R = r + 1`, crosses that side's line twice, below the
/// arc's centre (past the vertex, on the side) and above it (back inside the arc). It ends at the
/// first. Taken off: the straight's prism, the half ring over the arc, and the part of the ring
/// past the vertex, down to the side's line.
#[test]
fn a_slots_end_chamfer_ends_past_its_tangent_side_on_nets() {
    slots_end(&at([0.0; 3]));
}

/// The same slot stood at an angle: its nets' rulings differ by rounding, and the end is the same.
#[test]
fn a_slots_end_chamfer_at_an_angle_ends_past_its_tangent_side_on_nets() {
    slots_end(
        &Frame::new(
            Point3::new(3.0, -7.0, 11.0),
            Vec3::new(0.3, 0.45, 0.8),
            Vec3::new(1.0, 0.2, -0.1),
        )
        .unwrap(),
    );
}

fn slots_end(stood: &Frame) {
    let (r, d, straight) = (0.9, 1.0, 8.0);
    let at = |o: [f64; 3]| {
        Frame::new(
            stood.to_world(Point3::new(o[0], o[1], o[2])),
            stood.z().into(),
            stood.x().into(),
        )
        .unwrap()
    };
    let block = |o, size: [f64; 3]| {
        within(Proofs::Prove, |cx| {
            scx_make::block(&at(o), size.map(mm), cx)
        })
        .unwrap()
        .body
    };
    let slot = op(
        &block([-r, 0.0, -1.0], [2.0 * r, straight, 12.0]),
        &within(Proofs::Prove, |cx| {
            scx_make::cylinder(&at([0.0, straight, -1.0]), mm(r), mm(12.0), cx)
        })
        .unwrap()
        .body,
        BooleanOp::Union,
    );
    let body = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &slot,
        BooleanOp::Subtract,
    );
    let twin = nurbs_twin(&body, &[]).unwrap().body;
    let whole = 4000.0 - 10.0 * (2.0 * r * straight + 0.5 * PI * r * r);
    // at each depth `z` the ring reaches out to `rho = r + d - z`: the half ring's area
    // `pi (rho^2 - r^2) / 2`, and past the vertex the segment of that circle beyond the side's
    // line, half of it: `(rho^2 acos(r / rho) - r sqrt(rho^2 - r^2)) / 2`, by Simpson's rule in
    // `u`, `rho = r + d u^2`, smooth where the segment opens
    let half_segment = |rho: f64| {
        0.5 * (rho * rho * fmath::acos((r / rho).min(1.0))
            - r * (rho * rho - r * r).max(0.0).sqrt())
    };
    let n = 2000;
    let past: f64 = (0..=n)
        .map(|i| {
            let u = f64::from(i) / f64::from(n);
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * half_segment(r + d * u * u) * 2.0 * d * u
        })
        .sum::<f64>()
        / (3.0 * f64::from(n));
    let ring = PI * (((r + d) * (r + d) * (r + d) - r * r * r) / 3.0 - r * r * d) / 2.0;
    let want = whole - 0.5 * d * d * straight - ring - past;
    assert!((want - 3_836.893_931_512).abs() < 1e-8, "{want}");
    // the ends are cut within the model's approximation tolerance, so the volume within that
    // times the chamfer's area, no more than its length at the outer rail by its width
    let area = (straight + PI * (r + d)) * d * 2.0_f64.sqrt();
    let room = body.resolution().approx().mm() * area;
    assert!(room < 1e-3, "{room}");
    for (form, b) in [("own", &body), ("twin", &twin)] {
        let top = |p: Point3| (p.z - 10.0).abs() < 1e-9;
        let mut picked = edges(b, |p| {
            let p = stood.to_local(p);
            top(p) && (p.x - r).abs() < 1e-9 && (-1e-9..=straight + 1e-9).contains(&p.y)
        });
        picked.extend(edges(b, |p| {
            let p = stood.to_local(p);
            top(p) && (fmath::hypot(p.x, p.y - straight) - r).abs() < 1e-9
        }));
        assert!(picked.len() >= 2, "{form}: {picked:?}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = BlendAsk {
                edges: picked.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            holds(form, b, ask, (want, room, Some(12)), proofs);
        }
    }
}

/// The same slot 1.8 wide under a top that rises `0.3` a millimetre along it, `z = 10 + 0.3 (y - 8)`
/// (rows `PF1992`, `PF6877`): the arc's wedge turns from square at its ends to 17 degrees off it, so
/// the chamfer 1 is held at every station. Its top foot runs 1 off the rim in the sloping plane, and
/// past the arc's open end crosses the line of the side left as it is 62.3 degrees of the arc on.
/// Taken off, integrated apart from the kernel (each wall foot 1 along the cylinder's own section in
/// the plane square to the rim; the same to 1e-10 over 24, 48 and 80 stations, and with a level top
/// the closed form above): over the arc 1.8036751510, past its end down to the side's plane
/// 0.4910465671, and along the straight side `(8 sqrt(1.09) + 0.1) / 2`. A wall foot stands
/// `0.3 / sqrt(1.09)` further along the slot than its station, so beside the arc's ends the wall
/// it is on is the cylinder's and no more the side's plane: 0.0012233760 less on the picked side,
/// and 0.0010909085 more past the open end. The picked side's band is there a face of its own,
/// from the edge on the plane to a foot on the cylinder: one more than under the level top.
#[test]
fn a_held_chamfer_s_rail_ends_past_its_run_on_a_sloping_top() {
    let (r, d, straight, k) = (0.9, 1.0, 8.0, 0.3);
    let slot = op(
        &block([-r, 0.0, -1.0], [2.0 * r, straight, 22.0]),
        &within(Proofs::Prove, |cx| {
            scx_make::cylinder(&at([0.0, straight, -1.0]), mm(r), mm(22.0), cx)
        })
        .unwrap()
        .body,
        BooleanOp::Union,
    );
    let q = fmath::hypot(1.0, k);
    let above = Frame::new(
        Point3::new(-20.0, straight - 30.0 / q, 10.0 - 30.0 * k / q),
        Vec3::new(0.0, -k, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let above = within(Proofs::Prove, |cx| {
        scx_make::block(&above, [mm(40.0), mm(60.0), mm(30.0)], cx)
    })
    .unwrap()
    .body;
    let sloped = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 20.0]),
        &above,
        BooleanOp::Subtract,
    );
    let body = op(&sloped, &slot, BooleanOp::Subtract);
    let twin = nurbs_twin(&body, &[]).unwrap().body;
    let whole = 400.0 * (10.0 - 8.0 * k)
        - 2.0 * r * (10.0 * straight - 0.5 * k * straight * straight)
        - (5.0 * PI * r * r + k * 2.0 * r * r * r / 3.0);
    let side = 0.5 * (straight * q + k / 3.0) - 0.001_223_376_0;
    let want = whole - 1.803_675_151_0 - (0.491_046_567_1 + 0.001_090_908_5) - side;
    let area = (straight * q + PI * (r + d) * q) * d * 2.0_f64.sqrt();
    let room = body.resolution().approx().mm() * area;
    assert!(room < 1e-3, "{room}");
    for (form, b) in [("own", &body), ("twin", &twin)] {
        let top = |p: Point3| (p.z - 10.0 - k * (p.y - straight)).abs() < 1e-7;
        let mut picked = edges(b, |p| {
            top(p) && (p.x - r).abs() < 1e-7 && (-1e-7..=straight + 1e-7).contains(&p.y)
        });
        picked.extend(edges(b, |p| {
            top(p) && p.y > straight - 1e-7 && (fmath::hypot(p.x, p.y - straight) - r).abs() < 1e-7
        }));
        assert!(picked.len() >= 2, "{form}: {picked:?}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = BlendAsk {
                edges: picked.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            holds(form, b, ask, (want, room, Some(13)), proofs);
        }
    }
}
