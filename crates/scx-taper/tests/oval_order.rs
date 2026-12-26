// Written for solidcorex. Apache-2.0.
//! The faces' order round the edges of a tapered oval (row PF7883): its walls are drafted conics,
//! whose normal the check encloses from their definition. Every order of a right one is decided;
//! a cap bent through its wall along part of a rim is found.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Findings, Scope, check};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_taper::{Corner, Span, Taper, extrude};

/// The oval's semi-axes and height, mm.
const A: f64 = 10.0;
const B: f64 = 15.0;
const HEIGHT: f64 = 10.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The ellipse of `A` and `B` in its four quarters, raised with the taper `degrees`, positive
/// narrowing upward.
fn oval(frame: &Frame, degrees: f64) -> Brep {
    let p = Point2::new;
    let ends = [p(A, 0.0), p(0.0, B), p(-A, 0.0), p(0.0, -B)];
    let outer = (0..4)
        .map(|i| {
            Segment::ellipse(
                p(0.0, 0.0),
                Vec2::new(A, 0.0),
                B / A,
                [ends[i], ends[(i + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect();
    let region = Region::new(outer, Vec::new(), Document::default().resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(HEIGHT));
    let taper = Taper::new(degrees.to_radians(), Corner::Extend);
    with_cx(Proofs::Prove, |cx| {
        extrude(&region, frame, span, taper, cx).unwrap().body
    })
}

fn read(body: &Brep, proofs: Proofs) -> Findings {
    with_cx(proofs, |cx| check(body, cx, Scope::Full).unwrap())
}

#[test]
fn every_order_round_a_tapered_oval_is_decided() {
    let tilted = Frame::new(
        Point3::new(120.0, -40.0, 60.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap();
    for frame in [Frame::WORLD, tilted] {
        for degrees in [5.0, -5.0, 0.5, 20.0] {
            let body = oval(&frame, degrees);
            assert_eq!((body.faces().count(), body.edges().count()), (6, 12));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let f = read(&body, proofs);
                assert!(f.list.is_empty(), "{degrees} {proofs:?}: {:?}", f.list);
                assert!(
                    f.undecided.is_empty(),
                    "{degrees} {proofs:?}: {:?}",
                    f.undecided
                );
            }
        }
    }
}

/// Where the bent cap passes through the wall, as `x`.
const PASSES: f64 = 7.0;
/// Where the bent cap keeps the plane's slope at the rim.
const LEVEL: f64 = 5.0;

/// `body`'s cap on the plane `z = 0` bent to `z = c (1 - x^2 / A^2 - y^2 / B^2)(x - LEVEL)`: 0
/// all along the rim, where it climbs inward at `c |g| (x - LEVEL)`, `g` the bracket's gradient.
/// The wall, square to the rim, climbs inward at `1 / tan`, so with `c` that over
/// `|g| (PASSES - LEVEL)` at `x = PASSES` the cap is under the wall short of it and past the wall
/// from there to the oval's end.
fn bent(body: Brep, degrees: f64) -> Brep {
    let y = B * (1.0 - PASSES * PASSES / (A * A)).sqrt();
    let g = 2.0 * Vec2::new(PASSES / (A * A), y / (B * B)).length();
    let c = 1.0 / (scx_num::fmath::tan(degrees.to_radians()) * g * (PASSES - LEVEL));
    let (cap, plane) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().origin().z.abs() < 1e-9 => Some((f.id(), *p)),
            _ => None,
        })
        .unwrap();
    // The net in the plane's own parameters, so the rim's pcurves stay as they are: a cubic
    // through its values at the thirds in each direction, exact for the bend's degrees.
    let frame = plane.frame();
    let (o, ex, ey) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let half = 16.0;
    let point = |u: f64, v: f64| {
        let q = o + ex * u + ey * v;
        let inside = 1.0 - q.x * q.x / (A * A) - q.y * q.y / (B * B);
        Vec3::new(q.x, q.y, c * inside * (q.x - LEVEL))
    };
    let third = |i: usize| half * (2.0 * i as f64 / 3.0 - 1.0);
    let bezier = |f: [Vec3; 4]| {
        [
            f[0],
            (f[0] * -5.0 + f[1] * 18.0 - f[2] * 9.0 + f[3] * 2.0) * (1.0 / 6.0),
            (f[0] * 2.0 - f[1] * 9.0 + f[2] * 18.0 - f[3] * 5.0) * (1.0 / 6.0),
            f[3],
        ]
    };
    let rows = [0, 1, 2, 3].map(|i| bezier([0, 1, 2, 3].map(|j| point(third(i), third(j)))));
    let columns = [0, 1, 2, 3].map(|j| bezier(rows.map(|row| row[j])));
    let net = (0..16)
        .map(|k| columns[k % 4][k / 4])
        .map(|q| [q.x, q.y, q.z])
        .collect();
    let knots = || {
        let ends = [-half, half].into_iter();
        KnotVector::new(3, ends.flat_map(|k| [k; 4]).collect()).unwrap()
    };
    let cap_net = NurbsSurface::new(knots(), knots(), Net::new(4, 4, net).unwrap(), None).unwrap();
    let mut d = body.into_draft();
    d.face_mut(cap).unwrap().surface = Surface::Nurbs(Arc::new(cap_net));
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The rim's two quarters at `x > 0` are right at their middles, where the finish reads them, and
/// wrong from `x = 7` on; the two at `x < 0` are right all along.
#[test]
fn a_cap_bent_through_an_ovals_wall_is_found() {
    let degrees = 5.0;
    let body = bent(oval(&Frame::WORLD, degrees), degrees);
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(0.5 * (interval.min() + interval.max()));
                q.z.abs() < 1e-9 && q.x > 0.0
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 2);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let f = read(&body, proofs);
        let mut found: Vec<EdgeId> = Vec::new();
        for x in &f.list {
            let Finding::RadialOrder { edge, at, .. } = x else {
                continue;
            };
            let EdgeShape::Curve { curve, .. } = body.edge(*edge).unwrap().shape() else {
                panic!("a curve edge");
            };
            // the bracket holds the place where the two pass through each other
            let (p, q) = (curve.point(at.lo).x, curve.point(at.hi).x);
            assert!(
                p.min(q) <= PASSES && PASSES <= p.max(q) && (p - q).abs() < 1e-3,
                "{proofs:?}: found from {p} to {q}"
            );
            found.push(*edge);
        }
        found.sort();
        assert_eq!(found, rim, "{proofs:?}: {f:?}");
    }
}
