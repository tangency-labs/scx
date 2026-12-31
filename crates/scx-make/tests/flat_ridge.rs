// Written for solidcorex. Apache-2.0.
//! A bar whose top edge lies on a mound's ridge for a way (the review of row PF12600).
//!
//! The mound is one spline net over `|x| <= W`, `|y| <= L`, its top `H a(x) b(y)` above a flat floor:
//! `a = 1 - (x / W)^2`, two smooth halves that meet at a double knot along the ridge, and
//! `b = 1 - (max(0, |y| - flat) / (L - flat))^2`, level for `flat` each way. The bar is a roof of 90 degrees
//! whose edge runs along the ridge at its height: it lies on the mound over the level way, and stands out
//! of it past both ends.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::net_lid;

const W: f64 = 4.0;
const L: f64 = 10.0;
const H: f64 = 3.0;

fn mound(flat: f64, doc: &Document) -> Brep {
    let inner = 0.5 * (L + flat);
    let rise = [0.0, 1.0, 1.0, 1.0, 0.0];
    let mut points = Vec::new();
    for (x, a) in [-W, -0.5 * W, 0.0, 0.5 * W, W].into_iter().zip(rise) {
        for (y, b) in [-L, -inner, 0.0, inner, L].into_iter().zip(rise) {
            points.push([x, y, H * (a * b - 1.0)]);
        }
    }
    let u = KnotVector::new(2, vec![-W, -W, -W, 0.0, 0.0, W, W, W]).unwrap();
    let v = KnotVector::new(2, vec![-L, -L, -L, -flat, flat, L, L, L]).unwrap();
    let net = NurbsSurface::new(u, v, Net::new(5, 5, points).unwrap(), None).unwrap();
    let floor = Frame::new(Point3::new(0.0, 0.0, -H), -Vec3::Z, Vec3::X).unwrap();
    let corners = [[-W, -L], [W, -L], [W, L], [-W, L]];
    let (draft, _) = net_lid(&net, &corners, Some(floor), doc).unwrap();
    draft.finish(doc).unwrap().0
}

/// The roof, its edge along y at z = 0, drawn the way `way` goes.
fn roof(way: f64, doc: &Document) -> Brep {
    let p = Point2::new;
    let corners = [p(0.0, 0.0), p(-5.0, -5.0), p(5.0, -5.0)];
    let sides = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    // the profile's y is z
    let frame = Frame::new(Point3::ORIGIN, Vec3::Y * way, Vec3::X * -way).unwrap();
    let span = Span {
        start: Length::from_mm(-15.0),
        end: Length::from_mm(15.0),
    };
    extrude(&region, &frame, span, &mut PlainCx::new().cx(doc))
        .unwrap()
        .body
}

/// The common part's volume: by Simpson's rule over `y` past the level way, each section in closed form.
/// The roof's side `z = -x` meets the mound's top at the lesser root of `H b x^2 / W^2 - x + H (1 - b)`;
/// nearer the ridge the mound is the lower.
fn common(flat: f64) -> f64 {
    let section = |b: f64| {
        let (q, c) = (H * b / (W * W), H * (1.0 - b));
        let x = 2.0 * c / (1.0 + (1.0 - 4.0 * q * c).sqrt());
        2.0 * (H * b * (x - x * x * x / (3.0 * W * W)) + 0.5 * (H - x) * (H - x))
    };
    let n = 2000;
    let step = (L - flat) / f64::from(n);
    let past: f64 = (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let s = f64::from(i) / f64::from(n);
            weight * section(1.0 - s * s)
        })
        .sum();
    2.0 * flat * section(1.0) + 2.0 * past * step / 3.0
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .volume
}

#[test]
fn a_roof_whose_edge_lies_on_a_level_ridge_is_met_and_joined() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for flat in [0.2, 4.0] {
        let a = mound(flat, &doc);
        let whole = H * (4.0 * W / 3.0) * (2.0 * flat + 4.0 * (L - flat) / 3.0);
        assert!((volume(&a) - whole).abs() < 1e-7 * whole);
        for way in [1.0, -1.0] {
            let b = roof(way, &doc);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for (op, want) in [
                    (BooleanOp::Intersect, common(flat)),
                    (BooleanOp::Union, whole + 750.0 - common(flat)),
                ] {
                    let tag = format!("{op:?} {proofs:?}, level {flat}, way {way}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let body = match boolean(&a, &b, op, &mut cx) {
                        Ok(done) => done.body,
                        Err(e) => {
                            wrong.push(format!("{tag}: {e}"));
                            continue;
                        }
                    };
                    let got = volume(&body);
                    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                    if (got - want).abs() > 1e-7 * want || !found.list.is_empty() {
                        wrong.push(format!("{tag}: {got} for {want}, {:?}", found.list));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
