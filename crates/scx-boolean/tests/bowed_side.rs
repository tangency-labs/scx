// Written for solidcorex. Apache-2.0.
//! A bar with a round top less everything above a plane through both top corners of its end
//! (beside row PF7573, whose lost curve no Boolean here showed: a guard): the end's arch bows away from the plane between the corners, so the cut
//! runs over the top from one corner of the face to the other. The top is a cylinder of
//! radius 10 about the `y` axis above `z = 6`, or its NURBS image.
//!
//! Truth: the plane `z = 6 + k y` takes the wedge over `0 <= y <= (z - 6) / k`, so the volume
//! removed is `(M - 6 A) / k` with `A` the arch's area above `z = 6` and `M` its moment
//! `(2/3) 8^3`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// The bar's length along `y`.
const LENGTH: f64 = 20.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run(a: &Brep, b: &Brep, which: BooleanOp, proofs: Proofs) -> Result<Brep, String> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bar: `x^2 + z^2 <= 100`, `z >= 6`, `0 <= y <= 20`; its round top a NURBS net where
/// `net` is set.
fn bar(net: bool) -> Brep {
    let doc = Document::default();
    let along = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    );
    let round = made::cylinder(&along.unwrap(), mm(10.0), mm(LENGTH), &doc)
        .unwrap()
        .body;
    let low = Frame::new(
        Point3::new(-20.0, -5.0, 6.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let half = made::block(&low.unwrap(), [40.0, 30.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    let bar = run(&round, &half, BooleanOp::Intersect, Proofs::Prove).unwrap();
    if !net {
        return bar;
    }
    let swaps: Vec<(FaceId, Surface)> = bar
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let b = f.uv_box().unwrap();
            let snap = |x: f64| {
                if (x - x.round()).abs() < 1e-9 {
                    x.round()
                } else {
                    x
                }
            };
            let over = Extent2d::from_bounds(
                b.x_interval().min(),
                snap(b.y_interval().min()),
                b.x_interval().max(),
                snap(b.y_interval().max()),
            );
            (
                f.id(),
                Surface::Nurbs(Arc::new(f.surface().to_nurbs(&over.unwrap()).unwrap())),
            )
        })
        .collect();
    assert_eq!(swaps.len(), 1);
    let mut draft = bar.into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A block over the plane `z = 6 + k y`.
fn above(k: f64) -> Brep {
    let n = Vec3::new(0.0, -k, 1.0) * (1.0 / fmath::hypot(1.0, k));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let o = Point3::new(0.0, 0.0, 6.0) - (x + n.cross(x)) * 30.0;
    let doc = Document::default();
    made::block(&Frame::new(o, n, x).unwrap(), [60.0; 3].map(mm), &doc)
        .unwrap()
        .body
}

#[test]
fn a_plane_through_both_corners_of_an_arched_end_cuts_it() {
    let area = 100.0 * fmath::acos(0.6) - 48.0;
    let mut bad = Vec::new();
    for k in [0.5, 1.0, 1.7, 3.0] {
        let wedge = (1024.0 / 3.0 - 6.0 * area) / k;
        for net in [false, true] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (which, want) in [
                    (BooleanOp::Subtract, area * LENGTH - wedge),
                    (BooleanOp::Intersect, wedge),
                ] {
                    let name = format!("k {k} net {net} {proofs:?} {which:?}");
                    match run(&bar(net), &above(k), which, proofs) {
                        Err(e) => bad.push(format!("{name}: {e}")),
                        Ok(b) => {
                            let v = volume(&b);
                            if (v - want).abs() > 1e-6 {
                                bad.push(format!("{name}: {v} for {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
