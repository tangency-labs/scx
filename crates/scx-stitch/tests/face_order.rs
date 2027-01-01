// Written for solidcorex. Apache-2.0.
//! Whether two closed sets of loose faces only touch is told by where they lie, not by the order or
//! the direction their faces are given in, and as well of spline copies as of planes and cylinders
//! (issue 3991). Truth is the bodies the faces came from; the sets that cross do so by construction.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{SolidFault, StitchError, StitchRefusal};
use scx_surface::Surface;
use scx_testkit::bodies::made;

mod common;
use common::*;

/// The coincidence of the default document, in mm.
const ZONE: f64 = 1.0e-5;
/// The orders each pair is given in.
const ORDERS: u64 = 10;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::default()
}

/// An upright frame at `o`, its x axis `seam` round from the world's.
fn up(o: [f64; 3], seam: f64) -> Frame {
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    Frame::new(Point3::from_array(o), Vec3::Z, x).unwrap()
}

fn boxed(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&up(o, 0.0), size.map(mm), &doc()).unwrap().body
}

fn rod(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&up(o, 0.6131), mm(r), mm(h), &doc())
        .unwrap()
        .body
}

/// `b` with its planes and cylinders as nets, those of its planes `pad` wider than the faces.
fn splined(b: &Brep, pad: f64) -> Brep {
    let mut d = b.edit();
    for f in b.faces() {
        let uv = f.uv_box().unwrap();
        let (u, v) = (uv.x_interval(), uv.y_interval());
        let net = match f.surface() {
            Surface::Plane(_) => {
                let over = Extent2d::from_bounds(
                    u.min() - pad,
                    v.min() - pad,
                    u.max() + pad,
                    v.max() + pad,
                )
                .unwrap();
                f.surface().to_nurbs(&over).unwrap()
            }
            Surface::Cylinder(c) => {
                let turn = core::f64::consts::TAU * c.radius().mm();
                let over = Extent2d::from_bounds(0.0, v.min(), turn, v.max()).unwrap();
                f.surface().to_nurbs(&over).unwrap().with_periods()
            }
            s => panic!("{s:?}"),
        };
        d.edit_face(f.id(), |r| r.surface = Surface::Nurbs(Arc::new(net)));
    }
    finish(d)
}

fn turned(sheet: &Brep) -> Brep {
    let mut d = sheet.edit();
    d.reverse_sheet(&doc()).unwrap();
    finish(d)
}

/// The next of a fixed run of numbers.
fn next(x: &mut u64) -> usize {
    *x ^= *x << 13;
    *x ^= *x >> 7;
    *x ^= *x << 17;
    usize::try_from(*x >> 33).unwrap()
}

/// Stitches the faces of `bodies` in [`ORDERS`] orders, every other time some of them turned over,
/// under both modes in turn.
fn each_order(bodies: &[Brep; 2], mut told: impl FnMut(Result<scx_stitch::Stitched, StitchError>)) {
    let sheets: Vec<[Brep; 2]> = bodies
        .iter()
        .flat_map(|b| explode(b, |_| false))
        .map(|s| [turned(&s), s])
        .collect();
    let mut x = 0x9E37_79B9_7F4A_7C15;
    for n in 0..ORDERS {
        let mut order: Vec<usize> = (0..sheets.len()).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, next(&mut x) % (i + 1));
        }
        let list: Vec<&Brep> = order
            .iter()
            .map(|&k| {
                &sheets[k][usize::from(n.is_multiple_of(2) || next(&mut x).is_multiple_of(2))]
            })
            .collect();
        let proofs = if n % 4 < 2 {
            Proofs::Prove
        } else {
            Proofs::Sample
        };
        told(run_under(&list, proofs));
    }
}

/// Each order gives `bodies` back as two solids, each clean, and neither deep in the other.
fn stand_apart(what: &str, bodies: &[Brep; 2]) {
    let mut want = bodies.each_ref().map(vol);
    want.sort_by(f64::total_cmp);
    each_order(bodies, |got| {
        let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(got.report.left.is_empty(), "{what}");
        let body = &got.done.body;
        assert_eq!(regions(body), (2, 0), "{what}");
        // two solids that touch in one body are told of, and so are two faces that lie on each other,
        // by how wide they do; none is told of for how deep one solid is in the other
        let whole = scx_check::check(body, &mut PlainCx::new().cx(&doc()), Scope::Full);
        for f in whole.unwrap().list {
            let deep = matches!(&f, Finding::FacesCross { depth, .. } if depth.lower() < 1.0);
            assert!(!deep, "{what}: {f:?}");
        }
        let mut vols = Vec::new();
        for r in body.lumps() {
            let one = body.part(&[r], &doc()).unwrap().0;
            vols.push(vol(&one));
            let found = scx_check::check(&one, &mut PlainCx::new().cx(&doc()), Scope::Full);
            assert!(found.unwrap().is_clean(), "{what}");
        }
        vols.sort_by(f64::total_cmp);
        for (got, want) in vols.iter().zip(want) {
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got} of {want}");
        }
    });
}

/// Each order is refused, as a crossing.
fn cross(what: &str, bodies: &[Brep; 2]) {
    each_order(bodies, |got| {
        let e = got.err().unwrap_or_else(|| panic!("{what}: stitched"));
        assert!(
            matches!(
                e,
                StitchError::Refused(StitchRefusal::NotSolid {
                    why: SolidFault::Crossing,
                    ..
                })
            ),
            "{what}: {e:?}"
        );
    });
}

/// Both as they are, the one or the other as nets, and both.
fn each_kind([a, b]: &[Brep; 2], mut then: impl FnMut(&str, &[Brep; 2])) {
    then("as they are", &[a.clone(), b.clone()]);
    then("the first as nets", &[splined(a, 1.0), b.clone()]);
    then("the second as nets", &[a.clone(), splined(b, 2.0)]);
    then("nets", &[splined(a, 1.0), splined(b, 2.0)]);
}

fn box_on_box(off: f64) -> [Brep; 2] {
    [
        boxed([0.0; 3], [20.0, 20.0, 10.0]),
        boxed([5.0, 5.0, 10.0 + off], [10.0; 3]),
    ]
}

fn rod_on_rod(off: f64) -> [Brep; 2] {
    [
        rod([0.0; 3], 5.0, 7.0),
        rod([0.0, 0.0, 7.0 + off], 3.0, 3.0),
    ]
}

/// A box standing on a box stays a body of its own whatever the order, at up to the coincidence off
/// or in, and one sunk by twice that, or more, is refused.
#[test]
fn a_box_on_a_box_is_told_the_same_in_every_order() {
    for off in [0.0, 0.5, 1.0, 1.5, -0.5, -1.0] {
        each_kind(&box_on_box(off * ZONE), |kind, b| {
            stand_apart(&format!("{off} zones, {kind}"), b);
        });
    }
    for sunk in [2.0, 10.0, 1000.0] {
        each_kind(&box_on_box(-sunk * ZONE), |kind, b| {
            cross(&format!("sunk {sunk} zones, {kind}"), b);
        });
    }
}

/// Two bars laid across each other, no corner of either in the other: sunk by the resolution they stand
/// apart, and by a twenty thousandth of it more they cross, at the origin and 4 m out.
#[test]
fn crossed_bars_are_told_the_same_in_every_order() {
    for z in [0.0, 4000.0] {
        let bars = |sunk: f64| {
            [
                boxed([0.0, -5.0, z], [20.0, 10.0, 10.0]),
                boxed([5.0, -10.0, z + 10.0 - sunk * ZONE], [10.0, 20.0, 10.0]),
            ]
        };
        each_kind(&bars(1.0), |kind, b| {
            stand_apart(&format!("bars {z} out, {kind}"), b);
        });
        for sunk in [1.00005, 1.000_099, 1.5] {
            each_kind(&bars(sunk), |kind, b| {
                cross(&format!("bars {z} out, sunk {sunk} zones, {kind}"), b);
            });
        }
    }
}

#[test]
fn a_rod_on_a_rod_is_told_the_same_in_every_order() {
    for off in [0.0, 1.0] {
        each_kind(&rod_on_rod(off * ZONE), |kind, b| {
            stand_apart(&format!("{off} zones, {kind}"), b);
        });
    }
    // sunk by the resolution, as drawn and leaning 3.7 m out, where the rods' own walls are rounded by
    // more, read from the origin, than their coordinates are
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let out = Affine::translation(Vec3::new(3000.0, -2000.0, 1000.0));
    let there = rod_on_rod(-ZONE).map(|b| {
        let mut d = b.edit();
        d.transform(&lean, &doc()).unwrap();
        d.transform(&out, &doc()).unwrap();
        finish(d)
    });
    for (what, rods) in [("sunk by one", rod_on_rod(-ZONE)), ("leaning", there)] {
        stand_apart(what, &rods);
    }
    for sunk in [2.0, 1000.0] {
        each_kind(&rod_on_rod(-sunk * ZONE), |kind, b| {
            cross(&format!("sunk {sunk} zones, {kind}"), b);
        });
    }
}

/// A post on a box and a peg through a bore of its own size: a round rim on a flat face, and one round
/// wall on another. Sunk a hundredth, or through a block with no bore, they cross.
#[test]
fn round_bodies_are_told_the_same_in_every_order() {
    let post = |z: f64| rod([10.0, 10.0, z], 4.0, 16.0);
    let hole = made::Hole {
        centre: [10.0, 10.0],
        radius: 4.0,
    };
    let plate = made::plate(&up([0.0; 3], 0.0), [20.0; 2], mm(12.0), &[hole], &doc());
    let plate = plate.unwrap().body;
    let block = boxed([0.0; 3], [20.0, 20.0, 12.0]);
    for (what, there, sunk) in [
        (
            "post on box",
            [block.clone(), post(12.0)],
            [block.clone(), post(11.99)],
        ),
        ("peg", [plate, post(-2.0)], [block, post(-2.0)]),
    ] {
        each_kind(&there, |kind, b| stand_apart(&format!("{what}, {kind}"), b));
        each_kind(&sunk, |kind, b| cross(&format!("{what}, sunk, {kind}"), b));
    }
}
