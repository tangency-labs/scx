// Written for solidcorex. Apache-2.0.
//! A rod let into the wall of a bent tube that touches the tube's inner face in one place (#4792). The tube is a turn of
//! 1.6 rad about z at a radius of 50, its wall from 13 to 15 round the middle; the rod has the radius 3 and the length 22,
//! starts and ends in the wall and leans 41 degrees from the way of the tube.
//!
//! **Truth.** The rod's axis comes 16 near the tube's middle, 11 along it, and is farther from it everywhere else. So the
//! rod touches the inner face there, 112.1 degrees round the tube, and the cut is a groove in the outer face alone. What
//! the rod and the wall share is by quadrature, outside of scx: in every cross section of the rod, Gauss's rule round
//! the axis over the part that lies within 15 of the tube's middle, to better than 1e-9. A rod moved 1.5e-5 into the tube
//! opens the inner face too, by a lens of 7.5e-9 mm³.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean, intersect};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};

/// The way out of the tube's middle where the rod touches, and how far the rod is moved along it with what it then shares
/// with the wall, mm³: a little more than the resolution either way, and not at all.
const OUT: Vec3 = Vec3::new(-0.293_183_098_6, -0.235_760_078_5, -0.926_531_630_8);
const MOVES: [(f64, f64); 3] = [
    (1.5e-5, 125.930_243_2),
    (0.0, 125.931_862_0),
    (-1.5e-5, 125.933_480_8),
];

fn tube(doc: Document) -> Brep {
    let circle = |r| Segment::circle(Point2::new(50.0, 0.0), r, Sense::Forward);
    let wall = Region::new(
        vec![circle(15.0)],
        vec![vec![circle(13.0)]],
        doc.resolution(),
    )
    .unwrap();
    let section = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let turn = scx_make::Turn::Partial { from: 0.0, to: 1.6 };
    (scx_make::revolve(&wall, &section, turn, &mut PlainCx::new().cx(&doc)).unwrap()).body
}

fn rod(off: f64, doc: Document) -> Brep {
    let start = Point3::new(
        34.273_709_140_896_62,
        38.221_140_099_393_57,
        -17.537_066_811_505_36,
    );
    let along = Vec3::new(0.0, -0.969_118_257_574_634_8, 0.246_596_437_191_423_93);
    let at = Frame::new(start + OUT * off, along, -Vec3::X).unwrap();
    let (radius, long) = (Length::from_mm(3.0), Length::from_mm(22.0));
    (scx_make::cylinder(&at, radius, long, &mut PlainCx::new().cx(&doc)).unwrap()).body
}

fn volume(body: &Brep) -> f64 {
    let (rel, mut budget) = (RelAccuracy::new(1e-10).unwrap(), Budget::unlimited());
    (scx_mass::volume(body, rel, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap()).value
}

/// The curves of the cut are four, all round the outer face: two along the rod's wall and one at each of its ends. The
/// fifth is the lens in the inner face. At the touch itself `intersect` was refused.
#[test]
fn a_rod_let_into_a_bent_tube_touches_its_inner_face() {
    let (doc, stop) = (Document::default(), Stop::new());
    let tube = tube(doc);
    let (own, long) = (volume(&tube), PI * 9.0 * 22.0);
    assert!((own - 1.6 * 50.0 * PI * 56.0).abs() < 1e-5, "{own}");
    let mut bad = Vec::new();
    for (off, shared) in MOVES {
        let rod = rod(off, doc);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            for (a, b, op, want) in [
                (&tube, &rod, BooleanOp::Subtract, own - shared),
                (&rod, &tube, BooleanOp::Subtract, long - shared),
                (&tube, &rod, BooleanOp::Union, own + long - shared),
                (&rod, &tube, BooleanOp::Intersect, shared),
            ] {
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let name = format!("{off:e} away, {op:?}, {proofs:?}");
                let body = match boolean(a, b, op, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        bad.push(format!("{name}: {e:?}"));
                        continue;
                    }
                };
                let got = volume(&body);
                if (got - want).abs() > 1e-5 {
                    bad.push(format!("{name}: {got} mm³, not {want}"));
                }
                if proofs == Proofs::Prove {
                    let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                    if !full.is_clean() {
                        bad.push(format!("{name}: {:?} {:?}", full.list, full.undecided));
                    }
                }
            }
            let curves = if off < 0.0 { 5 } else { 4 };
            for (a, b) in [(&tube, &rod), (&rod, &tube)] {
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = intersect(a, b, &mut cx).map(|m| m.body.edges().count());
                if got.as_ref().ok() != Some(&curves) {
                    bad.push(format!("{off:e} away, {proofs:?}: curves {got:?}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}:\n{bad:#?}", bad.len());
}
