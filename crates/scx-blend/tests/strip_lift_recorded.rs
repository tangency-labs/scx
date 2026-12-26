// Written for solidcorex. Apache-2.0.
//! Row `PF9109`: a chamfer a hair short of its face's width leaves a strip no wider than the
//! resolution, which goes with the chamfer, and the chamfer ends on the strip's far edge. That edge
//! stands off the chamfer by the strip's width times the sine of its slope. The chamfer's use of the
//! edge says so; with nothing said the volume of a turned part was off by the strip over the
//! chamfer's area, the body clean and nothing told.

use core::f64::consts::PI;

use scx_blend::Chamfer;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, moved};

use crate::sc::{block, edges_at, mm, vol, with_cx};

fn chamfered(
    b: &Brep,
    e: &[EdgeId],
    d: f64,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    let ask = scx_blend::BlendAsk {
        edges: e.to_vec(),
        size: scx_blend::Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let options = scx_blend::BlendOptions::default();
    scx_blend::blend_with(b, &[ask], &options, &mut cx).map(|m| m.done.body)
}

/// The uses whose curve on their face stands farther from their edge than they record, or than the
/// fine width of an exact use where they record nothing.
fn past_their_records(b: &Brep) -> Vec<String> {
    let fine = b.resolution().zone().mm() / 1024.0;
    let mut out = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        for u in e.uses() {
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = u.geom()
            else {
                continue;
            };
            let off = (0..=16)
                .map(|i| {
                    let t = interval.evaluate(f64::from(i) / 16.0);
                    (u.face().surface().point(pc.point(t)) - curve.point(t)).length()
                })
                .fold(0.0, f64::max);
            let record = u.bound().map(|r| r.acc.length().mm());
            if off > record.unwrap_or(fine) {
                out.push(format!("{:?}: {off:e} of {record:?}", e.id()));
            }
        }
    }
    out
}

/// A box 10 by 10 or 10 by 12 and 20 high on exact NURBS faces, turned, one upright edge chamfered
/// `short` of 10: it loses `d^2 / 2` over 20.
#[test]
fn a_chamfer_a_hair_short_of_a_turned_nurbs_face_says_how_far_its_edge_stands_off() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let out_there = Affine::translation(Vec3::new(100.0, -30.0, 7.0));
    let level = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), PI / 6.0).unwrap();
    // A regression threshold, no bound: 1e-9 over the chamfer's area, where 6.4e-10 at most was
    // measured here. With no record the volume was off by 1.6e-5 at 1e-6 short.
    let room = 1e-9 * 10.0 * core::f64::consts::SQRT_2 * 20.0;
    let mut missed = Vec::new();
    for deep in [10.0, 12.0] {
        let part = block([0.0; 3], [10.0, deep, 20.0]);
        let e = edges_at(&part, &[[10.0, deep, 10.0]]);
        let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
        for (name, affine) in [
            ("turned", turn),
            ("moved", out_there * turn),
            ("level", level),
        ] {
            let map = Map {
                name,
                affine,
                scale: 1.0,
            };
            let at = moved(&nets, &map).unwrap();
            for short in [3e-6, 1e-6, 1e-7] {
                let d = 10.0 - short;
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("{deep} {name} {short:e} {proofs:?}");
                    let out = chamfered(&at, &e, d, proofs).unwrap();
                    let want = 20.0 * (10.0 * deep - 0.5 * d * d);
                    let off = (vol(&out) - want).abs();
                    let clean =
                        with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().is_clean());
                    let past = past_their_records(&out);
                    if off > room || !clean || !past.is_empty() {
                        missed.push(format!("{case}: off {off:e} {past:?} clean {clean}"));
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}
