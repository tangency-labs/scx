// Written for solidcorex. Apache-2.0.
//! Row PF5970 (Brett's user case 32, via SolidCraft; with PF1992): a sphere of radius 10 cut
//! by a triangle-section coil groove (axis z, base z -16, diameter 20, pitch 8, 4 turns,
//! side 3), one groove rim chamfered by 0.2, each foot held its distance from the rim along
//! its face's section at every station (ruling D59, D70 = B).
//!
//! `data/coil_groove_sphere_g1066.step` is SolidCraft g1066's body before the chamfer (as in
//! `coil_groove_tip_chamfer`): the sphere and the two flanks, each rim three edges ending at
//! the groove's two tips, where the chamfer is cut by the other flank.
//!
//! The chamfer's rails are rows of its fitted net, which stand off their faces by the net's
//! bound. Each end face's cut was solved through the rails' ends and ended at their feet on
//! it; at a groove tip the flank rail meets the other flank at a shallow angle, the cut passed
//! its end 3.65e-6 off, and the vertex the two share stood that far from the cut's end: the
//! end face's boundary doubled back inside the corner check's inner disc (3.6e-6) and Prove's
//! Full check left one cell undecided there. Now each rail and the cut end where their
//! pcurves on the net cross, one point by construction.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{
    Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind, decided, deferred, sampled_warnings,
};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::units::Length;
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// SolidCraft's volume of the body before the chamfer.
const V0: f64 = 3985.359534850086;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body before the chamfer, as SolidCraft wrote it.
fn body() -> Brep {
    let text = include_str!("data/coil_groove_sphere_g1066.step");
    let ex = scx_p21::parse(text).unwrap().exchange;
    let doc = Document::default();
    let got = scx_step::import(
        &ex,
        &scx_step::ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(got.built.len(), 1);
    got.built[0].body.clone()
}

/// Each rim's edges (those between the sphere and one flank), by flank.
fn rims(body: &Brep) -> Vec<Vec<EdgeId>> {
    let sphere = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    };
    let mut by: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges() {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.len() == 2 && sphere(fs[0]) != sphere(fs[1]) {
            let flank = if sphere(fs[0]) { fs[1] } else { fs[0] };
            by.entry(flank).or_default().push(e.id());
        }
    }
    by.into_values().collect()
}

/// Every edge of the chamfer's faces (those `body` did not have) ends on its vertices: a
/// rail at its end vertex to the rounding of evaluating its curve there, a cut across the
/// round within its own recorded accuracy (it is traced: its pcurve on the round stands off
/// its curve by at most that, and the two meet the rail on the pcurve).
fn ends_on_vertices(body: &Brep, out: &Brep, what: &str) {
    let old: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    for f in out.faces().filter(|f| !old.contains(&f.id())) {
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let e = u.edge();
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            for (k, t) in [interval.min(), interval.max()].into_iter().enumerate() {
                let vertex = out.vertex(e.ends()[k]).unwrap();
                // the vertex's own record states how far the edges ending there stand from its
                // point (the check reads an end gap against it, `scx-check` `band`, row PF5806):
                // where the cut leaves the flank across the rail (`Owed::LeaveCross`) it is the
                // vertex that carries the gap, 1.92e-6 for an end 1.07e-6 off under Sample
                let acc = acc.max(vertex.accuracy().map_or(0.0, |r| r.acc.length().mm()));
                let v = vertex.point();
                let p = curve.point(t);
                // the rounding of the point's coordinates
                let rounding = 64.0 * f64::EPSILON * p.x.abs().max(p.y.abs()).max(p.z.abs());
                let gap = (p - v).length();
                assert!(
                    gap <= acc.max(rounding),
                    "{what}: edge {:?} end {k} stands {gap:e} off its vertex (accuracy {acc:e})",
                    e.id()
                );
            }
        }
    }
}

/// Each rim alone chamfered by `d` under `proofs`, checked Full.
fn chamfered(b: &Brep, rim: &[EdgeId], d: f64, proofs: Proofs) -> (Brep, scx_check::Findings) {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = [BlendAsk {
        edges: rim.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let out = blend_with(b, &ask, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("d {d} {proofs:?}: {e}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    (out, found)
}

/// Each rim alone chamfered by 0.2 under each proof mode (the groove tip where the end
/// face's cut ended 3.65e-6 off its vertex), and by 0.05, 0.1 and 0.3: its new edges end on
/// their vertices, and the body has four faces (the sphere, the two flanks, the chamfer).
/// Sample's Full check is clean and a solid; Prove's is
/// [`each_rims_chamfer_owes_one_pair_under_prove`], the volume
/// [`each_rims_chamfer_takes_off_its_held_distances_volume`].
#[test]
fn each_rims_chamfer_ends_its_feet_on_their_vertices() {
    let b = body();
    for d in [0.2, 0.05, 0.1, 0.3] {
        for (i, rim) in rims(&b).iter().enumerate() {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("d {d} rim {i} {proofs:?}");
                let (out, found) = chamfered(&b, rim, d, proofs);
                if proofs == Proofs::Sample {
                    assert!(
                        found.is_clean(),
                        "{what}: {:?} undecided {:?}",
                        found.list,
                        found.undecided
                    );
                    assert_eq!(found.class, Class::Solid, "{what}");
                }
                assert_eq!(out.faces().count(), 4, "{what}");
                ends_on_vertices(&b, &out, &what);
            }
        }
    }
}

/// How far `p` stands from `face`'s surface.
fn off_surface(out: &Brep, face: FaceId, p: scx_num::vector3d::Point3) -> f64 {
    let s = out.face(face).unwrap().surface();
    let inv = s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    (s.point(inv.foot().at) - p).length()
}

/// Each rim alone chamfered by 0.2 under each proof mode states how far its chamfer's rim
/// stands from what is built there (row `PF1992`): each vertex of the chamfer's face records at
/// least its distance from every face around it, and each edge of the face, or its use, at
/// least its end's distance from the pcurve's lift there, or stands within the resolution where
/// nothing is recorded. Under
/// Prove the vertex at the groove's tip recorded 1.3e-15 while it stood 1.9e-6 off one flank
/// and 1.0e-6 off the other, and the rail ending there recorded nothing.
#[test]
fn each_rims_chamfer_states_how_far_its_rim_stands_from_its_faces() {
    // the document's resolution, within which nothing is recorded
    const ZONE: f64 = 1e-5;
    let b = body();
    let old: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    for (i, rim) in rims(&b).iter().enumerate() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("rim {i} {proofs:?}");
            let (out, _) = chamfered(&b, rim, 0.2, proofs);
            let mut far: f64 = 0.0;
            for f in out.faces().filter(|f| !old.contains(&f.id())) {
                for u in f.loops().flat_map(scx_brep::Loop::uses) {
                    let e = u.edge();
                    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                        continue;
                    };
                    for (k, t) in [interval.min(), interval.max()].into_iter().enumerate() {
                        let vertex = out.vertex(e.ends()[k]).unwrap();
                        let at = vertex.accuracy().map_or(ZONE, |r| r.acc.length().mm());
                        let around = out
                            .edges()
                            .filter(|x| x.ends().contains(&vertex.id()))
                            .flat_map(|x| x.fins().map(|fin| fin.face).collect::<Vec<_>>());
                        for face in around {
                            let off = off_surface(&out, face, vertex.point());
                            far = far.max(off);
                            assert!(
                                off <= at + 1e-12,
                                "{what}: vertex {:?} stands {off:e} off face {face:?} and \
                                 records {at:e}",
                                vertex.id()
                            );
                        }
                        // the edge's curve against each of its pcurves' lifts there
                        for x in e.uses() {
                            let scx_brep::UseGeom::Pcurve {
                                curve: pc,
                                interval: over,
                            } = x.geom()
                            else {
                                continue;
                            };
                            let s = if k == 0 { over.min() } else { over.max() };
                            let lift = x.face().surface().point(pc.point(s));
                            let off = (lift - curve.point(t)).length();
                            let stated = e
                                .accuracy()
                                .into_iter()
                                .chain(x.bound())
                                .map(|r| r.acc.length().mm())
                                .fold(None, |m: Option<f64>, a| Some(m.map_or(a, |m| m.max(a))))
                                .unwrap_or(ZONE);
                            assert!(
                                off <= stated + 1e-12,
                                "{what}: edge {:?} end {k} stands {off:e} off its lift on face \
                                 {:?} and records {stated:e}",
                                e.id(),
                                x.face().id()
                            );
                        }
                    }
                }
            }
            // the tip's vertex is where it was: the record grew, the body did not move
            assert!((1.9e-6..2.0e-6).contains(&far), "{what}: farthest {far:e}");
        }
    }
}

/// The D59 removal of the same chamfers: `41.7373 d^2` (the integral of `d^2 sin(alpha) / 2`
/// along the rim, coord derivation `rim_laws.py`) plus the tips' closures, bounded by `6 d^3` as
/// in `coil_groove_tip_chamfer` (scx with its feet held along the faces at 0.2: 1.664302,
/// 41.6075 d^2; the pin tapers the setback, docs/12 `coil-groove-rim-chamfer-tapered-setback`).
#[test]
fn each_rims_chamfer_takes_off_its_held_distances_volume() {
    let b = body();
    for d in [0.2, 0.05, 0.1, 0.3] {
        for (i, rim) in rims(&b).iter().enumerate() {
            let (out, _) = chamfered(&b, rim, d, Proofs::Sample);
            let r = V0 - vol(&out);
            assert!(
                (r - 41.7373 * d * d).abs() <= 6.0 * d * d * d,
                "d {d} rim {i}: removal {r}"
            );
        }
    }
}

/// Each rim alone chamfered by 0.2 under Prove: a solid, nothing found, the groove tip's
/// corner decided since the cut and the rails meet on the round (PF5970) but for one pair.
#[test]
fn each_rims_chamfer_owes_one_pair_under_prove() {
    let b = body();
    for (i, rim) in rims(&b).iter().enumerate() {
        let (out, found) = chamfered(&b, rim, 0.2, Proofs::Prove);
        // the two flanks against each other at the groove's tip are left open (a debt, row
        // `PF8708`): the chamfer's rail on a flank stands 1.22e-6 off its edge but records 9.24e-6,
        // its run's own bound, and the ends of the flanks' common edge with it, which leaves
        // no ball there under the 1e-5 allowed. Nothing is found, the volume is the held
        // distances' ([`each_rims_chamfer_takes_off_its_held_distances_volume`]) and Sample's
        // check is clean ([`each_rims_chamfer_ends_its_feet_on_their_vertices`]).
        let owed = |u: &Undecided| {
            let Undecided::SsiRefused { a, b: c, cause } = u else {
                return false;
            };
            let SsiError::Unresolved { at, size } = cause else {
                return false;
            };
            let old = |f: &FaceId| b.faces().any(|x| x.id() == *f);
            let tip = out.face(*a).unwrap().uses().any(|u| {
                let e = u.edge();
                e.fins().any(|fin| fin.face == *c)
                    && e.ends()
                        .iter()
                        .any(|v| out.vertex(*v).unwrap().point().distance(*at) < 1e-4)
            });
            old(a) && old(c) && tip && size.mm() <= 1e-5
        };
        assert!(
            found.list.is_empty() && found.undecided.len() <= 1 && found.undecided.iter().all(owed),
            "rim {i}: {:?} undecided {:?}",
            found.list,
            found.undecided
        );
        assert_eq!(found.class, Class::Solid, "rim {i}");
        // what the body says it owes, and nothing else: `ChamferAlong` is what the open pair
        // rests on, the others are the ribs' and the rails' ends
        let mut kinds: Vec<Owed> = sampled_warnings(&out)
            .iter()
            .map(|w| match w.kind {
                WarningKind::Sampled { owed } => owed,
                ref other => panic!("rim {i}: {other:?}"),
            })
            .collect();
        kinds.sort_unstable();
        kinds.dedup();
        let mut known = vec![Owed::ChamferAlong, Owed::RailEnd, Owed::RibTrace];
        if i == 1 {
            known.push(Owed::TraceOnFoundCurve);
        }
        known.sort_unstable();
        assert_eq!(kinds, known, "rim {i}");
        assert!(
            deferred(&out).is_empty() && decided(&out).is_empty(),
            "rim {i}"
        );
    }
}
