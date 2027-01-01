// Written for solidcorex. Apache-2.0.
//! Both rims of a V-groove slit across a torus's tube or a rod chamfered (rows
//! PF6268, PF6270, PF6109, PF7999; the case lab's `groove_tip_in_sphere` with `host cylinder` and
//! `host torus`): the two walls' rims close in a tip at each end of the root, where the groove
//! is narrower than the chamfer. Option F (ruling D95): each wall's chamfer is its rim's whole
//! chamfer on the host cut by that wall alone, the two trimmed on each other
//! (`groove_tip::host`). Below `s*` the two meet; past it (1.5 here) each runs on round the
//! host and closes on itself.
//!
//! Truth: the D59 sections swept along each whole rim and trimmed on the mirror plane, by the
//! normal-plane sweep of the case lab's `tests/data/chamfer_wrap/wrap_truth.py` (t2 checked
//! it at 1024/24, 2048/48 and 4096/96; the torus's to 1e-5). The pin removes 0.15 more at
//! s 0.3 and about half F's cut at 1.2 (docs/12 `pin-groove-rim-chamfer-short-of-option-f`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, GrooveTipError, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, FaceId, Origin, UseGeom};
use scx_curve::{Closest, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{frame, mm, sound, vol, with_cx};

/// The rod (radius 10 along x, 80 long, its seam at +y) or the torus (tube 10 about z
/// through (0, -35, 0), so its tube runs along x at the origin like the rod), less the V-groove
/// whose root runs along y at height `z_a`, each wall leaning `half` degrees from vertical, cut
/// under `proofs`.
fn grooved(torus: bool, z_a: f64, half: f64, proofs: Proofs) -> Brep {
    grooved_at(0.0, torus, z_a, half, proofs)
}

/// [`grooved`] built `x0` along x from there.
fn grooved_at(x0: f64, torus: bool, z_a: f64, half: f64, proofs: Proofs) -> Brep {
    turned_at(x0, torus, (z_a, half), 0.0, proofs)
}

/// [`grooved`] with the groove turned `tilt` degrees about z.
fn grooved_turned(torus: bool, z_a: f64, half: f64, tilt: f64, proofs: Proofs) -> Brep {
    turned_at(0.0, torus, (z_a, half), tilt, proofs)
}

/// [`grooved_turned`] built `x0` along x from there.
fn turned_at(x0: f64, torus: bool, (z_a, half): (f64, f64), tilt: f64, proofs: Proofs) -> Brep {
    leaning(x0, torus, z_a, [half; 2], tilt, proofs)
}

/// [`turned_at`] with each wall at its own lean, the one on the left first.
fn leaning(
    x0: f64,
    torus: bool,
    z_a: f64,
    [left, right]: [f64; 2],
    tilt: f64,
    proofs: Proofs,
) -> Brep {
    let host = with_cx(|cx| {
        if torus {
            let f = frame([x0, -35.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
            scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body
        } else {
            let f = frame([x0 - 40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            scx_make::cylinder(&f, mm(10.0), mm(80.0), cx).unwrap().body
        }
    });
    let (sn, c) = fmath::sin_cos(right.to_radians());
    let (st, ct) = fmath::sin_cos(tilt.to_radians());
    let turn = |v: [f64; 3]| [ct * v[0] - st * v[1], st * v[0] + ct * v[1], v[2]];
    let wall = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let [mut o, z, x] = [o, z, x].map(turn);
        o[0] += x0;
        with_cx(|cx| {
            scx_make::block(&frame(o, z, x), [mm(40.0), mm(30.0), mm(40.0)], cx)
                .unwrap()
                .body
        })
    };
    let wa = wall(
        [-40.0 * c, -15.0, z_a + 40.0 * sn],
        [sn, 0.0, c],
        [c, 0.0, -sn],
    );
    let (sn, c) = fmath::sin_cos(left.to_radians());
    let wb = wall([0.0, -15.0, z_a], [-sn, 0.0, c], [c, 0.0, sn]);
    let wedge = boolean_under(&wa, &wb, BooleanOp::Intersect, proofs);
    boolean_under(&host, &wedge, BooleanOp::Subtract, proofs)
}

/// `op` of `a` and `b` under `proofs`.
fn boolean_under(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The groove's rim edges: those between the host's face and a wall, a wall being a flat face that
/// meets another in the root (a rod's end disc meets none).
fn rims(body: &Brep) -> Vec<EdgeId> {
    let flat = |f: &FaceId| matches!(body.face(*f).unwrap().surface(), Surface::Plane(_));
    let sides = |e: scx_brep::Edge<'_>| e.fins().map(|x| x.face).collect::<Vec<_>>();
    let walls: Vec<FaceId> = body
        .edges()
        .map(sides)
        .filter(|on| on.iter().all(flat))
        .flatten()
        .collect();
    body.edges()
        .filter(|e| {
            let on = sides(*e);
            on.iter().any(|f| walls.contains(f)) && !on.iter().all(flat)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The equal chamfer `s` of `edges` under `proofs`.
fn chamfer_under(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    proofs: Proofs,
) -> Result<(Brep, Vec<Warning>), InsertError> {
    chamfer_traced(body, edges, s, proofs).map(|(out, _)| out)
}

/// [`chamfer_under`], and what it changed.
fn chamfer_traced(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    proofs: Proofs,
) -> Result<((Brep, Vec<Warning>), Changes), InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    blend(body, &[ask], &mut cx).map(|b| ((b.done.body, b.done.report.warnings), b.done.changes))
}

/// Both rims of the torus slit chamfered at `s` under `proofs`: a sound body of option F's
/// volume `want`, the slit cut under either mode. (Cut under Prove and chamfered under Sample,
/// 1.2 and 1.5 were refused where the slit cut under Sample built: its rims end in a span of
/// 0.003 mm, and the chamfer's spine was bent within it, `blend::spine`'s `tangent_end`.)
fn torus_at_option_f(z_a: f64, half: f64, s: f64, proofs: Proofs, want: f64) {
    for cut in [Proofs::Prove, Proofs::Sample] {
        torus_cut_under(cut, (z_a, half), s, proofs, want);
    }
}

/// [`torus_at_option_f`] with the slit cut under `cut`.
fn torus_cut_under(cut: Proofs, (z_a, half): (f64, f64), s: f64, proofs: Proofs, want: f64) {
    let what = format!("torus zA {z_a} half {half} s {s} {proofs:?}, cut under {cut:?}");
    let body = grooved(true, z_a, half, cut);
    let rim = rims(&body);
    assert!(rim.len() >= 2, "{what}: rims {rim:?}");
    let (out, _) = chamfer_under(&body, &rim, s, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    at_option_f(&what, &out, half, s, want);
}

/// `out` sound and of option F's volume `want`, both rims at walls leaning `half` chamfered `s`.
fn at_option_f(what: &str, out: &Brep, half: f64, s: f64, want: f64) {
    sound(what, out);
    of_volume(what, out, half, s, want);
}

/// `out` of option F's volume `want` ([`at_option_f`]).
fn of_volume(what: &str, out: &Brep, half: f64, s: f64, want: f64) {
    let (tol, got) = (volume_within(half, s), vol(out));
    assert!(
        (got - want).abs() < tol,
        "{what}: {got}, option F {want} (within {tol})"
    );
}

/// How near option F's volume is asked, both rims at walls leaning `half` chamfered `s`.
fn volume_within(half: f64, s: f64) -> f64 {
    // each rail lies within the zone (1e-5) of its exact curve, which moves a section of
    // legs s by at most s * 1e-5 of area, along two rims each no longer than the host's
    // section, 2 pi R / cos(half); the torus's truth is good to 1e-5 besides
    4.0 * PI * 10.0 * s * 1e-5 / fmath::cos(half.to_radians()) + 1e-5
}

/// At s 1.2 and 1.5 Sample is asserted here and Prove in
/// [`a_slit_torus_is_chamfered_at_option_f_under_prove`] (row `PF6332`).
#[test]
fn a_slit_torus_has_both_rims_chamfered_at_option_f() {
    torus_at_option_f(8.0, 45.0, 0.3, Proofs::Prove, 69059.89578);
    torus_at_option_f(6.15, 5.0, 1.2, Proofs::Sample, 69036.95441);
    // just under s* the slit cut under Prove was refused (row PF6816): the two bevels' rails
    // meet at 0.014 radians on x = 0, and one crossed the other's bevel 4.3e-5 from the corner
    torus_at_option_f(6.15, 5.0, 1.41, Proofs::Sample, 69019.201669);
    torus_at_option_f(6.15, 5.0, 1.5, Proofs::Sample, 69010.15243);
}

/// Just past s* = 1.412942 the bisector's cut of a bevel grazes the bevel's rail. Its pcurve, held
/// to the bevel's domain after its refit was measured, stood 1.35e-5 off the edge, and the body
/// was returned so (row `PF6984`). Truth as below.
#[test]
fn a_slit_torus_grazing_its_rail_keeps_its_pcurves_on_the_edge() {
    torus_at_option_f(6.15, 5.0, 1.413, Proofs::Sample, 69018.915360);
}

/// Past s* = 1.412942 the two bevels' rails pass each other across the bisector at the tube's
/// lowest line, 2 (s - s*) apart: 0.014 mm at s 1.42 and 0.054 at 1.44. There the full check could
/// not decide the torus against either bevel (row `PF6901`): the band along a rail was as wide as
/// the gap to the other rail, which on the torus lies across its period.
///
/// The volumes are the module doc's truth (`wrap_truth.py`, whose 4096/64 to 16384/256 agree to
/// 1e-8) taken off the slit torus.
#[test]
fn a_slit_torus_past_the_closing_size_is_decided_under_sample() {
    torus_at_option_f(6.15, 5.0, 1.42, Proofs::Sample, 69018.243199);
    torus_at_option_f(6.15, 5.0, 1.44, Proofs::Sample, 69016.290937);
}

/// Past s* (`(10 + zA) tan(half)` = 1.412942 at 5 degrees, zA 6.15) each bevel runs on round the
/// tube and closes on itself: warned once a rim (D95), on the closing rail itself, a bevel to
/// torus edge, where it passes nearest the bisector x = 0. That is the tube's lowest line, where
/// the rim stands at x = -+s* and its normal plane cuts the tube flat (its sagitta over 1.5 mm
/// is 3.2e-5), so the rail is s along x from it: x = +-(s - s*), good to 1e-4. Below s* the
/// bevels meet and nothing is warned. The same whichever way round the rims are picked.
#[test]
fn the_torus_slits_run_round_is_warned_where_each_rail_closes() {
    let (z_a, half) = (6.15, 5.0_f64);
    let s_star = (10.0 + z_a) * fmath::tan(half.to_radians());
    let body = grooved(true, z_a, half, Proofs::Sample);
    let picked = rims(&body);
    let reversed: Vec<EdgeId> = picked.iter().rev().copied().collect();
    for (s, want, closes) in [(1.2, 69036.95441, false), (1.5, 69010.15243, true)] {
        for edges in [&picked, &reversed] {
            let what = format!("s {s}, picks {edges:?}");
            let (out, warnings) = chamfer_under(&body, edges, s, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            at_option_f(&what, &out, half, s, want);
            let mut ran: Vec<(Entity, [f64; 3])> = warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::ChamferRanRound { at } => Some((w.entity, at.map(Mm::mm))),
                    _ => None,
                })
                .collect();
            ran.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]));
            if !closes {
                assert!(ran.is_empty(), "{what}: {ran:?}");
                continue;
            }
            let [(left, l), (right, r)] = ran.as_slice() else {
                panic!("{what}: {ran:?}");
            };
            assert_ne!(left, right, "{what}");
            for (entity, at, side) in [(left, l, -1.0), (right, r, 1.0)] {
                assert!(
                    (at[0] - side * (s - s_star)).abs() < 1e-4
                        && at[1].abs() < 0.2
                        && (at[2] + 10.0).abs() < 0.01,
                    "{what}: {at:?}"
                );
                let Entity::Edge(e) = entity else {
                    panic!("{what}: {entity:?}");
                };
                let edge = out.edge(*e).unwrap();
                let kinds: Vec<(bool, bool)> = edge
                    .fins()
                    .map(|f| match out.face(f.face).unwrap().surface() {
                        Surface::Torus(_) => (true, false),
                        Surface::Plane(_) => (false, true),
                        _ => (false, false),
                    })
                    .collect();
                // the torus and the bevel, no wall
                assert!(
                    kinds.contains(&(true, false)) && kinds.contains(&(false, false)),
                    "{what}"
                );
                // the edge lies on its own side of the bisector and passes the point
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    panic!("{what}: collapsed");
                };
                let points: Vec<_> = (0..=2048)
                    .map(|i| {
                        curve.point(interval.min() + interval.length() * f64::from(i) / 2048.0)
                    })
                    .collect();
                assert!(points.iter().all(|p| p.x * side > 0.0), "{what}");
                let p = Point3::new(at[0], at[1], at[2]);
                // no point of the edge is more than half a step (under 0.03) from a sample
                assert!(
                    points.iter().any(|q| (*q - p).length() < 0.03),
                    "{what}: {at:?}"
                );
            }
        }
    }
}

/// Row `PF7095`: the slit turned about the ring's axis, so the walls' bisector does not mirror
/// the torus and the two bevels meet beside it. At 15 degrees it was refused (`blend_mitre`) at
/// 1.412966 and 1.5; at zA 8, half 45, s 0.3 the blend's own mitre removed 0.243 too much.
/// Below the wrap threshold near 1.4129; past it, the test after this one.
///
/// Truth: the two chamfered parts' union, the case lab's `tests/data/chamfer_wrap/union_truth.py`
/// (two grids within 3e-5 of each other; at 15 degrees, 1.412966 and 1.5, a second integral, the
/// section sweep, within 1.1e-3), and `exposed.py` for zA 8 and 7.2. Both take the D59 section
/// from one code: they check the integrals and the trim, not the section. `ring_mesh.py` there
/// checks it apart from them, one wall's ring as a closed mesh: 67.029000 and 67.182636 at 15
/// degrees and 1.5, 68.798093 and 71.029780 at zA 7.2. The pin builds
/// 69051.494504, 69049.519527 and 69058.679587 at 15 degrees.
#[test]
fn a_turned_slits_bevels_trim_each_other_where_they_meet() {
    for (tilt, z_a, half, s, want) in [
        (15.0, 8.0, 45.0, 0.3, 69_058.922_89),
        (20.0, 7.2, 32.5, 1.5, 69_011.654_594),
        (10.0, 7.0, 10.0, 1.0, 69_054.910_468),
        (5.0, 6.15, 5.0, 1.2, 69_036.953_06),
        (15.0, 6.15, 5.0, 1.2, 69_036.888_42),
        (20.0, 6.15, 5.0, 1.2, 69_036.747_49),
        // a little turn: main's mitre built these two invalid, a rail across the torus's own
        // seam circle at z = 0 left uncut (row PF7314)
        (2.0, 6.15, 5.0, 0.6, 69_067.430_20),
        (2.0, 6.15, 5.0, 0.9, 69_055.539_61),
    ] {
        turned_at_union(tilt, (z_a, half), s, Proofs::Sample, want);
    }
}

/// Row `PF7435`: a turned slit's two parts are united and no pair of the result is asked, so it owes
/// the pair, whether its bevels run round or meet: the full check leaves the torus against a bevel
/// undecided on slits of both kinds. A slit whose bisector mirrors the torus is trimmed on that
/// plane and owes none.
#[test]
fn a_turned_slits_bevels_owe_their_pair() {
    let owed = WarningKind::Sampled {
        owed: Owed::EditPairs,
    };
    for (tilt, s, owes) in [
        (15.0, 1.5, true),
        (15.0, 1.412_966, true),
        (15.0, 1.2, true),
        (0.0, 1.5, false),
    ] {
        let body = grooved_turned(true, 6.15, 5.0, tilt, Proofs::Sample);
        let (_, warnings) = chamfer_under(&body, &rims(&body), s, Proofs::Sample).unwrap();
        let said = warnings.iter().any(|w| w.kind == owed);
        assert_eq!(said, owes, "tilt {tilt} s {s}: {warnings:?}");
    }
}

/// Untilted slits that the union refused, "no closed form yet" for the torus against a bevel, and
/// the trim on the bisector builds: the sizes about `s* = (10 + zA) tan(half)` they were found at.
///
/// Truth: `union_truth.py` at 400 2000, within 4e-4 of 200 1000.
///
/// One pair is left open at the first (a debt, row `PF8737`): under Sample the held net turns
/// across the joint of two of the rim's links, so each bevel is cut there into two faces, at different
/// places on the two sides. The check does not decide how deep the one's face runs into the
/// other's beside the end of that cut, a corner of both: 0 to 3.3e-5, where 1e-5 is allowed.
/// Nothing else may be open, and nothing found.
#[test]
fn an_untilted_slit_is_trimmed_on_its_mirror() {
    let s = 0.9999 * 17.0 * fmath::tan(f64::to_radians(10.0));
    let body = grooved_turned(true, 7.0, 10.0, 0.0, Proofs::Sample);
    let (out, _) = chamfer_under(&body, &rims(&body), s, Proofs::Sample).unwrap();
    of_volume("untilted, zA 7", &out, 10.0, s, 68_845.885_419);
    let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid);
    assert!(report.list.is_empty(), "{:?}", report.list);
    let bevel = |f| matches!(out.face(f).unwrap().surface(), Surface::Procedural(_));
    // the end of the one bevel's cut, on the other's rim
    let joint = Point3::new(0.0, -5.2559, 5.1518);
    let at_joint = |f| {
        (out.edges())
            .filter(|e| e.fins().any(|fin| fin.face == f))
            .flat_map(|e| [e.start().point(), e.end().point()])
            .any(|p| p.distance(joint) < 1e-3)
    };
    let known = |u: &scx_check::Undecided| match u {
        scx_check::Undecided::FacesCross { a, b, depth, .. } => {
            [*a, *b].into_iter().all(|f| bevel(f) && at_joint(f)) && depth.upper() < 4e-5
        }
        _ => false,
    };
    let open = &report.undecided;
    assert!(open.len() <= 1 && open.iter().all(known), "{open:?}");

    let s = 0.95 * 16.15 * fmath::tan(f64::to_radians(5.0));
    turned_at_union(0.0, (6.15, 5.0), s, Proofs::Sample, 69_025.403_294);
}

/// A slit turned 0.001 degrees, at `0.9999 s*` under Prove: one wall's bevel ends 1.6e-5 from the
/// corner it shares with the other's, past the zone, and it was returned with nothing on the
/// corner to say so (the full check's `LooseEdge`; review 1241J). The corner states how far the
/// farthest edge ends from it, and the edge's own record is not what reaches across.
///
/// Truth: `union_truth.py` at 200 1000 for the slit turned by that much, not for the untilted one.
#[test]
fn a_corner_a_bevel_ends_off_says_how_far() {
    let (z_a, half, tilt, want) = (6.15, 5.0, 0.001, 69_018.934_710);
    let s = 0.9999 * (10.0 + z_a) * fmath::tan(f64::to_radians(half));
    let body = grooved_turned(true, z_a, half, tilt, Proofs::Prove);
    let (out, _) = chamfer_under(&body, &rims(&body), s, Proofs::Prove).unwrap();
    at_option_f("turned 0.001", &out, half, s, want);
    let zone = out.resolution().zone().mm();
    let stated = |r: Option<&scx_num::cert::Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let mut far = 0.0_f64;
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            let gap = v.point().distance(curve.point(t));
            far = far.max(gap);
            assert!(
                gap <= stated(v.accuracy()).max(zone),
                "{:?} ends {gap} from {:?}",
                e.id(),
                v.id()
            );
        }
    }
    // the case is still the one it was found on: an end past the zone
    assert!(far > zone, "{far}");
}

/// Row `PF7141`: a slit turned by 0.01 degrees, a little under the wrap and past it, under Prove. The
/// chamfer of one wall's rim bends over two small turns of it when it is asked alone; made for the
/// union it keeps an edge at each, as the two bevels cross within 2e-3 of the slit's plane, and over
/// one face of the whole turn the crossing is refused where both bevels begin (row `PF6109`).
/// Face by face the crossing certifies; the check leaves one pair of faces open, at that same place.
/// At 1.01 it left a second open there until it read a corner with a seam right beside it: the next
/// face of the first bevel, which stands square to the other bevel along the edge they share. That edge
/// ends 2.1e-5 from the seam, and the two meet nowhere else: at 21577 places on the one, down to 3e-7
/// from the edge, its distance from the other is 0.996 of the way to the edge or more, all to one side.
///
/// Truth: `union_truth.py` at 400 2000, within 3e-4 of 200 1000.
#[test]
fn a_barely_turned_slits_bevels_are_united_face_by_face() {
    for (share, want) in [(0.99, 69_020.260_401), (1.01, 69_017.558_354)] {
        let s = share * 16.15 * fmath::tan(f64::to_radians(5.0));
        let body = grooved_turned(true, 6.15, 5.0, 0.01, Proofs::Prove);
        let (out, _) = chamfer_under(&body, &rims(&body), s, Proofs::Prove).unwrap();
        of_volume("turned 0.01", &out, 5.0, s, want);
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        assert_eq!(report.class, scx_check::Class::Solid);
        assert!(report.list.is_empty(), "{:?}", report.list);
        // what no proof decides yet: a bevel with the other, where the two begin in the tube's plane
        let begins = |u: &scx_check::Undecided| {
            matches!(u, scx_check::Undecided::SsiRefused { cause: SsiError::Stalled { at, .. }, .. }
                if at.x.abs() < 0.01 && at.z.abs() < 0.1 && (at.y - 9.12).abs() < 0.05)
        };
        assert_eq!(report.undecided.len(), 1, "{:?}", report.undecided);
        assert!(
            report.undecided.iter().all(begins),
            "{:?}",
            report.undecided
        );
    }
}

/// The torus's own seams stay where they are (the seam ruling of 12-22). Each wall's cut goes right
/// through the tube, so its part has no use for the circle round the tube at the back of the
/// ring, which no cut comes near; the two united had a piece of a bevel's rail (s 0.3) or a loop
/// beside the slit (1.2) as the torus's cut instead. While the torus still closes along the
/// ring, all that cuts it is its own two circles, the one at the back whole. Where the
/// bevels run round (1.5) it does not close that way: their rails are its edges, that circle may go,
/// and still nothing but its own circles cuts it.
#[test]
fn a_turned_slit_leaves_the_toruss_own_seams() {
    // (just below its wrap a wall's chamfer turns the torus's frame to keep its seam off the
    // band: at half 10, turned 2 degrees)
    for (z_a, half, tilt, s, closes) in [
        (6.15, 5.0, 15.0, 0.3, true),
        (6.15, 5.0, 15.0, 1.2, true),
        (6.15, 5.0, 15.0, 1.5, false),
        (8.0, 10.0, 2.0, 3.015_191, true),
    ] {
        let body = grooved_turned(true, z_a, half, tilt, Proofs::Sample);
        let (out, _) = chamfer_under(&body, &rims(&body), s, Proofs::Sample).unwrap();
        // the torus's edges with torus on both sides
        let cuts = |b: &Brep| {
            let torus = |f| matches!(b.face(f).unwrap().surface(), Surface::Torus(_));
            b.edges()
                .filter(|e| e.fins().all(|x| torus(x.face)))
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
                    EdgeShape::Collapsed => None,
                })
                .collect::<Vec<_>>()
        };
        let own = cuts(&body);
        let left = cuts(&out);
        // and the torus is still on its own frame
        let torus = |b: &Brep| {
            let mut on = b.faces().map(|f| f.surface().clone());
            on.find(|s| matches!(s, Surface::Torus(_)))
        };
        assert_eq!(torus(&out), torus(&body), "s {s}");
        for (c, over) in &left {
            // on one of its own circles all along, wherever it starts there
            let known = own.iter().any(|(o, _)| {
                let Curve::Circle(o) = o else { return false };
                (0..=8).all(|k| {
                    let p = c.point(over.min() + f64::from(k) / 8.0 * over.length());
                    matches!(o.closest(p), Closest::One(f) if f.distance < 1e-9)
                })
            });
            assert!(known, "s {s}: cut from {:?}", c.point(over.min()));
        }
        // the circle at the back stands in the plane x = 0
        let back = left.iter().filter(|(c, over)| {
            [0.1, 0.4, 0.8]
                .iter()
                .all(|k| c.point(over.min() + k * over.length()).x.abs() < 1e-9)
        });
        let whole: f64 = back.map(|(_, over)| over.length()).sum();
        if closes {
            assert!((whole - 2.0 * PI).abs() < 1e-9, "s {s}: {whole}");
        }
    }
}

/// Row `PF7435`: the turned slits past the wrap. The torus face left is 1.02 turns long, since the
/// slit's sides lean past each other, and is asked over one turn of it: a rail past that turn's end
/// was met again at the other, with no band there, and the torus against its bevel was undecided.
/// Row `PF7774`: at 1.412966, 2.4e-5 past the wrap, the two long rails pass close to each other.
#[test]
fn a_turned_slits_bevels_that_run_round_are_decided() {
    for (s, want) in [(1.5, 69_010.530_02), (1.412_966, 69_019.163_06)] {
        turned_at_union(15.0, (6.15, 5.0), s, Proofs::Sample, want);
    }
}

/// Row `PF8294`: at 20 degrees the band along one bevel's 65 mm rail is proved at 1024 pieces, past
/// the 512 every pair is tried at, and the torus against that bevel was undecided.
#[test]
fn a_slit_turned_20_degrees_whose_bevels_run_round_is_decided() {
    turned_at_union(20.0, (6.15, 5.0), 1.5, Proofs::Sample, 69_010.710_35);
}

/// Row `PF7435`, the control: the slit at 15 degrees with a fold of one bevel, from under its rail,
/// put up through the torus face 0.7 mm from the rail and back, where the face is asked a turn over from the
/// rail's band. The crossing is found there.
#[test]
fn a_bevel_bent_through_the_torus_a_turn_over_from_its_band_is_found() {
    // the fold's corners, off the rail along the ring and out of the tube
    const FOLD: [[f64; 2]; 3] = [[-0.3, -0.8], [-1.0, 0.6], [-0.5, -1.4]];
    let body = grooved_turned(true, 6.15, 5.0, 15.0, Proofs::Sample);
    let (out, _) = chamfer_under(&body, &rims(&body), 1.5, Proofs::Sample).unwrap();
    let torus = out
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    // the ring's turn at p from the torus's frame, and the unit steps along the ring and out of
    // the tube
    let turn = |p: Point3| fmath::atan2(p.x, -(p.y + 35.0)).rem_euclid(2.0 * PI) / (2.0 * PI);
    let steps = |p: Point3| {
        let (s, c) = fmath::sin_cos(turn(p) * 2.0 * PI);
        let ring = Point3::new(35.0 * s, -35.0 - 35.0 * c, 0.0);
        (
            Vec3::new(c, s, 0.0),
            (p - ring).normalized().unwrap().as_vec(),
        )
    };
    // the strip asked a turn over: the window's turns past its first
    let window = torus.uv_box().unwrap();
    let strip = (window.x_min(), window.x_max() - 1.0);
    assert!(strip.0 < strip.1, "{window:?}");
    // the rail points at the tube's top near y = 3, each with its bevel: there the bevel runs down
    // to its wall, where past y = 8 it ends on the other bevel. The torus lies at lower turns of
    // the rail with the greater x
    let (rail, bevel) = torus
        .uses()
        .filter_map(|u| {
            let e = u.edge();
            let other = e.fins().find(|f| f.face != torus.id())?.face;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            (0..=512)
                .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 512.0))
                .filter(|p| p.z > 0.0)
                .min_by(|p, q| (p.y - 3.0).abs().total_cmp(&(q.y - 3.0).abs()))
                .filter(|p| (p.y - 3.0).abs() < 0.1)
                .map(|p| (p, other))
        })
        .max_by(|(p, _), (q, _)| p.x.total_cmp(&q.x))
        .unwrap();
    // (the window may start at any turn)
    let into = |t: f64| strip.0 + (t - strip.0).rem_euclid(1.0);
    let (torus, rail_at) = (torus.id(), into(turn(rail)));
    assert!(
        strip.0 < rail_at && rail_at < strip.1,
        "{rail_at} {strip:?}"
    );

    let twin = scx_bodyq::nurbs_twin_of(&out, &[bevel]).unwrap().body;
    let Surface::Nurbs(net) = twin.face(bevel).unwrap().surface().clone() else {
        panic!("no net");
    };
    // the bevel's chords cut in five; the fifth beside the rail stays, and its band with it
    let across = net.domain().y_interval();
    let net = [1.0, 2.0, 3.0, 4.0].iter().fold((*net).clone(), |n, k| {
        n.insert_knot(ParamAxis::V, across.min() + across.length() * k / 5.0, 1)
            .unwrap()
    });
    let cols = net.points().row(0).unwrap().len();
    assert_eq!((net.degree(ParamAxis::V), cols), (1, 6));
    let mut points = net.points().points().to_vec();
    let at = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    let off = |p: Point3| {
        let r = fmath::hypot(p.x, p.y + 35.0) - 35.0;
        (fmath::hypot(r, p.z) - 10.0).abs()
    };
    let bent = points
        .chunks_mut(cols)
        .map(|row| {
            // the row's end on the torus first
            let turned = off(at(row[0])) > off(at(row[5]));
            if turned {
                row.reverse();
            }
            let foot = at(row[0]);
            let near = (1.0 - (foot - rail).length() / 2.5).max(0.0);
            let (along, up) = steps(foot);
            for (k, [x, y]) in (2..).zip(FOLD) {
                let to = foot + along * x + up * y;
                let p = at(row[k]) + (to - at(row[k])) * near;
                row[k] = [p.x, p.y, p.z];
            }
            if turned {
                row.reverse();
            }
            near
        })
        .fold(0.0, f64::max);
    assert!(bent > 0.5, "{bent}");
    let points = Net::new(points.len() / cols, cols, points).unwrap();
    let mut d = twin.edit();
    d.edit_face(bevel, |f| {
        f.surface = Surface::Nurbs(Arc::new(net.with_points(points).unwrap()));
    })
    .unwrap();
    let doc = Document::with_resolution(twin.resolution());
    let planted = d.finish(&doc).map_err(|u| u.cause).unwrap().0;

    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&planted, &mut cx, scx_check::Scope::Full).unwrap();
        let hit = found.list.iter().find_map(|f| match *f {
            scx_check::Finding::FacesCross { a, b, witness, .. }
                if [a, b].contains(&torus) && [a, b].contains(&bevel) =>
            {
                Some(witness)
            }
            _ => None,
        });
        let hit = hit.unwrap_or_else(|| panic!("{proofs:?}: {found:?}"));
        let on = into(turn(hit));
        assert!(strip.0 < on && on < strip.1, "{proofs:?}: {hit:?} at {on}");
        assert!((hit - rail).length() > 0.1, "{proofs:?}: {hit:?}");
    }
}

/// Row `PF7775`: the turned slits whose bevel's rail runs so near the edge of the torus face's
/// window that it leaves it and comes back at a shallow angle. Under Sample the union took the
/// place it leaves at, read a second time on the window's edge, for the start of another curve,
/// and refused the pair. Volumes by the ray integral of the two chamfered parts' union, outside
/// the kernel, at 400 rays by 2000.
#[test]
fn a_turned_slits_rail_that_leaves_the_toruss_window_is_united() {
    for (tilt, s, want) in [
        (5.0, 1.5, 69_010.202_04),
        (2.0, 1.342_295, 69_025.406_87),
        (0.1, 1.499_838, 69_010.169_64),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            turned_at_union(tilt, (6.15, 5.0), s, proofs, want);
        }
    }
}

/// Row `PF8437`: a slit turned by 0.001 degrees, whose two parts' rails cross at the groove's root
/// at 0.24 radians and `3e-6` apart. Each of the four faces beside them finds that one crossing at
/// a place of its own, `2.1e-5` apart in all, and the union was refused as a chain spread past twice
/// the reach. Volume by the ray integral of the two chamfered parts' union, outside the kernel, at
/// 200 rays by 1000; the tilt's sign only mirrors the slit.
#[test]
fn a_barely_turned_slits_rails_cross_once_at_the_root() {
    for tilt in [0.001, -0.001] {
        turned_at_union(tilt, (7.0, 10.0), 0.599_512, Proofs::Sample, 69_068.073_453);
    }
}

/// Row `PF8339`: slits turned by a thousandth of a degree the one way, at and past the wrap. Both
/// bevels close on themselves and their seams stand 9e-6 apart along the curve they meet in,
/// which was closed on the wrong side of the second seam and refused. Turned the other way the
/// seams come in the other order, and that built. Volumes by the ray integral of
/// [`a_turned_slits_rail_that_leaves_the_toruss_window_is_united`].
#[test]
fn a_hair_turned_slits_bevels_meet_across_both_their_seams() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        turned_at_union(-0.001, (8.0, 10.0), 3.174_044, proofs, 68_845.620_217);
        turned_at_union(-0.001, (8.0, 10.0), 3.369_080, proofs, 68_808.042_491);
    }
    turned_at_union(
        -0.001,
        (7.0, 10.0),
        3.181_909,
        Proofs::Prove,
        68_810.430_888,
    );
}

/// The third slit of [`a_hair_turned_slits_bevels_meet_across_both_their_seams`] under Sample: at its
/// volume, with nothing found wrong. The full check may leave one pair undecided, the torus against
/// a bevel, as close as it allows; it does so turned either way.
#[test]
fn a_hair_turned_slit_under_sample_leaves_the_torus_and_a_bevel_at_most() {
    let (half, s) = (10.0, 3.181_909);
    let body = grooved_turned(true, 7.0, half, -0.001, Proofs::Sample);
    let (out, _) = chamfer_under(&body, &rims(&body), s, Proofs::Sample).unwrap();
    of_volume("turned -0.001, zA 7", &out, half, s, 68_810.430_888);
    let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
    assert!(report.list.is_empty(), "{report:?}");
    assert_eq!(report.class, scx_check::Class::Solid);
    let torus = |f| matches!(out.face(f).unwrap().surface(), Surface::Torus(_));
    let bevel = |f| matches!(out.face(f).unwrap().surface(), Surface::Procedural(_));
    match report.undecided.as_slice() {
        [] => {}
        [
            scx_check::Undecided::FacesCross {
                a,
                b,
                why: scx_check::Why::AtAllowance,
                ..
            },
        ] => assert!(
            (torus(*a) && bevel(*b)) || (torus(*b) && bevel(*a)),
            "{report:?}"
        ),
        _ => panic!("{report:?}"),
    }
}

/// [`a_turned_slits_bevels_trim_each_other_where_they_meet`]'s slit at 15 degrees, past the wrap,
/// cut and chamfered under Prove.
#[test]
#[ignore = "PF7436: Prove refuses one wall's own rim, its station's series is not enclosed"]
fn a_turned_slit_is_chamfered_under_prove() {
    turned_at_union(15.0, (6.15, 5.0), 1.5, Proofs::Prove, 69_010.530_02);
}

/// The slit turned `tilt` degrees, cut and both rims chamfered `s` under `proofs`: sound, and
/// at the two chamfered parts' union, `want`.
fn turned_at_union(tilt: f64, (z_a, half): (f64, f64), s: f64, proofs: Proofs, want: f64) {
    let what = format!("turned {tilt}, zA {z_a} half {half} s {s} {proofs:?}");
    let body = grooved_turned(true, z_a, half, tilt, proofs);
    let rim = rims(&body);
    let (out, _) = chamfer_under(&body, &rim, s, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    at_option_f(&what, &out, half, s, want);
}

/// Under Prove a wall's whole-rim chamfer was refused at s 0.3 and 1.2 (a rib ends at no rail's end)
/// and at 1.5 (an edge ends off its vertex): the rails' bound, kept past the tolerance on one
/// span, let insert take the rails' two ends as one vertex (row `PF6332`).
#[test]
fn a_slit_torus_is_chamfered_at_option_f_under_prove() {
    torus_at_option_f(6.15, 5.0, 0.3, Proofs::Prove, 69073.76064);
    torus_at_option_f(6.15, 5.0, 1.2, Proofs::Prove, 69036.95441);
    // either side of s* = (10 + 6.15) tan 5 = 1.412942, past which the chamfer wraps the tube
    torus_at_option_f(6.15, 5.0, 1.41, Proofs::Prove, 69019.201669);
    torus_at_option_f(6.15, 5.0, 1.42, Proofs::Prove, 69018.243199);
    torus_at_option_f(6.15, 5.0, 1.5, Proofs::Prove, 69010.15243);
}

/// The volumes of the torus slit turned `tilt` about z with both rims chamfered `s`: `(tilt, s,
/// volume)`, zA 6.15, half 5. Each wall's whole rim is chamfered on the torus cut by that wall
/// alone and the two cuts are joined, integrated on rays across the slit, to about 1e-4 (the change
/// from half the grid).
const TURNED: [(f64, f64, f64); 14] = [
    (2.0, 0.6, 69_067.430_207),
    (2.0, 0.9, 69_055.539_616),
    (2.0, 1.2, 69_036.954_308),
    (2.0, 1.41, 69_019.207_180),
    (2.0, 1.4125, 69_018.968_733),
    (2.0, 1.412_966, 69_018.924_236),
    (2.0, 1.5, 69_010.160_515),
    (15.0, 0.6, 69_066.986_040),
    (15.0, 0.9, 69_055.193_961),
    (15.0, 1.2, 69_036.888_441),
    (15.0, 1.41, 69_019.441_451),
    (15.0, 1.4125, 69_019.206_825),
    (15.0, 1.412_966, 69_019.163_041),
    (15.0, 1.5, 69_010.530_050),
];

/// Row `PF7314`: at these sizes each rail runs on round the tube past the torus's outer circle,
/// the seam of its tube angle, which the slit does not reach, and past 1.4129 (tilt 2) and 1.4124
/// (tilt 15) the two chamfers have passed each other under the tube. The part is the union of the two
/// walls' cuts at every size (row `PF7095`): built it has the truth's volume, and nothing is found
/// or left open, but for one pair on the slits of `open` (a debt, see
/// [`a_turned_slit_cut_under_sample_is_chamfered_under_prove`]):
/// open where the check proves, and clean where it samples.
fn a_turned_slit(cut: Proofs, proofs: Proofs, open: &[(f64, f64)]) {
    turned_slits(&TURNED, (cut, proofs), open, false);
}

/// [`a_turned_slit`], every face of the slit torus on its NURBS image where `nets`.
fn turned_slits(
    sizes: &[(f64, f64, f64)],
    (cut, proofs): (Proofs, Proofs),
    open: &[(f64, f64)],
    nets: bool,
) {
    let mut failed = Vec::new();
    for &(tilt, s, want) in sizes {
        let what = format!("tilt {tilt} s {s} {proofs:?}, cut under {cut:?}, nets {nets}");
        let body = grooved_turned(true, 6.15, 5.0, tilt, cut);
        let edges = rims(&body);
        let body = if nets { on_nets(&body) } else { body };
        let out = match chamfer_under(&body, &edges, s, proofs) {
            Ok((out, _)) => out,
            Err(e) => {
                failed.push(format!("{what}: {e:?}"));
                continue;
            }
        };
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        let known = |u: &scx_check::Undecided| {
            let scx_check::Undecided::SsiRefused {
                a,
                b,
                cause: SsiError::Stalled { at, .. },
            } = u
            else {
                return false;
            };
            let bevel = |f| matches!(out.face(f).unwrap().surface(), Surface::Procedural(_));
            let there = at.distance(Point3::new(-0.21924, 0.80879, -9.96680)) < 1e-3;
            // the two share an edge, beside whose end the crossing stops
            let meet = || {
                out.edges().any(|e| {
                    let on: Vec<FaceId> = e.fins().map(|x| x.face).collect();
                    let ends = [e.start().point(), e.end().point()];
                    on.contains(a) && on.contains(b) && ends.iter().any(|p| p.distance(*at) < 0.07)
                })
            };
            bevel(*a) && bevel(*b) && (nets || there && meet())
        };
        if open.contains(&(tilt, s)) {
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let doc = Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let sampled = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
            if !sampled.is_clean() {
                failed.push(format!("{what}, sampled: {sampled:?}"));
            }
        }
        if !nets && open.contains(&(tilt, s)) {
            // what the body says it owes, and nothing else: the chamfer's `ChamferAlong`, what
            // the slit's cut under Sample left on it, and the pairs the union did not ask
            // (`EditPairs`: `groove_tip::host` owes it for each bevel face it made, so for both of the
            // pair below; the body's notes keep it, and one edge of a bevel shows it). With row `PF7189` that edge is made
            // without a second curve beside it, so `BoundaryCurve` and `RimStripWidth` are not on
            // the list; the pair below is as open as it was
            let mut kinds: Vec<Owed> = scx_brep::op::sampled_warnings(&out)
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::Sampled { owed } => Some(owed),
                    _ => None,
                })
                .collect();
            kinds.sort_unstable();
            kinds.dedup();
            // The slit cut under Sample owed a retry of the march too, until a sheet that leaves the
            // torus along its rim was proved to meet it nowhere else (row PF12602).
            let mut known = vec![
                Owed::ChamferAlong,
                Owed::EditPairs,
                Owed::NetGap,
                Owed::NurbsEdgeFoot,
            ];
            known.sort_unstable();
            let pairs = scx_num::cert::Basis::Sampled {
                owed: Owed::EditPairs,
            };
            if kinds != known || !out.noted().contains(&pairs) {
                failed.push(format!("{what} owes {kinds:?}"));
            }
        }
        let told = match report.undecided.as_slice() {
            [] => true,
            [one] => open.contains(&(tilt, s)) && known(one),
            _ => false,
        };
        if !told || !report.list.is_empty() || report.class != scx_check::Class::Solid {
            failed.push(format!("{what}: {report:?}"));
        }
        let tol = 4.0 * PI * 10.0 * s * 1e-5 / fmath::cos(5.0_f64.to_radians()) + 1e-4;
        let got = vol(&out);
        if (got - want).abs() >= tol {
            failed.push(format!("{what}: {got}, truth {want} (within {tol})"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_turned_slit_s_chamfers_cut_the_torus_s_seam_sampled() {
    a_turned_slit(Proofs::Sample, Proofs::Sample, &[]);
}

/// One pair is left open at 15 degrees and 1.41, the one of row `PF8736`
/// ([`a_turned_slit_cut_under_sample_is_chamfered_under_prove`]; `Owed::EditPairs` on the body). Whether
/// its crossing is followed over the last 5.4e-6 hangs on the last bits of the blocks the slit is cut
/// by: it was until their edges took their directions from the block's frame (row `PF9581`), and is at
/// 15.0004 degrees. The body is the truth's either way: 69019.44144 by a second integral of its own
/// (the same law, no kernel), and nothing is found.
#[test]
fn a_turned_slit_s_chamfers_cut_the_torus_s_seam_proved() {
    a_turned_slit(Proofs::Prove, Proofs::Prove, &[(15.0, 1.41)]);
}

/// The slit cut under the other mode, whose rims then stand elsewhere within the tolerance.
#[test]
fn a_turned_slit_cut_under_prove_is_chamfered_under_sample() {
    a_turned_slit(Proofs::Prove, Proofs::Sample, &[]);
}

/// [`a_turned_slit_cut_under_prove_is_chamfered_under_sample`], the modes the other way round.
///
/// One pair is left open at 15 degrees and 1.41 (a debt, row `PF8736`): the two bevels cross 0.06
/// from the end of the edge they share, at a corner the check reads no ball about, and the crossing
/// is not followed over the last 5.4e-6.
#[test]
fn a_turned_slit_cut_under_sample_is_chamfered_under_prove() {
    a_turned_slit(Proofs::Sample, Proofs::Prove, &[(15.0, 1.41)]);
}

/// Row `PF7393`: the same solid with every face on its NURBS image, whose net starts at the torus's
/// outer circle, so each rail crosses the net's own start there. The volumes are the torus's.
///
/// One pair, the two bevels, is left open at 15 degrees and 1.41, as on the torus cut under Sample
/// (row `PF8736`).
#[test]
fn a_turned_slit_s_nurbs_twin_is_chamfered_as_the_torus_sampled() {
    let built: Vec<_> = (TURNED.into_iter())
        .filter(|&(tilt, s, _)| !NEARLY_CLOSED.contains(&(tilt, s)))
        .collect();
    let sampled = (Proofs::Sample, Proofs::Sample);
    turned_slits(&built, sampled, &[(15.0, 1.41)], true);
}

/// The sizes of [`TURNED`] left out above, a hair short of where the two chamfers pass each other
/// and a hair past it.
const NEARLY_CLOSED: [(f64, f64); 2] = [(2.0, 1.4125), (2.0, 1.412_966)];

/// Row `PF8842`: the sizes left out above, and 1.415. The second bevel's rail leaves the ring's face
/// at a slant, and under Sample the ring's net against that bevel was refused (`Unresolved`) at these
/// sizes when the row was written.
#[test]
fn a_turned_slit_s_nurbs_twin_is_chamfered_where_the_bevels_nearly_pass_sampled() {
    let mut sizes: Vec<_> = (TURNED.into_iter())
        .filter(|&(tilt, s, _)| NEARLY_CLOSED.contains(&(tilt, s)))
        .collect();
    assert_eq!(sizes.len(), 2);
    sizes.push((2.0, 1.415, 69_018.729_595));
    let sampled = (Proofs::Sample, Proofs::Sample);
    turned_slits(&sizes, sampled, &[], true);
}

/// [`a_turned_slit_s_nurbs_twin_is_chamfered_as_the_torus_sampled`] under Prove.
#[test]
fn a_turned_slit_s_nurbs_twin_is_chamfered_as_the_torus_proved() {
    turned_slits(&TURNED, (Proofs::Prove, Proofs::Prove), &[], true);
}

/// Row `PF5548`: past the closing size one bevel closes on itself, and the other ends on that
/// bevel's seam, within 1e-8 of it. The walk along the two bevels' meeting was moved across the
/// seam first and stalled at the other's end with no step left to take, at 6 of 12 sizes from 1.42
/// to 1.6 where the slit was cut under Sample and chamfered under Prove. These are two of them, and
/// 1.55, a larger wrap. The volumes are those the same sizes had with both made under Prove, not an
/// integrator's.
#[test]
fn a_slit_torus_s_bevels_meet_to_the_seam_of_one_and_the_end_of_the_other() {
    for (s, want) in [
        (1.46, 69014.291643),
        (1.52, 69008.012717),
        (1.55, 69004.715829),
    ] {
        torus_cut_under(Proofs::Sample, (6.15, 5.0), s, Proofs::Prove, want);
    }
}

/// Row `PF7288`: the slit torus is one body wherever it stands and under either mode: the host,
/// two walls and one bevel a wall. Under Prove each wall's rim ends 1.3e-8 or 8e-9 beside a knot of
/// its section, at the groove's tip. At x 2000 one wall's net had a span between the two (the Full
/// check's `CurveShape` `InnerPoles`), and the other's, like both at the origin, was not made one:
/// 7 faces there and 9 here.
#[test]
fn a_slit_torus_has_one_bevel_a_wall_far_from_the_origin() {
    one_bevel_a_wall(2000.0);
}

/// [`a_slit_torus_has_one_bevel_a_wall_far_from_the_origin`] at the origin.
#[test]
fn a_slit_torus_has_one_bevel_a_wall_at_the_origin() {
    one_bevel_a_wall(0.0);
}

/// The slit torus at `x0` chamfered 0.3 under each mode: five faces, sound, option F's volume.
fn one_bevel_a_wall(x0: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("torus at x {x0} {proofs:?}");
        let body = grooved_at(x0, true, 8.0, 45.0, proofs);
        let rim = rims(&body);
        let (out, _) =
            chamfer_under(&body, &rim, 0.3, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(out.faces().len(), 5, "{what}");
        at_option_f(&what, &out, 45.0, 0.3, 69059.895782);
    }
}

/// Row `PF7095`: the chamfer is one edit of the slit torus, though each rim is cut on a part of
/// its own. The torus and the two walls go to the faces on their own surfaces and to no other;
/// every other face is made from a rim of the wall it runs along; every edge and vertex of the
/// slit torus is either still there or listed gone, once.
#[test]
fn a_slits_chamfer_accounts_for_every_face_and_edge_once() {
    for (tilt, s) in [(0.0, 1.2), (15.0, 1.2), (15.0, 0.3)] {
        let what = format!("tilt {tilt} s {s}");
        accounted(
            &what,
            (tilt, s),
            &grooved_turned(true, 6.15, 5.0, tilt, Proofs::Sample),
        );
    }
}

/// The circle round the tube at the back of the ring, in two edges on the slit torus: each piece
/// of it put back comes of the half it lies on and of no other, whichever half has the lower id, and
/// each half goes to what lies on it.
#[test]
fn each_half_of_a_back_seam_in_two_is_told_from_the_other() {
    let body = grooved_turned(true, 6.15, 5.0, 15.0, Proofs::Sample);
    let circle = |b: &Brep, e: EdgeId| match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (curve.clone(), *interval),
        EdgeShape::Collapsed => panic!("{e:?}"),
    };
    let points = |b: &Brep, e: EdgeId| {
        let (c, over) = circle(b, e);
        [0.1, 0.3, 0.5, 0.7, 0.9].map(|k| c.point(over.min() + k * over.length()))
    };
    // it stands in the plane x = 0, 80 from the slit
    let behind = |b: &Brep, e: EdgeId| points(b, e).iter().all(|p| p.x.abs() < 1e-9 && p.y < -50.0);
    let back = body
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| behind(&body, e))
        .unwrap();
    let (_, over) = circle(&body, back);
    assert!((over.length() - 2.0 * PI).abs() < 1e-12);
    for exchanged in [false, true] {
        let what = format!("ids exchanged {exchanged}");
        let mut d = body.edit();
        let (_, half) = d.split_edge(back, over.min() + PI).unwrap();
        if exchanged {
            let [a, b] = [back, half].map(|e| d.edge(e).unwrap().geometry().clone());
            for (e, g) in [(back, b), (half, a)] {
                let to = d.edge_mut(e).unwrap();
                (to.shape, to.ends, to.accuracy) = (g.shape, g.ends, g.accuracy);
            }
            for f in body.faces().map(scx_brep::Face::id) {
                d.edit_face(f, |f| {
                    for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if u.edge == back {
                            u.edge = half;
                        } else if u.edge == half {
                            u.edge = back;
                        }
                    }
                });
            }
        }
        let (two, _) = d.finish(&Document::default()).map_err(|u| u.cause).unwrap();
        sound(&what, &two);
        let (u, c) = accounted(&what, (15.0, 0.3), &two);
        for old in [back, half] {
            let (_, over) = circle(&two, old);
            // the length of it that what it became takes up, and nothing beside it
            let became = c.edges.kept(old);
            let mut length = 0.0;
            for &e in &became {
                for p in points(&u, e) {
                    assert!(
                        from_edge(&two, old, p) < 1e-9,
                        "{what}: {old:?} became {e:?}"
                    );
                }
                length += circle(&u, e).1.length();
            }
            assert!(
                (length - over.length()).abs() < 1e-9,
                "{what}: {old:?} {became:?}"
            );
        }
    }
}

/// The slit torus `body`, turned `tilt` degrees, with both rims chamfered `s`, every face, edge and
/// vertex of it accounted for as [`a_slits_chamfer_accounts_for_every_face_and_edge_once`] says.
fn accounted(what: &str, (tilt, s): (f64, f64), body: &Brep) -> (Brep, Changes) {
    let rim = rims(body);
    let ask = BlendAsk {
        edges: rim.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(Proofs::Sample),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, &[ask], &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
    let (u, c) = (&out.done.body, &out.done.changes);
    for f in body.faces() {
        let mut went = c.faces.kept(f.id());
        went.sort_unstable();
        let mut there: Vec<_> = u
            .faces()
            .filter(|g| g.surface() == f.surface())
            .map(scx_brep::Face::id)
            .collect();
        there.sort_unstable();
        assert!(!there.is_empty(), "{what}: {:?}", f.id());
        assert_eq!(went, there, "{what}: {:?}", f.id());
    }
    let old = |g: &scx_brep::Face<'_>| body.faces().any(|f| f.surface() == g.surface());
    let mut walls = Vec::new();
    for g in u.faces().filter(|g| !old(g)) {
        let made: Vec<_> = out.made.iter().filter(|m| m.face() == g.id()).collect();
        let [m] = made.as_slice() else {
            panic!("{what}: {:?} made {} times", g.id(), made.len());
        };
        assert!(rim.contains(&m.edge()), "{what}");
        let from = c.faces.origins(g.id()).expect("a new face");
        assert_eq!(from.as_slice(), [Origin::Edge(m.edge())], "{what}");
        // it lies along the wall its edge is a rim of
        let wall = |b: &Brep, e: EdgeId| {
            b.edge(e)
                .unwrap()
                .fins()
                .map(|x| b.face(x.face).unwrap().surface().clone())
                .find(|x| matches!(x, Surface::Plane(_)))
        };
        let its = wall(body, m.edge()).unwrap();
        // (a bevel is cut in two by the other one below the root, and is one face a link of
        // its rim: a piece may miss the wall, but not all that name the rim edge)
        for h in u.faces().filter(|h| h.surface() == g.surface()) {
            assert_eq!(c.faces.origins(h.id()), Some(from), "{what}");
        }
        let along = u
            .faces()
            .filter(|h| c.faces.origins(h.id()) == Some(from))
            .flat_map(|h| h.uses().map(|x| x.edge().id()).collect::<Vec<_>>())
            .filter_map(|e| wall(u, e));
        let along: Vec<Surface> = along.collect();
        assert!(along.contains(&its), "{what}: {:?}", g.id());
        // untilted the bevels meet on the bisector, at the root's ends; turned they meet
        // beside it, so one runs past the root's end and takes a corner off the other wall
        let other = along.iter().any(|w| *w != its);
        assert_eq!(other, tilt != 0.0, "{what}: {:?}", g.id());
        walls.push(its);
    }
    assert!(walls.iter().any(|w| *w != walls[0]), "{what}: both walls");
    let once = |live: bool, gone: usize, made: bool| usize::from(live) + gone == 1 && !made;
    for e in body.edges().map(scx_brep::Edge::id) {
        let k = &c.edges;
        let gone = k.removed.iter().filter(|&&r| r == e).count()
            + k.merged.iter().filter(|m| m.absorbed.contains(&e)).count();
        let made = k.origins(e).is_some();
        assert!(once(u.edge(e).is_some(), gone, made), "{what}: {e:?}");
    }
    for v in body.vertices().map(scx_brep::Vertex::id) {
        let k = &c.vertices;
        let gone = k.removed.iter().filter(|&&r| r == v).count()
            + k.merged.iter().filter(|m| m.absorbed.contains(&v)).count();
        let made = k.origins(v).is_some();
        assert!(once(u.vertex(v).is_some(), gone, made), "{what}: {v:?}");
    }
    comes_from_where_it_lies(what, (tilt == 0.0, s), (body, &rim), u, c);
    (out.done.body, out.done.changes)
}

/// How far `p` is from the edge `e` of `body`: from its curve where the nearest point there is the
/// edge's, else from its nearer end.
fn from_edge(body: &Brep, e: EdgeId, p: Point3) -> f64 {
    let edge = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let near = curve
        .invert_within(p, Some(interval), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    if near.is_inside() {
        return near.foot().distance;
    }
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t).distance(p));
    ends[0].min(ends[1])
}

/// Every edge and vertex of `u`, `body` with its `rim` chamfered, read back to where it came from:
/// one of `body`'s own id lies on that one, and a new one on each face, edge and vertex of `body`
/// its record names, or, where that is a rim edge, on a bevel made from it. A split edge's pieces
/// all name it (a slit trimmed on the bisector, `mirrored`, also has edges of no source, on its
/// bevels), and the torus's own seams, which each wall's part keeps a copy of, are among them.
fn comes_from_where_it_lies(
    what: &str,
    (mirrored, s): (bool, f64),
    (body, rim): (&Brep, &[EdgeId]),
    u: &Brep,
    c: &Changes,
) {
    let near = |p: Point3, e: EdgeId| from_edge(body, e, p);
    let off = |p: Point3, o: Origin| match o {
        Origin::Face(f) => match body.face(f).unwrap().surface() {
            Surface::Plane(s) => (p - s.frame().origin())
                .dot(Vec3::from(s.frame().z()))
                .abs(),
            Surface::Torus(_) => {
                let across = fmath::hypot(p.x, p.y + 35.0) - 35.0;
                (fmath::hypot(across, p.z) - 10.0).abs()
            }
            s => panic!("{what}: {s:?}"),
        },
        Origin::Edge(e) => near(p, e),
        Origin::Vertex(v) => (p - body.vertex(v).unwrap().point()).length(),
        o => panic!("{what}: {o:?} is nothing of the slit torus"),
    };
    // the edge's middle and its ends, or the vertex
    let on_edge = |e: EdgeId| {
        let edge = u.edge(e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("{what}: {e:?} collapsed");
        };
        [0.0, 0.3, 0.7, 1.0].map(|t| curve.point(interval.min() + interval.length() * t))
    };
    // the bevels a rim edge was made into have these edges and vertices
    let bevels = |e: EdgeId| {
        u.faces()
            .filter(move |f| {
                let from = c.faces.origins(f.id());
                from.is_some_and(|o| o.contains(Origin::Edge(e)))
            })
            .flat_map(|f| f.uses().map(|x| x.edge().id()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    // where an edge of the slit torus crosses the walls' planes
    let meets_walls = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Vec::new();
        };
        let at = |i: f64| curve.point(interval.min() + interval.length() * i / 512.0);
        let mut met = Vec::new();
        for f in body.faces() {
            let Surface::Plane(w) = f.surface() else {
                continue;
            };
            let side = |p: Point3| (p - w.frame().origin()).dot(Vec3::from(w.frame().z()));
            for i in 0..512 {
                let (mut lo, mut hi) = (f64::from(i), f64::from(i + 1));
                let first = side(at(lo));
                if first * side(at(hi)) > 0.0 {
                    continue;
                }
                for _ in 0..50 {
                    let k = 0.5 * (lo + hi);
                    if first * side(at(k)) > 0.0 {
                        lo = k;
                    } else {
                        hi = k;
                    }
                }
                met.push(at(hi));
            }
        }
        met
    };
    let lies = |x: Entity, points: &[Point3], o: Origin| {
        if o == Origin::Free {
            // the bisector's trim cuts with blocks, whose edges and corners come of nothing in
            // the slit torus: on the bevels alone, and never on a slit trimmed by the union
            let on_bevels = rim.iter().flat_map(|&r| bevels(r)).any(|b| match x {
                Entity::Vertex(v) => {
                    let b = u.edge(b).unwrap();
                    b.start().id() == v || b.end().id() == v
                }
                x => x == Entity::Edge(b),
            });
            assert!(
                mirrored && on_bevels,
                "{what}: {x:?} from nothing: {points:?}"
            );
            return;
        }
        if points.iter().all(|&p| off(p, o) < 2e-5) {
            return;
        }
        let on_bevel = |r: EdgeId| {
            bevels(r).iter().any(|&b| match x {
                Entity::Vertex(v) => {
                    let b = u.edge(b).unwrap();
                    b.start().id() == v || b.end().id() == v
                }
                x => x == Entity::Edge(b),
            })
        };
        // or `x` crosses the bevel from where the edge `o` runs into a wall's whole rim, asked or
        // below the groove, or from the vertex `o`: no point of it is further than the chamfer
        // from there (nor where the other bevel has taken this one's place: a piece of its rail
        // may stay on the torus, as the face's own cut)
        let from = match o {
            Origin::Edge(e) => meets_walls(e),
            Origin::Vertex(v) => vec![body.vertex(v).unwrap().point()],
            _ => Vec::new(),
        };
        let across = from
            .iter()
            .any(|&q| points.iter().all(|&p| (p - q).length() <= s + 2e-5));
        let named = match o {
            Origin::Edge(e) if rim.contains(&e) => on_bevel(e),
            _ => across,
        };
        assert!(named, "{what}: {x:?} is not on {o:?}: {points:?}");
    };
    for e in u.edges().map(scx_brep::Edge::id) {
        let points = on_edge(e);
        let from = c.edges.origins(e);
        assert_eq!(from.is_some(), body.edge(e).is_none(), "{what}: {e:?}");
        match from {
            None => assert!(points.iter().all(|&p| near(p, e) < 2e-5), "{what}: {e:?}"),
            Some(from) => {
                assert!(!from.as_slice().is_empty(), "{what}: {e:?} from nothing");
                from.iter().for_each(|&o| lies(e.into(), &points, o));
                // whatever edge of the slit torus it is a piece of is named
                for old in body.edges().map(scx_brep::Edge::id) {
                    if points.iter().all(|&p| near(p, old) < 1e-6) {
                        assert!(
                            from.contains(Origin::Edge(old)),
                            "{what}: {e:?} at {points:?} lies on {old:?}, which became {:?}, and comes from {from:?}",
                            c.edges.kept(old)
                        );
                    }
                }
            }
        }
    }
    for v in u.vertices() {
        let (id, p) = (v.id(), v.point());
        let from = c.vertices.origins(id);
        assert_eq!(from.is_some(), body.vertex(id).is_none(), "{what}: {id:?}");
        match from {
            None => assert!(off(p, Origin::Vertex(id)) < 2e-5, "{what}: {id:?}"),
            Some(from) => {
                assert!(!from.as_slice().is_empty(), "{what}: {id:?} from nothing");
                from.iter().for_each(|&o| lies(id.into(), &[p], o));
            }
        }
    }
    // at 1.2 the bevels cut the torus's equator in two, so the check above met a seam in pieces; at
    // 0.3 they leave it in one
    let split = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !rim.contains(e));
    assert!(
        s < 1.0 || split.clone().any(|e| c.edges.kept(e).len() > 1),
        "{what}: no seam in pieces"
    );
}

/// The slit torus's sizes of row `PF8135` and option F's volume at each, by `wrap_truth.py` at
/// 4096/64 (doubling the grid moves them by at most 8.1e-5 mm³).
const PAST_CLOSING: [(f64, f64); 2] = [(1.55, 69004.715828), (1.6, 68998.989058)];

/// Row `PF8135`: under Prove these were refused ("no sample decides a span near the boundary", an
/// edge of the part against a face of the bevel's tool) on every main without row `PF2812`'s reading
/// of a curve beside a NURBS face's side by its distance from it. The slit cut under Sample is held
/// at 1.6 alone here: at 1.55 the walk along the two bevels stalls, which is row `PF5548`'s.
#[test]
fn a_slit_torus_well_past_the_closing_size_is_chamfered_under_prove() {
    for (s, want) in PAST_CLOSING {
        torus_cut_under(Proofs::Prove, (6.15, 5.0), s, Proofs::Prove, want);
    }
    let (s, want) = PAST_CLOSING[1];
    torus_cut_under(Proofs::Sample, (6.15, 5.0), s, Proofs::Prove, want);
}

/// [`a_slit_torus_well_past_the_closing_size_is_chamfered_under_prove`]'s sizes under Sample.
#[test]
fn a_slit_torus_well_past_the_closing_size_is_chamfered_under_sample() {
    for (s, want) in PAST_CLOSING {
        torus_at_option_f(6.15, 5.0, s, Proofs::Sample, want);
    }
}

/// The same solid with every face its NURBS image is the same solid, so its chamfer is option F's.
#[test]
fn a_slit_torus_s_nurbs_twin_is_chamfered_as_the_torus_past_the_closing_size() {
    twin_past_closing(Proofs::Prove);
}

/// The rod's slits (row `PF7999`): `(zA, the walls' leans, tilt, s, volume)`. The rod keeps what either wall's
/// chamfered part holds, so over each point of its section it loses the stretch between the two
/// bevels: that stretch integrated over the section, each bevel the chord between its D59 feet
/// (`rod_union.py` of the case lab's `tests/data/chamfer_wrap`, good to 1e-4). The untilted ones
/// agree with the mirror plane's trim, `wrap_truth.py`, to that.
const RODS: [(f64, [f64; 2], f64, f64, f64); 26] = [
    (8.0, [45.0; 2], 0.0, 0.3, 25_105.411_038),
    (8.0, [45.0; 2], 15.0, 0.3, 25_104.454_810),
    (6.15, [5.0; 2], 0.0, 1.2, 25_082.417_399),
    // either side of s* = 1.412942
    (6.15, [5.0; 2], 0.0, 1.41, 25_064.625_580),
    (6.15, [5.0; 2], 0.0, 1.42, 25_063.664_827),
    (6.15, [5.0; 2], 0.0, 1.5, 25_055.554_362),
    (6.0, [5.0; 2], 0.0, 1.5, 25_053.634_737),
    (6.0, [5.0; 2], 5.0, 1.5, 25_053.648_425),
    (6.0, [5.0; 2], 20.0, 1.2, 25_080.293_669),
    (8.0, [2.0; 2], 20.0, 0.5, 25_125.823_635),
    // just past where the bevels of a turned slit run round
    (6.0, [5.0; 2], 20.0, 1.405, 25_063.138_071),
    (6.0, [5.0; 2], 20.0, 1.5, 25_053.643_497),
    // one wall square to the rod
    (7.0, [0.0, 30.0], 0.0, 1.0, 25_094.615_707),
    (7.0, [30.0, 0.0], 0.0, 1.0, 25_094.615_707),
    // two leans, the bevels meeting: the blend's own mitre
    (7.0, [5.0, 30.0], 0.0, 1.0, 25_091.886_283),
    (7.0, [30.0, 5.0], 0.0, 1.0, 25_091.886_283),
    (7.0, [5.0, 30.0], 10.0, 1.0, 25_091.389_341),
    // either side of each change of construction (truths at 512 x 1000, good to 1e-4): a hair off
    // the mirror and off square, then the last sizes that meet and the first that run round
    (6.15, [5.0, 5.1], 0.0, 1.2, 25_082.439_920),
    (6.15, [5.0; 2], 0.1, 1.2, 25_082.417_400),
    (7.0, [0.001, 30.0], 0.0, 1.0, 25_094.615_185),
    (6.0, [5.0; 2], 20.0, 1.3988, 25_063.720_261),
    (6.0, [5.0, 10.0], 0.0, 2.11, 24_988.933_781),
    (6.0, [5.0, 10.0], 0.0, 2.111, 24_988.794_092),
    // and running round, the last beside a wall square to the rod
    (6.0, [5.0, 10.0], 0.0, 2.4, 24_943.668_652),
    (6.0, [5.0, 10.0], 10.0, 2.4, 24_943.935_943),
    (6.0, [0.0, 10.0], 0.0, 1.6, 25_042.411_199),
];

/// Each of `rods` cut and chamfered under `proofs`: sound, at its volume, and the bevels said to
/// run round just where they do, where the rims are nowhere over `2 s` apart: on the plain slit
/// past `s* = (10 + zA) tan(half)`. With `nets`, every face on its NURBS image and geometry
/// promotion off.
fn rods_at_option_f(rods: &[(f64, [f64; 2], f64, f64, f64)], proofs: Proofs, nets: bool) {
    let mut off = Vec::new();
    for &(z_a, leans, tilt, s, want) in rods {
        let what = format!("rod zA {z_a} walls {leans:?} tilt {tilt} s {s} {proofs:?} nets {nets}");
        let body = leaning(0.0, false, z_a, leans, tilt, proofs);
        let edges = rims(&body);
        let made = if nets {
            chamfer_told(&on_nets(&body), &edges, s, (false, proofs))
        } else {
            chamfer_under(&body, &edges, s, proofs)
        };
        let (out, said) = match made {
            Ok(made) => made,
            Err(e) => {
                off.push(format!("{what}: {e}"));
                continue;
            }
        };
        let ran = said
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::ChamferRanRound { .. }))
            .count();
        let [l, r] = leans.map(|a| fmath::tan(a.to_radians()));
        let round = 2.0 * s > (10.0 + z_a) * (l + r);
        let (got, faces) = (vol(&out), out.faces().count());
        let near = (got - want).abs() < volume_within(leans[0].max(leans[1]), s);
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
        let right = report.is_clean() && report.class == scx_check::Class::Solid;
        if !near || ran != if round { 2 } else { 0 } || !right {
            off.push(format!(
                "{what}: {got} for {want}, {faces} faces, {ran} run round, {report:?}"
            ));
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

#[test]
fn a_slit_rod_has_both_rims_chamfered_at_option_f() {
    rods_at_option_f(&RODS, Proofs::Sample, false);
}

#[test]
fn a_slit_rod_is_chamfered_at_option_f_under_prove() {
    rods_at_option_f(&RODS, Proofs::Prove, false);
}

/// Row `PF6375`: the same solids with every face on its NURBS image, whose net starts along the
/// rod's side, so that each rail crosses the start. The volumes are the integral's as they are.
#[test]
fn a_slit_rods_nurbs_twin_has_both_rims_chamfered_at_option_f() {
    rods_at_option_f(&RODS, Proofs::Sample, true);
}

/// One of each kind: wide, turned, short of `s*` and past it, narrow, square, of two leans.
#[test]
fn a_slit_rods_nurbs_twin_is_chamfered_at_option_f_under_prove() {
    let rods = [0, 1, 2, 3, 5, 9, 12, 16, 24].map(|i| RODS[i]);
    rods_at_option_f(&rods, Proofs::Prove, true);
}

/// A rod's slit beside other faces: 5 from the rod's end, beside a hole across the rod on either
/// side or both, and beside a step in the rod. The walls' planes run on through them all, the
/// groove's rims and their bevels stay clear, so the chamfer takes off what it does on the plain
/// rod (row `PF7999`).
#[test]
fn a_rods_slit_is_chamfered_beside_its_other_faces() {
    let cylinder = |o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, long: f64| {
        with_cx(|cx| {
            scx_make::cylinder(&frame(o, z, x), mm(r), mm(long), cx)
                .unwrap()
                .body
        })
    };
    let along = |x: f64, r: f64, long: f64| {
        cylinder([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r, long)
    };
    let hole = |x: f64| {
        cylinder(
            [x, -15.0, -1.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            2.0,
            30.0,
        )
    };
    let less = |a: &Brep, b: &Brep| boolean_under(a, b, BooleanOp::Subtract, Proofs::Sample);
    let mut off = Vec::new();
    for (tilt, chamfered) in [(0.0, 25_105.411_038), (15.0, 25_104.454_810)] {
        let plain = grooved_turned(false, 8.0, 45.0, tilt, Proofs::Sample);
        let near_end = less(&plain, &along(5.0, 12.0, 60.0));
        let one = less(&plain, &hole(9.0));
        let two = less(&one, &hole(-9.0));
        let stepped = boolean_under(
            &near_end,
            &along(5.0, 6.0, 20.0),
            BooleanOp::Union,
            Proofs::Sample,
        );
        let flanged = boolean_under(
            &near_end,
            &along(5.0, 16.0, 20.0),
            BooleanOp::Union,
            Proofs::Sample,
        );
        let takes = vol(&plain) - chamfered;
        for (what, body) in [
            ("near its end", near_end),
            ("a hole", one),
            ("two holes", two),
            ("a neck", stepped),
            ("a flange", flanged),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let out = match chamfer_under(&body, &rims(&body), 0.3, proofs) {
                    Ok((out, _)) => out,
                    Err(e) => {
                        off.push(format!("{what} turned {tilt} {proofs:?}: {e}"));
                        continue;
                    }
                };
                let report =
                    with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
                let took = vol(&body) - vol(&out);
                if (took - takes).abs() > volume_within(45.0, 0.3) || !report.is_clean() {
                    off.push(format!(
                        "{what} turned {tilt} {proofs:?}: took {took} for {takes}, {report:?}"
                    ));
                }
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

/// Row `PF6375`: a slit rod's twin with more on it than the slit is not united: a hole beside the slit,
/// or the rod's end 5 from it, stands within reach of a wall's whole rim. It is blended as it was, and
/// takes what the plain rod's chamfer does.
#[test]
fn a_slit_rods_nurbs_twin_is_chamfered_beside_its_other_faces() {
    let cylinder = |o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, long: f64| {
        with_cx(|cx| {
            let made = scx_make::cylinder(&frame(o, z, x), mm(r), mm(long), cx);
            made.unwrap().body
        })
    };
    let past_5 = cylinder(
        [5.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        12.0,
        60.0,
    );
    let hole = cylinder(
        [9.0, -15.0, -1.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        2.0,
        30.0,
    );
    let mut off = Vec::new();
    for (tilt, chamfered) in [(0.0, 25_105.411_038), (15.0, 25_104.454_810)] {
        let plain = grooved_turned(false, 8.0, 45.0, tilt, Proofs::Sample);
        let takes = vol(&plain) - chamfered;
        for (what, tool) in [("near its end", &past_5), ("a hole", &hole)] {
            let body = boolean_under(&plain, tool, BooleanOp::Subtract, Proofs::Sample);
            let edges = rims(&body);
            let net = on_nets(&body);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{what} turned {tilt} {proofs:?}");
                match chamfer_nets(&net, &edges, 0.3, (false, proofs)) {
                    Err(e) => off.push(format!("{what}: {e}")),
                    Ok(out) => {
                        sound(&what, &out);
                        let took = vol(&body) - vol(&out);
                        if (took - takes).abs() > volume_within(45.0, 0.3) {
                            off.push(format!("{what}: took {took} for {takes}"));
                        }
                    }
                }
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

/// A second solid in the part, a small ball standing in the groove's opening clear of both walls,
/// is no part of what is picked: the rod's twin is chamfered and the ball stays (review 1287W).
#[test]
fn a_ball_in_a_slit_rods_opening_stays_on_nets() {
    let rod = leaning(0.0, false, 7.0, [0.0, 30.0], 0.0, Proofs::Sample);
    let ball = with_cx(|cx| {
        let f = frame([0.43, 0.0, 8.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sphere(&f, mm(0.05), cx).unwrap().body
    });
    let edges = rims(&rod);
    let at = |body: &Brep, e: EdgeId| {
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            panic!("a rim is a curve");
        };
        curve.point(interval.mid())
    };
    let body = boolean_under(&rod, &ball, BooleanOp::Union, Proofs::Sample);
    // the rod's rims in the body of two solids
    let edges: Vec<EdgeId> = edges
        .iter()
        .map(|&e| {
            let p = at(&rod, e);
            let near = |x: &EdgeId| {
                matches!(body.edge(*x).unwrap().shape(), EdgeShape::Curve { .. })
                    && at(&body, *x).distance(p) < 1e-6
            };
            body.edges()
                .map(scx_brep::Edge::id)
                .find(near)
                .expect("the rim is kept")
        })
        .collect();
    let net = on_nets(&body);
    let small = 4.0 / 3.0 * PI * 0.05 * 0.05 * 0.05;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let out = chamfer_nets(&net, &edges, 1.0, (false, proofs)).unwrap();
        sound("a ball in the opening", &out);
        let want = 25_094.615_707 + small;
        let got = vol(&out);
        assert!(
            (got - want).abs() < volume_within(30.0, 1.0),
            "{proofs:?}: {got} for {want}"
        );
        // the allowance above is no more than the ball: it is there by its own face
        let on_ball = |p: Point3| (p.distance(Point3::new(0.43, 0.0, 8.5)) - 0.05).abs() < 1e-6;
        let kept = out.vertices().any(|v| on_ball(v.point()));
        assert!(kept, "{proofs:?}: the ball is gone");
    }
}

/// A bar over a turned slit's opening, clear of the host, is no part of what is picked, on nets as
/// on the host's own surfaces (review 1289S): it is there whole when the rims are chamfered.
#[test]
fn a_bar_over_a_turned_slits_opening_stays_on_nets() {
    let (st, ct) = fmath::sin_cos(15.0_f64.to_radians());
    let bar = with_cx(|cx| {
        let (x, y) = (-0.55, -0.02);
        let at = [ct * x - st * y, st * x + ct * y, 10.05];
        let f = frame(at, [0.0, 0.0, 1.0], [ct, st, 0.0]);
        scx_make::block(&f, [mm(1.1), mm(0.04), mm(0.04)], cx)
            .unwrap()
            .body
    });
    let mut off = Vec::new();
    for torus in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("torus {torus} {proofs:?}");
            let host = leaning(0.0, torus, 6.15, [5.0; 2], 15.0, proofs);
            let body = boolean_under(&host, &bar, BooleanOp::Union, proofs);
            assert_eq!(body.lumps().count(), 2, "{what}");
            let of = |b: &Brep| chamfer_nets(&on_nets(b), &rims(b), 0.6, (false, proofs));
            let (alone, out) = match (of(&host), of(&body)) {
                (Ok(alone), Ok(out)) => (alone, out),
                (a, b) => {
                    let [a, b] = [a, b].map(|r| r.map(|b| vol(&b)));
                    off.push(format!("{what}: alone {a:?}, with the bar {b:?}"));
                    continue;
                }
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mid = Point3::new(0.0, 0.0, 10.07);
            let inside = scx_bodyq::classify_point(&out, mid, &mut budget, &stop).unwrap();
            let held =
                matches!(inside, scx_bodyq::PointClass::In(r) if out.lumps().any(|l| l == r));
            let (n, more) = (out.lumps().count(), vol(&out) - vol(&alone));
            if n != 2 || !held || (more - vol(&bar)).abs() > 1e-6 {
                off.push(format!("{what}: {n} solids, {more} more, {inside:?}"));
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

/// Another solid in the groove's opening, or in a hole beside it, is none of the picked rod's: it
/// stays as it was while the rims are chamfered (row `PF7999`). A ball of radius 0.05 at z 8.5, where
/// the opening of walls square and leaning 30 spans x 0 to 0.866, clear of both; the bevels of a wall
/// square to the rod, those that run round and those on the bisector.
#[test]
fn a_solid_in_the_grooves_opening_stays() {
    let mut off = Vec::new();
    for (z_a, leans, x, s, want) in [
        (7.0, [0.0, 30.0], 0.43, 1.0, 25_094.615_707),
        (6.0, [5.0, 10.0], 0.1, 2.4, 24_943.668_652),
        (6.15, [5.0, 5.0], 0.0, 1.5, 25_055.554_362),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("zA {z_a} walls {leans:?} s {s} {proofs:?}");
            let rod = leaning(0.0, false, z_a, leans, 0.0, proofs);
            let at = Point3::new(x, 0.0, 8.5);
            let ball = with_cx(|cx| {
                let f = frame([x, 0.0, 8.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                scx_make::sphere(&f, mm(0.05), cx).unwrap().body
            });
            let body = boolean_under(&rod, &ball, BooleanOp::Union, proofs);
            assert_eq!(body.lumps().count(), 2, "{what}");
            let (out, _) = match chamfer_under(&body, &rims(&body), s, proofs) {
                Ok(made) => made,
                Err(e) => {
                    off.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let inside = scx_bodyq::classify_point(&out, at, &mut budget, &stop).unwrap();
            let held =
                matches!(inside, scx_bodyq::PointClass::In(r) if out.lumps().any(|l| l == r));
            let small = vol(&body) - vol(&rod);
            let near = (vol(&out) - want - small).abs() < volume_within(leans[1], s);
            let there = (small - 4.0 / 3.0 * PI * 0.05 * 0.05 * 0.05).abs() < 1e-7;
            if out.lumps().count() != 2 || !held || !near || !there {
                let (got, n) = (vol(&out), out.lumps().count());
                off.push(format!(
                    "{what}: {got} for {want} + {small}, {n} solids, {inside:?}"
                ));
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

/// The rest of a body goes through the chamfer of a slit's rims untouched (row `PF7999`): a bar clear
/// of a turned torus slit that both walls' slabs cross (it lost its middle), a ball in that slit's
/// opening, one in a void of the torus, one in a hole a rod's bevel crosses; and a void of the torus
/// alone and beside the bar. Each against the same chamfer without it: the volume, the solids, the
/// voids, and a point of it still in it.
#[test]
fn the_rest_of_the_body_is_not_cut_with_the_slit() {
    let ball = |at: [f64; 3], r: f64| {
        with_cx(|cx| {
            let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            scx_make::sphere(&f, mm(r), cx).unwrap().body
        })
    };
    let (sn, cs) = fmath::sin_cos(15.0_f64.to_radians());
    let bar = with_cx(|cx| {
        let o = [-0.55 * cs + 0.02 * sn, -0.55 * sn - 0.02 * cs, 10.05];
        let f = frame(o, [0.0, 0.0, 1.0], [cs, sn, 0.0]);
        scx_make::block(&f, [mm(1.1), mm(0.04), mm(0.04)], cx)
            .unwrap()
            .body
    });
    assert!((vol(&bar) - 0.001_76).abs() < 1e-12);
    let voids = |b: &Brep| {
        let inner = |r: &scx_brep::Region<'_>| !r.is_solid() && !r.is_outside();
        b.regions().filter(inner).count()
    };
    let mut off = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let torus = leaning(0.0, true, 6.15, [5.0; 2], 15.0, proofs);
        let straight = leaning(0.0, true, 6.15, [5.0; 2], 0.0, proofs);
        let hollow = boolean_under(
            &torus,
            &ball([4.0, 0.0, 2.0], 0.5),
            BooleanOp::Subtract,
            proofs,
        );
        // the rim's top is at (2, 0, 10); over x 2.15 the bevel runs at z 9.94
        let hole = with_cx(|cx| {
            let f = frame([2.15, 0.0, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            scx_make::cylinder(&f, mm(0.08), mm(2.0), cx).unwrap().body
        });
        let holed = boolean_under(
            &leaning(0.0, false, 8.0, [45.0; 2], 0.0, proofs),
            &hole,
            BooleanOp::Subtract,
            proofs,
        );
        for (what, picked, other, at, s) in [
            ("a bar over it", &torus, &bar, [0.0, 0.0, 10.07], 0.6),
            ("a bar, past s*", &torus, &bar, [0.0, 0.0, 10.07], 1.5),
            ("a bar, untilted", &straight, &bar, [0.0, 0.0, 10.07], 0.6),
            ("a bar and a void", &hollow, &bar, [0.0, 0.0, 10.07], 0.6),
            (
                "in the opening",
                &torus,
                &ball([0.0, 0.0, 8.5], 0.05),
                [0.0, 0.0, 8.5],
                0.6,
            ),
            (
                "in a void",
                &hollow,
                &ball([4.0, 0.0, 2.0], 0.2),
                [4.0, 0.0, 2.0],
                0.6,
            ),
            (
                "in a hole",
                &holed,
                &ball([2.15, 0.0, 9.97], 0.02),
                [2.15, 0.0, 9.97],
                0.3,
            ),
        ] {
            let what = format!("{what} {proofs:?}");
            let body = boolean_under(picked, other, BooleanOp::Union, proofs);
            assert_eq!(body.lumps().count(), 2, "{what}");
            let without = chamfer_under(picked, &rims(picked), s, proofs);
            let with = chamfer_under(&body, &rims(&body), s, proofs);
            let ((without, _), (with, _)) = match (without, with) {
                (Ok(a), Ok(b)) => (a, b),
                (a, b) => {
                    let said = [a, b].map(|r| r.err().map(|e| e.to_string()));
                    off.push(format!("{what}: {said:?}"));
                    continue;
                }
            };
            let extra = vol(&with) - vol(&without) - vol(other);
            let at = Point3::new(at[0], at[1], at[2]);
            let inside =
                scx_bodyq::classify_point(&with, at, &mut Budget::unlimited(), &Stop::new());
            let held =
                matches!(inside, Ok(scx_bodyq::PointClass::In(r)) if with.lumps().any(|l| l == r));
            let (n, v) = (
                with.lumps().count(),
                [voids(&with), voids(&without), voids(picked)],
            );
            if extra.abs() > 1e-7 || n != 2 || !held || v != [v[2]; 3] {
                off.push(format!(
                    "{what}: {extra} over, {n} solids, voids {v:?}, {inside:?}"
                ));
            }
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

/// The curve of degree two whose control points are `at` with the weights `w` on `knots`, a double knot
/// at each joint, bent by `(x, y, z) -> (x, y, z / 2 + y^2 / 10)`: a square, so exact at degree four.
fn bent_net(knots: &[f64], at: &[[f64; 3]], w: &[f64]) -> (KnotVector, Vec<[f64; 3]>, Vec<f64>) {
    let mut joints = knots.to_vec();
    joints.dedup();
    assert_eq!(at.len(), 2 * joints.len() - 1);
    let (two, four) = ([1.0, 2.0, 1.0], [1.0, 4.0, 6.0, 4.0, 1.0]);
    let (mut points, mut weights) = (vec![], vec![]);
    for span in 0..joints.len() - 1 {
        let h = [0, 1, 2].map(|k| {
            let ([_, y, z], w) = (at[2 * span + k], w[2 * span + k]);
            [y * w, z * w, w]
        });
        for (k, all) in four.into_iter().enumerate().skip(usize::from(span > 0)) {
            let mut sum = [0.0; 3];
            for i in 0..3 {
                for j in (0..3).filter(|j| i + j == k) {
                    let c = two[i] * two[j] / all;
                    let ([y, z, w], [y1, _, w1]) = (h[i], h[j]);
                    sum[0] += c * y * w1;
                    sum[1] += c * (0.5 * z * w1 + 0.1 * y * y1);
                    sum[2] += c * w * w1;
                }
            }
            points.push([at[0][0], sum[0] / sum[2], sum[1] / sum[2]]);
            weights.push(sum[2]);
        }
    }
    let last = joints.len() - 1;
    let knots = joints
        .iter()
        .enumerate()
        .flat_map(|(i, &k)| vec![k; if i == 0 || i == last { 5 } else { 4 }]);
    (
        KnotVector::new(4, knots.collect()).unwrap(),
        points,
        weights,
    )
}

/// A rod of two lobes along x: the section of the rod of radius 10, its seam at the bottom, half as
/// high and sheared up by `y^2 / 10`: `y = 10 cos t`, `z = 5 sin t + 10 cos^2 t` (review 1292P).
fn two_lobes() -> Brep {
    let rod = with_cx(|cx| {
        let f = frame([-80.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
        let made = scx_make::cylinder(&f, mm(10.0), mm(160.0), cx);
        made.unwrap().body
    });
    let bent = |p: Point3| Point3::new(p.x, p.y, 0.5 * p.z + 0.1 * p.y * p.y);
    let mut draft = rod.edit();
    let round = 2.0 * PI * 10.0;
    let side = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let side = rod.faces().find(side).unwrap();
    let Surface::Cylinder(c) = side.surface() else {
        panic!("the side is round");
    };
    let turn = Extent1d::new(0.0, round).unwrap();
    let long = Extent1d::new(0.0, 160.0).unwrap();
    let was = c.to_nurbs(&Extent2d::from_intervals(turn, long)).unwrap();
    // the section, its ends one point to the bit
    let (old, w) = (was.points(), was.weights().unwrap());
    let rows = 0..old.nrows();
    let at: Vec<_> = rows.clone().map(|i| *old.get(i, 0).unwrap()).collect();
    let w: Vec<_> = rows.map(|i| *w.get(i, 0).unwrap()).collect();
    let (on, mut section, mut w) = bent_net(was.knot_vector(ParamAxis::U).knots(), &at, &w);
    let n = section.len();
    (section[n - 1], w[n - 1]) = (section[0], w[0]);
    let across = |x: f64| section.iter().map(move |&[_, y, z]| [x, y, z]);
    let points = across(0.0).flat_map(|[_, y, z]| [-80.0, 80.0].map(|x| [x, y, z]));
    let net = NurbsSurface::<3>::new(
        on.clone(),
        was.knot_vector(ParamAxis::V).clone(),
        Net::new(n, 2, points.collect()).unwrap(),
        Some(Net::new(n, 2, w.iter().flat_map(|&w| [w; 2]).collect()).unwrap()),
    );
    draft.face_mut(side.id()).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    for e in rod.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("an edge of the rod is a curve");
        };
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        if !matches!(curve, Curve::Circle(_)) {
            // the seam, along the rod
            let ends = ends.map(|p| bent(p).to_array()).to_vec();
            let (a, b) = (interval.min(), interval.max());
            let on = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let line = NurbsCurve::<3>::new(on, ends, None).unwrap();
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(line)),
                interval: *interval,
            };
            continue;
        }
        // a rim runs as the net does, and on the net's own parameter
        let x = ends[0].x;
        let quarter = curve.point(interval.min() + 0.25 * interval.length());
        let u = Point2::new(0.25 * round, 0.0);
        assert!((side.surface().point(u).y - quarter.y).abs() < 1e-9);
        for f in rod.faces() {
            for l in &mut draft.face_mut(f.id()).unwrap().loops {
                for u in l.uses.iter_mut().filter(|u| u.edge == e.id()) {
                    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                        panic!("a rim has its image on each face");
                    };
                    let image = if let Surface::Plane(cap) = f.surface() {
                        let (o, i, j) = (cap.frame().origin(), cap.frame().x(), cap.frame().y());
                        let flat = |p: [f64; 3]| {
                            let v = Point3::from(p) - o;
                            [v.dot(Vec3::from(i)), v.dot(Vec3::from(j))]
                        };
                        let at = across(x).map(flat).collect();
                        NurbsCurve::<2>::new(on.clone(), at, Some(w.clone()))
                    } else {
                        let on = KnotVector::new(1, vec![0.0, 0.0, round, round]).unwrap();
                        let at = vec![[0.0, x + 80.0], [round, x + 80.0]];
                        NurbsCurve::<2>::new(on, at, None)
                    };
                    *curve = Curve2::Nurbs(Arc::new(image.unwrap()));
                    *interval = turn;
                }
            }
        }
        let rim = NurbsCurve::<3>::new(on.clone(), across(x).collect(), Some(w.clone())).unwrap();
        for k in 0..=40 {
            let [_, y, z] = rim
                .point(round * f64::from(k) / 40.0, Approach::Below)
                .unwrap();
            let (cos, sin) = (y / 10.0, (z - y * y / 10.0) / 5.0);
            assert!((cos * cos + sin * sin - 1.0).abs() < 1e-12, "{y} {z}");
        }
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(rim)),
            interval: turn,
        };
    }
    for v in rod.vertices() {
        draft.vertex_mut(v.id()).unwrap().point = bent(v.point());
    }
    draft.finish(&Document::default()).unwrap().0
}

/// A V-groove in one lobe of a rod of two is chamfered there alone: each wall's plane cuts the other
/// lobe too, which is not the groove's (review 1292P). In either lobe, on nets. What the chamfer
/// takes is integrated over the section: along the rod the chord between a bevel's two feet, both
/// bevels running on below the root's ends until they meet.
#[test]
fn a_slit_in_one_lobe_leaves_the_other_as_it_was() {
    let whole = two_lobes();
    assert!((vol(&whole) - PI * 50.0 * 160.0).abs() < 1e-6);
    let wide = 5.0 * fmath::tan(5.0_f64.to_radians());
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let wedge = crate::sc::polygon(&[[0.0, -7.0], [-wide, -12.0], [wide, -12.0]]);
    for (from, to) in [(0.0, 15.0), (-15.0, 0.0)] {
        let wedge = crate::sc::extrude_in(&f, wedge.clone(), vec![], from, to);
        let body = boolean_under(&whole, &wedge, BooleanOp::Subtract, Proofs::Sample);
        let (edges, net) = (rims(&body), on_nets(&body));
        assert_eq!(edges.len(), 2);
        // in the other lobe, inside both walls' slabs
        let far = Point3::new(0.0, if from < 0.0 { 8.0 } else { -8.0 }, 8.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("the groove from {from} to {to} {proofs:?}");
            let out = chamfer_nets(&net, &edges, 0.1, (false, proofs)).unwrap();
            sound(&what, &out);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let is = scx_bodyq::classify_point(&out, far, &mut budget, &stop).unwrap();
            let held = matches!(is, scx_bodyq::PointClass::In(r) if out.lumps().any(|l| l == r));
            assert!(held, "{what}: the other lobe is cut, {is:?}");
            let took = vol(&net) - vol(&out);
            assert!((took - 0.105_953).abs() < 5e-5, "{what}: took {took}");
        }
    }
}

/// As above, under Sample.
#[test]
fn a_slit_torus_s_nurbs_twin_is_chamfered_past_the_closing_size_under_sample() {
    twin_past_closing(Proofs::Sample);
}

/// The NURBS twin of the slit torus chamfered under `proofs` at each size of [`PAST_CLOSING`].
fn twin_past_closing(proofs: Proofs) {
    let body = grooved(true, 6.15, 5.0, proofs);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap();
    assert!(
        twin.kept.is_empty(),
        "every face converted: {:?}",
        twin.kept
    );
    for (s, want) in PAST_CLOSING {
        let what = format!("torus twin s {s} {proofs:?}");
        let (out, _) = chamfer_under(&twin.body, &rims(&body), s, proofs)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        at_option_f(&what, &out, 5.0, s, want);
    }
}

/// `body` with every face on its NURBS image.
fn on_nets(body: &Brep) -> Brep {
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    assert!(twin.faces().all(net), "every face on a net");
    twin
}

/// `a` less `b` under Sample with geometry promotion off, every face still on a net.
fn subtract_nets(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body;
    assert!(
        out.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    out
}

/// The equal chamfer `s` of `edges` under `proofs`, geometry promotion on or off.
fn chamfer_nets(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    (promotes, proofs): (bool, Proofs),
) -> Result<Brep, InsertError> {
    chamfer_told(body, edges, s, (promotes, proofs)).map(|(out, _)| out)
}

/// [`chamfer_nets`], with what it said.
fn chamfer_told(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    ways: (bool, Proofs),
) -> Result<(Brep, Vec<Warning>), InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(s)));
    blend_told(body, edges, (size, Section::Chord), ways)
}

/// The blend of `edges` of this size and section under `proofs`, geometry promotion on or off.
fn blend_nets(
    body: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    (promotes, proofs): (bool, Proofs),
) -> Result<Brep, InsertError> {
    blend_told(body, edges, (size, section), (promotes, proofs)).map(|(out, _)| out)
}

/// [`blend_nets`], with what it said.
fn blend_told(
    body: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    (promotes, proofs): (bool, Proofs),
) -> Result<(Brep, Vec<Warning>), InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    blend(body, &[ask], &mut cx).map(|b| (b.done.body, b.done.report.warnings))
}

/// The slit torus of [`grooved`], its ring's axis up or down: its net runs the other way round
/// the tube, so the rims meet its seam going the other way.
fn slit_ring(up: bool, z_a: f64, half: f64) -> Brep {
    let host = with_cx(|cx| {
        let z = if up { 1.0 } else { -1.0 };
        let f = frame([0.0, -35.0, 0.0], [0.0, 0.0, z], [0.0, -1.0, 0.0]);
        scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body
    });
    let air = [1.0, -1.0].map(|side| wall_block(side, z_a, half, 30.0));
    let wedge = boolean_under(&air[0], &air[1], BooleanOp::Intersect, Proofs::Sample);
    boolean_under(&host, &wedge, BooleanOp::Subtract, Proofs::Sample)
}

/// The block in the air of the wall through (0, y, `z_a`) that leans `half` degrees from vertical,
/// up towards `side` x: 100 up and down the wall from there, `depth` along y each way about
/// y = 0 and 200 thick.
fn wall_block(side: f64, z_a: f64, half: f64, depth: f64) -> Brep {
    let (sn, c) = fmath::sin_cos(half.to_radians());
    let (up, out) = ([side * sn, 0.0, c], [-side * c, 0.0, sn]);
    // the block's x is along y, turned so that its y, out x x, is up the wall
    let o = [-100.0 * up[0], side * depth, z_a - 100.0 * up[2]];
    with_cx(|cx| {
        scx_make::block(
            &frame(o, out, [0.0, -side, 0.0]),
            [mm(2.0 * depth), mm(200.0), mm(200.0)],
            cx,
        )
        .unwrap()
        .body
    })
}

/// Row `PF6337`: the slit torus on nets is chamfered to option F as on its own faces, with
/// geometry promotion on or off, whichever rim is picked first and whichever way its net runs
/// round the tube. The blend's general answer took 0.0037 more at `z_a` 8, and stopped at the
/// groove's tip at 9. Truths: the module doc's integral.
#[test]
fn a_slit_torus_on_nets_is_chamfered_at_option_f() {
    for (z_a, want) in [(8.0, 69_082.443_957_8), (9.0, 69_086.303_184_7)] {
        for up in [true, false] {
            let body = on_nets(&slit_ring(up, z_a, 10.0));
            let rim = slit_rims(&body, 10.0, z_a);
            let back: Vec<EdgeId> = rim.iter().rev().copied().collect();
            for (edges, promotes) in [(&rim, false), (&back, false), (&rim, true)] {
                let what = format!("zA {z_a}, axis up {up}, {edges:?}, promotes {promotes}");
                let out = chamfer_nets(&body, edges, 0.1, (promotes, Proofs::Sample))
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eq!(out.faces().len(), 5, "{what}");
                at_option_f(&what, &out, 10.0, 0.1, want);
            }
        }
    }
}

/// t2 1288T point 5: one slit torus on nets, its ring's net recording no period, either or both. The
/// points and the trims are the same, and so is the chamfer, option F's.
#[test]
fn a_slit_torus_s_net_is_chamfered_alike_whatever_periods_it_records() {
    for up in [true, false] {
        alike_whatever_periods(up);
    }
}

fn alike_whatever_periods(up: bool) {
    let ring = on_nets(&slit_ring(up, 8.0, 10.0));
    let rim = slit_rims(&ring, 10.0, 8.0);
    let host = ring
        .faces()
        .find(|f| closes_both_ways(f.surface()))
        .expect("the ring's face");
    let Surface::Nurbs(given) = host.surface() else {
        panic!("the ring is no net");
    };
    let plain = NurbsSurface::new(
        given.knot_vector(ParamAxis::U).clone(),
        given.knot_vector(ParamAxis::V).clone(),
        given.points().clone(),
        given.weights().cloned(),
    )
    .unwrap();
    let uv = host.uv_box().unwrap();
    assert!(
        uv.is_contained_by(&plain.domain(), 1e-9),
        "{uv:?} in {:?}",
        plain.domain()
    );
    let mut volumes = Vec::new();
    for axes in [
        vec![],
        vec![ParamAxis::U],
        vec![ParamAxis::V],
        vec![ParamAxis::U, ParamAxis::V],
    ] {
        let net = axes
            .iter()
            .fold(plain.clone(), |n, &a| n.with_period(a).unwrap());
        let mut draft = ring.edit();
        draft.face_mut(host.id()).unwrap().surface = Surface::Nurbs(net.into());
        let done = draft.finish(&Document::with_resolution(ring.resolution()));
        let body = done.map_err(|u| u.cause).unwrap().0;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("axis up {up}, periods {axes:?} {proofs:?}");
            let out = chamfer_nets(&body, &rim, 0.1, (false, proofs))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            at_option_f(&what, &out, 10.0, 0.1, 69_082.443_957_8);
            volumes.push((what, vol(&out)));
        }
    }
    let first = volumes[0].1;
    for (what, v) in &volumes {
        assert!((v - first).abs() < 1e-6, "{what}: {v}, not {first}");
    }
}

/// Whether `s` is a net that closes both ways, by its points: the ring's among a slit torus's.
fn closes_both_ways(s: &Surface) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    let d = n.domain();
    let gap = |a: Point2, b: Point2| (s.point(a) - s.point(b)).length();
    let (lo, hi, mid) = (d.min(), d.max(), d.min() + (d.max() - d.min()) * 0.5);
    n.knot_vector(ParamAxis::U).degree() == 2
        && gap(Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y)) < 1e-9
        && gap(Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y)) < 1e-9
}

/// The same for the wider slit, and the narrow one either side of `s*` (1.412942), past which
/// each bevel runs on round the tube. Those are asked under Prove here, under Sample (row `PF8770`)
/// by the test on the twin past the closing size.
#[test]
fn a_slit_torus_on_nets_is_chamfered_at_option_f_at_either_width() {
    for (z_a, half, s, proofs, want) in [
        (8.0, 45.0, 0.3, Proofs::Sample, 69_059.895_782),
        (6.15, 5.0, 1.2, Proofs::Prove, 69_036.954_41),
        (6.15, 5.0, 1.5, Proofs::Prove, 69_010.152_43),
    ] {
        let body = on_nets(&slit_ring(true, z_a, half));
        let rim = slit_rims(&body, half, z_a);
        let what = format!("zA {z_a} half {half} s {s}");
        let out =
            chamfer_nets(&body, &rim, s, (false, proofs)).unwrap_or_else(|e| panic!("{what}: {e}"));
        at_option_f(&what, &out, half, s, want);
    }
}

/// The rim edges of the slit torus `body` on nets: those with both ends and the middle on one of
/// the walls, but the root.
fn slit_rims(body: &Brep, half: f64, z_a: f64) -> Vec<EdgeId> {
    let rim: Vec<EdgeId> = [1.0, -1.0]
        .into_iter()
        .flat_map(|side| on_wall(body, side, half, z_a))
        .collect();
    let once = |e: &&EdgeId| rim.iter().filter(|x| x == e).count() == 1;
    let rim: Vec<EdgeId> = rim.iter().filter(once).copied().collect();
    assert!(rim.len() >= 2, "rims {rim:?}");
    rim
}

/// The edges of `body` on the wall of [`wall_block`], on the near side of the ring.
fn on_wall(body: &Brep, side: f64, half: f64, z_a: f64) -> Vec<EdgeId> {
    let (sn, c) = fmath::sin_cos(half.to_radians());
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.3, 0.6, 1.0].iter().all(|k| {
                let q = curve.point(interval.min() + k * interval.length());
                (q.x * -side * c + (q.z - z_a) * sn).abs() < 1e-5 && q.y > -30.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// As [`sound`], but for one pair the full check may leave undecided, naming no fault: the ring's net
/// against the round beside it, near the net's start (an owed proof, row PF8270).
fn sound_but_ring_on_round(what: &str, out: &Brep) {
    let report = with_cx(|cx| scx_check::check(out, cx, scx_check::Scope::Full).unwrap());
    let surface = |f: FaceId| out.face(f).unwrap().surface().clone();
    // the walls' nets are flat, one piece each way
    let ring = |f: FaceId| matches!(surface(f), Surface::Nurbs(n) if n.points().nrows() > 2 && n.points().ncols() > 2);
    let round = |f: FaceId| matches!(surface(f), Surface::Procedural(_));
    let named = report.undecided.iter().all(|u| {
        matches!(u, scx_check::Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Unresolved { .. } | SsiError::Procedural { .. },
        } if (ring(*a) && round(*b)) || (ring(*b) && round(*a)))
    }) && report.undecided.len() <= 1;
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid && named,
        "{what}: {report:?}"
    );
}

/// Row `PF6337`: a torus's net closes both ways, and a rail beside a rim that meets either of
/// its two seams runs on across that one. The ring cut by one leaning wall, its rim round the
/// tube blended: the rim meets the seam along the ring's outer equator, and, with the ring's
/// start turned 2 degrees to either side, the seam round the tube may cross it too, aslant.
///
/// A round takes the same wherever the ring starts, on nets and on the torus, and a chamfer takes
/// the integral's 0.3130361. The start at -2 degrees cuts the rim in two; at 0 and 2 it is one
/// closed edge. The round on nets at -2 is the test after this one's (row `PF8771`).
#[test]
fn a_rim_meets_either_seam_of_a_net_closed_both_ways() {
    // rails good to the zone along one rim, as `at_option_f`
    let tol = |s: f64| 2.0 * PI * 10.0 * s * 1e-5 / fmath::cos(10.0_f64.to_radians());
    let mut rounds = Vec::new();
    for start in [0.0_f64, 2.0, -2.0] {
        for up in [true, false] {
            let what = format!("start {start}, axis up {up}");
            let bodies = one_wall(start, up);
            let chamfer = [0, 1].map(|k| {
                let size = Size::Chamfer(Chamfer::Equal(mm(0.1)));
                let out = rim_blend(&what, &bodies[k], (size, Section::Chord));
                sound(&what, &out);
                vol(&bodies[k]) - vol(&out)
            });
            assert!(
                chamfer.iter().all(|x| (x - 0.313_036_1).abs() < tol(0.1)),
                "{what}: {chamfer:?}"
            );
            for (nets, body) in [false, true].into_iter().zip(&bodies) {
                if nets && start < 0.0 {
                    continue;
                }
                let what = format!("{what}, nets {nets}");
                let out = rim_blend(&what, body, (Size::Radius(mm(0.3)), Section::Circle));
                sound(&what, &out);
                rounds.push(vol(body) - vol(&out));
            }
        }
    }
    let first = rounds[0];
    assert!(
        rounds.iter().all(|x| (x - first).abs() < tol(0.3)),
        "rounds {rounds:?}"
    );
    // the corner between two tangents of a ball in a square edge, the rim 63.356 long: the
    // wedge is within 10 degrees of square and the tube 10 thick, so it is right to a tenth
    let square = (1.0 - PI / 4.0) * 0.09 * 63.356;
    assert!((first - square).abs() < 0.1 * square, "{first} {square}");
}

/// The round left out above: on nets, where the ring's start cuts the rim, it takes what it takes
/// on the torus, and what an integral taken outside the kernel gives (the ball's section, square
/// to its centre's path, carried along that path). The full check leaves the ring beside the round
/// undecided (row `PF8270`).
#[test]
fn a_round_runs_on_past_the_start_of_the_ring_s_net() {
    for (r, truth) in [
        (0.1, 0.143_021_652),
        (0.3, 1.278_860_087),
        (0.6, 5.066_616_646),
    ] {
        let tol = 2.0 * PI * 10.0 * r * 1e-5 / fmath::cos(10.0_f64.to_radians());
        for up in [true, false] {
            let what = format!("start -2, axis up {up}, r {r}");
            let ask = || (Size::Radius(mm(r)), Section::Circle);
            let [torus, net] = one_wall(-2.0, up);
            let on_torus = vol(&torus) - vol(&rim_blend(&what, &torus, ask()));
            let out = rim_blend(&what, &net, ask());
            sound_but_ring_on_round(&what, &out);
            let got = vol(&net) - vol(&out);
            assert!((got - truth).abs() < tol, "{what}: {got}, truth {truth}");
            assert!(
                (got - on_torus).abs() < tol,
                "{what}: {got}, the torus {on_torus}"
            );
        }
    }
}

/// The torus cut by one leaning wall, and the same on nets, the ring's start `start` degrees from
/// the wall's rim, or at the ring's far side for 0.
fn one_wall(start: f64, up: bool) -> [Brep; 2] {
    let (sn, c) = fmath::sin_cos(start.to_radians());
    let host = with_cx(|cx| {
        let z = if up { 1.0 } else { -1.0 };
        let x = if start == 0.0 {
            [0.0, -1.0, 0.0]
        } else {
            [sn, c, 0.0]
        };
        let f = frame([0.0, -35.0, 0.0], [0.0, 0.0, z], x);
        scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body
    });
    let air = wall_block(1.0, 8.0, 10.0, 100.0);
    let cut = boolean_under(&host, &air, BooleanOp::Subtract, Proofs::Sample);
    // cut as nets: the converter keeps a face whose trim runs past one turn, as the cut ring's
    // does about its tube
    [cut, subtract_nets(&on_nets(&host), &on_nets(&air))]
}

/// `body` of [`one_wall`] with its rim blended under Sample.
fn rim_blend(what: &str, body: &Brep, ask: (Size, Section)) -> Brep {
    let rim = on_wall(body, 1.0, 10.0, 8.0);
    blend_nets(body, &rim, ask, (false, Proofs::Sample))
        .unwrap_or_else(|e| panic!("{what}: {rim:?} {e}"))
}

/// The torus faces of `body` cut along the circles round the tube at `degs`, the ring's angle from
/// the x axis (the slit is at 90): each a plane through the ring's axis, so two circles.
fn ring_cut(body: &Brep, degs: &[f64]) -> Brep {
    degs.iter().fold(body.clone(), |body, deg| {
        let (sn, c) = fmath::sin_cos(deg.to_radians());
        let frame = frame([0.0, -35.0, 0.0], [-sn, c, 0.0], [c, sn, 0.0]);
        cut_by(&body, &ring_faces(&body), frame)
    })
}

/// The faces of `body` on the torus.
fn ring_faces(body: &Brep) -> Vec<FaceId> {
    (body.faces())
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// `faces` of `body` cut by the plane of `frame`.
fn cut_by(body: &Brep, faces: &[FaceId], frame: scx_num::frame::Frame) -> Brep {
    let plane = Surface::Plane(scx_surface::Plane::new(frame));
    let tool = scx_boolean::Tool::Surface(&plane);
    with_cx(|cx| scx_boolean::split_faces(body, faces, &[tool], cx))
        .unwrap()
        .body
}

/// The slit torus on nets with its ring's face cut before the chamfer (row `PF9081`), so that no
/// net of it closes along the ring: the chamfer is the uncut ring's, whichever way it is cut. The
/// general blend built these 0.002 to 0.5 out, clean in the full check.
fn chamfered_in_pieces((tilt, s): (f64, f64), degs: &[f64], proofs: Proofs, want: f64) {
    let what = format!("tilt {tilt} s {s} cut at {degs:?} {proofs:?}");
    let body = ring_cut(&grooved_turned(true, 6.15, 5.0, tilt, proofs), degs);
    let edges = rims(&body);
    let nets = on_nets(&body);
    let (out, _) =
        chamfer_under(&nets, &edges, s, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    at_option_f(&what, &out, 5.0, s, want);
    // each piece of the ring is still on its own net
    for f in body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
    {
        // (which may now say that it repeats round the tube)
        let own = nets.face(f.id()).unwrap().surface();
        let Surface::Nurbs(n) = own else {
            panic!("{what}: a net")
        };
        let round = Surface::Nurbs(Arc::clone(n).with_smooth_periods());
        let on = |g: scx_brep::Face<'_>| *g.surface() == *own || *g.surface() == round;
        let nets = || -> Vec<_> {
            let ring = |g: &scx_brep::Face<'_>| matches!(g.surface(), Surface::Nurbs(_));
            out.faces()
                .filter(ring)
                .map(|g| (g.id(), g.uv_box()))
                .collect()
        };
        assert!(out.faces().any(on), "{what}: {:?} {:?}", f.id(), nets());
    }
}

/// The untilted slit's option F at 1.42 from the uncut torus, which `chamfer_wrap/wrap_truth.py`
/// has at 1.2 and 1.5; the turned slits' are the uncut torus's own volumes, within 3.5e-5 of
/// `chamfer_wrap/union_truth.py` at 1.42.
#[test]
fn a_ring_in_pieces_of_one_net_is_chamfered_as_the_uncut_ring() {
    // (at tilt 2 and 1.42 the volume is the uncut ring's too, but the full check leaves one bevel
    // against its piece of the ring undecided)
    chamfered_in_pieces((2.0, 1.2), &[0.0], Proofs::Sample, 69036.954284);
    chamfered_in_pieces((15.0, 1.42), &[0.0], Proofs::Prove, 69018.498569);
    // the size at which the bevel past its wall's rim was still under the case's allowance
    chamfered_in_pieces((15.0, 0.6), &[0.0, 40.0], Proofs::Sample, 69066.986028);
}

/// A cut of the ring that runs into the slit: the chamfer is the uncut ring's, and the cut is there
/// again in what is left of the ring.
#[test]
fn a_ring_cut_through_its_slit_is_chamfered_as_the_uncut_ring() {
    for (deg, (tilt, s), proofs, want) in [
        (88.0, (15.0, 1.42), Proofs::Sample, 69018.498569),
        (90.0, (2.0, 1.42), Proofs::Prove, 69018.249034),
    ] {
        let what = format!("tilt {tilt} s {s} cut at {deg} {proofs:?}");
        let body = ring_cut(&grooved_turned(true, 6.15, 5.0, tilt, proofs), &[deg]);
        let ((out, _), changes) = chamfer_traced(&body, &rims(&body), s, proofs)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        at_option_f(&what, &out, 5.0, s, want);
        cuts_come_of_the_cuts(&what, &body, &out, &changes);
        // the cut is there again: no face of the ring has points on both sides of it
        let (sn, c) = fmath::sin_cos(deg.to_radians());
        let off = |p: Point3| (p.y + 35.0) * c - p.x * sn;
        let torus = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Torus(_));
        for f in out.faces().filter(torus) {
            let along = |e: scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=16)
                    .map(|i| off(curve.point(interval.evaluate(f64::from(i) / 16.0))))
                    .collect(),
                EdgeShape::Collapsed => Vec::new(),
            };
            let sides = f.uses().flat_map(|u| along(u.edge()));
            let sides: Vec<f64> = sides.filter(|d| d.abs() > 1e-4).collect();
            let one = sides.iter().all(|d| *d > 0.0) || sides.iter().all(|d| *d < 0.0);
            assert!(one, "{what}: {:?} lies across the cut", f.id());
        }
    }
}

/// The edges of `body` between two of its torus faces.
fn cuts_of(body: &Brep) -> Vec<EdgeId> {
    let ring = ring_faces(body);
    let between = |e: &scx_brep::Edge<'_>| {
        let on: Vec<FaceId> = e.fins().map(|x| x.face).collect();
        matches!(on.as_slice(), [a, b] if a != b && ring.contains(a) && ring.contains(b))
    };
    body.edges()
        .filter(between)
        .map(scx_brep::Edge::id)
        .collect()
}

/// Every cut of the ring in `out` is, or comes of, each cut of `body` that it lies along, and every
/// place of a cut of `body` is on one there, or in what the bevels took: they run on round the tube
/// past the closing size, over a whole stretch of a cut beside the slit.
fn cuts_come_of_the_cuts(what: &str, body: &Brep, out: &Brep, c: &Changes) {
    for e in cuts_of(out) {
        let EdgeShape::Curve { curve, interval } = out.edge(e).unwrap().shape() else {
            panic!("{what}: {e:?}")
        };
        for old in cuts_of(body) {
            // (one that runs over two old cuts comes of both; one they only end at, of neither)
            let along = (1..64)
                .map(|k| curve.point(interval.evaluate(f64::from(k) / 64.0)))
                .filter(|p| from_edge(body, old, *p) < 1e-6);
            if along.count() < 2 {
                continue;
            }
            let named = (c.edges.origins(e)).is_some_and(|o| o.contains(Origin::Edge(old)));
            let took =
                (c.edges.merged.iter()).any(|m| m.survivor == e && m.absorbed.contains(&old));
            assert!(e == old || named || took, "{what}: {e:?} lies on {old:?}");
        }
    }
    let there = cuts_of(out);
    for old in cuts_of(body) {
        let EdgeShape::Curve { curve, interval } = body.edge(old).unwrap().shape() else {
            panic!("{what}: {old:?}")
        };
        for k in 0..=32 {
            let p = curve.point(interval.evaluate(f64::from(k) / 32.0));
            let class = scx_bodyq::classify_point(out, p, &mut Budget::unlimited(), &Stop::new());
            assert!(
                matches!(class.unwrap(), scx_bodyq::PointClass::In(r) if r == scx_brep::RegionId::OUTSIDE)
                    || there.iter().any(|&e| from_edge(out, e, p) < 1e-6),
                "{what}: {old:?} is not there at {p:?}"
            );
        }
    }
}

/// A cut through the slit that is stored as a spline: which stretch of it a new edge lies along is
/// told on a circle alone, so it is refused by name and not made again without its source.
#[test]
fn a_ring_cut_through_its_slit_on_a_spline_is_refused_by_name() {
    let body = ring_cut(
        &grooved_turned(true, 6.15, 5.0, 15.0, Proofs::Sample),
        &[88.0],
    );
    let doc = Document::with_resolution(body.resolution());
    let mut draft = body.edit();
    for e in cuts_of(&body) {
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            panic!("{e:?}")
        };
        let spline = curve.nurbs_over(*interval).unwrap();
        let over = spline.domain();
        draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(spline)),
            interval: over,
        };
    }
    for f in ring_faces(&body) {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        draft
            .write_pcurves_fitting(f, &doc, Proofs::Sample, budget, stop)
            .unwrap();
    }
    let (body, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
    sound("a spline cut", &body);
    let refused = chamfer_under(&body, &rims(&body), 1.42, Proofs::Sample).unwrap_err();
    assert!(
        matches!(
            &refused,
            InsertError::GrooveTip {
                cause: GrooveTipError::Seam,
                ..
            }
        ),
        "{refused:?}"
    );
}

/// A ring on nets cut round its tube and along the ring as well, all of it or only one of its two
/// halves: some of its faces close one way and some neither way, and those beside the slit may be
/// either. It is refused by name from whichever pick.
#[test]
fn a_ring_cut_both_ways_is_refused_from_any_pick() {
    let halves = ring_cut(
        &grooved_turned(true, 6.15, 5.0, 15.0, Proofs::Sample),
        &[0.0],
    );
    let beside: Vec<FaceId> = (rims(&halves).iter())
        .flat_map(|&e| faces_beside(&halves, e))
        .collect();
    let (near, far): (Vec<FaceId>, Vec<FaceId>) =
        (ring_faces(&halves).into_iter()).partition(|f| beside.contains(f));
    assert!(!near.is_empty() && !far.is_empty());
    for cut in [ring_faces(&halves), near, far] {
        let level = frame([0.0, -35.0, -3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let body = cut_by(&halves, &cut, level);
        let (nets, mut edges) = (on_nets(&body), rims(&body));
        for _ in 0..2 {
            let refused = chamfer_under(&nets, &edges, 0.6, Proofs::Sample).unwrap_err();
            let InsertError::GrooveTip { cause, .. } = &refused else {
                panic!("{cut:?} {edges:?}: {refused:?}")
            };
            assert!(
                matches!(cause, GrooveTipError::RingParted),
                "{cut:?} {edges:?}: {cause:?}"
            );
            edges.reverse();
        }
    }
}

/// A ball on nets, cut in two faces, with the groove and two bores: its Euler number is a grooved
/// ring's, and it is not refused as one.
#[test]
fn a_grooved_ball_with_two_bores_is_not_taken_for_a_ring() {
    let ball = with_cx(|cx| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sphere(&f, mm(10.0), cx).unwrap().body
    });
    let air = [1.0, -1.0].map(|side| wall_block(side, 6.15, 5.0, 30.0));
    let wedge = boolean_under(&air[0], &air[1], BooleanOp::Intersect, Proofs::Sample);
    let mut body = boolean_under(&ball, &wedge, BooleanOp::Subtract, Proofs::Sample);
    for x in [4.0, -4.0] {
        let f = frame([x, 0.0, -6.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let bore = with_cx(|cx| scx_make::cylinder(&f, mm(1.5), mm(20.0), cx).unwrap().body);
        body = boolean_under(&body, &bore, BooleanOp::Subtract, Proofs::Sample);
    }
    let round = |body: &Brep| -> Vec<FaceId> {
        (body.faces())
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let level = frame([0.0, 0.0, -3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = cut_by(&body, &round(&body), level);
    let round = round(&body);
    assert_eq!(round.len(), 2);
    let edges: Vec<EdgeId> = (rims(&body).into_iter())
        .filter(|&e| faces_beside(&body, e).iter().any(|f| round.contains(f)))
        .collect();
    assert!(!edges.is_empty());
    let made = chamfer_under(&on_nets(&body), &edges, 0.6, Proofs::Sample);
    let ring = matches!(
        &made,
        Err(InsertError::GrooveTip {
            cause: GrooveTipError::RingParted,
            ..
        })
    );
    assert!(!ring, "{:?}", made.err());
}

/// A ring in two pieces whose nets are not shown to be one, a knot more across on the one, is
/// refused by name at every size: the blend's own chamfer is up to 0.5 mm3 off there, and says
/// nothing of it.
#[test]
fn a_ring_in_pieces_not_shown_to_be_one_net_is_refused_by_name() {
    let body = ring_cut(
        &grooved_turned(true, 6.15, 5.0, 15.0, Proofs::Sample),
        &[0.0],
    );
    let edges = rims(&body);
    let nets = on_nets(&body);
    let ring = faces_beside(&nets, edges[0])
        .into_iter()
        .find(|&f| matches!(body.face(f).unwrap().surface(), Surface::Torus(_)))
        .unwrap();
    let Surface::Nurbs(net) = nets.face(ring).unwrap().surface() else {
        panic!("a net")
    };
    let more = net.insert_knot(ParamAxis::V, 0.3, 1).unwrap();
    let mut draft = nets.edit();
    draft
        .edit_face(ring, |f| f.surface = Surface::Nurbs(Arc::new(more)))
        .unwrap();
    let doc = Document::with_resolution(nets.resolution());
    let (nets, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
    for s in [0.3, 0.6, 1.42] {
        let refused = chamfer_under(&nets, &edges, s, Proofs::Sample).unwrap_err();
        let InsertError::GrooveTip { cause, .. } = &refused else {
            panic!("s {s}: {refused:?}")
        };
        assert!(
            matches!(cause, GrooveTipError::RingParted),
            "s {s}: {cause:?}"
        );
    }
}

/// The faces across `e`.
fn faces_beside(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e).unwrap().fins().map(|x| x.face).collect()
}
