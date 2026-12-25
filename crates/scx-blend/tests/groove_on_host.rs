// Written for solidcorex. Apache-2.0.
//! Both rims of a V-groove slit across a torus's tube chamfered (the rod's case below joins it
//! with row PF1992; rows
//! PF6268, PF6270, PF6109; the case lab's `groove_tip_in_sphere` with `host cylinder` and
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

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, Origin};
use scx_curve::{Closest, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, ParamAxis};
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
    let host = with_cx(|cx| {
        if torus {
            let f = frame([x0, -35.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
            scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body
        } else {
            let f = frame([x0 - 40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            scx_make::cylinder(&f, mm(10.0), mm(80.0), cx).unwrap().body
        }
    });
    let (sn, c) = fmath::sin_cos(half.to_radians());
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

/// The groove's rim edges: those between the host's face and a wall.
fn rims(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let kinds: Vec<bool> = e
                .fins()
                .map(|fi| matches!(body.face(fi.face).unwrap().surface(), Surface::Plane(_)))
                .collect();
            kinds.contains(&true) && kinds.contains(&false)
        })
        .filter(|e| {
            // not the rod's end discs (x = +-40)
            let b = e.bounding_box().unwrap();
            b.max_length() < 60.0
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
    blend(body, &[ask], &mut cx).map(|b| (b.done.body, b.done.report.warnings))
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
    // each rail lies within the zone (1e-5) of its exact curve, which moves a section of
    // legs s by at most s * 1e-5 of area, along two rims each no longer than the host's
    // section, 2 pi R / cos(half); the torus's truth is good to 1e-5 besides
    let tol = 4.0 * PI * 10.0 * s * 1e-5 / fmath::cos(half.to_radians()) + 1e-5;
    let got = vol(out);
    assert!(
        (got - want).abs() < tol,
        "{what}: {got}, option F {want} (within {tol})"
    );
}

/// At s 1.2 and 1.5 Sample is asserted here and Prove in
/// [`a_slit_torus_is_chamfered_at_option_f_under_prove`] (row `PF6332`).
///
/// The rod's truths (25105.411001 at s 0.3, 25082.417393 at 1.2, 25055.554355 at 1.5) are held by
/// the lab points `cyl_*` of `groove_tip_in_sphere`: the rod is the blend's (row `PF1992`).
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
/// One pair is left open at the first (a debt, row `PF8080`): under Sample the held net turns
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
/// or left open, but for one pair on the slits of `open` (a debt, row `PF8080`):
/// open where the check proves, and clean where it samples.
fn a_turned_slit(cut: Proofs, proofs: Proofs, open: &[(f64, f64)]) {
    let mut failed = Vec::new();
    for (tilt, s, want) in TURNED {
        let what = format!("tilt {tilt} s {s} {proofs:?}, cut under {cut:?}");
        let body = grooved_turned(true, 6.15, 5.0, tilt, cut);
        let out = match chamfer_under(&body, &rims(&body), s, proofs) {
            Ok((out, _)) => out,
            Err(e) => {
                failed.push(format!("{what}: {e:?}"));
                continue;
            }
        };
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        // where one is left open it is the two bevels' own crossing, not followed to its end
        let bevel = |f| matches!(out.face(f).unwrap().surface(), Surface::Procedural(_));
        let known = |u: &scx_check::Undecided| match u {
            scx_check::Undecided::SsiRefused { a, b, cause } => {
                bevel(*a) && bevel(*b) && matches!(cause, SsiError::Stalled { .. })
            }
            _ => false,
        };
        let told = match report.undecided.as_slice() {
            [] => true,
            [one] => open.contains(&(tilt, s)) && known(one),
            _ => false,
        };
        if open.contains(&(tilt, s)) {
            let (doc, stop) = (Document::default(), Stop::new());
            let (settings, mut scratch) =
                (Settings::new().with_proofs(Proofs::Sample), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let sampled = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
            if !sampled.is_clean() {
                failed.push(format!("{what}, sampled: {sampled:?}"));
            }
        }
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
    a_turned_slit(
        Proofs::Sample,
        Proofs::Sample,
        &[(2.0, 1.41), (2.0, 1.4125)],
    );
}

#[test]
fn a_turned_slit_s_chamfers_cut_the_torus_s_seam_proved() {
    a_turned_slit(Proofs::Prove, Proofs::Prove, &[]);
}

/// The slit cut under the other mode, whose rims then stand elsewhere within the tolerance.
#[test]
fn a_turned_slit_cut_under_prove_is_chamfered_under_sample() {
    a_turned_slit(Proofs::Prove, Proofs::Sample, &[(2.0, 1.41), (2.0, 1.4125)]);
}

/// [`a_turned_slit_cut_under_prove_is_chamfered_under_sample`], the modes the other way round.
#[test]
fn a_turned_slit_cut_under_sample_is_chamfered_under_prove() {
    a_turned_slit(Proofs::Sample, Proofs::Prove, &[(15.0, 1.41)]);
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
#[ignore = "PF6337: option F is asked of analytic hosts and walls only; the images are refused (blend_mitre)"]
fn a_slit_torus_s_nurbs_twin_is_chamfered_as_the_torus_past_the_closing_size() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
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
}
