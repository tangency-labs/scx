// Written for solidcorex. Apache-2.0.
//! Both rims of a V-groove slit across a torus's tube chamfered (the rod's case below joins it
//! with row PF1992; rows
//! PF6268, PF6270, PF6109; the case lab's `groove_tip_in_sphere` with `host cylinder` and
//! `host torus`): the two walls' rims close in a tip at each end of the root, where the groove
//! is narrower than the chamfer. Option F (ruling D95): each wall's chamfer is its rim's whole
//! chamfer on the host cut by that wall alone, kept on its own side of the walls' bisector
//! (`groove_tip::host`). Below `s*` the two meet on the bisector; past it (1.5 here) each
//! runs on round the host and closes on itself.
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

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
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
    let wall = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        with_cx(|cx| {
            scx_make::block(&frame(o, z, x), [mm(40.0), mm(30.0), mm(40.0)], cx)
                .unwrap()
                .body
        })
    };
    let wa = wall(
        [x0 - 40.0 * c, -15.0, z_a + 40.0 * sn],
        [sn, 0.0, c],
        [c, 0.0, -sn],
    );
    let wb = wall([x0, -15.0, z_a], [-sn, 0.0, c], [c, 0.0, sn]);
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
/// The rod's truths (25105.411001 at s 0.3, 25082.417393 at 1.2, 25055.554355 at 1.5) join
/// with row `PF1992`: its whole rim's chamfer keeps one offset until then, and the rod stays
/// the blend's.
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
                let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                    panic!("{what}: collapsed");
                };
                let points: Vec<_> = (0..=2048)
                    .map(|i| {
                        curve.point(interval.min() + interval.length() * f64::from(i) / 2048.0)
                    })
                    .collect();
                assert!(points.iter().all(|p| p.x * side > 0.0), "{what}");
                let p = scx_num::vector3d::Point3::new(at[0], at[1], at[2]);
                // no point of the edge is more than half a step (under 0.03) from a sample
                assert!(
                    points.iter().any(|q| (*q - p).length() < 0.03),
                    "{what}: {at:?}"
                );
            }
        }
    }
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
