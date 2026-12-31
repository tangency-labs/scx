// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius 0.49) that starts on `a`'s axis at the origin and leans from `x` towards `z`
//! (the case lab's `two_cylinders`, row `PF6104`). Between leans 30.5 and 30.7 the joint stays
//! on `a`'s wall, short of `a`'s end disc at `x = 3`, but the round of 0.1 along it reaches
//! past: its rail on `a`'s wall runs over the disc's rim (to `x` 3.030 and 3.008) while its
//! rail on `b` stays short of the disc's plane (to `x` 2.979 and 2.957). The round runs on
//! past the rim on `a`'s wall continued and is cut by the disc's plane, the disc growing by
//! the round's section there (the crease trim, as for every round past its face's edge).
//!
//! Below lean 29.87 the rail on `b` passes the disc's plane too, and so does the whole rib at
//! the round's seam (the reported 29, and 28; the joint itself reaches the disc near 27.4;
//! between 29.87 and 30.31236 see the last test): the crease on the disc is two
//! arcs, each from the rail on `a` to the rail on `b`, the round's part past the plane goes
//! whole (its seam and rib with it), and the plane cuts `b`'s wall along its ellipse between
//! the arcs' ends, the disc growing by the round's section there. The same truth applies
//! (the field's flux through the plane is zero).
//!
//! Truth, derived apart from both kernels: the union's volume is `6 pi` plus `b` outside `a`
//! (a double Gauss integral over `b`'s disc of how far each line along `b` runs past `a`'s
//! wall), 20.404204099131 and 20.403933062297, scx's union within 2e-12; the round adds the
//! air it fills on `x <= 3`, by the divergence theorem with the field `(x - 3, 0, 0)` (zero
//! flux through `a`'s wall and the disc's plane) over `b`'s strip under the round and the
//! ball's sweep, the spine in closed form from the two offset cylinders: 0.016321584758 and
//! 0.016186638657 (converged to 1e-14; the same sum gives the pin's lean 90 round, 0.003956060,
//! to 6e-11). Under Prove and Defer the round is built on its certified net (the crease
//! ring route, `crease_ring`, whose loops the net's crossings choose), and lands 3.6e-12 from the truth; the bound, 1e-9, is the
//! truth's own (1e-12 relative mass accuracy, the quadrature to 1e-14) with room for the net's
//! certified gap. Under Sample the round is traced by the pin's samples
//! (row `PF7140`) and its net is the pin's sampled fit on that trace (row `PF3782`), a decision
//! (`Owed::SampledTrace`): the volume is held to an estimate ([`SAMPLED`]), and the records that
//! rest on it say so ([`marks`]). The pin refuses both (`TooLarge`, docs/12 `round-past-rod-end-refused`).
//!
//! The joint's vertex, where the round's net starts and ends, lies on the top of `b`'s
//! foot, nearest the disc: the crease on the disc's plane crosses the round's seam there, and
//! `b`'s seam runs through the start of the round's rail on `b`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, Chamfer, InsertError, Overflow, PlanError, RollWhy, Size, TraceError, blend,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind, decided, deferred,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Finding, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const RB: f64 = 0.49;

/// The bound on volume (mm^3): module docs.
const BOUND: f64 = 1e-9;

/// The regression threshold on volume (mm^3) on a sampled net: an estimate, not a bound. The
/// fit's samples are held to the approximation tolerance, 5e-6 mm, and the round's area is
/// about the joint's length (at most the ellipse `b` leaves on a plane square to `z` at lean
/// 27.35, a closed curve no longer than `2 pi 0.49 / sin 27.35` = 6.71) by the ball's half turn
/// (`0.1 pi`): 2.11 mm^2. It leaves out the sweep's Jacobian, the trims' own shift and what
/// lies between the samples. The largest difference from Prove's volume measured over the
/// case lab's 265 points is 2.9e-7.
const SAMPLED: f64 = 5e-6 * 2.11;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    charged(proofs, f).0
}

/// What `f` gives under `proofs`, and the work it charged.
fn charged<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let out = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    (out, scratch.charged())
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

/// `b`'s axis direction at `lean` degrees.
fn dir(lean: f64) -> Vec3 {
    let t = lean.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, the frames as the case lab gives them.
fn joined(lean: f64) -> Brep {
    joined_spun(lean, 0.0)
}

/// The same with `b` turned `spin` degrees about its own axis, so its seam stands elsewhere.
fn joined_spun(lean: f64, spin: f64) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let across = Vec3::new(1.0, 0.0, 0.0) - dir(lean) * dir(lean).x;
    let (sin, cos) = fmath::sin_cos(spin.to_radians());
    let side = across * (cos / across.length()) + Vec3::new(0.0, sin, 0.0);
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), dir(lean), side).unwrap();
    let lb = RA / fmath::sin(lean.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(RB), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edges whose middle lies on `a`'s wall and on `b`'s.
fn joint(body: &Brep, lean: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                let v = Vec3::new(q.x, q.y, q.z);
                let off = v - dir(lean) * v.dot(dir(lean));
                (fmath::hypot(q.y, q.z) - RA).abs() <= 1e-7 && (off.length() - RB).abs() <= 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The three modes. Defer takes Prove's arm here, as the net decides the round's loops.
const MODES: [Proofs; 3] = [Proofs::Prove, Proofs::Defer, Proofs::Sample];

/// The basis of what rests on the round's sampled trace (its net is fitted on it).
const DECIDED: Basis = Basis::Decided {
    owed: Owed::SampledTrace,
};

/// Whether `basis` is the sampled round's own mark: a decision that owes the sampled trace,
/// and besides it at most the rails' exits read by samples ([`Owed::ExitSamples`], row
/// PF4301), nothing merely sampled or deferred.
fn decided_by_the_trace(basis: Basis) -> bool {
    let debts = basis.debts();
    debts.decided().any(|o| o == Owed::SampledTrace)
        && debts
            .decided()
            .all(|o| matches!(o, Owed::SampledTrace | Owed::ExitSamples))
        && debts.sampled().next().is_none()
        && debts.deferred().next().is_none()
}

/// What is wrong with the marks of `got`, the round built under `proofs`; empty where they are
/// right. In every mode nothing is deferred, and each crease (an edge with a use on the round
/// and one on a plane) has a record on its edge, and none on its use on the plane but a
/// certified one. Under Prove and Defer nothing is decided: no edge, body note or warning.
/// Under Sample the creases' edges and their uses on the round are
/// [`decided_by_the_trace`], the use's
/// figure positive, as is every vertex of the round's loop, its figure above rounding, and the
/// body's notes and the report say so. Steps after the round (the
/// band's checks) note decisions of their own on the body, which are theirs to test.
fn marks(got: &Brep, warnings: &[Warning], proofs: Proofs) -> Vec<String> {
    let sampled = proofs == Proofs::Sample;
    let mut wrong = Vec::new();
    if !deferred(got).is_empty() {
        wrong.push(format!("deferred {:?}", deferred(got)));
    }
    let on = decided(got);
    let warned = |owed: Option<Owed>| {
        warnings.iter().any(|w| match w.kind {
            WarningKind::Decided { owed: o } => owed.is_none_or(|x| x == o),
            _ => false,
        })
    };
    let said = if sampled {
        on.iter().any(|(_, o)| *o == Owed::SampledTrace)
            && got.noted().contains(&DECIDED)
            && warned(Some(Owed::SampledTrace))
    } else {
        on.is_empty() && !got.noted().contains(&DECIDED) && !warned(None)
    };
    if !said {
        wrong.push(format!(
            "decided {on:?}, noted {:?}, warned {warnings:?}",
            got.noted()
        ));
    }
    let mut creases = 0;
    for e in got.edges() {
        let of = |plane: bool| {
            e.uses().find(|u| match u.face().surface() {
                Surface::Plane(_) => plane,
                Surface::Procedural(_) => !plane,
                _ => false,
            })
        };
        let (Some(round), Some(cut)) = (of(false), of(true)) else {
            continue;
        };
        creases += 1;
        let edge = e.accuracy().map(|r| r.basis);
        let (round, cut) = (round.bound(), cut.bound());
        let edge_right = match edge {
            Some(b) if sampled => decided_by_the_trace(b),
            Some(b) => matches!(b, Basis::Certified(_)),
            None => false,
        };
        let round_right = match round {
            Some(r) if sampled => decided_by_the_trace(r.basis) && r.acc.length().mm() > 0.0,
            Some(r) => matches!(r.basis, Basis::Certified(_)),
            None => !sampled,
        };
        let cut_right = cut.is_none_or(|r| matches!(r.basis, Basis::Certified(_)));
        if !(edge_right && round_right && cut_right) {
            wrong.push(format!(
                "crease {:?}: edge {edge:?}, on the round {round:?}, on the plane {cut:?}",
                e.id()
            ));
        }
    }
    if creases == 0 {
        wrong.push("no crease".to_owned());
    }
    let round = got
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
    for v in round
        .flat_map(|f| {
            f.loops()
                .flat_map(|l| l.uses().collect::<Vec<_>>())
                .collect::<Vec<_>>()
        })
        .flat_map(|u| u.edge().ends())
    {
        let rec = got.vertex(v).and_then(|v| v.accuracy().copied());
        let basis = rec.as_ref().map(|r| r.basis);
        // a figure of rounding's size would say the place is exact
        let figure = rec.is_some_and(|r| r.acc.length().mm() > 1e-12);
        if basis.is_some_and(decided_by_the_trace) != sampled || (sampled && !figure) {
            wrong.push(format!("vertex {v:?}: {basis:?}, a figure {figure}"));
        }
    }
    wrong
}

/// Every edge's shape and record, for two bodies to be compared whole.
fn written(b: &Brep) -> Vec<String> {
    b.edges()
        .map(|e| format!("{:?} {:?} {:?}", e.id(), e.shape(), e.accuracy()))
        .collect()
}

/// Builds the round of 0.1 on each `(lean, union, adds, more)` in the three modes: Full clean,
/// a solid, `more` faces more than the union, the union and the round's volume within
/// [`BOUND`] ([`SAMPLED`] in Sample) of the derived truths, the records marked as [`marks`]
/// says, Defer's body Prove's, nothing removed (no record on the body, no warning of it).
/// Each failure, one line per case and mode.
fn rounds(cases: &[(f64, f64, f64, usize)]) -> Vec<String> {
    let mut failed = Vec::new();
    for &(lean, union, adds, more) in cases {
        let body = joined(lean);
        assert!((vol(&body) - union).abs() <= 1e-9, "lean {lean}: the union");
        let edges = joint(&body, lean);
        assert_eq!(edges.len(), 1, "lean {lean}: one joint edge");
        let mut proved = None;
        for proofs in MODES {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let (got, warnings) = match within(proofs, |cx| blend(&body, &[ask], cx)) {
                Ok(d) => (d.done.body, d.done.report.warnings),
                Err(e) => {
                    failed.push(format!("lean {lean} {proofs:?}: {e:?}"));
                    continue;
                }
            };
            for wrong in marks(&got, &warnings, proofs) {
                failed.push(format!("lean {lean} {proofs:?}: {wrong}"));
            }
            // Defer's body is Prove's, already read below
            match proofs {
                Proofs::Prove => proved = Some(written(&got)),
                Proofs::Defer => {
                    if proved.as_ref() != Some(&written(&got)) {
                        failed.push(format!("lean {lean}: Defer's body is not Prove's"));
                    }
                    continue;
                }
                Proofs::Sample => {}
            }
            let report = within(proofs, |cx| {
                scx_check::check(&got, cx, Scope::Full).unwrap()
            });
            let v = vol(&got);
            let faces = got.faces().count();
            // a positive test, so a NaN volume fails
            let bound = if proofs == Proofs::Sample {
                SAMPLED
            } else {
                BOUND
            };
            let near = (v - (union + adds)).abs() <= bound;
            let warned = warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
            if !report.is_clean()
                || warned
                || !got.removed().is_empty()
                || report.class != Class::Solid
                || !near
                || faces != body.faces().count() + more
            {
                failed.push(format!(
                    "lean {lean} {proofs:?}: {faces} faces, v {v} vs {}, removed {:?}, {report:?}",
                    union + adds,
                    got.removed()
                ));
            }
        }
    }
    failed
}

/// Row `PF6104`: the round of 0.1 whose rail on `a` runs over the end disc's rim builds in
/// Prove and Sample, Full clean, one face more than the union (the round), the disc grown by
/// the round's section, at the derived volume.
#[test]
fn a_leaning_boss_s_round_run_past_the_rod_s_end_is_cut_by_its_end_disc() {
    let failed = rounds(&[
        (30.5, 20.404_204_099_131, 0.016_321_584_758, 1),
        (30.7, 20.403_933_062_297, 0.016_186_638_657, 1),
        // both rails past the disc's plane: the crease from the rod's rail to the boss's
        (29.0, 20.406_363_258_026, 0.013_775_284_950, 1),
        (28.0, 20.407_938_470_474, 0.009_813_242_648, 1),
    ]);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104` topology iii: between leans 29.87 and 30.31236 both rails run past the disc's
/// plane but the rib at the round's seam dips back across it (its lowest `x`, the ball's
/// centre less 0.1, under 3), so the plane cuts the round in two: a crease from the rail on
/// `a` back to it across the seam (the disc grows by the round's section there, as at 30.5)
/// and one from the rail on `b` back to it across the seam, which with the plane's ellipse on
/// `b`'s wall between its ends bounds a planar crescent of its own. Two faces more than the
/// union (the round and the crescent), Prove and Sample, Full clean, at the derived volume
/// (module docs: the same sums).
#[test]
fn a_rib_dipping_back_across_the_disc_s_plane_is_cut_by_it_twice() {
    let failed = rounds(&[
        // near the band's lower edge, 29.87
        (29.9, 20.405_040_288_080, 0.016_461_595_688, 2),
        (30.0, 20.404_898_463_553, 0.016_508_433_155, 2),
        (30.3, 20.404_478_931_955, 0.016_439_026_147, 2),
    ]);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104` topology iii at its lower transition, lean 29.869446 (rb 0.49), where the
/// crease's two arcs from the rail on `a` to the rail on `b` (below it) touch on the rib and
/// reconnect into the two that cross the seam (above it): either side, Prove and Sample, Full
/// clean, at the derived volume (module docs: the same sums), one face more below and two
/// above.
#[test]
fn either_side_of_the_dip_s_lower_transition_builds() {
    let failed = rounds(&[
        (29.869, 20.405_084_457_652, 0.016_432_114_793, 1),
        (29.87, 20.405_083_031_314, 0.016_433_251_702, 2),
    ]);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6383`: just below that transition, at 29.8694463 and 29.86944632, the arcs' knees turn
/// at 2.4e-5 and 1.1e-5 mm, under the check's radius tolerance on the whole arc.
#[test]
fn just_below_the_dip_s_lower_transition_builds() {
    let failed = rounds(&[
        (29.869_446_3, 20.405_083_821_065, 0.016_432_625_049, 1),
        (29.869_446_32, 20.405_083_821_036, 0.016_432_625_072, 1),
    ]);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The round of `joined_spun(lean, spin)`, the walls of `nets` (`a`'s, `b`'s) as nets read as
/// they stand (`Settings::disable_geometry_promotion`) and every flat face too where `flats`, the
/// body moved by `by` first: how many
/// faces it adds and its volume. `Err` says what is wrong with it.
fn round_on_nets(
    (lean, spin): (f64, f64),
    nets: [bool; 2],
    flats: bool,
    by: Option<&Affine>,
    proofs: Proofs,
) -> Result<(usize, f64), String> {
    let exact = joined_spun(lean, spin);
    let picked: Vec<_> = exact
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => ([RA, RB].into_iter().zip(nets))
                .any(|(r, on)| on && (c.radius().mm() - r).abs() < 1e-9),
            Surface::Plane(_) => flats,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    let twin = scx_bodyq::nurbs_twin_of(&exact, &picked).unwrap();
    assert_eq!(twin.rewritten.len(), picked.len());
    let mut body = twin.body;
    let edges = joint(&body, lean);
    let doc = Document::default();
    if let Some(by) = by {
        let mut d = body.edit();
        d.transform(by, &doc).unwrap();
        body = d.finish(&doc).unwrap().0;
    }
    let mut settings = Settings::new().with_proofs(proofs);
    settings.disable_geometry_promotion = true;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    let got = blend(&body, &[ask], &mut cx).map_err(|e| format!("{e:?}"))?;
    let got = got.done.body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
    // two nets' section, or where two nets stop short of each other, may stay unproved, never a
    // finding
    let unproved = report.undecided.iter().all(|u| {
        matches!(
            u,
            scx_check::Undecided::SsiRefused { .. } | scx_check::Undecided::FacesCross { .. }
        )
    });
    if !report.list.is_empty() || !unproved || report.class != Class::Solid {
        return Err(format!("{report:?}"));
    }
    Ok((got.faces().count() - exact.faces().count(), vol(&got)))
}

/// Row `PF6205`: the same rounds on the walls as nets: both walls, the rod's alone and the boss's
/// alone, the flat faces as nets with them or alone, in each of the three ways the disc's plane
/// cuts the round, and on all moved. The solid
/// is the same one, so the faces and the derived volumes are too, to [`SAMPLED`] in every mode:
/// over a net's own seam Prove takes the sampled trace as well (`Owed::TraceAtSeam`).
#[test]
fn on_walls_that_are_nets_the_round_is_cut_by_the_end_disc_too() {
    let mut failed = Vec::new();
    let mut see =
        |(lean, spin): (f64, f64), want: f64, more: usize, (nets, flats), by: Option<&Affine>| {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = round_on_nets((lean, spin), nets, flats, by, proofs);
                // a positive test, so a NaN volume fails
                if !matches!(got, Ok((n, v)) if n == more && (v - want).abs() <= SAMPLED) {
                    failed.push(format!(
                        "lean {lean} spin {spin}, nets {nets:?} {flats} {proofs:?}: {got:?}"
                    ));
                }
            }
        };
    for (lean, want, more) in [
        (30.5, 20.404_204_099_131 + 0.016_321_584_758, 1),
        (30.7, 20.403_933_062_297 + 0.016_186_638_657, 1),
        (29.0, 20.406_363_258_026 + 0.013_775_284_950, 1),
        (28.0, 20.407_938_470_474 + 0.009_813_242_648, 1),
        (30.0, 20.404_898_463_553 + 0.016_508_433_155, 2),
    ] {
        for nets in [[true, true], [true, false], [false, true]] {
            see((lean, 0.0), want, more, (nets, false), None);
        }
        for nets in [[true, true], [false, false]] {
            see((lean, 0.0), want, more, (nets, true), None);
        }
    }
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let turned = Affine::rotation(Point3::ORIGIN, axis, 0.7).unwrap();
    let away = Affine::translation(Vec3::new(4000.0, -3000.0, 2000.0));
    let all = ([true, true], true);
    let (one, two) = (
        20.404_204_099_131 + 0.016_321_584_758,
        20.404_898_463_553 + 0.016_508_433_155,
    );
    see((30.5, 0.0), one, 1, all, Some(&turned));
    see((30.0, 0.0), two, 2, all, Some(&away));
    // the boss's seam beside the rod's end, and elsewhere
    let low = 20.407_938_470_474 + 0.009_813_242_648;
    see((28.0, 5.0), low, 1, all, None);
    see((28.0, 355.0), low, 1, ([false, true], false), None);
    see((30.5, 45.0), one, 1, all, None);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// [`joined`] at `lean`, the disc at `x = 3` on a net of degree 2 up the disc that leaves the disc's
/// plane over the top `h` of the net's height, by `bow` at its end, along `x`.
fn on_a_bowed_disc(lean: f64, h: f64, bow: f64) -> Brep {
    let exact = joined(lean);
    let disc = exact.faces().find(|f| {
        let b = f.bounding_box().unwrap();
        matches!(f.surface(), Surface::Plane(_)) && b.min().x > LA / 2.0 - 1e-3
    });
    let disc = disc.unwrap().id();
    let body = scx_bodyq::nurbs_twin_of(&exact, &[disc]).unwrap().body;
    let net = body.faces().find_map(|f| match f.surface() {
        Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
        _ => None,
    });
    let (id, net) = net.unwrap();
    let d = net.domain();
    let (lo, hi) = (d.min(), d.max());
    let flat = Surface::Nurbs(net);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    // the parameter that runs up the disc, and which end of it is the top
    let up = [
        at(hi.x, lo.y).z - at(lo.x, lo.y).z,
        at(lo.x, hi.y).z - at(lo.x, lo.y).z,
    ];
    let along_u = up[0].abs() > up[1].abs();
    let (run, side, rises) = if along_u {
        ([lo.x, hi.x], [lo.y, hi.y], up[0] > 0.0)
    } else {
        ([lo.y, hi.y], [lo.x, hi.x], up[1] > 0.0)
    };
    let [a, b] = run;
    let k = if rises {
        b - h * (b - a)
    } else {
        a + h * (b - a)
    };
    // the control points of the plane itself, but for the last at the top
    let rows = [a, 0.5 * (a + k), 0.5 * (k + b), b];
    let top = if rises { b } else { a };
    let point = |w: f64, s: f64| {
        let p = if along_u { at(w, s) } else { at(s, w) };
        [p.x + if w == top { bow } else { 0.0 }, p.y, p.z]
    };
    let two = KnotVector::new(2, vec![a, a, a, k, b, b, b]).unwrap();
    let one = KnotVector::new(1, vec![side[0], side[0], side[1], side[1]]).unwrap();
    let (u, v, net): (_, _, Vec<Vec<[f64; 3]>>) = if along_u {
        let net = rows.map(|w| side.map(|s| point(w, s)).to_vec());
        (two, one, net.to_vec())
    } else {
        let net = side.map(|s| rows.map(|w| point(w, s)).to_vec());
        (one, two, net.to_vec())
    };
    let net = scx_nurbs_surface::Net::new(net.len(), net[0].len(), net.concat()).unwrap();
    let surface = scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap();
    let mut draft = body.edit();
    draft
        .edit_face(id, |r| r.surface = Surface::Nurbs(Arc::new(surface)))
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// Row `PF6205`: an end disc flat over the disc to within its resolution, whose net bows away from the
/// plane where the round makes it run on, as `4e-6 ((d + 2h) / 2h)^2` at `d` mm past the rim. With a
/// last span of a tenth of its height it strays little there, and the round is cut by it as by the
/// plane. With one of a thousandth it is 0.01 mm off a tenth of a millimetre on and 0.25 mm half a
/// millimetre on: the plane's sides say nothing of the net's there, and the round is refused.
#[test]
fn an_end_disc_that_bows_past_its_rim_is_cut_only_where_its_sides_are_sure() {
    let mut failed = Vec::new();
    for (h, builds) in [(0.1, true), (0.001, false)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (lean, want) = (29.0, 20.406_363_258_026 + 0.013_775_284_950);
            let body = on_a_bowed_disc(lean, h, 4e-6);
            let mut settings = Settings::new().with_proofs(proofs);
            settings.disable_geometry_promotion = true;
            let doc = Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: joint(&body, lean),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let got = blend(&body, &[ask], &mut cx);
            let as_said = match &got {
                Err(InsertError::Unrolled { .. }) => !builds,
                Err(_) => false,
                Ok(b) => {
                    let report = scx_check::check(&b.done.body, &mut cx, Scope::Full).unwrap();
                    let v = vol(&b.done.body);
                    builds && report.list.is_empty() && (v - want).abs() <= SAMPLED
                }
            };
            let got = got
                .map(|b| vol(&b.done.body) - want)
                .map_err(|e| format!("{e:?}"));
            if !as_said {
                failed.push(format!("h {h} {proofs:?}: {got:?}"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The foot on `b` of a ball of radius `r` that rolls on both walls, at the angle `f` round
/// `b`'s axis from its upper side: in closed form, as both walls are cylinders about axes
/// through the origin.
fn foot_on_b(lean: f64, r: f64, f: f64) -> Point3 {
    let (sl, cl) = fmath::sin_cos(lean.to_radians());
    let (sf, cf) = fmath::sin_cos(f);
    let y = (RB + r) * sf;
    let z = ((RA + r) * (RA + r) - y * y).sqrt();
    let t = (z - (RB + r) * cf * cl) / sl;
    Point3::new(t * cl - RB * cf * sl, RB * sf, t * sl + RB * cf * cl)
}

/// Row `PF7140`: where the round's rail on `b` grazes the disc's plane, at the dip, its crossing
/// is the ball's own to the rail's accuracy across the rail. The angle between them magnifies
/// that along the plane, so the place itself is held to no fixed distance: proved the rail is
/// within 1e-9 (a rounding allowance), sampled within the fit's 5e-6.
#[test]
fn a_rail_grazing_the_disc_s_plane_crosses_it_where_the_ball_does() {
    let (lean, r) = (30.3, 0.1);
    let past = |f: f64| foot_on_b(lean, r, f).x - LA / 2.0;
    // the crossing nearest the round's seam, at `pi`: the rail is past the plane beyond it
    let steps = 4000;
    let at = |i: i32| core::f64::consts::PI * (1.0 - f64::from(i) / f64::from(steps));
    let i = (0..steps)
        .find(|&i| past(at(i)) * past(at(i + 1)) < 0.0)
        .expect("the rail crosses the plane");
    let (mut a, mut b) = (at(i), at(i + 1));
    for _ in 0..80 {
        let m = 0.5 * (a + b);
        if past(a) * past(m) <= 0.0 {
            b = m;
        } else {
            a = m;
        }
    }
    let truth = foot_on_b(lean, r, a);
    let along = foot_on_b(lean, r, a + 1e-6) - foot_on_b(lean, r, a - 1e-6);
    let sine = along.x.abs() / along.length();
    let body = joined(lean);
    for proofs in MODES {
        let ask = BlendAsk {
            edges: joint(&body, lean),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = within(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap()
            .done
            .body;
        let off = got
            .vertices()
            .map(|v| {
                let q = v.point();
                (Point3::new(q.x, q.y.abs(), q.z) - truth).length()
            })
            .fold(f64::INFINITY, f64::min);
        let room = if proofs == Proofs::Sample { 5e-6 } else { 1e-9 };
        println!("{proofs:?}: {off:e} along the plane, sine {sine:e}");
        assert!(off * sine <= room, "{proofs:?}: {off:e} at sine {sine:e}");
    }
}

/// Row `PF6104` topology iii near its upper transition, lean 30.312363 (rb 0.49), where the
/// crescent on the plane between the crease from the rail on `b` and `b`'s ellipse closes up:
/// it narrows much faster than its ends close in (its middle 1.5e-5 mm wide at lean 30.3,
/// 5.3e-6 at 30.305, 5.4e-7 at 30.31), so between about 30.3023 and the transition its
/// vertex on the rib and the ellipse's on `b`'s seam are within the check's reach, the zone
/// (1e-5 mm): no face at the resolution, and a located refusal in every mode. Past the
/// transition (30.3124, 30.3125) it builds, one face more than the union.
#[test]
fn a_crescent_narrower_than_the_resolution_is_refused() {
    let mut failed = rounds(&[
        (30.312_4, 20.404_461_780_538, 0.016_432_686_857, 1),
        (30.312_5, 20.404_461_642_281, 0.016_432_635_089, 1),
    ]);
    for lean in [30.302_3, 30.305, 30.31, 30.312, 30.312_36] {
        let body = joined(lean);
        let edges = joint(&body, lean);
        for proofs in MODES {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let got = within(proofs, |cx| blend(&body, &[ask], cx));
            // located: the rail on `a` leaving its wall onto the disc
            let onto = match &got {
                Err(InsertError::Unrolled {
                    overflow,
                    why: RollWhy::NotExact,
                }) => match **overflow {
                    Overflow::Leaves { leave, .. } => body.face(leave.onto()),
                    _ => None,
                },
                _ => None,
            };
            let disc = onto.is_some_and(|f| match f.surface() {
                Surface::Plane(p) => (p.frame().origin().x - LA / 2.0).abs() <= 1e-12,
                _ => false,
            });
            if !disc {
                failed.push(format!(
                    "lean {lean} {proofs:?}: {:?}",
                    got.map(|_| "built")
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The tightest turn of `c` over `over`: its parameter and radius, mm.
fn tightest(c: &NurbsCurve<3>, over: [f64; 2]) -> (f64, f64) {
    let v = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
    let mut best = (f64::NAN, f64::INFINITY);
    let mut within = over;
    // a scan, then two about the least reading
    for _ in 0..3 {
        let step = (within[1] - within[0]) / 4000.0;
        for i in 0..=4000 {
            let t = (within[0] + step * f64::from(i)).clamp(over[0], over[1]);
            let [_, d1, d2] = c.derivs::<3>(t, Approach::Below).unwrap();
            let (d1, d2) = (v(d1), v(d2));
            let r = d1.length() * d1.length() * d1.length() / d1.cross(d2).length();
            if r < best.1 {
                best = (t, r);
            }
        }
        within = [best.0 - 2.0 * step, best.0 + 2.0 * step];
    }
    best
}

/// `body` with edge `id`'s curve replaced by `c`, its record kept.
fn with_curve(body: &Brep, id: EdgeId, c: NurbsCurve<3>) -> Brep {
    let mut draft = body.edit();
    let EdgeShape::Curve { curve, .. } = &mut draft.edge_mut(id).unwrap().shape else {
        panic!("a curve edge");
    };
    *curve = Curve::Nurbs(Arc::new(c));
    let doc = Document::with_resolution(body.resolution());
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A piece of the crease that holds a knee: its edge, curve, tightest parameter and radius
/// there, and its recorded accuracy, mm.
type Knee = (EdgeId, Arc<NurbsCurve<3>>, f64, f64, f64);

/// The round at `lean` built in Prove, and the crease's edges that turn under 1e-4 mm.
fn knees(lean: f64) -> (Brep, Vec<Knee>) {
    let body = joined(lean);
    let ask = BlendAsk {
        edges: joint(&body, lean),
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    let got = within(Proofs::Prove, |cx| blend(&body, &[ask], cx))
        .unwrap()
        .done
        .body;
    let arcs: Vec<Knee> = got
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                interval,
            } = e.shape()
            else {
                return None;
            };
            let rec = e.accuracy()?;
            if !scx_check::reads_knees(&rec.basis) {
                return None;
            }
            let (t, r) = tightest(c, [interval.min(), interval.max()]);
            (r < 1e-4).then(|| (e.id(), Arc::clone(c), t, r, rec.acc.length().mm()))
        })
        .collect();
    (got, arcs)
}

/// Row `PF8847`: at lean 30.7 the round meets `a`'s end disc in two short arcs, whose curvature
/// stays under 2. The intersector's march had a vertex 6.6e-5 short of a knot line of the round
/// and 1.5e-8 off the arc, where the arc bends by 0.35, so the span the line cut there bent by
/// 20.9, and a chamfer of the arc by 0.04 or more had a crease (the largest one is in
/// [`a_chamfer_of_the_rounds_arc_on_the_end_disc_runs_on_along_the_walls`]).
#[test]
fn the_rounds_arcs_on_the_end_disc_bend_as_the_faces_cross() {
    let joined = joined(30.7);
    within(Proofs::Prove, |cx| {
        let round = BlendAsk {
            edges: joint(&joined, 30.7),
            size: Size::Radius(mm(0.1)),
            section: Section::Circle,
        };
        let body = blend(&joined, &[round], cx).unwrap().done.body;
        let mut arcs = 0;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let q = curve.point(interval.mid());
            if !((q.x - 3.0).abs() < 1e-6 && q.z > 0.9 && q.y.abs() < 0.053) {
                continue;
            }
            arcs += 1;
            let Curve::Nurbs(c) = curve else {
                panic!("{:?}: {curve:?}", e.id())
            };
            for &t in c.knots() {
                for side in [Approach::Below, Approach::Above] {
                    let [_, d1, d2] = c.derivs::<3>(t, side).unwrap();
                    let v = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
                    let (d1, d2) = (v(d1), v(d2));
                    let speed = d1.length();
                    let bend = d1.cross(d2).length() / (speed * speed * speed);
                    assert!(bend < 2.0, "{:?} bends by {bend} at {t}", e.id());
                }
            }
        }
        assert_eq!(arcs, 2, "the arc's two halves");
    });
}

/// Row `PF6383`: below the transition each of the crease's two arcs, mirror images across
/// `y = 0`, has its knee inside it. At 29.869 the knee is 3.2e-3 mm, over the check's tolerance
/// on the whole arc, and the arc is one edge. At 29.8694463 and 29.86944632 the knees are under it
/// (a ten-thousandth of the arc's box, 3e-5 mm) and are edges of their own, which pass the
/// check's radius tests as they stand: no reading is excused as the crossing's own knee
/// (`Findings::knees`). A kink pressed into such a piece within half its accuracy fails Full.
#[test]
fn a_crease_s_tight_turn_is_an_edge_of_its_own() {
    let count = |b: &Brep| b.edges().count();
    let (whole, arcs) = knees(29.869);
    assert!(arcs.is_empty(), "29.869: {arcs:?}");
    for lean in [29.869_446_3, 29.869_446_32] {
        let (got, turns) = knees(lean);
        assert_eq!(
            count(&got),
            count(&whole) + 4,
            "{lean}: two cuts on each arc"
        );
        assert_eq!(turns.len(), 2, "{lean}: {turns:?}");
        let y = |k: &Knee| Curve::Nurbs(Arc::clone(&k.1)).point(k.2).y;
        assert!(y(&turns[0]) * y(&turns[1]) < 0.0, "{lean}: one either side");
        let full = |b: &Brep| {
            within(Proofs::Prove, |cx| {
                scx_check::check(b, cx, Scope::Full).unwrap()
            })
        };
        let report = full(&got);
        assert!(report.is_clean(), "{lean}: {report:?}");
        assert!(report.knees.is_empty(), "{lean}: {:?}", report.knees);
        for (id, c, t, r, acc) in &turns {
            assert!(*r < 3e-5, "{lean} {id:?}: {r}");
            // a span a fiftieth of the knee's radius either side of it, its middle point
            // pressed toward the knee's centre by half the accuracy
            let [at, d1, d2] = c.derivs::<3>(*t, Approach::Below).unwrap();
            let v = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
            let (d1, d2) = (v(d1), v(d2));
            let d = 0.02 * r / d1.length();
            let mut k = (**c).clone();
            for u in [t - d, *t, t + d] {
                k = k.insert_knot(u, k.degree()).unwrap();
            }
            let square = d2 - d1 * (d2.dot(d1) / d1.dot(d1));
            let press = square / square.length() * (0.5 * acc);
            let off = |p: &[f64; 3]| (v(*p) - v(at)).length();
            let mut pts = k.points().to_vec();
            let i = (0..pts.len())
                .min_by(|&a, &b| off(&pts[a]).total_cmp(&off(&pts[b])))
                .unwrap();
            let q = v(pts[i]) + press;
            pts[i] = [q.x, q.y, q.z];
            let kinked = NurbsCurve::new(
                KnotVector::new(k.degree(), k.knots().to_vec()).unwrap(),
                pts,
                k.weights().map(<[f64]>::to_vec),
            )
            .unwrap();
            let f = full(&with_curve(&got, *id, kinked));
            assert!(
                f.list
                    .iter()
                    .any(|x| matches!(x, Finding::CurveShape { edge, .. } if edge == id)),
                "{lean} {id:?}: {:?}",
                f.list
            );
        }
    }
}

/// What a chamfer of the short arc takes off at each distance (mm, mm^3), run on past both its
/// ends out of the part (row `BL41`): the arc where the round meets `a`'s end disc runs on
/// smoothly into the disc's rim, which is not asked. The sections stand square to the line the
/// round's tube, carried on, and the disc's plane meet in, each foot the distance along its wall
/// (ruling D70; as a straight distance on the tube, of radius 0.1, the last takes 1.5e-6 more), and
/// take what of `a` lies under their chord. Integrated apart from the kernel, by columns over `x`
/// and `y`, on 1600 stations by 64; half as many agree to 4e-5 of each.
const SHORT_ARC: [(f64, f64); 3] = [
    (0.01, 1.12153e-5),
    (0.02, 5.23100e-5),
    (0.04468683, 3.122350e-4),
];

/// The rod and boss at lean 30.7 with their joint rounded 0.1 under `built`, and the two halves of
/// the round's short arc on the end disc.
fn short_arc(built: Proofs) -> (Brep, Vec<EdgeId>) {
    let joined = joined(30.7);
    let round = BlendAsk {
        edges: joint(&joined, 30.7),
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    let body = within(built, |cx| blend(&joined, &[round], cx))
        .unwrap()
        .done
        .body;
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q.x - 3.0).abs() < 1e-6 && q.z > 0.9 && q.y.abs() < 0.053
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 2, "the arc's two halves");
    (body, edges)
}

/// Whether the arc `edges` of `body` chamfered 0.055 is refused by name, not capped, under `proofs`:
/// a rail is still on the wall where the round's net, continued, ends, and has nothing to go on
/// along. The work the refusal charged.
fn refused_past_the_net(body: &Brep, edges: &[EdgeId], proofs: Proofs) -> Result<u64, String> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(0.055))),
        section: Section::Chord,
    };
    let (got, work) = charged(proofs, |cx| blend(body, &[ask], cx));
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::SpineOffWall { .. },
            ..
        })) => Ok(work),
        got => Err(format!("0.055: {:?}", got.map(|d| vol(&d.done.body)))),
    }
}

/// Row `PF8817`: at lean 30.7 the round's crease on `a`'s end disc is two short arcs, meeting in
/// the round's seam. Chamfered, they run on past their outer ends until they leave the part, held
/// to their distance from the walls carried on, no farther than those are carried: before, the run
/// there followed the fitted arcs' last cubics, up to 8e-4 off the walls, and took off 0.4 to 1.7
/// per cent too much. The round is built in both modes; on the certified one the arc had a sharp bend
/// that showed on the chamfer from 0.04 up (row `PF8847`). From 0.055 a rail is still on the part where
/// the round's net, continued, ends: refused, for less work than the largest that builds (row
/// `PF9315`: the run was traced four times over to that same end).
#[test]
fn a_chamfer_of_the_rounds_arc_on_the_end_disc_runs_on_along_the_walls() {
    let mut failed = Vec::new();
    for built in [Proofs::Prove, Proofs::Sample] {
        let (body, edges) = short_arc(built);
        let before = vol(&body);
        let mut largest = 0;
        for (d, truth) in SHORT_ARC {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let (got, work) = charged(proofs, |cx| blend(&body, &[ask], cx));
                if proofs == Proofs::Sample {
                    largest = work;
                }
                let got = match got {
                    Ok(d) => d.done.body,
                    Err(e) => {
                        failed.push(format!("{built:?} {d} {proofs:?}: {e:?}"));
                        continue;
                    }
                };
                let report = within(proofs, |cx| {
                    scx_check::check(&got, cx, Scope::Full).unwrap()
                });
                let off = before - vol(&got);
                // one strip more, over the round's seam (row `PF12844`), no end walls
                let faces = got.faces().count();
                if !report.is_clean()
                    || report.class != Class::Solid
                    || faces != body.faces().count() + 1
                    || (off - truth).abs() > 3e-4 * truth
                {
                    failed.push(format!(
                        "{built:?} {d} {proofs:?}: {faces} faces, takes {off:e} for {truth:e}, {:?} {:?}",
                        report.list, report.undecided
                    ));
                }
            }
        }
        if built == Proofs::Sample {
            match refused_past_the_net(&body, &edges, Proofs::Sample) {
                Ok(work) if work < largest => {}
                Ok(work) => failed.push(format!("0.055: refused for {work}, built for {largest}")),
                Err(e) => failed.push(e),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF8817`: the refusal at 0.055 with the round and the chamfer both certified.
#[test]
#[ignore = "half a minute for one refusal, the sampled one is in the test above; run by hand after a change to the run past an edge's end or to a chamfer's spine"]
fn a_chamfer_past_the_rounds_net_is_refused_on_the_certified_round_too() {
    let (body, edges) = short_arc(Proofs::Prove);
    refused_past_the_net(&body, &edges, Proofs::Prove).unwrap();
}
