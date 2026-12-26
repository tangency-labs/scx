// Written for solidcorex. Apache-2.0.
//! BO23: the Boolean on NURBS faces. Operands are the analytic bodies with some or every
//! face rewritten as the NURBS image of its surface over the face's uv box (the same uv, so
//! the pcurves still hold), and each result's volume is judged against the closed form of
//! 73 §9 (SM0's truths).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{
    BooleanError, BooleanOp, boolean, planar_faces_on, plane_section_regions, section,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;
use scx_testkit::ssi_truth::{bicylinder_volume, sphere_lens_volume, t_union_volume};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn ball(c: [f64; 3], r: f64, doc: Document) -> Brep {
    made::sphere(&frame(c, Z, X), mm(r), &doc).unwrap().body
}

fn cyl(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    made::cylinder(&frame(o, z, x), mm(r), mm(h), &doc)
        .unwrap()
        .body
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame(lo, Z, X), size, &doc).unwrap().body
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face whose surface `pick` takes rewritten as the NURBS image of its
/// surface over the face's uv box, in the same uv (RY3's twin, `scx-bodyq`'s `nurbs_cast`).
fn twin(body: &Brep, pick: impl Fn(&Surface) -> bool) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| pick(f.surface()))
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            // The box is rounded out a few ulps past the domain: snap its ends to the turn
            // (`u`, and a sphere's `v` from pole to pole), so the image is over the domain.
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .expect("a box");
            let image = f
                .surface()
                .to_nurbs(&over)
                .unwrap_or_else(|e| panic!("a NURBS image of {:?}: {e:?}", f.surface()));
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn all(body: &Brep) -> Brep {
    twin(body, |_| true)
}

fn curved(body: &Brep) -> Brep {
    twin(body, |s| !matches!(s, Surface::Plane(_)))
}

fn run(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    run_with(a, b, which, doc, scx_num::cert::Proofs::Prove)
}

/// [`run`] under `proofs`.
fn run_with(
    a: &Brep,
    b: &Brep,
    which: BooleanOp,
    doc: Document,
    proofs: scx_num::cert::Proofs,
) -> Result<Brep, BooleanError> {
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

/// [`run`], merging faces across an operand's own edges (`PF1686`).
fn run_across(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let across = scx_brep::op::MergeFaces::AcrossOperandEdges;
    scx_boolean::boolean_with(a, b, which, across, &mut cx).map(|d| d.body)
}

/// Holds `body` to the full contract.
fn checked(body: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
}

fn volume(body: &Brep) -> Result<f64, String> {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| format!("{e:?}"))
}

/// The full check's findings on `body`.
fn full_found(body: &Brep) -> scx_check::Findings {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap()
}

/// Holds `body` to the full check: no violation and nothing undecided.
fn full(body: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

struct Case {
    name: &'static str,
    a: Brep,
    b: Brep,
    which: BooleanOp,
    want: f64,
    /// What the Boolean answers today: `None` a body of the closed form's volume, else the
    /// error ([`BooleanError::name`]) of the stage that stops it.
    now: Option<&'static str>,
}

fn cases(doc: Document) -> Vec<Case> {
    let mut out = Vec::new();
    // Unit spheres at 0 and (1, 0, 0): the circle x = 1/2, radius sqrt(3)/2.
    let lens = sphere_lens_volume(1.0, 1.0, 1.0);
    let unit = 4.0 / 3.0 * PI;
    let (s0, s1) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    for (tag, a, b, now) in [
        ("nurbs/analytic", all(&s0), s1.clone(), None),
        ("analytic/nurbs", s0.clone(), all(&s1), None),
        ("nurbs/nurbs", all(&s0), all(&s1), None),
    ] {
        for (which, want) in [
            (BooleanOp::Intersect, lens),
            (BooleanOp::Union, 2.0 * unit - lens),
            (BooleanOp::Subtract, unit - lens),
        ] {
            out.push(Case {
                name: Box::leak(format!("spheres {tag} {which:?}").into_boxed_str()),
                a: a.clone(),
                b: b.clone(),
                which,
                want,
                now,
            });
        }
    }
    // The same with the NURBS sphere's seam turned to -x, away from the circle.
    let turned = made::sphere(&frame([0.0; 3], Z, [-1.0, 0.0, 0.0]), mm(1.0), &doc)
        .unwrap()
        .body;
    out.push(Case {
        name: "turned nurbs/analytic Intersect",
        a: all(&turned),
        b: s1.clone(),
        which: BooleanOp::Intersect,
        want: lens,
        now: None,
    });
    // A unit NURBS sphere cut by a block's face x = 1/2: a cap of height 1/2.
    let cap = PI * 0.25 * (3.0 - 0.5) / 3.0;
    out.push(Case {
        name: "sphere cap",
        a: all(&s0),
        b: cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc),
        which: BooleanOp::Intersect,
        want: cap,
        now: None,
    });
    out.push(Case {
        name: "sphere cap, nurbs block",
        a: s0.clone(),
        b: all(&cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc)),
        which: BooleanOp::Intersect,
        want: cap,
        now: None,
    });
    // Perpendicular cylinders of radii 1.5 and 2 (the tpipe radii), long enough that the
    // ends are clear: their common volume is the bicylinder's.
    let bi = bicylinder_volume(1.5, 2.0).unwrap();
    let pipe = cyl([0.0, 0.0, -6.0], Z, X, 2.0, 12.0, doc);
    let branch = cyl([-6.0, 0.0, 0.0], X, [0.0, 0.0, 1.0], 1.5, 12.0, doc);
    out.push(Case {
        name: "bicylinder nurbs pipe",
        a: curved(&pipe),
        b: branch.clone(),
        which: BooleanOp::Intersect,
        want: bi,
        now: None,
    });
    out.push(Case {
        name: "bicylinder nurbs both",
        a: curved(&pipe),
        b: curved(&branch),
        which: BooleanOp::Intersect,
        want: bi,
        now: None,
    });
    // tpipe: pipe radius 2 length 20, branch radius 1.5 length 10 from the axis.
    let tp = t_union_volume(2.0, 20.0, 1.5, 10.0).unwrap();
    let pipe = cyl([0.0, 0.0, -10.0], Z, X, 2.0, 20.0, doc);
    let branch = cyl([0.0; 3], X, [0.0, 0.0, 1.0], 1.5, 10.0, doc);
    out.push(Case {
        name: "tpipe nurbs pipe",
        a: curved(&pipe),
        b: branch,
        which: BooleanOp::Union,
        want: tp,
        now: None,
    });
    out
}

/// Each case runs all three operations and either closes on the closed-form volume (`now` is
/// `None`, within 1e-6 relative) or stops at the named stage. A NURBS face against an analytic
/// one takes the general intersector's certified branch pcurves as given (75 §13.85c), not
/// fitted, and a bounded-`u` NURBS face keeps its seam when its pieces are spliced. A kept
/// piece of a closed NURBS face crossed by that seam is two faces, one at each end of the
/// `u` range (75 §13.85d; before, its draft did not close, `build`). Two NURBS faces stopped
/// in the general intersector at a seam (`ssi_pair`) until PF1053 step 2. Before BO23 every case
/// was refused at stage 4 as `nurbs`; before 75 §13.85c the mixed cases failed at stage 5.
/// Before `BO32b` the sphere cap against the NURBS block stopped at `ssi_pair`: its curves
/// met the bar once the chord bend was bounded over halves of the run.
#[test]
fn nurbs_faces_reach_their_stage() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for c in cases(doc) {
        match (run(&c.a, &c.b, c.which, doc), c.now) {
            (Err(e), Some(now)) if e.name() == now => {}
            (Err(e), _) => wrong.push(format!("{}: {e:?}", c.name)),
            (Ok(body), None) => match volume(&body) {
                Ok(v) if (v - c.want).abs() <= 1e-6 * c.want => {}
                v => wrong.push(format!("{}: volume {v:?} want {}", c.name, c.want)),
            },
            (Ok(body), Some(_)) => {
                wrong.push(format!("{}: a body of volume {:?}", c.name, volume(&body)));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Rows PF3627, PF3756: stage 2's decision sites on NURBS faces, a vertex's foot
/// ([`Owed::SurfaceFoot`]), an edge's coincidence check ([`Owed::CoincidenceCheck`]) and its
/// meetings with the face ([`Owed::CurveSurfaceSeeds`]), take the pin's seeds and Newton under
/// `Proofs::Sample` only. Every case closes on the same
/// volume under Prove, Defer and Sample; under Sample the result owes the decisions
/// (`Decided`, recorded on the body and warned), under Prove and Defer neither.
#[test]
fn stage_two_feet_are_sampled_decisions_under_sample_only() {
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let stop = Stop::new();
    let mut wrong = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let mut owed = std::collections::BTreeSet::new();
        for c in cases(doc) {
            if c.now.is_some() {
                continue;
            }
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = match boolean(&c.a, &c.b, c.which, &mut cx) {
                Ok(done) => done,
                Err(e) => {
                    wrong.push(format!("{proofs:?} {}: {e:?}", c.name));
                    continue;
                }
            };
            match volume(&done.body) {
                Ok(v) if (v - c.want).abs() <= 1e-6 * c.want => {}
                v => wrong.push(format!(
                    "{proofs:?} {}: volume {v:?} want {}",
                    c.name, c.want
                )),
            }
            for w in &done.report.warnings {
                if let WarningKind::Decided { owed: o } = w.kind {
                    owed.insert(o);
                }
            }
            // recorded on an entity, or at body level where the build took the entity away
            // (row PF3476)
            let stage_two = |o: Owed| {
                matches!(
                    o,
                    Owed::SurfaceFoot | Owed::CoincidenceCheck | Owed::CurveSurfaceSeeds
                )
            };
            let marked = scx_brep::op::decided(&done.body)
                .iter()
                .any(|&(_, o)| stage_two(o))
                || done
                    .body
                    .noted()
                    .iter()
                    .any(|n| n.decided().is_some_and(stage_two));
            let warned = done.report.warnings.iter().any(|w| {
                matches!(
                    w.kind,
                    WarningKind::Decided {
                        owed: Owed::SurfaceFoot | Owed::CoincidenceCheck | Owed::CurveSurfaceSeeds
                    }
                )
            });
            if marked != warned {
                wrong.push(format!(
                    "{proofs:?} {}: recorded {marked} warned {warned}",
                    c.name
                ));
            }
        }
        let got: std::collections::BTreeSet<Owed> = owed
            .into_iter()
            .filter(|o| {
                matches!(
                    o,
                    Owed::SurfaceFoot | Owed::CoincidenceCheck | Owed::CurveSurfaceSeeds
                )
            })
            .collect();
        // The vertex foot is taken at the spheres' poles; an edge meeting a NURBS face is
        // checked for coincidence and its meetings seeded, the two together.
        if proofs == Proofs::Sample {
            assert!(got.contains(&Owed::SurfaceFoot), "{got:?}");
            assert_eq!(
                got.contains(&Owed::CoincidenceCheck),
                got.contains(&Owed::CurveSurfaceSeeds),
                "{got:?}"
            );
        } else {
            assert!(got.is_empty(), "{proofs:?} {got:?}");
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF3304: stage 6's classification on operands with a NURBS face is the decision site
/// [`Owed::SampledRoots`]: under `Proofs::Sample` its points are read by the pin's ray fire (the
/// pin's Boolean with "Certify geometry" off, #25788), under Prove and Defer by the certified
/// search. Every case closes on the same volume under each mode; under Sample some case owes
/// the classification (`Decided`, recorded on the body or noted, and warned), under Prove and
/// Defer none does.
#[test]
fn stage_six_points_are_sampled_decisions_under_sample_only() {
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let stop = Stop::new();
    let mut wrong = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let mut owing = 0;
        for c in cases(doc) {
            if c.now.is_some() {
                continue;
            }
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = match boolean(&c.a, &c.b, c.which, &mut cx) {
                Ok(done) => done,
                Err(e) => {
                    wrong.push(format!("{proofs:?} {}: {e:?}", c.name));
                    continue;
                }
            };
            match volume(&done.body) {
                Ok(v) if (v - c.want).abs() <= 1e-6 * c.want => {}
                v => wrong.push(format!(
                    "{proofs:?} {}: volume {v:?} want {}",
                    c.name, c.want
                )),
            }
            let marked = scx_brep::op::decided(&done.body)
                .iter()
                .any(|&(_, o)| o == Owed::SampledRoots)
                || done
                    .body
                    .noted()
                    .iter()
                    .any(|n| n.decided() == Some(Owed::SampledRoots));
            let warned = done.report.warnings.iter().any(|w| {
                matches!(
                    w.kind,
                    WarningKind::Decided {
                        owed: Owed::SampledRoots
                    }
                )
            });
            if marked != warned {
                wrong.push(format!(
                    "{proofs:?} {}: recorded {marked} warned {warned}",
                    c.name
                ));
            }
            owing += usize::from(warned);
        }
        if proofs == Proofs::Sample {
            assert!(owing > 0, "no case owes the classification under Sample");
        } else {
            assert_eq!(owing, 0, "{proofs:?}");
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF3627 (foot-review-1 A): under `Proofs::Sample` a face whose pieces are cut where a
/// stage-2 sampled decision says (a vertex's foot, an edge's coincidence check on a NURBS
/// face) is no certified answer, so the crossing proof names no pair of the result on a face
/// that owes such a decision `Met`: `check_since` asks those pairs again. NURBS blocks against
/// a pocket, a stack, a post and a bore, and the NURBS cases; some must owe a decision.
#[test]
fn faces_cut_by_a_sampled_decision_are_not_met() {
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let stop = Stop::new();
    let big = all(&cuboid([0.0; 3], [2.0, 2.0, 2.0], doc));
    let mut list: Vec<(String, Brep, Brep, BooleanOp)> = Vec::new();
    for (name, b) in [
        ("pocket", cuboid([0.5, 0.5, 1.0], [1.5, 1.5, 2.0], doc)),
        ("stack", cuboid([0.5, 0.5, 2.0], [1.5, 1.5, 3.0], doc)),
        ("post", cyl([1.0, 1.0, 2.0], Z, X, 0.5, 1.0, doc)),
        ("bore", cyl([1.0, 1.0, 1.0], Z, X, 0.5, 1.0, doc)),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
            list.push((format!("{name} {op:?}"), big.clone(), all(&b), op));
        }
    }
    for c in cases(doc) {
        if c.now.is_none() {
            list.push((c.name.to_string(), c.a, c.b, c.which));
        }
    }
    let (mut owing, mut wrong) = (0, Vec::new());
    for (name, a, b, op) in &list {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let Ok((done, proof)) = scx_boolean::boolean_proved(a, b, *op, &mut cx) else {
            continue;
        };
        let decided: std::collections::BTreeSet<scx_brep::EdgeId> =
            scx_brep::op::decided(&done.body)
                .into_iter()
                .filter_map(|(e, o)| match (e, o) {
                    (scx_brep::Entity::Edge(id), Owed::SurfaceFoot | Owed::CoincidenceCheck) => {
                        Some(id)
                    }
                    _ => None,
                })
                .collect();
        owing += usize::from(!decided.is_empty());
        let marked = |f: FaceId| {
            done.body
                .face(f)
                .is_some_and(|f| f.uses().any(|u| decided.contains(&u.edge().id())))
        };
        let ids: Vec<FaceId> = done.body.faces().map(scx_brep::Face::id).collect();
        for (i, &x) in ids.iter().enumerate() {
            for &y in ids.get(i + 1..).unwrap_or_default() {
                if proof.why(x, y) == Some(scx_brep::CrossWhy::Met) && (marked(x) || marked(y)) {
                    wrong.push(format!("{name}: {x:?} {y:?} Met"));
                }
            }
        }
    }
    assert!(owing > 0, "no case owes a stage-2 decision");
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF3627 (foot-review-1 B): a Boolean that refuses after stage 2 took a sampled decision
/// leaves the decision noted in its context, at body level, so a caller that catches the
/// refusal and builds on owes it. A NURBS block less a NURBS pocket is run under budgets cut
/// short at every sixteenth of its work: under Sample some runs refuse after the decision
/// and note it; under Prove no run notes one.
#[test]
fn a_refusal_after_a_sampled_decision_leaves_it_noted() {
    use scx_num::cert::{Basis, Proofs};
    let doc = Document::default();
    let stop = Stop::new();
    let a = all(&cuboid([0.0; 3], [2.0, 2.0, 2.0], doc));
    let b = all(&cuboid([0.5, 0.5, 1.0], [1.5, 1.5, 2.0], doc));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let work = boolean(&a, &b, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .report
            .work;
        let mut noted = 0;
        for k in 1..16 {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_budget(work * k / 16);
            let mut scratch = Scratch::new();
            let mark = scratch.owed_mark();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if boolean(&a, &b, BooleanOp::Subtract, &mut cx).is_ok() {
                continue;
            }
            let notes = scratch.take_owed(mark);
            noted += usize::from(notes.iter().any(|n| {
                matches!(
                    n.basis,
                    Basis::Decided {
                        owed: Owed::SurfaceFoot | Owed::CoincidenceCheck | Owed::CurveSurfaceSeeds
                    }
                ) && n.at.is_none()
            }));
        }
        if proofs == Proofs::Sample {
            assert!(noted > 0, "no refusal noted a decision");
        } else {
            assert_eq!(noted, 0);
        }
    }
}

/// A kept piece of a closed NURBS face crossed by its seam is two faces, one at each end of
/// the `u` range (`build::merge` does not join them through the seam), and a hole inside the
/// piece stays with the end that holds it (PR1j-e). The unit NURBS sphere's seam is
/// the meridian through `+x`; the cap `x >= 1/2` straddles it, and two small balls centred
/// just inside the sphere, one each side of the seam, each leave a hole in the cap's sphere
/// face (one in each of its two pieces). The common part is the cap
/// less the two balls' lenses with the unit ball.
#[test]
fn holes_in_a_seam_split_piece_go_with_their_end() {
    let doc = Document::default();
    let cap = PI * 0.25 * (3.0 - 0.5) / 3.0;
    // Ball centres 0.95 from the origin (a ball centred on the sphere meets it where the
    // general intersector does not yet certify the NURBS twin's curve).
    let (r, d, y, z) = (0.1_f64, 0.95_f64, 0.3_f64, 0.1_f64);
    let lens = sphere_lens_volume(1.0, r, d);
    let n = (d * d - y * y - z * z).sqrt();
    let mut tool = cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc);
    for c in [[n, y, z], [n, -y, -z]] {
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        tool = boolean(&tool, &ball(c, r, doc), BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let s0 = all(&ball([0.0; 3], 1.0, doc));
    let body = run(&s0, &tool, BooleanOp::Intersect, doc).unwrap();
    let v = volume(&body).unwrap();
    let want = cap - 2.0 * lens;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v} want {want}");
}

/// A rim that lies on a NURBS wall over part of its turn and ends there at the wall's corner
/// edges (88 `PF694`): a frustum stands with its base rim in the wall of a rod cut flat along
/// one side, and flares outwards from it. Every operation both ways round against the closed
/// forms, with the frustum's seam inside the stretch, in place. The seam outside the stretch,
/// and the bodies turned, are asked with one operation each: where the rim lies is found before
/// the operation is read.
#[test]
fn a_rim_lying_on_part_of_a_nurbs_wall() {
    use BooleanOp::{Intersect, Subtract, Union};
    let doc = Document::default();
    let (r, flat) = (2.0_f64, 0.5_f64);
    let segment = r * r * fmath::acos(flat / r) - flat * (r * r - flat * flat).sqrt();
    let frustum = PI * 23.25;
    let shared = 2.0 * segment;
    let both = 4.0 * segment + frustum - shared;
    // the rod and the frustum, its seam `seam` from `x`
    let bodies = |o: [f64; 3], z: [f64; 3], x: [f64; 3], seam: f64| {
        let at = frame(o, z, x);
        let on = |p: [f64; 3]| {
            let q = at.origin()
                + at.x().as_vec() * p[0]
                + at.y().as_vec() * p[1]
                + at.z().as_vec() * p[2];
            [q.x, q.y, q.z]
        };
        let slab = made::block(
            &frame(on([-5.0, flat - 10.0, -5.0]), z, x),
            [10.0, 10.0, 20.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        let rod = run(&cyl(o, z, x, r, 4.0, doc), &slab, Subtract, doc).unwrap();
        let x = at.x().as_vec() * fmath::cos(seam) + at.y().as_vec() * fmath::sin(seam);
        let base = frame(on([0.0, 0.0, 2.0]), z, [x.x, x.y, x.z]);
        let flared = made::cone(&base, [mm(r), mm(3.5)], mm(3.0), &doc)
            .unwrap()
            .body;
        (curved(&rod), flared)
    };
    let on_the_wall = bodies([0.0; 3], Z, X, 1.1);
    let off_it = bodies([0.0; 3], Z, X, -1.3);
    let turned = bodies([3.0, -1.0, 2.0], [2.0, -1.0, 2.0], [1.0, 2.0, 0.0], 1.1);
    let mut wrong = Vec::new();
    for (name, (rod, flared), op, swap, want) in [
        ("seam on the wall", &on_the_wall, Intersect, false, shared),
        ("seam on the wall", &on_the_wall, Intersect, true, shared),
        ("seam on the wall", &on_the_wall, Union, false, both),
        ("seam on the wall", &on_the_wall, Union, true, both),
        (
            "seam on the wall",
            &on_the_wall,
            Subtract,
            false,
            4.0 * segment - shared,
        ),
        (
            "seam on the wall",
            &on_the_wall,
            Subtract,
            true,
            frustum - shared,
        ),
        ("seam off it", &off_it, Subtract, true, frustum - shared),
        ("turned", &turned, Subtract, true, frustum - shared),
    ] {
        let (a, b) = if swap { (flared, rod) } else { (rod, flared) };
        let got = run(a, b, op, doc)
            .map_err(|e| format!("{e:?}"))
            .and_then(|body| volume(&body));
        if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want) {
            wrong.push(format!(
                "{name}, {op:?}, swapped {swap}: {got:?} want {want}"
            ));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// How many edges `f` uses twice.
fn slits(f: &scx_brep::Face<'_>) -> usize {
    let mut seen = std::collections::BTreeSet::new();
    f.uses().filter(|u| !seen.insert(u.record().edge)).count()
}

/// `PF872b`: a closed net with no period is one surface on both sides of its seam, and the seam
/// is no edge inside a merged face. Two bodies on a pipe of radius 5, its wall one such net with
/// its seam along `+x` or turned off every axis, each united with a block standing in its top:
/// - the half about the seam, whose wall is two faces that meet only there, stays two (by
///   default; once the Boolean reads the wall as its cylinder, `PF4669`, the merge across the
///   operand's edges joins them over the seam);
/// - the whole pipe with its wall split by two planes, a closed ring of pieces all on the net,
///   becomes one wall again with the seam in its loop once each way, where the merge across
///   the operand's own edges is asked (`PF1686`); by default its pieces stay apart.
///
/// The pin keeps a ring of wall pieces apart, at the seam and at the plain cuts alike. The pipe
/// cut in two bodies and united again is refused before this (`PF935`).
#[test]
fn a_closed_nets_seam_stays_where_its_faces_are_joined() {
    let doc = Document::default();
    for turn in [0.0_f64, 0.6131] {
        let (s, c) = fmath::sin_cos(turn);
        let pipe = curved(&cyl([0.0; 3], Z, [c, s, 0.0], 5.0, 10.0, doc));
        let half = made::block(
            &frame([8.0 * s, -8.0 * c, -1.0], Z, [c, s, 0.0]),
            [8.0, 16.0, 12.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        let half = run(&pipe, &half, BooleanOp::Intersect, doc).unwrap();
        // One plane after the other: they cross on the axis, inside the caps.
        let mut scratch = Scratch::new();
        let (stop, settings) = (Stop::new(), Settings::new());
        let mut ring = pipe.clone();
        for t in [turn + 0.7, turn + 2.0] {
            let plane = Plane::new(frame([0.0; 3], [fmath::cos(t), fmath::sin(t), 0.0], Z));
            let plane = Surface::Plane(plane);
            let walls: Vec<FaceId> = ring
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .map(scx_brep::Face::id)
                .collect();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let tool = [scx_boolean::Tool::Surface(&plane)];
            ring = scx_boolean::split_faces(&ring, &walls, &tool, &mut cx)
                .unwrap()
                .body;
        }
        // The wall's faces, on the net or (PF4669) on the cylinder a Boolean reads it as, as the
        // pin's merge copies each kept face through `CopyAndAddAnalytics`.
        let on_net = |b: &Brep| {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Cylinder(_)))
                .map(|f| slits(&f))
                .collect::<Vec<_>>()
        };
        assert_eq!(on_net(&half), [0, 0], "{turn}");
        assert_eq!(on_net(&ring).len(), 5, "{turn}");
        let boss = made::block(
            &frame([2.0 * c + s, 2.0 * s - c, 9.0], Z, [c, s, 0.0]),
            [1.0, 2.0, 3.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        for (name, body, want, wall, faces) in [
            // PF4669: the half's two wall pieces are on the one cylinder the Boolean reads
            // the net as, a periodic surface, so the merge across the operands' edges joins
            // them over the seam into one face (a half turn, no slit): 9 faces, the volume
            // unchanged. By default they stay apart, as the pin keeps them (`kept` above).
            ("half", &half, 125.0 * PI + 4.0, vec![0], 9),
            ("ring", &ring, 250.0 * PI + 4.0, vec![1], 8),
        ] {
            for (a, b) in [(body, &boss), (&boss, body)] {
                let label = format!("{name} turned {turn}");
                let kept =
                    run(a, b, BooleanOp::Union, doc).unwrap_or_else(|e| panic!("{label}: {e:?}"));
                assert_eq!(
                    on_net(&kept).len(),
                    on_net(body).len(),
                    "{label}: kept apart"
                );
                let got = run_across(a, b, BooleanOp::Union, doc)
                    .unwrap_or_else(|e| panic!("{label}: {e:?}"));
                assert_eq!(on_net(&got), wall, "{label}");
                assert_eq!(got.faces().count(), faces, "{label}");
                let v = volume(&got).unwrap();
                assert!((v - want).abs() <= 1e-8 * want, "{label}: {v} want {want}");
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{label}: {:?}", found.list);
                scx_check::contract(&got, &mut cx, Contacts::Radial)
                    .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            }
        }
    }
}

/// Two bodies whose curved NURBS walls coincide over part of each (88 `PF694`): pieces of
/// coaxial rods of radius 2, each wall on its own net. What they share is bounded by both walls'
/// own edges. Same normals: two segments of the rod. Opposite: the second body stands outside
/// the rod and its hollow wall lies against the first. Walls of more than half the way round
/// that face each other share two regions. Every operation against the closed forms, the
/// contract and the full check; one case turned and one mirrored. The walls of more than half a
/// turn are not read as the rod's cylinder. Facing each other they are proved nets of one
/// revolution (row PF6060) and owe nothing; with one normal, or dented away from what they
/// share so that they are no revolution, they owe the shared region. The two unions of the
/// hollow body within the height stop at the contract: the full check takes about ten seconds
/// on each.
#[test]
fn curved_walls_that_coincide_over_part_of_each() {
    curved_walls_that_coincide_over_part_of_each_under(scx_num::cert::Proofs::Prove);
}

/// [`curved_walls_that_coincide_over_part_of_each`] under `Proofs::Sample` (row PF3627, foot-review-1 D): stage 2's sampled decisions
/// are recorded beside the debt the result already owes, never in its place.
#[test]
fn curved_walls_that_coincide_over_part_of_each_under_sample() {
    curved_walls_that_coincide_over_part_of_each_under(scx_num::cert::Proofs::Sample);
}

fn curved_walls_that_coincide_over_part_of_each_under(proofs: scx_num::cert::Proofs) {
    let doc = Document::default();
    let r = 2.0_f64;
    let dir = |t: f64| [fmath::cos(t), fmath::sin(t), 0.0];
    // the segment of the rod past `d` in the direction `t`, from `z` up by `h`
    let piece = |d: f64, t: f64, z: f64, h: f64| {
        let c = dir(t);
        let rod = cyl([0.0, 0.0, z], Z, dir(t + 2.7), r, h, doc);
        let o = [d * c[0] + 4.0 * c[1], d * c[1] - 4.0 * c[0], z - 1.0];
        let slab = made::block(&frame(o, Z, c), [8.0, 8.0, h + 2.0].map(mm), &doc)
            .unwrap()
            .body;
        curved(&run_with(&rod, &slab, BooleanOp::Intersect, doc, proofs).unwrap())
    };
    // the block past `d` in the direction `t` outside the rod, its sides `w` each way
    let hollow = |d: f64, w: f64, t: f64, z: f64, h: f64| {
        let c = dir(t);
        let rod = cyl([0.0, 0.0, z - 1.0], Z, dir(t + 2.2), r, h + 2.0, doc);
        let o = [d * c[0] + w * c[1], d * c[1] - w * c[0], z];
        let block = made::block(&frame(o, Z, c), [3.0, 2.0 * w, h].map(mm), &doc)
            .unwrap()
            .body;
        curved(&run_with(&block, &rod, BooleanOp::Subtract, doc, proofs).unwrap())
    };
    // twice the area under the circle from the middle to `x`
    let strip = |x: f64| x * (r * r - x * x).sqrt() + r * r * fmath::asin(x / r);
    let segment = |d: f64| 0.5 * PI * r * r - strip(d);
    // what two segments turned by `turn` have in common: the arc's own, less or plus the
    // triangle to where the chords cross on the bisector
    let wedge = |d: f64, turn: f64| {
        let half = fmath::acos(d / r) - 0.5 * turn;
        let p = d / fmath::cos(0.5 * turn);
        r * r * half - p * r * fmath::sin(half)
    };
    let turned = Affine::translation(Vec3::new(3.0, -4.0, 5.0))
        * Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirrored =
        Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let oblique =
        Affine::reflection(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0)).unwrap();
    let mut wrong = Vec::new();
    for (name, map, d, w, turn, z, h) in [
        (
            "part of each",
            None,
            1.2_f64,
            1.1_f64,
            0.5_f64,
            1.3_f64,
            4.0_f64,
        ),
        ("within the height", None, 1.2, 1.1, 0.5, 1.0, 2.0),
        ("two regions", None, -0.5, 2.5, PI, 1.0, 2.0),
        ("two regions, dented", None, -0.5, 2.5, PI, 1.0, 2.0),
        ("turned", Some(&turned), 1.2, 1.1, 0.5, 1.3, 4.0),
        ("mirrored", Some(&mirrored), 1.2, 1.1, 0.5, 1.3, 4.0),
        (
            "mirrored obliquely",
            Some(&oblique),
            1.2,
            1.1,
            0.5,
            1.3,
            4.0,
        ),
    ] {
        let dent = name == "two regions, dented";
        let shared_h = h.min(4.0 - z);
        let common = if d < 0.0 {
            2.0 * strip(-d)
        } else {
            wedge(d, turn)
        };
        let outside = if w > r {
            6.0 * w - segment(d)
        } else {
            2.0 * w * (3.0 + d) - strip(w)
        };
        let placed = |b: Brep| {
            if dent {
                return dented(&b, DENT);
            }
            map.map_or_else(
                || b.clone(),
                |m| {
                    let mut d = b.edit();
                    d.transform(m, &doc).unwrap();
                    d.finish(&doc).unwrap().0
                },
            )
        };
        let a = placed(piece(d, 0.3, 0.0, 4.0));
        for same in [true, false] {
            let b = placed(if same {
                piece(d, 0.3 + turn, z, h)
            } else {
                hollow(d, w, 0.3 + turn, z, h)
            });
            let both = if same { shared_h * common } else { 0.0 };
            let vb = h * if same { segment(d) } else { outside };
            // a dent lies outside the other body, so each body's own volume carries it
            let [va, vb] = if dent {
                [&a, &b].map(|x| volume(x).unwrap())
            } else {
                [4.0 * segment(d), vb]
            };
            for (v, x) in [(va, &a), (vb, &b)] {
                let got = volume(x).unwrap();
                assert!((got - v).abs() <= 1e-6 * v, "{name} {same}: {got} want {v}");
            }
            for (op, swap, want) in [
                (BooleanOp::Intersect, false, both),
                (BooleanOp::Intersect, true, both),
                (BooleanOp::Union, false, va + vb - both),
                (BooleanOp::Union, true, va + vb - both),
                (BooleanOp::Subtract, false, va - both),
                (BooleanOp::Subtract, true, vb - both),
            ] {
                let (p, q) = if swap { (&b, &a) } else { (&a, &b) };
                let got = run_with(p, q, op, doc, proofs)
                    .map_err(|e| format!("{e:?}"))
                    .and_then(|x| {
                        // nothing to check, and nothing that could owe
                        if x.faces().next().is_none() {
                            return Ok(0.0);
                        }
                        let (settings, stop) = (Settings::new(), Stop::new());
                        let mut scratch = Scratch::new();
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let owed = scx_brep::op::sampled_warnings(&x);
                        let region = WarningKind::Sampled {
                            owed: Owed::CoincidentPatches,
                        };
                        // A wall of less than half a turn is read as the rod's cylinder
                        // (`reading`, PF907b), a longer one as a net of the other's
                        // revolution: only walls with one normal, or dented, reach the shared region.
                        // Sample's own arm marches the dented ones, marked on an edge of a wall.
                        let marked = if dent && proofs == scx_num::cert::Proofs::Sample {
                            marked_on_nets(&x, Owed::MarchCert, 1)
                        } else {
                            owed.iter().any(|w| w.kind == region)
                        };
                        // walls proved one are not marched either
                        if d < 0.0 && !dent && !same && marked_on_nets(&x, Owed::MarchCert, 0) {
                            return Err("a march of walls proved one".to_owned());
                        }
                        if d < 0.0 && marked != (dent || same) {
                            return Err(format!("owes {owed:?}"));
                        }
                        scx_check::contract(&x, &mut cx, Contacts::Refused)
                            .map_err(|e| format!("contract: {e:?}"))?;
                        if name == "within the height" && !same && op == BooleanOp::Union {
                            return volume(&x);
                        }
                        let found = scx_check::check(&x, &mut cx, scx_check::Scope::Full)
                            .map_err(|e| format!("check: {e:?}"))?;
                        if !found.list.is_empty() {
                            return Err(format!("check: {:?}", found.list));
                        }
                        volume(&x)
                    });
                if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want.max(1.0)) {
                    wrong.push(format!(
                        "{name}, same {same}, {op:?}, swapped {swap}: {got:?} want {want}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF3740 (the owner, 12-12: a sampled result is indicated, never rejected): the union of
/// [`walls_that_share_their_sides_are_united_and_owe_the_boundary_curve`]'s two dented halves holds
/// Sampled records owing the boundary-curve step's proof, and its report warns of each of
/// them, by edge or vertex with the proof owed; under both modes.
#[test]
fn a_union_owing_the_boundary_curve_warns_of_it() {
    let doc = Document::default();
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let (s, c) = fmath::sin_cos(0.6131);
        let drum = cyl([0.0; 3], Z, [-s, c, 0.0], 5.0, 10.0, doc);
        let half = |sign: f64| {
            let x = [sign * c, sign * s, 0.0];
            let o = [8.0 * sign * s, -8.0 * sign * c, -1.0];
            let block = made::block(&frame(o, Z, x), [8.0, 16.0, 12.0].map(mm), &doc)
                .unwrap()
                .body;
            let cut = run_with(&drum, &block, BooleanOp::Intersect, doc, proofs).unwrap();
            dented(&cut, DENT)
        };
        let (p, q) = (half(1.0), half(-1.0));
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&p, &q, BooleanOp::Union, &mut cx).unwrap();
        let owed = scx_brep::op::sampled_warnings(&done.body);
        let decided = scx_brep::op::decided_warnings(&done.body);
        let boundary = WarningKind::Sampled {
            owed: Owed::BoundaryCurve,
        };
        // under Sample its own arm marches the pair, marked on the edge between the two walls
        let marked = match proofs {
            scx_num::cert::Proofs::Sample => marked_on_nets(&done.body, Owed::MarchCert, 2),
            _ => owed.iter().any(|w| w.kind == boundary),
        };
        assert!(marked, "{proofs:?}: {owed:?} {decided:?}");
        let missing: Vec<_> = owed
            .iter()
            .chain(&decided)
            .filter(|w| !done.report.warnings.contains(w))
            .collect();
        assert!(
            missing.is_empty(),
            "{proofs:?}: not warned of {missing:?}; report {:?}",
            done.report.warnings
        );
    }
}

/// `PF693`: a drum in two halves, each half's wall a net of its own, so the two walls meet
/// along two whole sides and run on into each other there. The round drum's are proved nets of
/// one revolution (row PF6060) and the union owes nothing. With each wall dented in its middle, no
/// proof answers the pair, the pin's boundary-curve step does, and the union owes that step's
/// proof where it can be seen, though no section of the pair is left to carry it.
#[test]
fn walls_that_share_their_sides_are_united_and_owe_the_boundary_curve() {
    walls_that_share_their_sides_are_united_and_owe_the_boundary_curve_under(
        scx_num::cert::Proofs::Prove,
    );
}

/// [`walls_that_share_their_sides_are_united_and_owe_the_boundary_curve`] under `Proofs::Sample` (row PF3627, foot-review-1 D): stage 2's sampled decisions
/// are recorded beside the debt the result already owes, never in its place.
#[test]
fn walls_that_share_their_sides_are_united_and_owe_the_boundary_curve_under_sample() {
    walls_that_share_their_sides_are_united_and_owe_the_boundary_curve_under(
        scx_num::cert::Proofs::Sample,
    );
}

fn walls_that_share_their_sides_are_united_and_owe_the_boundary_curve_under(
    proofs: scx_num::cert::Proofs,
) {
    let doc = Document::default();
    for (turn, dent) in [
        (0.0_f64, false),
        (0.6131, false),
        (0.0, true),
        (0.6131, true),
    ] {
        let (s, c) = fmath::sin_cos(turn);
        let drum = cyl([0.0; 3], Z, [-s, c, 0.0], 5.0, 10.0, doc);
        let half = |sign: f64| {
            let x = [sign * c, sign * s, 0.0];
            let o = [8.0 * sign * s, -8.0 * sign * c, -1.0];
            let block = made::block(&frame(o, Z, x), [8.0, 16.0, 12.0].map(mm), &doc)
                .unwrap()
                .body;
            let cut = run_with(&drum, &block, BooleanOp::Intersect, doc, proofs).unwrap();
            if dent {
                dented(&cut, DENT)
            } else {
                curved(&cut)
            }
        };
        let (p, q) = (half(1.0), half(-1.0));
        for (a, b) in [(&p, &q), (&q, &p)] {
            let got = run_with(a, b, BooleanOp::Union, doc, proofs)
                .unwrap_or_else(|e| panic!("{turn} {dent}: {e:?}"));
            let v = volume(&got).unwrap();
            let want = if dent {
                volume(&p).unwrap() + volume(&q).unwrap()
            } else {
                250.0 * PI
            };
            assert!(
                (v - want).abs() <= 1e-8 * want,
                "{turn} {dent}: {v} want {want}"
            );
            let owed: Vec<_> = scx_brep::op::sampled_warnings(&got)
                .iter()
                .map(|w| w.kind)
                .collect();
            let boundary = WarningKind::Sampled {
                owed: Owed::BoundaryCurve,
            };
            let decided = scx_brep::op::decided_warnings(&got);
            if dent {
                // under Sample its own arm marches the pair, marked on the edge between the walls
                let marked = match proofs {
                    scx_num::cert::Proofs::Sample => marked_on_nets(&got, Owed::MarchCert, 2),
                    _ => owed.contains(&boundary),
                };
                assert!(marked, "{turn}: {owed:?} {decided:?}");
            } else {
                // nothing about the two walls: what Sample decides here is edges' roots and feet
                assert!(owed.is_empty(), "{turn}: {owed:?}");
                let of_edges = |w: &scx_brep::op::Warning| {
                    let WarningKind::Decided { owed } = w.kind else {
                        return false;
                    };
                    matches!(owed, Owed::SampledRoots | Owed::SurfaceFoot)
                };
                assert!(decided.iter().all(of_edges), "{turn}: {decided:?}");
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{turn} {dent}: {:?}", found.list);
        }
    }
}

/// Whether an edge of `body` with at least `nets` of its faces on nets is marked for `kind`, as
/// owed or as decided by a sampled arm. The edge between two dented walls has two: a mark there
/// is of that pair, and of no other the operation met.
fn marked_on_nets(body: &Brep, kind: Owed, nets: usize) -> bool {
    scx_brep::op::sampled_warnings(body)
        .iter()
        .chain(&scx_brep::op::decided_warnings(body))
        .filter(|w| {
            matches!(w.kind, WarningKind::Sampled { owed } | WarningKind::Decided { owed } if owed == kind)
        })
        .any(|w| {
            let scx_brep::Entity::Edge(e) = w.entity else {
                return false;
            };
            let on = |u: &scx_brep::Use<'_>| matches!(u.face().surface(), Surface::Nurbs(_));
            body.edge(e).unwrap().uses().filter(on).count() >= nets
        })
}

/// How far [`dented`] pushes a wall that is to be no cylinder and no revolution.
const DENT: f64 = 1e-3;

/// The wall of `body` (its one cylinder, as a NURBS) pushed out by `d` at one point halfway
/// up, opposite its seam: its rims and its seam are where they were.
fn dented(body: &Brep, d: f64) -> Brep {
    let body = curved(body);
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    let dom = wall.domain();
    let wall = wall
        .insert_knot(ParamAxis::V, 0.5 * (dom.y_min() + dom.y_max()), 1)
        .unwrap();
    let net = wall.points();
    let rows = net.rows().len();
    let cols = net.points().len() / rows;
    let mut points = net.points().to_vec();
    let axis = {
        let (p, q) = (points[0], points[(rows / 2) * cols]);
        [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]
    };
    let p = &mut points[(rows / 2) * cols + 1];
    let (x, y) = (p[0] - axis[0], p[1] - axis[1]);
    let r = (x * x + y * y).sqrt();
    p[0] += d * x / r;
    p[1] += d * y / r;
    let wall = wall
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Two equal tubes crossing at right angles, their walls written as NURBS (PF907; the pin's
/// `crossed_lofted_tubes`, #1615): each is read as the cylinder it is, and the closed form
/// gives the ellipses, whichever of the two is a net. Against the closed forms of the
/// analytic pair: `16 r^3 / 3` in common.
#[test]
fn equal_tubes_written_as_nurbs_cross_in_ellipses() {
    let doc = Document::default();
    // A cylinder's u is an arc's length, so a radius other than 1 is not its angle.
    for r in [1.0, 10.0] {
        let h = 6.0 * r;
        let a = cyl([0.0, 0.0, -2.0 * r], Z, X, r, h, doc);
        let b = cyl([-4.0 * r, 0.0, 0.0], X, Z, r, h, doc);
        let (can, both) = (PI * r * r * h, 16.0 * r * r * r / 3.0);
        for (what, a, b) in [
            ("both", curved(&a), curved(&b)),
            ("the first", curved(&a), b.clone()),
            ("the second", a.clone(), curved(&b)),
            ("turned about", curved(&b), curved(&a)),
        ] {
            for (op, want) in [
                (BooleanOp::Union, 2.0 * can - both),
                (BooleanOp::Subtract, can - both),
                (BooleanOp::Intersect, both),
            ] {
                let body = run(&a, &b, op, doc).unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"));
                checked(&body);
                let v = volume(&body).unwrap();
                assert!(
                    (v - want).abs() <= 1e-6 * want,
                    "{what} {op:?}: {v} want {want}"
                );
            }
        }
    }
}

/// A wall is read as a cylinder only where the whole of it is proved within half the
/// resolution's zone of one: an equal tube whose wall is pushed out by a little more than
/// that at one point, so that a cylinder between still is, crosses in ellipses as before, and
/// each edge made on it records the wall's distance from the cylinder; pushed out further,
/// the pair is the general intersector's, which traces it through the tangency since its
/// edge touches are decided (PF1256 part 2): the union is within the dent's bound of the
/// closed form, and the full check finds nothing wrong.
#[test]
fn a_tube_is_read_as_a_cylinder_up_to_half_the_zone() {
    let doc = Document::default();
    let (r, h) = (1.0, 8.0);
    let a = cyl([0.0, 0.0, -2.0], Z, X, r, h, doc);
    let b = curved(&cyl([-4.0, 0.0, 0.0], X, Z, r, h, doc));
    let (can, both) = (PI * r * r * h, 16.0 * r * r * r / 3.0);
    let half = 0.5 * doc.resolution().zone().mm();
    for inside in [true, false] {
        let d = half * if inside { 1.2 } else { 1.5 };
        let dent = dented(&a, d);
        for (first, (a, b)) in [(true, (&dent, &b)), (false, (&b, &dent))] {
            match run(a, b, BooleanOp::Union, doc) {
                Ok(body) if inside => {
                    checked(&body);
                    let (v, want) = (volume(&body).unwrap(), 2.0 * can - both);
                    assert!((v - want).abs() <= 1e-6 * want, "{v} want {want}");
                    let worst = body
                        .edges()
                        .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
                        .fold(0.0, f64::max);
                    assert!(
                        worst > 0.25 * d && worst <= 2.0 * half,
                        "an edge records {worst} for a wall {d} out"
                    );
                }
                Ok(body) => {
                    checked(&body);
                    let (v, want) = (volume(&body).unwrap(), 2.0 * can - both);
                    // the dent moves the wall by at most `d` (one control point moved `d`,
                    // its basis at most 1), so the union's volume moves by at most `d`
                    // times the wall's area
                    let bound = d * 2.0 * PI * r * h + 1e-9 * want;
                    assert!((v - want).abs() <= bound, "{v} want {want} within {bound}");
                    // The full check finds nothing wrong and leaves nothing undecided: the four
                    // pairs of the wall and the other tube's faces meeting at the two tangency
                    // points are traced through them, each a common tangency of crossing kind
                    // the intersector proves inside its node squares (row PF2513; before, it
                    // refused each there, a contact within the coincidence: G-25). Asked in one
                    // order only: it takes about 50 s.
                    if first {
                        let found = full_found(&body);
                        assert!(found.list.is_empty(), "{:?}", found.list);
                        assert!(found.undecided.is_empty(), "{:?}", found.undecided);
                    }
                }
                other => panic!("{d}: {other:?}"),
            }
        }
    }
}

/// `body` with its wall whose outward normal is `z` written as a NURBS, pushed out by `d`
/// at its middle: its rim is where it was.
fn bulged(body: &Brep, d: f64) -> Brep {
    let top = |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z > 0.5);
    let body = twin(body, top);
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    if d == 0.0 {
        return body;
    }
    let dom = wall.domain();
    let wall = wall
        .insert_knot(ParamAxis::U, 0.5 * (dom.x_min() + dom.x_max()), 1)
        .unwrap()
        .insert_knot(ParamAxis::V, 0.5 * (dom.y_min() + dom.y_max()), 1)
        .unwrap();
    let mut points = wall.points().points().to_vec();
    assert_eq!(points.len(), 9, "a bilinear wall cut once each way");
    points[4][2] += d;
    let wall = wall.with_points(Net::new(3, 3, points).unwrap()).unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A block's top written as a NURBS is read as the plane it is (PF907; the pin's
/// `sweep_wall_round_rounded_rectangle_rim`, #5037): a block sunk flush with it, whose top is
/// in the same plane and faces the same way, and one standing on it, whose foot is in the
/// plane and faces it. Either order, with the volumes in closed form.
#[test]
fn blocks_flush_with_a_flat_nurbs_top_are_built() {
    let doc = Document::default();
    let half = 0.5 * doc.resolution().zone().mm();
    let block = cuboid([0.0; 3], [4.0; 3], doc);
    let flush = cuboid([2.0, 1.0, 1.0], [6.0, 3.0, 4.0], doc);
    let on = cuboid([1.0, 1.0, 4.0], [3.0, 3.0, 6.0], doc);
    // A bulge is read while the plane nearest the wall stays within half the zone of it, so
    // up to the whole zone; a block standing on the bulge's top stops a little sooner. Past
    // that, the pin refuses the flush block's walls where they meet the bulge; scx traces the
    // crossing node there in either order (PF1148) and the union is the block's 76 and the
    // whole bulge (4 d, above the flush top). The block standing
    // on it meets the bulge along its foot's sides only, lying in its plane, which the pin's
    // boundary step takes (PF907 group 2); the pin then refuses the bulge under its foot as a
    // thin wall, where scx proves the bulge lies on the foot's plane within the coincidence
    // (PF686) and shares the region, so union and cut are built as within the zone.
    for (what, b, volumes, inside, outside) in [
        ("flush", &flush, [76.0, 52.0, 12.0], 1.98, 2.02),
        ("on", &on, [72.0, 64.0, 0.0], 1.3, 1.4),
    ] {
        for d in [0.0, inside * half] {
            let a = bulged(&block, d);
            for (op, want) in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .zip(volumes)
            {
                for (x, y) in [(&a, b), (b, &a)] {
                    let want = match op {
                        BooleanOp::Subtract if core::ptr::eq(x, b) => {
                            volume(b).unwrap() - volumes[2]
                        }
                        _ => want,
                    };
                    let body = match run(x, y, op, doc) {
                        Ok(body) => body,
                        // In common the two have the bulge alone, which is thinner than the
                        // resolution and says so.
                        Err(e) if want == 0.0 && d > 0.0 => {
                            assert_eq!(e.name(), "thinner_than_resolution", "{what} {d}: {e:?}");
                            continue;
                        }
                        Err(e) => panic!("{what} {d} {op:?}: {e:?}"),
                    };
                    if want == 0.0 {
                        assert_eq!(body.faces().count(), 0, "{what} {d} {op:?}");
                        continue;
                    }
                    checked(&body);
                    let v = volume(&body).unwrap();
                    assert!(
                        (v - want).abs() <= 1e-9 + 16.0 * d,
                        "{what} {d} {op:?}: {v} want {want}"
                    );
                }
            }
        }
        let a = bulged(&block, outside * half);
        for (x, y) in [(&a, b), (b, &a)] {
            let body = run(x, y, BooleanOp::Union, doc).unwrap();
            checked(&body);
            let v = volume(&body).unwrap();
            let d = outside * half;
            assert!(
                (v - volumes[0]).abs() <= 1e-9 + 16.0 * d,
                "{what}: {v} want {}",
                volumes[0]
            );
        }
    }
}

/// A quarter round, its wall written as NURBS, cut across by a block (PF907): the cylinder
/// its wall is read as runs on round, so the circle the block's foot cuts on it leaves the
/// wall at its rim, and what is past that is no part of the face.
#[test]
fn a_quarter_rounds_wall_ends_at_its_rim() {
    let doc = Document::default();
    let r = 5.0;
    let can = cyl([0.0, 0.0, 0.0], Z, X, r, 4.0, doc);
    let corner = cuboid([0.0, 0.0, -1.0], [9.0, 9.0, 5.0], doc);
    let a = curved(&run(&can, &corner, BooleanOp::Intersect, doc).unwrap());
    let b = cuboid([-7.0, -7.0, 1.0], [7.0, 7.0, 9.0], doc);
    let (whole, both) = (PI * r * r, 0.75 * PI * r * r);
    for (what, a, b, op, want) in [
        ("cut", &a, &b, BooleanOp::Subtract, whole - both),
        ("common", &a, &b, BooleanOp::Intersect, both),
        ("turned", &b, &a, BooleanOp::Intersect, both),
        ("joined", &b, &a, BooleanOp::Union, 1568.0 + whole - both),
        ("sunk", &b, &a, BooleanOp::Subtract, 1568.0 - both),
    ] {
        let body = run(a, b, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// solidcraft#1490 (`sweeps/1490-loft-joined-into-a-window-of-a-wall-that-it-overhangs`, PF907):
/// a wall 2.5 thick with a 30 x 20 window and a loft of 34 x 24 growing to 38 x 28 over 3.5 (the
/// frustum, its flanks written as NURBS, which are read as the planes they are) joined into the
/// window so that it overhangs the wall's faces. A flank's plane runs on past its rim, so where
/// the wall's faces cut it the curves leave the flank at its rim: a point past that is no
/// part of the face. (This body passes without the rule too: the flanks are the planes' exact
/// images, whose rims the planes' own faces hold; only the corpus rows hold the rule, TG74.)
///
/// The volume is the wall, 2.5 x 60 x 40, and the loft outside it: its section is larger than the
/// window at every depth, so the window is filled and the overhang is the two strips of the loft,
/// `x` from -0.5 to 0 and from 2.5 to 3, each section `w h` growing at `k` a unit.
#[test]
fn a_loft_overhanging_the_window_it_is_joined_into_is_built() {
    let doc = Document::default();
    let walled = |thick: f64| {
        let slab = cuboid([0.0, -30.0, -20.0], [thick, 30.0, 20.0], doc);
        let window = cuboid([-1.0, -15.0, -10.0], [thick + 1.0, 15.0, 10.0], doc);
        run(&slab, &window, BooleanOp::Subtract, doc).unwrap()
    };
    // The loft: the slab from x = -0.5 to 3, cut by the four flanks, each a block with a face on
    // its plane (each growing 2 over 3.5 a side, from 17 and 12 from the axis).
    let s: f64 = 2.0 / 3.5;
    let n = (1.0 + s * s).sqrt();
    let along = |a: f64, b: f64| [1.0 / n, a / n, b / n];
    // each flank a block with a face on the plane through `p` along `x`, `z` along its length
    // across the slab: a long, deep and wide one, so that the slab lies in it
    let flank = |p: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let o = [0, 1, 2].map(|i| p[i] - 1000.0 * x[i]);
        made::block(&frame(o, z, x), [2000.0, 200.0, 200.0].map(mm), &doc)
            .unwrap()
            .body
    };
    let flanks = [
        flank([-0.5, 17.0, 100.0], [0.0, 0.0, -1.0], along(s, 0.0)),
        flank([-0.5, -17.0, -100.0], Z, along(-s, 0.0)),
        flank([-0.5, -100.0, 12.0], [0.0, 1.0, 0.0], along(0.0, s)),
        flank([-0.5, 100.0, -12.0], [0.0, -1.0, 0.0], along(0.0, -s)),
    ];
    let mut frustum = cuboid([-0.5, -60.0, -60.0], [3.0, 60.0, 60.0], doc);
    for f in &flanks {
        frustum = run(&frustum, f, BooleanOp::Intersect, doc).unwrap();
    }
    // 34 x 24 at the first face, 38 x 28 at the last
    let k = 4.0 / 3.5;
    let strips = |t0: f64, t1: f64| {
        let f = |t: f64| 816.0 * t + 29.0 * k * t * t + k * k * t * t * t / 3.0;
        f(t1) - f(t0)
    };
    let loft = strips(0.0, 3.5);
    // the wall `thick` thick, with the loft's window-filling inside it
    let want = |thick: f64| 2400.0 * thick + strips(0.0, 0.5) + strips(0.5 + thick, 3.5);
    assert!(
        (want(2.5) - 6_938.965_986_394_556).abs() < 1e-9,
        "{}",
        want(2.5)
    );
    let v = volume(&frustum).unwrap();
    assert!((v - loft).abs() <= 1e-9 * loft, "{v} {loft}");
    let mut failed = Vec::new();
    for thick in [1.0, 2.5, 3.0] {
        for netted in [false, true] {
            let wall = walled(thick);
            let wall = if netted { all(&wall) } else { wall };
            for (what, a, b) in [
                ("loft first", all(&frustum), wall.clone()),
                ("wall first", wall.clone(), all(&frustum)),
            ] {
                let what = format!("{what}, wall {thick} thick, written as a net {netted}");
                let want = want(thick);
                match run(&a, &b, BooleanOp::Union, doc) {
                    Err(e) => failed.push(format!("{what}: {e:?}")),
                    Ok(joined) => {
                        checked(&joined);
                        let v = volume(&joined).unwrap();
                        if (v - want).abs() > 1e-9 * want {
                            failed.push(format!("{what}: {v} want {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A quarter of the cylinder of radius `r` about the axis `z` through the origin, from `lo`
/// to `hi` along it and from `x` round.
fn quarter(r: f64, [lo, hi]: [f64; 2], z: [f64; 3], x: [f64; 3], doc: Document) -> Brep {
    let at = |h: f64| z.map(|c| c * h);
    let can = cyl(at(lo), z, x, r, hi - lo, doc);
    let size = [2.0 * r, 2.0 * r, hi - lo + 2.0].map(mm);
    let corner = made::block(&frame(at(lo - 1.0), z, x), size, &doc)
        .unwrap()
        .body;
    run(&can, &corner, BooleanOp::Intersect, doc).unwrap()
}

/// Two quarter rounds on one axis, their walls parts of one cylinder (PF907; the pin's
/// `sweep_cut_groove_round_rounded_pocket_wall`, #4305, where a groove's round runs along a
/// pocket's corner): the walls are coincident where they overlap, whichever of them is a net
/// and wherever the second starts on the first.
#[test]
fn quarter_rounds_on_one_cylinder_are_built() {
    let doc = Document::default();
    let r = 5.0;
    let sector = |angle: f64, h: f64| 0.5 * r * r * angle * h;
    let long = quarter(r, [0.0, 6.0], Z, X, doc);
    for (turn, lo, hi) in [
        (0.0, 2.0, 4.0),
        (0.0, 0.0, 6.0),
        (0.5, 2.0, 4.0),
        (0.5, 0.0, 6.0),
        (0.5, 2.0, 8.0),
    ] {
        let (sin, cos) = fmath::sin_cos(turn);
        let short = quarter(r, [lo, hi], Z, [cos, sin, 0.0], doc);
        let both = sector(0.5 * PI - turn, f64::min(hi, 6.0) - lo);
        let (vl, vs) = (sector(0.5 * PI, 6.0), sector(0.5 * PI, hi - lo));
        for (what, a, b, va) in [
            ("both", curved(&long), curved(&short), vl),
            ("the long", curved(&long), short.clone(), vl),
            ("the short", long.clone(), curved(&short), vl),
            ("turned about", curved(&short), curved(&long), vs),
        ] {
            for (op, want) in [
                (BooleanOp::Union, vl + vs - both),
                (BooleanOp::Subtract, va - both),
                (BooleanOp::Intersect, both),
            ] {
                let what = format!("{what} {turn} {lo} {hi} {op:?}");
                let body = run(&a, &b, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                if want < 1e-9 {
                    assert_eq!(body.faces().count(), 0, "{what}");
                    continue;
                }
                if turn > 0.0 && op == BooleanOp::Union {
                    // Past the other's rim each wall goes on along its own cylinder: a net
                    // beside the cylinder it is, which the full check's intersector leaves
                    // undecided.
                    checked(&body);
                } else {
                    full(&body);
                }
                let v = volume(&body).unwrap();
                assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} want {want}");
            }
        }
    }
}

/// `body`, a quarter round about the axis `z` through the origin, its wall written as a NURBS
/// and pushed out by `d` at its middle (in by `-d`): its rim is where it was. With it, the
/// wall's proved distance from the cylinder it is read as.
fn swollen(body: &Brep, z: [f64; 3], d: f64) -> (Brep, f64) {
    let body = curved(body);
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    let dom = wall.domain();
    let wall = wall
        .insert_knot(ParamAxis::V, 0.5 * (dom.y_min() + dom.y_max()), 1)
        .unwrap();
    let mut points = wall.points().points().to_vec();
    assert_eq!(points.len(), 9, "a quarter's wall cut once along it");
    // The middle point of a quarter's arc, of weight `w`, carries `w / (1 + w)` of its middle.
    let w = 0.5_f64.sqrt();
    let p = &mut points[4];
    let along = p.iter().zip(z).map(|(p, z)| p * z).sum::<f64>();
    let out = [0, 1, 2].map(|i| p[i] - along * z[i]);
    let by = d * (1.0 + w) / w / Vec3::new(out[0], out[1], out[2]).length();
    for (x, o) in p.iter_mut().zip(out) {
        *x += by * o;
    }
    let wall = wall.with_points(Net::new(3, 3, points).unwrap()).unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    let body = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let most = Accuracy::new(Document::default().resolution().approx()).unwrap();
    let gap = scx_bodyq::face_surface(&body, id)
        .unwrap()
        .recognized(most, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap()
        .deviation
        .mm();
    (body, gap)
}

/// A film between a net's wall and the cylinder it is read as one with is no solid up to the
/// wall's proved distance from that cylinder, and one past it is refused as before (`PF907b`,
/// #4305): a short quarter round less a long one, the first's wall standing off the second's
/// by `share` of the distance at its middle, whichever of the two is the net.
#[test]
fn a_film_as_thick_as_a_net_is_proved_is_no_solid() {
    let doc = Document::default();
    let (r, d) = (5.0, 3e-6);
    let zone = doc.resolution().zone().mm();
    let sector = |r: f64, h: f64| 0.25 * PI * r * r * h;
    let (short, long) = ([2.0, 4.0], [0.0, 6.0]);
    for (z, x) in [(Z, X), ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0])] {
        for net_first in [true, false] {
            let ([of_net, of_exact], sign) = if net_first {
                ([short, long], 1.0)
            } else {
                ([long, short], -1.0)
            };
            let (net, gap) = swollen(&quarter(r, of_net, z, x, doc), z, sign * d);
            assert!(gap > 0.5 * d && gap <= 0.5 * zone, "{gap}");
            for (share, lost) in [(0.5, false), (0.99, false), (1.01, true), (1.2, true)] {
                let what = format!("net first {net_first}, {share} of {gap}");
                let by = r + sign * (d - share * gap);
                let exact = quarter(by, of_exact, z, x, doc);
                let (a, b) = if net_first {
                    (&net, &exact)
                } else {
                    (&exact, &net)
                };
                match run(a, b, BooleanOp::Subtract, doc) {
                    Ok(body) if !lost => assert_eq!(body.faces().count(), 0, "{what}"),
                    Err(e) if lost => assert_eq!(e.name(), "thinner_than_resolution", "{what}"),
                    other => panic!("{what}: {:?}", other.map(|b| b.faces().count())),
                }
                // Nothing is lost of the others: the long one, what is left of it and the short
                // one, each within the film and the wall's distance over the wall's area.
                for (op, x, y, want) in [
                    (BooleanOp::Union, a, b, sector(r, 6.0)),
                    (BooleanOp::Intersect, b, a, sector(r, 2.0)),
                    (BooleanOp::Subtract, b, a, sector(r, 4.0)),
                ] {
                    let body =
                        run(x, y, op, doc).unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"));
                    full(&body);
                    let v = volume(&body).unwrap();
                    let wall = 0.5 * PI * r * 6.0;
                    assert!(
                        (v - want).abs() <= wall * (d + gap),
                        "{what} {op:?}: {v} want {want}"
                    );
                    // What an edge records (the zone where it records less) covers the distance.
                    for e in body.edges() {
                        let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
                        assert!(acc.max(zone) >= gap, "{what} {op:?}: {acc}");
                    }
                }
            }
        }
    }
}

/// A plane through a body whose wall is a NURBS face (TG16, `LP3-C`): the section regions
/// and the planar faces are read as for the analytic body. A 2 mm radius, 4 mm tall
/// cylinder with its wall the NURBS image of the cylinder: z = 1.5 cuts a disc of area
/// `pi r^2`, a slant `theta` from the axis cuts `pi r^2 / cos(theta)`, a plane through the
/// axis the rectangle `2 r x h`, and the caps (planes) are the faces on z = 0 and z = 4.
#[test]
fn a_plane_section_of_a_nurbs_wall_is_read_by_its_closed_form() {
    let doc = Document::default();
    let (r, h) = (2.0, 4.0);
    let body = curved(&cyl([0.0; 3], Z, X, r, h, doc));
    assert!(
        body.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    let at = |o: [f64; 3], n: [f64; 3]| {
        let mut scratch = Scratch::new();
        let (stop, settings) = (Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        plane_section_regions(&body, &Plane::new(frame(o, n, [1.0, 0.0, 0.0])), &mut cx)
    };
    let flat = at([0.0, 0.0, 1.5], Z).unwrap();
    assert_eq!(flat.len(), 1);
    assert!((flat[0].area() - PI * r * r).abs() < 1e-9 * PI * r * r);
    assert!(flat[0].holes().is_empty());
    let theta = 0.3_f64;
    let slant = at([0.0, 0.0, 2.0], [fmath::sin(theta), 0.0, fmath::cos(theta)]).unwrap();
    assert_eq!(slant.len(), 1);
    let want = PI * r * r / fmath::cos(theta);
    assert!((slant[0].area() - want).abs() < 1e-9 * want);
    let along = at([0.0; 3], [0.0, 1.0, 0.0]).unwrap();
    assert_eq!(along.len(), 1);
    assert!((along[0].area() - 2.0 * r * h).abs() < 1e-9 * 2.0 * r * h);
    for z in [0.0, h] {
        let caps = planar_faces_on(
            &body,
            &Plane::new(frame([0.0, 0.0, z], Z, X)),
            body.resolution(),
        )
        .unwrap();
        assert_eq!(caps.len(), 1, "z = {z}");
        assert!((caps[0].region.area() - PI * r * r).abs() < 1e-9 * PI * r * r);
        let out = caps[0].outward.unwrap();
        assert!((out.z - if z == 0.0 { -1.0 } else { 1.0 }).abs() < 1e-15);
    }
}

/// `PF1735`: a cut square across a NURBS cylinder's whole wall (its net round a whole turn,
/// the seam columns a few ulps apart) is the generator's section, a closed loop with no
/// vertex on it. It was read as an open curve whose two ends were one cut, dropped whole as a
/// stub, so the slab's intersection kept the whole cylinder. Square and slanted cuts keep the
/// part below: `pi r^2 z` and, through the axis at mid height, half the cylinder.
#[test]
fn a_cut_across_a_whole_nurbs_wall_keeps_the_part_below() {
    let doc = Document::default();
    let (r, h) = (2.0, 4.0);
    let body = curved(&cyl([0.0; 3], Z, X, r, h, doc));
    let flat = run(
        &body,
        &cuboid([-5.0, -5.0, -1.0], [5.0, 5.0, 1.5], doc),
        BooleanOp::Intersect,
        doc,
    )
    .unwrap();
    checked(&flat);
    let want = PI * r * r * 1.5;
    let got = volume(&flat).unwrap();
    assert!((got - want).abs() < 1e-8 * want, "{got} vs {want}");
    let theta = 0.3_f64;
    let tilt = frame(
        [0.0, 0.0, 2.0],
        [fmath::sin(theta), 0.0, fmath::cos(theta)],
        [1.0, 0.0, 0.0],
    );
    let slab = made::block(
        &Frame::new(
            tilt.to_world(Point3::new(-5.0, -5.0, -6.0)),
            *tilt.z(),
            *tilt.x(),
        )
        .unwrap(),
        [10.0, 10.0, 6.0].map(mm),
        &doc,
    )
    .unwrap()
    .body;
    let slant = run(&body, &slab, BooleanOp::Intersect, doc).unwrap();
    checked(&slant);
    let want = PI * r * r * 2.0;
    let got = volume(&slant).unwrap();
    assert!((got - want).abs() < 1e-8 * want, "{got} vs {want}");
}

/// `N1c` (TG51): the two halves of one traced cut, joined again. A tube of radius 10 and one of
/// radius 6 cross at right angles, both walls NURBS images of their cylinders (the two make a
/// cut of unlike radii, as `own_edge`'s unit test reads it). The tube less the crossing one and
/// the part of the tube inside it each carry the same traced edges, as two nets' boundary; their
/// union is the whole tube, of volume `pi r^2 h`, in either order.
#[test]
fn the_two_halves_of_one_traced_cut_join_into_the_whole() {
    let doc = Document::default();
    let (r, h) = (10.0, 40.0);
    let a = cyl([0.0, 0.0, -20.0], Z, X, r, h, doc);
    let b = cyl([-20.0, 0.0, 0.0], X, Z, 6.0, 40.0, doc);
    let (na, nb) = (curved(&a), curved(&b));
    let rest = run(&na, &nb, BooleanOp::Subtract, doc).unwrap();
    let core = run(&na, &nb, BooleanOp::Intersect, doc).unwrap();
    checked(&rest);
    checked(&core);
    let whole = PI * r * r * h;
    for (p, q) in [(&rest, &core), (&core, &rest)] {
        let got = run(p, q, BooleanOp::Union, doc).unwrap();
        checked(&got);
        let v = volume(&got).unwrap();
        assert!((v - whole).abs() <= 1e-8 * whole, "{v} want {whole}");
    }
}

/// `PF1741`: the cut of [`a_cut_across_a_whole_nurbs_wall_keeps_the_part_below`] on a wall
/// whose net is open by a hair at its seam (its last column `gap` out from its first, more
/// than the rounding `PF1735` closes the carried section within, but inside the reach). The
/// carried section's ends then stand `gap` apart, both at the one cut at the seam: the generic
/// guard of stage 4 reads it as a loop, never as a stub dropped whole (main kept the whole
/// cylinder). The part below is `pi r^2 z`, as for the closed wall.
#[test]
fn a_cut_across_a_nurbs_wall_open_by_a_hair_keeps_the_part_below() {
    let doc = Document::default();
    let (r, h) = (2.0, 4.0);
    let body = open_by_a_hair(r, h, 1e-8, doc);
    let flat = run(
        &body,
        &cuboid([-5.0, -5.0, -1.0], [5.0, 5.0, 1.5], doc),
        BooleanOp::Intersect,
        doc,
    )
    .unwrap();
    checked(&flat);
    let want = PI * r * r * 1.5;
    let got = volume(&flat).unwrap();
    assert!((got - want).abs() < 1e-8 * want, "{got} vs {want}");
}

/// `PF1754`: the plane section of the wall open by a hair of
/// [`a_cut_across_a_nurbs_wall_open_by_a_hair_keeps_the_part_below`] is the disc, as the pin
/// gives it (one region, 12.566325 at its 1e-6). The section closes the carried loop
/// (`PF1741`) and cuts it at its first control point, a few ulps past its domain's start: that
/// cut is the start, so the edge's interval is the curve's domain and its reader takes the
/// whole turn as one circle. It ran 2e-14 past the domain's end, which no reader restricts
/// to (`PlanarEdge`; before `PF1741` the loop was dropped and the section was empty). The
/// disc's area is `pi r^2` within the arc the moved seam sweeps, `2 pi r gap` (truth: the
/// wall lies within `gap` of the cylinder).
#[test]
fn the_plane_section_of_a_nurbs_wall_open_by_a_hair_is_the_disc() {
    let doc = Document::default();
    let (r, h, gap) = (2.0, 4.0, 1e-8);
    let body = open_by_a_hair(r, h, gap, doc);
    let mut scratch = Scratch::new();
    let (stop, settings) = (Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let plane = Plane::new(frame([0.0, 0.0, 1.5], Z, X));
    // Every section edge's interval lies in its curve's domain.
    let sheet = section(&body, &Surface::Plane(plane), &mut cx)
        .unwrap()
        .body;
    assert_eq!(sheet.faces().len(), 1);
    for e in sheet.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            interval,
        } = e.shape()
        {
            let d = n.domain();
            assert!(
                d.min() <= interval.min() && interval.max() <= d.max(),
                "{interval:?} {d:?}"
            );
        }
    }
    let got = plane_section_regions(&body, &plane, &mut cx).unwrap();
    assert_eq!(got.len(), 1);
    assert!(got[0].holes().is_empty());
    let want = PI * r * r;
    let area = got[0].area();
    assert!(
        (area - want).abs() <= 2.0 * PI * r * gap,
        "{area} vs {want}"
    );
}

/// A NURBS cylinder of radius `r` and height `h` on z (as [`curved`] makes it) whose wall's
/// net is open by `gap` at its seam: the last row (u at its end) pushed out along `x`
/// (`PF1741`, `PF1754`).
fn open_by_a_hair(r: f64, h: f64, gap: f64, doc: Document) -> Brep {
    let body = curved(&cyl([0.0; 3], Z, X, r, h, doc));
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    let net = wall.points();
    let rows = net.rows().len();
    let cols = net.points().len() / rows;
    let mut points = net.points().to_vec();
    // The seam at `+x`: its last row (u at its end) pushed out along `x`.
    for p in &mut points[(rows - 1) * cols..] {
        assert!((p[0] - r).abs() < 1e-12 && p[1].abs() < 1e-12, "{p:?}");
        p[0] += gap;
    }
    let wall = wall
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A can whose wall is written as a NURBS (read as the cylinder it is, PF907), and a block
/// whose long edges pierce the wall away from its net's knots: stage 2 reads the wall as the
/// cylinder too, each hit's uv the net's foot there (PF2242). The block keeps `|y| <= r / 2`,
/// `x >= 0` of the can between its two floors, `(r^2 (sqrt(3) / 4 + pi / 6)) (h - 2)` in
/// closed form; in either order.
#[test]
fn edges_piercing_a_wall_read_as_a_cylinder_meet_it_on_its_net() {
    let doc = Document::default();
    let (r, h) = (3.0, 6.0);
    let can = curved(&cyl([0.0; 3], Z, X, r, h, doc));
    let block = cuboid([0.0, -0.5 * r, 1.0], [2.0 * r, 0.5 * r, h - 1.0], doc);
    let both = r * r * (3.0_f64.sqrt() / 4.0 + PI / 6.0) * (h - 2.0);
    let whole = PI * r * r * h;
    for (what, a, b, op, want) in [
        ("common", &can, &block, BooleanOp::Intersect, both),
        ("turned", &block, &can, BooleanOp::Intersect, both),
        ("cut", &can, &block, BooleanOp::Subtract, whole - both),
    ] {
        let body = run(a, b, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// A can whose wall is a NURBS net over a whole turn (read as the cylinder it is, PF907)
/// against a block with a bore of the same radius, the wall and the bore coincident (opposite
/// sense, as the bore of pt-2140 and the twisted tool wall it holds; PF2538) or the can
/// against an analytic can, its walls coincident in the same sense: the coincident pair is
/// placed (as a polygon walked into the net, or by points inside both faces) and the
/// results are the closed forms, in either order.
#[test]
fn a_whole_turn_net_coincident_with_a_bore_or_a_wall_meets_it_in_closed_form() {
    let doc = Document::default();
    let (r, h) = (2.0, 5.0);
    let block = cuboid([-2.0 * r, -2.0 * r, 0.0], [2.0 * r, 2.0 * r, h], doc);
    let holed = run(
        &block,
        &cyl([0.0; 3], Z, X, r, h, doc),
        BooleanOp::Subtract,
        doc,
    )
    .unwrap();
    let can = curved(&cyl([0.0; 3], Z, X, r, h, doc));
    let low = cyl([0.0, 0.0, -1.0], Z, X, r, 0.5 * h + 1.0, doc);
    let (cube, disc) = (16.0 * r * r * h, PI * r * r);
    for (what, a, b, op, want) in [
        ("fills", &holed, &can, BooleanOp::Union, cube),
        ("fills turned", &can, &holed, BooleanOp::Union, cube),
        ("meets nothing", &holed, &can, BooleanOp::Intersect, 0.0),
        ("half", &can, &low, BooleanOp::Intersect, 0.5 * h * disc),
        (
            "half turned",
            &low,
            &can,
            BooleanOp::Intersect,
            0.5 * h * disc,
        ),
        ("top", &can, &low, BooleanOp::Subtract, 0.5 * h * disc),
    ] {
        let body = run(a, b, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        if want == 0.0 {
            assert_eq!(body.faces().count(), 0, "{what}");
            continue;
        }
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// Half a can (`x <= 0`), its wall written as a NURBS net over half a turn (read as the
/// cylinder it is, PF907, over the whole turn), and a block through it whose long edges cross
/// the wall at `x = -sqrt(r^2 - 1)` and the cylinder read on its far side at `+sqrt(r^2 - 1)`,
/// where the net is not: that hit is no point of the wall and is dropped (pt-9feda7b8, PF2242).
/// The union is the half can and the block less their common part,
/// `2 (sqrt(r^2 - 1) + r^2 asin(1 / r))` over the block's height 2; in either order.
#[test]
fn an_edge_meeting_a_half_turn_net_read_as_a_cylinder_on_its_far_side_meets_only_the_wall() {
    let doc = Document::default();
    let (r, h) = (3.0, 6.0);
    let half = run(
        &cyl([0.0; 3], Z, X, r, h, doc),
        &cuboid([0.0, -r - 1.0, -1.0], [r + 1.0, r + 1.0, h + 1.0], doc),
        BooleanOp::Subtract,
        doc,
    )
    .unwrap();
    let half = curved(&half);
    assert!(
        half.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_))),
        "the wall is a net"
    );
    let block = cuboid([-5.0, -1.0, 2.0], [5.0, 1.0, 4.0], doc);
    let common = 2.0 * ((r * r - 1.0_f64).sqrt() + r * r * fmath::asin(1.0 / r));
    let want = 0.5 * PI * r * r * h + 40.0 - common;
    for (what, a, b) in [("union", &half, &block), ("turned", &block, &half)] {
        let body = run(a, b, BooleanOp::Union, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// PF2242 open item: an edge lying on a half-turn net's read cylinder all the way round (a
/// coaxial can's rim) lies on the net only over the net's half; the span on the far half is
/// no part of the face. Closed-form volumes every way.
#[test]
fn a_rim_lying_on_a_half_turn_net_read_round_its_whole_turn_spans_only_the_wall() {
    let doc = Document::default();
    let (r, h) = (3.0, 6.0);
    let half = run(
        &cyl([0.0; 3], Z, X, r, h, doc),
        &cuboid([0.0, -r - 1.0, -1.0], [r + 1.0, r + 1.0, h + 1.0], doc),
        BooleanOp::Subtract,
        doc,
    )
    .unwrap();
    let half = curved(&half);
    assert!(
        half.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_))),
        "the wall is a net"
    );
    // A whole can on the same axis and radius, from z 2 to 8: its rim at z 2 lies on the
    // net's read cylinder all the way round, on the net over half of it.
    let can = cyl([0.0, 0.0, 2.0], Z, X, r, 6.0, doc);
    // Half the can (3 a), the can (6 a), their common part (half of z 2..6: 2 a).
    let a = PI * r * r;
    let union = a * (h / 2.0 + 6.0 - 2.0);
    for (what, x, y, op, want) in [
        ("union", &half, &can, BooleanOp::Union, union),
        ("turned union", &can, &half, BooleanOp::Union, union),
        ("common", &half, &can, BooleanOp::Intersect, a * 2.0),
        ("cut", &half, &can, BooleanOp::Subtract, a * 1.0),
        ("turned cut", &can, &half, BooleanOp::Subtract, a * 4.0),
    ] {
        let body = run(x, y, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// PF3166 (SolidCraft's weld tack, a regression since PF2813): a unit ball taken by a
/// reflected affine to an ellipsoid is a net whose poles are collapsed sides, and here
/// the poles lie on the cutting planes (z = 0). A traced loop that meets the pole there
/// meets its pole's line only between where it arrives and leaves, written so (no jump along
/// the side); each cut builds at its closed-form volume (the pin's too). SolidCraft's cut
/// (one side) is Full-clean. Both sides and the half dome leave Full's face pair of the net
/// and the plane through its poles undecided (an SSI the check's survey does not resolve,
/// row PF3166 follow-up; at gate 729 both sides was undecided too, the half clean), with no
/// violation.
#[test]
fn a_reflected_ellipsoid_cut_through_its_net_poles_gives_them_edges() {
    let doc = Document::default();
    let (l, r) = (20.0, 20.0 / 2.25);
    let unit = ball([0.0; 3], 1.0, doc);
    // SolidCraft's dome: x to the path (+y) by L/2, y into the part (+z) by r, z to the
    // side (-x) by r: a reflection, so the ball's poles land at x = -+r on z = 0.
    let map = Affine::from_axes(
        Vec3::new(0.0, l / 2.0, 0.0),
        Vec3::new(0.0, 0.0, r),
        Vec3::new(-r, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
    );
    let mut d = unit.edit();
    d.transform(&map, &doc).unwrap();
    let dome = d.finish(&doc).unwrap().0;
    assert!(
        dome.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_))),
        "the reflected ball is a net"
    );
    let (a, b) = (r, l / 2.0);
    let whole = 4.0 / 3.0 * PI * a * b * r;
    // The slab z in [-8, 0] of the ellipsoid, x^2/a^2 + y^2/b^2 + z^2/r^2 <= 1.
    let slab = PI * a * b * (8.0 - 512.0 / (3.0 * r * r));
    let left = cuboid([-50.0, -30.0, -8.0], [0.0, 30.0, 0.0], doc);
    let right = cuboid([0.0, -30.0, -8.0], [50.0, 30.0, 0.0], doc);
    let below = cuboid([-50.0, -30.0, -30.0], [50.0, 30.0, 0.0], doc);
    let once = run(&dome, &left, BooleanOp::Subtract, doc).unwrap();
    let twice = run(&once, &right, BooleanOp::Subtract, doc).unwrap();
    let half = run(&dome, &below, BooleanOp::Subtract, doc).unwrap();
    full(&once);
    for (what, body, want) in [
        ("one side", &once, whole - slab / 2.0),
        ("both sides", &twice, whole - slab),
        ("half a dome", &half, whole / 2.0),
    ] {
        let found = full_found(body);
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        let v = volume(body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}

/// The half-space n.x >= d (n unit) as a block 200 on a side.
fn halfspace(n: [f64; 3], d: f64, doc: Document) -> Brep {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.y.abs() < 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    }
    .cross(n);
    let x = x * (1.0 / x.length());
    let y = n.cross(x);
    let s = 200.0;
    let o = Point3::new(n.x * d, n.y * d, n.z * d) - x * (s / 2.0) - y * (s / 2.0);
    made::block(&Frame::new(o, n, x).unwrap(), [mm(s); 3], &doc)
        .unwrap()
        .body
}

/// The unit ball's ellipsoid image under the linear map whose columns are `cols`.
fn ellipsoid(cols: [[f64; 3]; 3], doc: Document) -> Brep {
    let v = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
    let map = Affine::from_axes(
        v(cols[0]),
        v(cols[1]),
        v(cols[2]),
        Point3::new(0.0, 0.0, 0.0),
    );
    let mut d = ball([0.0; 3], 1.0, doc).edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// What is left of the axis-aligned ellipsoid of semi-axes `s` after the half-space
/// n.x >= d (n unit) is taken away: the whole less the cap past the plane.
fn left_after(s: [f64; 3], n: [f64; 3], d: f64) -> f64 {
    let m = n
        .iter()
        .zip(s)
        .map(|(n, s)| (n * s) * (n * s))
        .sum::<f64>()
        .sqrt();
    let h = (d / m).clamp(-1.0, 1.0);
    let cap = PI * (1.0 - h) * (1.0 - h) * (2.0 + h) / 3.0;
    s[0] * s[1] * s[2] * (4.0 / 3.0 * PI - cap)
}

/// PF3192: a plane tilted through one pole of a net (a ball's NURBS twin, and SolidCraft's
/// reflected weld-tack ellipsoid) ends its section at the pole. The section's pcurve on the
/// net takes the limit of the curve's coordinate along the pole there (the iso line leaving
/// the pole along the curve), not the walk's next sample's, which stood 6e-3 off in `u` and
/// left the fit wobbling into a Full `TrimShape` Sharp at the pole end. Each cut is at its
/// closed-form volume with no Full violation; the twin's is Full-clean. The ellipsoids keep
/// the undecided items they had before (radial order and SSI pairs at the pole, PF3188's
/// family), which this does not reach.
#[test]
fn a_plane_tilted_through_a_net_pole_ends_its_pcurve_at_the_curves_limit() {
    let doc = Document::default();
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    let r = 20.0 / 2.25;
    let twin = all(&ball([0.0; 3], 1.0, doc));
    let weld = ellipsoid([[0.0, 10.0, 0.0], [0.0, 0.0, r], [-r, 0.0, 0.0]], doc);
    let seam_up = ellipsoid([[0.0, 0.0, r], [0.0, 10.0, 0.0], [-r, 0.0, 0.0]], doc);
    let steep = r / 1.04_f64.sqrt();
    let e = [r, 10.0, r];
    for (what, body, axes, n, d, clean) in [
        (
            "twin, y + z through north",
            &twin,
            [1.0; 3],
            [0.0, 1.0, 1.0],
            s2,
            true,
        ),
        (
            "weld, x + z through +x",
            &weld,
            e,
            [1.0, 0.0, 1.0],
            r * s2,
            false,
        ),
        (
            "weld, steep through +x",
            &weld,
            e,
            [1.0, 0.0, 0.2],
            steep,
            false,
        ),
        (
            "seam up, x + y through +x",
            &seam_up,
            e,
            [1.0, 1.0, 0.0],
            r * s2,
            false,
        ),
    ] {
        let n: [f64; 3] = n;
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let n = n.map(|c| c / len);
        let cut = run(body, &halfspace(n, d, doc), BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let found = full_found(&cut);
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        assert!(
            !clean || found.undecided.is_empty(),
            "{what}: {:?}",
            found.undecided
        );
        let (v, want) = (volume(&cut).unwrap(), left_after(axes, n, d));
        assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} want {want}");
    }
}

/// Geometry promotion (row `PF6194`): the union of two blocks' NURBS twins writes its flat
/// NURBS faces as planes (PF4669, the pin's `CopyAndAddAnalytics`) with promotion on; with it
/// disabled every face keeps its net, and the volume is the same, 10^3 + 5 * 6 * 6.
#[test]
fn without_promotion_a_union_of_nurbs_blocks_keeps_its_nets() {
    let doc = Document::default();
    let a = all(&cuboid([0.0; 3], [10.0; 3], doc));
    let b = all(&cuboid([5.0, 2.0, 2.0], [15.0, 8.0, 8.0], doc));
    let union = |disabled: bool| {
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new().with_geometry_promotion_disabled(disabled);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap().body
    };
    let planes = |body: &Brep| {
        body.faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count()
    };
    let (on, off) = (union(false), union(true));
    assert!(planes(&on) > 0, "promotion writes the flat nets as planes");
    assert_eq!(
        planes(&off),
        0,
        "promotion disabled: every face keeps its net"
    );
    let v = scx_mass::volume(
        &off,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 1180.0).abs() < 1e-6, "volume {v}");
}

/// `body` with every use of every face owing `basis` on a stated 2e-6.
fn owing_all(body: &Brep, basis: Basis, doc: Document) -> Brep {
    let mut d = body.edit();
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        let rec = d.face_mut(f).unwrap();
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(2e-6)).unwrap(),
                basis,
            }));
        }
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row PF8524: two blocks that share a wall become one, their sides merged face to face and their
/// long edges joined; each use of the result is of one or two old ones, and owes what they did.
#[test]
fn a_merge_keeps_a_debt_that_states_a_length() {
    let doc = Document::default();
    let made = Basis::Decided {
        owed: Owed::SampledTrace,
    };
    let [a, b] = [0.0, 2.0].map(|x| {
        let block = cuboid([x, 0.0, 0.0], [x + 2.0, 1.0, 1.0], doc);
        owing_all(&block, made, doc)
    });
    let got = run(&a, &b, BooleanOp::Union, doc).unwrap();
    assert_eq!((got.faces().count(), got.edges().count()), (6, 12));
    for u in got.faces().flat_map(|f| f.uses().collect::<Vec<_>>()) {
        assert_eq!(u.bound().map(|r| r.basis), Some(made), "{:?}", u.record());
    }
    assert!((volume(&got).unwrap() - 4.0).abs() < 1e-5);
}

/// Row PF8524: a cut writes the pcurves of a cut face afresh, and each piece of its old boundary
/// still owes what the use it is of owed, on a stated length, whichever operand the face is of and
/// whether it is analytic or a net; the uses of the new edges owe nothing, and the solid is the
/// one with no debt.
#[test]
fn a_cut_keeps_a_debt_that_states_a_length() {
    let doc = Document::default();
    let made = Basis::Decided {
        owed: Owed::SampledTrace,
    };
    let rod = cyl([0.0, 0.0, 0.0], Z, X, 1.0, 2.0, doc);
    let past = cuboid([0.5, -5.0, -5.0], [5.0, 5.0, 5.0], doc);
    let short = cuboid([-5.0, -5.0, -5.0], [0.5, 5.0, 5.0], doc);
    for (what, rod) in [("analytic", rod.clone()), ("net", curved(&rod))] {
        let owing = owing_all(&rod, made, doc);
        let as_a = |r: &Brep| run(r, &past, BooleanOp::Subtract, doc).unwrap();
        let as_b = |r: &Brep| run(&short, r, BooleanOp::Intersect, doc).unwrap();
        for (side, got, bare) in [
            ("a", as_a(&owing), as_a(&rod)),
            ("b", as_b(&owing), as_b(&rod)),
        ] {
            let (mut kept, mut new) = (0, 0);
            for u in got.faces().flat_map(|f| f.uses().collect::<Vec<_>>()) {
                let edge = got.edge(u.record().edge).unwrap();
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    panic!("{what} {side}: a collapsed edge");
                };
                let owes = u.bound().is_some_and(|r| r.basis.owes().is_some());
                if curve.point(interval.mid()).x < 0.5 - 1e-9 {
                    kept += 1;
                    assert_eq!(u.bound().map(|r| r.basis), Some(made), "{what} {side}");
                } else {
                    new += 1;
                    assert!(!owes, "{what} {side}: a new edge's use owes");
                }
            }
            assert!(
                kept >= 4 && new >= 8,
                "{what} {side}: {kept} old, {new} new"
            );
            let (v, want) = (volume(&got).unwrap(), volume(&bare).unwrap());
            assert!(
                (v - want).abs() <= 1e-6 * want,
                "{what} {side}: {v}, {want}"
            );
        }
    }
}

/// Row PF8537: a wall written as a net and dented by less than the zone crosses a leaning plane
/// farther from the ideal section than it stands from its cylinder (twice at 60 degrees, near four
/// times at 75), and the edge states that; along the axis, where only the distance from each face
/// is proved, it claims no more.
#[test]
fn a_dented_wall_states_how_far_a_leaning_plane_crosses_it() {
    use scx_brep::UseGeom;
    use scx_num::cert::{Basis, Claim};
    use scx_nurbs::Approach;
    let doc = Document::default();
    let half = 0.5 * doc.resolution().zone().mm();
    let a = cyl([0.0, 0.0, -8.0], Z, X, 1.0, 16.0, doc);
    let mut cuts = Vec::new();
    for tilt in [0.0_f64, 30.0, 60.0, 75.0] {
        // The block's bottom passes the dent, leaning over by the tilt.
        let (s, c) = fmath::sin_cos(tilt.to_radians());
        let o = [-1.0 - 30.0 * c, -30.0, 30.0 * s];
        cuts.push((Some(tilt), frame(o, [s, 0.0, c], [c, 0.0, -s])));
    }
    for x in [-0.8, -0.9] {
        cuts.push((None, frame([x, -30.0, 30.0], X, [0.0, 0.0, -1.0])));
    }
    for (tilt, at) in cuts {
        let tool = made::block(&at, [mm(60.0); 3], &doc).unwrap().body;
        for net in [false, true] {
            let tool = if net {
                twin(&tool, |_| true)
            } else {
                tool.clone()
            };
            let body = run(&dented(&a, 0.6 * half), &tool, BooleanOp::Subtract, doc).unwrap();
            let mut seen = 0;
            for e in body.edges() {
                let (EdgeShape::Curve { curve, interval }, Some(r)) = (e.shape(), e.accuracy())
                else {
                    continue;
                };
                let on: Vec<_> = body
                    .faces()
                    .flat_map(|f| f.uses().map(move |u| (f, u)))
                    .filter(|(_, u)| u.record().edge == e.id())
                    .collect();
                let [(f, _), (g, _)] = on[..] else { continue };
                if f.id() == g.id() {
                    continue;
                }
                let Basis::Certified(cert) = r.basis else {
                    continue;
                };
                // Off each face, and off the crossing of the two faces' tangent planes there.
                let (mut each, mut far) = (0.0_f64, 0.0_f64);
                for k in 0..=256 {
                    let t = interval.min() + interval.length() * f64::from(k) / 256.0;
                    let [(n, a), (m, b)] = [on[0], on[1]].map(|(f, u)| {
                        let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
                            panic!("no pcurve");
                        };
                        let at = image.point(t);
                        let n = f.surface().normal(at, [Approach::Above; 2]).unwrap();
                        let n = n.as_vec();
                        (n, (curve.point(t) - f.surface().point(at)).dot(n))
                    });
                    each = each.max(a.abs()).max(b.abs());
                    let d = (a * a + b * b - 2.0 * a * b * n.dot(m)).max(0.0).sqrt();
                    far = far.max(d / n.cross(m).length());
                }
                let acc = r.acc.length().mm() * 1.001 + 1e-12;
                let tag = format!("{tilt:?} net {net} {:?}: {each:e} {far:e} {r:?}", e.id());
                assert!(each <= acc, "{tag}");
                if tilt.is_some() || cert.claim == Claim::CurveToIntersection {
                    assert!(far <= acc, "{tag}");
                }
                seen += usize::from(each > 1e-6);
            }
            // Along the axis a curve may be traced on the net itself, to less than the dent.
            assert!(seen > 0 || tilt.is_none(), "{tilt:?} net {net}");
        }
    }
}

/// How far `e` is from the crossing of its two faces in `body`, at most, to first order in its
/// distances from them on their images of it.
fn off_crossing(body: &Brep, e: scx_brep::EdgeId) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let on: Vec<_> = body
        .faces()
        .flat_map(|f| f.uses().map(move |u| (f, u)))
        .filter(|(_, u)| u.record().edge == e)
        .collect();
    let mut most = 0.0_f64;
    for k in 0..=64 {
        let t = interval.min() + interval.length() * f64::from(k) / 64.0;
        let off: Vec<_> = on
            .iter()
            .filter_map(|(f, u)| {
                let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
                    return None;
                };
                let at = image.point(t);
                let n = f.surface().normal(at, [Approach::Above; 2])?.as_vec();
                Some((n, (curve.point(t) - f.surface().point(at)).dot(n)))
            })
            .collect();
        let [(n, a), (m, b)] = off[..] else {
            return None;
        };
        let sin = n.cross(m).length();
        most = most.max((a * a + b * b - 2.0 * a * b * n.dot(m)).max(0.0).sqrt() / sin);
    }
    Some(most)
}

/// Every edge of `body` that states a length is no farther from its faces' crossing than that; how
/// far the farthest of them is, and what it states.
fn stated_and_off(body: &Brep, what: &str) -> [f64; 2] {
    let mut most = [0.0; 2];
    for e in body.edges() {
        let Some(states) = e.accuracy().and_then(Recorded::stated) else {
            continue;
        };
        let (states, is) = (states.length().mm(), off_crossing(body, e.id()).unwrap());
        assert!(
            is <= states,
            "{what}: {:?} is {is:e} off and states {states:e}",
            e.id()
        );
        if states > most[1] {
            most = [is, states];
        }
    }
    most
}

/// Row `PF8483`: a tube through a slab's top, its wall pushed out by up to `dent` where the top,
/// bowed by `bow`, meets it. The Boolean reads the wall as a cylinder and the top as a plane, and
/// their circle is off the faces' own crossing by both distances at once, which the edge states:
/// it stated the larger, `3.92e-6` for `5.35e-6`.
#[test]
fn a_tube_through_a_bowed_top_states_its_distance_from_their_crossing() {
    let doc = Document::default();
    for (dent, bow) in [(5e-6, 5e-6), (5e-6, -5e-6), (3e-6, 3e-6)] {
        let tube = dented(&cyl([0.0, 0.0, -4.0], Z, X, 1.0, 8.0, doc), dent);
        let slab = bulged(&cuboid([-6.0, -5.0, -10.0], [4.0, 5.0, 0.0], doc), bow);
        for (op, want) in [
            (BooleanOp::Union, 1000.0 + 4.0 * PI),
            (BooleanOp::Subtract, 1000.0 - 4.0 * PI),
        ] {
            let what = format!("dent {dent:e} bow {bow:e} {op:?}");
            let got = run(&slab, &tube, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            checked(&got);
            let v = volume(&got).unwrap();
            // each net moves its own area by no more than it is pushed out
            let bound = bow.abs() * 100.0 + dent * 16.0 * PI;
            assert!((v - want).abs() <= bound, "{what}: {v} want {want}");
            let [is, states] = stated_and_off(&got, &what);
            assert!(is > dent && states < 1.3 * is, "{what}: {is:e} {states:e}");
        }
    }
}

/// Row `PF8483`, review 1271N: two equal tubes, one dented, cross in ellipses that meet where the
/// tubes touch. No distance from the walls' own crossing is proved there, so each ellipse keeps its
/// distance from each wall and owes the other: as made, once another cut has gone through the
/// ellipses, and read back from a record. It never comes to read as a proved distance.
#[test]
fn an_edge_through_a_touch_of_two_nets_owes_its_distance_from_their_crossing() {
    let doc = Document::default();
    let half = 0.5 * doc.resolution().zone().mm();
    let a = dented(&cyl([0.0, 0.0, -2.0], Z, X, 1.0, 8.0, doc), 1.2 * half);
    let b = curved(&cyl([-4.0, 0.0, 0.0], X, Z, 1.0, 8.0, doc));
    let owes = |body: &Brep, what: &str| {
        let mut ellipses = 0;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            // the two tubes' own crossing: in the planes x = z and x = -z
            let crosses = [0.2, 0.5, 0.9].into_iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length());
                (p.x.abs() - p.z.abs()).abs() < 1e-3
            });
            if !crosses {
                continue;
            }
            ellipses += 1;
            let r = e.accuracy().unwrap_or_else(|| panic!("{what}: no record"));
            assert!(
                r.basis
                    .debts()
                    .iter()
                    .any(|b| b == Basis::Sampled { owed: Owed::NetGap }),
                "{what}: {r:?}"
            );
            // the distance from each wall, kept
            let states = r.stated().unwrap().length().mm();
            assert!(
                states > 0.25 * half && states <= 2.0 * half,
                "{what}: {states:e}"
            );
        }
        assert!(ellipses > 0, "{what}: no ellipse");
    };
    let again = |body: &Brep| {
        let bytes = scx_record::encode(body).unwrap();
        scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap()
    };
    let made = run(&a, &b, BooleanOp::Union, doc).unwrap();
    owes(&made, "made");
    owes(&again(&made), "read back");
    // one of the two touches cut away, and the ellipses cut short
    let past = cuboid([-9.0, 0.5, -9.0], [9.0, 9.0, 9.0], doc);
    let cut = run(&again(&made), &past, BooleanOp::Subtract, doc).unwrap();
    checked(&cut);
    owes(&cut, "cut");
    owes(&again(&cut), "cut and read back");
}

/// What the recorded edges of `got` and their uses on its plane faces state under their distance
/// from the plane, said in `bad` as `what`: a length, a proof's own bound, or a proof that a curve
/// off one of its walls is their crossing. How many of the records stand over 1e-6 off.
fn short_of_planes(got: &Brep, what: &str, bad: &mut Vec<String>) -> usize {
    let mut off = 0;
    for (f, u) in got.faces().flat_map(|f| f.uses().map(move |u| (f, u))) {
        let (Surface::Plane(p), EdgeShape::Curve { curve, interval }) =
            (f.surface(), u.edge().shape())
        else {
            continue;
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let far = (0..=16).fold(0.0_f64, |far, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
            far.max((curve.point(t) - o).dot(n).abs())
        });
        for (of, r) in [("use", u.bound()), ("edge", u.edge().accuracy())] {
            let Some(r) = r else { continue };
            off += usize::from(far > 1e-6);
            let mut stated = r.acc.length().mm();
            if let Basis::Certified(c) = r.basis {
                stated = stated.min(c.bound.mm());
                if far > 1e-6 && c.claim == Claim::CurveToIntersection {
                    bad.push(format!("{what}: the {of} claims the crossing"));
                }
            }
            if far > stated + 1e-13 {
                let e = u.edge().id();
                bad.push(format!(
                    "{what} {e:?}: {far:e} off, the {of} states {stated:e}"
                ));
            }
        }
    }
    off
}

/// A block 12 by 12 whose top is bowed by 1e-7 about `z`, cut across at `x`: the cut's edge is
/// proved to 1e-7.
fn bowed_and_cut(z: f64, x: f64, doc: Document) -> Brep {
    let long = cuboid([20.0, 15.0, 0.0], [32.0, 27.0, z], doc);
    let end = cuboid([x, 10.0, -5.0], [40.0, 30.0, 20.0], doc);
    run(&bulged(&long, 1e-7), &end, BooleanOp::Subtract, doc).unwrap()
}

/// A block whose top stands a little higher than its neighbour's, bowed and cut across, united with
/// it: one plane top, the cut's edge up to the step off it (PF8592).
#[test]
fn an_edge_of_a_face_merged_into_another_states_how_far_it_stands_off_it() {
    let doc = Document::default();
    let (mut bad, mut off) = (Vec::new(), 0);
    for step in [0.0, 2e-6, 4.5e-6] {
        for x in [26.0, 27.0] {
            let first = cuboid([0.0; 3], [26.0, 15.0, 10.0], doc);
            let third = bowed_and_cut(10.0 + step, x, doc);
            for (a, b, order) in [(&first, &third, "ab"), (&third, &first, "ba")] {
                let got = run(a, b, BooleanOp::Union, doc).unwrap();
                off += short_of_planes(&got, &format!("{step:e} {x} {order}"), &mut bad);
            }
        }
    }
    assert!(off > 0, "no recorded edge stands off its merged face");
    assert!(bad.is_empty(), "{} short:\n{}", bad.len(), bad.join("\n"));
}

/// The bowed and cut block united with a taller one whose wall stands `gap` off the cut: the cut's
/// edge lies in that wall and bounds it (PF8592).
#[test]
fn an_edge_lying_in_another_wall_states_how_far_it_stands_off_it() {
    let doc = Document::default();
    let (mut bad, mut off) = (Vec::new(), 0);
    for gap in [-4e-6, 4e-6] {
        let low = bowed_and_cut(10.0, 26.0, doc);
        let tall = cuboid([26.0 + gap, 12.0, -3.0], [35.0, 30.0, 20.0], doc);
        for (a, b, order) in [(&low, &tall, "ab"), (&tall, &low, "ba")] {
            let got = run(a, b, BooleanOp::Union, doc).unwrap();
            off += short_of_planes(&got, &format!("{gap:e} {order}"), &mut bad);
        }
    }
    assert!(off > 0, "no recorded edge stands off the wall it lies in");
    assert!(bad.is_empty(), "{} short:\n{}", bad.len(), bad.join("\n"));
}

/// The bowed and cut block with a wedge on it, whose leaning side starts `gap` off the cut: one edge
/// stands for both, the cut's or the wedge's, and bounds the other's side too (PF8592).
#[test]
fn an_edge_standing_for_anothers_states_how_far_it_stands_off_its_walls() {
    let doc = Document::default();
    let (mut bad, mut off) = (Vec::new(), 0);
    let (s, c) = (0.5, 0.75_f64.sqrt());
    for gap in [-4e-6, 4e-6] {
        let low = bowed_and_cut(10.0, 26.0, doc);
        let on = cuboid([20.0, 15.0, 10.0], [32.0, 27.0, 18.0], doc);
        let lo = [26.0 + gap + 20.0 * s, 10.0, 10.0 - 20.0 * c];
        let side = frame(lo, [-s, 0.0, c], [c, 0.0, s]);
        let past = made::block(&side, [30.0, 20.0, 50.0].map(mm), &doc);
        let wedge = run(&on, &past.unwrap().body, BooleanOp::Subtract, doc).unwrap();
        for (a, b, order) in [(&low, &wedge, "ab"), (&wedge, &low, "ba")] {
            let got = run(a, b, BooleanOp::Union, doc).unwrap();
            off += short_of_planes(&got, &format!("{gap:e} {order}"), &mut bad);
        }
    }
    assert!(off > 0, "no recorded edge stands off the other's side");
    assert!(bad.is_empty(), "{} short:\n{}", bad.len(), bad.join("\n"));
}

/// PF7546: a flat face of one operand that runs on in a flat face of the other is one face of the
/// result where both are nets, as it is where both are planes: on the first operand's net, run on
/// over the other's face. A block stands on another flush with three of its walls; and a step is cut
/// down to the level of the step beside it, whose floor is the tool's face turned round.
#[test]
fn flat_nets_that_run_on_in_each_other_are_one_face() {
    let doc = Document::default();
    let low = cuboid([0.0, 0.0, 0.0], [4.0, 3.0, 2.0], doc);
    let high = cuboid([0.0, 1.0, 2.0], [4.0, 3.0, 5.0], doc);
    let corner = cuboid([2.0, -1.0, 2.0], [5.0, 4.0, 6.0], doc);
    let step = run(
        &cuboid([0.0, 0.0, 0.0], [4.0, 3.0, 5.0], doc),
        &corner,
        BooleanOp::Subtract,
        doc,
    )
    .unwrap();
    let next = cuboid([1.0, -1.0, 2.0], [2.0, 4.0, 6.0], doc);
    for (what, a, b, op, want) in [
        ("joined", &low, &high, BooleanOp::Union, 48.0),
        ("cut", &step, &next, BooleanOp::Subtract, 33.0),
    ] {
        // with geometry promotion on, a Boolean writes its flat nets as planes
        for (form, a, b, keeps, nets) in [
            ("planes", a.clone(), b.clone(), false, 0),
            ("nets", all(a), all(b), false, 0),
            ("nets kept", all(a), all(b), true, 8),
        ] {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new().with_geometry_promotion_disabled(keeps);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&a, &b, op, &mut cx)
                .unwrap_or_else(|e| panic!("{what} {form}: {e:?}"))
                .body;
            checked(&body);
            assert_eq!(body.faces().count(), 8, "{what} {form}");
            let v = volume(&body).unwrap();
            assert!((v - want).abs() <= 1e-9 * want, "{what} {form}: {v}");
            let got = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .count();
            assert_eq!(got, nets, "{what} {form}");
        }
    }
}

/// PF7546: a wall 4e-6 beside the wall it runs on in, a real shift, is one face with it where every
/// face beside it stands square to it, from nets as from planes and in either order.
#[test]
fn a_flat_net_a_few_microns_beside_another_is_one_face_with_it() {
    let doc = Document::default();
    let low = cuboid([0.0, 0.0, 0.0], [4.0, 3.0, 2.0], doc);
    let high = cuboid([0.0, 1.0, 2.0], [4.0, 3.0 + 4e-6, 5.0], doc);
    for (order, a, b) in [("low first", &low, &high), ("high first", &high, &low)] {
        for (form, a, b, keeps) in [
            ("planes", a.clone(), b.clone(), false),
            ("nets", all(a), all(b), true),
        ] {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new().with_geometry_promotion_disabled(keeps);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&a, &b, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{order} {form}: {e:?}"))
                .body;
            checked(&body);
            assert_eq!(body.faces().count(), 8, "{order} {form}");
            // the wall is 4 by 5 and moves by no more than the shift
            let v = volume(&body).unwrap();
            assert!((v - 48.0).abs() <= 8.1e-5, "{order} {form}: {v}");
        }
    }
}
