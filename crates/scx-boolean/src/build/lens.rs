// Written for solidcorex. Apache-2.0.
//! Lenses under the coincidence collapsed (PF2204): a face of the result bounded by two edges
//! alone, between the same two vertices, that run alongside each other within their reaches
//! summed, is no face at the document's resolution. The full check reads the two edges as one
//! edge held twice (`EdgesWithinCoincidence`), however the face is built. The face is left
//! out and its two edges made one, the faces either side meeting along the edge kept, as the
//! STEP read does with a lens in a file (`LensDropped`, the pin's
//! `collapse_coincident_pairs`), by the same pair test ([`scx_stitch::alongside`]).
//!
//! A lens wider than that somewhere is a face of the exact geometry (a rail crossing the edge
//! it runs beside at a small angle) and stays, though the pin merges it
//! (`bug:pin-merges-resolvable-lens`).

use std::sync::Arc;

use scx_brep::op::{Raise, Warning, WarningKind};
use scx_brep::{Document, EdgeId, EdgeShape, Entity, FaceId, Given, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_stitch::{Run, alongside};
use scx_surface::{Aim, Surface, curve_surface_gap};

use crate::error::BooleanError;
use crate::imprint::Imprint;

/// A lens of the draft, as [`lens`] reads it.
struct Lens {
    face: FaceId,
    kept: EdgeId,
    gone: EdgeId,
    /// The face across `gone`, which takes `kept` in its place.
    across: FaceId,
    /// Whether `gone` runs from `kept`'s end.
    against: bool,
    /// The certified upper bound on how far `kept` lies from the surface of `across`.
    far: f64,
}

/// Collapses every lens of `m`'s draft under the coincidence, in face id order, and names
/// each in a [`WarningKind::LensDropped`] warning on the face left out. The edge kept lies
/// off the surface of the face it newly bounds by up to its certified gap there (and its
/// new use's fitted pcurve's): where that passes its reach, its accuracy is raised to it
/// (`Measured`), with a [`Raise`] and a [`WarningKind::AccuracyRaised`] warning.
pub(crate) fn lenses(
    m: &mut Imprint,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Warning>, Vec<Raise>), BooleanError> {
    let zone = doc.resolution().zone().mm();
    let mut raised = Vec::new();
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    let mut out = Vec::new();
    for f in faces {
        stop.check()?;
        let Some(l) = lens(m, f, doc, budget, stop) else {
            continue;
        };
        let defect = super::defect;
        // The face across `gone` runs along `kept` instead: its loops written again with the
        // uses it has given as they are, so only the new use is fitted (or exact). A use
        // whose fit is not proved, or that cannot be written at all, keeps the lens as built.
        let (surface, loops, given) = {
            let g = m.draft.face(l.across).ok_or_else(defect)?;
            let flip = |s: Sense| match (s, l.against) {
                (s, false) => s,
                (Sense::Forward, true) => Sense::Reversed,
                (Sense::Reversed, true) => Sense::Forward,
            };
            let rec = g.record();
            let loops: Vec<Vec<(EdgeId, Sense)>> = rec
                .loops
                .iter()
                .map(|lp| {
                    lp.uses
                        .iter()
                        .map(|u| {
                            if u.edge == l.gone {
                                (l.kept, flip(u.sense))
                            } else {
                                (u.edge, u.sense)
                            }
                        })
                        .collect()
                })
                .collect();
            let given: Vec<Given> = rec
                .loops
                .iter()
                .flat_map(|lp| lp.uses.iter())
                .filter(|u| u.edge != l.gone)
                .filter_map(|u| match &u.geom {
                    UseGeom::Pcurve { curve, interval } => Some(Given {
                        edge: u.edge,
                        sense: u.sense,
                        pcurve: curve.clone(),
                        interval: *interval,
                        bound: u.bound.clone(),
                    }),
                    UseGeom::Point(_) => None,
                })
                .collect();
            (g.surface().clone(), loops, given)
        };
        // `kept` lies off the surface of `across` by up to its certified gap there, `far`.
        // Where that passes its reach, the writer would leave it off an exact surface rather
        // than fit it (PF2254: `boss_over_edge`'s 1.001e-5 sliver, a chord of the boss's foot
        // circle 1.001e-5 off its cylinder). The pin keeps the edge's own curve and widens its
        // tolerance over the gap (its edge relation, `relate_coincident_edges` and
        // `Relations::relate_edges`: the merged edge takes the larger tolerance, 2.002e-5 on
        // that case). So `kept`'s reach is the certified `far` before the use is written, and
        // the writer fits its pcurve within it (D10's third part); the lens kept, it is put
        // back as it was. Decided from the certified gap up front, not on a refusal.
        let before = m
            .draft
            .edge(l.kept)
            .ok_or_else(defect)?
            .geometry()
            .accuracy
            .clone();
        let reach = before
            .as_ref()
            .map_or(zone, |r| r.acc.length().mm().max(zone));
        if l.far > reach {
            let widened = Accuracy::new(Length::from_mm(l.far)).ok_or_else(defect)?;
            m.draft.edge_mut(l.kept).ok_or_else(defect)?.accuracy = Some(Arc::new(Recorded {
                acc: widened,
                basis: Basis::Measured,
            }));
        }
        let written = m
            .draft
            .fitted_loops_alone(
                &surface,
                &loops,
                &given,
                &doc,
                scx_brep::op::Proofs::Prove,
                budget,
                stop,
            )
            .ok()
            .filter(|(_, fitted)| fitted.iter().all(|u| u.proved));
        let Some((written, fitted)) = written else {
            m.draft.edge_mut(l.kept).ok_or_else(defect)?.accuracy = before;
            continue;
        };
        m.draft.remove_face(l.face).ok_or_else(defect)?;
        let far = fitted
            .iter()
            .filter(|u| u.edge == l.kept)
            .map(|u| u.bound)
            .fold(l.far, f64::max);
        m.draft
            .edit_face(l.across, |rec| {
                for (lp, w) in rec.loops.iter_mut().zip(written) {
                    lp.uses = w.into_record().uses;
                }
            })
            .ok_or_else(defect)?;
        m.draft.merge_edge(l.gone, l.kept).ok_or_else(defect)?;
        let g = m.draft.edge_mut(l.kept).ok_or_else(defect)?;
        let before = before.as_ref().map(|r| r.acc);
        if far > before.map_or(zone, |a| a.length().mm().max(zone)) {
            let after = Accuracy::new(Length::from_mm(far)).ok_or_else(defect)?;
            g.accuracy = Some(Arc::new(Recorded {
                acc: after,
                basis: Basis::Measured,
            }));
            raised.push(Raise {
                entity: Entity::Edge(l.kept),
                before: before.unwrap_or(Accuracy::ZERO),
                after,
            });
            out.push(Warning {
                entity: Entity::Edge(l.kept),
                kind: WarningKind::AccuracyRaised,
            });
        }
        out.push(Warning {
            entity: Entity::Face(l.face),
            kind: WarningKind::LensDropped {
                kept: l.kept,
                gone: l.gone,
            },
        });
    }
    Ok((out, raised))
}

/// How face `f` collapses, where it is a lens: on a plane, a cylinder or a cone (where its
/// loop bounds only what lies between its edges), one loop of two uses of two edges between
/// the same two vertices, running opposite ways round it, each used by one other face (not
/// the same one); the two run alongside each other within their reaches summed
/// ([`alongside`]). Of the two, the one kept is the one nearer the face across the other (its
/// certified gap to that face's surface), then the lower id. `None` keeps the face.
fn lens(m: &Imprint, f: FaceId, doc: Document, budget: &mut Budget, stop: &Stop) -> Option<Lens> {
    let zone = doc.resolution().zone().mm();
    let face = m.draft.face(f)?;
    if !matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return None;
    }
    let rec = face.record();
    let [lp] = rec.loops.as_slice() else {
        return None;
    };
    let [ua, ub] = lp.uses.as_slice() else {
        return None;
    };
    let (a, b) = (ua.edge, ub.edge);
    if a == b {
        return None;
    }
    let (ea, eb) = (m.draft.edge(a)?.geometry(), m.draft.edge(b)?.geometry());
    let (fa, fb) = (
        &m.draft.edge(a)?.adjacency().fins,
        &m.draft.edge(b)?.adjacency().fins,
    );
    let ([a0, a1], [b0, b1]) = (ea.ends, eb.ends);
    if a0 == a1 || [a0.min(a1), a0.max(a1)] != [b0.min(b1), b0.max(b1)] {
        return None;
    }
    let from = |[s, e]: [scx_brep::VertexId; 2], sense: Sense| match sense {
        Sense::Forward => s,
        Sense::Reversed => e,
    };
    if from([a0, a1], ua.sense) == from([b0, b1], ub.sense) {
        return None;
    }
    let across = |fins: &[scx_brep::Fin]| -> Option<FaceId> {
        match fins {
            [x, y] if x.face == f && y.face != f => Some(y.face),
            [x, y] if y.face == f && x.face != f => Some(x.face),
            _ => None,
        }
    };
    let (ga, gb) = (across(fa)?, across(fb)?);
    if ga == gb {
        return None;
    }
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    let tol = reach(ea.accuracy.as_deref()) + reach(eb.accuracy.as_deref());
    let run = |e: &scx_brep::EdgeGeom| match &e.shape {
        EdgeShape::Curve { curve, interval } => {
            Run::new(curve.clone(), [interval.min(), interval.max()], true)
        }
        EdgeShape::Collapsed => None,
    };
    let (ra, rb) = (run(ea)?, run(eb)?);
    let against = a0 != b0;
    if !alongside(&ra, &rb, against, tol, budget, stop) {
        return None;
    }
    // Each as the one kept: its gap to the face across the other.
    let mut best: Option<(f64, EdgeId, EdgeId, FaceId)> = None;
    for (kept, run, gone, onto) in [(a, &ra, b, gb), (b, &rb, a, ga)] {
        let surface = m.draft.face(onto)?.surface().clone();
        let [s, t] = run.over();
        let over = scx_num::extent1d::Extent1d::new(s, t)?;
        let Ok(gap) = curve_surface_gap(
            run.curve(),
            &over,
            &surface,
            Aim::Width(zone / 64.0),
            budget,
            stop,
        ) else {
            continue;
        };
        if gap.upper() <= tol && best.is_none_or(|(d, ..)| gap.upper() < d) {
            best = Some((gap.upper(), kept, gone, onto));
        }
    }
    let (far, kept, gone, across) = best?;
    Some(Lens {
        face: f,
        kept,
        gone,
        across,
        against,
        far,
    })
}
