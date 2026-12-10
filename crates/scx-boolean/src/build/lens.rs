// Written for solidcorex. Apache-2.0.
//! Lenses under the coincidence collapsed (PF2204): a face of the result bounded by two edges
//! alone, between the same two vertices, that run alongside each other within their reaches
//! summed, is no face at the document's resolution. The full check reads the two edges as one
//! edge held twice (`EdgesWithinCoincidence`), however the face is built. The face is left
//! out and its two edges made one, the faces either side meeting along the edge kept, as the
//! STEP read does with a lens in a file (`LensDropped`, the pin's
//! `collapse_coincident_pairs`), by the same pair test ([`scx_stitch::alongside`]).
//!
//! A strip collapses the same way (PF2672, [`strip`]): a face on a cylinder bounded by one
//! edge and a run of edges that one other face, also on a cylinder, bounds beside it, every
//! point of it within their reaches summed of that face's surface. A lens collapsed can
//! leave one (the screw union's crevice), so a collapse reads its edge's faces again.
//!
//! A lens wider than that somewhere is a face of the exact geometry (a rail crossing the edge
//! it runs beside at a small angle) and stays, though the pin merges it
//! (`bug:pin-merges-resolvable-lens`).

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::{Raise, Warning, WarningKind};
use scx_brep::{Document, EdgeId, EdgeShape, Entity, FaceId, Given, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_stitch::{Run, alongside};
use scx_surface::{Aim, Surface, curve_surface_gap};

use crate::error::BooleanError;
use crate::imprint::Imprint;

/// A face of the draft that collapses, as [`lens`] or [`strip`] reads it: `face` is left
/// out, and `across` runs along `kept` where it ran along `gone` (one edge for a lens, the
/// strip's run for a strip).
struct Collapse {
    face: FaceId,
    kept: EdgeId,
    gone: Vec<EdgeId>,
    /// The face that takes `kept` in the place of `gone`.
    across: FaceId,
    /// The certified upper bound on how far `kept` lies from the surface of `across`.
    far: f64,
    /// Whether the face is a strip ([`strip`]) rather than a lens ([`lens`]).
    strip: bool,
}

/// Collapses every lens and strip of `m`'s draft under the coincidence, and names each in a
/// [`WarningKind::LensDropped`] or [`WarningKind::StripDropped`] warning on the face left
/// out. The faces are read in id order; a collapse reads again the faces along the edge
/// kept, whose neighbours it changed (PF2672: the screw union's hole-wall strip becomes one
/// only once the lens above it is collapsed). The edge kept lies off the surface of the
/// face it newly bounds by up to its certified gap there (and its new use's fitted
/// pcurve's): where that passes its reach, its accuracy is raised to it (`Measured`), with
/// a [`Raise`] and a [`WarningKind::AccuracyRaised`] warning.
pub(crate) fn lenses(
    m: &mut Imprint,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Warning>, Vec<Raise>), BooleanError> {
    let mut raised = Vec::new();
    let mut todo: BTreeSet<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    let mut out = Vec::new();
    while let Some(f) = todo.pop_first() {
        stop.check()?;
        if m.draft.face(f).is_none() {
            continue;
        }
        let Some(c) = lens(m, f, doc, budget, stop).or_else(|| strip(m, f, doc, budget, stop))
        else {
            continue;
        };
        let (kept, across) = (c.kept, c.across);
        if collapse(m, &c, doc, budget, stop, &mut out, &mut raised)? {
            let fins = &m
                .draft
                .edge(kept)
                .ok_or_else(super::defect)?
                .adjacency()
                .fins;
            todo.extend(fins.iter().map(|x| x.face));
            todo.insert(across);
        }
    }
    Ok((out, raised))
}

/// Makes the collapse `c`: `c.across`'s loops written again with `c.kept` in the place of
/// the run of `c.gone`, with the uses it has given as they are, so only the new use is
/// fitted (or exact). A use whose fit is not proved, or that cannot be written at all, keeps
/// the face as built (`false`).
fn collapse(
    m: &mut Imprint,
    c: &Collapse,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<bool, BooleanError> {
    let zone = doc.resolution().zone().mm();
    let defect = super::defect;
    let [k0, k1] = m.draft.edge(c.kept).ok_or_else(defect)?.geometry().ends;
    let (surface, loops, given) = {
        let g = m.draft.face(c.across).ok_or_else(defect)?;
        let rec = g.record();
        let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(rec.loops.len());
        for lp in &rec.loops {
            let uses: Vec<(EdgeId, Sense)> = lp.uses.iter().map(|u| (u.edge, u.sense)).collect();
            let gone = |e: EdgeId| c.gone.contains(&e);
            if !uses.iter().any(|&(e, _)| gone(e)) {
                loops.push(uses);
                continue;
            }
            // The run of `gone` uses: where it starts after a use not gone (the whole loop
            // gone is no collapse); it must be every use of `gone`, one after another.
            let n = uses.len();
            let Some(at) = (0..n).find(|&i| {
                uses.get(i).is_some_and(|u| gone(u.0))
                    && uses.get((i + n - 1) % n).is_some_and(|u| !gone(u.0))
            }) else {
                return Ok(false);
            };
            let run: Vec<(EdgeId, Sense)> = (0..n)
                .filter_map(|k| uses.get((at + k) % n).copied())
                .take_while(|u| gone(u.0))
                .collect();
            if run.len() != c.gone.len() || uses.iter().filter(|u| gone(u.0)).count() != run.len() {
                return Ok(false);
            }
            let end = |(e, s): (EdgeId, Sense), last: bool| -> Option<scx_brep::VertexId> {
                let [a, b] = m.draft.edge(e)?.geometry().ends;
                Some(match (s, last) {
                    (Sense::Forward, false) | (Sense::Reversed, true) => a,
                    (Sense::Forward, true) | (Sense::Reversed, false) => b,
                })
            };
            let from = run
                .first()
                .and_then(|&u| end(u, false))
                .ok_or_else(defect)?;
            let to = run.last().and_then(|&u| end(u, true)).ok_or_else(defect)?;
            let sense = match (from, to) {
                (a, b) if k0 != k1 && a == k0 && b == k1 => Sense::Forward,
                (a, b) if k0 != k1 && a == k1 && b == k0 => Sense::Reversed,
                _ => return Ok(false),
            };
            // `kept` where the run starts, the loop's other uses in their order.
            let mut turned = Vec::with_capacity(n - run.len() + 1);
            for (i, &u) in uses.iter().enumerate() {
                if i == at {
                    turned.push((c.kept, sense));
                } else if !gone(u.0) {
                    turned.push(u);
                }
            }
            loops.push(turned);
        }
        let given: Vec<Given> = rec
            .loops
            .iter()
            .flat_map(|lp| lp.uses.iter())
            .filter(|u| !c.gone.contains(&u.edge))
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
    // the writer fits its pcurve within it (D10's third part); the face kept, it is put
    // back as it was. Decided from the certified gap up front, not on a refusal.
    let before = m
        .draft
        .edge(c.kept)
        .ok_or_else(defect)?
        .geometry()
        .accuracy
        .clone();
    let reach = before
        .as_ref()
        .map_or(zone, |r| r.acc.length().mm().max(zone));
    if c.far > reach {
        let widened = Accuracy::new(Length::from_mm(c.far)).ok_or_else(defect)?;
        m.draft.edge_mut(c.kept).ok_or_else(defect)?.accuracy = Some(Arc::new(Recorded {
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
        m.draft.edge_mut(c.kept).ok_or_else(defect)?.accuracy = before;
        return Ok(false);
    };
    m.draft.remove_face(c.face).ok_or_else(defect)?;
    let far = fitted
        .iter()
        .filter(|u| u.edge == c.kept)
        .map(|u| u.bound)
        .fold(c.far, f64::max);
    m.draft
        .edit_face(c.across, |rec| {
            for (lp, w) in rec.loops.iter_mut().zip(written) {
                lp.uses = w.into_record().uses;
            }
        })
        .ok_or_else(defect)?;
    if c.strip {
        // The run's edges bounded the strip and `across` alone, and now neither; the
        // vertices between them bound nothing else.
        let mut inner = Vec::new();
        for &e in &c.gone {
            let (geom, _) = m.draft.remove_edge(e).ok_or_else(defect)?;
            inner.extend(geom.ends.into_iter().filter(|&v| v != k0 && v != k1));
        }
        inner.sort_unstable();
        inner.dedup();
        for v in inner {
            if !m.draft.edges().any(|e| e.geometry().ends.contains(&v)) {
                m.draft.remove_vertex(v).ok_or_else(defect)?;
            }
        }
    } else {
        for &e in &c.gone {
            m.draft.merge_edge(e, c.kept).ok_or_else(defect)?;
        }
    }
    let g = m.draft.edge_mut(c.kept).ok_or_else(defect)?;
    let before = before.as_ref().map(|r| r.acc);
    if far > before.map_or(zone, |a| a.length().mm().max(zone)) {
        let after = Accuracy::new(Length::from_mm(far)).ok_or_else(defect)?;
        g.accuracy = Some(Arc::new(Recorded {
            acc: after,
            basis: Basis::Measured,
        }));
        raised.push(Raise {
            entity: Entity::Edge(c.kept),
            before: before.unwrap_or(Accuracy::ZERO),
            after,
        });
        out.push(Warning {
            entity: Entity::Edge(c.kept),
            kind: WarningKind::AccuracyRaised,
        });
    }
    let kind = match (c.strip, c.gone.as_slice()) {
        (false, &[gone]) => WarningKind::LensDropped { kept: c.kept, gone },
        _ => WarningKind::StripDropped {
            kept: c.kept,
            onto: c.across,
        },
    };
    out.push(Warning {
        entity: Entity::Face(c.face),
        kind,
    });
    Ok(true)
}

/// How face `f` collapses, where it is a lens: on a plane, a cylinder or a cone (where its
/// loop bounds only what lies between its edges), one loop of two uses of two edges between
/// the same two vertices, running opposite ways round it, each used by one other face (not
/// the same one); the two run alongside each other within their reaches summed
/// ([`alongside`]). Of the two, the one kept is the one nearer the face across the other (its
/// certified gap to that face's surface), then the lower id. `None` keeps the face.
fn lens(
    m: &Imprint,
    f: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Collapse> {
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
        let over = Extent1d::new(s, t)?;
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
    Some(Collapse {
        face: f,
        kept,
        gone: vec![gone],
        across,
        far,
        strip: false,
    })
}

/// How face `f` collapses, where it is a strip (PF2672): a face on a cylinder, one loop of
/// three uses or more of distinct edges, each used by one other face; every edge but one
/// bounds one face `across` beside it, also on a cylinder, and the one left, `kept`, bounds
/// another. Every point of the face lies within its spread (below) of the surface of
/// `across`, and that is within the reaches of `kept` and of the widest of the others
/// summed, as a lens's two edges are ([`lens`]): the face is no face at the resolution, and
/// `across` runs along `kept` in the place of the others. The screw union's hole-wall strip
/// (`seated` at 1.1e-5 to 1.5e-5): once the lens under the head is collapsed, the hole's
/// wall between the shank's crossings is bounded by the shank's wall on three sides and the
/// plate's bottom face on the fourth, a crevice up to the screw's offset wide and the plate
/// deep; it fails the full check (`FacesCross`). The pin fills it at 1.1e-5 (11 faces, its
/// level-2 check clean) and refuses at 1.2e-5 (`make_faceuse`).
///
/// The spread is proved, not sampled. The distance from the surface of `across` is the same
/// all along its axis, and the face's points are its loop's span in `u` swept along its own
/// axis: a point `S(u, v)` of the face, with `u` inside the span `kept`'s pcurve reaches
/// between its ends, lies along the axis from a point of that pcurve, which lies within the
/// accuracy of `kept` and its pcurve's bound of a point of `kept`, whose distance is at most
/// its certified gap `far` ([`curve_surface_gap`]). The axes' tilt adds the face's height
/// times the difference of their directions, and a `u` past that span (each loop's
/// enclosure in `u`) the arc there, read from its chord. `None` keeps the face.
fn strip(
    m: &Imprint,
    f: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Collapse> {
    let zone = doc.resolution().zone().mm();
    let face = m.draft.face(f)?;
    let Surface::Cylinder(own) = face.surface() else {
        return None;
    };
    let rec = face.record();
    let [lp] = rec.loops.as_slice() else {
        return None;
    };
    if lp.uses.len() < 3 {
        return None;
    }
    let mut edges: Vec<EdgeId> = lp.uses.iter().map(|u| u.edge).collect();
    edges.sort_unstable();
    edges.dedup();
    if edges.len() != lp.uses.len() {
        return None;
    }
    let other = |e: EdgeId| -> Option<FaceId> {
        match m.draft.edge(e)?.adjacency().fins.as_slice() {
            [x, y] if x.face == f && y.face != f => Some(y.face),
            [x, y] if y.face == f && x.face != f => Some(x.face),
            _ => None,
        }
    };
    let others: Vec<FaceId> = lp
        .uses
        .iter()
        .map(|u| other(u.edge))
        .collect::<Option<_>>()?;
    let across = match others.as_slice() {
        [a, b, c, ..] => {
            if a == b || a == c {
                *a
            } else {
                *b
            }
        }
        _ => return None,
    };
    let lone: Vec<usize> = (0..others.len())
        .filter(|&i| others.get(i) != Some(&across))
        .collect();
    let &[i] = lone.as_slice() else {
        return None;
    };
    let kept_use = lp.uses.get(i)?;
    let kept = kept_use.edge;
    let Surface::Cylinder(theirs) = m.draft.face(across)?.surface().clone() else {
        return None;
    };
    let eg = m.draft.edge(kept)?.geometry();
    let EdgeShape::Curve { curve, interval } = &eg.shape else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pc,
        interval: pi,
    } = &kept_use.geom
    else {
        return None;
    };
    // The span in `u` the pcurve of `kept` reaches: between its ends' (it is continuous).
    let (p0, p1) = (pc.point(pi.min()), pc.point(pi.max()));
    let (lo, hi) = (p0.x.min(p1.x), p0.x.max(p1.x));
    // The face's box in uv: its loop's extents (the face lies inside its loop).
    let aim = zone / 64.0;
    let (mut us, mut vs) = (Ivl::new(lo, hi), Ivl::new(p0.y.min(p1.y), p0.y.max(p1.y)));
    for u in &lp.uses {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return None;
        };
        // Each side within `aim` of a point the pcurve reaches, or its certified enclosure.
        let b = curve.extent_over(interval.min(), interval.max(), aim)?;
        let (lo, hi) = (b.min(), b.max());
        (us, vs) = (
            us.hull(Ivl::new(lo.x - aim, hi.x + aim)),
            vs.hull(Ivl::new(lo.y - aim, hi.y + aim)),
        );
    }
    let r = own.radius().mm();
    if us.hi - us.lo >= 2.0 * PI * r {
        return None;
    }
    // A `u` past the span: the arc there, at most pi / 2 its chord (an arc under a half
    // turn), read where the chord is under the radius.
    let v = vs.mid();
    let at = |u: f64| own.point(Point2::new(u, v));
    let chord = [(us.lo, lo), (us.hi, hi)]
        .into_iter()
        .filter(|(x, y)| x != y)
        .map(|(x, y)| at(x).distance(at(y)))
        .fold(0.0, f64::max);
    // a NaN refuses
    if chord.is_nan() || chord >= r {
        return None;
    }
    let past = FRAC_PI_2 * chord;
    let (a, b): (Vec3, Vec3) = (own.frame().z().into(), theirs.frame().z().into());
    let b = if a.dot(b) < 0.0 { -b } else { b };
    let tilt = (a - b).length() + 4.0 * f64::EPSILON;
    let height = vs.hi - vs.lo;
    let over = Extent1d::new(interval.min(), interval.max())?;
    let far = curve_surface_gap(
        curve,
        &over,
        &Surface::Cylinder(theirs),
        Aim::Width(zone / 64.0),
        budget,
        stop,
    )
    .ok()?
    .upper();
    let acc = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let spread =
        (far + acc(eg.accuracy.as_deref()) + acc(kept_use.bound.as_deref()) + height * tilt + past)
            * (1.0 + gamma(8));
    let reach = |r: Option<&Recorded>| acc(r).max(zone);
    let mut widest = 0.0_f64;
    let mut gone = Vec::with_capacity(lp.uses.len() - 1);
    for u in &lp.uses {
        if u.edge != kept {
            widest = widest.max(reach(m.draft.edge(u.edge)?.geometry().accuracy.as_deref()));
            gone.push(u.edge);
        }
    }
    if spread.is_nan() || spread > reach(eg.accuracy.as_deref()) + widest {
        return None;
    }
    if !gone
        .iter()
        .all(|&e| folds_back(m, [f, across], e) == Some(true))
    {
        return None;
    }
    Some(Collapse {
        face: f,
        kept,
        gone,
        across,
        far,
        strip: true,
    })
}

/// Whether the two faces of edge `e` lie on the same side of it, folded back onto each
/// other, at its middle: each face's inward direction there, its natural normal across its
/// use's direction (a face lies left of its loops about that normal), points the same way.
/// A strip folded back so is a crevice, `across` lying over it; one that `across` runs on
/// from (a dent no deeper than the strip's spread, as the screw less the plate leaves on
/// the shank) is a face of the exact geometry the full check takes, and stays.
fn folds_back(m: &Imprint, faces: [FaceId; 2], e: EdgeId) -> Option<bool> {
    let EdgeShape::Curve { curve, interval } = &m.draft.edge(e)?.geometry().shape else {
        return None;
    };
    let t = interval.mid();
    let along = curve.jet::<1>(t, Approach::Above).d[0];
    let mut inward = Vec::with_capacity(2);
    for f in faces {
        let face = m.draft.face(f)?;
        let rec = face.record();
        let u = rec
            .loops
            .iter()
            .flat_map(|lp| &lp.uses)
            .find(|u| u.edge == e)?;
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            return None;
        };
        let n: Vec3 = face
            .surface()
            .normal(pc.point(t), [Approach::Above; 2])?
            .into();
        inward.push(n.cross(along * u.sense.sign()));
    }
    let [a, b] = inward.as_slice() else {
        return None;
    };
    Some(a.dot(*b) > 0.0)
}
