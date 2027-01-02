// Written for solidcorex. Apache-2.0.
//! Lenses under the coincidence collapsed (PF2204): a face of the result bounded by two edges
//! alone, between the same two vertices, that run alongside each other within the wider of
//! their reaches, is no face at the document's resolution: two entities within the larger of
//! the resolution and their accuracies are one place (docs/09; Brett's 12-10 sub-resolution
//! ruling, clause (a)). The full check reads the two edges as one edge held twice
//! (`EdgesWithinCoincidence`, at the same bar), however the face is built. A lens at or
//! above that bar somewhere is a face of the result and stays (clause (e), PF2788): until
//! PF2788 the bar was the reaches summed, so lenses up to twice the resolution wide were
//! dropped. The face is left
//! out and its two edges made one, the faces either side meeting along the edge kept, as the
//! STEP read does with a lens in a file (`LensDropped`, the pin's
//! `collapse_coincident_pairs`), by the same pair test ([`scx_stitch::alongside`]).
//!
//! A lens may have a chain of edges on one side (PF7022, [`chain_lens`]): a third thing ends at a vertex
//! inside it, as a chamfer's own edge does on the curve a thin lens closes on past two rims. The chain is
//! kept, and the one edge goes.
//!
//! A strip collapses the same way (PF2672, [`crevice`]): a face on a cylinder bounded by one
//! edge and a run of edges that one other face, also on a cylinder, bounds beside it, every
//! point of it within the wider of their reaches of that face's surface. A lens collapsed can
//! leave one (the screw union's crevice), so a collapse reads its edge's faces again. A
//! crevice that is no strip (its far side cut by a drill or a slot, PF2762) cannot collapse
//! so, and kept it is a void under the resolution: the op refuses it. A seam's end splitting
//! a lens's edge or a strip's run is turned off it first (PF2763), so the collapse does not
//! hang on where the surface's parameterisation starts.
//!
//! A lens on a ball is read by the same test and not collapsed: left at the end, it refuses the op
//! (PF12791: the strip of a ball between the circle it crosses a rod's wall in and its own rim, the
//! resolution and a few roundings above it, both edges ending in the rim's corners; the full check
//! reads the two as one edge). It stays where the op has no part in it as far as can be told from whose
//! faces they are ([`thin_on_balls`]): it, and the faces along its two edges, are pieces of one operand's, and
//! no face of the other operand was collapsed onto it. That is no comparison of its edges with the ones it
//! came with.
//!
//! A lens wider than that somewhere is a face of the exact geometry (a rail crossing the edge
//! it runs beside at a small angle) and stays, though the pin merges it
//! (`bug:pin-merges-resolvable-lens`).

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Raise, Removal, Removed, Warning, WarningKind};
use scx_brep::seam::turn_seam_through_fitting;
use scx_brep::{
    Document, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, LoopRecord, Refusal, UseGeom, UvSide,
    VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_stitch::{Run, alongside};
use scx_surface::{
    Aim, Bracket, GapError, NEAR, Surface, curve_curve_gap, curve_surface_gap, point_curve_gap,
};

use crate::contact::size_of;
use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::Side;
use crate::imprint::Imprint;
use crate::own_crossing::OwnCrossings;
use crate::seam_strip::pay;
use crate::standing::farther;

/// The most edges a face read by [`chain_lens`] has: one, and a chain of a lens's closing curve cut by
/// the own edges of a few chamfers.
const LONGEST_CHAIN: usize = 8;

/// The part of a bar within which a gap is left a tie with it ([`strictly_within`]): a 16th of the part the
/// full check leaves one ([`NEAR`]), so no face kept here for a tie is told by the check to be under the bar.
const TIE: f64 = NEAR / 16.0;

/// A face of the draft that collapses, as [`lens`] or [`crevice`] reads it: `face` is left
/// out, and `across` runs along `kept` where it ran along `gone` (one edge for a lens, the
/// strip's run for a strip).
struct Collapse {
    face: FaceId,
    /// The edge kept, or the chain of them a lens has on one side ([`chain_lens`]), end to end.
    kept: Vec<Kept>,
    gone: Vec<EdgeId>,
    /// Where the one edge gone is cut for a chain, on its curve: at the feet of the chain's inner
    /// vertices, in the order of `kept`, rising or falling.
    cuts: Vec<f64>,
    /// The face that takes `kept` in the place of `gone`.
    across: FaceId,
    /// Whether the face is a strip ([`crevice`]) rather than a lens ([`lens`]).
    strip: bool,
}

/// An edge a collapse keeps, and the part of the face beside it.
#[derive(Clone, Copy)]
struct Kept {
    edge: EdgeId,
    /// A certified upper bound on how far the edge lies from the surface of [`Collapse::across`].
    far: f64,
    /// How far the points of the face beside the edge may lie from where the collapse puts them: the
    /// wider reach of the edge and the one gone, which run alongside each other within it, or a strip's
    /// proved spread.
    width: f64,
    /// An upper bound on the area of that part, in mm² (infinite where none is found).
    area: f64,
}

/// Collapses every lens and strip of `m`'s draft under the coincidence, and names each in a
/// [`WarningKind::LensDropped`] or [`WarningKind::StripDropped`] warning on the face left
/// out, and records each on the result ([`Removal::Collapsed`]: the face's area and that
/// times the larger of its width and the resolution, [`scx_brep::Brep::removed`]). The faces
/// are read in id order; a collapse reads again the faces along the edge
/// kept, whose neighbours it changed (PF2672: the screw union's hole-wall strip becomes one
/// only once the lens above it is collapsed). The edge kept lies off the surface of the
/// face it newly bounds by up to its certified gap there (and its new use's fitted
/// pcurve's): where that passes its reach, its accuracy is raised to it (`Measured`), with
/// a [`Raise`] and a [`WarningKind::AccuracyRaised`] warning; inside its reach, a record of
/// the walls it had becomes one of those it has ([`farther`], PF8506).
///
/// A strip that passes its spread test but whose `across` does not cover its footprint
/// refuses the op, [`BooleanRefusal::ThinnerThanResolution`] naming the strip's and
/// `across`'s operand faces (see [`collapse`]); so does a crevice ([`crevice`]) left at the
/// end that is no strip, or whose collapse did not write, or that lies within its walls' own
/// records (PF3115) (ruled 12-10: an Ok body that fails the full check is never returned),
/// and a face whose seam split ([`seam_split`]) could not
/// be turned off it or whose collapse after the turn fails.
///
/// A face split by a seam's end ([`seam_split`]) that reads as a lens across the split
/// ([`lens_along_chain`]) or as a strip has the seam turned off it first ([`unseam`]) and
/// is read again: where the seam ends is the surface's parameterisation, not the face's
/// shape (PF2763).
///
/// The pair tests read each edge's reach as it was before this op ([`Reaches`]): an edge
/// raised by one collapse does not license the next (a tilted screw's crevice, 2.2e-5 wide,
/// read against its top rim raised to 1.9e-5 by the lens over it, ls-review-1).
///
/// Also each face collapsed, with the face across that took its place ([`Lenses::across`]).
///
/// A search that the budget or the stop ends reads as one that proves nothing, and keeps the face or
/// refuses it. Neither is known then, so the spent budget or the stop is the answer.
pub(crate) fn lenses(
    m: &mut Imprint,
    crossings: &OwnCrossings,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lenses, BooleanError> {
    let done = lenses_found(m, crossings, doc, budget, stop);
    stop.check()?;
    budget.charge(0)?;
    done
}

/// [`lenses`], whose answer holds only where neither the budget nor the stop ended a search.
fn lenses_found(
    m: &mut Imprint,
    crossings: &OwnCrossings,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lenses, BooleanError> {
    let mut collapsed = BTreeMap::new();
    let mut raised = Vec::new();
    let mut reaches = Reaches::of(m, doc);
    let mut todo: BTreeSet<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    let mut out = Vec::new();
    // Crevices read as no strip, or strips whose collapse did not write, each with its
    // `across`: refused at the end where they still are (a later collapse may make one a
    // strip: the hole-wall crevice under the screw's lens).
    let mut open: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // Faces whose seam split was turned off them (PF2763), each with the face turned: they
    // collapse when read again, or the op refuses.
    let mut unseamed: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // Lenses on a ball ([`lens`]), each with its `across`: not collapsed, and refused at the end where they
    // still are, unless they are an operand's own.
    let mut on_balls: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // How far each edge's geometry has been carried so far by the collapses that made it
    // the edge kept (clause (f), PF2789): a chain may not carry it past [`Moves::cap`].
    let mut moved = Moves::default();
    while let Some(f) = todo.pop_first() {
        stop.check()?;
        open.remove(&f);
        on_balls.remove(&f);
        if m.draft.face(f).is_none() {
            continue;
        }
        // A seam's end splitting the face's side is the surface's parameterisation, not a
        // feature: where the face is a lens or a strip read across it, the seam is turned
        // off it first, and the face read again.
        if let Some((g, v)) = seam_split(m, f)
            && (lens_along_chain(m, [f, g], v, crossings, &reaches, budget, stop) == Some(true)
                || crevice(m, f, crossings, &reaches, doc, budget, stop)
                    .is_some_and(|c| c.strip.is_some()))
        {
            todo.extend(unseam(
                m,
                f,
                g,
                v,
                &mut reaches,
                doc,
                budget,
                stop,
                &mut out,
                &mut raised,
            )?);
            todo.insert(f);
            unseamed.insert(f, g);
            continue;
        }
        let c = match lens(m, f, crossings, &reaches, doc, budget, stop)
            .or_else(|| chain_lens(m, f, crossings, &reaches, doc, budget, stop))
        {
            Some(c) => c,
            None => match crevice(m, f, crossings, &reaches, doc, budget, stop) {
                Some(Crevice { strip: Some(c), .. }) => c,
                Some(Crevice {
                    across,
                    strip: None,
                    ..
                }) => {
                    open.insert(f, across);
                    continue;
                }
                None => {
                    if let Some(&g) = unseamed.get(&f) {
                        return Err(refused(m, f, g));
                    }
                    continue;
                }
            },
        };
        let (across, strip) = (c.across, c.strip);
        if m.draft
            .face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
        {
            on_balls.insert(f, across);
            continue;
        }
        let carried: Vec<(EdgeId, f64)> = c
            .kept
            .iter()
            .map(|k| (k.edge, moved.after(&c, k)))
            .collect();
        if c.kept
            .iter()
            .zip(&carried)
            .any(|(k, &(_, by))| by > Moves::cap(&c, k, &reaches))
        {
            return Err(refused_as(m, c.face, across, |faces| {
                BooleanRefusal::CollapsedPastResolution { faces }
            }));
        }
        if collapse(m, &c, doc, budget, stop, &mut out, &mut raised)? {
            collapsed.insert(c.face, across);
            for (kept, by) in carried {
                moved.of.insert(kept, by);
                let kept = m.draft.edge(kept).ok_or_else(super::defect)?;
                todo.extend(kept.adjacency().fins.iter().map(|x| x.face));
            }
            todo.insert(across);
        } else if strip {
            open.insert(f, across);
        } else if let Some(&g) = unseamed.get(&f) {
            return Err(refused(m, f, g));
        }
    }
    // A crevice left that a collapse here raised an edge of is a void under the resolution
    // that the full check reads as its two walls crossing: the raised edge widens the
    // check's coincidence past the crevice's width (`FacesCross`; the screw drilled at its
    // crevice's end, PF2762). Ruled 12-10: an Ok body failing the full check is never
    // returned. One no collapse touched is left as the op built it before this pass (a plain
    // shank's slit through its plate, the full check clean on main), unless a third face
    // pinches it ([`Crevice::pinched`]: refused, as while the lens over it was
    // collapsed at the summed bar before PF2788, not built wrong), or it lies within its
    // walls' own records ([`Crevice::within_records`], PF3115: the same widening, from the
    // band rims' bounds). Read once more as the draft now stands before refusing.
    let touched: BTreeSet<EdgeId> = raised
        .iter()
        .filter_map(|r| match r.entity {
            Entity::Edge(e) => Some(e),
            _ => None,
        })
        .collect();
    for (f, across) in open {
        let Some(face) = m.draft.face(f) else {
            continue;
        };
        let raised_here = face
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .any(|u| touched.contains(&u.edge));
        if operand_faces(m, f, across).is_some()
            && crevice(m, f, crossings, &reaches, doc, budget, stop)
                .is_some_and(|c| raised_here || c.pinched || c.within_records)
        {
            return Err(refused(m, f, across));
        }
    }
    if let Some(faces) = thin_on_balls(m, &on_balls, &collapsed, budget, stop)? {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { faces },
        ));
    }
    Ok(Lenses {
        warnings: out,
        raised,
        across: collapsed,
    })
}

/// What [`lenses`] did: its warnings and raises, and each face it collapsed with the face
/// across that took its place, one of its own shell beside it, so with the same regions
/// either side (PF2857).
pub(crate) struct Lenses {
    pub(crate) warnings: Vec<Warning>,
    pub(crate) raised: Vec<Raise>,
    pub(crate) across: BTreeMap<FaceId, FaceId>,
}

/// How far each edge kept by a collapse has had geometry carried onto it, in mm, over the
/// chain of collapses so far (clause (f) of Brett's 12-10 sub-resolution ruling, PF2789).
#[derive(Default)]
struct Moves {
    of: BTreeMap<EdgeId, f64>,
}

impl Moves {
    /// How far collapse `c` leaves geometry carried onto the edge `k` it keeps: what its gone edges
    /// already carried plus the width of the face beside `k`, or what `k` already carried if more. One
    /// collapse alone carries its width, under the pair's reach.
    fn after(&self, c: &Collapse, k: &Kept) -> f64 {
        let on = |e: &EdgeId| self.of.get(e).copied().unwrap_or(0.0);
        let gone = c.gone.iter().map(on).fold(0.0, f64::max);
        (gone + k.width).max(on(&k.edge))
    }

    /// The farthest a chain of collapses may carry geometry onto the edge `k` that `c` keeps: twice the
    /// largest reach, before the op, of `k` and the edges made one with it (each at least the
    /// resolution's zone), never another kept edge's: the ruling's "small multiple" of the
    /// coincidence, as for merged points (`points::spread`).
    fn cap(c: &Collapse, k: &Kept, reaches: &Reaches) -> f64 {
        let reach = c
            .gone
            .iter()
            .map(|&e| reaches.reach(e))
            .fold(reaches.reach(k.edge).max(reaches.zone), f64::max);
        2.0 * reach
    }
}

/// The op's refusal for a face `f` of the draft that lies within the resolution of face
/// `across` and cannot be collapsed onto it: [`BooleanRefusal::ThinnerThanResolution`],
/// naming the two operand faces they come from (a defect where both come from one).
fn refused(m: &Imprint, f: FaceId, across: FaceId) -> BooleanError {
    refused_as(m, f, across, |faces| {
        BooleanRefusal::ThinnerThanResolution { faces }
    })
}

/// [`refused`] with the refusal `why` makes of the two operand faces.
fn refused_as(
    m: &Imprint,
    f: FaceId,
    across: FaceId,
    why: impl FnOnce([FaceId; 2]) -> BooleanRefusal,
) -> BooleanError {
    met(m, f, across, &|f| piece_of(m, f))
        .map_or_else(super::defect, |faces| BooleanError::Refused(why(faces)))
}

/// The two operand faces of the first of the lenses `on_balls`, each with the face across it, that both
/// operands have a part in: the lens, the face across or one along its edges is a piece of the other
/// operand's face ([`met`]), or a face of the other operand was collapsed onto it (`collapsed`: each face
/// collapsed with the one that took its edge), which gave the lens an edge it did not come with. `None`
/// where there is no such lens.
///
/// It tells whose the faces are, and does not hold a lens against the operand's own face: a lens whose own
/// operand's thin face alone was collapsed onto it stays.
///
/// # Errors
///
/// Out of budget, or stopped.
// perf: nothing without such a lens. Else one unit per lens, per face collapsed and per piece of either
// operand, for one index of the few faces asked for.
fn thin_on_balls(
    m: &Imprint,
    on_balls: &BTreeMap<FaceId, FaceId>,
    collapsed: &BTreeMap<FaceId, FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, BooleanError> {
    if on_balls.is_empty() {
        return Ok(None);
    }
    // The faces collapsed onto each face.
    let mut onto: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for (i, (&gone, &across)) in collapsed.iter().enumerate() {
        pay(i, budget, stop)?;
        onto.entry(across).or_default().push(gone);
    }
    // Each lens with those collapsed onto it, straight or one through another: a face is collapsed once, so
    // it is of one lens at most.
    let mut lenses: Vec<(FaceId, FaceId, Vec<FaceId>)> = Vec::with_capacity(on_balls.len());
    let mut asked: BTreeSet<FaceId> = BTreeSet::new();
    for (i, (&f, &across)) in on_balls.iter().enumerate() {
        pay(i, budget, stop)?;
        let mut taken: Vec<FaceId> = Vec::new();
        let mut next = onto.remove(&f).unwrap_or_default();
        while let Some(g) = next.pop() {
            pay(taken.len(), budget, stop)?;
            next.extend(onto.remove(&g).unwrap_or_default());
            taken.push(g);
        }
        asked.extend([f, across]);
        asked.extend(&taken);
        // a lens has a few edges alone ([`LONGEST_CHAIN`])
        let uses = m.draft.face(f).into_iter().flat_map(scx_brep::Face::uses);
        asked.extend(uses.filter_map(|u| other(m, u.edge()?.id(), f)));
        lenses.push((f, across, taken));
    }
    let mut owner: BTreeMap<FaceId, (Side, FaceId)> = BTreeMap::new();
    let pieces = m
        .pieces
        .iter()
        .flat_map(|(&key, pieces)| pieces.iter().map(move |&p| (p, key)));
    for (i, (p, key)) in pieces.enumerate() {
        pay(i, budget, stop)?;
        if asked.contains(&p) {
            owner.entry(p).or_insert(key);
        }
    }
    let of = |f: FaceId| owner.get(&f).copied();
    for (i, (f, across, taken)) in lenses.iter().enumerate() {
        pay(i, budget, stop)?;
        let by_collapse = || taken.iter().find_map(|&g| one_of_each(of(*f), of(g)));
        if let Some(faces) = met(m, *f, *across, &of).or_else(by_collapse) {
            return Ok(Some(faces));
        }
    }
    Ok(None)
}

/// The two operand faces draft faces `f` and `across` come from, or, both from one operand (a lens under
/// a screw's head split by its shank's seam), `across`'s and the other operand's face `f` meets along an
/// edge. `None` where `f` meets none. `of` gives the operand face a draft face is a piece of.
fn met(
    m: &Imprint,
    f: FaceId,
    across: FaceId,
    of: &impl Fn(FaceId) -> Option<(Side, FaceId)>,
) -> Option<[FaceId; 2]> {
    let near = || {
        let face = m.draft.face(f)?;
        face.record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(|u| other(m, u.edge, f))
            .find_map(|h| one_of_each(of(h), of(across)))
    };
    one_of_each(of(f), of(across)).or_else(near)
}

/// Whether face `h` lies on cylinder `c`: a cylinder of the same radius about the same
/// axis, to `tol` (a face of `c` split from another by an earlier op).
fn on_cylinder(m: &Imprint, h: FaceId, c: &scx_surface::Cylinder, tol: f64) -> bool {
    let Some(Surface::Cylinder(k)) = m.draft.face(h).map(scx_brep::Face::surface) else {
        return false;
    };
    let (z, w): (Vec3, Vec3) = (c.frame().z().into(), k.frame().z().into());
    let d = k.frame().origin() - c.frame().origin();
    (k.radius().mm() - c.radius().mm()).abs() <= tol
        && z.cross(w).length() * (1.0 + k.radius().mm()) <= tol
        && (d - z * d.dot(z)).length() <= tol
}

/// The operand face (its side and id) that draft face `f` is a piece of.
fn piece_of(m: &Imprint, f: FaceId) -> Option<(Side, FaceId)> {
    m.pieces
        .iter()
        .find(|(_, pieces)| pieces.contains(&f))
        .map(|(&key, _)| key)
}

/// The operand faces draft faces `f` and `g` come from, `a`'s first, where one comes from
/// each operand.
fn operand_faces(m: &Imprint, f: FaceId, g: FaceId) -> Option<[FaceId; 2]> {
    one_of_each(piece_of(m, f), piece_of(m, g))
}

/// The two operand faces `f` and `g`, `a`'s first, where one is of each operand.
fn one_of_each(f: Option<(Side, FaceId)>, g: Option<(Side, FaceId)>) -> Option<[FaceId; 2]> {
    match (f, g) {
        (Some((Side::A, x)), Some((Side::B, y))) | (Some((Side::B, y)), Some((Side::A, x))) => {
            Some([x, y])
        }
        _ => None,
    }
}

/// The vertex a use of an edge starts from (`last`: ends at).
fn use_end(m: &Imprint, u: &scx_brep::EdgeUse, last: bool) -> Option<VertexId> {
    let [a, b] = m.draft.edge(u.edge)?.geometry().ends;
    Some(match (u.sense, last) {
        (Sense::Forward, false) | (Sense::Reversed, true) => a,
        (Sense::Forward, true) | (Sense::Reversed, false) => b,
    })
}

/// Where face `f`'s one loop passes a vertex `v` between two uses of edges that both bound
/// one other face `g` on a cylinder, and `v` is an end of `g`'s seam (an edge `g` uses
/// twice): `(g, v)`. The seam's end split one edge of `f` in two there (PF2763: the
/// screw's shank turned so that its seam runs up through the crevice, splitting the
/// shank's rim under the head's lens). The first such vertex in the loop's order.
fn seam_split(m: &Imprint, f: FaceId) -> Option<(FaceId, VertexId)> {
    let face = m.draft.face(f)?;
    let rec = face.record();
    let [lp] = rec.loops.as_slice() else {
        return None;
    };
    let n = lp.uses.len();
    for i in 0..n {
        let (u, w) = (lp.uses.get(i)?, lp.uses.get((i + 1) % n)?);
        if u.edge == w.edge {
            continue;
        }
        let (Some(g), Some(h)) = (other(m, u.edge, f), other(m, w.edge, f)) else {
            continue;
        };
        let v = use_end(m, u, true)?;
        if g != h || use_end(m, w, false)? != v {
            continue;
        }
        let gf = m.draft.face(g)?;
        if !matches!(gf.surface(), Surface::Cylinder(_)) {
            continue;
        }
        let gr = gf.record();
        let held = |e: EdgeId| {
            gr.loops
                .iter()
                .flat_map(|l| &l.uses)
                .filter(|x| x.edge == e)
                .count()
        };
        let seam = gr.loops.iter().flat_map(|l| &l.uses).any(|x| {
            x.edge != u.edge
                && x.edge != w.edge
                && held(x.edge) == 2
                && m.draft
                    .edge(x.edge)
                    .is_some_and(|e| e.geometry().ends.contains(&v))
        });
        if seam {
            return Some((g, v));
        }
    }
    None
}

/// Whether face `f`, split at `v` by the seam of `g` ([`seam_split`]), is a lens but for
/// that split: on a plane, a cylinder or a cone, one loop of three uses, the two meeting at
/// `v` bounding `g` and the third, `a`, another face, between the two pieces' far ends; `a`
/// cut at the foot of `v` runs alongside each piece within the widest of `a`'s and the two
/// pieces' reaches (the reach of the two joined is the wider piece's), as [`lens`] reads one
/// edge against one (PF2788).
/// Whatever the cut, the two proofs together prove the lens: the foot is only where `a` is
/// cut.
fn lens_along_chain(
    m: &Imprint,
    [f, g]: [FaceId; 2],
    v: VertexId,
    crossings: &OwnCrossings,
    reaches: &Reaches,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<bool> {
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
    let [_, _, _] = lp.uses.as_slice() else {
        return None;
    };
    let mut pieces = Vec::with_capacity(2);
    let mut a = None;
    for u in &lp.uses {
        let ends = m.draft.edge(u.edge)?.geometry().ends;
        if other(m, u.edge, f)? == g && ends.contains(&v) {
            pieces.push(u.edge);
        } else {
            a = Some(u.edge);
        }
    }
    let (a, &[p, q]) = (a?, pieces.as_slice()) else {
        return None;
    };
    let ea = m.draft.edge(a)?.geometry();
    let [a0, a1] = ea.ends;
    // Each piece's far end: `a`'s first vertex on one, its last on the other.
    let far = |e: EdgeId| -> Option<VertexId> {
        m.draft
            .edge(e)?
            .geometry()
            .ends
            .into_iter()
            .find(|&x| x != v)
    };
    let (first, last) = match (far(p)?, far(q)?) {
        (x, y) if x == a0 && y == a1 => (p, q),
        (x, y) if x == a1 && y == a0 => (q, p),
        _ => return None,
    };
    let onto = other(m, a, f)?;
    if a0 == a1 || onto == g {
        return None;
    }
    let EdgeShape::Curve { curve, interval } = &ea.shape else {
        return None;
    };
    let at = m.draft.vertex(v)?.point();
    let t = match curve.invert(at, Some(interval)).ok()? {
        scx_num::invert::Inversion::Inside(foot) => foot.at,
        scx_num::invert::Inversion::Outside(_) => return None,
    };
    let run = |e: EdgeId| match &m.draft.edge(e)?.geometry().shape {
        EdgeShape::Curve { curve, interval } => {
            Run::new(curve.clone(), [interval.min(), interval.max()], true)
        }
        EdgeShape::Collapsed => None,
    };
    let least = reaches.least(m, crossings, onto, g);
    let tol = [a, p, q].map(|e| reaches.bar(e, least));
    let tol = tol.into_iter().fold(0.0, f64::max);
    let starts = |e: EdgeId| Some(m.draft.edge(e)?.geometry().ends[0]);
    let head = Run::new(curve.clone(), [interval.min(), t], true)?;
    let tail = Run::new(curve.clone(), [t, interval.max()], true)?;
    Some(
        alongside(&head, &run(first)?, starts(first)? != a0, tol, budget, stop)
            && alongside(&tail, &run(last)?, starts(last)? != v, tol, budget, stop),
    )
}

/// Turns face `g`'s seam off vertex `v` of face `f` ([`seam_split`]): through a vertex of
/// `g`'s loop away from `f` ([`seam_target`]), by [`turn_seam_through_fitting`] (`g` holds
/// the Boolean's fitted intersection curves, which the exact writer cannot write), then the
/// two edges the seam's end split joined at `v` ([`scx_brep::Draft::join_edges_at_fitting`]),
/// so `f` reads as one face of its side. The joined edge's reach is the wider of the two's,
/// and `g`'s edges are measured again against its turned surface ([`remeasure`]). The faces
/// whose loops the turn wrote are returned, to be read again. A turn or a join refused
/// refuses the op: `f` lies within the resolution of `g` and cannot be collapsed onto it.
/// Decided before the face is collapsed, from the proof that it is a lens or a strip; not
/// a retry.
fn unseam(
    m: &mut Imprint,
    f: FaceId,
    g: FaceId,
    v: VertexId,
    reaches: &mut Reaches,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<Vec<FaceId>, BooleanError> {
    let Some(to) = seam_target(m, f, g, v) else {
        return Err(refused(m, f, g));
    };
    let Some(before) = Unturned::of(&m.draft, g) else {
        return Err(refused(m, f, g));
    };
    // perf: the turn writes `g`'s pcurves again, fitting its intersection curves, and the
    // join writes both faces' again: about 100M of the seated union's 987M with its seam
    // turned up the crevice, which costs +32% over the same body on its made seam (750M);
    // main left that lens and crevice open (505M). SD321.
    let Ok(turned) =
        turn_seam_through_fitting(&mut m.draft, g, to, false, &doc, m.proofs, budget, stop)
    else {
        return Err(refused(m, f, g));
    };
    // The two pieces now run on in `g`'s uv (the seam is off `v`): joined as they stand,
    // their faces' pcurves kept; else written anew where they are exact.
    let j = match m.draft.join_edges_at_fitting(v, &doc, budget, stop) {
        Ok(j) => j,
        Err(Refusal::Exhausted(x)) => return Err(x.into()),
        Err(Refusal::Stopped) => return Err(BooleanError::Cancelled),
        Err(_) => return Err(refused(m, f, g)),
    };
    let r = reaches
        .bar(j.absorbed, 0.0)
        .max(reaches.bar(j.survivor, 0.0));
    reaches.of.insert(j.survivor, r);
    let pieces = [j.survivor, j.absorbed];
    remeasure(m, f, g, &before, pieces, doc, budget, stop, out, raised)?;
    let mut faces = turned.neighbours().to_vec();
    faces.push(g);
    Ok(faces)
}

/// Face `g`'s surface and its edges' curves before [`unseam`] turns its seam, to measure
/// each edge's gap from the surface before the turn as [`remeasure`] measures it after.
struct Unturned {
    surface: Surface,
    curves: BTreeMap<EdgeId, (scx_curve::Curve, Extent1d)>,
}

impl Unturned {
    fn of(draft: &scx_brep::Draft, g: FaceId) -> Option<Self> {
        let face = draft.face(g)?;
        let mut curves = BTreeMap::new();
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            if let EdgeShape::Curve { curve, interval } = &draft.edge(u.edge)?.geometry().shape {
                let over = Extent1d::new(interval.min(), interval.max())?;
                curves.insert(u.edge, (curve.clone(), over));
            }
        }
        Some(Self {
            surface: face.surface().clone(),
            curves,
        })
    }
}

/// How far the turned frame's rounding may move an edge's measured gap from its cylinder
/// (mm). The turn keeps the cylinder's origin, axis and radius and turns only its x and y
/// axes ([`turn_seam_through_fitting`]), so in exact arithmetic no point's distance from it
/// changes. Its gap is evaluated through the frame: a point's coordinates in it, each
/// within `gamma(8)` of the point's distance from the origin, and the radius. Before and
/// after summed, `gamma(16)` times the farthest the edge's hull reaches from the origin
/// plus the radius. `None` where the edge has no hull or `g` is not a cylinder.
fn turn_rounding(curve: &scx_curve::Curve, over: &Extent1d, surface: &Surface) -> Option<f64> {
    let Surface::Cylinder(c) = surface else {
        return None;
    };
    let o = c.frame().origin();
    let (hull, slack) = curve.hull_points(over.min(), over.max())?;
    let far = hull
        .iter()
        .map(|&p| (p - o).length())
        .fold(0.0_f64, f64::max);
    let scale = far + 3.0_f64.sqrt() * slack + c.radius().mm();
    scale.is_finite().then_some(gamma(16) * scale)
}

/// Measures again how far each edge of face `g` lies from its surface, turned by
/// [`unseam`]: an edge's accuracy is a certified bound on its distance from its faces'
/// surfaces, and the turned frame evaluates them to other roundings. An edge measured only
/// just within its accuracy before (a rim of the plate's hole at the crevice, 1e-5 off the
/// shank's wall, its accuracy a few 1e-15 wider) may now lie past it by as much. Only what
/// the turn changed is raised ([`turned_gaps`]). Where the turn provably moved an edge by
/// more than its rounding, or a gap search fails, the op refuses: `f` cannot be collapsed
/// onto `g`.
#[allow(clippy::too_many_arguments)]
fn remeasure(
    m: &mut Imprint,
    f: FaceId,
    g: FaceId,
    before: &Unturned,
    pieces: [EdgeId; 2],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<(), BooleanError> {
    let zone = doc.resolution().zone().mm();
    let at = (raised.len(), out.len());
    match turned_gaps(&mut m.draft, g, before, pieces, zone, budget, stop, raised) {
        Some(true) => {
            out.extend(
                raised
                    .get(at.0..)
                    .unwrap_or_default()
                    .iter()
                    .map(|r| Warning {
                        entity: r.entity,
                        kind: WarningKind::AccuracyRaised,
                    }),
            );
            Ok(())
        }
        Some(false) => {
            raised.truncate(at.0);
            out.truncate(at.1);
            Err(refused(m, f, g))
        }
        None => Err(super::defect()),
    }
}

/// [`remeasure`]'s measure, on the draft: each edge of face `g` (its surface turned since
/// `before` was taken) whose certified gap from `g`'s surface is past its reach (its
/// recorded accuracy, at least `zone`) is measured before the turn too ([`Unturned`]; for
/// the edge [`unseam`] joined, the wider of its two `pieces`). The turn is proved to have
/// moved it by no more than its rounding ([`turn_rounding`]) unless the gap's certified
/// lower bound now is past the upper bound before by more than that. An edge within its
/// reach before has its accuracy raised to the certified gap now (`Measured`), pushed to
/// `raised`: a raise of at most the rounding plus the gap's bracket (within the aim, the
/// zone over 64). An edge already past its reach before the turn is left as it was, not
/// raised: the turn did not put it there. `false` where either gap search fails, or the
/// turn moved an edge farther by more than its rounding (edges raised before it stay so
/// in the draft: the caller refuses the op); `None` for a defect.
#[allow(clippy::too_many_arguments)]
fn turned_gaps(
    draft: &mut scx_brep::Draft,
    g: FaceId,
    before: &Unturned,
    pieces: [EdgeId; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
    raised: &mut Vec<Raise>,
) -> Option<bool> {
    let aim = Aim::Width(zone / 64.0);
    let face = draft.face(g)?;
    let surface = face.surface().clone();
    let mut edges: Vec<EdgeId> = face
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| u.edge)
        .collect();
    edges.sort_unstable();
    edges.dedup();
    for e in edges {
        let geom = draft.edge(e)?.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            continue;
        };
        let had = geom.accuracy.as_ref().map(|r| r.acc);
        let reach = had.map_or(zone, |a| a.length().mm().max(zone));
        let over = Extent1d::new(interval.min(), interval.max())?;
        let Ok(gap) = curve_surface_gap(curve, &over, &surface, aim, budget, stop) else {
            return Some(false);
        };
        let far = gap.upper();
        if far <= reach {
            continue;
        }
        // The same gap before the turn: of the edge, or of both pieces of the joined one.
        // perf: one more gap search per edge past its reach after the turn (three rims on
        // the seam cases, +0.15% of the op at most).
        let olds = if e == pieces[0] {
            pieces.to_vec()
        } else {
            vec![e]
        };
        let mut was = 0.0_f64;
        for old in &olds {
            let Some((c, o)) = before.curves.get(old) else {
                return Some(false);
            };
            let Ok(b) = curve_surface_gap(c, o, &before.surface, aim, budget, stop) else {
                return Some(false);
            };
            was = was.max(b.upper());
        }
        let Some(rounding) = turn_rounding(curve, &over, &surface) else {
            return Some(false);
        };
        // The gap now is at least `gap.lower()` and was at most `was`: past the rounding,
        // the turn provably moved the edge farther, refused. Otherwise the raise below,
        // `far` less the reach, is at most the bracket's width (within the aim, `zone /
        // 64`) plus the rounding.
        if gap.lower() - was > rounding {
            return Some(false);
        }
        // Past its reach before the turn too: not the turn's to raise.
        if was > reach {
            continue;
        }
        let after = Accuracy::new(Length::from_mm(far))?;
        scx_brep::op::rewrite(
            &mut draft.edge_mut(e)?.accuracy,
            Some(Arc::new(Recorded {
                acc: after,
                basis: Basis::Measured,
            })),
        );
        raised.push(Raise {
            entity: Entity::Edge(e),
            before: had.unwrap_or(Accuracy::ZERO),
            after,
        });
    }
    Some(true)
}

/// The vertex of face `g`'s loops that its seam is turned through, off vertex `v` of face
/// `f` ([`unseam`]): one that neither `f` nor the seam has, where every edge of `g` is a
/// circle (an arc of a rim, which the turned ruling meets only there), the farthest about
/// `g`'s axis from `v`, then the lowest id. `None` where there is none.
fn seam_target(m: &Imprint, f: FaceId, g: FaceId, v: VertexId) -> Option<VertexId> {
    let gf = m.draft.face(g)?;
    let frame = scx_brep::seam::seam_frame(gf.surface(), g).ok()?;
    let (o, x, y): (scx_num::vector3d::Point3, Vec3, Vec3) =
        (frame.origin(), frame.x().into(), frame.y().into());
    let angle = |p: scx_num::vector3d::Point3| {
        let w = p - o;
        scx_num::fmath::atan2(w.dot(y), w.dot(x))
    };
    let from = angle(m.draft.vertex(v)?.point());
    let uses: Vec<&scx_brep::EdgeUse> = gf.record().loops.iter().flat_map(|l| &l.uses).collect();
    let held = |e: EdgeId| uses.iter().filter(|x| x.edge == e).count();
    let mut avoid: BTreeSet<VertexId> = BTreeSet::new();
    for u in &uses {
        if held(u.edge) == 2 {
            avoid.extend(m.draft.edge(u.edge)?.geometry().ends);
        }
    }
    for lp in &m.draft.face(f)?.record().loops {
        for u in &lp.uses {
            avoid.extend(m.draft.edge(u.edge)?.geometry().ends);
        }
    }
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    let mut best: Option<(f64, VertexId)> = None;
    for u in &uses {
        for w in m.draft.edge(u.edge)?.geometry().ends {
            if avoid.contains(&w) || !seen.insert(w) {
                continue;
            }
            let arcs = uses.iter().all(|x| {
                m.draft.edge(x.edge).is_some_and(|e| {
                    let g = e.geometry();
                    !g.ends.contains(&w)
                        || matches!(
                            &g.shape,
                            EdgeShape::Curve {
                                curve: scx_curve::Curve::Circle(_),
                                ..
                            }
                        )
                })
            });
            if !arcs {
                continue;
            }
            let d = angle(m.draft.vertex(w)?.point()) - from;
            let d = (d - 2.0 * PI * (d / (2.0 * PI)).round()).abs();
            if best.is_none_or(|(b, k)| d > b || (d == b && w < k)) {
                best = Some((d, w));
            }
        }
    }
    best.map(|(_, w)| w)
}

/// Each edge's reach as the op found it, before any collapse raised it: its recorded
/// accuracy, at least the zone. The bar a pair test sets ([`lens`], [`crevice`]) is the sum of
/// these, so a collapse's raise (the gap it measured, not a reach the edge was built to)
/// widens no later collapse.
struct Reaches {
    zone: f64,
    of: BTreeMap<EdgeId, f64>,
}

impl Reaches {
    fn of(m: &Imprint, doc: Document) -> Self {
        let zone = doc.resolution().zone().mm();
        let of = m
            .draft
            .edges()
            .map(|e| {
                let acc = e.geometry().accuracy.as_deref();
                (e.id(), acc.map_or(0.0, |r| r.acc.length().mm()))
            })
            .collect();
        Self { zone, of }
    }

    /// The reach of `e` before the op's collapses: the zone for an edge it does not hold.
    fn reach(&self, e: EdgeId) -> f64 {
        self.bar(e, self.zone)
    }

    /// [`Self::reach`], at least `least` in the zone's place ([`Self::least`]).
    fn bar(&self, e: EdgeId, least: f64) -> f64 {
        self.of.get(&e).copied().unwrap_or(0.0).max(least)
    }

    /// The least reach a face between edges it shares with `g` and `h` is read at: the zone, or, where those two
    /// lie on walls that cross in two lines, how thick their lens is, where that is under the zone. Two walls cross
    /// though their lens is under the zone by the rounding their crossing was read to, and the lens's end is as deep as it:
    /// the end of a lens that stands is under no bar (PF7777). No other face's bar moves. A lens that stands is
    /// half the zone deep at least (`Depth::under` in scx-ssi), however much its thickness here allows for
    /// rounding.
    fn least(&self, m: &Imprint, crossings: &OwnCrossings, g: FaceId, h: FaceId) -> f64 {
        if crossings.none_cross() {
            return self.zone;
        }
        operand_faces(m, g, h)
            .and_then(|walls| crossings.thick(walls))
            .map_or(self.zone, |t| t.clamp(0.5 * self.zone, self.zone))
    }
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
    let (kept, [k0, k1]) = end_to_end(m, &c.kept).ok_or_else(defect)?;
    let (surface, loops, given, at) = {
        let g = m.draft.face(c.across).ok_or_else(defect)?;
        let rec = g.record();
        let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(rec.loops.len());
        // The loop that held the run.
        let mut held = None;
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
            let end = |(e, s): (EdgeId, Sense), last: bool| -> Option<VertexId> {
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
            let run_kept: Vec<(EdgeId, Sense)> = match (from, to) {
                (a, b) if k0 != k1 && a == k0 && b == k1 => kept.clone(),
                (a, b) if k0 != k1 && a == k1 && b == k0 => {
                    kept.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
                }
                _ => return Ok(false),
            };
            // `kept` where the run starts, the loop's other uses in their order.
            let mut turned = Vec::with_capacity(n - run.len() + run_kept.len());
            for (i, &u) in uses.iter().enumerate() {
                if i == at {
                    turned.extend_from_slice(&run_kept);
                } else if !gone(u.0) {
                    turned.push(u);
                }
            }
            held = Some(loops.len());
            loops.push(turned);
        }
        let given = rec.given_where(|e| !c.gone.contains(&e));
        (g.surface().clone(), loops, given, held.ok_or_else(defect)?)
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
    let mut before = Vec::with_capacity(c.kept.len());
    for &Kept { edge: e, far, .. } in &c.kept {
        let was = m.draft.edge(e).ok_or_else(defect)?.geometry();
        let was = was.accuracy.clone();
        let reach = was.as_ref().map_or(zone, |r| r.acc.length().mm().max(zone));
        if far > reach {
            let widened = Accuracy::new(Length::from_mm(far)).ok_or_else(defect)?;
            scx_brep::op::rewrite(
                &mut m.draft.edge_mut(e).ok_or_else(defect)?.accuracy,
                Some(Arc::new(Recorded {
                    acc: widened,
                    basis: Basis::Measured,
                })),
            );
        } else if let Some(r) = was.as_deref().and_then(|r| farther(r, far)) {
            // Inside its reach too the record is of the walls the edge had: a crossing of two proved
            // to 2e-12 stands 5e-6 off a third (PF8506).
            let slot = &mut m.draft.edge_mut(e).ok_or_else(defect)?.accuracy;
            scx_brep::op::rewrite(slot, Some(Arc::new(r)));
        }
        before.push(was);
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
    // A strip's run given up, `across` no longer covers the strip's footprint on its own
    // surface where something else of it lay there (a hole's mouth in the shank's wall
    // under the crevice, ls-review-1): it would be left outside the face ([`covers`]). The
    // strip kept is no answer either: its walls lie within the reaches of its edges, a void
    // thinner than the resolution that the full check reads as one surface run into
    // itself. So the op refuses (coordinator 12-10); the body right at the resolution, the
    // mouth capped by the strip's wall, is PF2756.
    // perf: a strip refused here has been tested, written and proved first: +6.7% over main
    // on the drilled seated union (88 lens-screw-2 slice 1; SD row pending).
    if let Some((written, fitted)) = &written
        && c.strip
        && !covers(m, c, &surface, (written, fitted), at, zone, budget)?
    {
        return Err(refused(m, c.face, c.across));
    }
    let Some((written, fitted)) = written else {
        for (&Kept { edge: e, .. }, was) in c.kept.iter().zip(before) {
            m.draft.edge_mut(e).ok_or_else(defect)?.accuracy = was;
        }
        return Ok(false);
    };
    m.draft.remove_face(c.face).ok_or_else(defect)?;
    m.draft
        .edit_face(c.across, |rec| {
            for (lp, w) in rec.loops.iter_mut().zip(written) {
                lp.uses = w.into_record().uses;
            }
        })
        .ok_or_else(defect)?;
    let &Kept { edge: first, .. } = c.kept.first().ok_or_else(defect)?;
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
        let &[gone] = c.gone.as_slice() else {
            return Err(defect());
        };
        merge_by_piece(m, gone, &c.cuts, &kept, k0)?;
    }
    for (&Kept { edge: e, far, .. }, before) in c.kept.iter().zip(&before) {
        let far = fitted
            .iter()
            .filter(|u| u.edge == e)
            .map(|u| u.bound)
            .fold(far, f64::max);
        let before = before.as_ref().map(|r| r.acc);
        if far > before.map_or(zone, |a| a.length().mm().max(zone)) {
            let after = Accuracy::new(Length::from_mm(far)).ok_or_else(defect)?;
            scx_brep::op::rewrite(
                &mut m.draft.edge_mut(e).ok_or_else(defect)?.accuracy,
                Some(Arc::new(Recorded {
                    acc: after,
                    basis: Basis::Measured,
                })),
            );
            raised.push(Raise {
                entity: Entity::Edge(e),
                before: before.unwrap_or(Accuracy::ZERO),
                after,
            });
            out.push(Warning {
                entity: Entity::Edge(e),
                kind: WarningKind::AccuracyRaised,
            });
        }
    }
    let mut named = |kind| {
        out.push(Warning {
            entity: Entity::Face(c.face),
            kind,
        });
    };
    match (c.strip, c.gone.as_slice(), c.kept.as_slice()) {
        (false, &[gone], [_]) => named(WarningKind::LensDropped { kept: first, gone }),
        (false, &[gone], chain) => {
            for k in chain {
                named(WarningKind::ChainedLensDropped { kept: k.edge, gone });
            }
        }
        _ => named(WarningKind::StripDropped {
            kept: first,
            onto: c.across,
        }),
    }
    // The removal named as the 12-12 sub-resolution ruling has it (PF3698): the face left
    // out, with the record below.
    out.push(Warning {
        entity: Entity::Face(c.face),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Collapsed,
        },
    });
    m.draft.note_removed(Removed {
        how: Removal::Collapsed,
        area: c.kept.iter().map(|k| k.area).sum(),
        bound: c.kept.iter().map(|k| k.area * k.width.max(zone)).sum(),
        owed: None,
    });
    Ok(true)
}

/// Makes the edge `gone`, which nothing uses any more, one with the chain `kept` it ran along: cut at
/// `cuts` ([`Collapse::cuts`]), each piece merged into the chain's edge beside it and each cut into the
/// chain's vertex there. So every edge and inner vertex of the chain has `gone` in its history, and takes
/// on a mark `gone` carries ([`scx_brep::Draft::merge_edge`]). One edge kept takes it whole. `from` is the
/// vertex the chain starts at. A cut leaves `gone` itself the piece at its own start, so the chain's edge
/// there is the one that absorbs it, whichever way the chain runs.
fn merge_by_piece(
    m: &mut Imprint,
    gone: EdgeId,
    cuts: &[f64],
    kept: &[(EdgeId, Sense)],
    from: VertexId,
) -> Result<(), BooleanError> {
    let defect = super::defect;
    let [start, _] = m.draft.edge(gone).ok_or_else(defect)?.geometry().ends;
    if cuts.len() + 1 != kept.len() {
        return Err(defect());
    }
    // the vertex each edge of the chain but the last ends at
    let mut joints = Vec::with_capacity(cuts.len());
    for (&(e, sense), &t) in kept.iter().zip(cuts) {
        let [a, b] = m.draft.edge(e).ok_or_else(defect)?.geometry().ends;
        joints.push((t, if sense == Sense::Forward { b } else { a }));
    }
    let mut chain: Vec<EdgeId> = kept.iter().map(|&(e, _)| e).collect();
    // along the curve of `gone`: read from its ends, as one cut has no order
    if from != start {
        joints.reverse();
        chain.reverse();
    }
    // from its end back, so that what is left of `gone` still holds the cuts before
    while let Some((t, v)) = joints.pop() {
        let (cut, piece) = m.draft.split_edge(gone, t).map_err(|_| defect())?;
        let onto = chain.pop().ok_or_else(defect)?;
        m.draft.merge_edge(piece, onto).ok_or_else(defect)?;
        m.draft.merge_vertex(cut, v).ok_or_else(defect)?;
    }
    let &[onto] = chain.as_slice() else {
        return Err(defect());
    };
    m.draft.merge_edge(gone, onto).ok_or_else(defect)?;
    Ok(())
}

/// Whether `c.across`, written again with `c.kept` in the place of the run (`written`, the
/// run's loop at `at`), still holds all it held but the strip's footprint on its surface,
/// and that footprint held nothing else of it: the region `R` the face gives up, between
/// the run and `kept`'s new pcurve, holds no other loop or edge of `across`.
///
/// Proved in two parts, on `across`'s region as it stands (the run's loop not yet
/// rewritten):
/// - `kept`'s new pcurve lies inside that region: each piece of it is proved inside
///   ([`scx_brep::Face::side_of_cell`] of its certified enclosure in uv), a piece the
///   boundary may reach split in two. So it crosses no loop or edge of `across` and lies
///   in no hole. A piece at an end of the pcurve that the boundary reaches (it meets the
///   run there, at a vertex of both) is taken when its image ([`Surface::box_over`]) lies
///   within that vertex's reach, and the gap of `kept`'s pcurve image from `kept`, of it:
///   within the resolution of the vertex, nothing is resolved. Such a piece is split until
///   it is (it shrinks to the pcurve's end, which lies within those of the vertex). A piece away from the ends still near the boundary when its uv extent is
///   under the zone both ways (on a cylinder, `u` and `v` are lengths) keeps the face:
///   `kept` runs within the resolution of an edge of `across`.
/// - So every other loop lies wholly inside `R` or wholly outside it, and one point of it
///   tells which: its sample (the middle of its first use with a pcurve, as the full
///   check's nesting test reads it) lies on the same side of the run's loop alone as of
///   the loop written, both proved; else it lies in `R` (or the sides do not show) and
///   the face is kept.
///
/// `R` lies inside the region, bounded by the run on one side and `kept` on the other, so
/// an edge of the run's own loop in `R` would leave `kept` outside the region: the first
/// part refuses it. One unit of work is charged per piece and per point asked.
#[allow(clippy::too_many_arguments)]
fn covers(
    m: &Imprint,
    c: &Collapse,
    surface: &Surface,
    (written, fitted): (&[scx_brep::ExactLoop], &[scx_brep::FittedUse]),
    at: usize,
    zone: f64,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let defect = super::defect;
    let face = m.draft.face(c.across).ok_or_else(defect)?;
    let rec = face.record();
    let (Some(new), Some(old)) = (
        written.get(at).map(scx_brep::ExactLoop::record),
        rec.loops.get(at),
    ) else {
        return Ok(false);
    };
    // a strip is kept along one edge
    let &[
        Kept {
            edge: kept, far, ..
        },
    ] = c.kept.as_slice()
    else {
        return Ok(false);
    };
    let Some(UseGeom::Pcurve { curve, interval }) =
        new.uses.iter().find(|u| u.edge == kept).map(|u| &u.geom)
    else {
        return Ok(false);
    };
    // The image of the pcurve's end lies within its fit's bound (or `far`, the edge's
    // certified gap from the surface, raised into its accuracy) of the edge's end, and that
    // within the vertex's reach of the vertex.
    let geom = m.draft.edge(kept).ok_or_else(defect)?.geometry();
    let off = fitted
        .iter()
        .filter(|u| u.edge == kept)
        .map(|u| u.bound)
        .chain(geom.accuracy.as_deref().map(|r| r.acc.length().mm()))
        .fold(far, f64::max);
    let ends = geom.ends.map(|v| {
        m.draft.vertex(v).map(|v| {
            let r = v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
            (v.point(), r + off)
        })
    });
    let [Some(e0), Some(e1)] = ends else {
        return Err(defect());
    };
    // Whether the box `b` lies within `r` of `p`: its farthest corner.
    let within = |b: scx_num::extent3d::Extent3d, (p, r): (scx_num::vector3d::Point3, f64)| {
        let (lo, hi) = (b.min(), b.max());
        let far = |a: f64, b: f64, c: f64| (a - c).abs().max((b - c).abs());
        let d = Vec3::new(
            far(lo.x, hi.x, p.x),
            far(lo.y, hi.y, p.y),
            far(lo.z, hi.z, p.z),
        );
        d.length() * (1.0 + gamma(4)) <= r
    };
    let aim = zone / 64.0;
    let (first, last) = (interval.min(), interval.max());
    let mut todo = vec![(first, last)];
    while let Some((s, t)) = todo.pop() {
        budget.charge(1)?;
        // Each side within `aim` of a point the piece reaches: grown by it, an enclosure.
        let Some(extent) = curve.extent_over(s, t, aim) else {
            return Ok(false);
        };
        let Some(cell) = extent.expanded(aim) else {
            return Ok(false);
        };
        match face.side_of_cell(cell) {
            Some(UvSide::Inside) => continue,
            Some(UvSide::Near) => {}
            Some(UvSide::Outside) | None => return Ok(false),
        }
        if (s == first || t == last)
            && surface
                .box_over(cell)
                .is_some_and(|b| within(b, e0) || within(b, e1))
        {
            continue;
        }
        let (lo, hi) = (extent.min(), extent.max());
        let mid = 0.5 * (s + t);
        let end = s == first || t == last;
        if (!end && hi.x - lo.x < zone && hi.y - lo.y < zone) || !(s < mid && mid < t) {
            return Ok(false);
        }
        todo.push((s, mid));
        todo.push((mid, t));
    }
    // One loop alone, as a face's only loop.
    let alone = |lp: &LoopRecord| FaceRecord::new(surface.clone(), rec.sides, vec![lp.clone()]);
    let (old, new) = (alone(old), alone(new));
    for (i, lp) in rec.loops.iter().enumerate() {
        if i == at {
            continue;
        }
        let Some(p) = lp.uses.iter().find_map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
            UseGeom::Point(_) => None,
        }) else {
            return Ok(false);
        };
        budget.charge(1)?;
        match (old.contains_uv(p), new.contains_uv(p)) {
            (Some(a @ (UvSide::Inside | UvSide::Outside)), Some(b)) if a == b => {}
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// How face `f` collapses, where it is a lens: on a plane, a cylinder or a cone (where its
/// loop bounds only what lies between its edges), or on a ball ([`lenses`] refuses such a one, whichever
/// side of its loop it is), one loop of two uses of two edges between
/// the same two vertices, running opposite ways round it, each used by one other face (not
/// the same one); the two run alongside each other within the wider of their reaches
/// ([`alongside`]), and the one kept lies strictly within it of the face across the other
/// (PF2788: at the bar is not the same place). Of the two, the one kept is the one nearer
/// the face across the other (its certified gap to that face's surface), then the lower id.
/// `None` keeps the face.
fn lens(
    m: &Imprint,
    f: FaceId,
    crossings: &OwnCrossings,
    reaches: &Reaches,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Collapse> {
    let zone = doc.resolution().zone().mm();
    let face = m.draft.face(f)?;
    if !matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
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
    let from = |[s, e]: [VertexId; 2], sense: Sense| match sense {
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
    let least = reaches.least(m, crossings, ga, gb);
    let tol = reaches.bar(a, least).max(reaches.bar(b, least));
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
        let Some(far) = strictly_within((run.curve(), &over), &surface, tol, zone, budget, stop)
        else {
            continue;
        };
        if best.is_none_or(|(d, ..)| far < d) {
            best = Some((far, kept, gone, onto));
        }
    }
    let (far, kept, gone, across) = best?;
    // A band no wider than `tol` along the longer of its two edges: their lengths' upper
    // brackets times `tol`.
    let area = longest(&ra).max(longest(&rb)) * tol * (1.0 + gamma(4));
    Some(Collapse {
        face: f,
        kept: vec![Kept {
            edge: kept,
            far,
            width: tol,
            area,
        }],
        gone: vec![gone],
        cuts: Vec::new(),
        across,
        strip: false,
    })
}

/// A certified upper bound on how far `curve` over `over` lies from `surface`, where that is strictly under
/// `tol`. Read to a 64th of the zone, and where that leaves `tol` between the bounds, once more until it is
/// settled or the bounds are [`TIE`] of `tol` apart (PF12536: a lens 9.99e-6 deep was kept, its bounds 1.6e-7
/// wide about 1e-5, and the check found its two edges to be one). A gap within the rounding of the coordinates
/// of `tol`, or left open by the second reading, is not under it: what is exactly that deep stays.
///
/// A `tol` under the zone is how thick a lens that stands is ([`Reaches::least`]), its end as deep as that but
/// for rounding: a closer reading would tell the one from the other by the rounding alone, so there is none.
// perf: the second search only where the first straddles `tol`, a face within a 64th of the zone of the limit.
fn strictly_within(
    (curve, over): (&scx_curve::Curve, &Extent1d),
    surface: &Surface,
    tol: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let mut gap = |aim| curve_surface_gap(curve, over, surface, aim, budget, stop).ok();
    let first = gap(Aim::Width(zone / 64.0))?;
    if first.upper() < tol {
        return Some(first.upper());
    }
    if first.lower() >= tol || tol < zone {
        return None;
    }
    let ends = [over.min(), over.max()].map(|t| curve.point(t));
    let under = tol - rounding_of_copies(size_of(&ends)).mm();
    let second = gap(Aim::Decide {
        allowance: under,
        width: TIE * tol,
    })?;
    (second.exceeds(under) == Some(false)).then_some(second.upper())
}

/// An upper bound on the length of the edge `r`.
fn longest(r: &Run) -> f64 {
    let [s, t] = r.over();
    Extent1d::new(s, t)
        .and_then(|over| r.curve().length_bracket(over, 0.0).ok())
        .map_or(f64::INFINITY, |b| b.upper)
}

/// Edges end to end, each with the sense it runs in, and the first vertex and the last.
type Joined = (Vec<(EdgeId, Sense)>, [VertexId; 2]);

/// The edges of `kept`, each with the sense it runs in from the first vertex to the last where they
/// are joined end to end in their order, and those two vertices.
fn end_to_end(m: &Imprint, kept: &[Kept]) -> Option<Joined> {
    let ends = |e: EdgeId| Some(m.draft.edge(e)?.geometry().ends);
    let [first, rest @ ..] = kept else {
        return None;
    };
    let [mut from, at] = ends(first.edge)?;
    if let Some(next) = rest.first()
        && !ends(next.edge)?.contains(&at)
    {
        from = at;
    }
    let start = from;
    let mut out = Vec::with_capacity(kept.len());
    for &Kept { edge: e, .. } in kept {
        let [a, b] = ends(e)?;
        let (sense, to) = match (a == from, b == from) {
            (true, _) => (Sense::Forward, b),
            (false, true) => (Sense::Reversed, a),
            (false, false) => return None,
        };
        out.push((e, sense));
        from = to;
    }
    Some((out, [start, from]))
}

/// How face `f` collapses, where it is a lens with a chain of edges on one side (PF7022): as [`lens`]
/// reads two edges, one edge and the chain of the loop's others, end to end between the same two
/// vertices. Cut at the feet of the chain's inner vertices, the one edge runs alongside each edge of the
/// chain within the wider of the two's own reaches, and that edge lies strictly within the same of the
/// face across the one; an inner vertex stands within the narrower of those either side of it. So how
/// loose an edge is says nothing of the chain past its ends, and a chain of two is taken wherever the
/// check would read it as the one edge held twice (its bar is the wider of the one's reach and the
/// narrower of the two's). The chain is kept: what meets it from beyond at an inner vertex (a chamfer's
/// own edge where a lens closes past its rim) stays where it is, and the face across the one edge runs
/// along the chain. The check reads the two sides, kept apart, as one edge held twice
/// (`EdgeAlongChain`). `None` keeps the face.
// perf: per face left with one loop of three to eight edges, the edges' other faces; the proofs only
// where the chain's vertices stand within reach of the one edge. +0.2 to 0.4 % on 64 pins across a
// plate's holes, no lens among them (88, PF7022).
fn chain_lens(
    m: &Imprint,
    f: FaceId,
    crossings: &OwnCrossings,
    reaches: &Reaches,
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
    let [lp] = face.record().loops.as_slice() else {
        return None;
    };
    let n = lp.uses.len();
    if !(3..=LONGEST_CHAIN).contains(&n) {
        return None;
    }
    let mut across = Vec::with_capacity(n);
    for u in &lp.uses {
        across.push(other(m, u.edge, f)?);
    }
    let run = |e: EdgeId| match &m.draft.edge(e)?.geometry().shape {
        EdgeShape::Curve { curve, interval } => {
            Run::new(curve.clone(), [interval.min(), interval.max()], true)
        }
        EdgeShape::Collapsed => None,
    };
    let runs = lp
        .uses
        .iter()
        .map(|u| run(u.edge))
        .collect::<Option<Vec<_>>>()?;
    'one: for (i, one) in lp.uses.iter().enumerate() {
        let (Some(whole), Some(&onto)) = (runs.get(i), across.get(i)) else {
            return None;
        };
        // the others in the loop's order, from the one's end back to its start
        let others: Vec<usize> = (1..n).map(|k| (i + k) % n).collect();
        if others.iter().any(|&k| across.get(k) == Some(&onto)) {
            continue;
        }
        let least = (others.iter())
            .filter_map(|&k| Some(reaches.least(m, crossings, onto, *across.get(k)?)))
            .fold(reaches.zone, f64::min);
        let own = reaches.bar(one.edge, least);
        let mut within = Vec::with_capacity(n - 1);
        for &k in &others {
            within.push(own.max(reaches.bar(lp.uses.get(k)?.edge, least)));
        }
        // the feet on the one of the chain's inner vertices, in its own direction
        let [s, t] = whole.over();
        let over = Extent1d::new(s, t)?;
        let forward = one.sense == Sense::Forward;
        let mut cuts = vec![if forward { t } else { s }];
        for (&k, tols) in others.iter().zip(within.windows(2)) {
            let (u, r) = (lp.uses.get(k)?, runs.get(k)?);
            let [a, b] = r.over();
            let end = if u.sense == Sense::Forward { b } else { a };
            let p = r.curve().point(end);
            let Ok(scx_num::invert::Inversion::Inside(foot)) =
                whole.curve().invert_within(p, Some(&over), budget, stop)
            else {
                continue 'one;
            };
            let last = *cuts.last()?;
            let on = if forward {
                foot.at < last
            } else {
                foot.at > last
            };
            if tols.iter().any(|&tol| foot.distance > tol) || !on {
                continue 'one;
            }
            cuts.push(foot.at);
        }
        cuts.push(if forward { s } else { t });
        let mut kept = Vec::with_capacity(n - 1);
        let surface = m.draft.face(onto)?.surface();
        for ((&k, &tol), cut) in others.iter().zip(&within).zip(cuts.windows(2)) {
            let (u, r) = (lp.uses.get(k)?, runs.get(k)?);
            let &[x, y] = cut else {
                return None;
            };
            let Some(piece) = Run::new(whole.curve().clone(), [x.min(y), x.max(y)], true) else {
                continue 'one;
            };
            // the chain runs the loop's way from the one's end: against the one where its use does
            let against = u.sense == one.sense;
            if !alongside(&piece, r, against, tol, budget, stop) {
                continue 'one;
            }
            let [a, b] = r.over();
            let over = Extent1d::new(a, b)?;
            let Some(far) = strictly_within((r.curve(), &over), surface, tol, zone, budget, stop)
            else {
                continue 'one;
            };
            kept.push(Kept {
                edge: u.edge,
                far,
                width: tol,
                area: longest(&piece).max(longest(r)) * tol * (1.0 + gamma(4)),
            });
        }
        return Some(Collapse {
            face: f,
            kept,
            gone: vec![one.edge],
            cuts: cuts.get(1..n - 1)?.to_vec(),
            across: onto,
            strip: false,
        });
    }
    None
}

/// What [`crevice`] reads of a face: the face `across` it lies under, and its collapse where
/// it is a strip.
struct Crevice {
    across: FaceId,
    /// The strip's collapse, where the face is one: one loop of three uses or more of
    /// distinct edges, every one but `kept` bounding `across`.
    strip: Option<Collapse>,
    /// Whether the face, no strip, is pinched onto `across` by a third face (PF2894): a
    /// far edge on another face of the operand `across` comes from, within the zone of the
    /// surface of `across` all along (a drill or a slot cutting the shank at the crevice's
    /// end). Refused ([`lenses`]): kept, its walls are built crossing.
    pinched: bool,
    /// Whether the face, at or above the bar, lies within the two faces' own records of
    /// `across` (PF3115, [`walls_records`]): one place with it as the full check reads the
    /// pair. Refused ([`lenses`]): kept, its walls are read as crossing.
    within_records: bool,
}

/// The face across edge `e` from face `f`: `e`'s other face where it has two fins, one on
/// `f` and one on another face.
fn other(m: &Imprint, e: EdgeId, f: FaceId) -> Option<FaceId> {
    match m.draft.edge(e)?.adjacency().fins.as_slice() {
        [x, y] if x.face == f && y.face != f => Some(y.face),
        [x, y] if y.face == f && x.face != f => Some(x.face),
        _ => None,
    }
}

/// Whether face `f` is a crevice (PF2672, PF2762): a face on a cylinder folded back under
/// one face `across`, also on a cylinder, every point of it within its spread (below) of
/// the surface of `across`, and that within the widest reach ([`Reaches`]) of its edges
/// that `across` does not bound and the widest of those it does, the wider of the two (and
/// strictly within it: PF2788), as a lens's two edges are ([`lens`]). Such a face is no
/// face at the resolution. Where it is a strip ([`Crevice::strip`]) `across` runs along
/// `kept` in the place of the others; any other crevice cannot be collapsed so, and the op
/// refuses it ([`lenses`]). The screw union's
/// hole-wall strip (`seated` at 1.1e-5 to 1.9e-5): once the lens under the head is
/// collapsed, the hole's wall between the shank's crossings is bounded by the shank's wall
/// on three sides and the plate's bottom face on the fourth, a crevice up to the screw's
/// offset wide and the plate deep; it fails the full check (`FacesCross`). The pin fills it
/// at 1.1e-5 (11 faces, its level-2 check clean) and refuses at 1.2e-5 (`make_faceuse`).
/// A hole drilled into the shank across the crevice's end, or a slot cut into it beside
/// the end, leaves a crevice whose far side is more than one edge (ls-review-2): no strip.
///
/// `across` is the face on a cylinder that bounds the most of the face's uses (alone, else
/// no crevice), and every edge the two share folds back ([`folds_back`]): `across` lies
/// over the face, not running on from it.
///
/// The spread is proved, not sampled. The face does not wrap its cylinder, so the ruling
/// through any of its points meets its boundary, at a point of an edge's pcurve within the
/// face's height along its own axis. That point lies within its use's bound of the edge.
/// An edge `across` does not bound lies, with its accuracy, within its certified gap
/// ([`curve_surface_gap`]) of the surface of `across`; one `across` bounds lies within the
/// bound of `across`'s use of it (the zone where none is recorded, [`near_bound`]) or,
/// where that is the zone or wider, its certified gap from that surface, the nearer. The
/// distance from the surface of `across` is the same all along its axis, so the ruling adds
/// the face's height times the difference of the axes' directions. A vertex of an edge
/// `across` does not bound farther from its surface than the bar plus its own reach shows
/// first, in closed form, that no point near it is within the bar: no crevice, and no gap
/// is searched. Nor is one where the axes' turn over the face's height is past the bar.
fn crevice(
    m: &Imprint,
    f: FaceId,
    crossings: &OwnCrossings,
    reaches: &Reaches,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Crevice> {
    let zone = doc.resolution().zone().mm();
    let face = m.draft.face(f)?;
    let Surface::Cylinder(own) = face.surface() else {
        return None;
    };
    let rec = face.record();
    let uses: Vec<&scx_brep::EdgeUse> = rec.loops.iter().flat_map(|lp| &lp.uses).collect();
    let others: Vec<FaceId> = uses
        .iter()
        .map(|u| other(m, u.edge, f))
        .collect::<Option<_>>()?;
    // `across`: the face on a cylinder bounding the most uses, alone.
    let mut count = BTreeMap::<FaceId, usize>::new();
    for &o in &others {
        if matches!(m.draft.face(o)?.surface(), Surface::Cylinder(_)) {
            *count.entry(o).or_default() += 1;
        }
    }
    let most = count.values().copied().max()?;
    if most == others.len() {
        return None;
    }
    // Tied, the one whose every shared edge folds back, alone (the shank's wall over a
    // crevice whose end a drill cuts, the drill's wall bounding as many uses, PF2894).
    let tops: Vec<FaceId> = count
        .iter()
        .filter(|&(_, &c)| c == most)
        .map(|(&g, _)| g)
        .collect();
    let across = if let &[g] = tops.as_slice() {
        g
    } else {
        let folded: Vec<FaceId> = tops
            .into_iter()
            .filter(|&g| {
                uses.iter()
                    .zip(&others)
                    .filter(|&(_, &o)| o == g)
                    .all(|(u, _)| folds_back(m, [f, g], u.edge) == Some(true))
            })
            .collect();
        let &[g] = folded.as_slice() else {
            return None;
        };
        g
    };
    // PF6253: two walls decided to cross in two lines bound a lens or a crescent, which its
    // ends close however thin it is; a wall parted in it leaves a piece within the reach of
    // the other all over, and the lens's own end beside it.
    if operand_faces(m, f, across).is_some_and(|[x, y]| crossings.lines(Side::A, x, y).is_some()) {
        return None;
    }
    let Surface::Cylinder(theirs) = m.draft.face(across)?.surface().clone() else {
        return None;
    };
    let (mut near, mut far_side) = (Vec::new(), Vec::new());
    for (u, &o) in uses.iter().zip(&others) {
        if o == across {
            near.push(*u);
        } else {
            far_side.push(*u);
        }
    }
    let mut shared: Vec<EdgeId> = near.iter().map(|u| u.edge).collect();
    shared.sort_unstable();
    shared.dedup();
    if !shared
        .iter()
        .all(|&e| folds_back(m, [f, across], e) == Some(true))
    {
        return None;
    }
    let widest = |us: &[&scx_brep::EdgeUse]| {
        us.iter()
            .map(|u| reaches.reach(u.edge))
            .fold(0.0_f64, f64::max)
    };
    let bar = widest(&far_side).max(widest(&near));
    // The bar before PF2788: a crevice between the two is read (a pinched one refused), not
    // collapsed.
    let summed = widest(&far_side) + widest(&near);
    // A vertex of the far side past the bar (and its own reach) from the surface of
    // `across`, in closed form: no crevice.
    let frame = theirs.frame();
    let (o, z): (scx_num::vector3d::Point3, Vec3) = (frame.origin(), frame.z().into());
    let r_across = theirs.radius().mm();
    for u in &far_side {
        for v in m.draft.edge(u.edge)?.geometry().ends {
            let v = m.draft.vertex(v)?;
            let w = v.point() - o;
            let off = ((w - z * w.dot(z)).length() - r_across).abs();
            let reach = v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
            if off * (1.0 - gamma(8)) > summed + reach {
                return None;
            }
        }
    }
    // The face's box in uv: its loops' extents (the face lies inside its loops).
    let aim = zone / 64.0;
    let mut bx: Option<(Ivl, Ivl)> = None;
    for u in &uses {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return None;
        };
        // Each side within `aim` of a point the pcurve reaches, or its certified enclosure.
        let b = curve.extent_over(interval.min(), interval.max(), aim)?;
        let (lo, hi) = (b.min(), b.max());
        let (us, vs) = (
            Ivl::new(lo.x - aim, hi.x + aim),
            Ivl::new(lo.y - aim, hi.y + aim),
        );
        bx = Some(bx.map_or((us, vs), |(a, b)| (a.hull(us), b.hull(vs))));
    }
    let (us, vs) = bx?;
    if us.hi - us.lo >= 2.0 * PI * own.radius().mm() {
        return None;
    }
    let (a, b): (Vec3, Vec3) = (own.frame().z().into(), z);
    let b = if a.dot(b) < 0.0 { -b } else { b };
    let tilt = (a - b).length() + 4.0 * f64::EPSILON;
    let height = vs.hi - vs.lo;
    // The spread in closed form, whatever the boundary's bounds (a drill's mouth closed onto
    // `across` within the resolution bounds its use by its gap from the face's surface,
    // PF2894): every point of the face lies on its own cylinder, within the radii's
    // difference, the distance of its axis's point at its height from the axis of `across`,
    // and its radius times the axes' angle squared of that surface. The distance between
    // two lines is convex along either, so its largest over the face's height is at an end.
    let axis_off = |v: f64| {
        let w = own.frame().origin() + a * v - o;
        let scale = (w.length() + 1.0) * gamma(8);
        (w - z * w.dot(z)).length() + scale
    };
    let r_own = own.radius().mm();
    let closed =
        ((r_own - r_across).abs() + axis_off(vs.lo).max(axis_off(vs.hi)) + r_own * tilt * tilt)
            * (1.0 + gamma(8));
    // perf: the spread below is the lesser of this and of the boundary's gaps plus the ruling's
    // turn. Where the turn alone reaches the bar too (a letter's cap beside its side, the axes
    // square), no gap can bring it under, and none is searched.
    if closed >= summed && height * tilt >= summed {
        return None;
    }
    let acc = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    // Each boundary point's distance from the surface of `across`, at most.
    let mut worst = 0.0_f64;
    let mut gaps = Vec::with_capacity(far_side.len());
    for u in &uses {
        let eg = m.draft.edge(u.edge)?.geometry();
        let gap = if far_side.iter().any(|x| x.edge == u.edge) {
            let EdgeShape::Curve { curve, interval } = &eg.shape else {
                return None;
            };
            let over = Extent1d::new(interval.min(), interval.max())?;
            let g = curve_surface_gap(
                curve,
                &over,
                &Surface::Cylinder(theirs),
                Aim::Width(aim),
                budget,
                stop,
            )
            .ok()?
            .upper();
            gaps.push((u.edge, g));
            g + acc(eg.accuracy.as_deref())
        } else {
            // On `across`'s surface within the bound of its use there: the edge's own
            // accuracy may have been raised by a collapse onto another face (the lens over
            // the crevice keeping the shank's rim, PF2763). A use with no recorded bound is
            // within the zone; where the bound is that wide, the edge's certified gap from
            // the surface of `across` bounds the same distance and is taken where nearer
            // (the shank's rim on the shank, a few 1e-14).
            let bound = near_bound(m, across, u.edge, zone)?;
            if bound < zone {
                bound
            } else {
                let EdgeShape::Curve { curve, interval } = &eg.shape else {
                    return None;
                };
                let over = Extent1d::new(interval.min(), interval.max())?;
                // perf: one gap search per such edge of a face read this far (a crevice's
                // spread test).
                curve_surface_gap(
                    curve,
                    &over,
                    &Surface::Cylinder(theirs),
                    Aim::Width(aim),
                    budget,
                    stop,
                )
                .map_or(bound, |g| g.upper().min(bound))
            }
        };
        worst = worst.max(gap + acc(u.bound.as_deref()));
    }
    let spread = ((worst + height * tilt) * (1.0 + gamma(8))).min(closed);
    if spread.is_nan() || spread >= summed {
        return None;
    }
    let above = spread >= bar;
    // A strip: one loop, three uses or more of distinct edges, one of them `kept`.
    let mut edges: Vec<EdgeId> = uses.iter().map(|u| u.edge).collect();
    edges.sort_unstable();
    edges.dedup();
    // The face lies on its cylinder inside its uv box, whose area there is `r du dv`.
    let area = own.radius().mm() * (us.hi - us.lo) * height * (1.0 + gamma(4));
    let strip = match (rec.loops.len(), far_side.as_slice(), gaps.as_slice()) {
        (1, &[kept], &[(_, far)]) if uses.len() >= 3 && edges.len() == uses.len() => {
            Some(Collapse {
                face: f,
                kept: vec![Kept {
                    edge: kept.edge,
                    far,
                    width: spread,
                    area,
                }],
                gone: near.iter().map(|u| u.edge).collect(),
                cuts: Vec::new(),
                across,
                strip: true,
            })
        }
        _ => None,
    };
    // Pinched (PF2894): a far edge on a face of the operand `across` comes from (not a piece
    // of the same operand face, nor on the same cylinder: the shank's wall split in two by
    // the head), within the zone of the surface of `across` all along. The shank drilled or
    // slotted at the crevice's end, where its wall leaves the hole's within the resolution
    // (ls-review-3): kept, the build reads the crevice's walls as crossing (`FacesCross`,
    // depth near the drill's radius), so the op refuses it as thinner than the resolution,
    // as it did while the lens over the crevice was collapsed (the summed bar).
    let of = piece_of(m, across);
    // A face of the operand `across` comes from, other than its own face and not on the
    // same cylinder (the shank's wall split in two by the head): a drill's or a slot's wall.
    let third = |h: FaceId| {
        !on_cylinder(m, h, &theirs, zone)
            && piece_of(m, h)
                .zip(of)
                .is_some_and(|(h, of)| h.0 == of.0 && h.1 != of.1)
    };
    let pinched = strip.is_none()
        && piece_of(m, f).zip(of).is_some_and(|(x, of)| x.0 != of.0)
        && (gaps
            .iter()
            .any(|&(e, g)| g < zone && other(m, e, f).is_some_and(third))
            || beside_fold(m, across, f, &shared, &third, zone, budget, stop)?);
    // At or above the bar but within the walls' own records (PF3115): the seated screw's
    // union 1.0001e-5 to 1.0145e-5 off its hole, its crevice at most that wide, while the
    // shank's wall carries its band rims' bounds of up to 1.0152e-5. The full check reads
    // the two walls within that as one place and the crevice as them crossing
    // (`FacesCross`, depth up to the crevice's breadth); kept, the body fails it.
    let within_records = above && spread < walls_records(m, [f, across]);
    match (above, strip) {
        // At or above the resolution somewhere a strip is a face of the result (clause (e)),
        // and so is any other crevice but a pinched one or one within its walls' records:
        // no crevice, built as it stands.
        (true, _) => (pinched || within_records).then_some(Crevice {
            across,
            strip: None,
            pinched,
            within_records,
        }),
        (false, strip) => Some(Crevice {
            across,
            strip,
            pinched,
            within_records,
        }),
    }
}

/// The widest record the full check reads two walls `[f, across]` of a crevice against
/// (`scx_check`'s pair coincidence, PF3115): each face's accuracy (a use's bound past its
/// edge's own record, [`scx_brep::Face::accuracy`]) and the records of `f`'s rim, its edges
/// and their end vertices, which all lie by `across`. Zero where none is recorded.
fn walls_records(m: &Imprint, [f, across]: [FaceId; 2]) -> f64 {
    let acc = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let mut worst = 0.0_f64;
    for (g, rim) in [(f, true), (across, false)] {
        let Some(face) = m.draft.face(g) else {
            continue;
        };
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some(e) = m.draft.edge(u.edge) else {
                continue;
            };
            let held = acc(e.geometry().accuracy.as_deref());
            let bound = acc(u.bound.as_deref());
            if bound > held {
                worst = worst.max(bound);
            }
            if rim {
                worst = worst.max(held);
                for v in e.geometry().ends {
                    worst = worst.max(acc(m.draft.vertex(v).and_then(scx_brep::Vertex::accuracy)));
                }
            }
        }
    }
    worst
}

/// Whether an edge of `across` on a third face (`third`: a slot's wall) runs within the
/// zone of one of the edges `shared` along which face `f` folds back under `across`, all
/// along its length (PF2894): a slot cut into the shank beside the crevice's end leaves a
/// strip of the shank's wall narrower than the resolution between the two, which the full
/// check reads as two edges of one face within coincidence (`EdgesOverlap`). Both ends
/// first, then the whole edge, each by its certified gap ([`nearer_than`]). `None` where a gap
/// is refused. What the budget or the stop ended here [`lenses`] tells.
#[allow(clippy::too_many_arguments)]
fn beside_fold(
    m: &Imprint,
    across: FaceId,
    f: FaceId,
    shared: &[EdgeId],
    third: &dyn Fn(FaceId) -> bool,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<bool> {
    // Only whether each gap is under the zone is asked. A gap of the zone itself, as between the two end
    // arcs of a lens exactly the zone deep, is left straddling it, and is not under it.
    let aim = Aim::Decide {
        allowance: zone,
        width: zone / 64.0,
    };
    let curve_of = |e: EdgeId| match &m.draft.edge(e)?.geometry().shape {
        EdgeShape::Curve { curve, interval } => Some((
            curve.clone(),
            Extent1d::new(interval.min(), interval.max())?,
        )),
        EdgeShape::Collapsed => None,
    };
    let folds: Vec<(scx_curve::Curve, Extent1d)> =
        shared.iter().filter_map(|&e| curve_of(e)).collect();
    let face = m.draft.face(across)?;
    for u in face.record().loops.iter().flat_map(|lp| &lp.uses) {
        if shared.contains(&u.edge) || !other(m, u.edge, across).is_some_and(|h| h != f && third(h))
        {
            continue;
        }
        let Some((c, over)) = curve_of(u.edge) else {
            continue;
        };
        let ends = m.draft.edge(u.edge)?.geometry().ends;
        for (s, s_over) in &folds {
            let mut near = true;
            for v in ends {
                let p = m.draft.vertex(v)?.point();
                if !nearer_than(zone, point_curve_gap(p, s, s_over, aim, budget, stop))? {
                    near = false;
                    break;
                }
            }
            // perf: one curve gap search per third-face edge of `across` whose two ends lie
            // within the zone of a fold of a crevice read this far.
            if near
                && nearer_than(
                    zone,
                    curve_curve_gap(&c, &over, s, s_over, aim, budget, stop),
                )?
            {
                return Some(true);
            }
        }
    }
    Some(false)
}

/// Whether `gap` is proved under `zone`. One the search leaves open about the zone is not: what is
/// exactly that far off stays. `None` for a gap that cannot be measured.
fn nearer_than(zone: f64, gap: Result<Bracket, GapError>) -> Option<bool> {
    match gap {
        Ok(b) | Err(GapError::Undecided { reached: b, .. }) => Some(b.upper() < zone),
        Err(_) => None,
    }
}

/// The widest bound of face `g`'s uses of edge `e` (a use with no recorded bound lies
/// within the body's resolution, so `zone`): how far the edge's curve may lie from `g`'s
/// surface. `None` where `g` does not use `e`.
fn near_bound(m: &Imprint, g: FaceId, e: EdgeId, zone: f64) -> Option<f64> {
    m.draft
        .face(g)?
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| u.edge == e)
        .map(|u| {
            let stated = u.bound.as_deref().and_then(Recorded::stated);
            stated.map_or(zone, |a| a.length().mm())
        })
        .reduce(f64::max)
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

#[cfg(test)]
mod tests {
    //! [`turned_gaps`] on a made cylinder whose wall is moved off its rims, standing for
    //! the turn's change (ls-review-3 F1).
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

    use crate::geom::Operands;
    use crate::tests::hinged::{met, prism};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_surface::Cylinder;
    use scx_testkit::bodies::made::cylinder;

    use super::*;

    const R: f64 = 1.5;

    /// A made cylinder's draft, its wall, and the wall's surface at radius `r`.
    fn moved(r: f64) -> (scx_brep::Draft, FaceId, Surface) {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::new(0.0, 0.0, -4.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let made = cylinder(&frame, Length::from_mm(R), Length::from_mm(5.0), &doc).unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
        (made.body.edit(), made.faces.wall, wall)
    }

    fn run(
        draft: &mut scx_brep::Draft,
        g: FaceId,
        before: &Unturned,
    ) -> (Option<bool>, Vec<Raise>) {
        let zone = Document::default().resolution().zone().mm();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut raised = Vec::new();
        let none = [EdgeId::from_raw(u32::MAX); 2];
        let got = turned_gaps(
            draft,
            g,
            before,
            none,
            zone,
            &mut budget,
            &stop,
            &mut raised,
        );
        (got, raised)
    }

    #[test]
    fn an_edge_already_off_its_surface_before_the_turn_is_not_raised() {
        // The wall 3e-5 off both rims (past the zone, 1e-5) before and after: not the
        // turn's to raise, and the turn changed nothing.
        let (mut draft, g, off) = moved(R + 3e-5);
        draft.edit_face(g, |r| r.surface = off).unwrap();
        let before = Unturned::of(&draft, g).unwrap();
        let (got, raised) = run(&mut draft, g, &before);
        assert_eq!(got, Some(true));
        assert!(raised.is_empty(), "{raised:?}");
        for u in draft
            .face(g)
            .unwrap()
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
        {
            assert!(draft.edge(u.edge).unwrap().geometry().accuracy.is_none());
        }
    }

    #[test]
    fn an_edge_the_turn_moves_past_its_rounding_refuses() {
        // On the wall before, 3e-5 off it after: far past the turn's rounding.
        let (mut draft, g, off) = moved(R + 3e-5);
        let before = Unturned::of(&draft, g).unwrap();
        draft.edit_face(g, |r| r.surface = off).unwrap();
        let (got, raised) = run(&mut draft, g, &before);
        assert_eq!(got, Some(false));
        assert!(raised.is_empty(), "{raised:?}");
    }

    #[test]
    fn an_edge_the_turn_moves_within_its_rounding_is_raised_to_its_gap() {
        // The wall 2e-5 off its rims, each rim recorded at its certified gap (`Measured`);
        // after, 2e-15 farther, within the turn's rounding (about 6e-15 here): raised to the
        // gap now.
        let zone = Document::default().resolution().zone().mm();
        let (mut draft, g, at) = moved(R + 2e-5);
        let (_, _, past) = moved(R + 2e-5 + 2e-15);
        draft.edit_face(g, |r| r.surface = at.clone()).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let rims: Vec<EdgeId> = draft
            .face(g)
            .unwrap()
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        let mut was = BTreeMap::new();
        for &e in &rims {
            let EdgeShape::Curve { curve, interval } =
                draft.edge(e).unwrap().geometry().shape.clone()
            else {
                continue;
            };
            let over = Extent1d::new(interval.min(), interval.max()).unwrap();
            let Ok(gap) = curve_surface_gap(
                &curve,
                &over,
                &at,
                Aim::Width(zone / 64.0),
                &mut budget,
                &stop,
            ) else {
                panic!("no gap");
            };
            if gap.upper() > zone {
                let acc = Accuracy::new(Length::from_mm(gap.upper())).unwrap();
                draft.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Measured,
                }));
                was.insert(e, gap.upper());
            }
        }
        assert!(!was.is_empty());
        let before = Unturned::of(&draft, g).unwrap();
        draft.edit_face(g, |r| r.surface = past).unwrap();
        let (got, raised) = run(&mut draft, g, &before);
        assert_eq!(got, Some(true));
        assert!(!raised.is_empty());
        for r in &raised {
            let Entity::Edge(e) = r.entity else { panic!() };
            let (b, a) = (r.before.length().mm(), r.after.length().mm());
            assert_eq!(Some(&b), was.get(&e));
            assert!(a > b && a - b < 1e-14, "{b:e} -> {a:e}");
        }
    }

    /// A gap a hair under the zone is nearer than it, one a hair over is not, nor one the search leaves
    /// open about it; a gap that cannot be measured is neither.
    #[test]
    fn a_gap_left_open_about_the_zone_is_not_nearer() {
        let zone = 1e-5;
        let flat = Extent1d::new(-5.0, 5.0).unwrap();
        let line = |h: f64| {
            let (o, along) = (Point3::new(0.0, 0.0, h), Vec3::X);
            scx_curve::Curve::Line(scx_curve::Line::new(o, along).unwrap())
        };
        let aim = Aim::near(zone);
        let ask = |a: &scx_curve::Curve, over: &Extent1d, b: &scx_curve::Curve| {
            curve_curve_gap(
                a,
                over,
                b,
                &flat,
                aim,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        for (share, near) in [(0.99, true), (1.01, false)] {
            let gap = ask(&line(share * zone), &flat, &line(0.0));
            assert_eq!(nearer_than(zone, gap), Some(near), "{share}");
        }
        let open = |lower: f64, upper: f64| {
            let reached = Bracket::new(lower, upper).unwrap();
            Err(GapError::Undecided {
                reached,
                why: scx_surface::Short::Precision,
            })
        };
        assert_eq!(nearer_than(zone, open(0.9 * zone, 1.1 * zone)), Some(false));
        assert_eq!(nearer_than(zone, open(0.0, 0.9 * zone)), Some(true));
        assert_eq!(nearer_than(zone, Err(GapError::NotFinite)), None);
    }

    /// Whose the faces are is read once for all the lenses kept on balls, a unit per piece, and not once per
    /// lens. A lens of one operand's own faces stays; one across from the other operand's face, or onto which
    /// such a face was collapsed, straight or through another, names the two.
    #[test]
    fn the_owners_of_thin_faces_are_read_once_for_all() {
        let post = |n: u32, x: f64| {
            let at = |k: u32| {
                let (s, c) = fmath::sin_cos(f64::from(k) * core::f64::consts::TAU / f64::from(n));
                [x + 20.0 * c, 20.0 * s]
            };
            prism(&(0..n).map(at).collect::<Vec<_>>(), [0.0, 5.0])
        };
        for n in [40_u32, 160] {
            let (a, b) = (post(n, 0.0), post(n, 100.0));
            for swapped in [false, true] {
                let ops = if swapped {
                    Operands { a: &b, b: &a }
                } else {
                    Operands { a: &a, b: &b }
                };
                let (_, m) = met(ops);
                let of = |side: Side| -> Vec<(FaceId, FaceId)> {
                    (m.pieces.iter().filter(|(k, _)| k.0 == side))
                        .map(|(k, p)| (k.1, p[0]))
                        .collect()
                };
                let (own, theirs) = (of(Side::B), of(Side::A));
                // each face of the one operand, the next one across it
                let lenses: BTreeMap<FaceId, FaceId> =
                    own.windows(2).map(|w| (w[0].1, w[1].1)).collect();
                let ask = |lenses: &BTreeMap<FaceId, FaceId>,
                           collapsed: &BTreeMap<FaceId, FaceId>,
                           limit: u64,
                           stop: &Stop| {
                    let mut budget = Budget::new(limit);
                    let found = thin_on_balls(&m, lenses, collapsed, &mut budget, stop);
                    (found, budget.used())
                };
                let (free, none) = (Stop::new(), BTreeMap::new());
                let work = (own.len() + theirs.len() + 2 * lenses.len()) as u64;
                let whole = ask(&lenses, &none, work, &free);
                assert!(matches!(whole, (Ok(None), w) if w == work), "{whole:?}");
                let short = ask(&lenses, &none, work - 1, &free);
                assert!(
                    matches!(short, (Err(BooleanError::Exhausted { .. }), _)),
                    "{short:?}"
                );
                let stop = Stop::new();
                stop.set();
                let stopped = ask(&lenses, &none, work, &stop);
                assert!(
                    matches!(stopped, (Err(BooleanError::Cancelled), 0)),
                    "{stopped:?}"
                );
                assert!(matches!(ask(&none, &none, 0, &free), (Ok(None), 0)));
                // a face of the other operand across it
                let (f, g, h) = (own[3], own[7], theirs[5]);
                let names = Some([h.0, f.0]);
                let one = BTreeMap::from([(f.1, h.1)]);
                assert_eq!(ask(&one, &none, u64::MAX, &free).0.unwrap(), names);
                // and one collapsed onto it, straight and through another
                let one = BTreeMap::from([(f.1, own[4].1)]);
                for (collapsed, want) in [
                    (BTreeMap::from([(h.1, f.1)]), names),
                    (BTreeMap::from([(h.1, g.1), (g.1, f.1)]), names),
                    (BTreeMap::from([(g.1, f.1)]), None),
                    (BTreeMap::from([(h.1, g.1)]), None),
                ] {
                    let found = ask(&one, &collapsed, u64::MAX, &free).0.unwrap();
                    assert_eq!(found, want, "{collapsed:?}");
                }
            }
        }
    }
}
