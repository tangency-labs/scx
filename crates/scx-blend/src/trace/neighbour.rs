// Written for solidcorex. Apache-2.0.

//! A link traced on a neighbour's support (row `BL16u`): where one face of the edge meets
//! another face along a smooth (G1) seam and the ball never touches the first, its foot lies
//! on the neighbour the whole length of the link. The run is the ball rolling on the
//! neighbour's support and the edge's other face, on the edge's own spine.
//!
//! The pin's order of work (`Recovery`, the roll-over of a spring curve past a smooth edge)
//! swaps the support across the seam where a traced rail crosses it. A link whose first
//! station is already past the seam has no crossing to swap at, so the swap is made before
//! the march: each smooth neighbour of the face whose foot is off, in the face's loop order,
//! is tried as that slot's support, and the first whose first station has both feet on their
//! faces is marched. The march certifies the run as any other (both rails on their faces,
//! each span proved); a neighbour that does not start on its face, or a march that fails,
//! leaves the link off its face as before ([`TraceError::StartsOutside`]).

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Blend, Section, Side, Size as DefSize, Support};

use super::{Run, Tracer, Whole, first_station, march_run, placeholder};
use crate::TraceError;
use crate::chain::{Reading, read};

/// The faces across the smooth seams of `face`, other than `edge`'s and `other`, each with
/// the seam edge, in the face's loop order and once each.
pub(super) fn smooth_neighbours(
    tracer: &Tracer<'_>,
    face: FaceId,
    other: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, FaceId)>, TraceError> {
    let body = tracer.body;
    let Some(f) = body.face(face) else {
        return Ok(Vec::new());
    };
    let mut out: Vec<(EdgeId, FaceId)> = Vec::new();
    for lp in f.loops() {
        for u in lp.uses() {
            let x = u.record().edge;
            if tracer.edge.covers(x) || out.iter().any(|(e, _)| *e == x) {
                continue;
            }
            let Some(edge) = body.edge(x) else {
                continue;
            };
            let Some(n) = edge.fins().map(|fin| fin.face).find(|g| *g != face) else {
                continue;
            };
            if n == other || out.iter().any(|(_, g)| *g == n) {
                continue;
            }
            match crate::sides(body, x, tracer.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => out.push((x, n)),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
        }
    }
    Ok(out)
}

/// Whether `seam`, an edge of `face`, is a smooth one of those [`smooth_neighbours`] reads: another
/// face than `edge`'s two lies across it. A face can lie across several (a circle in arcs), of
/// which that list has the first alone.
pub(super) fn is_smooth_seam(
    tracer: &Tracer<'_>,
    [face, other]: [FaceId; 2],
    seam: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(edge) = tracer.body.edge(seam).filter(|_| !tracer.edge.covers(seam)) else {
        return Ok(false);
    };
    let across = edge.fins().map(|fin| fin.face).find(|g| *g != face);
    if across.is_none_or(|n| n == other) {
        return Ok(false);
    }
    match crate::sides(tracer.body, seam, tracer.scale, budget, stop) {
        Err(TraceError::Smooth { .. }) => Ok(true),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        _ => Ok(false),
    }
}

/// The smooth seams between `face` and `onto`, `known` (one of them) first: a hole or a notch
/// through the joint of two faces cuts it into several edges.
pub(super) fn smooth_seams(
    tracer: &Tracer<'_>,
    [face, onto]: [FaceId; 2],
    known: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, TraceError> {
    let body = tracer.body;
    let mut out = vec![known];
    for lp in body.face(face).into_iter().flat_map(scx_brep::Face::loops) {
        for u in lp.uses() {
            let x = u.record().edge;
            let joins = |e: scx_brep::Edge<'_>| e.fins().any(|fin| fin.face == onto);
            if tracer.edge.covers(x) || out.contains(&x) || !body.edge(x).is_some_and(joins) {
                continue;
            }
            match crate::sides(body, x, tracer.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => out.push(x),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
        }
    }
    Ok(out)
}

/// The side of `onto`'s support across the smooth seam `seam` from `face`, whose support
/// is on `side`: the same where the two surfaces' natural normals agree there, else the
/// other. `None` where the seam cannot be read.
pub(super) fn side_across(
    body: &Brep,
    seam: EdgeId,
    face: FaceId,
    onto: FaceId,
    side: Side,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Side>, TraceError> {
    let Ok((_, [a, b])) = crate::chain::curve_of(body, seam) else {
        return Ok(None);
    };
    let r = match read(body, seam, 0.5 * (a + b), budget, stop) {
        Ok(r) => r,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Err(_) => return Ok(None),
    };
    let at = |f: FaceId| r.faces.iter().position(|g| *g == f);
    let (Some(i), Some(j)) = (at(face), at(onto)) else {
        return Ok(None);
    };
    let (Some(ni), Some(nj)) = (r.n.get(i), r.n.get(j)) else {
        return Ok(None);
    };
    let agree = ni.dot(*nj);
    Ok(if !agree.is_finite() || agree == 0.0 {
        None
    } else if agree > 0.0 {
        Some(side)
    } else {
        Some(match side {
            Side::Front => Side::Back,
            Side::Back => Side::Front,
        })
    })
}

/// What the edge's own march was started from, for its retry on a neighbour.
pub(super) struct Start<'r> {
    pub(super) reading: &'r Reading,
    pub(super) tm: f64,
    pub(super) seeds: [Point2; 2],
    /// Each slot's seed point in space, before it was found on its face.
    pub(super) near: [Point3; 2],
    pub(super) lims: [f64; 2],
    /// The limits with no reach ([`super::room::Room::caps`]).
    pub(super) caps: [f64; 2],
    pub(super) reach: f64,
    /// The along-edge reach at an oblique end ([`super::room::along_reach`]).
    pub(super) along: f64,
    pub(super) joins: [Option<scx_brep::VertexId>; 2],
    pub(super) size: DefSize,
    /// The setbacks held from the edge where the chamfer is asked so ([`DefSize::Chords`]),
    /// also where the edge's own march keeps constant offsets between straight sections (its
    /// `// perf:` shortcut, `sections_straight`): the run on a neighbour leaves those sections
    /// and is held (row PF5695; the shortcut's constant law carried onto it was a split).
    pub(super) held: Option<DefSize>,
    pub(super) section: Section,
}

/// `swapped`, the support on `onto` that a chamfer held from edge `e` reaches from `was` (on
/// `face`) across their smooth `seam`, led over `face` and what `was` was led over in turn
/// (rulings D59, D70 = B): its foot's distance runs from the spine's point over them to the
/// seam and on. `at` is a `uv` of `was` near the seam. Bare where `onto` is one of the edge's
/// own faces and `face` is not: the section is back on the face it starts on.
///
/// # Errors
///
/// Those of reading the seam's edge.
pub(super) fn led_across(
    body: &Brep,
    e: &crate::link_edge::LinkEdge<'_>,
    was: &Support,
    (face, seam, onto): (FaceId, EdgeId, FaceId),
    at: Point2,
    swapped: Support,
) -> Result<Support, TraceError> {
    let own = e.faces(body);
    if own.contains(&onto) && !own.contains(&face) {
        return Ok(swapped);
    }
    let (curve, span) = crate::chain::curve_of(body, seam)?;
    let lead = scx_surface::blend::RolledOff {
        surface: super::room::led_from(was.shared()),
        seam: curve.clone(),
        span,
        fin: crate::chain::fin_sense(body, seam, face)?,
        seed: at,
        on: [None; 2],
        vertex: None,
        before: None,
    };
    Ok(swapped.led_over(was, lead))
}

/// The run of `tracer`'s edge with slot `k`'s support swapped for a smooth neighbour's
/// (the module docs); `None` where no neighbour starts on its face and marches.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn on_neighbour(
    tracer: &Tracer<'_>,
    start: &Start<'_>,
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let body = tracer.body;
    let size = start.held.clone().unwrap_or_else(|| start.size.clone());
    let (Some(&face), Some(&other)) = (tracer.faces.get(k), tracer.faces.get(1 - k)) else {
        return Ok(None);
    };
    let Some(own) = tracer.blend.supports().get(k).map(Support::side) else {
        return Ok(None);
    };
    for (seam, n) in smooth_neighbours(tracer, face, other, budget, stop)? {
        let Some(side) = side_across(body, seam, face, n, own, budget, stop)? else {
            continue;
        };
        let Some(nf) = body.face(n) else {
            continue;
        };
        if !nf.is_region_proved() {
            continue;
        }
        let near = start.near.get(k).copied().unwrap_or(start.reading.p);
        budget.charge(1)?;
        let seed = match nf.surface().invert(near, None, None, budget, stop) {
            Ok(inv) => inv.foot().at,
            Err(_) => continue,
        };
        let mut seeds = start.seeds;
        let mut faces = tracer.faces;
        if let (Some(s), Some(f)) = (seeds.get_mut(k), faces.get_mut(k)) {
            *s = seed;
            *f = n;
        }
        let [a, b] = tracer.blend.supports();
        let swapped = Support::new(Arc::new(nf.surface().clone()), side, placeholder(seed)?);
        // row PF5695 (ruling D59): a chamfer held from the edge measures its foot on the
        // neighbour along the section from the spine's point, over the edge's own face to
        // their seam and on, as a roll-on piece's ([`super::roll_on`]); read on the
        // neighbour alone, the run's foot where it rolls back onto the edge's face was not
        // the piece's (chain_beside_a_window's slot face, 0.009 apart)
        let swapped = match (&size, tracer.blend.supports().get(k)) {
            (DefSize::Chords(_) | DefSize::Angled { .. }, Some(was)) => {
                let at = start.seeds.get(k).copied().unwrap_or(seed);
                led_across(body, &tracer.edge, was, (face, seam, n), at, swapped)?
            }
            _ => swapped,
        };
        let pair = if k == 0 {
            [swapped, b.clone()]
        } else {
            [a.clone(), swapped]
        };
        // row PF5695: where the seam ends at a vertex of the edge, the station through that
        // vertex has nothing of its section on the edge's face (row PF5629's roll-on piece
        // end, [`super::roll_on::at_seam_vertex`]): known from the topology, never from how
        // near the plane comes to the seam (chain_beside_a_window's round link on the groove,
        // the seam ending at the link's end: read by signs there the foot was behind the
        // seam, and the station refused `Undecided`)
        let pair = match tracer.edge.ends(body) {
            Ok(ends) if size.from_edge() => {
                let mut pair = pair;
                for vertex in ends {
                    for t_v in tracer.edge_t {
                        pair = super::roll_on::at_seam_vertex(
                            body,
                            pair,
                            k,
                            seam,
                            vertex,
                            tracer.blend.spine(),
                            t_v,
                            tracer.tol,
                        );
                    }
                }
                pair
            }
            _ => pair,
        };
        let Ok(blend) = Blend::new(
            pair,
            tracer.blend.spine().clone(),
            size.clone(),
            start.section,
        ) else {
            continue;
        };
        let blend = blend.narrowing_as(&tracer.blend);
        let t = Tracer {
            held: Arc::clone(&tracer.held),
            sides: super::Sides::default(),
            inward: [scx_num::vector2d::Vec2::default(); 2],
            body,
            edge: tracer.edge,
            faces,
            blend,
            edge_t: tracer.edge_t,
            tol: tracer.tol,
            scale: tracer.scale,
            entry: tracer.entry,
            vanish: tracer.vanish,
            zeros: tracer.zeros,
            runs_out: [false; 2],
            extension: [scx_surface::blend::SURFACE_EXTENSION; 2],
            proved: [None, None],
            carries: None,
            settles: false,
            passes_side: [false; 2],
            // the swapped rail is on its face; the other keeps its continued support
            past: {
                let mut past = tracer.past;
                if let Some(p) = past.get_mut(k) {
                    *p = false;
                }
                past
            },
            unrolled: tracer.unrolled,
            stops: tracer.stops,
            cut: tracer.cut,
            swapped: tracer.swapped,
            // the swapped slot is the neighbour's surface
            ruled: {
                let mut r = tracer.ruled;
                if let Some(x) = r.get_mut(k) {
                    *x = false;
                }
                r
            },
            continued: {
                let mut r = tracer.continued;
                if let Some(x) = r.get_mut(k) {
                    *x = false;
                }
                r
            },
            sampled: tracer.sampled,
            exits: tracer.exits,
            exit_past_end: None,
            to_crossing: [super::Past::default(); 2],
            fold: None,
            rim: tracer.rim,
            on_meeting: tracer.on_meeting,
            proofs: tracer.proofs,
            grown: None,
            stretch: super::Stretch::Edge,
            flat_past: [[None; 2]; 2],
            ring_rail: None,
            planned: None,
            far_edge: [None; 2],
            after_exit: tracer.after_exit,
            creased: tracer.creased,
            scanned: tracer.scanned,
        };
        let reading = Reading {
            faces,
            ..*start.reading
        };
        let marched = first_station(&t, &reading, start.tm, seeds, None, &size, budget, stop)
            .and_then(|first| {
                march_run::<Whole>(
                    &t,
                    &reading,
                    (start.tm, reading.p),
                    first,
                    seeds,
                    [start.lims, [start.reach, start.along], start.caps],
                    (start.joins, [false; 2]),
                    size.clone(),
                    start.section,
                    budget,
                    stop,
                )
            });
        match marched {
            Ok(run) => return Ok(Some(run)),
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => {}
        }
    }
    Ok(None)
}
