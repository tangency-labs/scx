// Written for solidcorex. Apache-2.0.
//! The corner Roll-over at a cusp (row `PF22`; the pin's #23442, `rollover::classify_cusp`
//! and ops' `roll_over` with `RollOverKind::Cusp`): a convex round `B1` running tangentially
//! into a concave round `B2`, their common plane face `T` narrowing to zero width at the
//! vertex (the pin's Mixed ring, [`crate::corner::mixed_rounds`]). The pin's Mixed corner is a
//! Coons fill, no rolling ball's surface, so the pin builds no corner there: it blends in two
//! passes, `B1` first.
//!
//! 1. Every asked edge but the cusps' `B2` is blended ([`crate::blend_with`]).
//! 2. What is left of each `B2` that is still a concave edge (a piece the first pass left
//!    smooth or convex has nothing to round: `B2`'s piece between the rails' crossing and the
//!    vertex) is grown into a tangent chain by the concave edges on the first pass's faces
//!    that run on from it (the pin's `concave_chain`): `B1`'s end arc on `B2`'s other face.
//! 3. That chain is blended at `B2`'s size and section, one plain pass: a cusp has no cliff,
//!    so nothing overflows (the pin's `RollOverStep::No` where the chain has no cliff end).
//!
//! Where a pass refuses, the chain's sizes differ, or a cusp is not found, the caller's
//! refusal stands (the pin's: a Roll-over that does not build leaves the first call's
//! refusal). A spent budget or a stop is answered as it is.
//!
//! The pin tags the asked edges (`Picked`) to find `B2`'s pieces after the first pass; here
//! the first pass's [`Changes`] name them: `B2` kept or a new edge with `B2` among its
//! origins.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, FaceId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::corner::{CornerEvent, CornerRoute};
use crate::plan::{Character, character};
use crate::retried::Retried;
use crate::{Bend, BlendAsk, BlendOptions, Blended, EdgeTurn, InsertError, Plan};

/// A corner blended in two passes, at a cusp or at a ledge ([`super::ledge`]): the convex
/// round `B1`'s edge and the concave round `B2`'s.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RollOver {
    pub(crate) convex: EdgeId,
    pub(crate) concave: EdgeId,
}

/// The cusps of `plan`'s corners the routed path refuses as a Mixed corner of rounds: a
/// corner routed [`CornerRoute::RailsCross`] (not of chamfers, which row `PF889` builds in turns) or
/// [`CornerEvent::Mixed`], where the pin's Mixed ring is found
/// ([`crate::corner::mixed_rounds`], the pin's `classify_cusp`). Work: that test's.
///
/// # Errors
///
/// A spent budget or a stop while the ring's faces are read.
pub(crate) fn cusps(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<RollOver>>, InsertError> {
    let (mut found, mut retried) = (Vec::new(), None);
    for corner in plan.corners() {
        let at = corner.vertex();
        let refused = routes.iter().any(|(v, r)| {
            *v == at
                && matches!(
                    r,
                    CornerRoute::RailsCross { .. } | CornerRoute::Built(CornerEvent::Mixed)
                )
        });
        // a corner with an edge beyond the seam (the end face split along a line through the
        // cusp, a boss's cylinder in two halves) is not rolled over: the first pass would
        // leave the convex round's end in an extra piece the second pass does not close. Where
        // the split is of one surface, [`splits_out`] took it out before (#23441); any other
        // is refused before either pass, by the corner's topology alone.
        if !refused || corner.others().len() > 1 {
            continue;
        }
        if let Some(ring) =
            crate::corner::mixed_rounds(body, plan, asks, corner, tol, budget, stop)?
                .owing(&mut retried)
        {
            found.push(RollOver {
                convex: ring.convex,
                concave: ring.concave,
            });
        }
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// Whether `e` stands for an answer to pass on: a spent budget or a stop.
pub(crate) fn passes_on(e: &InsertError) -> bool {
    matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled)
}

/// What [`roll`] gives.
pub(crate) enum Rolled {
    /// The blended body.
    Built(Box<Blended>),
    /// It does not build, for the pass's refusal where a pass refused: the caller's refusal
    /// stands, with this as its reason.
    Refused(Option<Box<InsertError>>),
}

/// `body` with `asks` blended as the Roll-over of `corners` (module docs; at a ledge the second
/// pass ends at the cliff, [`super::ledge`]). Each [`crate::MadeFace`] is named by the chain
/// and the ask of `plan` (the plan of `asks` on `body`): the second pass's by `B2`'s.
///
/// # Errors
///
/// A spent budget or a stop, in either pass or while the chain is read.
pub(crate) fn roll(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corners: &[RollOver],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Rolled, InsertError> {
    let concave: BTreeSet<EdgeId> = corners.iter().map(|c| c.concave).collect();
    // the second pass's size and section: one, the concave rounds' (the pin refuses a
    // roll-over's concave rounds of different sizes)
    let mut second_ask: Option<(&crate::Size, scx_surface::blend::Section)> = None;
    for &e in &concave {
        let Some(a) = crate::corner::ask_of(plan, asks, e) else {
            return Ok(Rolled::Refused(None));
        };
        match second_ask {
            None => second_ask = Some((&a.size, a.section)),
            Some((s, sec)) if *s == a.size && sec == a.section => {}
            Some(_) => return Ok(Rolled::Refused(None)),
        }
    }
    let Some((size, section)) = second_ask else {
        return Ok(Rolled::Refused(None));
    };
    let lead: Vec<BlendAsk> = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a
                .edges
                .iter()
                .copied()
                .filter(|e| !concave.contains(e))
                .collect(),
            ..a.clone()
        })
        .filter(|a| !a.edges.is_empty())
        .collect();
    let first = match crate::blend_with(body, &lead, opts, cx) {
        Ok(first) => first,
        Err(e) if passes_on(&e) => return Err(e),
        Err(e) => return Ok(Rolled::Refused(Some(Box::new(e)))),
    };
    let at = &first.done.body;
    let ball = size.radius().map_or(0.0, Length::mm);
    // what is left of each B2, where it is still concave
    let mut remnants = Vec::new();
    for e in at.edges() {
        let id = e.id();
        let of_b2 = concave.contains(&id)
            || first.done.changes.edges.origins(id).is_some_and(|o| {
                o.iter()
                    .any(|x| matches!(x, Origin::Edge(b) if concave.contains(b)))
            });
        if of_b2 && is_concave(at, id, ball, budget, cx.stop)? {
            remnants.push(id);
        }
    }
    if remnants.is_empty() {
        return Ok(Rolled::Built(Box::new(renamed(first, plan))));
    }
    let faces: BTreeSet<FaceId> = first.made.iter().map(|m| m.face).collect();
    let chain = concave_chain(at, &remnants, &faces, ball, budget, cx.stop)?;
    // each remnant keeps the turn rules of the B2 it is left of; the run-on arcs no remnant
    // owns take the blend's turn (the pin's `remnant_turns`, #25510)
    let mut rules: Vec<EdgeTurn> = Vec::new();
    for &e in chain.iter().filter(|e| remnants.contains(e)) {
        let origins = first.done.changes.edges.origins(e);
        let of = |b: EdgeId| {
            b == e
                || origins
                    .is_some_and(|o| o.iter().any(|x| matches!(x, Origin::Edge(y) if *y == b)))
        };
        rules.extend(
            opts.edge_turns
                .iter()
                .filter(|t| concave.contains(&t.edge) && of(t.edge))
                .map(|t| EdgeTurn { edge: e, ..*t }),
        );
    }
    let ask = BlendAsk {
        edges: chain,
        size: size.clone(),
        section,
    };
    let then = BlendOptions {
        edge_turns: rules,
        ..opts.clone()
    };
    // the second pass (the pin's `RollOverStep::Concave`): no single open round's seam turn
    let pass = crate::insert::Entry::ConcaveChain;
    let second = match crate::insert::blend_as(at, core::slice::from_ref(&ask), &then, pass, cx) {
        Ok(second) => second,
        Err(e) if passes_on(&e) => return Err(e),
        Err(e) => return Ok(Rolled::Refused(Some(Box::new(e)))),
    };
    let Blended {
        done: Done {
            body: out,
            changes: next,
            report,
        },
        made: second_made,
        fills: second_fills,
        removed: second_removed,
    } = second;
    let work = first.done.report.work + report.work;
    let changes: Changes = first.done.changes.then(next, &out, |o| o);
    let mut made = first.made;
    let named = corners.first().map(|c| c.concave);
    made.extend(second_made.into_iter().map(|mut m| {
        if let Some(b2) = named {
            m.edge = b2;
        }
        m
    }));
    let mut fills = first.fills;
    fills.extend(second_fills);
    let mut removed = first.removed;
    removed.extend(second_removed);
    let both = Blended {
        removed,
        ..Blended::new(
            Done::new(out.clone(), changes, crate::insert::reported(&out, work)),
            made,
            fills,
        )
    };
    Ok(Rolled::Built(Box::new(renamed(both, plan))))
}

/// `b` with each made face named by the chain and the ask of `plan` that blend its edge.
fn renamed(mut b: Blended, plan: &Plan) -> Blended {
    for m in &mut b.made {
        if let Some((chain, c)) = plan
            .chains()
            .iter()
            .enumerate()
            .find(|(_, c)| c.chain().links().iter().any(|l| l.edge() == m.edge))
        {
            m.chain = chain;
            m.ask = c.ask();
        }
    }
    b.made.sort_by_key(|m| m.chain);
    b
}

/// Whether `e` is a concave sharp edge of `body`. An edge without two faces, or whose
/// two faces put the material on different sides ([`crate::PlanError::NoBend`]), is no
/// concave sharp edge: answers from the topology and the sides, decided up front. Any
/// other failure to read the edge refuses (the pin's `concave_chain` propagates
/// `is_concave_edge`'s error), rather than being read as "not concave" (PF1218).
fn is_concave(
    body: &Brep,
    e: EdgeId,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    match character(body, e, ball, budget, stop) {
        Ok(c) => Ok(c == Character::Sharp(Bend::Concave)),
        Err(crate::PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(InsertError::Stopped),
        Err(
            crate::PlanError::NoBend { .. }
            | crate::PlanError::Read {
                cause: crate::TraceError::NotTwoFaces { .. },
                ..
            },
        ) => Ok(false),
        Err(e) => Err(InsertError::Plan(e)),
    }
}

/// `remnants` grown by the concave edges on `first` (the first pass's faces) that run on
/// from the chain at one of its vertices, tangent there within the angle tolerance (the
/// pin's `concave_chain`, its `test_g1_continuity`, [`g1`]): `B1`'s end arcs on `B2`'s
/// other face.
fn concave_chain(
    body: &Brep,
    remnants: &[EdgeId],
    first: &BTreeSet<FaceId>,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut chain = remnants.to_vec();
    let mut grew = true;
    while grew {
        grew = false;
        for at in chain.clone() {
            let Some(edge) = body.edge(at) else {
                continue;
            };
            for end in edge.ends() {
                let Some(v) = body.vertex(end) else {
                    continue;
                };
                for next in v.edges().map(scx_brep::Edge::id) {
                    if chain.contains(&next) {
                        continue;
                    }
                    let on_first = body
                        .edge(next)
                        .is_some_and(|n| n.fins().any(|f| first.contains(&f.face)));
                    if !on_first || !is_concave(body, next, ball, budget, stop)? {
                        continue;
                    }
                    if g1(body, at, next, end) {
                        chain.push(next);
                        grew = true;
                    }
                }
            }
        }
    }
    Ok(chain)
}

/// Whether edges `a` and `b` leave their shared vertex `v` along one line, in either sense,
/// within [`PARALLEL_ANGLE_RAD`] (the pin's `test_g1_continuity` at `ang_tol_deg`). Not
/// the chain's joint test, a comparison to rounding: `B1`'s end arc is the first pass's
/// traced round meeting `B2`'s other face, whose tangent there stands off `B2`'s by the
/// trace's accuracy (a sine of about 3e-4 on a peg placed off the axes, 1e-15 on one on
/// them).
fn g1(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    let leave = |e: EdgeId| crate::runout::leaving(body, e, v);
    let (Some(p), Some(q)) = (leave(a), leave(b)) else {
        return false;
    };
    p.cross(q).length() <= scx_num::fmath::sin(PARALLEL_ANGLE_RAD)
}

/// The body with the splits of one surface taken out at each cusp with an edge beyond (pin
/// #23441, `roll_over`'s `remove_splits_of_one_sweep`), and its changes; `None` where there is
/// none. A cusp is a corner [`cusps`] would roll over but for its edges beyond the seam: the
/// mixed rounds' ring holds, and an edge at the vertex that is not asked lies between two
/// faces on one surface ([`scx_surface::same_surface`] over the two faces' boxes), the end
/// face split along a line through the cusp. Each such pair is put on one face's surface and
/// merged across that edge ([`scx_brep::Draft::merge_faces_across`]): the edge at the cusp
/// goes and the pair's other edge stays as the merged face's seam, as the pin's merge keeps
/// it. The cusp is then the corner of three edges the roll-over takes. Where a put or a merge
/// is refused, or the draft does not finish, the body stays as given.
///
/// # Errors
///
/// A spent budget or a stop while the ring's faces are read.
pub(crate) fn splits_out(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Retried<Option<(Brep, Changes)>>, InsertError> {
    let mut retried = None;
    let res = cx.doc.resolution();
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut splits: Vec<(EdgeId, FaceId, FaceId)> = Vec::new();
    for corner in plan.corners() {
        let at = corner.vertex();
        let refused = routes.iter().any(|(v, r)| {
            *v == at
                && matches!(
                    r,
                    CornerRoute::RailsCross { .. } | CornerRoute::Built(CornerEvent::Mixed)
                )
        });
        if !refused || corner.others().len() < 2 {
            continue;
        }
        let one = |e: &scx_brep::Edge<'_>| -> Option<(FaceId, FaceId)> {
            let mut fins = e.fins().map(|f| f.face);
            let (a, b) = (fins.next()?, fins.next()?);
            let (fa, fb) = (body.face(a)?, body.face(b)?);
            let over = fa.bounding_box()?.union(fb.bounding_box()?);
            (fins.next().is_none()
                && a != b
                && scx_surface::same_surface(fa.surface(), fb.surface(), &over, res)
                && same_side(fa.surface(), fb.surface()))
            .then_some((a, b))
        };
        let Some(v) = body.vertex(at) else {
            continue;
        };
        let here: Vec<(EdgeId, FaceId, FaceId)> = v
            .edges()
            .filter(|e| !picked.contains(&e.id()))
            .filter_map(|e| one(&e).map(|(a, b)| (e.id(), a, b)))
            .collect();
        if here.is_empty()
            || crate::corner::mixed_rounds(
                body,
                plan,
                asks,
                corner,
                res.approx().mm(),
                budget,
                cx.stop,
            )?
            .owing(&mut retried)
            .is_none()
        {
            continue;
        }
        for x in here {
            if !splits.iter().any(|s| s.0 == x.0) {
                splits.push(x);
            }
        }
    }
    if splits.is_empty() {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    let mut draft = body.edit();
    for &(e, a, b) in &splits {
        // two splits of one pair: the first merge took the pair's faces
        if draft.edge(e).is_none() || draft.face(a).is_none() || draft.face(b).is_none() {
            continue;
        }
        let Some(onto) = body
            .face(a)
            .map(|f| (f.surface().clone(), Length::from_mm(0.0)))
        else {
            return Ok(Retried {
                value: None,
                retried,
            });
        };
        if crate::own_splits::put(&mut draft, b, &onto, cx).is_none()
            || draft
                .merge_faces_across(e, &BTreeSet::new(), cx.doc)
                .is_err()
        {
            return Ok(Retried {
                value: None,
                retried,
            });
        }
    }
    Ok(Retried {
        value: draft.finish(cx.doc).ok(),
        retried,
    })
}

/// Whether two surfaces [`scx_surface::same_surface`] calls one have the same side out: that
/// test reads no sense. A plane's normal, the other kinds' sense.
fn same_side(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let n = |s: &scx_surface::Plane| Vec3::from(s.normal(Point2::new(0.0, 0.0)));
            n(p).dot(n(q)) > 0.0
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => p.sense() == q.sense(),
        (Surface::Cone(p), Surface::Cone(q)) => p.sense() == q.sense(),
        (Surface::Sphere(p), Surface::Sphere(q)) => p.sense() == q.sense(),
        (Surface::Torus(p), Surface::Torus(q)) => p.sense() == q.sense(),
        _ => a == b,
    }
}
