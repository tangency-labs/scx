// Written for solidcorex. Apache-2.0.
//! The edges a pick runs on into at its ends (the pin's ops `tangent::edge_walk`, behind
//! `blend::tangent_chain`, and `tangent::curve_chain_ordered`).
//!
//! - [`tangent_edge_chain`]: the edges to blend together. The picked edges, each once, in the
//!   order given; then every edge that continues one of them within the caller's angle at a
//!   shared vertex ([`turn_at`]), and so on. An edge does not join when it is passed over,
//!   when it is not between two faces, when it is smooth (its faces meet within the angle all
//!   along it, [`tangent_all_along`]: a seam among them), or when it turns over (proved convex
//!   at the vertex where the edge it continues is proved concave, or the reverse,
//!   [`convex_at`]). A closed edge through a shared vertex leaves it both ways, and joins
//!   where either way continues the edge (row PF2209: the pin's Boolean splits such an edge
//!   where another edge meets it, and its walk runs on into the pieces; scx keeps it whole).
//!   [`ChainWalk`] is the same walk an edge at a time.
//! - [`curve_chain`]: the curve chain a path, rail or boundary pick stands for. The faces play
//!   no part (a one-face edge or a smooth edge joins like any other); at a vertex where more
//!   than one edge continues the edge arriving there the chain does not go on (a branch:
//!   which way the path goes is not the walk's to choose), and a closed edge continues
//!   nothing.
//!
//! **The angles** ([`ChainAngles`], each in radians strictly between 0 and a right angle, the
//! pin's `angle_ok`) are the caller's: `join`, within which an edge continues another at a
//! vertex, and `smooth`, within which faces are tangent (an edge's smoothness and its
//! convexity at a vertex). With `stop_where_creases_close` the chain does not run on, between
//! the same two curved faces, past a vertex where their crease closes
//! ([`crease_closings`](crate::crease_closings)), as two tubes mitred meet (the pin's
//! `tangent_chain_with`, #27683). SolidCraft's fillet picks walk with 2 degrees, half a degree
//! and the stop; [`ChainAngles::one`] is the pin's `tangent_chain` (one angle, no stop).
//!
//! **An edge the proofs cannot settle joins nothing and is named** in
//! [`EdgeChain::undecided`], once: a smoothness that straddles the angle, and an edge whose
//! smoothness or convexity is not read yet (a NURBS face, or three faces at an edge). The pin
//! read a NURBS face's convexity in its kernel; here such an edge stops the chain and says
//! so, rather than joining an edge that may turn over.
//!
//! **Deterministic.** A vertex's edges are visited in id order (the pin's record order), and
//! each edge's smoothness is decided once under the one budget.
//!
//! **No edges** is an empty chain, as [`tangent_face_chain_ordered`](crate::tangent_face_chain_ordered)
//! answers no faces (the pin refused it as an argument error).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, Entity, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::error::{BodyqError, BodyqRefusal};
use crate::face_chain::{Doubt, Undecided};
use crate::joint::{Convexity, Missing, Turn, convex_at, convex_at_param, least_turn_at, turn_at};
use crate::tangent::{Tangency, tangent_all_along};

/// The edges of a tangent chain.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct EdgeChain {
    /// The picks (each once, in order), then the edges that joined, in the order they joined.
    pub edges: Vec<EdgeId>,
    /// The edges met that continue the chain but were neither smooth nor proved not (or
    /// whose convexity is not read), in the order met.
    pub undecided: Vec<Undecided>,
}

/// The tolerances of a [`tangent_edge_chain`] walk (the pin's `ChainAngles`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainAngles {
    /// Edges meeting at less than this (radians) at a shared vertex continue one another.
    pub join: f64,
    /// Faces meeting at less than this (radians) all along an edge make it smooth, with
    /// nothing to round; it also decides each edge's convexity at the vertex and where a
    /// crease closes.
    pub smooth: f64,
    /// Whether the chain stops at a vertex where the crease of two curved faces closes.
    pub stop_where_creases_close: bool,
}

impl ChainAngles {
    /// One angle for joining and for smoothness, no stop at closing creases (the pin's
    /// `ChainAngles::one`, the walk of its `tangent_chain`).
    #[must_use]
    pub const fn one(angle: f64) -> Self {
        Self {
            join: angle,
            smooth: angle,
            stop_where_creases_close: false,
        }
    }
}

/// The distinct faces of `e`'s fins, sorted.
fn faces(body: &Brep, e: EdgeId) -> Vec<scx_brep::FaceId> {
    let mut out: Vec<_> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    out.sort_unstable();
    out.dedup();
    out
}

/// Whether `e` and `f` lie between the same two faces (the pin's `same_faces`).
fn same_faces(body: &Brep, e: EdgeId, f: EdgeId) -> bool {
    let fe = faces(body, e);
    fe.len() == 2 && fe == faces(body, f)
}

/// Whether `e` lies between two faces, neither a plane (the pin's `between_curved`): where a
/// crease can close (two planes meet at one angle all along their line, and a plane with a
/// curved face does not come to touch it at a point of their edge).
fn between_curved(body: &Brep, e: EdgeId) -> bool {
    let fs = faces(body, e);
    fs.len() == 2
        && fs.iter().all(|&f| {
            body.face(f)
                .is_some_and(|x| !matches!(x.surface(), scx_surface::Surface::Plane(_)))
        })
}

/// Refuses an angle outside `(0, pi / 2)` (the pin's `angle_ok`).
fn angle_ok(angle: f64) -> Result<(), BodyqError> {
    if angle > 0.0 && angle < core::f64::consts::FRAC_PI_2 {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// The refusal of an edge the body does not have.
const fn no_edge(e: EdgeId) -> BodyqError {
    BodyqError::Refused(BodyqRefusal::NoEntity {
        entity: Entity::Edge(e),
    })
}

/// `ids`, each once in the order given, each refused when `body` does not have it.
fn picked(body: &Brep, ids: &[EdgeId]) -> Result<Vec<EdgeId>, BodyqError> {
    let mut out: Vec<EdgeId> = Vec::with_capacity(ids.len());
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in ids {
        if body.edge(e).is_none() {
            return Err(no_edge(e));
        }
        if seen.insert(e) {
            out.push(e);
        }
    }
    Ok(out)
}

/// The distinct ends of `e`: one for a closed edge.
fn ends(body: &Brep, e: EdgeId) -> Vec<VertexId> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let [s, t] = edge.ends();
    if s == t { vec![s] } else { vec![s, t] }
}

/// The edges at `v` in id order.
fn at_vertex(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.vertex(v)
        .map_or_else(Vec::new, |x| x.edges().map(scx_brep::Edge::id).collect())
}

/// Whether `f` continues `e` at `v` within `angle` (an end with no direction does not). A
/// closed edge through `v` is read both ways ([`least_turn_at`]): the pin's Boolean splits
/// such an edge where another edge meets it, and its walk runs on into the pieces (row
/// PF2209).
fn continues(
    body: &Brep,
    e: EdgeId,
    f: EdgeId,
    v: VertexId,
    angle: f64,
) -> Result<bool, BodyqError> {
    Ok(least_turn_at(body, e, f, v)?.is_some_and(|a| a < angle))
}

/// Whether `f` continues `e` at `v` within `angle` as one curve (the [`curve_chain`] walk: a
/// closed edge continues nothing).
fn continues_as_curve(
    body: &Brep,
    e: EdgeId,
    f: EdgeId,
    v: VertexId,
    angle: f64,
) -> Result<bool, BodyqError> {
    Ok(matches!(turn_at(body, e, f, v)?, Turn::Angle(a) if a < angle))
}

/// An edge's convexity at a vertex as the walk reads it (a closed edge at its start):
/// `Ok(Some(convex))` proved, `Ok(None)` no side to turn over from (tangent faces, undecided,
/// no material, no end, fewer than two faces), `Err(doubt)` not read.
fn side(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    angle: f64,
) -> Result<Result<Option<bool>, Doubt>, BodyqError> {
    // a closed edge has no end to name: it is read at its start, its one vertex (row PF2209)
    let read = match convex_at(body, e, v, angle) {
        Ok(Convexity::NoEnd(Missing::Closed)) => match body.edge(e).map(scx_brep::Edge::shape) {
            Some(scx_brep::EdgeShape::Curve { interval, .. }) => {
                convex_at_param(body, e, interval.min(), angle)
            }
            _ => Ok(Convexity::NoEnd(Missing::Closed)),
        },
        other => other,
    };
    Ok(Ok(match read {
        Ok(Convexity::Convex) => Some(true),
        Ok(Convexity::Concave) => Some(false),
        Ok(_)
        | Err(BodyqError::Refused(
            BodyqRefusal::OneSided { .. } | BodyqRefusal::Collapsed { .. },
        )) => None,
        Err(BodyqError::Unsupported(u)) => return Ok(Err(Doubt::Unsupported(u))),
        Err(e) => return Err(e),
    }))
}

/// Edge `f`'s smoothness as the walk reads it: `Ok(Ok(true))` it joins (proved not smooth),
/// `Ok(Ok(false))` it does not (smooth, or not between two faces), `Ok(Err(doubt))` named.
fn joins(
    body: &Brep,
    f: EdgeId,
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<bool, Doubt>, BodyqError> {
    Ok(match tangent_all_along(body, f, angle, budget, stop) {
        Ok(Tangency::NotTangent { .. }) => Ok(true),
        Ok(Tangency::Tangent { .. })
        | Err(BodyqError::Refused(
            BodyqRefusal::OneSided { .. } | BodyqRefusal::Collapsed { .. },
        )) => Ok(false),
        Ok(Tangency::Undecided { at, angle }) => Err(Doubt::Straddles { at, angle }),
        Err(BodyqError::Unsupported(u)) => Err(Doubt::Unsupported(u)),
        Err(e) => return Err(e),
    })
}

/// The [`tangent_edge_chain`] walk taken an edge at a time, for a caller that chooses at each
/// edge whether the chain runs on through it, or that walks from many edges past the same ones:
/// what is passed over is read once, and an edge's smoothness proved once, for all the walks.
#[derive(Debug)]
pub struct ChainWalk<'a> {
    body: &'a Brep,
    angles: ChainAngles,
    skip: BTreeSet<EdgeId>,
    known: BTreeMap<EdgeId, Result<bool, Doubt>>,
    /// The vertices where a crease closes, found the first time the walk asks.
    closings: Option<Vec<VertexId>>,
    read: u64,
}

impl<'a> ChainWalk<'a> {
    /// A walk on `body` that never runs on into an edge of `passed_over`.
    ///
    /// # Errors
    ///
    /// Refused for an edge the body does not have, and an angle not strictly between 0 and a
    /// right angle ([`Tolerance`](BodyqRefusal::Tolerance)).
    pub fn new(
        body: &'a Brep,
        passed_over: &[EdgeId],
        angles: ChainAngles,
    ) -> Result<Self, BodyqError> {
        angle_ok(angles.join)?;
        angle_ok(angles.smooth)?;
        Ok(Self {
            body,
            angles,
            skip: picked(body, passed_over)?.into_iter().collect(),
            known: BTreeMap::new(),
            closings: None,
            read: u64::try_from(passed_over.len()).unwrap_or(u64::MAX),
        })
    }

    /// The edges read so far: those passed over, once, and each edge met at a vertex. A caller
    /// with many walks charges its budget by it.
    #[must_use]
    pub const fn read(&self) -> u64 {
        self.read
    }

    /// The edges that continue `e` itself, none of them `e` or in `seen`, in the order met; with
    /// those that are neither smooth nor proved not (or whose convexity is not read).
    ///
    /// # Errors
    ///
    /// Refused for an edge the body does not have; Exhausted or Cancelled.
    pub fn on_from(
        &mut self,
        e: EdgeId,
        seen: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeChain, BodyqError> {
        let (body, angles) = (self.body, self.angles);
        if body.edge(e).is_none() {
            return Err(no_edge(e));
        }
        let mut out = EdgeChain::default();
        for v in ends(body, e) {
            for f in at_vertex(body, v) {
                self.read = self.read.saturating_add(1);
                // a closed edge meets itself at its one vertex, and would go on into itself
                if f == e || seen.contains(&f) || out.edges.contains(&f) || self.skip.contains(&f) {
                    continue;
                }
                stop.check()?;
                // the cheap questions first: does it continue this edge, and on the same
                // side; only then is its smoothness proved
                if !continues(body, e, f, v, angles.join)? {
                    continue;
                }
                // the same two faces past a point where they touch: the crease closes there
                if angles.stop_where_creases_close
                    && same_faces(body, e, f)
                    && between_curved(body, e)
                {
                    if self.closings.is_none() {
                        self.closings =
                            Some(crate::crease::crease_closings(body, angles.smooth, stop)?);
                    }
                    if self.closings.as_ref().is_some_and(|c| c.contains(&v)) {
                        continue;
                    }
                }
                let verdict = match (
                    side(body, e, v, angles.smooth)?,
                    side(body, f, v, angles.smooth)?,
                ) {
                    (Ok(Some(a)), Ok(Some(c))) if a != c => continue,
                    (Err(d), _) | (_, Err(d)) => Err(d),
                    _ => {
                        if let Some(&k) = self.known.get(&f) {
                            k
                        } else {
                            let k = joins(body, f, angles.smooth, budget, stop)?;
                            self.known.insert(f, k);
                            k
                        }
                    }
                };
                match verdict {
                    Ok(true) => out.edges.push(f),
                    Ok(false) => {}
                    Err(why) => out.undecided.push(Undecided { edge: f, why }),
                }
            }
        }
        Ok(out)
    }
}

/// `edges` of `body` and every edge that continues one of them, not passed over, not smooth,
/// not turning over and not past a closing crease, as the [module](self) says, at the
/// caller's `angles`.
///
/// The work is one smoothness proof per edge met that continues the chain (charged to
/// `budget`), plus a turn and two convexity reads per such meeting; with the stop, one
/// [`crease_closings`](crate::crease_closings) pass over the body the first time two edges
/// between the same two curved faces meet.
///
/// # Errors
///
/// Refused for an edge, picked or passed over, the body does not have, and an angle not
/// strictly between 0 and a right angle ([`Tolerance`](BodyqRefusal::Tolerance)); Exhausted
/// or Cancelled.
pub fn tangent_edge_chain(
    body: &Brep,
    edges: &[EdgeId],
    passed_over: &[EdgeId],
    angles: ChainAngles,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeChain, BodyqError> {
    angle_ok(angles.join)?;
    angle_ok(angles.smooth)?;
    let mut out = EdgeChain {
        edges: picked(body, edges)?,
        undecided: Vec::new(),
    };
    let mut walk = ChainWalk::new(body, passed_over, angles)?;
    let mut joined: BTreeSet<EdgeId> = out.edges.iter().copied().collect();
    let mut named: BTreeSet<EdgeId> = BTreeSet::new();
    let mut next = 0;
    while let Some(&e) = out.edges.get(next) {
        next += 1;
        let on = walk.on_from(e, &joined, budget, stop)?;
        joined.extend(&on.edges);
        out.edges.extend(on.edges);
        let new = on.undecided.into_iter().filter(|u| named.insert(u.edge));
        out.undecided.extend(new);
    }
    Ok(out)
}

/// `edges` of `body` and every edge that alone continues one of them within `angle`, as
/// curves, as the [module](self) says: the picks each once in order, then the edges reached.
/// The work is one turn read per edge at each end of an edge in the chain.
///
/// # Errors
///
/// Refused for an edge the body does not have and an angle not strictly between 0 and a
/// right angle ([`Tolerance`](BodyqRefusal::Tolerance)); Cancelled.
pub fn curve_chain(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    stop: &Stop,
) -> Result<Vec<EdgeId>, BodyqError> {
    angle_ok(angle)?;
    let mut chain = picked(body, edges)?;
    let mut next = 0;
    while let Some(&e) = chain.get(next) {
        next += 1;
        let vs = ends(body, e);
        if vs.len() == 1 {
            continue; // a closed edge: no end to run on from
        }
        for v in vs {
            stop.check()?;
            let mut onward = Vec::new();
            for f in at_vertex(body, v) {
                if f != e && continues_as_curve(body, e, f, v, angle)? {
                    onward.push(f);
                }
            }
            if let [f] = onward[..]
                && !chain.contains(&f)
            {
                chain.push(f);
            }
        }
    }
    Ok(chain)
}
