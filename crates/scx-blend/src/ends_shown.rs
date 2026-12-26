// Written for solidcorex. Apache-2.0.
//! Which [`SurfaceExtension`] a round on a body was made with, read from its ends (row `PF9455`).
//!
//! Each end that the choice decides ([`crate::ends_by_choice`]) is flat or follows the face. A choice
//! is one the end can have been made with where it gives the end as it is, asked of the
//! blend's own rule ([`crate::free_cap::ledges`]) at the round's size. Each end keeps its own such
//! choices, for a round can have been made with one at either end.
//!
//! **What the round goes back with.** One choice that gives every end, the first in the order
//! `Tangent`, `Follow`, `FollowUnlessLevel`: a round flat on a level end and carried on over a tilted
//! one is [`SurfaceExtension::FollowUnlessLevel`]'s. Where none does (two edges of different choices
//! joined into one), each end goes back as it was.
//!
//! **What is said.** Such a choice is taken, not known, even where it is the only one: the same round
//! can be two choices' of which the first is alone at one end. So each end after a move is asked what
//! the others of its own choices would make of it, and named where one parts from the
//! choice taken ([`Kept::untold`]). An end that the choice did not decide before the move and
//! decides now shows nothing, and any choice can be its own.
// perf: one plan of the round's edge for each of two choices, only for a round with an end the choice
// decides, and again on the moved body where such an end can be more than one choice's.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_surface::SurfaceError;

use crate::end_notes::stopped;
use crate::free_cap::Ledge;
use crate::{
    BlendAsk, EdgeExtension, InsertError, PlanError, Reads, SurfaceExtension, TraceError, Unread,
};

/// The choices, in the order one is taken where several can be.
const ALL: [SurfaceExtension; 3] = [
    SurfaceExtension::Tangent,
    SurfaceExtension::Follow,
    SurfaceExtension::FollowUnlessLevel,
];

/// One end of a round, on the body with the round off.
#[derive(Debug, Clone, Copy, PartialEq)]
struct End {
    /// Where its vertex is.
    at: Point3,
    /// Whether the round is flat there.
    flat: bool,
    /// The choices it can have been made with, of [`ALL`]; all of them where none is known to give
    /// it, or the choice does not decide it.
    may: [bool; 3],
}

/// What a round's ends show of its choice (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct EndsShown {
    /// The choices that give every end as it is, of [`ALL`].
    may: [bool; 3],
    /// Every end of the round's edges.
    ends: Vec<End>,
}

/// How a round goes back ([`EndsShown::on`]).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Kept {
    /// The entries for its edges ([`crate::BlendOptions::edge_extensions`]).
    pub listed: Vec<EdgeExtension>,
    /// The ends where a choice they can have been made with parts from the one taken.
    pub untold: Vec<(EdgeId, VertexId)>,
}

/// `e` where it is no answer about the geometry: a stop, a spent budget or a fault. Any other failed
/// read leaves the choice open.
fn no_answer(e: InsertError) -> Result<(), InsertError> {
    match e.kind() {
        ErrorKind::Cancelled => Err(InsertError::Stopped),
        ErrorKind::Exhausted | ErrorKind::Defect => Err(e),
        _ => Ok(()),
    }
}

/// The ends of the edges of `ask` that the choice decides, or that a read leaves open.
fn decided(
    body: &Brep,
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(EdgeId, VertexId)>, InsertError> {
    let mut out = Vec::new();
    for &e in &ask.edges {
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            match stopped(body, e, v, budget, cx.stop) {
                Ok(on) if on.is_empty() => continue,
                Ok(_) => {}
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(cause) => no_answer(InsertError::Plan(PlanError::Read {
                    edge: e,
                    cause: TraceError::Foot(Unread::Surface(cause)),
                }))?,
            }
            if !out.contains(&(e, v)) {
                out.push((e, v));
            }
        }
    }
    Ok(out)
}

/// Whether each of `ends`, of the edges of `ask`, is flat under each of [`ALL`]; `None` where the
/// blend's plan does not tell. The plans share `budget`.
fn laws(
    body: &Brep,
    ask: &BlendAsk,
    ends: &[(EdgeId, VertexId)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<[Option<bool>; 3]>, InsertError> {
    let mut out = vec![[None, Some(false), None]; ends.len()];
    if out.is_empty() {
        return Ok(out);
    }
    for (k, extension) in ALL.into_iter().enumerate() {
        if extension == SurfaceExtension::Follow {
            continue;
        }
        let reads = Reads {
            extension,
            ..Reads::from(cx.settings.proofs)
        };
        let tolerance = cx.doc.resolution().approx();
        let asks = core::slice::from_ref(ask);
        let plan =
            crate::plan::plan_as(body, asks, tolerance, budget, cx.stop, reads, cx.promotes());
        let plan = match plan {
            Ok(plan) => plan,
            Err(e) => {
                no_answer(InsertError::Plan(e))?;
                continue;
            }
        };
        for (&(e, v), flat) in ends.iter().zip(&mut out) {
            if let Some(x) = flat.get_mut(k) {
                *x = match plan.ledge(v, e) {
                    Ledge::On(..) => Some(true),
                    Ledge::Open(_) => None,
                    Ledge::Not | Ledge::Turns | Ledge::Follows => Some(false),
                };
            }
        }
    }
    Ok(out)
}

/// The points of the vertices of `f`.
fn corners(body: &Brep, f: FaceId) -> Vec<Point3> {
    let edges = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
    edges
        .flat_map(|u| [u.edge().start().point(), u.edge().end().point()])
        .collect()
}

/// What the ends of the face `round` of `body`, with its `flats` ([`crate::flat_ends`]), show. `ask`
/// is the round as asked on `sharp`, the body without it; `others` are the other rounds of the same
/// supports, whose ends are not this one's. `None` where the choice decides no end of it.
///
/// # Errors
///
/// A stop, a spent budget (one allowance for the reads and plans of the call) or a fault of the
/// blend's plan. A read that fails for its geometry leaves the choice open.
pub fn ends_shown(
    (body, round, flats): (&Brep, FaceId, &[FaceId]),
    others: &[FaceId],
    (sharp, ask): (&Brep, &BlendAsk),
    cx: &Cx<'_>,
) -> Result<Option<EndsShown>, InsertError> {
    let far = |f: FaceId, at: Point3| {
        let all = corners(body, f).into_iter().map(|q| (q - at).length());
        all.fold(f64::INFINITY, f64::min)
    };
    let mut budget = cx.budget();
    let by_choice = decided(sharp, ask, &mut budget, cx)?;
    if by_choice.is_empty() {
        return Ok(None);
    }
    let told = laws(sharp, ask, &by_choice, &mut budget, cx)?;
    // the round's own ends, with what the choices give where they decide it
    let mut own: Vec<(Point3, Option<[Option<bool>; 3]>)> = Vec::new();
    for &e in &ask.edges {
        for v in sharp.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            let Some(at) = sharp.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            if others.iter().all(|&o| far(round, at) <= far(o, at)) {
                let k = by_choice.iter().position(|x| *x == (e, v));
                own.push((at, k.and_then(|k| told.get(k).copied())));
            }
        }
    }
    if own.iter().all(|x| x.1.is_none()) {
        return Ok(None);
    }
    let flat_at: BTreeSet<usize> = flats
        .iter()
        .filter_map(|&f| {
            let ends = own.iter().enumerate().filter(|(_, x)| x.1.is_some());
            let near = ends.map(|(i, x)| (i, far(f, x.0)));
            near.min_by(|a, b| a.1.total_cmp(&b.1)).map(|x| x.0)
        })
        .collect();
    let mut may = [true; 3];
    let mut ends = Vec::new();
    for (i, (at, law)) in own.into_iter().enumerate() {
        let flat = flat_at.contains(&i);
        let mut can = law.map_or([true; 3], |law| law.map(|x| x.is_none_or(|x| x == flat)));
        may = both(may, can);
        if can == [false; 3] {
            can = [true; 3];
        }
        ends.push(End { at, flat, may: can });
    }
    Ok(Some(EndsShown { may, ends }))
}

/// The choices in both `a` and `b`.
fn both(a: [bool; 3], b: [bool; 3]) -> [bool; 3] {
    let [x, y, z] = a;
    let [u, v, w] = b;
    [x && u, y && v, z && w]
}

/// Those of `old` that an end at `w` of an edge whose other end is `far` can be, after a move: the last
/// of them the way the edge runs, first, and the nearest. They are one but after a wide move, and
/// at the inner end of an edge that is a part of the old.
fn were(old: &[End], w: Point3, far: Point3) -> impl Iterator<Item = &End> {
    let run = w - far;
    let along = |x: &&End| (x.at - w).dot(run);
    let near = |x: &&End| (x.at - w).length();
    let last = old.iter().max_by(|a, b| along(a).total_cmp(&along(b)));
    let nearest = old.iter().min_by(|a, b| near(a).total_cmp(&near(b)));
    // a closed edge runs no way
    let last = last.filter(|_| run.length() > 0.0).or(nearest);
    last.into_iter().chain(nearest)
}

impl EndsShown {
    /// What this round and `other`, put back as one, both show; `None` where no choice gives both.
    #[must_use]
    pub fn and(&self, other: &Self) -> Option<Self> {
        let may = both(self.may, other.may);
        let ends = [self.ends.as_slice(), other.ends.as_slice()].concat();
        may.contains(&true).then_some(Self { may, ends })
    }

    /// The choice for `ask`, the round put back on `body` (module docs).
    ///
    /// # Errors
    ///
    /// As [`ends_shown`].
    pub fn on(&self, body: &Brep, ask: &BlendAsk, cx: &Cx<'_>) -> Result<Kept, InsertError> {
        let mut out = Kept::default();
        let one = self.may.iter().position(|x| *x);
        // each end with the choice taken for it, and those it can have been made with
        let mut taken: Vec<((EdgeId, VertexId), usize, [bool; 3])> = Vec::new();
        for &edge in &ask.edges {
            let Some([s, e]) = body.edge(edge).map(|x| [x.start(), x.end()]) else {
                continue;
            };
            if let Some(&extension) = one.and_then(|k| ALL.get(k)) {
                out.listed.push(EdgeExtension::new(edge, extension));
            }
            for (v, far) in [(s, e), (e, s)] {
                let mut may = [false; 3];
                let mut flat = None;
                for x in were(&self.ends, v.point(), far.point()) {
                    flat.get_or_insert(x.flat);
                    for (a, b) in may.iter_mut().zip(x.may) {
                        *a |= b;
                    }
                }
                // `Tangent` for a flat end, else `Follow`
                let k = one.unwrap_or_else(|| usize::from(flat != Some(true)));
                if one.is_none()
                    && let Some(&extension) = ALL.get(k)
                {
                    let entry = EdgeExtension {
                        edge,
                        extension,
                        vertex: Some(v.id()),
                    };
                    if !out.listed.contains(&entry) {
                        out.listed.push(entry);
                    }
                }
                taken.push(((edge, v.id()), k, may));
            }
        }
        let mut budget = cx.budget();
        let now = decided(body, ask, &mut budget, cx)?;
        // an end that only the choice taken can have made needs no plan
        taken.retain(|(end, k, may)| {
            now.contains(end) && may.iter().enumerate().any(|(i, x)| *x && i != *k)
        });
        let ends: Vec<(EdgeId, VertexId)> = taken.iter().map(|x| x.0).collect();
        let told = laws(body, ask, &ends, &mut budget, cx)?;
        for ((end, k, may), law) in taken.into_iter().zip(told) {
            let own = law.get(k).copied().flatten();
            let parts = law.iter().zip(may).any(|(x, can)| can && *x != own);
            if (own.is_none() || parts) && !out.untold.contains(&end) {
                out.untold.push(end);
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The heights of the ends a moved edge's end at `w` is matched to, `far` its other end.
    fn matched(old: &[f64], w: f64, far: f64) -> Vec<f64> {
        let at = |z| Point3::new(0.0, 0.0, z);
        let old: Vec<End> = (old.iter())
            .map(|&z| End {
                at: at(z),
                flat: false,
                may: [true; 3],
            })
            .collect();
        were(&old, at(w), at(far)).map(|x| x.at.z).collect()
    }

    /// Moved along itself by more than its length, an edge keeps its ends apart; an end inside the
    /// old edge is asked by its neighbour too.
    #[test]
    fn a_moved_end_is_matched_to_the_one_it_was() {
        assert_eq!(matched(&[0.0, 10.0], 11.0, 1.0), [10.0, 10.0]);
        assert_eq!(matched(&[0.0, 10.0], 15.0, 25.0), [0.0, 10.0]);
        assert_eq!(matched(&[0.0, 10.0], 25.0, 15.0), [10.0, 10.0]);
        assert_eq!(matched(&[0.0, 4.0, 6.0, 10.0], 5.5, 0.0), [10.0, 6.0]);
        assert_eq!(matched(&[0.0, 10.0], 9.0, 9.0), [10.0, 10.0]);
    }
}
