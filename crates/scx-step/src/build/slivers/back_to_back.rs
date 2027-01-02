// Written for solidcorex. Apache-2.0.
//! Two faces left back to back where the face between them goes (#4952).
//!
//! The side of a plate, a fin or a slit thinner than the resolution is a sliver ([`super`]): it is
//! left out, and the faces either side of it meet along what is left of it, an edge. Where those
//! two are the plate's own top and bottom they then lie on each other and bound nothing. Such a body
//! is refused by their names, as one of polygons is (`Reading::short_sides`).
//!
//! A wedge with a blunt edge that thin is a sharp one, and a step that low closes up: the two faces
//! also meet where the sliver was, but lie apart somewhere else, or on either side of it. So the
//! question is asked of the finished body, whose senses the assembly has put right, and of the whole
//! of a face: a bound over all of it says that the two lie together, a point proved farther off
//! that they don't. Where there is neither, the body stays, with a note.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, FaceGap, edge_inward, face_surface_gap};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, farthest, shortest_edge};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::units::Length;
use scx_nurbs::Approach;
use scx_surface::{Short, Surface};

use super::super::Joins;
use crate::assemble::Assembled;
use crate::import::{BuildError, Note};

/// The least cosine of the angle at their edge between two faces that are asked about: farther apart
/// they are the sides of a corner. A narrow strip may lean from a face by nearly as much and still lie
/// within the resolution of it; what goes on beyond the strip then meets that face, so the body is as
/// wrong as a thin plate.
const ALIKE: f64 = 0.5;

/// The units one face may take to be proved within the resolution of another's surface, or past it, whatever
/// the import has: this, and [`SHARE_POINT`] for each control point of the two nets. Two faces that
/// are farthest apart by the resolution itself, to rounding, are cut at that place until floating point
/// cuts no finer, millions of units for an answer that is open all the same. A tenth of a picometre
/// either side of it a patch of one span is settled within this.
const SHARE: u64 = 1 << 14;

/// What each control point adds to [`SHARE`]: a net of many spans is asked about in every one.
const SHARE_POINT: u64 = 1 << 8;

/// The control points of a surface's net, one for a surface without.
fn size(s: &Surface) -> u64 {
    let net = match s {
        Surface::Nurbs(n) => n.points(),
        Surface::Procedural(p) => p.net().points(),
        _ => return 1,
    };
    (net.nrows() * net.ncols()) as u64
}

/// Whether two faces lie together.
enum Lie {
    Apart,
    Together,
    /// Neither is proved, with the work set aside for it ([`SHARE`]) or at all.
    Undecided,
}

/// What `body` has of the edges `left` where slivers went: the two faces of the first, by the file's
/// numbers of the edges, that leave it the same way ([`ALIKE`]) and one of which is proved nearer than
/// the resolution to the other's surface over its whole area. `parts` says which entity each face
/// and edge was made of, and is told ([`Note::MayLieTogether`]) of two faces where that is open.
///
/// # Errors
///
/// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
pub(in crate::build) fn on_one_side(
    body: &Brep,
    parts: &mut Assembled,
    left: &BTreeSet<u64>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<[u64; 2]>, BuildError> {
    if left.is_empty() {
        return Ok(None);
    }
    let mut edges = Vec::new();
    for &(entity, edge) in &parts.edges {
        pay(1, budget, cx.stop)?;
        if left.contains(&entity) {
            edges.push((entity, edge));
        }
    }
    pay(edges.len() as u64, budget, cx.stop)?;
    edges.sort_unstable();
    let mut open = Vec::new();
    for (_, edge) in edges {
        // Three uses are enough to see that there are more than two.
        pay(3, budget, cx.stop)?;
        let Some(e) = body.edge(edge) else { continue };
        let sides: Vec<FaceId> = e.fins().map(|f| f.face).take(3).collect();
        let [a, b] = sides[..] else { continue };
        if a == b {
            continue;
        }
        match lie(body, edge, [a, b], cx, budget)? {
            Lie::Apart => {}
            Lie::Together => return names(parts, [a, b], budget, cx.stop),
            Lie::Undecided => open.push([a, b]),
        }
    }
    for two in open {
        if let Some([face, beside]) = names(parts, two, budget, cx.stop)? {
            parts.notes.push(Note::MayLieTogether { face, beside });
        }
    }
    Ok(None)
}

/// How the two faces of `edge` lie.
fn lie(
    body: &Brep,
    edge: EdgeId,
    [a, b]: [FaceId; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Lie, BuildError> {
    let mut into = |face| ended(cx.metered(budget, |cx| edge_inward(body, edge, face, cx)));
    let (Some(u), Some(v)) = (into(a)?, into(b)?) else {
        return Ok(Lie::Undecided);
    };
    if u.dot(v.as_vec()) <= ALIKE {
        return Ok(Lie::Apart);
    }
    let (Some(e), Some(on_a), Some(on_b)) = (body.edge(edge), body.face(a), body.face(b)) else {
        return Ok(Lie::Undecided);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Lie::Undecided);
    };
    // The least the two may be apart and still be two: the resolution, less the rounding of the
    // coordinates there, square to them.
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let at = curve.jet::<1>(interval.mid(), Approach::Above);
    let Some(up) = at.d[0].cross(u.as_vec()).normalized() else {
        return Ok(Lie::Undecided);
    };
    let up = up.as_vec() * zone;
    let least = shortest_edge(res, zone, up, farthest([at.point, at.point + up]), 0.0);
    let within = Length::from_mm(least.next_down());
    let share = SHARE + SHARE_POINT * (size(on_a.surface()) + size(on_b.surface()));
    let mut open = false;
    for (face, to) in [(a, on_b), (b, on_a)] {
        pay(0, budget, cx.stop)?;
        let mut part = budget.part(share);
        let gap = face_surface_gap(body, face, None, to.surface(), within, &mut part, cx.stop);
        // Where the import's own budget ran out this says so; else a part that did came to its share.
        pay(part.charged().min(share), budget, cx.stop)?;
        match gap {
            Ok(FaceGap::Bounded { .. }) => return Ok(Lie::Together),
            Ok(FaceGap::Exceeds { .. }) => {}
            Ok(FaceGap::Undecided {
                why: Short::Stopped,
                ..
            })
            | Err(BodyqError::Cancelled) => return Err(BuildError::Cancelled),
            Ok(FaceGap::Undecided { .. }) | Err(_) => open = true,
        }
    }
    Ok(if open { Lie::Undecided } else { Lie::Apart })
}

/// An answer of a question about the body: none where it can't be asked, the errors those of work
/// cut short.
fn ended<T>(answer: Result<T, BodyqError>) -> Result<Option<T>, BuildError> {
    match answer {
        Ok(x) => Ok(Some(x)),
        Err(BodyqError::Cancelled) => Err(BuildError::Cancelled),
        Err(BodyqError::Exhausted { limit }) => Err(BuildError::Exhausted(Exhausted { limit })),
        Err(_) => Ok(None),
    }
}

/// The entities `two` faces were made of, the lower number first.
fn names(
    parts: &Assembled,
    two: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[u64; 2]>, BuildError> {
    let mut of = [None; 2];
    for &(entity, face) in &parts.faces {
        pay(1, budget, stop)?;
        for (name, asked) in of.iter_mut().zip(two) {
            if face == asked {
                name.get_or_insert(entity);
            }
        }
    }
    let [Some(a), Some(b)] = of else {
        return Ok(None);
    };
    Ok(Some([a.min(b), a.max(b)]))
}

impl Joins {
    /// The `EDGE_CURVE`s that stand for those of faces left out: where such a face was, its
    /// neighbours meet along one of them.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
    pub(in crate::build) fn left_by_slivers(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<u64>, BuildError> {
        let mut last = BTreeMap::new();
        let mut left = BTreeSet::new();
        for &e in self.merged.keys() {
            left.insert(self.last(e, &mut last, budget, stop)?);
        }
        for chain in self.chained.values() {
            pay(1, budget, stop)?;
            for &(e, _) in chain {
                left.insert(self.last(e, &mut last, budget, stop)?);
            }
        }
        Ok(left)
    }

    /// The edge `e` is made one with in the end ([`Self::edge`]). `known` keeps it for each edge on the
    /// way, so that no link is followed twice.
    fn last(
        &self,
        e: u64,
        known: &mut BTreeMap<u64, u64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<u64, BuildError> {
        pay(1, budget, stop)?;
        let (mut at, mut way) = (e, Vec::new());
        while let Some(&(next, _)) = self.merged.get(&at) {
            if let Some(&end) = known.get(&at) {
                at = end;
                break;
            }
            // No chain is longer than the map.
            if way.len() > self.merged.len() {
                break;
            }
            pay(1, budget, stop)?;
            way.push(at);
            at = next;
        }
        for passed in way {
            pay(1, budget, stop)?;
            known.insert(passed, at);
        }
        Ok(at)
    }
}

/// Pays for `n` units of work before they are done, and looks at the stop.
fn pay(n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), BuildError> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    budget.charge(n).map_err(BuildError::Exhausted)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` edges made one with the next each, and a chain that has each of them: what stands for them all
    /// is the last, and the work grows with their number, not its square. Every shorter grant says
    /// that it ran out, and a stop set that it was stopped.
    #[test]
    fn a_long_row_of_edges_made_one_is_followed_once() {
        let joins = |n: u64| Joins {
            merged: (0..n).map(|k| (k, (k + 1, false))).collect(),
            chained: BTreeMap::from([(n + 1, (0..n).map(|k| (k, false)).collect())]),
            ..Joins::default()
        };
        let used = |n: u64| {
            let mut budget = Budget::unlimited();
            let left = joins(n).left_by_slivers(&mut budget, &Stop::new()).unwrap();
            assert_eq!(left, BTreeSet::from([n]), "{n}");
            budget.used()
        };
        assert_eq!(used(1000) - used(500), used(1500) - used(1000));
        let enough = used(20);
        for grant in 0..=enough {
            let got = joins(20).left_by_slivers(&mut Budget::new(grant), &Stop::new());
            match got {
                Ok(_) => assert_eq!(grant, enough),
                Err(BuildError::Exhausted(_)) => assert!(grant < enough, "{grant}"),
                Err(other) => panic!("{grant}: {other:?}"),
            }
        }
        let stop = Stop::new();
        stop.set();
        let got = joins(20).left_by_slivers(&mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(BuildError::Cancelled)));
    }
}
