// Written for solidcorex. Apache-2.0.
//! A straight blend wider than several narrow faces in a row beside its edge (row `PF13048`; the
//! pin's `run_out::chamfer_lands_past_convex_side`, #44272, for chamfers).
//!
//! A region cut off a face across its cliff takes the body as it is, so it ends right on whatever
//! face it comes to. What has to be told is a face of the part's own outline, over which the blend
//! goes on, from another feature that stands in its way. [`super::ran_past`] lets the region change
//! the faces across the edges of the two it blends. Here the outline is followed further, from face
//! to face, over each edge that
//!
//! - is straight and runs along the picked one,
//! - lies in the region: beside a stretch of the pick, and on the picked edge's side of the chord
//!   between the blend's feet, outside a round's ball,
//! - is convex, between two faces that turn from one another by one angle all along it
//!   ([`crate::steady_turn`]),
//!
//! to a face the step changed. That a face changed says only that something cut it somewhere; where
//! the edge lies says that this region went over it there. A wall's foot is concave, so a wall, and
//! whatever stands on a narrow face, is never reached. A round whose section changes along its edge,
//! or is no circle, is not followed.
//!
//! **Differs from the pin.** Its walk is for chamfers over at most eight flats, none with a hole.
//! Here a round is followed too, the faces between may be curved, and each face is visited once,
//! however many there are.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use super::Round;
use super::past_touch::Reach;
use crate::Bend;
use crate::carry_on::parallel;
use crate::insert::InsertError;
use crate::plan::{Character, character};
use crate::steady_turn::{steady, straight};

/// Where the region of a straight blend of one section lies: beside its edge from `start` for `long`,
/// between the edge and the chord through its feet.
struct Region {
    start: Point3,
    dir: Vec3,
    long: f64,
    /// A foot, and the unit normal of the chord on the edge's side.
    chord: (Vec3, Vec3),
    circle: Option<(Vec3, f64)>,
}

impl Region {
    /// `r`'s, or `None` where its section is not one circle or chord all along a straight edge.
    fn of(body: &Brep, r: &Round) -> Option<Self> {
        if r.turned.is_some() || r.taper.is_some() {
            return None;
        }
        let [_, end] = r.ends;
        let long = (body.vertex(end)?.point() - r.start).dot(r.dir);
        let [a, b] = r.feet;
        let n = (b - a).cross(r.dir).normalized()?.as_vec();
        let n = if n.dot(a) > 0.0 { -n } else { n };
        Some(Self {
            start: r.start,
            dir: r.dir,
            long,
            chord: (a, n),
            circle: r.circle,
        })
    }

    /// Whether the region goes over the straight edge `e`, one along its own, within `tol`.
    fn crosses(&self, e: Edge<'_>, tol: f64) -> bool {
        let at = e.start().point() - self.start;
        let along = [at, e.end().point() - self.start].map(|v| v.dot(self.dir));
        let beside = along[0].max(along[1]).min(self.long) - along[0].min(along[1]).max(0.0);
        let q = at - self.dir * along[0];
        let (foot, n) = self.chord;
        beside > tol
            && (q - foot).dot(n) >= -tol
            && self
                .circle
                .is_none_or(|(centre, radius)| (q - centre).length() >= radius - tol)
    }
}

/// The faces of `body` on the outline of `r`'s part that its region went over one after another, from
/// the faces of its edge on (the module docs). `reach` is the step's changes; a line is read within
/// `tol`.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each edge of a face followed and each fin of it, and what the reads of its line, its faces and its bend charge.
pub(super) fn faces(
    body: &Brep,
    reach: &Reach,
    r: &Round,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut found = BTreeSet::new();
    let Some(region) = Region::of(body, r) else {
        return Ok(found);
    };
    let size = r.feet.iter().fold(0.0_f64, |m, f| m.max(f.length()));
    let mut seen: BTreeSet<FaceId> = r.faces.into_iter().collect();
    let mut next: Vec<FaceId> = seen.iter().copied().collect();
    // whether each face met turns by one angle along the pick, read once
    let mut one_turn: BTreeMap<FaceId, bool> = BTreeMap::new();
    while let Some(f) = next.pop() {
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            super::sides::pay(1, budget, stop)?;
            let edge = u.edge();
            if edge.id() == r.edge {
                continue;
            }
            let mut beside = None;
            for fin in edge.fins() {
                super::sides::pay(1, budget, stop)?;
                if fin.face != f {
                    beside = Some(fin.face);
                }
            }
            let Some(g) = beside.filter(|g| !seen.contains(g)) else {
                continue;
            };
            let line = straight(body, edge.id(), tol, budget, stop)?;
            if !line.is_some_and(|(_, d)| parallel(d, r.dir))
                || !region.crosses(edge, tol)
                || !reach.cut(g, budget, stop)?
            {
                continue;
            }
            let mut known = true;
            for x in [f, g] {
                known &= if let Some(&k) = one_turn.get(&x) {
                    k
                } else {
                    let k = steady(body, x, r.dir, tol, budget, stop)?;
                    one_turn.insert(x, k);
                    k
                };
            }
            // a bend that is not read is no way on: the refusal stands
            let convex = known
                && match character(body, edge.id(), size, budget, stop) {
                    Ok(Character::Sharp(Bend::Convex)) => true,
                    Err(cause) if crate::carry_on::stops(cause.kind()) => {
                        return Err(InsertError::Plan(cause));
                    }
                    Ok(_) | Err(_) => false,
                };
            if convex {
                seen.insert(g);
                found.insert(g);
                next.push(g);
            }
        }
    }
    Ok(found)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests;
