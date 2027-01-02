// Written for solidcorex. Apache-2.0.
//! Sides of `POLY_LOOP`s thinner than the document's resolution, taken out of every face at once
//! (#4849).
//!
//! The accuracy a file states says how far its points may be off, not that a shorter side is none:
//! a side from the resolution up is read as it stands, and one of exactly the resolution is one, by
//! the rule the body check has for an edge ([`shortest_edge`]). A thinner side can be no edge. Its
//! two points are made one corner, the one of the lower entity number, in every face that has
//! either, so that faces that met still meet. A face that has no more than two corners then is left
//! out: the faces either side of it share what is left of it, one side.
//!
//! Short sides may follow one another. Their points are one corner only where every two of them are
//! as close as the ends of a thin side, by the same test ([`Reading::is_thin`]); otherwise none of
//! them moves, and the build refuses the loop by its name ([`Degenerate`]), as it does a
//! loop that is still too small with others beside it in its face.
//!
//! Nor does any move where a face that would go stands between two that then lie back to back: the
//! two sides of a plate, a fin or a slit thinner than the resolution ([`Reading::folds`]). Without it
//! they would bound nothing.
//!
//! The work is paid for before it is done, a list [`BLOCK`] items at a time, and each payment looks at
//! the stop.
//!
//! [`Degenerate`]: crate::import::BuildError::Degenerate

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_base::union_find::Sets;
use scx_brep::{farthest, shortest_edge};
use scx_num::extent3d::Hull3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, Param};

use super::{Reading, Result, uses};
use crate::ImportedBody;
use crate::import::Note;
use crate::skeleton::Loop;

/// Pays for units of work, and looks at the caller's stop: [`Exhausted`] and
/// [`Cancelled`].
///
/// [`Exhausted`]: crate::import::BuildError::Exhausted
/// [`Cancelled`]: crate::import::BuildError::Cancelled
type Pay<'a> = &'a mut dyn FnMut(u64) -> Result<()>;

/// The most items of a list read on one payment.
const BLOCK: usize = 1024;

/// Pays for item `k` of `n`, a unit each, with the rest of its block where it is the first of one.
fn item(k: usize, n: usize, pay: Pay<'_>) -> Result<()> {
    if k.is_multiple_of(BLOCK) {
        pay(BLOCK.min(n.saturating_sub(k)) as u64)?;
    }
    Ok(())
}

/// The `POLY_LOOP` `id`'s list of points, `None` for a loop of another kind.
fn polygon_of(ex: &Exchange, id: u64) -> Option<&[Param]> {
    match Loop::of(ex.get(id)?)? {
        Loop::Poly(p) => p.get(1)?.as_list(),
        Loop::Vertex(_) | Loop::Edge(_) => None,
    }
}

impl Reading<'_> {
    /// Whether the side from `a` to `b` is thinner than the document's resolution by more than the
    /// rounding of their coordinates.
    pub(super) fn is_thin(&self, a: Point3, b: Point3) -> bool {
        (b - a).length() < self.shortest([a, b])
    }

    /// The least length of an edge between `a` and `b`: the document's resolution, less the rounding
    /// of their coordinates.
    pub(super) fn shortest(&self, [a, b]: [Point3; 2]) -> f64 {
        let res = self.asm.resolution();
        shortest_edge(res, res.zone().mm(), b - a, farthest([a, b]), 0.0)
    }

    /// Makes the two points of each thin side of `body` one corner, and leaves out the faces that
    /// have no area without them ([`Note::EdgeCollapsed`], [`Note::SliverDropped`]). Where that
    /// would be every face, nothing is done.
    ///
    /// # Errors
    ///
    /// What `pay` gives.
    pub(super) fn short_sides(&mut self, body: &ImportedBody, pay: Pay<'_>) -> Result<()> {
        let ex = self.ex;
        let allowance = self.asm.allowance();
        // The thin sides, each with the first loop that has it, in the file's order.
        let mut thin: Vec<([u64; 2], u64)> = Vec::new();
        let (mut groups, mut ends) = (Sets::default(), BTreeMap::new());
        let (mut faces, mut loops) = (BTreeSet::new(), BTreeSet::new());
        let plans = || body.shells.iter().flat_map(|s| &s.faces);
        for plan in plans() {
            pay(1)?;
            if !faces.insert(plan.entity) {
                continue;
            }
            let bounds = uses::bounds(ex, plan.entity);
            for (k, bound) in bounds.iter().enumerate() {
                item(k, bounds.len(), pay)?;
                let Some(lid) = bound.as_ref_id().and_then(|b| uses::loop_of(ex, b)) else {
                    continue;
                };
                let Some(points) = polygon_of(ex, lid).filter(|_| loops.insert(lid)) else {
                    continue;
                };
                // The side back to the first point is the last one. A point that does not read
                // refuses its face in the build.
                let mut before: Option<(u64, Point3)> = None;
                for (k, p) in points.iter().chain(points.first()).enumerate() {
                    item(k, points.len() + 1, pay)?;
                    let here = p.as_ref_id().and_then(|id| Some((id, self.point_at(id)?)));
                    if let (Some((a, pa)), Some((b, pb))) = (before, here)
                        && a != b
                    {
                        if self.is_thin(pa, pb) {
                            let pair = [a.min(b), a.max(b)];
                            groups.join(a, b);
                            ends.extend([(a, pa), (b, pb)]);
                            thin.push((pair, lid));
                        } else if (pb - pa).length() <= allowance {
                            self.short_side = self.short_side.min((pb - pa).length());
                        }
                    }
                    before = here;
                }
            }
        }
        if thin.is_empty() {
            return Ok(());
        }
        let mut sets: BTreeMap<u64, Vec<(u64, Point3)>> = BTreeMap::new();
        for (k, (&id, &p)) in ends.iter().enumerate() {
            item(k, ends.len(), pay)?;
            sets.entry(groups.root(id)).or_default().push((id, p));
        }
        let mut corners = BTreeMap::new();
        for (&first, set) in &sets {
            if self.is_one_corner(set, pay)? {
                for (k, &(id, _)) in set.iter().enumerate() {
                    item(k, set.len(), pay)?;
                    corners.insert(id, first);
                }
            }
        }
        // The faces with nothing left of them: those of one loop, of two corners or one.
        let mut gone = BTreeMap::new();
        let mut left = false;
        for (k, &face) in faces.iter().enumerate() {
            item(k, faces.len(), pay)?;
            let sole = match uses::bounds(ex, face) {
                [only] => only.as_ref_id().and_then(|b| uses::loop_of(ex, b)),
                _ => None,
            };
            let mut of = None;
            if let Some(points) = sole.and_then(|l| polygon_of(ex, l)) {
                of = few(points, &corners, pay)?;
            }
            match of {
                Some(n) => drop(gone.insert(face, n)),
                None => left |= !self.joins.dropped.contains(&face),
            }
        }
        if !left || self.folds(&faces, &gone, &corners, pay)? {
            return Ok(());
        }
        let mut told = BTreeSet::new();
        for (k, &(pair, lid)) in thin.iter().enumerate() {
            item(k, thin.len(), pay)?;
            if corners.contains_key(&pair[0]) && told.insert(pair) {
                let (edge, vertices) = (lid, pair);
                (self.joins.notes).push(Note::EdgeCollapsed { edge, vertices });
            }
        }
        for plan in plans() {
            pay(1)?;
            if let Some(n) = gone.remove(&plan.entity) {
                self.joins.dropped.insert(plan.entity);
                self.joins.notes.push(Note::SliverDropped {
                    face: plan.entity,
                    pairs: usize::from(n == 2),
                });
            }
        }
        self.joins.corners = corners;
        Ok(())
    }

    /// Whether every two of `points` are as close as the ends of a thin side ([`Self::is_thin`]). Told
    /// by the box round them where that is well under the resolution or well over it, else pair by
    /// pair.
    ///
    /// # Errors
    ///
    /// What `pay` gives.
    fn is_one_corner(&self, points: &[(u64, Point3)], pay: Pay<'_>) -> Result<bool> {
        let mut all = Hull3d::EMPTY;
        for (k, &(_, p)) in points.iter().enumerate() {
            item(k, points.len(), pay)?;
            all.add(p);
        }
        let Some(size) = all.finish().map(|b| b.size()) else {
            return Ok(false);
        };
        // The rounding that `is_thin` allows for takes less than a sixteenth off the resolution.
        let zone = self.asm.resolution().zone().mm();
        if size.length() < 0.9 * zone {
            return Ok(true);
        }
        if size.x.max(size.y).max(size.z) > 1.1 * zone {
            return Ok(false);
        }
        for (k, &(_, p)) in points.iter().enumerate() {
            for (i, &(_, q)) in points.iter().take(k).enumerate() {
                item(i, k, pay)?;
                if !self.is_thin(q, p) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether two of `faces` that meet in what is left of one that is `gone`, a side, lie on the
    /// same side of it in one plane to within the resolution.
    ///
    /// # Errors
    ///
    /// What `pay` gives.
    fn folds(
        &self,
        faces: &BTreeSet<u64>,
        gone: &BTreeMap<u64, usize>,
        corners: &BTreeMap<u64, u64>,
        pay: Pay<'_>,
    ) -> Result<bool> {
        let ex = self.ex;
        let zone = self.asm.resolution().zone().mm();
        let corner = |p: &Param| {
            p.as_ref_id()
                .map(|id| corners.get(&id).copied().unwrap_or(id))
        };
        // What is left of each face that goes, and the loops of the others that run along it.
        let mut along: BTreeMap<[u64; 2], Vec<Side>> = BTreeMap::new();
        for stays in [false, true] {
            for &face in faces {
                pay(1)?;
                if gone.contains_key(&face) == stays || self.joins.dropped.contains(&face) {
                    continue;
                }
                let mut outline: Option<(f64, usize)> = None;
                let mut found = Vec::new();
                let bounds = uses::bounds(ex, face);
                for (k, bound) in bounds.iter().enumerate() {
                    item(k, bounds.len(), pay)?;
                    let polygon = bound.as_ref_id().and_then(|b| uses::loop_of(ex, b));
                    let Some(points) = polygon.and_then(|l| polygon_of(ex, l)) else {
                        continue;
                    };
                    let (mut ids, mut ring) = (Vec::new(), Vec::new());
                    for (i, p) in points.iter().enumerate() {
                        item(i, points.len(), pay)?;
                        if let Some((id, at)) =
                            corner(p).and_then(|id| Some((id, self.point_at(id)?)))
                        {
                            ids.push(id);
                            ring.push(at);
                        }
                    }
                    if !stays {
                        // One or two corners, however often the polygon names them.
                        let mut ends: Option<[u64; 2]> = None;
                        for (i, &id) in ids.iter().enumerate() {
                            item(i, ids.len(), pay)?;
                            let [a, b] = ends.unwrap_or([id; 2]);
                            ends = Some([a.min(id), b.max(id)]);
                        }
                        if let Some([a, b]) = ends
                            && a != b
                        {
                            along.entry([a, b]).or_default();
                        }
                        continue;
                    }
                    let twice = twice_area(&ring, pay)?;
                    if outline.is_none_or(|(most, _)| twice.length() > most) {
                        outline = Some((twice.length(), k));
                    }
                    let ring = Rc::new(ring);
                    let sides = ids.iter().zip(ring.iter());
                    let next = sides.clone().cycle().skip(1);
                    for (i, ((&a, &pa), (&b, &pb))) in sides.zip(next).enumerate() {
                        item(i, ids.len(), pay)?;
                        let pair = [a.min(b), a.max(b)];
                        if a != b && along.contains_key(&pair) {
                            found.push((
                                k,
                                pair,
                                twice.cross(pb - pa),
                                pa,
                                twice,
                                Rc::clone(&ring),
                            ));
                        }
                    }
                }
                let n = found.len();
                for (i, (k, pair, into, at, normal, ring)) in found.into_iter().enumerate() {
                    item(i, n, pay)?;
                    // A hole's loop has the face outside it.
                    let hole = outline.is_some_and(|(_, l)| l != k);
                    let into = if hole { -into } else { into };
                    if let (Some(of), Some(normal)) = (along.get_mut(&pair), normal.normalized()) {
                        of.push(Side {
                            into,
                            at,
                            normal: normal.as_vec(),
                            ring,
                        });
                    }
                }
            }
        }
        for (k, sides) in along.values().enumerate() {
            item(k, along.len(), pay)?;
            let [a, b] = sides.as_slice() else { continue };
            if a.into.dot(b.into) > 0.0 && (a.holds(b, zone, pay)? || b.holds(a, zone, pay)?) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Where `CARTESIAN_POINT` `id` is; `None` where it cannot be read here.
    fn point_at(&self, id: u64) -> Option<Point3> {
        let [x, y, z] = self.reader.point(id).ok()?;
        Some(Point3::new(x, y, z))
    }
}

/// A loop along what is left of a face that goes.
struct Side {
    /// Which way its face lies from there, along the face.
    into: Vec3,
    /// A point of the side, and the loop's normal: its plane.
    at: Point3,
    normal: Vec3,
    ring: Rc<Vec<Point3>>,
}

impl Side {
    /// Whether all corners of `other` are within `zone` of this one's plane.
    fn holds(&self, other: &Self, zone: f64, pay: Pay<'_>) -> Result<bool> {
        for (k, &p) in other.ring.iter().enumerate() {
            item(k, other.ring.len(), pay)?;
            let off = (p - self.at).dot(self.normal).abs();
            if off.is_nan() || off >= zone {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Twice the area of the polygon `ring` along its normal, the way it turns.
fn twice_area(ring: &[Point3], pay: Pay<'_>) -> Result<Vec3> {
    let Some(&o) = ring.first() else {
        return Ok(Vec3::ZERO);
    };
    let mut sum = Vec3::ZERO;
    for (k, (&a, &b)) in ring.iter().zip(ring.iter().skip(1)).enumerate() {
        item(k, ring.len(), pay)?;
        sum += (a - o).cross(b - o);
    }
    Ok(sum)
}

/// How many corners the polygon of `points` has, two or one, where thin sides of it are out and
/// left it no more; `None` for any other, one the file writes with so few too.
fn few(points: &[Param], corners: &BTreeMap<u64, u64>, pay: Pay<'_>) -> Result<Option<usize>> {
    let (mut written, mut now) = (BTreeSet::new(), BTreeSet::new());
    for (k, p) in points.iter().enumerate() {
        item(k, points.len(), pay)?;
        let Some(id) = p.as_ref_id() else {
            return Ok(None);
        };
        written.insert(id);
        now.insert(corners.get(&id).copied().unwrap_or(id));
        if now.len() > 2 {
            return Ok(None);
        }
    }
    Ok((written.len() > 2).then_some(now.len()))
}

#[cfg(test)]
mod tests;
