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
//! Short sides may follow one another. Their points are one corner only where no two of them are the
//! resolution apart; otherwise none of them moves, and the build refuses the loop by its name ([`BuildError::Degenerate`]), as it does a loop that is still
//! too small with others beside it in its face.
//!
//! Nor does any move where a face that would go stands between two that then lie back to back: the
//! two sides of a plate, a fin or a slit thinner than the resolution ([`Reading::folds`]). Without it
//! they would bound nothing.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_base::union_find::Sets;
use scx_brep::{farthest, shortest_edge};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Hull3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, Param};

use super::{Reading, Result, geom, uses};
use crate::ImportedBody;
use crate::import::{BuildError, Note};
use crate::skeleton::Loop;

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
        let res = self.asm.resolution();
        let (chord, at) = (b - a, farthest([a, b]));
        chord.length() < shortest_edge(res, res.zone().mm(), chord, at, 0.0)
    }

    /// Makes the two points of each thin side of `body` one corner, and leaves out the faces that
    /// have no area without them ([`Note::EdgeCollapsed`], [`Note::SliverDropped`]). Where that
    /// would be every face, nothing is done. Each point is paid for before it is read.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
    pub(super) fn short_sides(
        &mut self,
        body: &ImportedBody,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        let ex = self.ex;
        let allowance = self.asm.allowance();
        // The thin sides, each with the first loop that has it, in the file's order.
        let mut thin: Vec<([u64; 2], u64)> = Vec::new();
        let mut groups = Sets::default();
        let (mut faces, mut loops) = (BTreeSet::new(), BTreeSet::new());
        let plans = || body.shells.iter().flat_map(|s| &s.faces);
        for plan in plans() {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            if !faces.insert(plan.entity) {
                continue;
            }
            for (k, bound) in uses::bounds(ex, plan.entity).iter().enumerate() {
                geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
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
                    geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
                    budget.charge(1).map_err(BuildError::Exhausted)?;
                    let here = p.as_ref_id().and_then(|id| Some((id, self.point_at(id)?)));
                    if let (Some((a, pa)), Some((b, pb))) = (before, here)
                        && a != b
                    {
                        if self.is_thin(pa, pb) {
                            let pair = [a.min(b), a.max(b)];
                            groups.join(a, b);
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
        let zone = self.asm.resolution().zone().mm();
        let mut corners = BTreeMap::new();
        for group in groups.groups() {
            let mut points = Vec::new();
            for (k, &id) in group.iter().enumerate() {
                geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
                budget.charge(1).map_err(BuildError::Exhausted)?;
                points.extend(self.point_at(id));
            }
            if let Some(&first) = group.first()
                && all_within(&points, zone, budget, stop)?
            {
                corners.extend(group.iter().map(|&id| (id, first)));
            }
        }
        // The faces with nothing left of them: those of one loop, of two corners or one.
        let mut gone = BTreeMap::new();
        let mut left = false;
        for (k, &face) in faces.iter().enumerate() {
            geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
            let sole = match uses::bounds(ex, face) {
                [only] => only.as_ref_id().and_then(|b| uses::loop_of(ex, b)),
                _ => None,
            };
            let mut of = None;
            if let Some(points) = sole.and_then(|l| polygon_of(ex, l)) {
                budget
                    .charge(points.len() as u64)
                    .map_err(BuildError::Exhausted)?;
                of = few(points, &corners, stop)?;
            }
            match of {
                Some(n) => drop(gone.insert(face, n)),
                None => left |= !self.joins.dropped.contains(&face),
            }
        }
        if !left || self.folds(&faces, &gone, &corners, budget, stop)? {
            return Ok(());
        }
        let mut told = BTreeSet::new();
        for (pair, lid) in thin {
            if corners.contains_key(&pair[0]) && told.insert(pair) {
                let (edge, vertices) = (lid, pair);
                (self.joins.notes).push(Note::EdgeCollapsed { edge, vertices });
            }
        }
        for plan in plans() {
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

    /// Whether two of `faces` that meet in what is left of one that is `gone`, a side, lie on the
    /// same side of it in one plane to within the resolution.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
    fn folds(
        &self,
        faces: &BTreeSet<u64>,
        gone: &BTreeMap<u64, usize>,
        corners: &BTreeMap<u64, u64>,
        budget: &mut Budget,
        stop: &Stop,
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
                stop.check().map_err(|_| BuildError::Cancelled)?;
                if gone.contains_key(&face) == stays || self.joins.dropped.contains(&face) {
                    continue;
                }
                let mut outline: Option<(f64, usize)> = None;
                let mut found = Vec::new();
                for (k, bound) in uses::bounds(ex, face).iter().enumerate() {
                    let polygon = bound.as_ref_id().and_then(|b| uses::loop_of(ex, b));
                    let Some(points) = polygon.and_then(|l| polygon_of(ex, l)) else {
                        continue;
                    };
                    budget
                        .charge(1 + points.len() as u64)
                        .map_err(BuildError::Exhausted)?;
                    let mut ring: Vec<(u64, Point3)> = Vec::new();
                    for (i, p) in points.iter().enumerate() {
                        geom::poll(i, stop).map_err(|_| BuildError::Cancelled)?;
                        ring.extend(corner(p).and_then(|id| Some((id, self.point_at(id)?))));
                    }
                    if !stays {
                        let ends = ring.iter().map(|c| c.0);
                        if let (Some(a), Some(b)) = (ends.clone().min(), ends.max())
                            && a != b
                        {
                            along.entry([a, b]).or_default();
                        }
                        continue;
                    }
                    let twice = twice_area(&ring);
                    if outline.is_none_or(|(most, _)| twice.length() > most) {
                        outline = Some((twice.length(), k));
                    }
                    let all: Rc<[Point3]> = ring.iter().map(|c| c.1).collect();
                    let next = ring.iter().cycle().skip(1);
                    for (i, (&(a, pa), &(b, pb))) in ring.iter().zip(next).enumerate() {
                        geom::poll(i, stop).map_err(|_| BuildError::Cancelled)?;
                        let pair = [a.min(b), a.max(b)];
                        if a != b && along.contains_key(&pair) {
                            found.push((k, pair, twice.cross(pb - pa), pa, twice, Rc::clone(&all)));
                        }
                    }
                }
                for (k, pair, into, at, normal, ring) in found {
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
            geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
            let [a, b] = sides.as_slice() else { continue };
            budget
                .charge((a.ring.len() + b.ring.len()) as u64)
                .map_err(BuildError::Exhausted)?;
            if a.into.dot(b.into) > 0.0 && (a.holds(b, zone) || b.holds(a, zone)) {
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
    ring: Rc<[Point3]>,
}

impl Side {
    /// Whether all corners of `other` are within `zone` of this one's plane.
    fn holds(&self, other: &Self, zone: f64) -> bool {
        (other.ring.iter()).all(|&p| (p - self.at).dot(self.normal).abs() < zone)
    }
}

/// Twice the area of the polygon `ring` along its normal, the way it turns.
fn twice_area(ring: &[(u64, Point3)]) -> Vec3 {
    let Some(&(_, o)) = ring.first() else {
        return Vec3::ZERO;
    };
    let next = ring.iter().skip(1);
    ring.iter()
        .zip(next)
        .fold(Vec3::ZERO, |sum, (&(_, a), &(_, b))| {
            sum + (a - o).cross(b - o)
        })
}

/// Whether every two of `points` are less than `reach` apart. Told by the box round them where that
/// says it, else by each pair, paid for before it is looked at.
fn all_within(points: &[Point3], reach: f64, budget: &mut Budget, stop: &Stop) -> Result<bool> {
    let all: Hull3d = points.iter().copied().collect();
    let Some(size) = all.finish().map(|b| b.size()) else {
        return Ok(false);
    };
    if size.length() < reach {
        return Ok(true);
    }
    if size.x.max(size.y).max(size.z) >= reach {
        return Ok(false);
    }
    for (k, &p) in points.iter().enumerate() {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        budget.charge(k as u64).map_err(BuildError::Exhausted)?;
        if points.iter().take(k).any(|&q| (p - q).length() >= reach) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How many corners the polygon of `points` has, two or one, where thin sides of it are out and
/// left it no more; `None` for any other, one the file writes with so few too.
fn few(points: &[Param], corners: &BTreeMap<u64, u64>, stop: &Stop) -> Result<Option<usize>> {
    let (mut written, mut now) = (BTreeSet::new(), BTreeSet::new());
    for (k, p) in points.iter().enumerate() {
        geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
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
