// Written for solidcorex. Apache-2.0.
//! Two seams that end at one vertex of a ring, and part there as the ring's faces move (row
//! `PF11901`, issue #2700).
//!
//! Two round walls that meet in one closed edge may both have their seam end at its one vertex: a
//! pipe and a reducer laid out from one direction. Where the reducer is off-centre its rulings lean
//! along the ring, and moved by the offset its seam crosses the new ring beside the pipe's. The
//! vertex then has two places and no one point holds both seams. Each seam stays on its surface:
//! the vertex becomes two, each at its own seam's crossing with the other wall, and the ring two
//! edges between them, arcs of the two walls' section.
//!
//! The longer arc keeps the edge; the other is new, and both carry the section's record. Which way
//! each runs is told by the old edge's run at its vertex: of the two arcs that leave the first place,
//! one runs with it and one against it, else this declines and the vertex is placed as any other.
//!
//! **A seam's end near a touch.** Where the walls are nearly tangent a seam crosses the other wall at
//! so small an angle that the wall's fit, a hundredth of a resolution off, moves the crossing along the
//! seam by many times that: 0.045 for a seam 0.005 beside a touch. The ring's curve, where the caller
//! gives it, crosses the same seam squarely. Where the new walls stand within
//! [`MARGIN_ANGLE`](scx_surface::MARGIN_ANGLE) of each other the seam's end is read there, for one seam
//! and for two ([`Work::seam_on_given`]); elsewhere the wall itself places it better than a fitted
//! curve does.

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use std::collections::BTreeMap;
use std::sync::Arc;

use super::split::Split;
use super::{NewCurve, Taken, Work, absent, closure, past, restarted, shared_corner};
use crate::error::LocalError;

/// The ring's own edge once its vertex is two: one arc of it, and which of its ends
/// (0 its start, 1 its end) goes to the new vertex.
pub(super) struct Ring {
    pub(super) edge: EdgeId,
    pub(super) end: usize,
    pub(super) curve: (Curve, Extent1d),
}

/// The most pairs of feet a crossing is read by ([`Work::crossing_of`]): enough for an angle of 40
/// degrees between the two from a thousand tolerances away.
const SETTLES: u32 = 32;

/// An arc of the ring and its run.
type Run = (Curve, Extent1d);

/// The two arcs of a ring between two places, and the record of a sampled one.
type Arcs = ([Run; 2], Option<Taken>);

impl Work<'_, '_> {
    /// The split of `v`, the one vertex of a ring at which the seams of both its faces end, where
    /// the moved seams meet the moved ring at two places (module docs); `None` where it is no such
    /// vertex or they meet it at one.
    pub(super) fn seams_part(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        // The ring, and each seam with its face.
        let (mut ring, mut seams) = (None, Vec::with_capacity(2));
        // no more edges are read than tell that it is another vertex
        for e in vx.edges().take(5) {
            let Some([f, g]) = two_faces(e) else {
                return Ok(None);
            };
            let [a, b] = e.ends();
            match (a == b, f == g) {
                (true, false) if ring.is_none_or(|(r, _)| r == e.id()) => {
                    ring = Some((e.id(), [f, g]));
                }
                (false, true) if seams.len() < 2 => seams.push((e.id(), f)),
                _ => return Ok(None),
            }
        }
        let (Some((ring, faces)), &[(s0, f0), (s1, f1)]) = (ring, seams.as_slice()) else {
            return Ok(None);
        };
        if f0 == f1 || !faces.contains(&f0) || !faces.contains(&f1) {
            return Ok(None);
        }
        let Some(section) = curves.get(&ring) else {
            return Ok(None);
        };
        // Where each seam meets the other wall.
        let mut places = [old; 2];
        for (place, (seam, across)) in places.iter_mut().zip([(s0, f1), (s1, f0)]) {
            let Some(NewCurve::Seam(c)) = curves.get(&seam) else {
                return Ok(None);
            };
            let given = match section {
                NewCurve::Given(ring) => self.crossing_of(c, ring, old)?,
                _ => None,
            };
            if let Some(p) = given
                && self.nearly_tangent([f0, f1], p)?
            {
                *place = p;
                continue;
            }
            let s = self.surface_of(across)?.clone();
            let Some(&p) = self.hits(c, &s, old, corners)?.first() else {
                return Ok(None);
            };
            *place = p;
        }
        let [a, b] = places;
        if a.distance(b) <= self.tol {
            return Ok(None);
        }
        let Some((arcs, taken)) = self.ring_arcs(section, [a, b])? else {
            return Ok(None);
        };
        let edge = body.edge(ring).ok_or_else(|| absent(ring.into()))?;
        let scx_brep::EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let leaves = |(c, run): (&Curve, &Extent1d)| -> Vec3 {
            let [d] = c.jet::<1>(run.min(), Approach::Above).d;
            d
        };
        let along = leaves((curve, interval));
        let [one, two] = arcs;
        let (with, against) = match [&one, &two].map(|(c, run)| leaves((c, run)).dot(along)) {
            [x, y] if x > 0.0 && y < 0.0 => (one, two),
            [x, y] if x < 0.0 && y > 0.0 => (two, one),
            _ => return Ok(None),
        };
        let middle = |(c, run): &Run| c.point(run.mid()).distance(a);
        // The new edge is the nearer arc, from `a` to `b`; the ring's edge keeps the other, run as
        // it did: on from `b` round to `a`, or from `a` round to `b`.
        let first = middle(&with) <= middle(&against);
        let (link, kept, end) = if first {
            (with, turned(&against), 0)
        } else {
            (against, with, 1)
        };
        let mut ridge = Vec::with_capacity(2);
        for (f, at_a) in [(f0, true), (f1, false)] {
            let Some((before, sense)) = self.use_before(f, ring) else {
                return Ok(None);
            };
            // Round the loop from its seam's place: from `a` in the first face, `b` in the second.
            let forward = sense == Sense::Forward;
            let leads = (first == forward) == at_a;
            let link_sense = if first { sense } else { sense.reversed() };
            let after = if leads { before } else { (ring, sense) };
            ridge.push((f, after, link_sense));
        }
        let Ok(ridge) = <[_; 2]>::try_from(ridge) else {
            return Ok(None);
        };
        if let (Some(sampled), Some(taken)) = (self.sampled.as_mut(), taken) {
            sampled.edges.insert(ring, taken);
        }
        Ok(Some(Split {
            v,
            a,
            b,
            far: vec![s1],
            ridge,
            curve: Some(link),
            taken,
            step: None,
            beside: false,
            ring: Some(Ring {
                edge: ring,
                end,
                curve: kept,
            }),
        }))
    }

    /// Where the one seam that ends at `v`, a vertex between two arcs of a ring that the caller gives,
    /// crosses them (module docs); `None` where `v` is no such vertex, or the crossing is not on all
    /// three within the tolerance: it is then placed as any other.
    pub(super) fn seam_on_given(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Point3>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seam, mut arcs) = (None, Vec::with_capacity(2));
        let mut walls: Option<[FaceId; 2]> = None;
        // no more edges are read than tell that it is another vertex
        for e in vx.edges().take(4) {
            let Some([f, g]) = two_faces(e) else {
                return Ok(None);
            };
            match curves.get(&e.id()) {
                Some(NewCurve::Seam(c)) if f == g && seam.is_none() => seam = Some((c, f)),
                Some(NewCurve::Given(c)) if f != g && arcs.len() < 2 => {
                    let pair = [f.min(g), f.max(g)];
                    if walls.is_some_and(|w| w != pair) {
                        return Ok(None);
                    }
                    walls = Some(pair);
                    arcs.push(c);
                }
                _ => return Ok(None),
            }
        }
        let (Some((seam, face)), Some(walls), &[one, two]) = (seam, walls, arcs.as_slice()) else {
            return Ok(None);
        };
        if !walls.contains(&face) {
            return Ok(None);
        }
        let Some(p) = self.crossing_of(seam, one, vx.point())? else {
            return Ok(None);
        };
        if !self.nearly_tangent(walls, p)? {
            return Ok(None);
        }
        let read = self.feet.invert(two, p, None, self.budget, self.stop)?;
        Ok((read.foot().distance <= self.tol).then_some(p))
    }

    /// Whether the two walls' new surfaces stand within [`MARGIN_ANGLE`](scx_surface::MARGIN_ANGLE) of
    /// each other at `p`, by their normals at its feet.
    fn nearly_tangent(&mut self, walls: [FaceId; 2], p: Point3) -> Result<bool, LocalError> {
        let mut normals = [Vec3::Z; 2];
        for (n, f) in normals.iter_mut().zip(walls) {
            let s = self.surface_of(f)?.clone();
            let (uv, _) = self.foot(&s, p)?;
            let Some(at) = s.normal(uv, [Approach::Above; 2]) else {
                return Ok(false);
            };
            *n = at.as_vec();
        }
        let [a, b] = normals;
        Ok(a.cross(b).length() <= scx_num::fmath::sin(scx_surface::MARGIN_ANGLE))
    }

    /// The point of `seam` where `ring` crosses it, by feet on each in turn from `near`: every pair of
    /// feet leaves the squared cosine of their angle of the way, and a ring runs about square to its
    /// seam. `None` where the feet do not settle to a thousandth of the tolerance, or settle apart
    /// by more than the tolerance.
    fn crossing_of(
        &mut self,
        seam: &Curve,
        ring: &Curve,
        near: Point3,
    ) -> Result<Option<Point3>, LocalError> {
        let mut at = near;
        for _ in 0..SETTLES {
            shared_corner::pay(self.budget, self.stop)?;
            let on_ring = self.feet.invert(ring, at, None, self.budget, self.stop)?;
            let q = ring.point(on_ring.foot().at);
            let on_seam = self.feet.invert(seam, q, None, self.budget, self.stop)?;
            let p = seam.point(on_seam.foot().at);
            if p.distance(at) <= 1e-3 * self.tol {
                return Ok((p.distance(q) <= self.tol).then_some(p));
            }
            at = p;
        }
        Ok(None)
    }

    /// The use before `ring`'s in its loop of `f`, and the sense of `ring`'s own.
    fn use_before(&self, f: FaceId, ring: EdgeId) -> Option<((EdgeId, Sense), Sense)> {
        let loops = &self.body.face(f)?.record().loops;
        let (uses, i) = loops.iter().find_map(|lp| {
            let i = lp.uses.iter().position(|u| u.edge == ring)?;
            Some((&lp.uses, i))
        })?;
        let own = uses.get(i)?.sense;
        let before = uses.get(i.checked_sub(1).unwrap_or(uses.len() - 1))?;
        (before.edge != ring).then_some(((before.edge, before.sense), own))
    }

    /// The two arcs of a closed section between `a` and `b`, both run from `a` to `b`, with the record
    /// of a sampled one; `None` where its pieces are not two such arcs. The section may be one closed
    /// curve, starting anywhere, or cut at the walls' seams, which are `a` and `b`.
    fn ring_arcs(
        &mut self,
        section: &NewCurve,
        [a, b]: [Point3; 2],
    ) -> Result<Option<Arcs>, LocalError> {
        let pieces: Vec<&Curve> = match section {
            NewCurve::Given(c) => vec![c],
            other => {
                let sure = other.picks().map_or(&[][..], super::kept::Picks::certified);
                // a touch's line stands off its walls: no section of them
                if sure.iter().any(|p| p.near != Length::ZERO) {
                    return Ok(None);
                }
                sure.iter().map(|p| &p.curve).collect()
            }
        };
        let (mut arcs, mut taken) = (Vec::with_capacity(2), None::<Taken>);
        for c in pieces {
            shared_corner::pay(self.budget, self.stop)?;
            let mut at = [0.0; 2];
            let mut held = true;
            for (t, p) in at.iter_mut().zip([a, b]) {
                let read = self.feet.invert(c, p, None, self.budget, self.stop)?;
                let foot = read.foot();
                held &= foot.distance <= self.tol;
                *t = foot.at;
            }
            if !held {
                continue;
            }
            let Some(found) = arcs_between(c, at, self.tol) else {
                return Ok(None);
            };
            arcs.extend(found);
            if let (Some(sampled), Curve::Nurbs(n)) = (self.sampled.as_ref(), c)
                && let Some(&(_, own)) = sampled.curves.iter().find(|(c, _)| Arc::ptr_eq(c, n))
            {
                taken = Some(taken.map_or(own, |t| t.join(own)));
            }
        }
        Ok(<[Run; 2]>::try_from(arcs).ok().map(|arcs| (arcs, taken)))
    }
}

/// The two faces of `e`, one twice for a seam; `None` for a sheet's rim or where more meet.
fn two_faces(e: scx_brep::Edge<'_>) -> Option<[FaceId; 2]> {
    let mut fins = e.fins().map(|f| f.face);
    match (fins.next(), fins.next(), fins.next()) {
        (Some(a), Some(b), None) => Some([a, b]),
        _ => None,
    }
}

/// The same arc run the other way.
fn turned((c, run): &Run) -> Run {
    (c.reversed(), run.negated())
}

/// The arcs of `c` between its parameters `a` and `b`, each run from `a` to `b`: both ways round a
/// closed curve, the one run of an open one. `None` where the two are one parameter or the curve
/// cannot be started again between them.
fn arcs_between(c: &Curve, [a, b]: [f64; 2], tol: f64) -> Option<Vec<Run>> {
    let (lo, hi) = (a.min(b), a.max(b));
    // run from `lo` on to `hi`, and from `hi` on round to `lo`
    let toward = |c: Curve, run: Extent1d, from_a: bool| {
        if from_a { (c, run) } else { turned(&(c, run)) }
    };
    let round = |from: f64, to: f64| Extent1d::new(from, to).filter(|_| from < to);
    if let Some(per) = c.domain().period() {
        let on = round(a, past(b, a, per))?;
        let back = round(b, past(a, b, per))?;
        return Some(vec![
            toward(c.clone(), on, true),
            toward(c.clone(), back, false),
        ]);
    }
    let inner = toward(c.clone(), round(lo, hi)?, a < b);
    let Some(d) = closure(c, tol) else {
        return Some(vec![inner]);
    };
    let ParamDomain::Bounded(_) = c.domain() else {
        return None;
    };
    // the closing point is a place itself, or lies inside the other arc
    let shut = c.point(d.min());
    let at_shut = |t: f64| c.point(t).distance(shut) <= tol;
    let outer = if at_shut(lo) && lo < 0.5 * (d.min() + d.max()) {
        (c.clone(), round(hi, d.max())?)
    } else if at_shut(hi) {
        (c.clone(), round(d.min(), lo)?)
    } else {
        let again = restarted(c, 0.5 * (lo + hi), tol)?;
        (again, round(hi, lo + d.length())?)
    };
    Some(vec![inner, toward(outer.0, outer.1, b < a)])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test
    use super::*;

    /// A square's outline as one closed curve of degree 1, its closing point a corner.
    fn square() -> Curve {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let poles = vec![
            at(0.0, 0.0),
            at(1.0, 0.0),
            at(1.0, 1.0),
            at(0.0, 1.0),
            at(0.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let c = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// Both ways round from one place to the other, wherever the two lie about the closing point
    /// and in either order: they start and end there and are as long together as the ring.
    #[test]
    fn a_ring_is_two_arcs_between_any_two_places() {
        let c = square();
        for (a, b) in [(0.5, 3.5), (1.0, 2.25), (0.0, 1.5), (1.5, 4.0)] {
            for at in [[a, b], [b, a]] {
                let arcs = arcs_between(&c, at, 1e-9).unwrap();
                assert_eq!(arcs.len(), 2);
                for (arc, run) in &arcs {
                    assert!(arc.point(run.min()).distance(c.point(at[0])) < 1e-12);
                    assert!(arc.point(run.max()).distance(c.point(at[1])) < 1e-12);
                }
                let long: f64 = arcs.iter().map(|(_, run)| run.length()).sum();
                assert!((long - 4.0).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn one_place_has_no_arcs() {
        assert!(arcs_between(&square(), [1.5, 1.5], 1e-9).is_none());
    }
}
