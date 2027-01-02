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
//! Two arcs as long as each other within the tolerance are told apart by the ring's two faces, which
//! use it in opposite senses ([`new_arc`]): no order of edges, faces or parameters decides.
//!
//! **A seam's end near a touch.** Where the walls are nearly tangent a seam crosses the other wall at
//! so small an angle that the wall's fit, a hundredth of a resolution off, moves the crossing along the
//! seam by many times that: 0.045 for a seam 0.005 beside a touch. The ring's curve, where the caller
//! gives it, crosses the same seam squarely. Where the new walls stand within
//! [`MARGIN_ANGLE`](scx_surface::MARGIN_ANGLE) of each other the seam's end is read there, for one seam
//! and for two ([`Work::seam_on_given`]); elsewhere the wall itself places it better than a fitted
//! curve does.

use scx_brep::{EdgeId, FaceId, LoopRecord, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use std::collections::BTreeMap;
use std::sync::Arc;

use super::split::Split;
use super::{NewCurve, Taken, Work, absent, closure, past, restarted_paid, shared_corner};
use crate::crossing::pay;
use crate::error::LocalError;

/// The ring's own edge once its vertex is two: one arc of it, and which of its ends
/// (0 its start, 1 its end) goes to the new vertex.
#[derive(Clone, Copy)]
pub(super) struct Ring {
    pub(super) edge: EdgeId,
    pub(super) end: usize,
}

/// The most pairs of feet a crossing is read by ([`Work::crossing_of`]): enough for an angle of 40
/// degrees between the two from a thousand tolerances away.
const SETTLES: u32 = 32;

/// An arc of the ring and its run.
pub(super) type Run = (Curve, Extent1d);

/// The two arcs of a ring between two places, and the record of a sampled one.
type Arcs = ([Way; 2], Option<Taken>);

/// A ring's split, and the run its own edge keeps.
type Parted = (Split, (EdgeId, Run));

/// An arc between the places `a` and `b`, as its curve runs: from `a` to `b` or from `b` to `a`.
#[derive(Clone, Debug)]
struct Way {
    run: Run,
    from_a: bool,
}

impl Way {
    /// The direction in which it leaves `a`.
    fn leaves(&self) -> Vec3 {
        let (c, run) = &self.run;
        if self.from_a {
            let [d] = c.jet::<1>(run.min(), Approach::Above).d;
            d
        } else {
            let [d] = c.jet::<1>(run.max(), Approach::Below).d;
            -d
        }
    }

    /// The arc run from `a` to `b` (`from_a`) or back.
    fn run(self, from_a: bool, budget: &mut Budget, stop: &Stop) -> Result<Run, LocalError> {
        if self.from_a == from_a {
            return Ok(self.run);
        }
        let (c, run) = self.run;
        pay(budget, stop, size(&c))?;
        Ok((c.reversed(), run.negated()))
    }
}

/// What a copy of `c` is charged: its control points.
fn size(c: &Curve) -> u64 {
    match c {
        Curve::Nurbs(n) => n.points().len() as u64,
        _ => 1,
    }
}

impl Work<'_, '_> {
    /// The split of `v`, the one vertex of a ring at which the seams of both its faces end, where
    /// the moved seams meet the moved ring at two places (module docs); `None` where it is no such
    /// vertex or they meet it at one. With it the ring's own edge and its new run.
    pub(super) fn seams_part(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Parted>, LocalError> {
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
        let [along] = curve.jet::<1>(interval.min(), Approach::Above).d;
        let mut uses = Vec::with_capacity(2);
        for f in [f0, f1] {
            let Some(face) = body.face(f) else {
                return Ok(None);
            };
            let Some(found) = use_before(&face.record().loops, ring, self.budget, self.stop)?
            else {
                return Ok(None);
            };
            uses.push(found);
        }
        let &[(before0, sense0), (before1, sense1)] = uses.as_slice() else {
            return Ok(None);
        };
        if sense0 == sense1 {
            return Ok(None);
        }
        let forward = sense0 == Sense::Forward;
        let Some((new, old_edges, first)) =
            new_arc(arcs, along, forward, self.tol, self.budget, self.stop)?
        else {
            return Ok(None);
        };
        // The new edge runs from `a` to `b`; the ring's edge keeps the other arc, run as it did: on
        // from `b` round to `a`, or from `a` round to `b`.
        let link = new.run(true, self.budget, self.stop)?;
        let kept = old_edges.run(!first, self.budget, self.stop)?;
        let end = usize::from(!first);
        let mut ridge = Vec::with_capacity(2);
        for (f, before, sense, at_a) in [(f0, before0, sense0, true), (f1, before1, sense1, false)]
        {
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
        let split = Split {
            v,
            a,
            b,
            far: vec![s1],
            ridge,
            curve: Some(link),
            taken,
            step: None,
            beside: false,
            ring: Some(Ring { edge: ring, end }),
        };
        Ok(Some((split, (ring, kept))))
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

    /// The two arcs of a closed section between `a` and `b`, with the record
    /// of a sampled one; `None` where its pieces are not two such arcs. The section may be one closed
    /// curve, starting anywhere, or cut at the walls' seams, which are `a` and `b`.
    fn ring_arcs(
        &mut self,
        section: &NewCurve,
        [a, b]: [Point3; 2],
    ) -> Result<Option<Arcs>, LocalError> {
        let (one, sure) = match section {
            NewCurve::Given(c) => (Some(c), &[][..]),
            other => (
                None,
                other.picks().map_or(&[][..], super::kept::Picks::certified),
            ),
        };
        for p in sure {
            pay(self.budget, self.stop, 1)?;
            // a touch's line stands off its walls: no section of them
            if p.near != Length::ZERO {
                return Ok(None);
            }
        }
        let (mut arcs, mut taken) = (Vec::with_capacity(2), None::<Taken>);
        for c in one.into_iter().chain(sure.iter().map(|p| &p.curve)) {
            pay(self.budget, self.stop, 1)?;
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
            let Some(found) = arcs_between(c, at, self.tol, self.budget, self.stop)? else {
                return Ok(None);
            };
            arcs.extend(found);
            if let (Some(sampled), Curve::Nurbs(n)) = (self.sampled.as_ref(), c)
                && let Some(own) = record_of(&sampled.curves, n, self.budget, self.stop)?
            {
                taken = Some(taken.map_or(own, |t| t.join(own)));
            }
        }
        Ok(<[Way; 2]>::try_from(arcs).ok().map(|arcs| (arcs, taken)))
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

/// The record of the sampled branch `n` among `curves`: a unit for each one looked at.
fn record_of<T: Copy>(
    curves: &[(Arc<NurbsCurve<3>>, T)],
    n: &Arc<NurbsCurve<3>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<T>, LocalError> {
    for (c, taken) in curves {
        pay(budget, stop, 1)?;
        if Arc::ptr_eq(c, n) {
            return Ok(Some(*taken));
        }
    }
    Ok(None)
}

/// An edge and the sense a loop uses it in.
type Used = (EdgeId, Sense);

/// The use before `ring`'s in its loop, and the sense of `ring`'s own; `None` where the ring is
/// alone in it. A unit for each loop and each use looked at.
fn use_before(
    loops: &[LoopRecord],
    ring: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Used, Sense)>, LocalError> {
    for lp in loops {
        pay(budget, stop, 1)?;
        let mut before = lp.uses.last();
        for u in &lp.uses {
            pay(budget, stop, 1)?;
            if u.edge == ring {
                let before = before.filter(|b| b.edge != ring);
                return Ok(before.map(|b| ((b.edge, b.sense), u.sense)));
            }
            before = Some(u);
        }
    }
    Ok(None)
}

/// Which of a ring's two arcs is the new edge, then the one that stays the ring's, and whether the new
/// one leaves `a` with the ring's run (`along`, the old edge's direction at its vertex); `None` where not
/// one of the two does and one does not.
///
/// The new one is the shorter by more than `tol`. Of two as long as each other it is the one that
/// leaves, with the ring's run, the seam of the face that uses the ring forward (`forward`: that is
/// `a`'s). The other face uses it reversed, so `a` and `b` exchanged give the same arc, and the edge
/// turned round does too.
fn new_arc(
    arcs: [Way; 2],
    along: Vec3,
    forward: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Way, Way, bool)>, LocalError> {
    let turns = [0, 1].map(|i: usize| arcs.get(i).map_or(0.0, |a| a.leaves().dot(along)));
    let [one, two] = arcs;
    let (with, against) = match turns {
        [x, y] if x > 0.0 && y < 0.0 => (one, two),
        [x, y] if x < 0.0 && y > 0.0 => (two, one),
        _ => return Ok(None),
    };
    let first = match shorter([&with.run, &against.run], tol, budget, stop)? {
        Some(i) => i == 0,
        None => forward,
    };
    Ok(Some(if first {
        (with, against, true)
    } else {
        (against, with, false)
    }))
}

/// Which of two arcs is shorter by more than `tol`, by certified brackets of their lengths, each
/// asked sixteen times narrower until they part; `None` where they do not. The brackets are read of
/// the arcs as their curve runs, so the same two in either order give the same answer.
fn shorter(
    arcs: [&Run; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, LocalError> {
    let mut width = f64::MAX;
    loop {
        let mut read = [(0.0, 0.0, false); 2];
        for (r, (c, run)) in read.iter_mut().zip(arcs) {
            pay(budget, stop, 1)?;
            *r = match c.length_up_to(*run, f64::MAX, width, budget, stop) {
                Ok(Some(b)) => (b.lower, b.upper, b.short.is_some()),
                Err(e @ (CurveError::Exhausted(_) | CurveError::Stopped)) => return Err(e.into()),
                // no length to be had: neither is the shorter
                Ok(None) | Err(_) => return Ok(None),
            };
        }
        let [a, b] = read;
        if b.0 - a.1 > tol {
            return Ok(Some(0));
        }
        if a.0 - b.1 > tol {
            return Ok(Some(1));
        }
        // they differ by less, or no narrower bracket comes
        let apart = (a.1 - b.0).max(b.1 - a.0);
        if apart <= tol || width <= 0.25 * tol || a.2 || b.2 {
            return Ok(None);
        }
        width = ((a.1 - a.0).max(b.1 - b.0) / 16.0).max(0.25 * tol);
    }
}

/// The arcs of `c` between its parameters `a` and `b`: both ways round a closed curve, the one run of
/// an open one. `None` where the two are one parameter or the curve cannot be started again between
/// them. A curve started again is charged for its two trims and the join, each before it is made.
fn arcs_between(
    c: &Curve,
    [a, b]: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Way>>, LocalError> {
    let (lo, hi) = (a.min(b), a.max(b));
    let arc = |c: &Curve, from: f64, to: f64, from_a: bool| {
        let run = Extent1d::new(from, to).filter(|_| from < to)?;
        Some(Way {
            run: (c.clone(), run),
            from_a,
        })
    };
    let pair = |x: Option<Way>, y: Option<Way>| x.zip(y).map(|(x, y)| vec![x, y]);
    if let Some(per) = c.domain().period() {
        let on = arc(c, a, past(b, a, per), true);
        return Ok(pair(on, arc(c, b, past(a, b, per), false)));
    }
    let Some(inner) = arc(c, lo, hi, a < b) else {
        return Ok(None);
    };
    let Some(d) = closure(c, tol) else {
        return Ok(Some(vec![inner]));
    };
    // the closing point is a place itself, or lies inside the other arc
    let shut = c.point(d.min());
    let at_shut = |t: f64| c.point(t).distance(shut) <= tol;
    let outer = if at_shut(lo) && lo < 0.5 * (d.min() + d.max()) {
        arc(c, hi, d.max(), b < a)
    } else if at_shut(hi) {
        arc(c, d.min(), lo, b < a)
    } else {
        let mut pay = |units| pay(budget, stop, units);
        restarted_paid(c, 0.5 * (lo + hi), tol, &mut pay)?
            .and_then(|again| arc(&again, hi, lo + d.length(), b < a))
    };
    Ok(pair(Some(inner), outer))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test
    use super::*;
    use crate::crossing::paid::with;
    use core::f64::consts::TAU;
    use scx_brep::{EdgeUse, UseGeom};
    use scx_num::fmath::{cos, sin_cos};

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
        let c = NurbsCurve::new(knots, poles, None).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// The unit circle on spans that end at these degrees, over uneven knots: exact rational
    /// quadratics, closed on a point.
    fn circle(degrees: &[f64], at: &[f64]) -> Curve {
        let (mut poles, mut weights) = (vec![[1.0, 0.0, 0.0]], vec![1.0]);
        for w in degrees.windows(2) {
            let [from, to] = [w[0].to_radians(), w[1].to_radians()];
            let half = cos(0.5 * (to - from));
            let (s, c) = sin_cos(0.5 * (from + to));
            poles.push([c / half, s / half, 0.0]);
            weights.push(half);
            let (s, c) = sin_cos(to);
            poles.push([c, s, 0.0]);
            weights.push(1.0);
        }
        let last = *at.last().unwrap();
        let mut knots = vec![at[0]];
        knots.extend(at.iter().flat_map(|&k| [k, k]));
        knots.push(last);
        let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
        let c = NurbsCurve::new(knots, poles, Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// The circle on `n` equal spans, a knot at every whole number.
    fn even(n: u32) -> Curve {
        let at: Vec<f64> = (0..=n).map(f64::from).collect();
        let degrees: Vec<f64> = at.iter().map(|k| 360.0 * k / f64::from(n)).collect();
        circle(&degrees, &at)
    }

    const TOL: f64 = 1e-5;

    fn free<T>(f: impl FnOnce(&mut Budget, &Stop) -> Result<T, LocalError>) -> T {
        f(&mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The new edge and the ring's between the parameters `at`, the old edge run as `c` is (or
    /// `back`) at the first.
    fn chosen(c: &Curve, at: [f64; 2], back: bool, forward: bool) -> (Way, Way, bool) {
        let [d] = c.jet::<1>(at[0], Approach::Above).d;
        free(|budget, stop| {
            let arcs = arcs_between(c, at, TOL, budget, stop)?.unwrap();
            let arcs = <[Way; 2]>::try_from(arcs).unwrap();
            new_arc(arcs, if back { -d } else { d }, forward, TOL, budget, stop)
        })
        .unwrap()
    }

    fn long(w: &Way) -> f64 {
        w.run.0.length_bracket(w.run.1, 1e-9).unwrap().upper
    }

    /// The shorter arc is the new edge on rings whose parameter runs unevenly: a quarter turn and a
    /// 36th, each on a 20th of the knots where the last degrees have most of them, from either place to
    /// the other and whichever face uses the ring forward. By the points at the middle of each parameter
    /// run the 270 and the 350 degrees looked the nearer from one of the two places.
    #[test]
    fn the_shorter_arc_is_new_however_the_parameter_runs() {
        let five = [0.0, 90.0, 180.0, 270.0, 350.0, 360.0];
        let six = [0.0, 10.0, 90.0, 180.0, 270.0, 359.0, 360.0];
        let rings = [
            (circle(&five, &[0.0, 0.05, 0.1, 0.15, 0.2, 1.0]), 90.0_f64),
            (circle(&six, &[0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 1.0]), 10.0),
        ];
        for (c, degrees) in &rings {
            let turn = degrees.to_radians();
            for at in [[0.0, 0.05], [0.05, 0.0]] {
                for (back, forward) in [(false, false), (false, true), (true, false), (true, true)]
                {
                    let (new, old, with) = chosen(c, at, back, forward);
                    assert!((long(&new) - turn).abs() < 1e-8, "{degrees} {at:?}");
                    assert!((long(&old) - (TAU - turn)).abs() < 1e-8, "{degrees} {at:?}");
                    assert_eq!(with, (at[0] < at[1]) != back);
                }
            }
        }
    }

    /// Two halves of a circle: the faces' senses tell them apart, and the two places exchanged
    /// (the other face's sense with them) or the edge turned round (both senses with it) give the
    /// same new edge.
    #[test]
    fn of_two_arcs_as_long_the_faces_tell_the_new_one() {
        let c = even(4);
        for [a, b] in [[1.0, 3.0], [0.0, 2.0], [0.5, 2.5]] {
            let run = |at, back, forward| chosen(&c, at, back, forward).0.run.1;
            for forward in [false, true] {
                let one = run([a, b], false, forward);
                assert_eq!(one, run([b, a], false, !forward));
                assert_eq!(one, run([a, b], true, !forward));
                assert_eq!(one, run([b, a], true, forward));
                assert_ne!(one, run([a, b], false, !forward));
            }
        }
    }

    /// `f` is done for the units it takes and not for one fewer, stops at every payment, before the units
    /// of it are spent, and its units and payments are these.
    fn paid<T: core::fmt::Debug>(
        f: impl Fn(&mut Budget, &Stop) -> Result<T, LocalError>,
    ) -> [u64; 2] {
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let (got, told) = with(&stop, usize::MAX, || f(&mut all, &stop));
        got.unwrap();
        let units = all.used();
        f(&mut Budget::new(units), &Stop::new()).unwrap();
        let short = f(&mut Budget::new(units - 1), &Stop::new()).unwrap_err();
        assert_eq!(short.kind(), scx_num::error::ErrorKind::Exhausted);
        let mut last = None;
        for after in 0..usize::try_from(told[0]).unwrap() {
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let (got, _) = with(&stop, after, || f(&mut budget, &stop));
            assert_eq!(got.unwrap_err(), LocalError::Stopped);
            assert!(budget.used() < units && last.is_none_or(|l| l < budget.used()));
            last = Some(budget.used());
        }
        [units, told[0]]
    }

    /// A long ring cut on both sides of its closing point is charged for its two trims and the join by
    /// its size; cut at the point it needs none.
    #[test]
    fn a_long_ring_started_again_is_paid_by_its_size() {
        let cost = |n: u32, at: [f64; 2]| {
            let c = even(n);
            paid(|budget, stop| {
                let arcs = arcs_between(&c, at, TOL, budget, stop)?;
                assert_eq!(arcs.map(|a| a.len()), Some(2));
                Ok(())
            })
        };
        // 2 n + 1 points, each three times for a trim, a trim and the join
        for n in [64, 256] {
            let units = 9 * (2 * u64::from(n) + 1);
            assert_eq!(cost(n, [1.5, f64::from(n) - 1.5]), [units, 3]);
        }
        let c = even(64);
        let (stop, mut none) = (Stop::new(), Budget::new(0));
        assert!(
            arcs_between(&c, [0.0, 20.5], TOL, &mut none, &stop)
                .unwrap()
                .is_some()
        );
    }

    /// The choice pays for its lengths, stops in them, and an arc turned round is charged by its size.
    #[test]
    fn the_choice_and_the_turning_are_paid() {
        let cost = |n: u32| {
            let c = even(n);
            let [d] = c.jet::<1>(1.0, Approach::Above).d;
            let at = [1.0, 0.25 * f64::from(n)];
            let arcs = free(|budget, stop| arcs_between(&c, at, TOL, budget, stop)).unwrap();
            let arcs = <[Way; 2]>::try_from(arcs).unwrap();
            let [lengths, _] = paid(|budget, stop| {
                new_arc(arcs.clone(), d, true, TOL, budget, stop).map(|found| found.is_some())
            });
            let [one, _] = arcs;
            let [turned, _] = paid(|budget, stop| one.clone().run(false, budget, stop));
            assert_eq!(turned, 2 * u64::from(n) + 1);
            lengths
        };
        let (few, many) = (cost(64), cost(256));
        assert!(few >= 64 && many <= 5 * few, "{few} {many}");
    }

    /// The ring late in a loop, after many others, and in a later loop: a unit for each use and loop.
    #[test]
    fn a_late_ring_is_paid_use_by_use() {
        let ring = EdgeId::from_raw(7);
        let used = |e: EdgeId| {
            let place = UseGeom::Point(scx_num::vector2d::Point2::new(0.0, 0.0));
            EdgeUse::new(e, Sense::Reversed, place)
        };
        for n in [50_u32, 200] {
            let many = || (0..n).map(|i| used(EdgeId::from_raw(100 + i)));
            let last = LoopRecord::new(many().chain([used(ring)]).collect());
            let loops = [LoopRecord::new(many().collect()), last];
            let found = free(|budget, stop| use_before(&loops, ring, budget, stop));
            let before = (EdgeId::from_raw(99 + n), Sense::Reversed);
            assert_eq!(found, Some((before, Sense::Reversed)));
            let units = 2 * u64::from(n) + 3;
            let cost = paid(|budget, stop| use_before(&loops, ring, budget, stop));
            assert_eq!(cost, [units; 2]);
            // the miss too
            let cost = paid(|budget, stop| use_before(&loops[..1], ring, budget, stop));
            assert_eq!(cost, [u64::from(n) + 1; 2]);
        }
        // first in its loop it comes after the last; alone it has none before it
        let other = EdgeId::from_raw(8);
        let first = [LoopRecord::new(vec![used(ring), used(other)])];
        let found = free(|budget, stop| use_before(&first, ring, budget, stop));
        assert_eq!(found, Some(((other, Sense::Reversed), Sense::Reversed)));
        let alone = [LoopRecord::new(vec![used(ring)])];
        assert!(free(|budget, stop| use_before(&alone, ring, budget, stop)).is_none());
    }

    /// A branch's record is looked for at a unit each, one that is not there too.
    #[test]
    fn the_branches_looked_through_are_paid() {
        let branch = || match square() {
            Curve::Nurbs(n) => n,
            _ => unreachable!(),
        };
        let all: Vec<_> = (0..40_u64).map(|i| (branch(), i)).collect();
        let (late, none) = (Arc::clone(&all[39].0), branch());
        for (n, found) in [(&late, Some(39)), (&none, None)] {
            assert_eq!(free(|budget, stop| record_of(&all, n, budget, stop)), found);
            assert_eq!(
                paid(|budget, stop| record_of(&all, n, budget, stop)),
                [40; 2]
            );
        }
    }

    /// Both ways round from one place to the other, wherever the two lie about the closing point
    /// and in either order: they start and end there and are as long together as the ring.
    #[test]
    fn a_ring_is_two_arcs_between_any_two_places() {
        let c = square();
        for (a, b) in [(0.5, 3.5), (1.0, 2.25), (0.0, 1.5), (1.5, 4.0)] {
            for at in [[a, b], [b, a]] {
                let arcs = free(|budget, stop| arcs_between(&c, at, 1e-9, budget, stop)).unwrap();
                assert_eq!(arcs.len(), 2);
                for way in &arcs {
                    let (arc, run) = free(|budget, stop| way.clone().run(true, budget, stop));
                    assert!(arc.point(run.min()).distance(c.point(at[0])) < 1e-12);
                    assert!(arc.point(run.max()).distance(c.point(at[1])) < 1e-12);
                    let [d] = arc.jet::<1>(run.min(), Approach::Above).d;
                    assert!((way.leaves() - d).length() < 1e-12);
                }
                let long: f64 = arcs.iter().map(|w| w.run.1.length()).sum();
                assert!((long - 4.0).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn one_place_has_no_arcs() {
        let none = free(|budget, stop| arcs_between(&square(), [1.5, 1.5], 1e-9, budget, stop));
        assert!(none.is_none());
    }
}
