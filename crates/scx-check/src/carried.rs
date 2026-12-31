// Written for solidcorex. Apache-2.0.
//! The faults an edit's result has from the body it started from (row `PF12554`, issue #3221; 09 §6):
//! told apart from the edit's own, so that a step far from an imported part's loose edge is not refused
//! for that edge.
//!
//! A finding is carried only where the body before, asked the same question, answers with the same fault at
//! the same place. Four kinds are asked: a record past the ratio limit ([`Finding::WideEdge`],
//! [`Finding::WideVertex`]), one that bridges its curve's end ([`Finding::LooseEdge`]) and a curve's shape
//! ([`Finding::CurveShape`]).
//!
//! - **a wide or loose edge**: an edge of the base that has the finding itself ([`wide_edge`], with its
//!   record, basis and ends), recorded as wide or wider, on the same curve over the same stretch or a longer
//!   one, between faces on the same surfaces. Each end is asked alone ([`Piece::end_held`]), whichever
//!   finding the edge has: an end only its record bridges now ([`end_loose`]) is the base's own and was so
//!   bridged there; an end the step made stands [`Piece::beside`] its vertex. One end never answers for the
//!   other;
//! - **a wide vertex**: a vertex of the base at the same point that has the finding itself, recorded as wide
//!   or wider, where every edge that ends at it now is such a piece of one that ended there;
//! - **a curve's shape**: an edge of the base on the same curve, read with its own faces and its own ends
//!   ([`curves::fails_over`]), fails over its own stretch, and over the stretch in use now fails first at the
//!   same test and the same parameter. A tight section that a face of the base cleared was no fault there.
//!
//! **What the step wrote excuses nothing**: a record counts as far as the base had it, on the same vertex or
//! edge. Every other kind of finding stays the step's.
//!
//! Matched by value and not by the operation's [`Changes`](scx_brep::Changes): a check has the two bodies
//! alone. An edge that kept its id is asked first, then the others.
//!
//! perf: nothing where the result has no such finding. Where it has, all that is read is paid for before
//! ([`Work`]): each edge or vertex passed over, each fin, and curves and surfaces by the numbers they store.
//! What cannot be paid is not established, and the finding stays the step's.

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

use crate::curves::{self, section::Sections};
use crate::error::CheckError;
use crate::findings::Finding;
use crate::gaps::{EdgeEnd, end_loose, wide_edge, wide_vertex};

/// Why a question about the base has no answer.
enum Halt {
    /// It could not be paid for.
    Short,
    /// The caller stopped it.
    Stopped,
}

/// What the questions are paid from. A payment past what is left takes nothing.
struct Work<'w> {
    budget: &'w mut Budget,
    stop: &'w Stop,
}

/// The entities passed over between two looks at the stop.
const BLOCK: usize = 1024;

impl Work<'_> {
    fn pay(&mut self, units: usize) -> Result<(), Halt> {
        self.stop.check().map_err(|_| Halt::Stopped)?;
        let units = units as u64;
        if self.budget.remaining() < units || self.budget.charge(units).is_err() {
            return Err(Halt::Short);
        }
        Ok(())
    }

    /// The first of `all` that `is`, a unit for each of the `slots` of the table they stand in, holes too,
    /// before the first is looked at. The stop is asked at each [`BLOCK`] of either.
    fn find<T: Copy>(
        &mut self,
        slots: usize,
        all: impl Iterator<Item = T>,
        mut is: impl FnMut(T, &mut Self) -> Result<bool, Halt>,
    ) -> Result<Option<T>, Halt> {
        let mut left = slots;
        while left > 0 {
            let block = left.min(BLOCK);
            self.pay(block)?;
            left -= block;
        }
        for (i, one) in all.enumerate() {
            if i % BLOCK == 0 {
                self.pay(0)?;
            }
            if is(one, self)? {
                return Ok(Some(one));
            }
        }
        Ok(None)
    }
}

/// `list`, the findings of `body` as an edit of `base`, parted into the edit's own and those
/// carried from `base` (module docs), each in its order.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set.
pub(crate) fn part(
    body: &Brep,
    base: &Brep,
    list: Vec<Finding>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Finding>, Vec<Finding>), CheckError> {
    let (mut own, mut carried) = (Vec::with_capacity(list.len()), Vec::new());
    let mut old = Old {
        base,
        sections: Sections::new(base),
        stars: false,
    };
    for f in list {
        cx.stop.check().map_err(|_| CheckError::Cancelled)?;
        let had = match f {
            Finding::WideEdge { edge, .. } | Finding::LooseEdge { edge, .. } => {
                old.had_record(body, edge, budget, cx.stop)
            }
            Finding::WideVertex { vertex, .. } => old.had_corner(body, vertex, budget, cx.stop),
            Finding::CurveShape { .. } => old.had_shape(body, &f, budget, cx),
            _ => Ok(false),
        };
        let had = match had {
            Ok(had) => had,
            Err(Halt::Short) => false,
            Err(Halt::Stopped) => return Err(CheckError::Cancelled),
        };
        if had { &mut carried } else { &mut own }.push(f);
    }
    Ok((own, carried))
}

/// The body before, as it is asked.
struct Old<'a> {
    base: &'a Brep,
    sections: Sections<'a>,
    /// Whether the edges at each vertex of both bodies are paid for and found.
    stars: bool,
}

impl<'a> Old<'a> {
    /// Whether an edge of the base has the record finding the edge `id` of `body` has.
    fn had_record(
        &self,
        body: &Brep,
        id: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let mut work = Work { budget, stop };
        let res = body.resolution();
        let Some((now, found)) = body.edge(id).and_then(|e| Some((e, wide_edge(e, res)?))) else {
            return Ok(false);
        };
        let kind = core::mem::discriminant(&found);
        self.edge_that(id, &mut work, |was, work| {
            let Some(piece) = Piece::of(now, was) else {
                return Ok(false);
            };
            let zone = res.zone().mm();
            Ok(no_wider(now.accuracy(), was.accuracy())
                && wide_edge(was, res).is_some_and(|w| core::mem::discriminant(&w) == kind)
                && piece.end_held(EdgeEnd::Start, self.base, zone)
                && piece.end_held(EdgeEnd::End, self.base, zone)
                && same_curve(now, was, work)?
                && between_same(body, now, self.base, was, work)?)
        })
        .map(|was| was.is_some())
    }

    /// Whether the vertex `id` of `body` is one of the base with that finding, with no edge at it but
    /// pieces of the edges that ended there.
    fn had_corner(
        &mut self,
        body: &Brep,
        id: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let mut work = Work { budget, stop };
        let res = body.resolution();
        let Some(now) = body.vertex(id) else {
            return Ok(false);
        };
        let alike = |was: Vertex<'_>| {
            was.point() == now.point()
                && no_wider(now.accuracy(), was.accuracy())
                && wide_vertex(was, res).is_some()
        };
        work.pay(1)?;
        let was = match self.base.vertex(id).filter(|&v| alike(v)) {
            Some(v) => Some(v),
            None => work.find(self.base.vertex_slots(), self.base.vertices(), |v, _| {
                Ok(alike(v))
            })?,
        };
        let Some(was) = was else {
            return Ok(false);
        };
        if !self.stars {
            body.read_stars_by(|n| work.pay(n))?;
            self.base.read_stars_by(|n| work.pay(n))?;
            self.stars = true;
        }
        for e in now.edges() {
            work.pay(1)?;
            let ended = |w: Edge<'_>, work: &mut Work<'_>| {
                let Some(piece) = Piece::of(e, w) else {
                    return Ok(false);
                };
                let own = [(EdgeEnd::Start, e.start()), (EdgeEnd::End, e.end())]
                    .into_iter()
                    .filter(|(_, v)| v.id() == id)
                    .all(|(end, _)| piece.own(end));
                Ok(own && same_curve(e, w, work)? && between_same(body, e, self.base, w, work)?)
            };
            let same = self
                .base
                .edge(e.id())
                .filter(|w| w.ends().contains(&was.id()));
            let kept = match same {
                Some(w) => ended(w, &mut work)?,
                None => false,
            };
            if !kept {
                let mut some = false;
                for w in was.edges() {
                    work.pay(1)?;
                    if ended(w, &mut work)? {
                        some = true;
                        break;
                    }
                }
                if !some {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether an edge of the base, with its own faces, fails the same shape test at the same place of
    /// the same curve.
    fn had_shape(
        &mut self,
        body: &Brep,
        f: &Finding,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, Halt> {
        let &Finding::CurveShape { edge, test, at } = f else {
            return Ok(false);
        };
        let Some((now, over)) = body.edge(edge).and_then(|e| Some((e, stretch(e)?))) else {
            return Ok(false);
        };
        let res = body.resolution();
        let mut work = Work {
            budget: &mut *budget,
            stop: cx.stop,
        };
        let was = self.edge_that(edge, &mut work, |was, work| {
            Ok(Piece::of(now, was).is_some() && same_curve(now, was, work)?)
        })?;
        let Some((was, whole)) = was.and_then(|w| Some((w, stretch(w)?))) else {
            return Ok(false);
        };
        let mut fails = |over: Extent1d| {
            curves::fails_over(was, over, res, &mut self.sections, cx, budget)
                .map_err(|_| Halt::Stopped)
        };
        let here = fails(over)? == Some((test, at));
        Ok(here && (over == whole || fails(whole)?.is_some()))
    }

    /// The edge of the base that `is` the one asked for: the one of the id `id` first, which it is unless
    /// the edit numbered it anew.
    fn edge_that(
        &self,
        id: EdgeId,
        work: &mut Work<'_>,
        mut is: impl FnMut(Edge<'a>, &mut Work<'_>) -> Result<bool, Halt>,
    ) -> Result<Option<Edge<'a>>, Halt> {
        work.pay(1)?;
        if let Some(was) = self.base.edge(id)
            && is(was, work)?
        {
            return Ok(Some(was));
        }
        work.find(self.base.edge_slots(), self.base.edges(), |was, work| {
            is(was, work)
        })
    }
}

/// Whether a record is no wider than another; one that is not there claims nothing past the zone.
fn no_wider(now: Option<&Recorded>, was: Option<&Recorded>) -> bool {
    mm(now) <= mm(was)
}

fn mm(r: Option<&Recorded>) -> f64 {
    r.map_or(0.0, |r| r.acc.length().mm())
}

/// The stretch of its curve an edge runs over.
fn stretch(e: Edge<'_>) -> Option<Extent1d> {
    match e.shape() {
        EdgeShape::Curve { interval, .. } => Some(*interval),
        EdgeShape::Collapsed => None,
    }
}

/// Whether two edges run on one curve, to the bit, paid by what the curves store.
fn same_curve(now: Edge<'_>, was: Edge<'_>, work: &mut Work<'_>) -> Result<bool, Halt> {
    now.same_curve_by(was, |n| work.pay(n))
}

/// Whether `now` runs between faces on the surfaces `was` ran between, each one once: the face of the
/// same id first. Read from the fins, a unit each, and the surfaces by what they store.
fn between_same(
    body: &Brep,
    now: Edge<'_>,
    base: &Brep,
    was: Edge<'_>,
    work: &mut Work<'_>,
) -> Result<bool, Halt> {
    if now.fins().len() != was.fins().len() {
        return Ok(false);
    }
    work.pay(now.fins().len() + was.fins().len())?;
    let mut left: Vec<Face<'_>> = was.fins().filter_map(|f| base.face(f.face)).collect();
    for fin in now.fins() {
        let Some(face) = body.face(fin.face) else {
            return Ok(false);
        };
        work.pay(left.len())?;
        if let Some(i) = left.iter().position(|w| w.id() == fin.face) {
            left.swap(0, i);
        }
        let mut found = None;
        for (i, w) in left.iter().enumerate() {
            if face.same_surface_by(*w, |n| work.pay(n))? {
                found = Some(i);
                break;
            }
        }
        let Some(i) = found else {
            return Ok(false);
        };
        left.swap_remove(i);
    }
    Ok(left.is_empty())
}

/// An edge of the result and the edge of the base whose stretch holds its own.
#[derive(Clone, Copy)]
struct Piece<'n, 'w> {
    now: Edge<'n>,
    was: Edge<'w>,
    over: Extent1d,
    whole: Extent1d,
}

impl<'n, 'w> Piece<'n, 'w> {
    /// `None` where the stretch is not within the other. The curves are not compared.
    fn of(now: Edge<'n>, was: Edge<'w>) -> Option<Self> {
        let (over, whole) = (stretch(now)?, stretch(was)?);
        (whole.min() <= over.min() && over.max() <= whole.max()).then_some(Self {
            now,
            was,
            over,
            whole,
        })
    }

    /// Whether the end is the base edge's own: the same parameter at a vertex at the same point.
    fn own(self, end: EdgeEnd) -> bool {
        match end {
            EdgeEnd::Start => {
                self.over.min() == self.whole.min()
                    && self.now.start().point() == self.was.start().point()
            }
            EdgeEnd::End => {
                self.over.max() == self.whole.max()
                    && self.now.end().point() == self.was.end().point()
            }
        }
    }

    /// Whether what the end shows now is no fault of the step's: the base's own end, or
    /// [`beside`](Self::beside) its vertex. An end that only the edge's record bridges is a fault itself,
    /// also under a wide edge's finding, and is the base's own that was so bridged there.
    fn end_held(self, end: EdgeEnd, base: &Brep, zone: f64) -> bool {
        if end_loose(self.now, end, zone) {
            return self.own(end) && end_loose(self.was, end, zone);
        }
        self.own(end) || self.beside(end, base, zone)
    }

    /// Whether an end the step made stands beside its vertex, square to the curve: where the curve is off
    /// its faces, the corner the step made on them is off it by as much, which is the old fault, and by no
    /// more than the base's record says. A gap along the curve past the zone is a cut in the wrong place, and
    /// the step's. The vertex's own record counts where the base had that vertex, and as far as it had it.
    fn beside(self, end: EdgeEnd, base: &Brep, zone: f64) -> bool {
        let EdgeShape::Curve { curve, .. } = self.now.shape() else {
            return false;
        };
        let (v, t, side) = match end {
            EdgeEnd::Start => (self.now.start(), self.over.min(), Approach::Above),
            EdgeEnd::End => (self.now.end(), self.over.max(), Approach::Below),
        };
        let p = v.point();
        let had = base
            .vertex(v.id())
            .filter(|w| w.point() == p)
            .map_or(0.0, |w| mm(w.accuracy()).min(mm(v.accuracy())));
        let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
        let near = zone + had + gamma(64) * size;
        let jet = curve.jet::<1>(t, side);
        let [along] = jet.d;
        let off = p - jet.point;
        if off.length() <= near {
            return true;
        }
        // The derivative has any length, as the parameter has any scale: its square may leave the numbers.
        along
            .length_and_unit()
            .is_some_and(|(_, way)| off.dot(way.as_vec()).abs() <= near)
            && off.length() <= near + mm(self.was.accuracy())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

    use std::sync::Arc;

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, UseGeom};
    use scx_curve::Curve;
    use scx_num::cert::Basis;
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made::{block, edge_over};

    use super::*;

    /// A block with a wide record on one edge, whose line is written with `poles` points.
    fn wide(poles: usize) -> (Brep, EdgeId) {
        let doc = Document::default();
        let size = [40.0, 30.0, 20.0].map(Length::from_mm);
        let body = block(&Frame::WORLD, size, &doc).unwrap().body;
        let edge = body.edges().last().unwrap();
        let (id, over) = (edge.id(), stretch(edge).unwrap());
        let (p, q) = (edge.start().point(), edge.end().point());
        let at = |i: usize| i as f64 / (poles - 1) as f64;
        let points = (0..poles)
            .map(|i| {
                let x = p + (q - p) * at(i);
                [x.x, x.y, x.z]
            })
            .collect();
        let mut knots = vec![over.min()];
        knots.extend((0..poles).map(|i| over.min() + (over.max() - over.min()) * at(i)));
        knots.push(over.max());
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let mut d = body.edit();
        let e = d.edge_mut(id).unwrap();
        let interval = line.domain();
        let curve = Curve::Nurbs(Arc::new(line));
        e.shape = EdgeShape::Curve { curve, interval };
        let acc = Accuracy::new(Length::from_mm(0.015)).unwrap();
        let basis = Basis::Stated;
        e.accuracy = Some(Arc::new(Recorded { acc, basis }));
        (d.finish(&doc).unwrap().0, id)
    }

    /// The parts of the one finding under a grant, and the work.
    fn parted(poles: usize, units: u64) -> ([usize; 2], u64) {
        let ((now, id), (was, _)) = (wide(poles), wide(poles));
        let list = vec![wide_edge(now.edge(id).unwrap(), now.resolution()).unwrap()];
        let doc = Document::default();
        let (mut plain, mut budget) = (PlainCx::new(), Budget::new(units));
        let (own, old) = part(&now, &was, list, &mut budget, &mut plain.cx(&doc)).unwrap();
        ([own.len(), old.len()], budget.used())
    }

    /// Two copies of one curve are compared for what they store, and a grant one unit short of all of it
    /// leaves the finding the step's, within the grant.
    #[test]
    fn a_short_grant_excuses_nothing() {
        let mut full = Vec::new();
        for poles in [2, 4096] {
            let (parts, work) = parted(poles, u64::MAX);
            assert_eq!(parts, [0, 1]);
            for units in [0, 1, work / 2, work - 1] {
                let (parts, used) = parted(poles, units);
                assert_eq!(parts, [1, 0], "{units} of {work}");
                assert!(used <= units);
            }
            assert_eq!(parted(poles, work), ([0, 1], work));
            full.push(work);
        }
        // three coordinates and a knot a pole, of either copy, eight numbers a unit
        assert!((4000..8200).contains(&(full[1] - full[0])), "{full:?}");
    }

    #[test]
    fn a_stop_ends_the_questions() {
        let ((now, id), (was, _)) = (wide(8), wide(8));
        let list = vec![wide_edge(now.edge(id).unwrap(), now.resolution()).unwrap()];
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        cx.stop.set();
        let answer = part(&now, &was, list, &mut Budget::unlimited(), &mut cx);
        assert_eq!(answer.unwrap_err(), CheckError::Cancelled);
    }

    /// Whether an end stands beside its corner does not hang on the scale of the edge's parameter, though the square of
    /// the derivative overflows below 1e-153 and underflows above 1e162: a cut 0.0004 short along the curve is the
    /// step's, a corner 0.001 to its side is not.
    #[test]
    fn the_scale_of_the_parameter_decides_nothing() {
        let (body, id) = wide(2);
        let edge = body.edge(id).unwrap();
        let (p, q) = (edge.start().point(), edge.end().point());
        let way = (q - p).normalized().unwrap();
        let aside = way.as_vec().any_perp().as_vec();
        // the edge's end drawn back by `short`, its corner moved by `by`
        let beside = |was: &Brep, short: f64, by: Vec3| {
            let mut d = was.clone().edit();
            let corner = d.vertex_mut(edge.end().id()).unwrap();
            corner.point = q + by;
            // for the corner's other edges, which stay; the base's corner has no such record
            let acc = Accuracy::new(Length::from_mm(0.002)).unwrap();
            let basis = Basis::Measured;
            corner.accuracy = Some(Arc::new(Recorded { acc, basis }));
            let cut = |x: &mut Extent1d| {
                let end = x.max() * (1.0 - short / p.distance(q));
                *x = Extent1d::new(x.min(), end).unwrap();
            };
            if let EdgeShape::Curve { interval, .. } = &mut d.edge_mut(id).unwrap().shape {
                cut(interval);
            }
            for f in was.faces().map(Face::id) {
                let loops = d.face_mut(f).unwrap().loops.iter_mut();
                for u in loops.flat_map(|l| &mut l.uses).filter(|u| u.edge == id) {
                    if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                        cut(interval);
                    }
                }
            }
            let now = d.finish(&Document::default()).unwrap().0;
            let piece = Piece::of(now.edge(id).unwrap(), was.edge(id).unwrap()).unwrap();
            piece.beside(EdgeEnd::End, was, now.resolution().zone().mm())
        };
        for s in [1.0, 1e-300, 1e-150, 1e-156, 1e-160, 1e150, 1e165, 1e300] {
            let was = edge_over(&body, id, s, false).unwrap();
            assert!(!beside(&was, 4e-4, Vec3::ZERO), "{s:e}");
            assert!(beside(&was, 0.0, aside * 0.001), "{s:e}");
        }
        // a derivative of 0 at the end has no direction, and one past the numbers is in no body
        let rests = edge_over(&body, id, 1.0, true).unwrap();
        assert!(!beside(&rests, 0.0, way.as_vec() * 4e-4));
        assert!(!beside(&rests, 0.0, aside * 0.001));
        assert!(edge_over(&body, id, 1e-307, false).is_none());
    }
}
