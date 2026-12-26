// Written for solidcorex. Apache-2.0.
//! The edge a link is traced along: one edge of the body, or the two a seam parted (rows
//! `PF7118`, `PF7209`).
//!
//! A joined pair is no [`EdgeId`] and gives none for itself: a reader asks for the edge at a
//! station, at an end or at a vertex, and gets the one there. A reader that knows one edge only
//! takes it by [`LinkEdge::single`], which refuses a pair with [`TraceError::SeveralEdges`]:
//! read as its first edge alone, a pair would be trimmed short, not refused.
//!
//! [`crate::Chain::over_the_edge`] is the one maker of a pair.

use core::f64::consts::TAU;

use scx_brep::{Brep, EdgeId, FaceId, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;

use crate::TraceError;
use crate::chain::{Reading, curve_of};
use crate::pieces::EdgePieces;

/// One edge of a [`JoinedEdge`], and where it lies on the pair's interval.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    edge: EdgeId,
    /// The edge's own interval.
    own: [f64; 2],
    /// What the pair's parameter is ahead of the edge's own: whole turns of the curve.
    lift: f64,
}

/// Two edges a seam parted, on one curve: an open stretch, in the curve's own direction
/// whichever way a chain runs along it. Its parameter is the first edge's, run on over the
/// second.
#[derive(Debug, Clone, Copy)]
pub(crate) struct JoinedEdge<'a> {
    parts: [Stretch; 2],
    curve: &'a Curve,
    /// The outer vertices, at the start and the end of the stretch.
    ends: [VertexId; 2],
}

/// Why two edges are not joined in one link.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Parted {
    /// Not two open edges running on across a seam's vertex.
    NoSeam,
    /// On two curve records.
    TwoCurves,
    /// The second does not start at the parameter the first ends at.
    Apart,
    /// The curve stands at two places there.
    Broken,
    /// The parameter does not advance over one of them.
    Still,
    /// Together a whole turn of the curve, or more.
    WholeTurn,
    /// Not between the same faces, each on the same side and in the same order.
    Fins,
}

/// How far interval `two` of `curve` is lifted, in whole turns, to run on from interval `one`;
/// or why the two are not one stretch of it.
fn lift_onto(curve: &Curve, one: [f64; 2], two: [f64; 2]) -> Result<f64, Parted> {
    let turn = matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)).then_some(TAU);
    let lift = turn.map_or(0.0, |p| ((one[1] - two[0]) / p).round() * p);
    // read after the lift: far out, a short edge's whole interval can round away
    let advances = one[0] < one[1] && two[0] < two[1] && one[1] < two[1] + lift;
    if !advances {
        return Err(Parted::Still);
    }
    // an angle is read within rounding of two turns, as a turn is taken off it. A curve with no
    // turn starts the second at the first's own end: over any gap, however short, a spline can
    // leave and come back to the same point
    let room = turn.map_or(0.0, |p| 16.0 * f64::EPSILON * p);
    let meet = (two[0] + lift - one[1]).abs() <= room;
    if !meet {
        return Err(Parted::Apart);
    }
    // and in space: on a large circle the same rounding is a gap
    let (p, q) = (curve.point(one[1]), curve.point(two[0]));
    let size = [p, q, curve.point(one[0]), curve.point(two[1])]
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    let whole = (q - p).length() <= scx_num::tol::rounding_of_copies(size).mm();
    if !whole {
        return Err(Parted::Broken);
    }
    if turn.is_some_and(|p| two[1] + lift - one[0] >= p - room) {
        return Err(Parted::WholeTurn);
    }
    Ok(lift)
}

impl<'a> JoinedEdge<'a> {
    /// `a` and `b` as one edge, in either order; or why they are not one. Read from the body
    /// alone, before anything is traced.
    ///
    /// # Errors
    ///
    /// Those of [`curve_of`] and of [`crate::chain::across_seam_vertex`].
    pub(crate) fn of(
        body: &'a Brep,
        a: EdgeId,
        b: EdgeId,
    ) -> Result<Result<Self, Parted>, TraceError> {
        let get = |e| body.edge(e).ok_or(TraceError::NoEdge { edge: e });
        let (ea, eb) = (get(a)?, get(b)?);
        // an edge runs along its curve, so one's end is the other's start
        let on = ea.end().id() == eb.start().id();
        let back = eb.end().id() == ea.start().id();
        let ([first, second], joint) = match (on, back) {
            (true, false) => ([ea, eb], ea.end().id()),
            (false, true) => ([eb, ea], eb.end().id()),
            _ => return Ok(Err(Parted::NoSeam)),
        };
        if crate::chain::across_seam_vertex(body, first.id(), joint)? != Some(second.id()) {
            return Ok(Err(Parted::NoSeam));
        }
        let sides = |e: scx_brep::Edge<'_>| -> Vec<(FaceId, Sense)> {
            e.fins().map(|f| (f.face, f.sense)).collect()
        };
        if sides(first) != sides(second) {
            return Ok(Err(Parted::Fins));
        }
        let (curve, one) = curve_of(body, first.id())?;
        let (other, two) = curve_of(body, second.id())?;
        if curve != other {
            return Ok(Err(Parted::TwoCurves));
        }
        let lift = match lift_onto(curve, one, two) {
            Ok(lift) => lift,
            Err(why) => return Ok(Err(why)),
        };
        let part = |edge, own, lift| Stretch { edge, own, lift };
        Ok(Ok(Self {
            parts: [part(first.id(), one, 0.0), part(second.id(), two, lift)],
            curve,
            ends: [first.start().id(), second.end().id()],
        }))
    }

    /// The pair's interval.
    fn over(&self) -> [f64; 2] {
        let [a, b] = self.parts;
        [a.own[0], b.own[1] + b.lift]
    }

    /// The edge at station `t` and `t` on it. The seam's vertex is the first edge's; a station
    /// past an end is the end edge's, run on.
    fn at(&self, t: f64) -> (EdgeId, f64) {
        let [a, b] = self.parts;
        if t <= a.own[1] {
            (a.edge, t)
        } else if t.total_cmp(&(b.own[1] + b.lift)).is_eq() {
            // the end itself, not a rounding beside it
            (b.edge, b.own[1])
        } else {
            // past the joint by less than a turn's rounding is at it
            (b.edge, (t - b.lift).max(b.own[0]))
        }
    }
}

/// What a link is traced along. No [`EdgeId`] stands for a pair: see the module's docs.
#[derive(Debug, Clone, Copy)]
pub(crate) enum LinkEdge<'a> {
    /// One edge of the body.
    One(EdgeId),
    /// Two edges a seam parted.
    Joined(JoinedEdge<'a>),
}

impl From<EdgeId> for LinkEdge<'_> {
    fn from(e: EdgeId) -> Self {
        Self::One(e)
    }
}

impl From<LinkEdge<'_>> for EdgePieces {
    fn from(e: LinkEdge<'_>) -> Self {
        match e {
            LinkEdge::One(e) => e.into(),
            LinkEdge::Joined(j) => Self::pair(j.parts.map(|p| p.edge)),
        }
    }
}

impl<'a> LinkEdge<'a> {
    /// The edge or the pair that `pieces` name.
    ///
    /// # Errors
    ///
    /// Those of [`JoinedEdge::of`]; [`TraceError::SeveralEdges`] for pieces that are no such
    /// pair.
    pub(crate) fn of(body: &'a Brep, pieces: &EdgePieces) -> Result<Self, TraceError> {
        let mut all = pieces.iter();
        let several = TraceError::SeveralEdges {
            edge: pieces.lead(),
        };
        match (all.next(), all.next(), all.next()) {
            (Some(e), None, _) => Ok(Self::One(e)),
            (Some(a), Some(b), None) => match JoinedEdge::of(body, a, b)? {
                Ok(j) => Ok(Self::Joined(j)),
                Err(_) => Err(several),
            },
            _ => Err(several),
        }
    }

    /// What a refusal or a record calls the link. Nothing is read from it.
    pub(crate) const fn named(&self) -> EdgeId {
        match self {
            Self::One(e) => *e,
            Self::Joined(j) => {
                let [first, _] = j.parts;
                first.edge
            }
        }
    }

    /// The edge, for a reader of one edge only.
    ///
    /// # Errors
    ///
    /// [`TraceError::SeveralEdges`] for a pair. Never to be read as "no": it is passed on.
    pub(crate) const fn single(&self) -> Result<EdgeId, TraceError> {
        match self {
            Self::One(e) => Ok(*e),
            Self::Joined(_) => Err(TraceError::SeveralEdges { edge: self.named() }),
        }
    }

    /// Its edges, first and last: one edge twice.
    pub(crate) const fn edges(&self) -> [EdgeId; 2] {
        [self.at_end(0), self.at_end(1)]
    }

    /// Whether `edge` is it, or one of the pair.
    pub(crate) fn covers(&self, edge: EdgeId) -> bool {
        match self {
            Self::One(e) => *e == edge,
            Self::Joined(j) => j.parts.iter().any(|p| p.edge == edge),
        }
    }

    /// The curve and the interval on it: [`curve_of`] for one edge.
    ///
    /// # Errors
    ///
    /// Those of [`curve_of`].
    pub(crate) fn curve(&self, body: &'a Brep) -> Result<(&'a Curve, [f64; 2]), TraceError> {
        match self {
            Self::One(e) => curve_of(body, *e),
            Self::Joined(j) => Ok((j.curve, j.over())),
        }
    }

    /// The vertices at the start and the end; a pair's seam vertex is neither.
    ///
    /// # Errors
    ///
    /// [`TraceError::NoEdge`].
    pub(crate) fn ends(&self, body: &Brep) -> Result<[VertexId; 2], TraceError> {
        match self {
            Self::One(e) => Ok(body.edge(*e).ok_or(TraceError::NoEdge { edge: *e })?.ends()),
            Self::Joined(j) => Ok(j.ends),
        }
    }

    /// [`LinkEdge::ends`] in the body; `None` where it does not hold them.
    pub(crate) fn vertices<'b>(&self, body: &'b Brep) -> Option<[Vertex<'b>; 2]> {
        let [a, b] = self.ends(body).ok()?;
        Some([body.vertex(a)?, body.vertex(b)?])
    }

    /// The faces it lies between, one per fin: a pair's are the same on both its edges
    /// ([`Parted::Fins`]). None for an edge the body does not hold.
    pub(crate) fn faces(&self, body: &Brep) -> Vec<FaceId> {
        body.edge(self.at_end(0))
            .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
    }

    /// Whether it closes on itself. A pair is open ([`Parted::WholeTurn`]).
    ///
    /// # Errors
    ///
    /// Those of [`LinkEdge::ends`].
    pub(crate) fn is_closed(&self, body: &Brep) -> Result<bool, TraceError> {
        let [a, b] = self.ends(body)?;
        Ok(a == b)
    }

    /// The edge at the start (`end` 0) or the end.
    pub(crate) const fn at_end(&self, end: usize) -> EdgeId {
        match self {
            Self::One(e) => *e,
            Self::Joined(j) => {
                let [first, last] = j.parts;
                if end == 0 { first.edge } else { last.edge }
            }
        }
    }

    /// The edge that ends at `v`, one of [`LinkEdge::ends`]; `None` for another vertex.
    pub(crate) fn at_vertex(&self, body: &Brep, v: VertexId) -> Option<EdgeId> {
        let end = self.ends(body).ok()?.iter().position(|&x| x == v)?;
        Some(self.at_end(end))
    }

    /// The edge at station `t` of [`LinkEdge::curve`]'s interval, and `t` on that edge.
    pub(crate) fn at(&self, t: f64) -> (EdgeId, f64) {
        match self {
            Self::One(e) => (*e, t),
            Self::Joined(j) => j.at(t),
        }
    }

    /// The edge at the middle of [`LinkEdge::curve`]'s interval, and the parameter on it: where
    /// a link is measured ([`crate::chain::measure_chain`]).
    ///
    /// # Errors
    ///
    /// Those of [`LinkEdge::curve`].
    pub(crate) fn middle(&self, body: &'a Brep) -> Result<(EdgeId, f64), TraceError> {
        let (_, [a, b]) = self.curve(body)?;
        Ok(self.at(0.5 * (a + b)))
    }

    /// [`crate::chain::read`] at station `t`: a pair's on the edge there, so its feet are on
    /// that edge's side of the seam.
    ///
    /// # Errors
    ///
    /// Those of [`crate::chain::read`].
    pub(crate) fn read(
        &self,
        body: &Brep,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, TraceError> {
        let (e, t) = self.at(t);
        crate::chain::read(body, e, t, budget, stop)
    }

    /// How far the curve may stand from where the edge is ([`crate::chain::accuracy`]): the
    /// wider of a pair's two.
    pub(crate) fn accuracy(&self, body: &Brep) -> Option<f64> {
        let of = |e| Some(crate::chain::accuracy(body, body.edge(e)?));
        match self {
            Self::One(e) => of(*e),
            Self::Joined(j) => {
                let [a, b] = j.parts;
                Some(of(a.edge)?.max(of(b.edge)?))
            }
        }
    }
}

#[cfg(test)]
pub(crate) mod tests;
