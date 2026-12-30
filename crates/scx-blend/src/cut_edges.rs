// Written for solidcorex. Apache-2.0.
//! The edges a blend cuts in two without being asked to (row `PF6853`, ruling D109): a chamfer
//! or round that breaks out through an edge nobody picked is built as asked, and takes a stretch
//! out of that edge. The result is told of each such stretch by one
//! [`WarningKind::BlendCutEdge`], with the two points the edge stops at.
//!
//! **What is said.** One warning for each stretch taken away that parts what is left of an edge
//! into pieces that were connected before (t2 1222sL). The edge is the edge of the part, its
//! *run*: the edges of the body as given that continue each other through a seam's vertex or a
//! bare one, between the same two faces ([`seam_continuation`]), so how it was written says
//! nothing. One bite out of a closed run, a hole's rim that a round runs over, leaves one
//! connected arc and is not named; two bites leave two and both are. An edge taken away whole,
//! or shortened to one of its ends (as every edge a round ends on is), is not parted. Nor is a
//! picked edge named, nor a seam (one face on both sides: no edge of the part).
//!
//! **How it is read.** From the two bodies' geometry, never from the lists of what changed: a
//! blend may be several passes, on copies with splits merged and features taken out and put back,
//! and a split on its own does not say a stretch is missing (its pieces may meet). Each edge of
//! the body as given that is not in the result as it was is laid against each edge of the result
//! that was not in the body: one that lies on it covers the parameters between its ends, or its
//! ends' and the edge's own where it runs on past them (two edges merged). The covers
//! are laid along the run, an edge that stands covering itself; what is left between two is a
//! stretch taken away, and a closed run is read round, so no vertex in it bounds anything. Whatever is missing was taken by this
//! blend, for the bodies are its input and its result.
//!
//! A stretch no longer than the reach of the vertices at its ends (their accuracies and the
//! resolution) is no stretch, and pieces that adjoin are one stretch before that is asked: two pieces that meet at a vertex or within it leave no gap. Nor is
//! one no deeper than that. A blend that only touches the edge can pass it by the last digits of
//! its size, and a graze `h` deep under a radius `r` is `2 sqrt(2 r h)` long: at `10 pi / 3` on
//! the case of `PF6216`, 5e-4 long and about 2e-9 deep. A stretch is let go as such a touch only
//! where that is proved over all of it, in one of two shapes: the part goes on beside it, and
//! edges of the result lead across from the one end to the other within that reach
//! (`Run::is_edged`); or the cut takes the whole wedge whose tip the edge is, by one patch, rolled
//! once along one edge, that made it at both ends, was rolled past all of the stretch before it was
//! trimmed, and passes the tip by no more than the reach all along, with no other cut near
//! (`Run::is_tip_cut`: the case of `PF6216`). A surface that merely passes near the stretch,
//! run on past its face, shows nothing.
//!
//! What stands is proved over the whole stretch too: a new edge that meets the edge at its ends
//! and three points between may bow off it elsewhere, so the points only choose what to ask.
//! Where nothing is proved either way the stretch is told of. All of this decides only whether
//! to warn, never the body.
//!
//! The read is charged to the operation's budget. Where that ends in it, the finished blend is given
//! all the same, with [`WarningKind::BlendCutsUnread`]: not known, never nothing cut.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Aim, BlendSurface, Bracket, Definition, GapError, Short, Surface, SurfaceError,
    curve_curve_gap, pcurve_edge_gap,
};

use crate::BlendAsk;
use crate::chain::seam_continuation;
use crate::insert::{Blended, InsertError, MadeFace};

/// `made`, the blend of `asks` on `body`, told of each stretch it took out of an edge no ask
/// picks (the module docs). The work is charged to what `spent`, the blend's own, left of the
/// operation's budget, and is in the report. The blend is made: a budget that ends in the read
/// takes nothing from it, and is told of ([`WarningKind::BlendCutsUnread`]).
///
/// # Errors
///
/// [`InsertError::Stopped`].
// perf: each edge of both bodies looked up in the other by id; curves are read only for the
// edges the blend changed, against the edges it made
// perf: 0.03% to 2.0% of a blend that cuts no edge (the most on a bare block's one edge, 62k
// instructions of 3.17M), 1.7% of a small rim chamfer that cuts one (19.56M to 19.89M)
pub(crate) fn noted(
    body: &Brep,
    asks: &[BlendAsk],
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let bodies = Bodies {
        body,
        out: &made.done.body,
        made: &made.made,
    };
    let found = cuts(bodies, asks, &mut budget, cx.stop);
    // the charge a budget ends at is recorded, and was not granted
    let work = (budget.used().min(budget.limit())).saturating_sub(spent);
    cx.scratch.note_charged(work);
    let found = found.map_err(|_| InsertError::Stopped)?;
    let report = &mut made.done.report;
    report.work += work;
    if !found.is_empty() {
        report.warnings.extend(found);
        report.warnings.sort();
        report.warnings.dedup();
    }
    Ok(made)
}

/// What the read is of.
#[derive(Clone, Copy)]
struct Bodies<'a> {
    /// The body as given.
    body: &'a Brep,
    /// The result.
    out: &'a Brep,
    /// The blend's own record of the faces it made.
    made: &'a [MadeFace],
}

/// The warnings, in the order of `body`'s edges and along each run; where `budget` ends first,
/// those found, and that the rest was not read.
fn cuts(
    bodies: Bodies<'_>,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Warning>, CurveError> {
    let Bodies { body, out, .. } = bodies;
    let picked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let lost: Vec<EdgeId> = body
        .edges()
        .filter(|&e| !stands(e, out) && !is_seam(e))
        .map(Edge::id)
        .filter(|&e| !picked(e))
        .collect();
    if lost.is_empty() {
        return Ok(Vec::new());
    }
    let left: Vec<Piece<'_>> = out
        .edges()
        .filter(|&e| !stands(e, body))
        .filter_map(|e| Piece::of(out, e))
        .collect();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut warnings = Vec::new();
    for e in lost {
        if seen.contains(&e) {
            continue;
        }
        let run = Run::through(body, e, &picked);
        seen.extend(run.links.iter().map(|l| l.on.edge.id()));
        match run.cuts(bodies, &left, budget, stop) {
            Ok(found) => warnings.extend(found),
            Err(CurveError::Exhausted(_)) => {
                warnings.push(Warning {
                    entity: Entity::Edge(e),
                    kind: WarningKind::BlendCutsUnread,
                });
                break;
            }
            Err(x) => return Err(x),
        }
    }
    Ok(warnings)
}

/// Whether `other` holds edge `e` as it is: its id, between the same vertices over the same
/// interval. One that lost a stretch, or an end, does not.
fn stands(e: Edge<'_>, other: &Brep) -> bool {
    other.edge(e.id()).is_some_and(|x| {
        x.ends() == e.ends()
            && match (x.shape(), e.shape()) {
                (EdgeShape::Curve { interval: a, .. }, EdgeShape::Curve { interval: b, .. }) => {
                    a == b
                }
                (EdgeShape::Collapsed, EdgeShape::Collapsed) => true,
                _ => false,
            }
    })
}

/// Whether one face alone lies along `e`, on both its sides.
fn is_seam(e: Edge<'_>) -> bool {
    let mut faces = e.fins().map(|f| f.face);
    let first: Option<FaceId> = faces.next();
    faces.len() > 0 && faces.all(|f| Some(f) == first)
}

/// Whether all of `a` over `over` lies within `reach` of `b` over `b_over`: a proof over the whole
/// stretch, never a sample; `None` where neither that nor the contrary is proved.
fn all_near(
    (a, over): (&Curve, &Extent1d),
    (b, b_over): (&Curve, &Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, CurveError> {
    // perf: what still stands is most often a copy of the edge over the same stretch, which the
    // bound shows in a few hull reads; the gap is searched only for what it does not
    if a.coincident_within(over, b, b_over, reach).is_some() {
        return Ok(Some(true));
    }
    decided(
        curve_curve_gap(a, over, b, b_over, Aim::near(reach), budget, stop),
        reach,
    )
}

/// Whether `gap` is proved within `reach` (`Some(true)`) or past it (`Some(false)`).
fn decided(gap: Result<Bracket, GapError>, reach: f64) -> Result<Option<bool>, CurveError> {
    match gap {
        Ok(gap) => Ok(gap.exceeds(reach).map(|far| !far)),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(CurveError::Exhausted(x)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CurveError::Stopped),
        Err(_) => Ok(None),
    }
}

/// `1` where `f`'s front is the open side, out of the part, `-1` where its back is; `None` with
/// the part on both sides or neither.
fn open_side(f: Face<'_>) -> Option<f64> {
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
    (front != back).then_some(if front { -1.0 } else { 1.0 })
}

/// Whether two faces are parts of one patch: one blend's net placed one way, however
/// far each face's part of its section runs ([`BlendSurface::across`], which the
/// two parts a blend's face is cut into may have a rounding apart).
fn is_one_patch(a: &Surface, b: &Surface) -> bool {
    let (Some(x), Some(y)) = (blend_of(a), blend_of(b)) else {
        return false;
    };
    x.base() == y.base() && x.place() == y.place() && x.flip() == y.flip()
}

fn blend_of(s: &Surface) -> Option<&BlendSurface> {
    match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => Some(b),
            _ => None,
        },
        _ => None,
    }
}

/// Whether all of `uv` is on the patch `surface` is part of as the blend rolled it, before any face
/// trimmed it: within the net's run along its spine and between the feet of its section. A net
/// ends there, where a plane or a cylinder never does; past a foot
/// ([`BlendSurface::across`]) it is only carried on.
fn is_in_footprint(surface: &Surface, uv: Extent2d) -> bool {
    let Some(blend) = blend_of(surface) else {
        return false;
    };
    let UvDomain {
        u: ParamDomain::Bounded(u),
        v: ParamDomain::Bounded(v),
    } = surface.domain()
    else {
        return false;
    };
    let within = |x: Extent1d, of: Extent1d| of.min() <= x.min() && x.max() <= of.max();
    let section = uv.y_interval();
    let section = if blend.flip()[1] {
        section.negated()
    } else {
        section
    };
    within(uv.x_interval(), u)
        && within(uv.y_interval(), v)
        && 0.0 <= section.min()
        && section.max() <= 1.0
}

/// Whether no face of the result but those of `patch` may have cut `on`, an edge of the body as
/// given, over `over`: each other face near it, by the boxes, is one of the body's own, or lies on
/// the surface of one of the edge's own two faces. A face that is neither is taken for another cut.
fn is_cut_by_one(
    patch: &Surface,
    on: &Piece<'_>,
    over: &Extent1d,
    reach: f64,
    Bodies { body, out, .. }: Bodies<'_>,
) -> bool {
    let p = on.curve.enclose_over(over.min(), over.max());
    let near = Extent3d::from_corners(
        Point3::new(p.x.lo, p.y.lo, p.z.lo),
        Point3::new(p.x.hi, p.y.hi, p.z.hi),
    );
    let Some(near) = near else {
        return false;
    };
    let sides: Vec<&Surface> = (on.edge.fins())
        .filter_map(|f| body.face(f.face))
        .map(Face::surface)
        .collect();
    out.faces().all(|f| {
        f.bounding_box()
            .is_some_and(|b| b.min_distance(&near) > reach)
            || is_one_patch(f.surface(), patch)
            || body
                .face(f.id())
                .is_some_and(|x| x.surface() == f.surface())
            || sides.contains(&f.surface())
    })
}

/// The line in uv from the foot `p` at the start of `over` to `q` at its end, and a box that holds
/// all of that line over `over`. The line's origin and slope are rounded, so at the ends it may stand
/// off the feet (by 1.4e-9 where `over` is 3 long at 1e9), and past them: the box is of the line
/// itself, enclosed outward at both ends, between which it is straight.
fn path_between([p, q]: [Point2; 2], over: &Extent1d) -> Option<(Line2, Extent2d)> {
    let speed = (q - p) * (1.0 / over.length());
    let path = Line2::new(p - speed * over.min(), speed).ok()?;
    let [a, b] = [over.min(), over.max()].map(|t| path.point_over(Ivl::from(t)));
    let (u, v) = (a.x.hull(b.x), a.y.hull(b.y));
    Some((path, Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?))
}

/// A uv box that holds a path on `surface`, and the direction of its natural normal enclosed over
/// that box, beside `curve` over `over`: the path is [`path_between`] the feet of the two ends, each
/// point of the curve proved within `reach` of the path's at the same parameter. The gap, the normal
/// and the box are all of that one path. `None` where the gap, or the normal, is not proved.
fn normal_beside(
    surface: &Surface,
    (curve, over): (&Curve, &Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent2d, Vec3<Ivl>)>, CurveError> {
    let mut feet = [Point2::new(0.0, 0.0); 2];
    for (foot, t) in feet.iter_mut().zip([over.min(), over.max()]) {
        *foot = match surface.invert(curve.point(t), None, None, budget, stop) {
            Ok(i) => i.into_foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(CurveError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(CurveError::Stopped),
            Err(_) => return Ok(None),
        };
    }
    let Some((path, uv)) = path_between(feet, over) else {
        return Ok(None);
    };
    let path = Curve2::Line(path);
    let gap = pcurve_edge_gap(surface, &path, curve, over, Aim::near(reach), budget, stop);
    if decided(gap, reach)? != Some(true) {
        return Ok(None);
    }
    Ok(surface.normal_direction_over(uv).map(|n| (uv, n)))
}

/// An edge's curve over its interval, with what a point may stand off it and still be on it.
struct Piece<'a> {
    edge: Edge<'a>,
    curve: &'a Curve,
    over: Extent1d,
    /// Its ends as its vertices have them, start then end.
    ends: [Point3; 2],
    /// How far each end's vertex reaches: its accuracy, no less than the resolution.
    reach: [f64; 2],
    /// The edge's own accuracy.
    off: f64,
    holds: Option<Extent3d>,
}

/// A place on an edge: its parameter, the point standing there and that point's reach.
#[derive(Clone, Copy)]
struct Mark {
    at: f64,
    point: Point3,
    reach: f64,
    vertex: VertexId,
}

/// A stretch of an edge that still stands, along the edge, by the result's edge `piece`. On a
/// closed edge `to` may run on past the interval's end.
#[derive(Clone, Copy)]
struct Cover {
    from: Mark,
    to: Mark,
    piece: EdgeId,
    /// Whether the piece alone is proved longer than its vertices reach; one that is not counts
    /// with what it adjoins ([`Run::standing`]).
    long: bool,
}

impl<'a> Piece<'a> {
    fn of(body: &'a Brep, edge: Edge<'a>) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let zone = body.resolution().zone().mm();
        let ends = [edge.start(), edge.end()];
        Some(Self {
            edge,
            curve,
            over: *interval,
            ends: ends.map(scx_brep::Vertex::point),
            reach: ends.map(|v| v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone))),
            off: edge.accuracy().map_or(0.0, |r| r.acc.length().mm()),
            holds: edge.bounding_box(),
        })
    }

    fn is_closed(&self) -> bool {
        self.edge.ends()[0] == self.edge.ends()[1]
    }

    /// Whether `p`, reaching `reach`, may be on the edge by its box alone.
    fn may_hold(&self, p: Point3, reach: f64) -> bool {
        self.holds
            .is_none_or(|b| b.contains_point(p, reach + self.off))
    }

    /// Whether [`Piece::covered_by`] may find `piece` along this edge, by the boxes alone: both its
    /// ends in this edge's box, or an end of this edge in its.
    fn may_share(&self, piece: &Piece<'_>) -> bool {
        let holds = |of: &Piece<'_>, x: &Piece<'_>| {
            let [a, b] = [0, 1].map(|k| {
                (x.ends.get(k).zip(x.reach.get(k))).is_some_and(|(&p, r)| of.may_hold(p, r + x.off))
            });
            [a, b]
        };
        holds(self, piece) == [true, true] || holds(piece, self).contains(&true)
    }

    /// Where `p`, reaching `reach`, lies on the edge: `None` off it.
    fn mark(
        &self,
        (p, vertex): (Point3, VertexId),
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Mark>, CurveError> {
        if !self.may_hold(p, reach) {
            return Ok(None);
        }
        let foot = match self.curve.invert_within(p, Some(&self.over), budget, stop) {
            Ok(i) => self.curve.foot_within(&self.over, p, i),
            Err(e @ (CurveError::Exhausted(_) | CurveError::Stopped)) => return Err(e),
            // a curve no foot is found on (a weight that is not positive) shows no stretch
            Err(_) => return Ok(None),
        };
        Ok((foot.distance <= reach + self.off).then_some(Mark {
            at: foot.at,
            point: p,
            reach,
            vertex,
        }))
    }

    /// The stretch of this edge that `piece`, an edge of the result, may run along, by its ends
    /// and three points between; `None` where one is off it, or where it is no longer than its
    /// vertices reach and runs across the edge rather than along it.
    fn covered_by(
        &self,
        piece: &Piece<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Cover>, CurveError> {
        let mut marks: Vec<Mark> = Vec::with_capacity(4);
        let ends = piece.ends.into_iter().zip(piece.edge.ends());
        for (end, r) in ends.zip(piece.reach) {
            marks.extend(self.mark(end, r + piece.off, budget, stop)?);
        }
        let whole = marks.len() == 2;
        // the piece runs on past an end of this edge, two edges merged in one: the stretch
        // stops at that end
        if !whole && !self.is_closed() {
            let ends = [self.over.min(), self.over.max()];
            let ends = ends.into_iter().zip(self.ends).zip(self.edge.ends());
            for (((at, point), vertex), reach) in ends.zip(self.reach) {
                let end = (point, vertex);
                if piece.mark(end, reach + self.off, budget, stop)?.is_some() {
                    marks.push(Mark {
                        at,
                        point,
                        reach,
                        vertex,
                    });
                }
            }
        }
        marks.sort_by(|a, b| a.at.total_cmp(&b.at));
        let (Some(&low), Some(&high)) = (marks.first(), marks.last()) else {
            return Ok(None);
        };
        // three points of it inside are on both too: a rail that crosses the edge twice is not
        // a stretch of it (one that passes is asked over its whole length, `cuts`)
        let reach = low.reach.max(high.reach);
        let (of, over, other) = if whole {
            (piece, piece.over, self)
        } else {
            let Some(over) = Extent1d::new(low.at, high.at) else {
                return Ok(None);
            };
            (self, over, piece)
        };
        let long = of.is_longer(over.min(), over.max(), low.reach + high.reach);
        // all of a piece that short is near the edge whichever way it runs; one that is part of the
        // edge goes farther along it than its ends stand apart in standing off it
        if !long && !piece.is_closed() {
            let along = self.at(high.at) - self.at(low.at);
            let across = (high.point - low.point) - along;
            if along.length() <= across.length() {
                return Ok(None);
            }
        }
        let mut middle = low.at;
        for k in [0.25, 0.75, 0.5] {
            let p = of.curve.point(over.min() + over.length() * k);
            match other.mark((p, low.vertex), reach + of.off, budget, stop)? {
                Some(m) => middle = m.at,
                None => return Ok(None),
            }
        }
        // round a closed edge it runs the way that holds its middle, which may pass the edge's
        // own vertex
        let round = |m: Mark| Mark {
            at: m.at + self.over.length(),
            ..m
        };
        let (from, to) = if piece.is_closed() {
            (low, round(low))
        } else if whole && self.is_closed() && !(low.at..=high.at).contains(&middle) {
            (high, round(low))
        } else {
            (low, high)
        };
        Ok(Some(Cover {
            from,
            to,
            piece: piece.edge.id(),
            long,
        }))
    }

    /// Whether the edge from `a` on to `b` is proved longer than `reach`: its middle or its end
    /// stands farther than that from its start.
    fn is_longer(&self, a: f64, b: f64, reach: f64) -> bool {
        let from = self.at(a);
        [0.5, 1.0]
            .into_iter()
            .any(|k| (self.at(a + (b - a) * k) - from).length() > reach)
    }

    /// The point at `t`, which round a closed edge may be past the interval's end.
    fn at(&self, mut t: f64) -> Point3 {
        while self.is_closed() && t > self.over.max() {
            t -= self.over.length();
        }
        self.curve.point(t)
    }

    /// The whole edge, by its own vertices.
    fn itself(&self) -> Cover {
        let mark = |at: f64, (point, vertex): (Point3, VertexId), reach: f64| Mark {
            at,
            point,
            reach,
            vertex,
        };
        let ([p, q], [u, v], [a, b]) = (self.ends, self.edge.ends(), self.reach);
        Cover {
            from: mark(self.over.min(), (p, u), a),
            to: mark(self.over.max(), (q, v), b),
            piece: self.edge.id(),
            long: true,
        }
    }
}

/// Covers that adjoin, in order along the run.
struct Joined {
    from: Mark,
    /// The farthest any of them goes.
    to: Mark,
    /// Whether one of them alone is a stretch ([`Cover::long`]).
    long: bool,
    covers: Vec<Cover>,
}

impl Joined {
    fn add(&mut self, to: Mark, long: bool) {
        if to.at > self.to.at {
            self.to = to;
        }
        self.long |= long;
    }
}

/// An edge of a run.
struct Link<'a> {
    on: Piece<'a>,
    /// Whether the run goes along it from its start to its end.
    forward: bool,
    /// How far along the run it begins, each edge as long as its parameter interval.
    begins: f64,
}

impl Link<'_> {
    /// `cover`, of this edge, along the run.
    fn along(&self, cover: Cover) -> Cover {
        let place = |m: Mark| Mark {
            at: self.begins
                + if self.forward {
                    m.at - self.on.over.min()
                } else {
                    self.on.over.max() - m.at
                },
            ..m
        };
        let (from, to) = if self.forward {
            (cover.from, cover.to)
        } else {
            (cover.to, cover.from)
        };
        Cover {
            from: place(from),
            to: place(to),
            ..cover
        }
    }
}

/// An edge of the part: edges that continue each other, in order (the module docs).
struct Run<'a> {
    links: Vec<Link<'a>>,
    closed: bool,
    length: f64,
}

impl<'a> Run<'a> {
    /// The run through `e`, ending where nothing continues it, at a picked edge, and where
    /// whether an edge continues it cannot be read.
    fn through(body: &'a Brep, e: EdgeId, picked: &impl Fn(EdgeId) -> bool) -> Self {
        let mut ids = VecDeque::from([(e, true)]);
        let mut closed = body.edge(e).is_some_and(|x| x.ends()[0] == x.ends()[1]);
        for ahead in [true, false] {
            let (mut at, mut forward) = (e, true);
            while !closed {
                let Some([start, end]) = body.edge(at).map(Edge::ends) else {
                    break;
                };
                let v = if forward == ahead { end } else { start };
                let Ok(Some(next)) = seam_continuation(body, at, v) else {
                    break;
                };
                if next == e {
                    closed = true;
                    break;
                }
                let Some(ends) = body.edge(next).map(Edge::ends) else {
                    break;
                };
                if picked(next) || ids.iter().any(|&(x, _)| x == next) {
                    break;
                }
                (at, forward) = (next, (ends[0] == v) == ahead);
                if ahead {
                    ids.push_back((at, forward));
                } else {
                    ids.push_front((at, forward));
                }
            }
        }
        let mut length = 0.0;
        let mut links = Vec::with_capacity(ids.len());
        for (id, forward) in ids {
            let Some(on) = body.edge(id).and_then(|x| Piece::of(body, x)) else {
                continue;
            };
            let begins = length;
            length += on.over.length();
            links.push(Link {
                on,
                forward,
                begins,
            });
        }
        Self {
            links,
            closed,
            length,
        }
    }

    /// The edge at `s` along the run, which round a closed run may be past its end, and the
    /// parameter there.
    fn link_at(&self, mut s: f64) -> Option<(&Link<'a>, f64)> {
        while self.closed && self.length > 0.0 && s > self.length {
            s -= self.length;
        }
        let link = self
            .links
            .iter()
            .rev()
            .find(|l| l.begins <= s)
            .or_else(|| self.links.first())?;
        let on = (s - link.begins).clamp(0.0, link.on.over.length());
        let at = if link.forward {
            link.on.over.min() + on
        } else {
            link.on.over.max() - on
        };
        Some((link, at))
    }

    fn at(&self, s: f64) -> Option<Point3> {
        self.link_at(s).map(|(l, t)| l.on.curve.point(t))
    }

    /// `covers` less those that add up to no stretch: the ones that adjoin (nothing between them that
    /// their vertices do not reach across) are joined first, and only what they cover together is
    /// asked to be longer than the vertices at its two ends reach. So a vertex put in a stretch that
    /// stands, however near its end, takes nothing from it.
    fn standing(&self, mut covers: Vec<Cover>) -> Vec<Cover> {
        covers.sort_by(|a, b| a.from.at.total_cmp(&b.from.at));
        let mut joined: Vec<Joined> = Vec::new();
        for cover in covers {
            match joined.last_mut() {
                Some(last) if !self.is_parted(&last.to, &cover.from) => {
                    last.add(cover.to, cover.long);
                    last.covers.push(cover);
                }
                _ => joined.push(Joined {
                    from: cover.from,
                    to: cover.to,
                    long: cover.long,
                    covers: vec![cover],
                }),
            }
        }
        // round a closed run the last may run on into the first
        if self.closed && joined.len() > 1 {
            let on = |m: Mark| Mark {
                at: m.at + self.length,
                ..m
            };
            let first = joined.remove(0);
            match joined.last_mut() {
                Some(last) if !self.is_parted(&last.to, &on(first.from)) => {
                    last.add(on(first.to), first.long);
                    last.covers.extend(first.covers);
                }
                _ => joined.push(first),
            }
        }
        (joined.into_iter())
            .filter(|j| j.long || self.is_parted(&j.from, &j.to))
            .flat_map(|j| j.covers)
            .collect()
    }

    /// The covers either side of each stretch none of `covers` holds, in order along the run.
    fn gaps(&self, mut covers: Vec<Cover>) -> Vec<[Cover; 2]> {
        covers.sort_by(|a, b| a.from.at.total_cmp(&b.from.at));
        let Some(&first) = covers.first() else {
            return Vec::new();
        };
        let mut gaps = Vec::new();
        let mut last = first;
        // round a closed run the first stretch again, a turn on: what is left between is a gap
        let again = self.closed.then(|| {
            let mut c = first;
            c.from.at += self.length;
            c.to.at += self.length;
            c
        });
        for next in covers.iter().skip(1).copied().chain(again) {
            if self.is_parted(&last.to, &next.from) {
                gaps.push([last, next]);
            }
            if next.to.at > last.to.at {
                last = next;
            }
        }
        gaps
    }

    /// Whether the run from `a` on to `b` is proved longer than the two reach: its middle or its
    /// end stands farther than that from its start.
    fn is_parted(&self, a: &Mark, b: &Mark) -> bool {
        let Some(from) = self.at(a.at) else {
            return false;
        };
        b.at > a.at
            && [0.5, 1.0].into_iter().any(|k| {
                self.at(a.at + (b.at - a.at) * k)
                    .is_some_and(|p| (p - from).length() > a.reach + b.reach)
            })
    }

    /// One warning for each stretch of the run the blend took between two that stand, in order
    /// along it; `left` is the edges of `out` that are not as they were in `body`.
    fn cuts(
        &self,
        bodies: Bodies<'_>,
        left: &[Piece<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Warning>, CurveError> {
        let mut covers = Vec::new();
        for link in &self.links {
            if stands(link.on.edge, bodies.out) {
                covers.push(link.along(link.on.itself()));
                continue;
            }
            let along: Vec<&Piece<'_>> = left.iter().filter(|p| link.on.may_share(p)).collect();
            // perf: an open edge that is its own run is parted only between two pieces, so one
            // only shortened, as every one a blend ends on is, reads no curve
            if self.links.len() == 1 && !self.closed && along.len() < 2 {
                continue;
            }
            for piece in along {
                let Some(cover) = link.on.covered_by(piece, budget, stop)? else {
                    continue;
                };
                let cover = link.along(cover);
                let reach = cover.from.reach.max(cover.to.reach) + link.on.off + piece.off;
                match self.is_all_near([cover.from.at, cover.to.at], piece, reach, budget, stop)? {
                    Some(true) => covers.push(cover),
                    // not shown to run along the edge: it stands where the piece meets it, and
                    // what is between is told of
                    None => covers.extend([cover.from, cover.to].map(|m| Cover {
                        from: m,
                        to: m,
                        ..cover
                    })),
                    Some(false) => {}
                }
            }
        }
        let mut gaps = Vec::new();
        for gap in self.gaps(self.standing(covers)) {
            if !self.is_grazed(&gap, left, bodies, budget, stop)? {
                gaps.push(gap);
            }
        }
        // one stretch out of a closed run leaves the rest of it connected
        if self.closed && gaps.len() < 2 {
            return Ok(Vec::new());
        }
        let mut warnings = Vec::with_capacity(gaps.len());
        for [before, after] in gaps {
            let Some((link, _)) = self.link_at(0.5 * (before.to.at + after.from.at)) else {
                continue;
            };
            warnings.push(Warning {
                entity: Entity::Edge(before.piece),
                kind: WarningKind::BlendCutEdge {
                    edge: link.on.edge.id(),
                    at: [before.to, after.from].map(|m| {
                        let p = m.point;
                        [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)]
                    }),
                },
            });
        }
        Ok(warnings)
    }

    /// Whether all of the run from `from` to `to` lies within `reach` of `piece` ([`all_near`]),
    /// asked of each edge of the run between them; `None` where one is not decided and none is off.
    fn is_all_near(
        &self,
        [from, to]: [f64; 2],
        piece: &Piece<'_>,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, CurveError> {
        let mut near = Some(true);
        // round a closed run the stretch may be on its next turn, or run on into it
        let turns = if self.closed { 2 } else { 1 };
        for turn in 0..turns {
            for link in &self.links {
                let begins = link.begins + f64::from(turn) * self.length;
                let on = |s: f64| (s - begins).clamp(0.0, link.on.over.length());
                let (a, b) = (on(from), on(to));
                if a >= b {
                    continue;
                }
                let over = if link.forward {
                    Extent1d::new(link.on.over.min() + a, link.on.over.min() + b)
                } else {
                    Extent1d::new(link.on.over.max() - b, link.on.over.max() - a)
                };
                let Some(over) = over else {
                    return Ok(None);
                };
                let (mine, its) = ((link.on.curve, &over), (piece.curve, &piece.over));
                match all_near(mine, its, reach, budget, stop)? {
                    Some(true) => {}
                    Some(false) => return Ok(Some(false)),
                    None => near = None,
                }
            }
        }
        Ok(near)
    }

    /// Where `p`, a vertex of the result reaching `reach`, stands along the run past `after` and
    /// not past `last`.
    fn place(
        &self,
        end: (Point3, VertexId),
        reach: f64,
        [after, last]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        for link in &self.links {
            let Some(m) = link.on.mark(end, reach, budget, stop)? else {
                continue;
            };
            let s = link.begins
                + if link.forward {
                    m.at - link.on.over.min()
                } else {
                    link.on.over.max() - m.at
                };
            let next = self.closed.then_some(s + self.length);
            if let Some(s) = [Some(s), next]
                .into_iter()
                .flatten()
                .find(|&s| after < s && s < last)
            {
                return Ok(Some(s));
            }
        }
        Ok(None)
    }

    /// Whether the blend only touches the stretch between the two covers of `gap`, proved over the
    /// whole of it in one of the two shapes such a touch has ([`Run::is_edged`] where the part goes
    /// on beside the stretch, [`Run::is_tip_cut`] where nothing of it is left there). Whatever is
    /// not shown is told of.
    fn is_grazed(
        &self,
        gap: &[Cover; 2],
        left: &[Piece<'_>],
        bodies: Bodies<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        Ok(
            self.is_tip_cut(gap, bodies, budget, stop)?
                || self.is_edged(gap, left, budget, stop)?,
        )
    }

    /// Whether the cut goes through the part's edge from within and passes it by no more than the
    /// vertices reach: a wedge whose tip is the edge, all of it off beside the stretch, so that
    /// the cut's depth there is how far it passes the tip. Shown by
    /// - one face at each end that the blend's own record says it made, both of one patch
    ///   ([`is_one_patch`]) rolled along one edge for one ask;
    /// - a path on that patch, as each of the two records it, from the one end to the other, every
    ///   point of the stretch within the reach of the path's point at the same parameter, and all
    ///   of it on the patch as it was rolled, before any face trimmed it ([`is_in_footprint`]);
    /// - no other face the blend may have made anywhere near the stretch
    ///   ([`is_cut_by_one`]);
    /// - all along it both faces of the edge as given leaving the edge, a convex one, to the
    ///   patch's open side: the patch alone takes the whole of the wedge.
    ///
    /// A surface near the stretch at both ends that takes less than the wedge says nothing of how
    /// deep the part is cut between them, and is not this.
    fn is_tip_cut(
        &self,
        [before, after]: &[Cover; 2],
        bodies: Bodies<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let Bodies {
            body,
            out,
            made: by,
        } = bodies;
        let (a, b) = (before.to, after.from);
        let Some((link, over)) = self.within_link(a.at, b.at) else {
            return Ok(false);
        };
        let made = |v: VertexId, piece: EdgeId| {
            let own: Vec<FaceId> = out.edge(piece)?.fins().map(|f| f.face).collect();
            let mut at: Vec<FaceId> = (out.vertex(v)?.edges())
                .flat_map(|e| e.fins().map(|f| f.face))
                .filter(|f| !own.contains(f))
                .collect();
            at.sort_unstable();
            at.dedup();
            match *at.as_slice() {
                [f] => out.face(f),
                _ => None,
            }
        };
        let (Some(f), Some(g)) = (made(a.vertex, before.piece), made(b.vertex, after.piece)) else {
            return Ok(false);
        };
        let event = |f: Face<'_>| {
            let mut of = by.iter().filter(|m| m.face == f.id());
            let m = of.next()?;
            of.next().is_none().then_some((m.ask, m.chain, m.edge))
        };
        if event(f).is_none() || event(f) != event(g) {
            return Ok(false);
        }
        let (Some(open), Some(other)) = (open_side(f), open_side(g)) else {
            return Ok(false);
        };
        if !is_one_patch(f.surface(), g.surface()) || open.to_bits() != other.to_bits() {
            return Ok(false);
        }
        let reach = a.reach.max(b.reach) + link.on.off;
        let along = (link.on.curve, &over);
        if !is_cut_by_one(f.surface(), &link.on, &over, reach, bodies) {
            return Ok(false);
        }
        // each of the two faces' own record of the patch, all along
        let mut cuts = Vec::with_capacity(2);
        for face in [f, g] {
            let Some((uv, n)) = normal_beside(face.surface(), along, reach, budget, stop)? else {
                return Ok(false);
            };
            if !is_in_footprint(face.surface(), uv) {
                return Ok(false);
            }
            cuts.push(n * Ivl::from(open));
        }
        let tangent = (link.on.curve)
            .jet_over::<Ivl, 1>(Ivl::new(over.min(), over.max()), Approach::Above)
            .d[0];
        // of each face of the edge: out of the part, and off the edge into the face
        let mut sides = Vec::with_capacity(2);
        for fin in link.on.edge.fins() {
            let Some(face) = body.face(fin.face) else {
                return Ok(false);
            };
            let Some(side) = open_side(face) else {
                return Ok(false);
            };
            let Some((_, n)) = normal_beside(face.surface(), along, reach, budget, stop)? else {
                return Ok(false);
            };
            let runs = tangent * Ivl::from(fin.sense.sign());
            sides.push((n * Ivl::from(side), n.cross(runs)));
        }
        let [(n, into), (_, other)] = sides.as_slice() else {
            return Ok(false);
        };
        Ok(n.dot(*other).hi < 0.0
            && (cuts.iter()).all(|cut| cut.dot(*into).lo > 0.0 && cut.dot(*other).lo > 0.0))
    }

    /// The edge of the run the stretch from `a` to `b` lies on, and the stretch on it; `None` where
    /// it runs over more than one, or over a closed edge's own vertex.
    fn within_link(&self, a: f64, b: f64) -> Option<(&Link<'a>, Extent1d)> {
        let (link, _) = self.link_at(0.5 * (a + b))?;
        let turn = if self.closed && 0.5 * (a + b) > self.length {
            self.length
        } else {
            0.0
        };
        let on = [a, b].map(|s| {
            let s = s - turn - link.begins;
            (0.0..=link.on.over.length()).contains(&s).then_some(s)
        });
        let [Some(a), Some(b)] = on else {
            return None;
        };
        let over = if link.forward {
            Extent1d::new(link.on.over.min() + a, link.on.over.min() + b)
        } else {
            Extent1d::new(link.on.over.max() - b, link.on.over.max() - a)
        };
        over.map(|o| (link, o))
    }

    /// Whether the part still has its edge beside the stretch between the two covers of `gap`:
    /// edges the blend made, `left`, lead from the vertex the first stops at to the one the
    /// second starts at, and the whole stretch is proved within the vertices' reach of them, each
    /// part of it of the edge beside it. Those edges are where the blend's own faces end, so it is
    /// their trimmed extent that is asked; no surface is read past its face.
    fn is_edged(
        &self,
        [before, after]: &[Cover; 2],
        left: &[Piece<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let (a, b) = (before.to, after.from);
        let reach = a.reach.max(b.reach) + self.links.iter().fold(0.0_f64, |m, l| m.max(l.on.off));
        // the places reached, each only by edges proved beside the stretch up to it
        let mut open = vec![(a.vertex, a.at)];
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        while let Some((v, s)) = open.pop() {
            for piece in left {
                let ends = piece.edge.ends();
                let k = match ends.map(|x| x == v) {
                    [true, false] => 1,
                    [false, true] => 0,
                    _ => continue,
                };
                if seen.contains(&piece.edge.id()) || is_seam(piece.edge) {
                    continue;
                }
                let (Some(&w), Some(&p)) = (ends.get(k), piece.ends.get(k)) else {
                    continue;
                };
                let to = if w == b.vertex {
                    Some(b.at)
                } else {
                    self.place((p, w), reach, [s, b.at], budget, stop)?
                };
                // its own accuracy is no part of what it may stand off
                let Some(to) = to.filter(|_| reach > piece.off) else {
                    continue;
                };
                // perf: most edges at the end lead away: the middle alone shows it, unproved
                let beside = match self.at(0.5 * (s + to)) {
                    Some(p) => piece.mark((p, w), reach, budget, stop)?.is_some(),
                    None => false,
                };
                if !beside
                    || self.is_all_near([s, to], piece, reach - piece.off, budget, stop)?
                        != Some(true)
                {
                    continue;
                }
                if w == b.vertex {
                    return Ok(true);
                }
                seen.insert(piece.edge.id());
                open.push((w, to));
            }
        }
        Ok(false)
    }
}

#[cfg(test)]
#[path = "cut_edges/tests.rs"]
mod tests;
