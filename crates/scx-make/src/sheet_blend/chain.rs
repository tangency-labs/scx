// Written for solidcorex. Apache-2.0.
//! An edge chain read by arc length for a blend that breaks at the chain's corners.
//!
//! A chain turns a **corner** where one edge's tangent and the next's differ by more than the
//! joint of a section is smooth at ([`is_smooth_joint`] over the chain's length: such a turn
//! moves a fit across it by less than the zone). A blend through the corner is two faces that
//! share the edge leaving it, so that edge has to continue both edges' support faces: it leaves
//! along the line their tangent planes meet in, or, where they are one plane, along the mitre
//! of the two edges' own directions ([`ChainLine::corner`]).
//!
//! The faces either side then run from that direction at the corner to the edge's own (square to
//! it, or along the given direction) linearly in arc length: the angle between the two in the
//! tangent plane falls evenly to the run's other end ([`ChainLine::frames`]). Every direction in
//! the tangent plane continues the support face to any order when the frame's curvature is read
//! along it, so the order held is the same all along. What the direction leaves free is the
//! curve's bend *within* the tangent plane. The corner's edge lies in both support faces' third
//! order, which fixes its bend in both planes; that part, too, falls evenly along the run.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::frames::{is_smooth_joint, smooth_within};
use scx_surface::{KeptSide, Surface};

use super::error::{SheetBlendError, SheetBlendRefusal, refused};
use super::frames::{Leave, Station, Walk, across, frame_and_sides, frame_at};
use super::uses::{READ, Uses, Work, unpaid};
use crate::blend::{EndOrder, MIN_STATIONS, SectionFrame};

/// How many of a spline's knots a unit of the budget looks over: each is a few comparisons, some
/// nanoseconds against a unit's microsecond ([`Budget`]).
const KNOTS_A_UNIT: usize = 64;

/// A point of a chain: where it lies along it and the point there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainPoint {
    along: f64,
    run: usize,
    t: f64,
    p: Point3,
    /// The run it ends, where it is a joint of the chain's edges.
    joint: Option<usize>,
}

impl ChainPoint {
    /// The arc length from the chain's start.
    #[must_use]
    pub const fn along(&self) -> f64 {
        self.along
    }

    /// The point.
    #[must_use]
    pub const fn point(&self) -> Point3 {
        self.p
    }

    const fn station(&self) -> Station {
        Station {
            run: self.run,
            t: self.t,
            p: self.p,
        }
    }
}

/// How far a face's frame at a corner is turned from its edge's own: the angle of the leave
/// direction, and the bend and change of bend within the tangent plane.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Turn {
    angle: f64,
    bend: f64,
    change: f64,
}

impl Turn {
    const NONE: Self = Self {
        angle: 0.0,
        bend: 0.0,
        change: 0.0,
    };
}

/// How a blend leaves a chain's corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerLeave {
    /// The frame both faces share there.
    pub frame: SectionFrame,
    /// How far apart the two support faces' curvatures along the shared direction are, and
    /// their changes of curvature: zero where the two tangent planes cross, as a curve can then
    /// follow both faces. Where the planes are one, no curve holds both past the tangent
    /// unless these are.
    pub apart: [f64; 2],
    /// Against the edge before the corner and the one after.
    turns: [Turn; 2],
}

/// A chain of edges read by arc length, and the support faces a blend leaves it by.
pub struct ChainLine<'b> {
    body: &'b Brep,
    walk: Walk,
    /// The arc length at each run's start, then the total.
    starts: Vec<f64>,
    closed: bool,
    zone: f64,
    /// The turn past which a joint is a corner ([`smooth_within`]).
    smooth: f64,
    res: Resolution,
    /// Each run's support face.
    faces: Vec<FaceId>,
    toward: Vec3,
    /// Whether a blend square to the chain leaves the faces outward ([`Walk::leaves_outward`]).
    out: bool,
    leave: Leave,
}

/// What is read at a station of its run's support face.
struct Seat<'b> {
    surface: &'b Surface,
    uv: Point2,
    normal: Vec3,
    /// The edge's own leave direction, a unit vector.
    own: Vec3,
    /// The unit vector square to `own` in the tangent plane, on the side the chain runs to.
    ahead: Vec3,
    /// Where the face lies about the station.
    within: KeptSide,
}

const fn why(why: &'static str) -> SheetBlendError {
    SheetBlendError::Defect { why }
}

fn unit(v: Vec3) -> Result<Vec3, SheetBlendError> {
    v.normalized()
        .map(Vec3::from)
        .ok_or(refused(SheetBlendRefusal::NoSupport))
}

impl<'b> ChainLine<'b> {
    /// Reads `chain` of `body`, `closed` where its last edge runs on into its first, leaving
    /// towards `toward` as `leave` says.
    ///
    /// The support face is one for the whole chain where a face bounds every edge and keeps at
    /// least `min_in_plane` of `toward`; otherwise each edge takes the face of its own that
    /// keeps most of it (the pin's `support_faces`: a box's rim blended upwards leaves its
    /// walls, not its top). Left [`Leave::Across`], the face of a chain that runs once round a free
    /// boundary of it needs no minimum.
    ///
    /// The frames are for a blend that holds `order`, and no term above it may be read: where the
    /// face's side is not determined it may be that of another panel. For G0 that takes in the
    /// direction, for G1 the bend, for G2 its change. An order that needs the side is refused
    /// ([`SheetBlendRefusal::NoWay`]).
    ///
    /// # Errors
    ///
    /// As [`section_frames`](crate::section_frames), with [`SheetBlendRefusal::NotFinite`] for a
    /// chain of no length or a `min_in_plane` outside `[0, 1]` and, for [`Leave::Across`], [`SheetBlendError::Surface`] where `budget`
    /// runs out or `stop` is asked while the support faces and the side are chosen.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        body: &'b Brep,
        chain: &[EdgeId],
        closed: bool,
        toward: Vec3,
        leave: Leave,
        min_in_plane: f64,
        order: EndOrder,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SheetBlendError> {
        let toward = Some(toward)
            .filter(|t| t.x.is_finite() && t.y.is_finite() && t.z.is_finite())
            .and_then(Vec3::normalized)
            .map(Vec3::from)
            .ok_or(refused(SheetBlendRefusal::NotFinite))?;
        if !(min_in_plane.is_finite() && (0.0..=1.0).contains(&min_in_plane)) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        // along a given direction no side is chosen, and nothing is charged
        let (mut free, never) = (Budget::unlimited(), Stop::new());
        let (budget, stop) = match leave {
            Leave::Along => (&mut free, &never),
            Leave::Across => (budget, stop),
        };
        let mut uses = Uses::new(body, budget, stop);
        let walk = Walk::paid(body, chain, &mut uses.work)?.holding(order);
        let common = match walk.common_support(&mut uses, toward, min_in_plane, leave) {
            Ok(f) => Some(f),
            Err(e) if e.ends_the_choice() => return Err(e),
            Err(_) => None,
        };
        let mut faces = Vec::new();
        let mut starts = vec![0.0];
        let mut total = 0.0;
        for (run, r) in walk.runs.iter().enumerate() {
            uses.work.charge(1)?;
            faces.push(match common {
                Some(f) => f,
                None => walk.own_support(&mut uses, run, toward, min_in_plane)?,
            });
            total += r.length();
            starts.push(total);
        }
        let out = match leave {
            Leave::Along => true,
            Leave::Across => {
                walk.leaves_outward(&mut uses, faces.iter().copied().map(Some), toward)?
            }
        };
        if !(total.is_finite() && total > 0.0) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        Ok(Self {
            body,
            walk,
            starts,
            closed,
            zone: res.zone().mm(),
            smooth: smooth_within(total, res),
            res,
            faces,
            toward,
            out,
            leave,
        })
    }

    /// The closed edge `edge` of `body`, left out of its face across it ([`ChainLine::left_by`]
    /// says which face; the first of those beside it until then), for a blend that holds `order`.
    /// The edge is paid for as [`Walk::paid`] does.
    pub(super) fn ring(
        body: &'b Brep,
        edge: EdgeId,
        order: EndOrder,
        res: Resolution,
        work: &mut Work<'_>,
    ) -> Result<Self, SheetBlendError> {
        let walk = Walk::paid(body, &[edge], work)?.holding(order);
        let total = walk.length();
        if !(total.is_finite() && total > 0.0) {
            return Err(refused(SheetBlendRefusal::NotFinite));
        }
        let face = *walk
            .faces
            .first()
            .ok_or(refused(SheetBlendRefusal::NoFace))?;
        Ok(Self {
            body,
            walk,
            starts: vec![0.0, total],
            closed: true,
            zone: res.zone().mm(),
            smooth: smooth_within(total, res),
            res,
            faces: vec![face],
            toward: Vec3::ZERO,
            out: true,
            leave: Leave::Across,
        })
    }

    /// The same chain leaving `face` along every edge.
    pub(super) fn left_by(mut self, face: FaceId) -> Self {
        self.faces.fill(face);
        self
    }

    /// The faces beside every edge of the chain, in id order.
    pub(super) fn beside(&self) -> &[FaceId] {
        &self.walk.faces
    }

    /// Each edge's support face.
    pub(super) fn supports(&self) -> &[FaceId] {
        &self.faces
    }

    /// The support face's normal at a point of the chain.
    pub(super) fn normal(&self, at: &ChainPoint) -> Result<Vec3, SheetBlendError> {
        Ok(self.seat(&at.station())?.normal)
    }

    /// The way out across the chain from `face` beside it at a point of it, a unit vector.
    pub(super) fn out_of(&self, face: FaceId, at: &ChainPoint) -> Result<Vec3, SheetBlendError> {
        across(
            &self.walk.on_face(self.body, face, &at.station())?,
            self.out,
        )
    }

    /// Whether the chain closes.
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// The arc length.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.starts.last().copied().unwrap_or(0.0)
    }

    /// The chain's start.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn start(&self) -> Result<ChainPoint, SheetBlendError> {
        let r = self.walk.runs.first().ok_or(why("a chain of no edge"))?;
        let t = r.chain_start();
        Ok(ChainPoint {
            along: 0.0,
            run: 0,
            t,
            p: r.curve.point(t),
            joint: self.closed.then(|| self.walk.runs.len() - 1),
        })
    }

    /// The chain's end: its start again where it closes.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn end(&self) -> Result<ChainPoint, SheetBlendError> {
        if self.closed {
            return self.start();
        }
        let r = self.walk.runs.last().ok_or(why("a chain of no edge"))?;
        let t = r.chain_end();
        Ok(ChainPoint {
            along: self.length(),
            run: self.walk.runs.len() - 1,
            t,
            p: r.curve.point(t),
            joint: None,
        })
    }

    /// The joint where run `before` ends.
    fn joint(&self, before: usize) -> Result<ChainPoint, SheetBlendError> {
        let after = before + 1;
        if after == self.walk.runs.len() {
            return self.start();
        }
        let r = self.walk.runs.get(after).ok_or(why("a joint's edge"))?;
        let t = r.chain_start();
        Ok(ChainPoint {
            along: self.starts.get(after).copied().unwrap_or(0.0),
            run: after,
            t,
            p: r.curve.point(t),
            joint: Some(before),
        })
    }

    /// `along` turned into the chain's own range: round a closed one, held to an open one's
    /// ends.
    fn wrapped(&self, along: f64) -> f64 {
        let total = self.length();
        if self.closed {
            let s = along - total * (along / total).floor();
            if s >= total { 0.0 } else { s }
        } else {
            along.clamp(0.0, total)
        }
    }

    /// The point `along` the chain (round a closed one; held to an open one's ends), as it
    /// stands.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn exactly(&self, along: f64) -> Result<ChainPoint, SheetBlendError> {
        let s = self.wrapped(along);
        let mut run = 0;
        while run + 1 < self.walk.runs.len() && self.starts.get(run + 1).copied().unwrap_or(0.0) < s
        {
            run += 1;
        }
        let r = self.walk.runs.get(run).ok_or(why("a point's edge"))?;
        let t = r.parameter_at(s - self.starts.get(run).copied().unwrap_or(0.0));
        Ok(ChainPoint {
            along: s,
            run,
            t,
            p: r.curve.point(t),
            joint: None,
        })
    }

    /// `at`, or the vertex of the chain within the zone of it along the chain: a point set
    /// beside a vertex, closer than two points are told apart, is that vertex. Two points can
    /// settle to one.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn settled(&self, at: ChainPoint) -> Result<ChainPoint, SheetBlendError> {
        let near = |s: f64| (at.along - s).abs() <= self.zone;
        if near(0.0) {
            return self.start();
        }
        if near(self.length()) {
            return self.end();
        }
        for (before, &s) in self.starts.iter().skip(1).enumerate() {
            if near(s) {
                return self.joint(before);
            }
        }
        Ok(at)
    }

    /// The point `along` the chain (round a closed one; held to an open one's ends), or the
    /// chain's vertex within the zone of it.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn at(&self, along: f64) -> Result<ChainPoint, SheetBlendError> {
        self.settled(self.exactly(along)?)
    }

    /// The point at the parameter `t` of the chain's edge `edge` (its place in the chain), or
    /// the chain's vertex within the zone of it.
    ///
    /// # Errors
    ///
    /// None but a bug's, and an `edge` past the chain's.
    pub fn on_edge(&self, edge: usize, t: f64) -> Result<ChainPoint, SheetBlendError> {
        let r = self.walk.runs.get(edge).ok_or(why("a point's edge"))?;
        let start = self.starts.get(edge).copied().unwrap_or(0.0);
        self.settled(ChainPoint {
            along: start + r.length_to(t),
            run: edge,
            t,
            p: r.curve.point(t),
            joint: None,
        })
    }

    /// The point `along` the chain and the chain's unit tangent there, for a search along it.
    ///
    /// # Errors
    ///
    /// [`SheetBlendRefusal::NoSupport`] where the chain has no tangent.
    pub fn moving(&self, along: f64) -> Result<(Point3, Vec3), SheetBlendError> {
        let at = self.exactly(along)?;
        Ok((at.p, unit(self.tangent(&at.station())?)?))
    }

    /// The chain's derivative at a station, in the chain's direction.
    fn tangent(&self, s: &Station) -> Result<Vec3, SheetBlendError> {
        let r = self.walk.runs.get(s.run).ok_or(why("a station's run"))?;
        let d = r.direction(s.t);
        Ok(if r.backwards { -d } else { d })
    }

    /// The stations either side of the joint `at`: the end of the edge before it and the start
    /// of the one after.
    fn sides(&self, at: &ChainPoint) -> Result<Option<[Station; 2]>, SheetBlendError> {
        let Some(before) = at.joint else {
            return Ok(None);
        };
        let r = self.walk.runs.get(before).ok_or(why("a joint's edge"))?;
        let t = r.chain_end();
        let ends = Station {
            run: before,
            t,
            p: r.curve.point(t),
        };
        Ok(Some([ends, at.station()]))
    }

    /// The joints of the chain's edges, in its order.
    fn joints(&self) -> Result<Vec<ChainPoint>, SheetBlendError> {
        let start = self.closed.then(|| self.start());
        let inner = (0..self.walk.runs.len() - 1).map(|before| self.joint(before));
        start.into_iter().chain(inner).collect()
    }

    /// The places where the chain runs on smoothly and its curvature jumps, in its order: joints
    /// of its edges that are no corner ([`ChainLine::corners`]), as where a line runs into an
    /// arc, and knots inside an edge's spline curve where its second derivative may jump. A jump
    /// too small to take a curve past the zone over the chain's whole length is none.
    ///
    /// # Errors
    ///
    /// [`SheetBlendError::Surface`] where `budget` runs out or `stop` is asked, each place paid
    /// for before it is read and the knots looked over in blocks.
    pub fn jumps(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<ChainPoint>, SheetBlendError> {
        self.jumps_paid(&mut Work::new(budget, stop))
    }

    /// [`ChainLine::jumps`], paid from `work`.
    pub(super) fn jumps_paid(
        &self,
        work: &mut Work<'_>,
    ) -> Result<Vec<ChainPoint>, SheetBlendError> {
        // the unit tangent and the curvature vector on one side of a place, either way along it
        let read = |run: usize, t: f64, side: Approach| -> Result<_, SheetBlendError> {
            let r = self.walk.runs.get(run).ok_or(why("a place's run"))?;
            let [d1, d2] = r.curve.jet::<2>(t, side).d;
            let Some(u) = d1.normalized() else {
                return Ok(None);
            };
            let bend = (d2 - u.as_vec() * d2.dot(u.as_vec())) / d1.dot(d1);
            let way = if r.backwards { -d1 } else { d1 };
            Ok(way.normalized().map(|u| (u, bend)))
        };
        // curves that leave one point along one tangent part by half the difference of their
        // curvatures times the length squared; half the chain is the farthest a place can be
        // from both ends of a stretch that crosses it
        let reach = self.length() * self.length() / 8.0;
        let jumps = |a: Option<(UnitVec3, Vec3)>, b: Option<(UnitVec3, Vec3)>| {
            let (Some((u, j)), Some((w, k))) = (a, b) else {
                return false;
            };
            is_smooth_joint(u, w, self.length(), self.res) && (k - j).length() * reach > self.zone
        };
        let mut out = Vec::new();
        // a ring's seam is the joint after its last edge
        let last = self.walk.runs.len() - 1;
        for before in self.closed.then_some(last).into_iter().chain(0..last) {
            work.charge(1)?;
            let at = self.joint(before)?;
            let Some([a, b]) = self.sides(&at)? else {
                continue;
            };
            work.charge(1)?;
            let inside = |s: &Station, ends: bool| {
                let against = self.walk.runs.get(s.run).is_some_and(|r| r.backwards);
                if ends == against {
                    Approach::Above
                } else {
                    Approach::Below
                }
            };
            if jumps(
                read(a.run, a.t, inside(&a, true))?,
                read(b.run, b.t, inside(&b, false))?,
            ) {
                out.push(at);
            }
        }
        for (run, r) in self.walk.runs.iter().enumerate() {
            let Curve::Nurbs(c) = &r.curve else {
                continue;
            };
            let within = |t: f64| t > r.interval.min() && t < r.interval.max();
            work.charge(1)?;
            for (k, (t, times)) in c.knot_vector().interior_breakpoints().enumerate() {
                if k > 0 && k.is_multiple_of(KNOTS_A_UNIT) {
                    work.charge(1)?;
                }
                if times + 2 <= c.degree() || !within(t) {
                    continue;
                }
                work.charge(READ)?;
                if jumps(
                    read(run, t, Approach::Below)?,
                    read(run, t, Approach::Above)?,
                ) {
                    out.push(ChainPoint {
                        along: self.starts.get(run).copied().unwrap_or(0.0) + r.length_to(t),
                        run,
                        t,
                        p: r.curve.point(t),
                        joint: None,
                    });
                }
            }
        }
        out.sort_by(|a, b| a.along.total_cmp(&b.along));
        Ok(out)
    }

    /// The corners the chain turns, in its order: joints of its edges whose tangents are not
    /// one direction. An edge with an end of no tangent is read as smooth there; so is a corner
    /// inside one edge's curve, which is no joint.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn corners(&self) -> Result<Vec<ChainPoint>, SheetBlendError> {
        let mut out = Vec::new();
        for at in self.joints()? {
            let Some([a, b]) = self.sides(&at)? else {
                continue;
            };
            let dir = |s: &Station| -> Result<Option<UnitVec3>, SheetBlendError> {
                Ok(self.tangent(s)?.normalized())
            };
            if let (Some(u), Some(w)) = (dir(&a)?, dir(&b)?)
                && !is_smooth_joint(u, w, self.length(), self.res)
            {
                out.push(at);
            }
        }
        Ok(out)
    }

    /// The edges that meet at a joint of the chain, the one before and the one after.
    #[must_use]
    pub fn edges_at(&self, at: &ChainPoint) -> Option<[EdgeId; 2]> {
        let edge = |run: usize| self.walk.runs.get(run).map(|r| r.edge);
        Some([edge(at.joint?)?, edge(at.run)?])
    }

    /// The arc length from `from` to `to`, `backwards` or along the chain: the whole way round
    /// a closed one where they are one point. So a chain cut at one place is one run; several
    /// places have to be apart, which the caller checks.
    #[must_use]
    pub fn between(&self, from: &ChainPoint, to: &ChainPoint, backwards: bool) -> f64 {
        let d = if backwards {
            from.along - to.along
        } else {
            to.along - from.along
        };
        if self.closed && d <= 0.0 {
            d + self.length()
        } else {
            d
        }
    }

    /// The pieces of the chain's edges from `from` to `to`, in the way's order: each edge, its
    /// curve and the interval of it.
    ///
    /// # Errors
    ///
    /// None but a bug's.
    pub fn pieces(
        &self,
        from: &ChainPoint,
        to: &ChainPoint,
        backwards: bool,
    ) -> Result<Vec<(EdgeId, &Curve, Extent1d)>, SheetBlendError> {
        let (lo, hi) = if backwards { (to, from) } else { (from, to) };
        // summed as the runs' stops are, so a joint compares equal to its edge's stop
        let end = if self.closed && hi.along <= lo.along {
            hi.along + self.length()
        } else {
            hi.along
        };
        let mut out = Vec::new();
        for lap in [0.0, self.length()] {
            for (run, r) in self.walk.runs.iter().enumerate() {
                let start = self.starts.get(run).copied().unwrap_or(0.0) + lap;
                let stop = self.starts.get(run + 1).copied().unwrap_or(0.0) + lap;
                if stop <= lo.along || start >= end {
                    continue;
                }
                let a = if start >= lo.along {
                    r.chain_start()
                } else {
                    lo.t
                };
                let b = if stop <= end { r.chain_end() } else { hi.t };
                if a == b {
                    continue;
                }
                let over = Extent1d::new(a.min(b), a.max(b)).ok_or(why("a piece's interval"))?;
                out.push((r.edge, &r.curve, over));
            }
        }
        if backwards {
            out.reverse();
        }
        Ok(out)
    }

    fn seat(&self, s: &Station) -> Result<Seat<'b>, SheetBlendError> {
        let face = self.faces.get(s.run).copied().ok_or(why("a run's face"))?;
        let on = self.walk.on_face(self.body, face, s)?;
        let normal = on.normal().ok_or(refused(SheetBlendRefusal::NoSupport))?;
        let own = match self.leave {
            Leave::Along => unit(self.toward - normal * self.toward.dot(normal))?,
            Leave::Across => across(&on, self.out)?,
        };
        let side = normal.cross(own);
        let ahead = if side.dot(self.tangent(s)?) < 0.0 {
            -side
        } else {
            side
        };
        Ok(Seat {
            surface: on.surface,
            uv: on.uv,
            normal,
            own,
            ahead,
            within: on.within,
        })
    }

    /// The frame at `s` with its direction and bend turned from the edge's own by `turn`.
    fn frame(&self, s: &Station, turn: Turn) -> Result<SectionFrame, SheetBlendError> {
        let seat = self.seat(s)?;
        if turn == Turn::NONE {
            return frame_at(seat.surface, seat.uv, s.p, seat.own, &seat.within);
        }
        let (sin, cos) = fmath::sin_cos(turn.angle);
        let w = seat.own * cos + seat.ahead * sin;
        let g = seat.ahead * cos - seat.own * sin;
        let (f, sides) = frame_and_sides(seat.surface, seat.uv, s.p, w, &seat.within)?;
        let twist = second_form(seat.surface, seat.uv, sides, f.leave, g)?;
        let bend = f.bend + g * turn.bend;
        // a curve whose bend gains `turn.bend g` in the tangent plane turns off the plane faster by
        // three times that along the mixed second form, and its own arc length keeps
        // `bend_change . w = -|bend|^2`
        Ok(SectionFrame {
            p: s.p,
            leave: f.leave,
            bend,
            bend_change: f.bend_change
                + twist * (3.0 * turn.bend)
                + g * turn.change
                + f.leave * (f.bend.dot(f.bend) - bend.dot(bend)),
        })
    }

    /// The frame at a point of the chain that is no corner, to the order given to
    /// [`ChainLine::new`].
    ///
    /// # Errors
    ///
    /// As [`section_frames`](crate::section_frames).
    pub fn frame_of(&self, at: &ChainPoint) -> Result<SectionFrame, SheetBlendError> {
        self.frame(&at.station(), Turn::NONE)
    }

    /// How a blend leaves the corner `at` (one of [`ChainLine::corners`]): along the line the
    /// two edges' support planes meet in, on the edges' own sides, or along the mitre of their
    /// own directions where the planes are one. `None` where that keeps less than
    /// `min_in_plane` of either edge's own direction: the planes meet in a line that runs along
    /// or behind an edge, or the edges leave opposite ways, and no blend leaves both.
    ///
    /// The frame's bend and change of bend are those of the curve in which the two support faces
    /// meet there (the least change from the edge before it where the planes are one).
    ///
    /// # Errors
    ///
    /// As [`section_frames`](crate::section_frames).
    pub fn corner(
        &self,
        at: &ChainPoint,
        min_in_plane: f64,
    ) -> Result<Option<CornerLeave>, SheetBlendError> {
        let stations = self.sides(at)?.ok_or(why("a corner that is no joint"))?;
        let seats = [self.seat(&stations[0])?, self.seat(&stations[1])?];
        let [n1, n2] = [seats[0].normal, seats[1].normal];
        let sum = seats[0].own + seats[1].own;
        let line = n1.cross(n2);
        let one_plane = line.length() <= self.smooth;
        let w = if one_plane {
            sum
        } else if line.dot(sum) < 0.0 {
            -line
        } else {
            line
        };
        let Some(w) = w.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        if seats.iter().any(|s| w.dot(s.own) < min_in_plane) {
            return Ok(None);
        }
        let read = |s: &Seat<'_>| -> Result<_, SheetBlendError> {
            let (f, sides) = frame_and_sides(s.surface, s.uv, at.p, w, &s.within)?;
            // square to `w` in the plane, on the side the chain runs to
            let g = s.ahead * w.dot(s.own) - s.own * w.dot(s.ahead);
            Ok((f, g, second_form(s.surface, s.uv, sides, w, g)?))
        };
        let [(f1, g1, m1), (f2, g2, m2)] = [read(&seats[0])?, read(&seats[1])?];
        // the vector square to `w` whose parts along the two normals are those given
        let meet = |a: f64, b: f64| {
            let c = n1.dot(n2);
            let rest = line.dot(line);
            n1 * ((a - c * b) / rest) + n2 * ((b - c * a) / rest)
        };
        let bend = if one_plane {
            f1.bend
        } else {
            meet(f1.bend.dot(n1), f2.bend.dot(n2))
        };
        let k = [(bend - f1.bend).dot(g1), (bend - f2.bend).dot(g2)];
        let third = [
            f1.bend_change.dot(n1) + 3.0 * k[0] * m1.dot(n1),
            f2.bend_change.dot(n2) + 3.0 * k[1] * m2.dot(n2),
        ];
        let bend_change = if one_plane {
            f1.bend_change
        } else {
            meet(third[0], third[1]) - w * bend.dot(bend)
        };
        let turn = |s: &Seat<'_>, f: &SectionFrame, g: Vec3, k: f64| Turn {
            angle: fmath::atan2(w.dot(s.ahead), w.dot(s.own)),
            bend: k,
            change: (bend_change - f.bend_change).dot(g),
        };
        Ok(Some(CornerLeave {
            frame: SectionFrame {
                p: at.p,
                leave: w,
                bend,
                bend_change,
            },
            apart: if one_plane {
                [
                    (f2.bend - f1.bend).dot(n1).abs(),
                    (f2.bend_change - f1.bend_change).dot(n1).abs(),
                ]
            } else {
                [0.0; 2]
            },
            turns: [
                turn(&seats[0], &f1, g1, k[0]),
                turn(&seats[1], &f2, g2, k[1]),
            ],
        }))
    }

    /// The frames at `count` stations of even arc length from `from` to `to`, `backwards` or
    /// along the chain (the whole way round where they are one point of a closed one). An end
    /// that is a corner takes its frame from `corners`, and the frames between turn from it to
    /// their edges' own evenly along the way.
    ///
    /// # Errors
    ///
    /// As [`section_frames`](crate::section_frames).
    pub fn frames(
        &self,
        from: &ChainPoint,
        to: &ChainPoint,
        backwards: bool,
        count: usize,
        corners: [Option<&CornerLeave>; 2],
    ) -> Result<Vec<SectionFrame>, SheetBlendError> {
        unpaid(|work| self.frames_paid([from, to], backwards, count, corners, work))
    }

    /// [`ChainLine::frames`] at stations the given `shares` of the way from `from` to `to`,
    /// rising from 0 to 1.
    ///
    /// # Errors
    ///
    /// As [`section_frames`](crate::section_frames), and [`SheetBlendRefusal::Shares`] for shares
    /// that do not rise from 0 to 1.
    pub fn frames_at(
        &self,
        from: &ChainPoint,
        to: &ChainPoint,
        backwards: bool,
        shares: &[f64],
        corners: [Option<&CornerLeave>; 2],
    ) -> Result<Vec<SectionFrame>, SheetBlendError> {
        shares_rise(shares)?;
        let (count, share) = (shares.len(), |i: usize| {
            shares.get(i).copied().unwrap_or(1.0)
        });
        unpaid(|work| self.frames_read([from, to], backwards, count, &share, corners, work))
    }

    /// The chain's derivatives by the share of the way from `from` to `to` at the given
    /// `shares`, rising from 0 to 1: the way's length along its tangent. At `from` and `to` the
    /// tangent is that of the edge the way runs on there, also at a corner, so the first and the
    /// last of a whole turn round a ring can differ.
    ///
    /// # Errors
    ///
    /// [`SheetBlendRefusal::NoSupport`] where the chain has no tangent;
    /// [`SheetBlendRefusal::Stations`] for fewer than two shares and
    /// [`SheetBlendRefusal::Shares`] for shares that do not rise from 0 to 1.
    pub fn slopes(
        &self,
        from: &ChainPoint,
        to: &ChainPoint,
        backwards: bool,
        shares: &[f64],
    ) -> Result<Vec<Vec3>, SheetBlendError> {
        shares_rise(shares)?;
        let way = self.between(from, to, backwards) * if backwards { -1.0 } else { 1.0 };
        // a joint's own station is on the edge after it
        let end = |at: &ChainPoint, before: bool| -> Result<Station, SheetBlendError> {
            Ok(match self.sides(at)? {
                Some([a, _]) if before => a,
                _ => at.station(),
            })
        };
        let last = shares.len().saturating_sub(1);
        (shares.iter().enumerate())
            .map(|(i, share)| {
                let s = if i == 0 {
                    end(from, backwards)?
                } else if i == last {
                    end(to, !backwards)?
                } else {
                    self.exactly(from.along + way * share)?.station()
                };
                Ok(unit(self.tangent(&s)?)? * way)
            })
            .collect()
    }

    /// [`ChainLine::frames`], each station paid for before it is read.
    pub(super) fn frames_paid(
        &self,
        ends: [&ChainPoint; 2],
        backwards: bool,
        count: usize,
        corners: [Option<&CornerLeave>; 2],
        work: &mut Work<'_>,
    ) -> Result<Vec<SectionFrame>, SheetBlendError> {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let share = |i: usize| i as f64 / (count - 1) as f64;
        self.frames_read(ends, backwards, count, &share, corners, work)
    }

    /// The frames at `count` stations, the `i`-th the `share(i)` of the way.
    fn frames_read(
        &self,
        [from, to]: [&ChainPoint; 2],
        backwards: bool,
        count: usize,
        share: &dyn Fn(usize) -> f64,
        corners: [Option<&CornerLeave>; 2],
        work: &mut Work<'_>,
    ) -> Result<Vec<SectionFrame>, SheetBlendError> {
        if count < MIN_STATIONS {
            return Err(refused(SheetBlendRefusal::Stations { count }));
        }
        let length = self.between(from, to, backwards);
        // along the chain a run starts on the edge after its first corner
        let [first, last] = corners.map(|c| c.map_or([Turn::NONE; 2], |c| c.turns));
        let ([_, start], [stop, _]) = if backwards {
            ([first[1], first[0]], [last[1], last[0]])
        } else {
            (first, last)
        };
        (0..count)
            .map(|i| {
                work.charge(READ)?;
                let (end, at) = if i == 0 {
                    (corners[0], from)
                } else if i + 1 == count {
                    (corners[1], to)
                } else {
                    let f = share(i);
                    let walked = if backwards { -length * f } else { length * f };
                    let mix = |a: f64, b: f64| a * (1.0 - f) + b * f;
                    let turn = Turn {
                        angle: mix(start.angle, stop.angle),
                        bend: mix(start.bend, stop.bend),
                        change: mix(start.change, stop.change),
                    };
                    return self.frame(&self.exactly(from.along + walked)?.station(), turn);
                };
                end.map_or_else(|| self.frame_of(at), |c| Ok(c.frame))
            })
            .collect()
    }
}

/// Refuses `shares` of a way that are fewer than two or do not rise from 0 to 1.
fn shares_rise(shares: &[f64]) -> Result<(), SheetBlendError> {
    let count = shares.len();
    if count < MIN_STATIONS {
        return Err(refused(SheetBlendRefusal::Stations { count }));
    }
    let rising = shares.windows(2).all(|w| matches!(w, [a, b] if a < b));
    if rising && shares.first() == Some(&0.0) && shares.last() == Some(&1.0) {
        Ok(())
    } else {
        Err(refused(SheetBlendRefusal::Shares))
    }
}

/// The normal part of the surface's mixed second derivative along the unit tangents `w` and
/// `g` at `uv`, read on `sides`: how fast its normal turns along `w` as seen along `g`.
fn second_form(
    surface: &Surface,
    uv: Point2,
    sides: [Approach; 2],
    w: Vec3,
    g: Vec3,
) -> Result<Vec3, SheetBlendError> {
    let j = surface.jet::<2>(uv, sides);
    let at = |i: usize, k: usize| j.get(i, k).ok_or(why("a surface jet's partial"));
    let (su, sv) = (at(1, 0)?, at(0, 1)?);
    let n = unit(su.cross(sv))?;
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = a * c - b * b;
    if det.is_nan() || det <= 0.0 {
        return Err(refused(SheetBlendRefusal::NoSupport));
    }
    let uv_of = |d: Vec3| {
        (
            (c * d.dot(su) - b * d.dot(sv)) / det,
            (a * d.dot(sv) - b * d.dot(su)) / det,
        )
    };
    let ((u1, v1), (u2, v2)) = (uv_of(w), uv_of(g));
    let mixed = at(2, 0)? * (u1 * u2) + at(1, 1)? * (u1 * v2 + u2 * v1) + at(0, 2)? * (v1 * v2);
    Ok(n * n.dot(mixed))
}
