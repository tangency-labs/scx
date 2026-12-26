// Written for solidcorex. Apache-2.0.
//! The gap one of two crossing flats leaves on a ball: a lens ([`super::lens`]) between the ball
//! and the other flat, with the ball's seam or its poles in it.
//!
//! The pin takes the whole sphere, run on to its poles, less the ball's face, cuts it with the
//! other flat's plane run on, and keeps the piece on the gap's edges (`ext_surface_rebuild`,
//! `trim_patches`); the sphere's seam and poles come with that piece. So here, exactly:
//!
//! 1. The other flat's circle runs on over the gap, from the one junction to the other.
//! 2. The gap is what lies past the deleted flat's plane and short of the other's. The seam's
//!    meridian, from pole to pole, is cut where the old seam ends on the gap and where it meets
//!    the circle, and the stretches in the gap are new pieces of the seam. A face with no seam
//!    whose gap holds a pole takes the sphere's own meridian, or the one in the middle of the turn
//!    the face leaves open, as [`super::across_seam::rest_of_ball`] does.
//! 3. The ball's loop is read again: what is left of it, the circle's pieces, and each stretch of
//!    the seam once each way, with a collapsed edge at each pole passed. It may come apart into
//!    the seam's loop and the circle.
//!
//! The new edges are joined to the old ones on the same curves by the heal. A lens with neither
//! seam nor pole in the gap is [`super::lens`]'s, as is one the ball draws back from (a notch).
//! What cannot be told is refused before anything is planned: a seam's end within the tolerance
//! of the circle but not on it, seams on more than one meridian, a stretch another edge of the
//! face crosses.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, EdgeUse, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::Boundary;
use scx_surface::{Plane, Surface, recognize};

use super::{Ins, NewLoop, Plan, Run, nth, out_reversed, planned_reach};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

const TURN: f64 = core::f64::consts::TAU;

/// What [`close`] made of a lens.
pub(super) enum Closed {
    /// Not this module's: no ball between two flats, or nothing of its seam in the gap.
    Other,
    /// The ball's seam and the gap cannot be told apart from a tie.
    Tie,
    /// Planned: the box of what it adds.
    Patch(Extent3d),
}

/// A stretch of the ball's loop off the gap: its uses' places in order, and its ends.
struct Kept {
    at: Vec<usize>,
    from: VertexId,
    to: VertexId,
}

/// Where a new edge ends: at a vertex of the body, or at a new one, by its place among them.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Node {
    Old(VertexId),
    New(usize),
}

/// A piece of a new edge the way the ball's loop runs along the circle, or up the meridian.
struct Piece {
    ivl: Extent1d,
    sense: Sense,
    from: Node,
    to: Node,
}

/// Where a stretch of the seam touches the circle, off every vertex.
struct Touch {
    node: Node,
    /// The parts of the stretch below and above it, by place.
    below: usize,
    above: usize,
    /// Whether the circle is to the left of the seam as it runs up, seen from outside the ball.
    left: bool,
}

/// One directed use of the ball's new loops.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Step {
    Kept(usize),
    Rim(usize),
    Seam(usize, bool),
}

/// A plane's height, `way` times it positive on the side the gap is on.
struct Side {
    o: Point3,
    n: Vec3,
    way: f64,
}

impl Side {
    fn of(p: &Plane) -> Self {
        Self {
            o: p.frame().origin(),
            n: p.frame().z().as_vec(),
            way: 1.0,
        }
    }

    fn height(&self, p: Point3) -> f64 {
        (p - self.o).dot(self.n) * self.way
    }

    /// How far `p`, a point of the ball, is past the plane's circle, along the ball: the height says
    /// little of it beside a small cap.
    fn off(&self, p: Point3, ball: &Round) -> f64 {
        let (n, v) = (self.n * self.way, p - ball.o);
        let r = ball.radius.mm();
        let to = fmath::acos(((self.o - ball.o).dot(n) / r).clamp(-1.0, 1.0));
        r * (to - fmath::atan2(n.cross(v).length(), n.dot(v)))
    }

    /// The heights along `c`: `a + h cos(t - t0)`.
    fn along(&self, c: &Curve, k: &Circle) -> (f64, f64, f64) {
        let a = self.height(k.frame().origin());
        let quarter = 0.25 * TURN;
        let (x, y) = (
            self.height(c.point(0.0)) - a,
            self.height(c.point(quarter)) - a,
        );
        (a, fmath::hypot(x, y), fmath::atan2(y, x))
    }
}

/// Edge `e`'s circle, interval and ends.
fn arc(body: &Brep, e: EdgeId) -> Option<(Curve, Circle, Extent1d, [VertexId; 2])> {
    let edge = body.edge(e)?;
    match edge.shape() {
        EdgeShape::Curve {
            curve: c @ Curve::Circle(k),
            interval,
        } => Some((c.clone(), *k, *interval, edge.geometry().ends)),
        _ => None,
    }
}

/// The start and end of a use.
fn ends(body: &Brep, u: &EdgeUse) -> Option<[VertexId; 2]> {
    let g = body.edge(u.edge)?.geometry();
    Some([g.end(u.sense.reversed()), g.end(u.sense)])
}

fn collapsed(body: &Brep, e: EdgeId) -> bool {
    body.edge(e)
        .is_some_and(|e| matches!(e.shape(), EdgeShape::Collapsed))
}

/// `t` moved by whole turns to the first place at or past `lo`, a hair before it counted as on it.
fn from_on(t: f64, lo: f64) -> f64 {
    let past = (t - lo).rem_euclid(TURN);
    if TURN - past < 1e-9 { lo } else { lo + past }
}

/// The sphere a face lies on whole: its own surface, or the one its net is proved to be within the
/// zone, with the surface's own poles, south first, and the way its natural normal faces.
#[derive(Clone, Copy)]
struct Round {
    o: Point3,
    radius: Length,
    poles: [Point3; 2],
    sense: Sense,
    /// The middle of the surface's range in `v`, and where a net's range in `u` starts.
    mid: f64,
    start: f64,
}

/// [`Round`] of face `f`; `None` where it is on no sphere, or on a net that is no whole one: closed
/// in `u`, a pole at each end of `v`, the two opposite.
fn round(work: &mut Work<'_, '_>, f: FaceId) -> Result<Option<Round>, LocalError> {
    let Some(face) = work.body.face(f) else {
        return Ok(None);
    };
    let surface = face.surface();
    let (ball, over) = match surface {
        Surface::Sphere(s) => (
            *s,
            Extent2d::from_corners(Point2::ORIGIN, Point2::new(1.0, 1.0))
                .ok_or(LocalDefect::NoBox)?,
        ),
        Surface::Nurbs(net) => {
            let over = net.domain();
            let (a, b) = (over.min(), over.max());
            let mid = 0.5 * (a.y + b.y);
            let turn = surface
                .point(Point2::new(a.x, mid))
                .distance(surface.point(Point2::new(b.x, mid)));
            let ends = [Boundary::VMin, Boundary::VMax];
            if turn > work.tol || !ends.into_iter().all(|e| surface.collapsed_side(e)) {
                return Ok(None);
            }
            let Some(zone) = Accuracy::new(work.res.zone()) else {
                return Ok(None);
            };
            let found = recognize(surface, &over, zone, work.budget, work.stop)
                .map_err(LocalDefect::Surface)?
                .filter(|r| r.side_holds(over, || face.uv_enclosure()));
            match found.map(|r| r.surface) {
                Some(Surface::Sphere(s)) => (s, over),
                _ => return Ok(None),
            }
        }
        _ => return Ok(None),
    };
    let o = ball.frame().origin();
    let poles = if let Surface::Sphere(s) = surface {
        s.poles().map(|p| p.point)
    } else {
        [over.y_min(), over.y_max()].map(|v| surface.point(Point2::new(over.x_min(), v)))
    };
    let across = (poles[0] - o) + (poles[1] - o);
    Ok((across.length() <= work.tol).then_some(Round {
        o,
        radius: ball.radius(),
        poles,
        sense: ball.sense(),
        mid: 0.5 * (over.y_min() + over.y_max()),
        start: over.x_min(),
    }))
}

/// The ball's face round the gap, as read from the body.
struct Ball<'a> {
    face: FaceId,
    lp: usize,
    on: Round,
    uses: &'a [EdgeUse],
    /// The gap's uses, by place, and those written anew with it ([`Ball::take`]).
    gap: BTreeSet<usize>,
    /// How many of them are the gap's own.
    own: usize,
    /// The spokes written anew.
    spent: BTreeSet<EdgeId>,
    kept: Vec<Kept>,
    /// The parts of a pole beside the gap, taken off with it, by the pole's vertex.
    parts: BTreeMap<VertexId, Vec<EdgeId>>,
    /// The junctions the circle runs on from and to, the way the loop runs.
    ends: [VertexId; 2],
}

impl Ball<'_> {
    /// Spoke `u` given up at the circle's start (`end` 0) or end (1): the circle is written anew
    /// from, or to, its far vertex `v`.
    fn take(&mut self, u: &EdgeUse, end: usize, v: VertexId) {
        self.spent.insert(u.edge);
        let Some(at) = self.uses.iter().position(|x| x.edge == u.edge) else {
            return;
        };
        self.gap.insert(at);
        if let Some(e) = self.ends.get_mut(end) {
            *e = v;
        }
        for k in &mut self.kept {
            if end == 0 && k.at.last() == Some(&at) {
                k.at.pop();
                k.to = v;
            } else if end == 1 && k.at.first() == Some(&at) {
                k.at.remove(0);
                k.from = v;
            }
        }
        self.kept.retain(|k| !k.at.is_empty());
    }
}

/// Reads the ball's run; `None` where it is not on one loop, or has no such junctions.
fn ball<'a>(body: &'a Brep, r: &Run, on: Round, other: FaceId) -> Option<Ball<'a>> {
    let lp = r.bounds.first()?.lp;
    if r.bounds.iter().any(|b| b.lp != lp) {
        return None;
    }
    let uses = &body.face(r.face)?.record().loops.get(lp)?.uses[..];
    let n = uses.len();
    let gap: BTreeSet<usize> = r.bounds.iter().map(|b| b.pos).collect();
    let mut kept = Vec::new();
    let mut parts: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for s in (0..n).filter(|s| !gap.contains(s) && gap.contains(&((s + n - 1) % n))) {
        let mut at: Vec<usize> = (0..n)
            .map(|k| (s + k) % n)
            .take_while(|k| !gap.contains(k))
            .collect();
        for last in [false, true] {
            while let Some(&k) = if last { at.last() } else { at.first() } {
                let e = uses.get(k)?.edge;
                if !collapsed(body, e) {
                    break;
                }
                parts
                    .entry(body.edge(e)?.geometry().ends[0])
                    .or_default()
                    .push(e);
                at.remove(if last { at.len() - 1 } else { 0 });
            }
        }
        if let (Some(&a), Some(&b)) = (at.first(), at.last()) {
            let (from, to) = (ends(body, uses.get(a)?)?[0], ends(body, uses.get(b)?)?[1]);
            kept.push(Kept { at, from, to });
        }
    }
    // A junction's spoke lies between the ball and the other flat.
    let spoke = |u: &EdgeUse| {
        body.edge(u.edge)
            .is_some_and(|e| e.fins().any(|f| f.face == other))
    };
    let mut at = [None; 2];
    let joints: BTreeSet<VertexId> = r
        .bounds
        .first()
        .map(|b| b.from)
        .into_iter()
        .chain(r.bounds.last().map(|b| b.to))
        .collect();
    for u in (0..n)
        .filter(|k| !gap.contains(k))
        .filter_map(|k| uses.get(k))
    {
        if spoke(u) {
            let [from, to] = ends(body, u)?;
            for (slot, v) in at.iter_mut().zip([to, from]) {
                if joints.contains(&v) && slot.replace(v).is_some_and(|w| w != v) {
                    return None;
                }
            }
        }
    }
    let [Some(a), Some(b)] = at else { return None };
    (a != b && joints.len() == 2).then_some(Ball {
        face: r.face,
        lp,
        on,
        uses,
        own: gap.len(),
        spent: BTreeSet::new(),
        gap,
        kept,
        parts,
        ends: [a, b],
    })
}

/// The spoke of `b` that ends (`end` 1) or starts (0) at its junction there.
fn spoke_at(body: &Brep, b: &Ball<'_>, other: FaceId, end: usize) -> Option<EdgeUse> {
    let v = *b.ends.get(1 - end)?;
    (0..b.uses.len())
        .filter(|k| !b.gap.contains(k))
        .filter_map(|k| b.uses.get(k))
        .find(|u| {
            ends(body, u).is_some_and(|x| x.get(end) == Some(&v))
                && body
                    .edge(u.edge)
                    .is_some_and(|e| e.fins().any(|f| f.face == other))
        })
        .cloned()
}

/// The meridian from pole to pole the ball's seam is on: the circle, and the half turn of it, the
/// south pole first or last.
struct Meridian {
    curve: Curve,
    circle: Circle,
    ivl: Extent1d,
    /// The pole at each end of `ivl`: 0 south, 1 north.
    poles: [usize; 2],
}

impl Meridian {
    fn new(curve: Curve, circle: Circle, poles: [Point3; 2], mid: f64, tol: f64) -> Option<Self> {
        let at = |p: Point3| {
            let foot = curve.invert(p, None).ok()?;
            (foot.foot().distance <= tol).then_some(foot.foot().at)
        };
        let [s, n] = [at(poles[0])?, at(poles[1])?];
        let (ds, dn) = ((mid - s).rem_euclid(TURN), (mid - n).rem_euclid(TURN));
        let (lo, first) = if ds < dn {
            (mid - ds, 0)
        } else {
            (mid - dn, 1)
        };
        let other = if first == 0 { n } else { s };
        let hi = from_on(other, lo);
        Some(Self {
            curve,
            circle,
            ivl: Extent1d::new(lo, hi).filter(|i| i.length() > 0.0)?,
            poles: [first, 1 - first],
        })
    }

    /// The parameter of `p` within the half turn, a hair past either end counted as on it.
    fn at(&self, p: Point3, tol: f64) -> Option<f64> {
        let foot = self.curve.invert(p, None).ok()?;
        if foot.foot().distance > tol {
            return None;
        }
        self.within(foot.foot().at)
    }

    fn within(&self, t: f64) -> Option<f64> {
        let (lo, hi) = (self.ivl.min(), self.ivl.max());
        let slack = 1e-6;
        let past = (t - lo + slack).rem_euclid(TURN) - slack;
        (lo + past <= hi + slack).then(|| (lo + past).clamp(lo, hi))
    }
}

/// The meridian of the ball's own seam; `Ok(None)` where the face has none, `Err` where its seams
/// are on more than one or on no meridian.
fn seam(body: &Brep, b: &Ball<'_>, tol: f64) -> Result<Option<Meridian>, ()> {
    let poles = b.on.poles;
    let mut found: Option<Meridian> = None;
    let face = body.face(b.face).ok_or(())?;
    for u in face.uses() {
        let e = u.edge();
        if collapsed(body, e.id()) || !e.fins().all(|f| f.face == b.face) {
            continue;
        }
        let (curve, circle, ivl, _) = arc(body, e.id()).ok_or(())?;
        let mid = curve.point(ivl.mid());
        if let Some(m) = &found {
            m.at(mid, tol).ok_or(())?;
        } else {
            found = Some(Meridian::new(curve, circle, poles, ivl.mid(), tol).ok_or(())?);
        }
    }
    Ok(found)
}

/// The old seam's edges on `m`: where each starts and ends, up the meridian, and its vertices.
/// `None` where one is not on it.
fn seam_parts(
    body: &Brep,
    b: &Ball<'_>,
    m: &Meridian,
    tol: f64,
) -> Option<Vec<[(f64, VertexId); 2]>> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for u in body.face(b.face)?.uses() {
        let e = u.edge();
        if collapsed(body, e.id()) || !e.fins().all(|f| f.face == b.face) || !seen.insert(e.id()) {
            continue;
        }
        let (curve, _, ivl, vs) = arc(body, e.id())?;
        let mid = m.at(curve.point(ivl.mid()), tol)?;
        let half = 0.5 * ivl.length();
        // The interval as stated, its middle told from the meridian: an end at a pole is no
        // nearer one end of the half turn than the other by its point.
        let ahead = m.at(curve.point(ivl.mid() + 0.25 * half), tol)? > mid;
        let (lo, hi) = if ahead {
            (vs[0], vs[1])
        } else {
            (vs[1], vs[0])
        };
        out.push([(mid - half, lo), (mid + half, hi)]);
    }
    Some(out)
}

/// Whether no edge of the ball's face but its seam, the gap's own and the other flat's crosses
/// `m` over `ivl`.
fn clear(body: &Brep, b: &Ball<'_>, other: FaceId, m: &Meridian, ivl: Extent1d) -> bool {
    let Some(face) = body.face(b.face) else {
        return false;
    };
    let gap: BTreeSet<EdgeId> = b
        .gap
        .iter()
        .filter_map(|&k| b.uses.get(k))
        .map(|u| u.edge)
        .collect();
    face.uses().all(|u| {
        let e = u.edge();
        if gap.contains(&e.id())
            || collapsed(body, e.id())
            || e.fins().all(|f| f.face == b.face)
            || e.fins().any(|f| f.face == other)
        {
            return true;
        }
        let Some((c, k, over, _)) = arc(body, e.id()) else {
            return false;
        };
        let plane = Side {
            o: k.frame().origin(),
            n: k.frame().z().as_vec(),
            way: 1.0,
        };
        crossings(&plane, m, None)
            .into_iter()
            .filter(|t| ivl.min() < *t && *t < ivl.max())
            .all(|t| {
                c.invert(m.curve.point(t), None)
                    .is_ok_and(|f| from_on(f.foot().at, over.min()) > over.max())
            })
    })
}

/// The meridian a face with no seam takes: the sphere's own where the face leaves it open, else
/// the one in the middle of the turn it leaves.
fn new_seam(body: &Brep, b: &Ball<'_>, tol: f64) -> Option<Meridian> {
    let uv = body.face(b.face)?.record().uv_extent()?;
    let surface = body.face(b.face)?.surface();
    let (lo, hi) = (uv.x_min(), uv.x_max());
    let u = if let Some(turn) = surface.domain().u.period() {
        let own = (hi / turn).ceil() * turn;
        if own <= lo + turn {
            own
        } else {
            0.5 * (hi + lo + turn)
        }
    } else {
        // A net is closed at the ends of its own range alone.
        b.on.start
    };
    let poles = b.on.poles;
    let o = b.on.o;
    let axis = (poles[1] - poles[0]).normalized()?.as_vec();
    let out = surface.point(Point2::new(u, b.on.mid)) - o;
    let frame = Frame::new(o, out.cross(axis), out)?;
    let circle = Circle::new(frame, b.on.radius, Sense::Forward).ok()?;
    Meridian::new(Curve::Circle(circle), circle, poles, 0.0, tol)
}

/// The places on `m` where it crosses the plane; none where it passes the plane's circle on `ball`
/// by no more than `tol` (a touch).
fn crossings(s: &Side, m: &Meridian, touch: Option<(&Round, f64)>) -> Vec<f64> {
    let (a, h, t0) = s.along(&m.curve, &m.circle);
    if h <= a.abs() {
        return Vec::new();
    }
    if let Some((ball, tol)) = touch {
        let far = if a > 0.0 { t0 + 0.5 * TURN } else { t0 };
        if s.off(m.curve.point(far), ball).abs() <= tol {
            return Vec::new();
        }
    }
    let half = fmath::acos((-a / h).clamp(-1.0, 1.0));
    let mut out: Vec<f64> = [t0 - half, t0 + half]
        .into_iter()
        .filter_map(|t| m.within(t))
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// The place on `m` where it touches the plane's circle on `ball`: comes within `tol` of it, or
/// passes it by no more, and turns back.
fn touch(s: &Side, m: &Meridian, ball: &Round, tol: f64) -> Option<f64> {
    let (a, _, t0) = s.along(&m.curve, &m.circle);
    let far = if a > 0.0 { t0 + 0.5 * TURN } else { t0 };
    (s.off(m.curve.point(far), ball).abs() <= tol)
        .then(|| m.within(far))
        .flatten()
}

/// The point `far` along edge `e` from its end at `v`, `None` where it is no circle.
fn beside(body: &Brep, e: EdgeId, v: VertexId, from_start: bool, far: f64) -> Option<Point3> {
    let (c, _, i, ends) = arc(body, e)?;
    let [lo, hi] = ends;
    ((if from_start { lo } else { hi }) == v).then(|| {
        let step = far.min(0.25 * i.length());
        c.point(if from_start {
            i.min() + step
        } else {
            i.max() - step
        })
    })
}

impl Ball<'_> {
    /// Parts the kept stretch that goes through `v` where the seam up or down the ball from there,
    /// by way of the point `seam` beside it, lies in the face: between the use that comes in to
    /// `v` and the one that goes out. `false` where that is not told.
    fn part(&mut self, body: &Brep, v: VertexId, seam: Point3) -> bool {
        let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
            return false;
        };
        let Some(up) = ((at - self.on.o) * self.on.sense.sign()).normalized() else {
            return false;
        };
        let up = up.as_vec();
        let far = (seam - at).length() / self.on.radius.mm();
        let Some(x) = (seam - at - up * (seam - at).dot(up)).normalized() else {
            return false;
        };
        let (x, y) = (x.as_vec(), up.cross(x.as_vec()));
        // Turned from the new seam, anticlockwise about the way out of the face, in (0, a turn).
        let turned = |p: Point3| fmath::atan2((p - at).dot(y), (p - at).dot(x)).rem_euclid(TURN);
        let mut found = None;
        for (k, kept) in self.kept.iter().enumerate() {
            for (j, pair) in kept.at.windows(2).enumerate() {
                let [a, b] = pair else { continue };
                let (Some(a), Some(b)) = (self.uses.get(*a), self.uses.get(*b)) else {
                    return false;
                };
                if ends(body, a).map(|x| x[1]) != Some(v) {
                    continue;
                }
                let (Some(come), Some(go)) = (
                    beside(body, a.edge, v, a.sense == Sense::Reversed, far),
                    beside(body, b.edge, v, b.sense == Sense::Forward, far),
                ) else {
                    return false;
                };
                let (come, go) = (turned(come), turned(go));
                let hair = 1e-9;
                if [come, go].into_iter().any(|t| t < hair || TURN - t < hair) {
                    return false;
                }
                // The face lies from the way out round to the way in, over the seam.
                if come < go && found.replace((k, j + 1)).is_some() {
                    return false;
                }
            }
        }
        let Some((k, j)) = found else { return false };
        let Some(kept) = self.kept.get_mut(k) else {
            return false;
        };
        let rest = kept.at.split_off(j);
        let to = std::mem::replace(&mut kept.to, v);
        self.kept.insert(
            k + 1,
            Kept {
                at: rest,
                from: v,
                to,
            },
        );
        true
    }
}

/// Whether a pole of a ball among `runs` stands past the one deleted flat and short of every other
/// flat round it: no closure but [`close`] puts one back. The ball may be in several faces, as a
/// NURBS one cut twice is.
pub(super) fn holds_pole(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
) -> Result<bool, LocalError> {
    let body = work.body;
    let [gone] = faces else { return Ok(false) };
    // A plane with its side that is out of the solid.
    let flat = |f: FaceId| -> Result<Option<Side>, LocalError> {
        let Some(Surface::Plane(p)) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let mut s = Side::of(p);
        s.way = if out_reversed(body, f)? { -1.0 } else { 1.0 };
        Ok(Some(s))
    };
    let Some(past) = flat(*gone)? else {
        return Ok(false);
    };
    let around: BTreeSet<FaceId> = runs.iter().map(|r| r.face).collect();
    let mut ball: Option<(FaceId, Round)> = None;
    let tol = work.tol;
    let mut others = Vec::new();
    for f in around {
        if let Some(s) = flat(f)? {
            others.push(s);
            continue;
        }
        let Some(on) = round(work, f)? else {
            return Ok(false);
        };
        match &ball {
            None => ball = Some((f, on)),
            Some((_, b))
                if b.o.distance(on.o) <= tol
                    && (b.radius.mm() - on.radius.mm()).abs() <= tol
                    && b.sense == on.sense => {}
            Some(_) => return Ok(false),
        }
    }
    let Some((f, on)) = ball else {
        return Ok(false);
    };
    // Out of the solid is into the ball where the ball is a hollow.
    let way = if (on.sense == Sense::Reversed) == out_reversed(body, f)? {
        1.0
    } else {
        -1.0
    };
    Ok(on.poles.into_iter().any(|p| {
        let off = |s: &Side| {
            let s = Side {
                way: s.way * way,
                ..*s
            };
            s.off(p, &on)
        };
        off(&past) > tol && others.iter().all(|s| off(s) < -tol)
    }))
}

/// Plans the closure (module docs) of the lens `runs` left by the deleted face.
#[allow(clippy::too_many_lines)]
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Closed, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let ([gone], [r0, r1]) = (faces, runs) else {
        return Ok(Closed::Other);
    };
    let on = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let (br, pr, plane) = match (on(r0.face), on(r1.face)) {
        (_, Some(Surface::Plane(p))) => (r0, r1, *p),
        (Some(Surface::Plane(p)), _) => (r1, r0, *p),
        _ => return Ok(Closed::Other),
    };
    let Some(Surface::Plane(deleted)) = on(*gone) else {
        return Ok(Closed::Other);
    };
    let Some(ball_on) = round(work, br.face)? else {
        return Ok(Closed::Other);
    };
    let Some(mut b) = ball(body, br, ball_on, pr.face) else {
        return Ok(Closed::Other);
    };
    let (Some(first), Some(last)) = (
        spoke_at(body, &b, pr.face, 1),
        spoke_at(body, &b, pr.face, 0),
    ) else {
        return Ok(Closed::Other);
    };
    let Some((rim, _, old, _)) = arc(body, first.edge) else {
        return Ok(Closed::Other);
    };
    let place = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };

    // The gap's side of each plane: past the deleted flat's from the circle that stays, on the
    // side of the other's where the gap's arc on the ball is.
    let (mut past, mut short) = (Side::of(deleted), Side::of(&plane));
    past.way = -past.height(rim.point(old.mid())).signum();
    let mut arcs = Vec::new();
    for &k in &b.gap {
        let u = nth(b.uses, k)?;
        let Some((c, _, i, _)) = arc(body, u.edge) else {
            return Ok(Closed::Other);
        };
        let p = c.point(i.mid());
        arcs.push((short.height(p), p, c, i, u.sense));
    }
    let Some((h, p, c, i, sense)) = arcs
        .iter()
        .max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))
        .cloned()
    else {
        return Ok(Closed::Other);
    };
    short.way = h.signum();
    // The face lies to the left of its loop: over the arc, the gap must lie to the right.
    let along = c.jet::<1>(i.mid(), Approach::Above).d[0] * sense.sign();
    let out = (p - ball_on.o) * ball_on.sense.sign();
    if past.n.dot(out.cross(along)) * past.way >= 0.0 {
        return Ok(Closed::Other);
    }

    // The circle on over the gap, from the end of the one spoke to the start of the other.
    let mut t0 = match first.sense {
        Sense::Forward => old.max(),
        Sense::Reversed => old.min(),
    };
    let there = place(b.ends[1])?;
    let t1 = if last.edge == first.edge {
        match last.sense {
            Sense::Forward => old.min(),
            Sense::Reversed => old.max(),
        }
    } else {
        let foot = work.foot_on(&rim, there)?;
        if foot.foot().distance > tol {
            return Ok(Closed::Other);
        }
        foot.foot().at
    };
    let way = first.sense.sign();
    // Along the way the loop runs, from 0.
    let mut whole = ((t1 - t0) * way).rem_euclid(TURN);
    if past.height(rim.point(t0 + way * 0.5 * whole)) <= 0.0 {
        return Ok(Closed::Other);
    }

    // The seam touches the circle where the two pass each other by no more than the coincidence, as
    // where the flat alone cuts the ball (PF8530); farther it crosses it twice or not at all.
    let far = ball_on
        .o
        .x
        .abs()
        .max(ball_on.o.y.abs())
        .max(ball_on.o.z.abs())
        + ball_on.radius.mm();
    let reach = body.resolution().contact().mm() + rounding_of_copies(far).mm();
    // The seam's meridian, and the poles in the gap.
    let poles = ball_on.poles;
    let in_gap = poles.map(|p| past.off(p, &ball_on) > tol && short.off(p, &ball_on) > -tol);
    let meridian = match seam(body, &b, tol) {
        Err(()) => return Ok(Closed::Tie),
        Ok(Some(m)) => Some(m),
        Ok(None) if in_gap.contains(&true) || !b.parts.is_empty() => {
            let one = body
                .face(b.face)
                .is_some_and(|f| f.record().loops.len() == 1);
            let Some(m) = new_seam(body, &b, tol).filter(|_| one) else {
                return Ok(Closed::Tie);
            };
            Some(m)
        }
        Ok(None) => None,
    };
    let radius = ball_on.radius.mm();
    let mut fresh: Vec<Point3> = Vec::new();
    // Where the poles are: a vertex of the body on the gap's rim, or a new one.
    let mut pole_node: [Option<Node>; 2] = [None; 2];
    for (k, at) in poles.iter().enumerate() {
        for v in b.parts.keys() {
            if place(*v)?.distance(*at) < place(*v)?.distance(*nth(&poles, 1 - k)?)
                && let Some(x) = pole_node.get_mut(k)
            {
                *x = Some(Node::Old(*v));
            }
        }
        if pole_node.get(k) == Some(&None)
            && in_gap.get(k) == Some(&true)
            && let Some(x) = pole_node.get_mut(k)
        {
            *x = Some(Node::New(fresh.len()));
            fresh.push(*at);
        }
    }
    // The stretches of the seam the face lacks: from a pole in the gap, or from where the old seam
    // ends on it, to the next pole, seam's end or the circle. A face may lack its seam past the
    // gap too, where it was in two parts there, so a stretch may run on over the old face and end
    // on the circle's old arc.
    let mut stretches: Vec<(Extent1d, [Node; 2])> = Vec::new();
    let mut cuts: Vec<(f64, Node)> = Vec::new();
    let mut outer: BTreeSet<usize> = BTreeSet::new();
    if let Some(m) = &meridian {
        let Some(old_seam) = seam_parts(body, &b, m, tol) else {
            return Ok(Closed::Tie);
        };
        let stops: BTreeSet<VertexId> = b.kept.iter().flat_map(|k| [k.from, k.to]).collect();
        let mut marks: Vec<(f64, Option<Node>)> = Vec::new();
        for (t, k) in [m.ivl.min(), m.ivl.max()].into_iter().zip(m.poles) {
            marks.push((t, pole_node.get(k).copied().flatten()));
        }
        for (t, v) in old_seam.iter().flatten() {
            let n = Some(Node::Old(*v));
            if !marks
                .iter()
                .any(|x| (x.0 - t).abs() * radius <= tol && (x.1 == n || x.1.is_none()))
            {
                marks.push((*t, n));
            }
        }
        for t in crossings(&short, m, Some((&ball_on, reach))) {
            let p = m.curve.point(t);
            let near = marks
                .iter()
                .find(|x| x.1.is_some() && (x.0 - t).abs() * radius <= tol)
                .and_then(|x| x.1);
            let vertex = b
                .uses
                .iter()
                .filter_map(|u| ends(body, u))
                .flatten()
                .find(|v| {
                    body.vertex(*v)
                        .is_some_and(|v| v.point().distance(p) <= tol)
                });
            match (near, vertex) {
                // The seam's end on the gap within the tolerance of the circle but not on it.
                (Some(Node::Old(v)), None) if !b.parts.contains_key(&v) => {
                    return Ok(Closed::Tie);
                }
                (Some(_), _) => {}
                (None, Some(v)) => {
                    let n = Some(Node::Old(v));
                    match marks.iter_mut().find(|x| (x.0 - t).abs() * radius <= tol) {
                        Some(x) => x.1 = n,
                        None => marks.push((t, n)),
                    }
                }
                (None, None) => {
                    if past.height(p) < 0.0 {
                        outer.insert(fresh.len());
                    }
                    marks.push((t, Some(Node::New(fresh.len()))));
                    fresh.push(p);
                }
            }
        }
        marks.sort_by(|x, y| x.0.total_cmp(&y.0));
        let gap_pole = |n: Option<Node>| n.is_some() && pole_node.contains(&n);
        let stop = |n: Option<Node>| matches!(n, Some(Node::Old(v)) if stops.contains(&v));
        for pair in marks.windows(2) {
            let [x, y] = pair else { continue };
            let t = 0.5 * (x.0 + y.0);
            let there = old_seam.iter().any(|[a, b]| a.0 < t && t < b.0);
            let needed = [x.1, y.1].into_iter().any(|n| gap_pole(n) || stop(n));
            if (y.0 - x.0) * radius <= tol
                || there
                || !needed
                || short.off(m.curve.point(t), &ball_on) <= -tol
            {
                continue;
            }
            let (Some(from), Some(to)) = (x.1, y.1) else {
                return Ok(Closed::Tie);
            };
            let ivl = Extent1d::new(x.0, y.0).ok_or(LocalDefect::Boundary)?;
            if !clear(body, &b, pr.face, m, ivl) {
                return Ok(Closed::Tie);
            }
            // It ends where the ball's loop can take it: at a stretch's end, or inside one.
            for (n, t, way) in [(from, x.0, 1.0), (to, y.0, -1.0)] {
                let Node::Old(v) = n else { continue };
                if !gap_pole(Some(n)) && !stop(Some(n)) && !b.ends.contains(&v) {
                    let step = (0.25 * ivl.length()).min(0.05);
                    if !b.part(body, v, m.curve.point(t + way * step)) {
                        return Ok(Closed::Tie);
                    }
                }
            }
            stretches.push((ivl, [from, to]));
        }
    }
    // Where a stretch touches the circle it is parted at one vertex, as the seam is where a cut
    // touches it: the circle is on one side of it there, and only that way along it turns off
    // round the circle. An end of the stretch that is a vertex of the circle is that vertex.
    let on_circle = |n: Node| match n {
        Node::Old(v) if !pole_node.contains(&Some(n)) => {
            b.ends.contains(&v)
                || b.uses.iter().any(|u| {
                    ends(body, u).is_some_and(|e| e.contains(&v))
                        && body
                            .edge(u.edge)
                            .is_some_and(|e| e.fins().any(|f| f.face == pr.face))
                })
        }
        _ => pole_node
            .iter()
            .zip(&poles)
            .any(|(x, p)| *x == Some(n) && short.off(*p, &ball_on).abs() <= tol),
    };
    let mut touched: Option<Touch> = None;
    if let Some(m) = &meridian
        && let Some(t) = touch(&short, m, &ball_on, reach)
        && let Some(k) = stretches
            .iter()
            .position(|s| s.0.min() < t && t < s.0.max())
        && let Some(&(ivl, [from, to])) = stretches.get(k)
        && !on_circle(from)
        && !on_circle(to)
    {
        // Midway between the two, so that neither misses it by more than half the tolerance.
        let seam = m.curve.point(t);
        let foot = work.foot_on(&rim, seam)?.foot().at;
        let at = seam + (rim.point(foot) - seam) * 0.5;
        for v in b.uses.iter().filter_map(|u| ends(body, u)).flatten() {
            if place(v)?.distance(at) <= tol {
                return Ok(Closed::Tie);
            }
        }
        let node = Node::New(fresh.len());
        if past.height(at) < 0.0 {
            outer.insert(fresh.len());
        }
        fresh.push(at);
        let up = m.curve.jet::<1>(t, Approach::Above).d[0];
        let left = ((at - ball_on.o) * ball_on.sense.sign()).cross(up);
        let (lo, hi) = (
            Extent1d::new(ivl.min(), t).ok_or(LocalDefect::Boundary)?,
            Extent1d::new(t, ivl.max()).ok_or(LocalDefect::Boundary)?,
        );
        if let Some(s) = stretches.get_mut(k) {
            *s = (lo, [from, node]);
        }
        touched = Some(Touch {
            node,
            below: k,
            above: stretches.len(),
            left: short.n.dot(left) * short.way < 0.0,
        });
        stretches.push((hi, [node, to]));
    }
    // A spoke a stretch ends on is written anew with the circle over the gap.
    let ended: BTreeSet<Node> = stretches.iter().flat_map(|s| s.1).collect();
    for i in outer {
        if !ended.contains(&Node::New(i)) {
            continue;
        }
        let at = work.foot_on(&rim, *nth(&fresh, i)?)?.foot().at;
        let from = (at - t0) * way;
        if from.rem_euclid(TURN) < whole {
            continue;
        }
        let back = (-from).rem_euclid(TURN);
        let on = (from - whole).rem_euclid(TURN);
        let length = |u: &EdgeUse| arc(body, u.edge).map_or(0.0, |a| a.2.length());
        if back <= length(&first) && !b.spent.contains(&first.edge) {
            let Some(v) = ends(body, &first) else {
                return Ok(Closed::Tie);
            };
            t0 -= way * length(&first);
            whole += length(&first);
            b.take(&first, 0, v[0]);
        } else if on <= length(&last) && !b.spent.contains(&last.edge) {
            let Some(v) = ends(body, &last) else {
                return Ok(Closed::Tie);
            };
            whole += length(&last);
            b.take(&last, 1, v[1]);
        } else {
            return Ok(Closed::Tie);
        }
    }
    if !b.spent.is_empty() {
        let lp = nth(&pr.bounds, 0)?.lp;
        let flat = body.face(pr.face).ok_or_else(|| absent(pr.face.into()))?;
        let its = &nth(&flat.record().loops, lp)?.uses;
        if !b.spent.iter().all(|e| its.iter().any(|u| u.edge == *e)) {
            return Ok(Closed::Tie);
        }
        whole = whole.min(TURN);
    }
    // The circle is cut where a stretch ends on it and where it goes through a pole.
    let mut on_rim: BTreeSet<Node> = stretches.iter().flat_map(|s| s.1).collect();
    on_rim.extend(
        pole_node
            .iter()
            .zip(&poles)
            .filter(|(_, p)| short.off(**p, &ball_on).abs() <= tol && past.off(**p, &ball_on) > tol)
            .filter_map(|(n, _)| *n),
    );
    for n in on_rim {
        let p = match n {
            Node::Old(v) if v == b.ends[0] => {
                cuts.push((0.0, n));
                continue;
            }
            Node::Old(v) if v == b.ends[1] => {
                cuts.push((whole, n));
                continue;
            }
            Node::Old(_) => continue,
            Node::New(i) => *nth(&fresh, i)?,
        };
        let foot = work.foot_on(&rim, p)?;
        if foot.foot().distance <= tol {
            let s = ((foot.foot().at - t0) * way).rem_euclid(TURN);
            if s > whole {
                return Ok(Closed::Tie);
            }
            cuts.push((s, n));
        }
    }
    cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
    if stretches.is_empty()
        && cuts.is_empty()
        && first.edge != last.edge
        && b.kept.len() == 1
        && b.parts.is_empty()
        && pole_node == [None; 2]
    {
        return Ok(Closed::Other);
    }

    // The circle's pieces: none where a cut stands at an end.
    let mut rims: Vec<Option<Piece>> = Vec::new();
    let mut at = (0.0, Node::Old(b.ends[0]));
    for next in cuts.iter().copied().chain([(whole, Node::Old(b.ends[1]))]) {
        rims.push(if next.0 > at.0 {
            let (x, y) = (t0 + way * at.0, t0 + way * next.0);
            let ivl = Extent1d::new(x.min(y), x.max(y)).ok_or(LocalDefect::Boundary)?;
            Some(Piece {
                ivl,
                sense: first.sense,
                from: at.1,
                to: next.1,
            })
        } else {
            None
        });
        at = next;
    }

    // Where two stretches start at one vertex the way round is not told.
    let starts: BTreeSet<VertexId> = b.kept.iter().map(|k| k.from).collect();
    if starts.len() != b.kept.len() {
        return Ok(Closed::Tie);
    }
    let Some(loops) = walk(&b, &rims, &stretches, &cuts, touched.as_ref()) else {
        return Ok(Closed::Tie);
    };
    // Every pole in the gap is passed: none is left inside the face with no seam to it.
    let passed: BTreeSet<Node> = stretches
        .iter()
        .flat_map(|s| s.1)
        .chain(cuts.iter().map(|c| c.1))
        .collect();
    if pole_node
        .iter()
        .zip(in_gap)
        .any(|(n, within)| within && n.is_none_or(|n| !passed.contains(&n)))
    {
        return Ok(Closed::Tie);
    }
    write(
        work,
        (&b, pr, *gone, limits),
        &Found {
            rim,
            rims,
            meridian,
            stretches,
            fresh,
            pole_node,
            loops,
            spokes: [first.edge, last.edge],
            way: first.sense,
        },
        plan,
    )?;
    // The cap past the deleted plane, all of it: its rim and what it reaches along the axes.
    let mut patch: Option<Extent3d> = None;
    let (_, _, c, ..) = nth(&arcs, 0)?;
    let round = work.held.curve(c, 0.0, TURN)?;
    let o = ball_on.o;
    let centre = work.held.point(o);
    let mut far = vec![round.min(), round.max()];
    for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
        for way in [-1.0, 1.0] {
            let p = centre + axis * (way * radius);
            if past.height(work.held.world(p)) > -tol {
                far.push(p);
            }
        }
    }
    if let Some(b) = Extent3d::hull(far) {
        patch = Some(b);
    }
    Ok(Closed::Patch(patch.ok_or(LocalDefect::NoBox)?))
}

/// The ball's new loops, each as the steps round it; `None` where they do not close.
fn walk(
    b: &Ball<'_>,
    rims: &[Option<Piece>],
    stretches: &[(Extent1d, [Node; 2])],
    cuts: &[(f64, Node)],
    touched: Option<&Touch>,
) -> Option<Vec<Vec<(Step, Node)>>> {
    let seam_from = |n: Node| {
        stretches.iter().enumerate().find_map(|(i, s)| {
            if s.1[0] == n {
                Some(Step::Seam(i, true))
            } else {
                (s.1[1] == n).then_some(Step::Seam(i, false))
            }
        })
    };
    let kept_from = |n: Node| {
        b.kept
            .iter()
            .position(|k| Node::Old(k.from) == n)
            .map(Step::Kept)
    };
    // The circle on from cut `i` (0 its start): over pieces of no length, by their cuts.
    let rim_from = |mut i: usize| loop {
        match rims.get(i) {
            Some(Some(_)) => return Some(Step::Rim(i)),
            Some(None) => i += 1,
            // Past its end: on to what was kept, or round again where the circle is all there is.
            None => {
                return kept_from(Node::Old(b.ends[1]))
                    .or_else(|| rims.iter().position(Option::is_some).map(Step::Rim));
            }
        }
    };
    let after = |s: Step| -> Option<(Node, Step)> {
        Some(match s {
            Step::Kept(k) => {
                let v = b.kept.get(k)?.to;
                let n = Node::Old(v);
                let next = if let Some(s) = seam_from(n) {
                    s
                } else if v == b.ends[0] {
                    rim_from(0)?
                } else {
                    kept_from(n)?
                };
                (n, next)
            }
            Step::Rim(i) => {
                let n = rims.get(i)?.as_ref()?.to;
                let next = match touched.filter(|t| t.node == n) {
                    Some(t) if t.left => Step::Seam(t.above, true),
                    Some(t) => Step::Seam(t.below, false),
                    None => seam_from(n).or_else(|| rim_from(i + 1))?,
                };
                (n, next)
            }
            Step::Seam(i, up) => {
                let n = *stretches.get(i)?.1.get(usize::from(up))?;
                let next = if let Some(t) = touched.filter(|t| t.node == n && t.left != up) {
                    Step::Seam(if up { t.above } else { t.below }, up)
                } else if let Some(k) = cuts.iter().position(|c| c.1 == n) {
                    rim_from(k + 1)?
                } else if let Some(k) = kept_from(n) {
                    k
                } else {
                    Step::Seam(i, !up)
                };
                (n, next)
            }
        })
    };
    let mut left: BTreeSet<Step> = (0..b.kept.len()).map(Step::Kept).collect();
    left.extend(
        rims.iter()
            .enumerate()
            .filter(|(_, r)| r.is_some())
            .map(|(i, _)| Step::Rim(i)),
    );
    left.extend((0..stretches.len()).flat_map(|i| [Step::Seam(i, true), Step::Seam(i, false)]));
    let mut loops = Vec::new();
    while let Some(&start) = left.iter().next() {
        let mut steps = Vec::new();
        let mut s = start;
        loop {
            if !left.remove(&s) {
                return None;
            }
            let (n, next) = after(s)?;
            steps.push((s, n));
            if next == start {
                break;
            }
            s = next;
        }
        loops.push(steps);
    }
    Some(loops)
}

/// All [`write`] puts into the plan.
struct Found {
    rim: Curve,
    rims: Vec<Option<Piece>>,
    meridian: Option<Meridian>,
    stretches: Vec<(Extent1d, [Node; 2])>,
    fresh: Vec<Point3>,
    pole_node: [Option<Node>; 2],
    loops: Vec<Vec<(Step, Node)>>,
    spokes: [EdgeId; 2],
    /// The way the ball's loop takes the first of them.
    way: Sense,
}

/// The closure put into `plan`.
fn write(
    work: &mut Work<'_, '_>,
    (b, pr, gone, limits): (&Ball<'_>, &Run, FaceId, &BTreeMap<FaceId, Length>),
    found: &Found,
    plan: &mut Plan,
) -> Result<(), LocalError> {
    let body = work.body;
    let any = b.ends[0];
    let mut slots: Vec<Vec<(usize, usize)>> = vec![Vec::new(); found.fresh.len()];
    let mut add = |plan: &mut Plan, curve: &Curve, ivl: Extent1d, ends: [Node; 2]| {
        let idx = plan.edges.len();
        for (slot, n) in ends.into_iter().enumerate() {
            if let Node::New(i) = n
                && let Some(s) = slots.get_mut(i)
            {
                s.push((idx, slot));
            }
        }
        let ends = ends.map(|n| match n {
            Node::Old(v) => v,
            Node::New(_) => any,
        });
        plan.edges.push((curve.clone(), ivl, ends));
        idx
    };
    let mut rims = Vec::with_capacity(found.rims.len());
    for r in &found.rims {
        rims.push(r.as_ref().map(|r| {
            let ends = match r.sense {
                Sense::Forward => [r.from, r.to],
                Sense::Reversed => [r.to, r.from],
            };
            (add(plan, &found.rim, r.ivl, ends), r.sense)
        }));
    }
    let mut seams = Vec::with_capacity(found.stretches.len());
    if let Some(m) = &found.meridian {
        for (ivl, ends) in &found.stretches {
            seams.push(add(plan, &m.curve, *ivl, *ends));
        }
    }
    let mut parts = b.parts.clone();
    let mut uses = |plan: &mut Plan, s: Step, n: Node| -> Result<Vec<(Ins, Sense)>, LocalError> {
        let mut out: Vec<(Ins, Sense)> = match s {
            Step::Kept(k) => nth(&b.kept, k)?
                .at
                .iter()
                .map(|&k| nth(b.uses, k).map(|u| (Ins::Old(u.edge), u.sense)))
                .collect::<Result<_, _>>()?,
            Step::Rim(i) => {
                let (e, sense) = nth(&rims, i)?.ok_or(LocalDefect::Boundary)?;
                vec![(Ins::New(e), sense)]
            }
            Step::Seam(i, up) => {
                let sense = if up { Sense::Forward } else { Sense::Reversed };
                vec![(Ins::New(*nth(&seams, i)?), sense)]
            }
        };
        if found.pole_node.contains(&Some(n)) {
            let old = match n {
                Node::Old(v) => parts.get_mut(&v).and_then(Vec::pop),
                Node::New(_) => None,
            };
            out.push(if let Some(e) = old {
                (Ins::Old(e), Sense::Forward)
            } else {
                // On whichever new edge ends there: a pole that needs another part has one.
                let point = |x: &Node| *x == n;
                let on = found
                    .stretches
                    .iter()
                    .zip(&seams)
                    .find_map(|(s, &e)| s.1.iter().position(point).map(|k| (e, k)))
                    .or_else(|| {
                        found.rims.iter().zip(&rims).find_map(|(r, e)| {
                            let (r, (e, sense)) = (r.as_ref()?, (*e)?);
                            let k = [r.from, r.to].iter().position(point)?;
                            Some((e, if sense == Sense::Forward { k } else { 1 - k }))
                        })
                    })
                    .ok_or(LocalDefect::Boundary)?;
                plan.poles.push(on);
                (Ins::Pole(plan.poles.len() - 1), Sense::Forward)
            });
        }
        Ok(out)
    };
    let flip = out_reversed(body, b.face)?;
    // The edits and the new loops are read the way out ([`super::apply`]).
    let turned = |mut list: Vec<(Ins, Sense)>, flip: bool| {
        if flip {
            list.reverse();
            for (_, s) in &mut list {
                *s = s.reversed();
            }
        }
        list
    };
    let mut made = Vec::with_capacity(found.loops.len());
    for steps in &found.loops {
        let seam = steps.iter().any(|(s, n)| {
            let own = match s {
                Step::Kept(k) => b.kept.get(*k).is_some_and(|k| {
                    k.at.iter().filter_map(|&k| b.uses.get(k)).any(|u| {
                        body.edge(u.edge)
                            .is_some_and(|e| e.fins().all(|f| f.face == b.face))
                    })
                }),
                Step::Seam(..) => true,
                Step::Rim(_) => false,
            };
            own || found.pole_node.contains(&Some(*n))
        });
        let mut list = Vec::new();
        for &(s, n) in steps {
            list.push((s, uses(plan, s, n)?));
        }
        made.push((seam, list));
    }
    let ed = plan.edits.entry((b.face, b.lp)).or_default();
    ed.out.extend(b.gap.iter().copied());
    let n = b.uses.len();
    ed.out
        .extend((0..n).filter(|k| b.uses.get(*k).is_some_and(|u| parts_hold(&b.parts, u.edge))));
    // One loop, its kept stretches in their old order: edited where the gap was alone, so that
    // another gap on it keeps its own places.
    let kept: Vec<Vec<usize>> = found
        .loops
        .iter()
        .map(|l| {
            let kept = l.iter().filter_map(|(s, _)| match s {
                Step::Kept(k) => Some(*k),
                _ => None,
            });
            kept.collect()
        })
        .collect();
    if let ([(_, list)], [kept]) = (&made[..], &kept[..])
        && kept.is_sorted()
    {
        // Between each stretch kept and the next, what the gap's arcs give way to.
        let mut between: Vec<(usize, Vec<(Ins, Sense)>)> = Vec::new();
        for (s, u) in list {
            match s {
                Step::Kept(k) => {
                    let last = *nth(&b.kept, *k)?.at.last().ok_or(LocalDefect::Boundary)?;
                    // Past its own uses, a pole's part it ends at.
                    let own = nth(&b.kept, *k)?.at.len();
                    between.push(((last + 1) % n, u.get(own..).unwrap_or_default().to_vec()));
                }
                _ => between
                    .last_mut()
                    .ok_or(LocalDefect::Boundary)?
                    .1
                    .extend(u.iter().copied()),
            }
        }
        for (at, list) in between {
            ed.new.entry(at).or_default().extend(turned(list, flip));
        }
    } else {
        // Apart: the loop is written anew, the seam's in its place, the rest beside it.
        ed.out.extend(0..n);
        made.sort_by_key(|m| !m.0);
        plan.whole.insert((b.face, b.lp), b.own);
        for (i, (_, list)) in made.into_iter().enumerate() {
            let list = turned(list.into_iter().flat_map(|x| x.1).collect(), flip);
            if i == 0 {
                ed.new.entry(0).or_default().extend(list);
            } else {
                plan.loops.push(NewLoop {
                    face: b.face,
                    first: false,
                    uses: list,
                });
            }
        }
    }
    plan.unused.extend(parts.into_values().flatten());

    // The other flat's run gives way to the circle's pieces, the other way round.
    let lp = nth(&pr.bounds, 0)?.lp;
    let flat = body.face(pr.face).ok_or_else(|| absent(pr.face.into()))?;
    let its = &nth(&flat.record().loops, lp)?.uses;
    let m = its.len();
    let mut run: BTreeSet<usize> = pr.bounds.iter().map(|x| x.pos).collect();
    run.extend((0..m).filter(|k| its.get(*k).is_some_and(|u| b.spent.contains(&u.edge))));
    if !b.spent.is_empty() {
        plan.whole.insert((b.face, b.lp), b.own);
        plan.whole.insert((pr.face, lp), pr.bounds.len());
        plan.unused.extend(b.spent.iter().copied());
    }
    let starts: Vec<usize> = run
        .iter()
        .copied()
        .filter(|k| !run.contains(&((k + m - 1) % m)))
        .collect();
    let start = match starts[..] {
        [start] => start,
        [] => 0,
        _ => return Err(LocalDefect::Boundary.into()),
    };
    let mut list: Vec<(Ins, Sense)> = rims
        .iter()
        .flatten()
        .map(|&(e, sense)| (Ins::New(e), sense))
        .collect();
    // The flat's loop takes the spoke, so the circle, the ball's way or against it.
    let spoke = its
        .iter()
        .find(|u| u.edge == found.spokes[0])
        .ok_or(LocalDefect::Boundary)?;
    if spoke.sense != found.way {
        list.reverse();
        for (_, s) in &mut list {
            *s = s.reversed();
        }
    }
    let ed = plan.edits.entry((pr.face, lp)).or_default();
    ed.out.extend(run);
    ed.new
        .entry(start)
        .or_default()
        .extend(turned(list, out_reversed(body, pr.face)?));

    for (p, ends) in found.fresh.iter().zip(slots) {
        if !ends.is_empty() {
            plan.fresh.push((*p, ends));
        }
    }
    plan.touched.extend([b.face, pr.face]);
    plan.open.extend(found.spokes);
    for k in &b.kept {
        plan.seams.extend([k.from, k.to]);
        for u in [k.at.first(), k.at.last()].into_iter().flatten() {
            plan.open.insert(nth(b.uses, *u)?.edge);
        }
    }
    plan.seams.extend(b.ends);
    let rims: Vec<usize> = rims.iter().flatten().map(|r| r.0).collect();
    let all = rims.iter().chain(&seams).copied().collect();
    let grown = [(vec![b.face], all), (vec![pr.face], rims)];
    planned_reach(work, &[gone], (&grown, &BTreeSet::new()), limits, plan)
}

fn parts_hold(parts: &BTreeMap<VertexId, Vec<EdgeId>>, e: EdgeId) -> bool {
    parts.values().flatten().any(|x| *x == e)
}
