// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge — or the two ends of one circular arc — parted by a slot the
//! blend reaches past (row `PF7443`, slice 3).
//!
//! The pieces lie on one line, or one circle, between the same two surfaces, and the ends that
//! face each other lie on two flat walls of one opening. Where every line of the blend along the
//! edge meets both walls, each piece's blend ends on its wall and the ordinary blend is right.
//! Where one passes beside them, under the slot's floor or past its end, the two are one blend,
//! that of the whole edge with the slot cut through it. One piece picked alone stops at its end
//! ([`super::lone_piece`]).
//!
//! **Read from the geometry before any blend** ([`slots`]). Each pair of facing ends is read by its
//! own two asks, which are alike; what else the call asks does not matter to it. The opening is a
//! prism: from one wall to the other over floors that meet in straight edges of one direction, the
//! *run*. Its section square to the run is the floors' outline between the walls' lines, open where
//! the edge's faces lie over it, closed by the face it stands on or by a flat face across from its
//! floors. A flat face across from the floors, or leaning to the run, bounds the column too. Along
//! the run it ends at a flat face square to it, or comes out of the part, or, where it goes on past
//! the blend, the filling stops there. An opening of another shape is not read, and one in which
//! something stands is not filled: both leave the pieces to the ordinary blend.
//!
//! Whether two places are one is asked to a millionth of the gap ([`allowance`]). How deep a slot
//! is, whether the blend passes below its floor, and whether a face stops the opening or is one it
//! comes out through, to what is seen of a depth ([`resolved`]).
//!
//! **Built** as an opening the blend passes beside always is
//! ([`super::lone_piece::beside_openings`]): filled, blended, cut again.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Loop, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use super::lone_piece::{BesideWhy, Forms, Side, about, allowance, resolved};
use super::{
    FIND, MARGIN, PastOpening, Quadric, Step, alike, constant, end_onward, faces_of, free_ends,
};
use crate::carry_on::{stopped, stops};
use crate::insert::InsertError;
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk};

/// The most floors read between two walls.
const FLOORS: usize = 16;

/// A slot between two picked pieces of one edge that the blend reaches past ([module docs](self)).
#[derive(Debug, Clone)]
pub(crate) struct Slot {
    /// One of the pieces, and the slot's wall it ends on.
    pub(super) edge: EdgeId,
    pub(super) wall: FaceId,
    /// That end of it.
    pub(super) v: VertexId,
    at: Point3,
    /// The walls and floors, from wall to wall.
    chain: Vec<FaceId>,
    /// The edge's two faces.
    sides: [FaceId; 2],
    bend: Bend,
    /// The section's plane, the run its normal, and the section.
    frame: Frame,
    section: Region,
    /// The filling's stretch along the run.
    levels: [f64; 2],
    /// The faces it comes out through, each with a point of it.
    lids: Vec<(FaceId, Point3)>,
    /// The opening's flat faces across from its floors, or leaning to the run: the filling stops
    /// at them, as it does at its walls.
    behind: Vec<(FaceId, Point3)>,
    /// The levels at which it stops within the opening.
    caps: Vec<f64>,
    /// A point of the opening past the end.
    beyond: Point3,
    reach: f64,
    /// How near the picks are found again on the filled part: a floor may lie less deep than places
    /// about the opening are matched to.
    fine: f64,
}

/// An end of a picked edge on a flat wall.
struct End<'a> {
    edge: EdgeId,
    v: VertexId,
    faces: [FaceId; 2],
    wall: FaceId,
    at: Point3,
    onward: Vec3,
    /// What the edge is asked.
    ask: &'a BlendAsk,
    /// What the edge lies on.
    on: Carrier,
}

/// What an edge with a free end lies on.
#[derive(Debug, Clone, Copy)]
enum Carrier {
    /// A line: its direction on past the end, and how far the edge is seen off it.
    Line(Vec3, f64),
    /// A circle: its centre, axis and radius.
    Circle(Point3, Vec3, f64),
    /// Neither.
    Other,
}

impl Carrier {
    /// Of the edge `e`, whose end at `at` runs on along `onward`.
    fn of(body: &Brep, e: EdgeId, (at, onward): (Point3, Vec3), cx: &Cx<'_>) -> Self {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Self::Other;
        };
        if let Curve::Circle(c) = curve {
            let f = c.frame();
            return Self::Circle(f.origin(), f.z().into(), c.radius().mm());
        }
        if cx.promotes() || matches!(curve, Curve::Line(_)) {
            let tol = cx.doc.resolution().approx().mm();
            return match crate::flat::line_of(curve, *interval, tol) {
                Some((_, d)) => Self::Line(if d.dot(onward) < 0.0 { -d } else { d }, 0.0),
                None => Self::Other,
            };
        }
        // a free-form line that may not be read as one is known by its middle
        let middle = curve.point(interval.evaluate(0.5)) - at;
        let off = middle.cross(onward).length() - FIND * middle.length();
        Self::Line(onward, off)
    }
}

/// The way on from a piece's end to the next piece's.
#[derive(Debug, Clone, Copy)]
enum Way {
    /// Along a line.
    Line(Vec3),
    /// Round a circle about `axis` through `centre`, turning forward, over the angle `gap`.
    Turn {
        centre: Point3,
        axis: Vec3,
        gap: f64,
    },
}

impl Way {
    /// The point `t` along the way from `p`: a distance, or an angle.
    fn point(&self, p: Point3, t: f64) -> Point3 {
        match *self {
            Self::Line(d) => p + d * t,
            Self::Turn { centre, axis, .. } => {
                let (c, x, y) = Self::arms(p, centre, axis);
                c + x * fmath::cos(t) + y * fmath::sin(t)
            }
        }
    }

    /// The centre of the circle through `p`, and its arms to `p` and a quarter turn on.
    fn arms(p: Point3, centre: Point3, axis: Vec3) -> (Point3, Vec3, Vec3) {
        let c = centre + axis * (p - centre).dot(axis);
        (c, p - c, axis.cross(p - c))
    }

    /// How far along the way from `p` it meets the plane of normal `n` through `on`; of a
    /// circle's two places the one nearer the gap's middle. `None` where it does not.
    fn meets(&self, p: Point3, n: Vec3, on: Point3) -> Option<f64> {
        let t = match *self {
            Self::Line(d) => (on - p).dot(n) / d.dot(n),
            Self::Turn { centre, axis, gap } => {
                let (c, x, y) = Self::arms(p, centre, axis);
                let (a, b, d) = (x.dot(n), y.dot(n), (on - c).dot(n));
                let (over, turn) = (d / fmath::hypot(a, b), fmath::atan2(b, a));
                if over.is_nan() || over.abs() > 1.0 {
                    return None;
                }
                let open = fmath::atan2((1.0 - over * over).sqrt(), over);
                let middle = 0.5 * gap;
                [turn - open, turn + open]
                    .map(|t| middle + wrapped(t - middle))
                    .into_iter()
                    .min_by(|s, t| (s - middle).abs().total_cmp(&(t - middle).abs()))?
            }
        };
        t.is_finite().then_some(t)
    }

    /// Whether `p` lies on the way from `a` to `b`, clear of both.
    fn over(&self, a: Point3, b: Point3, p: Point3, tol: f64) -> bool {
        let clear = p.distance(a) > tol && p.distance(b) > tol;
        clear
            && match *self {
                Self::Line(_) => {
                    let (to, l) = (b - a, b.distance(a));
                    let along = (p - a).dot(to) / l;
                    (p - a).cross(to).length() <= tol * l && along > 0.0 && along < l
                }
                Self::Turn { centre, axis, gap } => {
                    let (c, x, y) = Self::arms(a, centre, axis);
                    let v = p - c;
                    let turn = fmath::atan2(v.dot(y), v.dot(x));
                    let turn = if turn < 0.0 {
                        turn + core::f64::consts::TAU
                    } else {
                        turn
                    };
                    v.dot(axis).abs() <= tol && (v.length() - x.length()).abs() <= tol && turn < gap
                }
            }
    }

    /// The least and greatest height along `a` from `o` on the way from `p` between `t0` and `t1`.
    fn heights(&self, p: Point3, [t0, t1]: [f64; 2], (o, a): (Point3, Vec3)) -> [f64; 2] {
        let h = |t: f64| (self.point(p, t) - o).dot(a);
        let mut out = [h(t0).min(h(t1)), h(t0).max(h(t1))];
        if let Self::Turn { centre, axis, .. } = *self {
            let (_, x, y) = Self::arms(p, centre, axis);
            let top = fmath::atan2(y.dot(a), x.dot(a));
            let middle = 0.5 * (t0 + t1);
            for t in [top, top + core::f64::consts::PI] {
                let t = middle + wrapped(t - middle);
                if t > t0.min(t1) && t < t0.max(t1) {
                    out = [out[0].min(h(t)), out[1].max(h(t))];
                }
            }
        }
        out
    }
}

/// An angle within half a turn of 0.
fn wrapped(t: f64) -> f64 {
    let turn = core::f64::consts::TAU;
    t - turn * (t / turn).round()
}

/// The faces about an opening as their forms, on one balance.
struct Reader<'a> {
    body: &'a Brep,
    forms: &'a mut Forms,
    budget: &'a mut Budget,
    /// Whether a face was read as the plane it only looks: free-form, where the operation may not
    /// promote it.
    guessed: bool,
    /// Whether the blend is seen to pass under a floor on the way from wall to wall.
    under: bool,
}

impl Reader<'_> {
    /// The face's form; a free-form one that may not be read as a simpler one stands for the plane
    /// its edges lie on, marked in `guessed`: no geometry comes of it.
    fn form(&mut self, f: FaceId, near: f64, cx: &Cx<'_>) -> Step<Quadric> {
        let known = self.forms.quadric(self.body, f, self.budget, cx)?;
        if known.is_some() || cx.promotes() || !Forms::is_net(self.body, f) {
            return Ok(known);
        }
        let points = self.border(f);
        let Some(&origin) = points.first() else {
            return Ok(None);
        };
        let Some(normal) = self.out(f, origin, cx)? else {
            return Ok(None);
        };
        let flat = points
            .iter()
            .all(|p| (*p - origin).dot(normal).abs() <= near + FIND * p.distance(origin));
        self.guessed |= flat;
        Ok(flat.then_some(Quadric::Plane { origin, normal }))
    }

    /// The outward normal at the foot of `p`.
    fn out(&mut self, f: FaceId, p: Point3, cx: &Cx<'_>) -> Step<Vec3> {
        match scx_bodyq::outward_normal_near(self.body, f, p, self.budget, cx.stop) {
            Ok(n) => Ok(n),
            Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
            Err(_) => Ok(None),
        }
    }

    /// The ends and middles of the face's edges.
    fn border(&self, f: FaceId) -> Vec<Point3> {
        let uses = self
            .body
            .face(f)
            .into_iter()
            .flat_map(scx_brep::Face::loops);
        uses.flat_map(Loop::uses)
            .flat_map(|u| self.points(u.edge().id()))
            .collect()
    }

    /// Points along an edge, its ends first.
    fn points(&self, e: EdgeId) -> Vec<Point3> {
        let Some(edge) = self.body.edge(e) else {
            return Vec::new();
        };
        let ends = edge.ends().into_iter();
        let mut out: Vec<Point3> = ends
            .filter_map(|v| self.body.vertex(v))
            .map(scx_brep::Vertex::point)
            .collect();
        if let EdgeShape::Curve { curve, interval } = edge.shape() {
            out.extend([0.25, 0.5, 0.75].map(|t| curve.point(interval.evaluate(t))));
        }
        out
    }

    /// The direction of an edge seen straight.
    fn straight(&self, e: EdgeId, near: f64) -> Option<Vec3> {
        let points = self.points(e);
        let (&a, &b) = (points.first()?, points.get(1)?);
        let d: Vec3 = (b - a).normalized()?.into();
        points
            .iter()
            .all(|p| (*p - a).cross(d).length() <= near)
            .then_some(d)
    }

    /// The edges of a face and the face across each.
    fn across(&self, f: FaceId) -> Vec<(EdgeId, FaceId)> {
        let uses = self
            .body
            .face(f)
            .into_iter()
            .flat_map(scx_brep::Face::loops);
        let mut out: Vec<(EdgeId, FaceId)> = Vec::new();
        for e in uses.flat_map(Loop::uses).map(|u| u.edge().id()) {
            for g in faces_of(self.body, e) {
                if g != f && !out.contains(&(e, g)) {
                    out.push((e, g));
                }
            }
        }
        out
    }
}

/// How far each of `points` lies out of the material behind the form `q`, whose outward normal at
/// `at` is `n`: the least and the greatest.
fn out_of(q: &Quadric, (at, n): (Point3, Vec3), points: &[Point3]) -> [f64; 2] {
    let far = |p: Point3| match *q {
        Quadric::Plane { origin, .. } => (p - origin).dot(n),
        Quadric::Cone {
            origin,
            axis,
            radius,
            tan,
        } => {
            let off = |p: Point3| {
                let v = p - origin;
                let h = v.dot(axis);
                ((v - axis * h), h)
            };
            let way = if off(at).0.dot(n) < 0.0 { -1.0 } else { 1.0 };
            let (r, h) = off(p);
            way * (r.length() - radius - tan * h) / (1.0 + tan * tan).sqrt()
        }
    };
    points
        .iter()
        .map(|p| far(*p))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
            [lo.min(x), hi.max(x)]
        })
}

/// The slots between picked pieces of one edge that their blend reaches past
/// ([module docs](self)). A pair is read by its own two asks, one constant size and section;
/// what else the call asks, and at what size, does not matter to it. `spent` is what the reading of
/// the lone ends took of the same limit.
///
/// # Errors
///
/// [`InsertError::BesideOpening`] where the faces about such a slot are free-form and may not be
/// read as simpler ones, a spent budget and a stop.
pub(crate) fn slots(
    body: &Brep,
    asks: &[BlendAsk],
    forms: &mut Forms,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Vec<Slot>, InsertError> {
    // read off the topology, so that a blend of closed or joined edges pays nothing more
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let free = free_ends(body, &picked);
    if free.len() < 2 {
        return Ok(Vec::new());
    }
    let ask_of: BTreeMap<EdgeId, &BlendAsk> = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (*e, a)))
        .collect();
    let mut ends: Vec<End<'_>> = Vec::with_capacity(free.len());
    for (edge, v, faces, wall) in free {
        if let (Some(ask), Some((at, onward, _))) = (ask_of.get(&edge), end_onward(body, edge, v)) {
            ends.push(End {
                edge,
                v,
                faces,
                wall,
                at,
                onward,
                ask,
                on: Carrier::of(body, edge, (at, onward), cx),
            });
        }
    }
    let mut budget = cx.budget();
    budget.charge(spent)?;
    let found = pairs(body, &ends, &mut budget, cx)
        .and_then(|pairs| read_pairs(body, &pairs, forms, &mut budget, cx));
    cx.scratch.note_charged(budget.used().saturating_sub(spent));
    found
}

/// The pairs of `ends` asked alike that face each other across a gap in one line or circle, no
/// other end between them, with the way over the gap; each once, in the order of `ends`.
///
/// # Errors
///
/// A spent budget and a stop.
#[allow(clippy::type_complexity)]
fn pairs<'e, 'a>(
    body: &Brep,
    ends: &'e [End<'a>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(&'e End<'a>, &'e End<'a>, Way)>, InsertError> {
    let mut out = Vec::new();
    let mut seen: BTreeSet<[usize; 2]> = BTreeSet::new();
    for (i, a) in ends.iter().enumerate() {
        let Some(reach) = constant(&a.ask.size) else {
            continue;
        };
        // the next end along the line, or round the circle the way `a` runs on, whoever asked it
        // and whichever wall it lies on: one farther on is across a piece of the edge
        // perf: PF7443: a few products per other end, a unit each
        let mut next: Option<(f64, usize, &End<'_>, Way)> = None;
        for (j, b) in ends.iter().enumerate().filter(|(j, _)| *j != i) {
            budget.charge(1)?;
            cx.stop.check()?;
            let Some(way) = way(body, a, b, reach, cx) else {
                continue;
            };
            let length = match way {
                Way::Line(_) => a.at.distance(b.at),
                Way::Turn { gap, .. } => gap,
            };
            if next.is_none_or(|(l, ..)| length < l) {
                next = Some((length, j, b, way));
            }
        }
        if let Some((_, j, b, way)) = next
            && (b.edge != a.edge || matches!(way, Way::Turn { .. }))
            && b.wall != a.wall
            && alike(a.ask, b.ask)
            && seen.insert([i.min(j), i.max(j)])
        {
            out.push((a, b, way));
        }
    }
    Ok(out)
}

/// The slots of `pairs` that are read ([`Reader::slot`]).
///
/// # Errors
///
/// As [`slots`].
fn read_pairs(
    body: &Brep,
    pairs: &[(&End<'_>, &End<'_>, Way)],
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Slot>, InsertError> {
    let mut found = Vec::new();
    for &(a, b, way) in pairs {
        let Some(reach) = constant(&a.ask.size) else {
            continue;
        };
        let mut reader = Reader {
            body,
            forms: &mut *forms,
            budget: &mut *budget,
            guessed: false,
            under: false,
        };
        let slot = reader.slot((a, b, way), (&a.ask.size, reach), cx)?;
        // one that is read, and one the blend passes under whose ends along the run are not (a
        // floor that steps): the ordinary blend would stop at either wall, and may end wrong
        if reader.guessed && (slot.is_some() || reader.under) {
            return Err(InsertError::BesideOpening {
                edge: a.edge,
                wall: a.wall,
                why: BesideWhy::FreeForm,
            });
        }
        found.extend(slot);
    }
    Ok(found)
}

/// The way from the end `a` to the end `b` of a piece of the same line or circle, facing it;
/// `None` where they are not such.
fn way(body: &Brep, a: &End<'_>, b: &End<'_>, reach: f64, cx: &Cx<'_>) -> Option<Way> {
    let gap = b.at - a.at;
    let near = allowance(body, a.at, gap.length() + reach, cx);
    match (a.on, b.on) {
        (Carrier::Circle(c, z, r), Carrier::Circle(d, y, s)) => {
            if c.distance(d) > near || z.cross(y).length() > FIND || (r - s).abs() > near {
                return None;
            }
            let forward = |p: Point3, d: Vec3| z.cross(p - c).dot(d) > 0.0;
            if forward(a.at, a.onward) == forward(b.at, b.onward) {
                return None;
            }
            let axis = if forward(a.at, a.onward) { z } else { -z };
            let (x, y) = (a.at - c, axis.cross(a.at - c));
            let to = b.at - c;
            let turn = fmath::atan2(to.dot(y), to.dot(x));
            let gap = if turn < 0.0 {
                turn + core::f64::consts::TAU
            } else {
                turn
            };
            Some(Way::Turn {
                centre: c,
                axis,
                gap,
            })
        }
        (Carrier::Line(d, off), Carrier::Line(f, by)) => (off.max(by) <= near
            && gap.dot(d) > near
            && gap.cross(d).length() <= near
            && d.cross(f).length() <= FIND
            && d.dot(b.onward) < 0.0)
            .then_some(Way::Line(d)),
        _ => None,
    }
}

/// A flat wall: its outward normal and a point of it.
type Flat = (Vec3, Point3);

/// One of the edge's faces: its form, and its outward normal at the edge.
type Sided = (Quadric, Vec3);

/// A floor, or the wall the walk over them ends on: the face, the edge it is met in, its form.
type Floor = (FaceId, EdgeId, Quadric);

/// The filling's end on one side of the blend, along the run.
#[derive(Default)]
struct Stop {
    /// Flat faces square to the run that close the opening there.
    closed: Vec<f64>,
    /// Faces it comes out through there.
    out: Vec<(FaceId, Point3)>,
    /// Those it meets past the blend.
    past: Vec<(FaceId, Point3)>,
}

impl Reader<'_> {
    /// The slot between two facing ends, where the blend reaches past it; `None` where it is not
    /// read or every line of the blend meets both walls.
    #[allow(clippy::too_many_lines)]
    fn slot(
        &mut self,
        (a, b, way): (&End<'_>, &End<'_>, Way),
        (size, reach): (&crate::Size, f64),
        cx: &Cx<'_>,
    ) -> Step<Slot> {
        let body = self.body;
        let span = a.at.distance(b.at) + reach;
        // how near two places are one, which grows with the gap; and what is seen of a depth,
        // which does not: a slot a thousandth deep, or a blend a thousandth under its floor, is
        // one however long
        let near = allowance(body, a.at, span, cx);
        let fine = resolved(body, a.at, span, cx);
        // two flat walls the edge's line comes out of the material through
        let mut walls: [Flat; 2] = [(Vec3::ZERO, Point3::ORIGIN); 2];
        for (to, end) in walls.iter_mut().zip([a, b]) {
            let (Some(Quadric::Plane { .. }), Some(n)) = (
                self.form(end.wall, near, cx)?,
                self.out(end.wall, end.at, cx)?,
            ) else {
                return Ok(None);
            };
            if n.dot(end.onward) <= FIND {
                return Ok(None);
            }
            *to = (n, end.at);
        }
        // the edge's faces, the same two on both sides, and the section between them
        let mut faces: Vec<Sided> = Vec::with_capacity(2);
        let mut sides: Vec<Side> = Vec::with_capacity(2);
        for f in a.faces {
            let (Some(q), Some(n)) = (self.form(f, near, cx)?, self.out(f, a.at, cx)?) else {
                return Ok(None);
            };
            // a face round the circle's axis is cut in a line by the plane through it
            let side = match way {
                Way::Line(d) => Side::of(&q, d, a.at, n),
                Way::Turn { centre, axis, .. } => match q {
                    Quadric::Plane { normal, .. } => normal.cross(axis).length() <= FIND,
                    Quadric::Cone {
                        origin, axis: z, ..
                    } => {
                        z.cross(axis).length() <= FIND
                            && (origin - centre).cross(axis).length() <= near
                    }
                }
                .then_some(Side::Flat(n)),
            };
            let Some(side) = side else { return Ok(None) };
            faces.push((q, n));
            sides.push(side);
        }
        let mut one = |f: FaceId, g: FaceId| -> Result<bool, InsertError> {
            Ok(f == g
                || matches!((self.form(f, near, cx)?, self.form(g, near, cx)?), (Some(p), Some(q))
                    if p.same(&q, near, span)))
        };
        let ([f0, f1], [g0, g1]) = (a.faces, b.faces);
        if !((one(f0, g0)? && one(f1, g1)?) || (one(f0, g1)? && one(f1, g0)?)) {
            return Ok(None);
        }
        // one surface to a millionth of the gap, and no step between the pieces that is seen
        let steps = faces.iter().any(|(q, n)| {
            let [lo, hi] = out_of(q, (a.at, *n), &[b.at]);
            hi > fine || lo < -fine
        });
        if steps {
            return Ok(None);
        }
        let Ok(sides) = <[Side; 2]>::try_from(sides) else {
            return Ok(None);
        };
        let bend = match character(body, a.edge, reach, self.budget, cx.stop) {
            Ok(Character::Sharp(bend)) => bend,
            Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
            Ok(_) | Err(_) => return Ok(None),
        };
        let Some(corners) = about(&sides, a.onward, (size, reach), bend) else {
            return Ok(None);
        };
        // the walk from wall to wall, over each edge of the first
        for (e, _) in self.across(a.wall) {
            let Some(run) = self.straight(e, near) else {
                continue;
            };
            if run.dot(walls[1].0).abs() > FIND {
                continue;
            }
            let Some(chain) = self.chain((a, b, way), (e, run), (near, fine), cx)? else {
                continue;
            };
            let read = self.prism(
                (a, way, &corners),
                (&walls, &faces, bend),
                (run, &chain),
                (reach, near, fine),
                cx,
            )?;
            if read.is_some() {
                return Ok(read);
            }
        }
        Ok(None)
    }

    /// The faces from `a`'s wall over its edge `e` to `b`'s, each met in one straight edge along
    /// `run` in a corner of the opening's, with those edges; `None` where they do not lead there.
    fn chain(
        &mut self,
        (a, b, way): (&End<'_>, &End<'_>, Way),
        (e, run): (EdgeId, Vec3),
        (near, fine): (f64, f64),
        cx: &Cx<'_>,
    ) -> Step<Vec<Floor>> {
        let mut out: Vec<Floor> = Vec::new();
        let (mut from, mut e) = (a.wall, e);
        while out.len() <= FLOORS {
            let next = faces_of(self.body, e).into_iter().find(|f| *f != from);
            let Some(next) = next.filter(|f| {
                *f != a.wall
                    && !a.faces.contains(f)
                    && !b.faces.contains(f)
                    && out.iter().all(|(g, ..)| g != f)
            }) else {
                return Ok(None);
            };
            let on = self.points(e);
            let (Some(&on), Some(q)) = (on.first(), self.form(next, near, cx)?) else {
                return Ok(None);
            };
            // back up on the edge's own line: a piece of it stands between the walls
            if self
                .border(next)
                .iter()
                .any(|p| way.over(a.at, b.at, *p, fine))
            {
                return Ok(None);
            }
            let Some(n) = self.out(next, on, cx)? else {
                return Ok(None);
            };
            let along = match q {
                Quadric::Plane { .. } => n.dot(run).abs() <= FIND,
                // round about the run, hollow or bulging
                Quadric::Cone { axis, tan, .. } => tan == 0.0 && axis.cross(run).length() <= FIND,
            };
            // the first floor and the last wall stand before the faces they are met from
            let corner = |s: &Self| {
                let [_, before] = out_of(&q, (on, n), &s.border(from));
                before > fine
            };
            let ends = out.is_empty() || next == b.wall;
            if !along || (ends && matches!(q, Quadric::Plane { .. }) && !corner(self)) {
                return Ok(None);
            }
            out.push((next, e, q));
            if next == b.wall {
                return Ok(Some(out));
            }
            let on: Vec<EdgeId> = self
                .across(next)
                .into_iter()
                .map(|x| x.0)
                .filter(|x| {
                    *x != e
                        && self
                            .straight(*x, near)
                            .is_some_and(|d| d.cross(run).length() <= FIND)
                })
                .collect();
            let [on] = on[..] else { return Ok(None) };
            (from, e) = (next, on);
        }
        Ok(None)
    }

    /// The prism the `chain` of floors makes with the walls, where the blend whose section lies
    /// within `corners` reaches past it.
    #[allow(clippy::too_many_lines)]
    fn prism(
        &mut self,
        (a, way, corners): (&End<'_>, Way, &[Vec3]),
        (walls, faces, bend): (&[Flat; 2], &[Sided], Bend),
        (run, chain): (Vec3, &[Floor]),
        (reach, near, fine): (f64, f64, f64),
        cx: &Cx<'_>,
    ) -> Step<Slot> {
        let o = a.at;
        // across the slot, and out of it: away from the first floor's edge along the wall
        let Some(u) = (a.onward - run * a.onward.dot(run)).normalized() else {
            return Ok(None);
        };
        let u = Vec3::from(u);
        let foot = chain
            .first()
            .and_then(|c| self.points(c.1).first().copied());
        let Some(foot) = foot else { return Ok(None) };
        let border = self.border(a.wall);
        let up = run.cross(u);
        let rise: f64 = border.iter().map(|p| (*p - foot).dot(up)).sum();
        let run = if rise < 0.0 { -run } else { run };
        let up = run.cross(u);
        let flat = |p: Point3| Point2::new((p - o).dot(u), (p - o).dot(up));
        let height = |p: Point3| (p - o).dot(run);
        // the walls' lines, upward
        let line = |n: Vec3| -> Option<Vec3> {
            let d = Vec3::from(run.cross(n).normalized()?);
            let d = if d.dot(up) < 0.0 { -d } else { d };
            (d.dot(up) > FIND).then_some(d)
        };
        let (Some(rise_a), Some(rise_b)) = (line(walls[0].0), line(walls[1].0)) else {
            return Ok(None);
        };
        // the floors' outline: where two flat faces meet, their planes' own line
        let mut feet: Vec<Point2> = Vec::with_capacity(chain.len());
        let mut before = Quadric::Plane {
            origin: walls[0].1,
            normal: walls[0].0,
        };
        for (_, e, q) in chain {
            let Some(&on) = self.points(*e).first() else {
                return Ok(None);
            };
            let met = match (before, *q) {
                (
                    Quadric::Plane {
                        origin: p,
                        normal: n,
                    },
                    Quadric::Plane {
                        origin: q,
                        normal: m,
                    },
                ) => meet(
                    (flat(p), n.dot(u), n.dot(up)),
                    (flat(q), m.dot(u), m.dot(up)),
                ),
                _ => None,
            };
            let on = flat(on);
            feet.push(met.filter(|p| (*p - on).length() <= near).unwrap_or(on));
            before = *q;
        }
        let (Some(&first), Some(&last)) = (feet.first(), feet.last()) else {
            return Ok(None);
        };
        // a round floor that bulges into the slot is highest between its feet
        let mut bulges = vec![false; chain.len()];
        let mut highest = feet.clone();
        for (((f, e, q), bulge), ends) in chain.iter().zip(&mut bulges).zip(feet.windows(2)) {
            let (Quadric::Cone { origin, .. }, [from, to]) = (q, ends) else {
                continue;
            };
            let Some(&on) = self.points(*e).first() else {
                return Ok(None);
            };
            let Some(n) = self.out(*f, on, cx)? else {
                return Ok(None);
            };
            let c = flat(*origin);
            *bulge = n.dot(on - *origin) > 0.0;
            if *bulge && (from.x - c.x) * (to.x - c.x) < 0.0 {
                highest.push(Point2::new(c.x, c.y + (*from - c).length()));
            }
        }
        // every line of the blend from wall to wall: the heights along the run it lies at, how
        // high out of the slot, and whether it passes below one of the feet
        let (mut need, mut top, mut below) = ([f64::INFINITY, f64::NEG_INFINITY], 0.0_f64, false);
        for c in corners {
            let p = o + *c;
            let (Some(t0), Some(t1)) = (
                way.meets(p, walls[0].0, walls[0].1),
                way.meets(p, walls[1].0, walls[1].1),
            ) else {
                return Ok(None);
            };
            let [lo, hi] = way.heights(p, [t0, t1], (o, run));
            need = [need[0].min(lo), need[1].max(hi)];
            for t in [t0, t1] {
                top = top.max(flat(way.point(p, t)).y);
            }
            for f in &highest {
                let Some(t) = way.meets(p, u, o + u * f.x) else {
                    return Ok(None);
                };
                below |= flat(way.point(p, t)).y < f.y - fine;
            }
        }
        self.under |= below;
        // the opening's faces against the edge's two: under both of a convex edge, whose material
        // it is cut from; at a concave edge, under or crossing into at least one of them (a window
        // at a foot may cut into both wall and floor)
        let mut all = border;
        for (f, ..) in chain {
            all.extend(self.border(*f));
        }
        let (mut low, mut high) = (Stop::default(), Stop::default());
        let mut behind: Vec<(FaceId, Point3)> = Vec::new();
        let mut behind_planes: Vec<(Point3, Vec3)> = Vec::new();
        let mut mouth_lids: Vec<(FaceId, Point3)> = Vec::new();
        let mut lid: Option<(Point3, Vec3)> = None;
        let mut under = 0;
        let mut straddles = 0;
        // an opening low over the face is on it, not under it
        let wholly_under = |[lo, hi]: [f64; 2]| hi <= near && hi <= fine.max(-lo);
        for (q, n) in faces {
            let [lo, hi] = out_of(q, (o, *n), &all);
            if wholly_under([lo, hi]) {
                under += 1;
                continue;
            }
            if bend == Bend::Concave && lo < -fine {
                straddles += 1;
                continue;
            }
            let Quadric::Plane { .. } = q else {
                return Ok(None);
            };
            if lo < -fine {
                return Ok(None);
            }
            if n.cross(run).length() <= FIND {
                let end = if n.dot(run) < 0.0 {
                    &mut high
                } else {
                    &mut low
                };
                end.closed.push(0.0);
            } else if n.dot(run).abs() <= FIND && lid.is_none() {
                lid = Some((o, *n));
            } else {
                return Ok(None);
            }
        }
        let fits_faces = if bend == Bend::Convex {
            under == 2
        } else {
            under + straddles >= 1
        };
        if !fits_faces {
            return Ok(None);
        }
        // where it ends along the run
        let mut own: Vec<EdgeId> = chain.iter().map(|c| c.1).collect();
        let size = a.at.distance(walls[1].1) + reach;
        let past = 0.5 * reach;
        for f in core::iter::once(a.wall).chain(chain.iter().map(|c| c.0)) {
            for (e, g) in self.across(f) {
                if own.contains(&e) {
                    continue;
                }
                own.push(e);
                let Some(q) = self.form(g, near, cx)? else {
                    return Ok(None);
                };
                // the edge's own face goes on there: a stop a little under it, however little against
                // the gap, is the opening's
                let on = self.points(e);
                let goes_on = |(s, n): &Sided| {
                    let [lo, hi] = out_of(s, (o, *n), &on);
                    s.same(&q, near, size) && lo >= -fine && hi <= fine
                };
                if faces.iter().any(goes_on) {
                    continue;
                }
                let Some(&middle) = on.get(3) else {
                    return Ok(None);
                };
                let beside = |h: f64| {
                    if h > need[1] + past + near {
                        1
                    } else if h < need[0] - past - near {
                        -1
                    } else {
                        0
                    }
                };
                let at: Vec<i32> = on.iter().map(|p| beside(height(*p))).collect();
                if at.iter().all(|x| *x == 1) {
                    high.past.push((g, middle));
                    continue;
                }
                if at.iter().all(|x| *x == -1) {
                    low.past.push((g, middle));
                    continue;
                }
                let Some(n) = self.out(g, middle, cx)? else {
                    return Ok(None);
                };
                let [lo, hi] = out_of(&q, (middle, n), &all);
                if hi <= fine && n.dot(run).abs() > FIND {
                    let end = if n.dot(run) > 0.0 {
                        &mut high
                    } else {
                        &mut low
                    };
                    end.out.push((g, middle));
                } else if hi <= fine && n.dot(up) > FIND {
                    // the opening comes out through a face at the mouth of the section
                    mouth_lids.push((g, middle));
                } else if lo >= -fine && matches!(q, Quadric::Plane { .. }) {
                    // one that leans by what is seen over the opening bounds the filling as it is
                    if n.cross(run).length() > FIND || n.cross(run).length() * size > fine {
                        for c in corners {
                            let p = o + *c;
                            for (m, w) in walls {
                                let Some(t) = way.meets(p, *m, *w) else {
                                    return Ok(None);
                                };
                                below |= (way.point(p, t) - middle).dot(n) < -fine;
                            }
                        }
                        let closes_mouth =
                            lid.is_none() && n.dot(run).abs() <= FIND && n.dot(up) < -FIND && {
                                let on = (flat(middle), n.dot(u), n.dot(up));
                                let wall =
                                    |(wn, wp): Flat| meet((flat(wp), wn.dot(u), wn.dot(up)), on);
                                matches!(
                                    (wall(walls[1]), wall(walls[0])),
                                    (Some(p), Some(q))
                                        if p.y > last.y + fine && q.y > first.y + fine
                                )
                            };
                        if closes_mouth {
                            lid = Some((middle, n));
                        } else {
                            behind.push((g, middle));
                            behind_planes.push((middle, n));
                        }
                        continue;
                    }
                    let end = if n.dot(run) < 0.0 {
                        &mut high
                    } else {
                        &mut low
                    };
                    end.closed.push(height(middle));
                } else {
                    return Ok(None);
                }
            }
        }
        let margin = MARGIN * corners.iter().map(|c| c.length()).fold(reach, f64::max);
        let mut levels = [0.0; 2];
        let mut lids: Vec<(FaceId, Point3)> = mouth_lids;
        let mut caps: Vec<f64> = Vec::new();
        let ends = [(-1.0, low), (1.0, high)];
        for ((end, need), (way, stop)) in levels.iter_mut().zip(need).zip(&ends) {
            let farthest = all
                .iter()
                .map(|p| height(*p) * way)
                .fold(need * way, f64::max);
            *end = if let Some(&level) = stop.closed.first() {
                if !stop.out.is_empty() || stop.closed.iter().any(|h| (h - level).abs() > fine) {
                    return Ok(None);
                }
                below |= (need - level) * way > fine;
                level
            } else if stop.out.is_empty() && !stop.past.is_empty() {
                let level = need + past * way;
                caps.push(level);
                level
            } else {
                lids.extend(stop.out.iter().chain(&stop.past).copied());
                (farthest + margin) * way
            };
        }
        if !below || levels[1] - levels[0] <= fine {
            return Ok(None);
        }
        // the section, closed by the face the opening stands on, or open past the edge's faces
        let reaches = |from: Point2, d: Vec3, y: f64| {
            let d = [d.dot(u), d.dot(up)];
            Point2::new(from.x + d[0] * (y - from.y) / d[1], y)
        };
        let mouth = all.iter().map(|p| flat(*p).y).fold(top, f64::max);
        let tops = if let Some((at, n)) = lid {
            let on = (flat(at), n.dot(u), n.dot(up));
            let wall = |(n, p): Flat| meet((flat(p), n.dot(u), n.dot(up)), on);
            let (Some(p), Some(q)) = (wall(walls[1]), wall(walls[0])) else {
                return Ok(None);
            };
            [p, q]
        } else {
            // short of where walls that lean over the slot would meet
            let y = mouth + margin;
            let wide = |y: f64| reaches(last, rise_b, y).x - reaches(first, rise_a, y).x;
            let (w0, w1) = (wide(mouth), wide(y));
            if w0 <= fine {
                return Ok(None);
            }
            let y = if w1 < 0.5 * w0 {
                mouth + margin * 0.5 * w0 / (w0 - w1)
            } else {
                y
            };
            [reaches(last, rise_b, y), reaches(first, rise_a, y)]
        };
        let mut outline = feet.clone();
        outline.extend(tops);
        let area: f64 = outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .map(|(p, q)| p.x * q.y - p.y * q.x)
            .sum();
        let mut section: Vec<Segment> = Vec::with_capacity(outline.len());
        for (i, (p, q)) in outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .enumerate()
        {
            section.push(match chain.get(i) {
                Some((_, _, Quadric::Cone { origin, .. })) if i + 1 < chain.len() => {
                    let sense = if (area > 0.0) == bulges.get(i).is_some_and(|b| *b) {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    };
                    Segment::arc(flat(*origin), *p, *q, sense)
                }
                _ => Segment::line(*p, *q),
            });
        }
        let (Ok(section), Some(frame)) = (
            Region::new(section, Vec::new(), cx.doc.resolution()),
            Frame::new(o, run, u),
        ) else {
            return Ok(None);
        };
        // a point of the opening past the end; beside a foot, off the face it stands on
        let middle = match way {
            Way::Line(d) => a.at + d * (0.5 * a.at.distance(walls[1].1)).min(0.25 * reach),
            Way::Turn { gap, .. } => way.point(a.at, 0.5 * gap),
        };
        let deep = feet.iter().map(|f| f.y).fold(f64::NEG_INFINITY, f64::max);
        let beyond = if bend == Bend::Convex {
            middle
        } else {
            let normal_at = |(q, n): &Sided| -> Vec3 {
                match *q {
                    Quadric::Plane { .. } => *n,
                    Quadric::Cone { origin, axis, .. } => {
                        let off = |p: Point3| {
                            let v = p - origin;
                            v - axis * v.dot(axis)
                        };
                        let way = if off(o).dot(*n) < 0.0 { -1.0 } else { 1.0 };
                        off(middle).normalized().map_or(*n, |r| Vec3::from(r) * way)
                    }
                }
            };
            let mut by = (flat(middle).y - deep)
                .min(levels[1] - levels[0])
                .min(reach);
            if let Some((at, n)) = lid {
                let d = (middle - at).dot(n);
                if d > fine {
                    by = by.min(d);
                }
            }
            for &(at, n) in &behind_planes {
                let d = (middle - at).dot(n);
                if d > fine {
                    by = by.min(d);
                }
            }
            let h_mid = height(middle);
            for end_gap in [h_mid - levels[0], levels[1] - h_mid] {
                if end_gap > fine {
                    by = by.min(end_gap);
                }
            }
            let mut off = Vec3::ZERO;
            for side in faces {
                let [lo, hi] = out_of(&side.0, (o, side.1), &all);
                let nm = normal_at(side);
                if lo < -fine {
                    by = by.min(-lo);
                    off -= nm;
                } else {
                    if hi > fine {
                        by = by.min(hi);
                    }
                    off += nm;
                }
            }
            let scale = off.length().max(1.0);
            middle + off * (0.25 * by / scale)
        };
        Ok(Some(Slot {
            edge: a.edge,
            wall: a.wall,
            v: a.v,
            at: a.at,
            chain: core::iter::once(a.wall)
                .chain(chain.iter().map(|c| c.0))
                .collect(),
            sides: a.faces,
            bend,
            frame,
            section,
            levels,
            lids,
            behind,
            caps,
            beyond,
            reach,
            fine,
        }))
    }
}

/// Where two lines of a plane meet, each a point and its normal's parts; `None` where they run
/// nearly the same way.
fn meet((p, a, b): (Point2, f64, f64), (q, c, d): (Point2, f64, f64)) -> Option<Point2> {
    let det = a * d - b * c;
    let (s, t) = (a * p.x + b * p.y, c * q.x + d * q.y);
    (det.abs() > FIND).then(|| Point2::new((s * d - b * t) / det, (a * t - s * c) / det))
}

impl Slot {
    /// The plan that fills it; `None` where a face about it is not read.
    pub(super) fn plan(&self, body: &Brep) -> Option<PastOpening> {
        let (o, run) = (self.frame.origin(), Vec3::from(self.frame.z()));
        let (x, y) = (Vec3::from(self.frame.x()), Vec3::from(self.frame.y()));
        let mut corners = Vec::new();
        for s in self.section.outer().segments() {
            // an arc's middle reaches past its ends by no more than its radius
            for p in [s.point_at(0.0), s.point_at(0.5)] {
                corners.extend(self.levels.map(|h| o + x * p.x + y * p.y + run * h));
            }
        }
        let first = corners.first()?;
        let wide = corners
            .iter()
            .map(|c| c.distance(*first))
            .fold(0.0, f64::max);
        let reach = 2.0 * wide + MARGIN * self.reach;
        let [s0, s1] = self.sides;
        let of = |f: FaceId, p: Point3| super::support(body, f, p, &corners, reach);
        Some(PastOpening {
            frame: self.frame,
            profile: self.section.clone(),
            levels: self.levels,
            stands: self
                .behind
                .iter()
                .map(|(f, p)| Some(of(*f, *p)?.turned_over()))
                .collect::<Option<Vec<_>>>()?,
            supports: [of(s0, self.at)?, of(s1, self.at)?],
            lids: self
                .lids
                .iter()
                .map(|(f, p)| of(*f, *p))
                .collect::<Option<Vec<_>>>()?,
            beyond: self.beyond,
            tolerance: self.fine,
            walls: self.chain.clone(),
            both: self.bend == Bend::Convex,
            caps: self.caps.iter().map(|h| (o + run * *h, run)).collect(),
            rest: Vec::new(),
            gives: Vec::new(),
        })
    }

    /// The slot's walls and floors.
    pub(super) fn faces(&self) -> &[FaceId] {
        &self.chain
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    use super::super::lone_piece::lone_ends;
    use super::super::{edge_middle, tests::in_cx};
    use super::*;
    use crate::{Chamfer, Size};

    /// Of three pieces of a block's edge, two parted by a slot 1 deep and the third by a bore, the
    /// two beside the slot are picked for a chamfer of 2: one pair across a slot and one lone end.
    /// Both readings are on one balance: what they take together is enough, a unit less is not,
    /// though either alone has room to spare.
    #[test]
    fn the_lone_ends_and_the_slots_are_read_on_one_balance() {
        let mm = Length::from_mm;
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let at = |x0, y0, z0| Frame::new(Point3::new(x0, y0, z0), z, x).unwrap();
        let body = in_cx(|cx| {
            let block = |f: &Frame, s: [f64; 3], cx: &mut Cx<'_>| {
                scx_make::block(f, s.map(mm), cx).unwrap().body
            };
            let whole = block(&at(0.0, 0.0, 0.0), [60.0, 30.0, 20.0], cx);
            let slot = block(&at(19.0, -1.0, 19.0), [2.0, 40.0, 5.0], cx);
            let bore = scx_make::cylinder(&at(40.0, 0.0, -1.0), mm(0.8), mm(30.0), cx);
            let cut = boolean(&whole, &slot, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            boolean(&cut, &bore.unwrap().body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let on = |e: &EdgeId| {
            let m = edge_middle(&body, *e).unwrap();
            m.y.abs() < 1e-9 && (m.z - 20.0).abs() < 1e-9 && m.x < 39.0
        };
        let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).filter(on).collect();
        assert_eq!(edges.len(), 2);
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
            section: Section::Circle,
        }];
        // the work of each reading, and what the slots' gives, on the limit `limit`
        let read = |limit: u64| {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut forms = Forms::default();
            let ends = lone_ends(&body, &asks, &mut forms, &mut cx).unwrap();
            let first = cx.scratch.charged();
            let found = slots(&body, &asks, &mut forms, first, &mut cx);
            (
                ends.len(),
                first,
                cx.scratch.charged() - first,
                found.map(|s| s.len()),
            )
        };
        let (ends, first, second, found) = read(u64::MAX / 2);
        assert_eq!((ends, found.unwrap()), (1, 1));
        assert!(first > 1 && second > 1, "{first} {second}");
        assert_eq!(read(first + second).3.unwrap(), 1);
        let short = read(first + second - 1).3;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
    }
}
