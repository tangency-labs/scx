// Written for solidcorex. Apache-2.0.
//! A straight edge's end on a level top that comes to rise beside it within the blend's width (row
//! `PF12983`, solidcore #41954, Brett D209).
//!
//! An upright edge ends on a level top. Beside it, before the blend's foot, the top starts to rise: a
//! slope, a curve or a step. The blend ends on the level face carried on, as at any end on one face, so
//! past the bend a fill leaves a ledge beside the slope, and a cut leaves a lip over it.
//!
//! **The rule** (D166, D209) is the one of every end. [`crate::EndStyle::Square`] stops where the edge ends, on
//! the level face carried on, at inside and outside corners, and says what stays
//! ([`WarningKind::BlendStoppedUnderRise`](scx_brep::op::WarningKind::BlendStoppedUnderRise)).
//! [`crate::EndStyle::RunOn`] goes on: over each point of its section the blend goes as far as the top beside it
//! goes, to the level face up to the bend and to the next face's plane past it, or is refused by name.
//! [`crate::EndStyle::AsBefore`] is left as it was, but for the one end at which it capped the blend by neither
//! style: at the bend of a wall that leans out it goes on up the wall too (#3610, `capped.rs`).
//!
//! A top that falls ends the blend sooner under every style: that is the ordinary blend's.
//!
//! **Read** ([`at`]) from the boundary of each of the edge's faces, followed from the edge's end to the
//! blend's foot, over any edge that only splits the face: the faces across it, one after another, are the
//! top there. Between two of them that bend up the higher one is the top, between two that bend down the
//! lower one. So what the blend has past the level face is, for each run of faces that bend down only, its
//! region above the level face and below all of them; a step's wall is a plane like the others.
//!
//! **Built** ([`join`]) after the blend that ends on the level face: each run's piece is joined to it, or
//! taken from it where the edge is convex.
//!
//! **A level top in several faces.** Where the top is split at the vertex the crease trim gives the end up
//! as crowded, and the blend's own rails run on over the slope. A split is no feature of the solid: it is
//! taken out for the blend and drawn again after ([`whole`]), so the blend is the one of the level top in
//! one piece.
//!
//! **Not followed**, so that a run-on is refused ([`crate::NoChoice::RiseNotFollowed`], and
//! [`crate::RunOnWhy::RiseNotCut`] where only the building shows it): a top that is no plane where it
//! rises, one that hangs over, a slope that would lift the piece over the edge's other face, a size that
//! changes along the edge, a section not known here ([`section`]: a conic one, a wall that is a cone or a
//! free form), and a piece with something open beside it (a hole in the wall under the slope).
//!
//! **A slope from the edge's very end** is read where a level face, square to the edge, meets it there. The
//! ordinary blend ends on both faces, so one that stops is cut back to the level face after ([`stopped`]). Any
//! other end on several faces that are not one plane is not read: the blend follows each of them, under
//! every style.

mod capped;
mod whole;

pub(crate) use capped::{Bend, bends, capped};
pub(crate) use whole::whole;

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, LeftUnderRise, Mm, Report, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, KeptIndex, Origin, VertexId};
use scx_curve::circle_gap::distance_range;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Continued, CreaseError, Cut, FillWall, Nets, Round, plane_cap, region, section, solids, unit,
};
use crate::flat::Flats;
use crate::{BlendAsk, Blended, InsertError, MadeFace, PlanError, RunOnWhy};

/// A face across the top whose normal is within this of square to the edge runs along it: a step's wall.
const ALONG: f64 = 1e-6;

/// Whether the height or the depth `h` counts: what is thinner than the resolution `zone` is none, exactly
/// that is one.
fn counts(h: f64, zone: f64) -> bool {
    h >= zone * (1.0 - 1e-9)
}

/// How a face of the top lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lie {
    /// Across the edge, level or sloped.
    Over,
    /// Along the edge, the top higher past it.
    Up,
    /// Along the edge, the top lower past it.
    Down,
}

/// A plane over the section, by a point of it and its outward unit normal.
#[derive(Clone, Copy, Debug)]
struct Top {
    at: Point3,
    n: Vec3,
    face: FaceId,
    lie: Lie,
}

impl Top {
    /// How far past `v` along the unit `out` the plane lies over the place `w` beside the edge; of a plane
    /// along `out`, no end on its inner side and nothing on its outer one.
    fn over(&self, v: Point3, w: Vec3, out: Vec3) -> f64 {
        let off = (self.at - (v + w)).dot(self.n);
        match self.lie {
            Lie::Over => off / self.n.dot(out),
            _ if off >= 0.0 => f64::INFINITY,
            _ => f64::NEG_INFINITY,
        }
    }
}

/// A face of the top and where along the foot's direction it runs.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    top: Top,
    span: [f64; 2],
}

/// An end beside which the top comes to rise within the blend.
#[derive(Clone)]
pub(crate) struct Rise {
    /// The edge picked and its piece that ends here ([`crate::BlendEnd`]).
    pub(crate) edge: EdgeId,
    piece: EdgeId,
    pub(crate) v: VertexId,
    /// The first face that rises, and how far past the level face the top comes within the blend's width;
    /// no distance where that is not established.
    pub(crate) face: FaceId,
    pub(crate) by: Option<f64>,
    /// Whether that face stands across the edge, as a slope does, and not along it, as a step's wall.
    pub(crate) slope: bool,
    /// Whether the blend fills an inside corner.
    pub(crate) fill: bool,
    /// Whether a slope starts at the end itself, whose faces the ordinary blend ends on, each on its own.
    pub(crate) from_end: bool,
    /// The edges at the end that part the level face, where that is in several faces of one plane.
    pub(crate) splits: Vec<EdgeId>,
    /// From the end to the blend's two feet, or about there where no section is known.
    feet: [Vec3; 2],
    /// What a run-on adds or takes; `None` where the top can't be followed.
    follow: Option<Follow>,
}

/// Faces of the top that bend down only, one after another.
#[derive(Clone)]
struct Run {
    tops: Vec<Top>,
    /// Whether what the blend has under them is too thin for the Boolean ([`Past::is_low`]).
    low: bool,
}

/// What the blend has past the level face where it follows the top.
#[derive(Clone)]
struct Follow {
    /// The edge's direction past the end.
    out: Vec3,
    round: Round,
    level: Top,
    /// The planes each piece lies under.
    runs: Vec<Run>,
    /// How far past the end the pieces reach, at least and at most.
    reach: [f64; 2],
    /// How far past the end the blend is capped square to the edge, where the pieces begin there and not at the
    /// level face ([`Rise::begun_at_cap`]).
    from: Option<f64>,
}

impl Rise {
    /// Whether a run-on is built here, as far as it is read before the blend.
    pub(crate) const fn followed(&self) -> bool {
        self.follow.is_some()
    }

    const fn refused(&self) -> InsertError {
        InsertError::RunOn {
            edge: self.edge,
            vertex: self.v,
            why: RunOnWhy::RiseNotCut,
        }
    }

    /// What the blend says there: how far it ran on up, or that it stopped and what stays.
    pub(crate) fn said(&self, ran: bool) -> Warning {
        let by = self.by.map(Mm::new);
        Warning {
            entity: Entity::Edge(self.edge),
            kind: if ran {
                WarningKind::BlendRanPastEnd { end: self.v, by }
            } else {
                WarningKind::BlendStoppedUnderRise {
                    end: self.v,
                    face: self.face,
                    by,
                    left: if self.fill {
                        LeftUnderRise::Ledge
                    } else {
                        LeftUnderRise::Lip
                    },
                }
            },
        }
    }

    /// `e` as this end's refusal, but for a spent budget, a stop and a defect.
    fn of(&self, e: CreaseError) -> InsertError {
        match e.kind() {
            ErrorKind::Unsupported => self.refused(),
            _ => InsertError::Crease { chain: 0, cause: e },
        }
    }
}

/// One side of the top along a face beside the edge: its ends, from the edge on, and the face across.
struct Side {
    from: Point3,
    to: Point3,
    edge: EdgeId,
    face: FaceId,
}

/// The sides of `face` from the end `v` of `e` on that `more` asks for, over the edges that only split it
/// (`same`: the face across lies on its plane).
// perf: PF12983: one step an edge, up to the first that `more` declines; no edge is passed twice
fn sides(
    body: &Brep,
    (face, e, v): (FaceId, EdgeId, VertexId),
    budget: &mut Budget,
    cx: &Cx<'_>,
    mut same: impl FnMut(FaceId, &mut Budget) -> Result<bool, InsertError>,
    mut more: impl FnMut(&Side) -> bool,
) -> Result<Vec<Side>, InsertError> {
    let mut out = Vec::new();
    let uses = body.face(face).into_iter().flat_map(scx_brep::Face::uses);
    let mut first = None;
    for u in uses {
        crate::opening::pay(budget, cx.stop)?;
        if u.record().edge == e {
            first = Some(u);
            break;
        }
    }
    let Some(first) = first else {
        return Ok(out);
    };
    let onward = first.end().id() == v;
    let mut on = face;
    let mut passed = BTreeSet::new();
    let mut u = first;
    loop {
        crate::opening::pay(budget, cx.stop)?;
        u = if onward { u.next() } else { u.prev() };
        let edge = u.record().edge;
        if edge == e || !passed.insert(edge) {
            return Ok(out);
        }
        let Some(across) = body
            .edge(edge)
            .into_iter()
            .flat_map(scx_brep::Edge::fins)
            .map(|f| f.face)
            .find(|f| *f != on)
        else {
            return Ok(out);
        };
        if same(across, budget)? {
            let mut twin = None;
            for x in body.face(across).into_iter().flat_map(scx_brep::Face::uses) {
                crate::opening::pay(budget, cx.stop)?;
                if x.record().edge == edge {
                    twin = Some(x);
                    break;
                }
            }
            let Some(twin) = twin else {
                return Ok(out);
            };
            (on, u) = (across, twin);
            continue;
        }
        let (a, b) = (u.start().point(), u.end().point());
        let (from, to) = if onward { (a, b) } else { (b, a) };
        let side = Side {
            from,
            to,
            edge,
            face: across,
        };
        let go_on = more(&side);
        out.push(side);
        if !go_on {
            return Ok(out);
        }
    }
}

/// `face` as a plane of the top past an end whose edge goes on along `out`; `None` where it is none.
fn top(
    body: &Brep,
    face: FaceId,
    out: Vec3,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Top>, InsertError> {
    let Some(p) = flats.plane(body, face, 0, budget, cx)? else {
        return Ok(None);
    };
    Ok(crate::runout::outward_of(body, face, &p).map(|n| Top {
        at: p.frame().origin(),
        n,
        face,
        lie: if n.dot(out).abs() <= ALONG {
            Lie::Up
        } else {
            Lie::Over
        },
    }))
}

/// Whether `b` is the plane of `a`, facing the same way, to within `tol` as far as `room` about `at`.
fn one_plane(a: &Top, b: &Top, at: Point3, room: f64, tol: f64) -> bool {
    a.n.dot(b.n) > 0.0
        && a.n.cross(b.n).length() * room <= tol
        && ((a.at - at).dot(a.n) - (b.at - at).dot(b.n)).abs() <= tol
}

/// The level face of the `tops` that meet at the edge's end `at`: the one plane of all of them, or where they
/// are several the one square to the edge's direction `out`. `None` where there is none.
fn level_of<'a>(
    tops: impl Iterator<Item = &'a Top> + Clone,
    at: Point3,
    out: Vec3,
    room: f64,
    tol: f64,
) -> Option<Top> {
    let first = *tops.clone().next()?;
    if tops.clone().all(|t| one_plane(&first, t, at, room, tol)) {
        return Some(first);
    }
    tops.into_iter()
        .find(|t| t.n.cross(out).length() * room <= tol)
        .copied()
}

/// What lies past the end `v` of `edge` beside the faces across it, where those are one level plane, or meet
/// one there ([`level_of`]), and the top comes to rise past it within the blend `ask`; `None` where it does not rise there, or the end is on no
/// such plane.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12983: at each end on one plane the sides of the two faces beside the edge as far as they lead
// away from it; the section only where one of them rises
pub(crate) fn at(
    body: &Brep,
    ask: &BlendAsk,
    (picked, edge, v): (EdgeId, EdgeId, VertexId),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Rise>, InsertError> {
    let res = cx.doc.resolution();
    let (tol, zone) = (res.approx().mm(), res.zone().mm());
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || crate::insert::spend(budget, cx.stop))?;
    let (Some(_), Some(far)) = (line, e.ends().into_iter().find(|w| *w != v)) else {
        return Ok(None);
    };
    let point = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let (Some(at), Some(far)) = (point(v), point(far)) else {
        return Ok(None);
    };
    let Some(out) = unit(at - far) else {
        return Ok(None);
    };
    let read = match crate::chain::read(body, edge, interval.mid(), budget, cx.stop) {
        Ok(read) => read,
        Err(crate::TraceError::Exhausted(x)) => return Err(x.into()),
        Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    // the faces across the end: one plane, or one square to the edge from which the others go on
    let room = ask.size.scale().mm().abs();
    let mut across: BTreeMap<FaceId, Top> = BTreeMap::new();
    for o in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        // an edge that goes on past the end is one to go on along: the straight run-on's
        let on = crate::runout::leaving(body, o.id(), v).and_then(unit);
        if o.id() != edge && on.is_some_and(|d| d.dot(out) > 0.0 && d.cross(out).length() <= ALONG)
        {
            return Ok(None);
        }
        for f in o.fins().map(|f| f.face) {
            crate::opening::pay(budget, cx.stop)?;
            if read.faces.contains(&f) || across.contains_key(&f) {
                continue;
            }
            let Some(t) = top(body, f, out, flats, budget, cx)? else {
                return Ok(None);
            };
            if t.lie != Lie::Over || t.n.dot(out) <= 0.0 {
                return Ok(None);
            }
            across.insert(f, t);
        }
    }
    let Some(level) = level_of(across.values(), at, out, room, tol) else {
        return Ok(None);
    };
    let met = across.len();
    across.retain(|_, t| one_plane(&level, t, at, room, tol));
    let from_end = across.len() < met;
    let splits = (body.vertex(v).into_iter())
        .flat_map(scx_brep::Vertex::edges)
        .filter(|o| o.fins().all(|f| across.contains_key(&f.face)))
        .map(scx_brep::Edge::id)
        .collect();
    // the sides that lead away from the edge, on each face
    let mut ways = Vec::with_capacity(2);
    let mut climbs = false;
    for (face, into) in read.faces.into_iter().zip(read.into) {
        let Some(w) = unit(into - out * into.dot(out)) else {
            return Ok(None);
        };
        let own = top(body, face, out, flats, budget, cx)?;
        let same = |g: FaceId, flats: &mut Flats, budget: &mut Budget| match &own {
            Some(o) => Ok(top(body, g, out, flats, budget, cx)?
                .is_some_and(|t| one_plane(o, &t, at, room, tol))),
            None => Ok(false),
        };
        let found = sides(
            body,
            (face, edge, v),
            budget,
            cx,
            |g, budget| same(g, flats, budget),
            |s| {
                let (a, b) = ((s.from - at).dot(w), (s.to - at).dot(w));
                b > a + tol
                    || b > a - tol && level.over(s.to, Vec3::new(0.0, 0.0, 0.0), out) < -zone
            },
        )?;
        climbs |= found.iter().any(|s| {
            !across.contains_key(&s.face)
                && body.edge(s.edge).is_some_and(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        distance_range(curve, *interval, level.at, level.n)
                            .is_none_or(|(_, hi)| counts(hi, zone))
                    }
                    EdgeShape::Collapsed => false,
                })
        });
        ways.push((w, found));
    }
    if !climbs {
        return Ok(None);
    }
    let fill = match crate::insert::concave_foot(body, edge, room, budget, cx) {
        Ok(fill) => fill,
        Err(InsertError::Plan(PlanError::Exhausted(x))) => return Err(x.into()),
        Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => return Err(e),
        Err(_) => return Ok(None),
    };
    let nets = Nets::new(cx.promotes());
    let round = match section(body, 0, 0, ask, edge, true, &nets, flats, budget, cx) {
        Ok(made) => made.ok(),
        Err(InsertError::Plan(PlanError::Exhausted(x))) => return Err(x.into()),
        Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => return Err(e),
        Err(_) => None,
    };
    let varies = |r: &Round| r.taper.as_ref().is_some_and(super::Taper::varies);
    let [ia, ib] = read.into;
    // where no section is known a round's foot by its radius, which is only what is looked over
    let wide = room * (ia + ib).length() / (ia - ib).length().max(f64::MIN_POSITIVE);
    let mut found = Found::default();
    let mut ends = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (k, (w, sides)) in ways.iter().enumerate() {
        let feet = round.as_ref().and_then(|r| {
            let i = r.faces.iter().position(|f| read.faces.get(k) == Some(f))?;
            // those at this end, where the size changes along the edge
            let (_, feet, _) = super::at_end(r, v);
            Some((*feet.get(i)?, *feet.get(1 - i)?))
        });
        let long = feet.map_or(wide, |(f, _)| f.length());
        if let Some(foot) = ends.get_mut(k) {
            *foot = *w * long;
        }
        let past = Past {
            body,
            at,
            out,
            w: *w,
            long,
            other: feet.map(|(_, o)| o),
            across: round.as_ref().filter(|r| r.taper.is_none()).map(|r| {
                r.circle.map_or(Across::Chord, |(centre, radius)| {
                    Across::Circle(centre, radius)
                })
            }),
            fill,
            level,
            tol,
            zone,
        };
        past.read(sides, &mut found, flats, budget, cx)?;
    }
    let Some(face) = found.face else {
        return Ok(None);
    };
    let known = found.known && round.as_ref().is_some_and(|r| !varies(r));
    let follow = round.filter(|_| known).map(|round| Follow {
        out,
        level,
        runs: found.runs,
        reach: found.reach,
        from: None,
        round,
    });
    // a slope from the end on that can't be followed is left to the ordinary blend, which ends on it
    if from_end && follow.is_none() {
        return Ok(None);
    }
    let slope = top(body, face, out, flats, budget, cx)?.is_none_or(|t| t.lie == Lie::Over);
    Ok(Some(Rise {
        edge: picked,
        slope,
        piece: edge,
        v,
        face,
        by: (found.by > 0.0 && follow.is_some()).then_some(found.by),
        fill,
        from_end,
        splits,
        feet: ends,
        follow,
    }))
}

/// What the two sides of an end were read to have.
struct Found {
    /// The first face that rises.
    face: Option<FaceId>,
    by: f64,
    /// Whether every rise is planes the blend can follow.
    known: bool,
    runs: Vec<Run>,
    reach: [f64; 2],
}

impl Default for Found {
    fn default() -> Self {
        Self {
            face: None,
            by: 0.0,
            known: true,
            runs: Vec::new(),
            reach: [0.0; 2],
        }
    }
}

/// The section of a blend of one size.
#[derive(Clone, Copy, Debug)]
enum Across {
    Chord,
    Circle(Vec3, f64),
}

/// The top beside one face of the edge.
struct Past<'a> {
    body: &'a Brep,
    at: Point3,
    out: Vec3,
    /// The unit direction from the edge to the foot, and how far that is.
    w: Vec3,
    long: f64,
    /// The other foot, where the section is known, and the section between the two where it is a chord
    /// or a circle (its centre from the edge, and its radius).
    other: Option<Vec3>,
    across: Option<Across>,
    /// Whether the blend fills an inside corner.
    fill: bool,
    level: Top,
    tol: f64,
    zone: f64,
}

impl Past<'_> {
    /// Whether the blend is thinner than the resolution from `u` to the foot: what the top does there is
    /// no part of it. A section not known is not.
    fn is_thin(&self, u: f64) -> bool {
        self.depth(u).is_some_and(|d| !counts(d, self.zone))
    }

    /// How thick the blend is at `u`, square to the face, where its section is known.
    fn depth(&self, u: f64) -> Option<f64> {
        let (other, across) = (self.other?, self.across?);
        Some(match across {
            Across::Chord => other.length() * (1.0 - u / self.long),
            Across::Circle(centre, radius) => {
                let way = unit(other)?;
                let from = self.w * u - centre;
                let b = from.dot(way);
                let gap = b * b - (from.dot(from) - radius * radius);
                -b - gap.max(0.0).sqrt()
            }
        })
    }

    /// Whether the piece under `run` is one that the Boolean can't be given (#3873): it takes two sides about
    /// twice the resolution apart, or less, for one, at some places up to 2.6 times. The limits are measured, on
    /// steps, slopes of 5 to 75 degrees and falling tops, turned and far from the origin: joined, only a slope's
    /// piece fails, whose sides meet in an edge; taken away, a step's too.
    fn is_low(&self, run: &[Stretch]) -> bool {
        let mut over = run.iter().filter(|t| t.top.lie == Lie::Over);
        let Some(first) = over.next() else {
            return false;
        };
        let from = first.span[0];
        let last = over.next_back().unwrap_or(first);
        let high = (run.iter())
            .map(|t| self.highest(t, self.long))
            .fold(0.0, f64::max);
        // from the corner on the face to a chamfer
        let wide = match self.across {
            Some(Across::Chord) => self.depth(from).map(|deep| {
                let long = last.span[1] - from;
                long * deep / scx_num::fmath::hypot(long, deep).max(f64::MIN_POSITIVE)
            }),
            _ => None,
        };
        let low = self.up(&first.top, from, from);
        let slopes = low < 2.0 * self.zone && high > 2.0 * low;
        let round = !matches!(self.across, Some(Across::Chord));
        let (least_high, least_wide) = match (self.fill, slopes) {
            (true, true) => (2.01, 1.42),
            (true, false) => (0.0, 1.1),
            (false, true) => (2.9, 2.5),
            (false, false) => (if round { 2.1 } else { 1.999 }, 1.1),
        };
        high < least_high * self.zone || wide.is_some_and(|w| w < least_wide * self.zone)
    }

    /// How far `t` lies above the level face at `u`; of a plane along the edge, as at `mid`.
    fn up(&self, t: &Top, u: f64, mid: f64) -> f64 {
        let u = if t.lie == Lie::Over { u } else { mid };
        let q = self.w * u;
        t.over(self.at, q, self.out) - self.level.over(self.at, q, self.out)
    }

    /// Reads `sides` up to the foot into `found`.
    fn read(
        &self,
        sides: &[Side],
        found: &mut Found,
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let along = |p: Point3| (p - self.at).dot(self.w);
        let mut all = vec![Stretch {
            top: self.level,
            span: [0.0, self.long],
        }];
        let mut end = self.long;
        for s in sides {
            crate::opening::pay(budget, cx.stop)?;
            let (u, to) = (along(s.from), along(s.to));
            // what is nearer the foot than the resolution is no part of the top there
            if u >= self.long - self.zone {
                break;
            }
            let rise = (s.to - s.from).dot(self.out);
            let upright = (to - u).abs() <= self.tol;
            if to < u - self.tol {
                // it leads back over itself
                end = u;
                break;
            }
            let high = |p: Point3| -self.level.over(p, Vec3::new(0.0, 0.0, 0.0), self.out);
            if upright && rise < 0.0 && high(s.from) <= self.zone {
                // the end of the part, or a step down from the level face
                end = u;
                break;
            }
            let straight = matches!(
                self.body.edge(s.edge).map(scx_brep::Edge::shape),
                Some(EdgeShape::Curve { curve, interval })
                    if curve.line_within_paid(*interval, self.tol, || crate::insert::spend(budget, cx.stop))?.is_some()
            );
            let next = top(self.body, s.face, self.out, flats, budget, cx)?;
            let next = next.filter(|t| straight && (t.lie != Lie::Over || t.n.dot(self.out) > 0.0));
            let Some(mut next) = next.filter(|t| upright != (t.lie == Lie::Over)) else {
                // no plane that is followed: it is told where a place on it lies above the level face
                if let Some(last) = all.last_mut() {
                    last.span[1] = u;
                }
                self.runs(&all, found, budget, cx)?;
                if !self.is_thin(u) && self.climbs(s, budget, cx)? {
                    found.face = found.face.or(Some(s.face));
                }
                if found.face.is_some() {
                    found.known = false;
                }
                if found.face.is_some() || upright {
                    return Ok(());
                }
                // one that falls is the blend's own
                end = u;
                break;
            };
            if upright {
                next.lie = if rise > 0.0 { Lie::Up } else { Lie::Down };
            }
            let Some(last) = all.last_mut() else { break };
            if next.lie == Lie::Over
                && last.top.lie == Lie::Over
                && one_plane(&last.top, &next, self.at, self.long, self.tol)
            {
                continue;
            }
            last.span[1] = u;
            all.push(Stretch {
                top: next,
                span: [u, self.long],
            });
        }
        if let Some(last) = all.last_mut() {
            last.span[1] = end.max(last.span[0]);
        }
        self.runs(&all, found, budget, cx)
    }

    /// How high above the level face `t` comes on its stretch before `end`.
    fn highest(&self, t: &Stretch, end: f64) -> f64 {
        let [a, b] = [t.span[0], t.span[1].min(end)];
        if t.top.lie == Lie::Over {
            self.up(&t.top, a, a).max(self.up(&t.top, b, b))
        } else {
            f64::NEG_INFINITY
        }
    }

    /// Where on its stretch `t` first counts as higher than the level face.
    fn from(&self, t: &Stretch) -> f64 {
        let u = t.span[0];
        let (low, by) = (self.up(&t.top, u, u), self.up(&t.top, u + 1.0, u + 1.0));
        if t.top.lie == Lie::Over && low < self.zone && by > low {
            u + (self.zone - low) / (by - low)
        } else {
            u
        }
    }

    /// The runs of `all` that bend down only and come above the level face.
    fn runs(
        &self,
        all: &[Stretch],
        found: &mut Found,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let first = all
            .iter()
            .position(|t| counts(self.highest(t, self.long), self.zone));
        let first = first.filter(|&i| all.get(i).is_some_and(|t| !self.is_thin(self.from(t))));
        let Some(first) = first else {
            return Ok(());
        };
        // a step is told by its wall
        let wall = |i: usize| all.get(i).filter(|t| t.top.lie == Lie::Up);
        let named = first
            .checked_sub(1)
            .and_then(wall)
            .or_else(|| all.get(first));
        found.face = found.face.or_else(|| named.map(|t| t.top.face));
        // each run by its first stretch and the one past its last
        let mut runs: Vec<[usize; 2]> = Vec::new();
        for (i, pair) in all.windows(2).enumerate() {
            crate::opening::pay(budget, cx.stop)?;
            let [a, b] = pair else { continue };
            let up = match (a.top.lie, b.top.lie) {
                (_, Lie::Up) | (Lie::Down, Lie::Over) => true,
                (_, Lie::Down) | (Lie::Up, Lie::Over) => false,
                (Lie::Over, Lie::Over) => {
                    let u = b.span[0] + self.long;
                    self.up(&b.top, u, u) > self.up(&a.top, u, u)
                }
            };
            match runs.last_mut() {
                Some(run) if !up => run[1] = i + 2,
                _ => runs.push([i + 1, i + 2]),
            }
        }
        let of = |r: &[usize; 2]| all.get(r[0]..r[1]).unwrap_or_default();
        runs.retain(|r| {
            of(r)
                .iter()
                .any(|t| counts(self.highest(t, self.long), self.zone))
        });
        let q0 = Vec3::new(0.0, 0.0, 0.0);
        let base = |u: f64| self.level.over(self.at, self.w * u, self.out);
        let mut asked = Vec::new();
        let mut before = 0;
        for (i, t) in all.iter().enumerate() {
            crate::opening::pay(budget, cx.stop)?;
            while runs.get(before).is_some_and(|r| r[1] <= i) {
                before += 1;
            }
            let [a, b] = t.span;
            if t.top.lie != Lie::Over || b - a <= self.tol {
                continue;
            }
            let own = runs.get(before).is_some_and(|r| r[0] <= i);
            for u in [a, b] {
                let h = self.up(&t.top, u, u).max(0.0);
                found.by = found.by.max(h);
                found.reach[1] = found.reach[1].max(h + base(u));
                asked.push(Asked {
                    u,
                    own: own.then_some(i),
                    before,
                    after: before + usize::from(own),
                    is: h,
                });
            }
        }
        let height = |i: usize, u: f64| {
            all.get(i)
                .map_or(f64::NEG_INFINITY, |t| self.up(&t.top, u, u))
        };
        let across = |i: usize| all.get(i).is_some_and(|t| t.top.lie == Lie::Over);
        let ends: Vec<[Option<usize>; 2]> = (runs.iter())
            .map(|r| [r[0], r[1] - 1].map(|i| across(i).then_some(i)))
            .collect();
        let most = highest_run(&ends, &asked, &height, &mut |n| {
            crate::insert::spend_units(budget, cx.stop, n)
        })?;
        let agrees = (most.iter().zip(&asked)).all(|(most, q)| (most - q.is).abs() <= self.tol);
        // nor over the edge or the other foot, where the top is the other face's
        let foot = self.w * self.long;
        let other = self.other.unwrap_or(q0);
        let clear = runs.iter().all(|r| {
            [q0, other].into_iter().all(|q| {
                let up =
                    |t: &Top| t.over(self.at, q, self.out) - self.level.over(self.at, q, self.out);
                of(r)
                    .iter()
                    .map(|t| up(&t.top))
                    .fold(f64::INFINITY, f64::min)
                    <= self.tol
            })
        });
        for q in [q0, foot, other] {
            let h = self.level.over(self.at, q, self.out);
            found.reach = [found.reach[0].min(h), found.reach[1].max(h)];
        }
        found.known &= agrees && clear && self.other.is_some();
        found.runs.extend(runs.iter().map(|r| Run {
            tops: of(r).iter().map(|t| t.top).collect(),
            low: self.is_low(of(r)),
        }));
        Ok(())
    }

    /// Whether a place of the edge at `s` lies above the level face before the foot. Only a place found
    /// says so.
    fn climbs(&self, s: &Side, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, InsertError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(s.edge).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        for i in 0..=64 {
            crate::opening::pay(budget, cx.stop)?;
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
            let q = curve.point(t) - self.at;
            let u = q.dot(self.w);
            let over = q.dot(self.out) - self.level.over(self.at, self.w * u, self.out);
            if u < self.long && counts(over, self.tol) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// A place of the top the runs are held against.
struct Asked {
    u: f64,
    /// The stretch it is on, where that is one of a run.
    own: Option<usize>,
    /// How many runs end before it, and the first that starts after it.
    before: usize,
    after: usize,
    /// How high the top is there.
    is: f64,
}

/// How high the runs come at each of `asked`, in the order of the top, at least nothing.
///
/// Each stretch of a run bends down from the one before, so within its span the run is as high as the stretch
/// there, before it as its first stretch carried on, past it as its last: `ends` has the two, none where the run
/// begins or ends with a wall. So the highest of the others is that of lines, asked at places known before, and
/// a line is above another on one side of one place only: a tree over the places holds at each node the line
/// highest at its middle, and passes the other on to the side where it still may win. `height` is that of a
/// stretch carried on to a place, `pay` is told of each line read.
///
/// # Errors
///
/// The one `pay` gives.
fn highest_run<E>(
    ends: &[[Option<usize>; 2]],
    asked: &[Asked],
    height: &dyn Fn(usize, f64) -> f64,
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<Vec<f64>, E> {
    let sorting = u64::from((asked.len() + 1).ilog2()) + 1;
    pay(asked.len() as u64 * sorting)?;
    let mut places: Vec<f64> = asked.iter().map(|q| q.u).collect();
    places.sort_by(f64::total_cmp);
    places.dedup();
    let mut most: Vec<f64> = Vec::with_capacity(asked.len());
    for q in asked {
        most.push(q.own.map_or(0.0, |i| height(i, q.u)).max(0.0));
    }
    // from the edge on, the runs that ended; and back from the foot, those yet to come
    let mut past = Highest::over(&places);
    let mut runs = ends.iter().map(|r| r[1]);
    let mut taken = 0;
    for (q, most) in asked.iter().zip(&mut most) {
        while taken < q.before {
            taken += 1;
            if let Some(line) = runs.next().flatten() {
                past.add(line, height, pay)?;
            }
        }
        *most = most.max(past.at(q.u, height, pay)?);
    }
    let mut ahead = Highest::over(&places);
    let mut runs = ends.iter().rev().map(|r| r[0]);
    let mut left = ends.len();
    for (q, most) in asked.iter().zip(&mut most).rev() {
        while left > q.after {
            left -= 1;
            if let Some(line) = runs.next().flatten() {
                ahead.add(line, height, pay)?;
            }
        }
        *most = most.max(ahead.at(q.u, height, pay)?);
    }
    Ok(most)
}

/// The highest of some lines at the places `places`, ascending ([`highest_run`]).
struct Highest<'a> {
    places: &'a [f64],
    /// The tree's lines, the root at 1 and the halves of the node `n` at `2 n` and `2 n + 1`.
    lines: BTreeMap<usize, usize>,
}

impl<'a> Highest<'a> {
    const fn over(places: &'a [f64]) -> Self {
        Self {
            places,
            lines: BTreeMap::new(),
        }
    }

    fn add<E>(
        &mut self,
        mut line: usize,
        height: &dyn Fn(usize, f64) -> f64,
        pay: &mut dyn FnMut(u64) -> Result<(), E>,
    ) -> Result<(), E> {
        let (mut low, mut high, mut node) = (0_usize, self.places.len().saturating_sub(1), 1);
        loop {
            pay(1)?;
            let mid = low.midpoint(high);
            let higher = |a: usize, b: usize, k: usize| {
                (self.places.get(k)).is_some_and(|&u| height(a, u) > height(b, u))
            };
            let Some(&held) = self.lines.get(&node) else {
                self.lines.insert(node, line);
                return Ok(());
            };
            let (keep, other) = if higher(line, held, mid) {
                (line, held)
            } else {
                (held, line)
            };
            let (before, after) = (higher(other, keep, low), higher(other, keep, high));
            self.lines.insert(node, keep);
            if low == high {
                return Ok(());
            } else if before {
                (high, node) = (mid, 2 * node);
            } else if after {
                (low, node) = (mid + 1, 2 * node + 1);
            } else {
                return Ok(());
            }
            line = other;
        }
    }

    /// Less than any height where there is no line.
    fn at<E>(
        &self,
        u: f64,
        height: &dyn Fn(usize, f64) -> f64,
        pay: &mut dyn FnMut(u64) -> Result<(), E>,
    ) -> Result<f64, E> {
        let k = self.places.partition_point(|p| *p < u);
        let (mut low, mut high, mut node) = (0_usize, self.places.len().saturating_sub(1), 1);
        let mut most = f64::NEG_INFINITY;
        while let Some(&line) = self.lines.get(&node) {
            pay(1)?;
            most = most.max(height(line, u));
            let mid = low.midpoint(high);
            if low == high {
                break;
            } else if k <= mid {
                (high, node) = (mid, 2 * node);
            } else {
                (low, node) = (mid + 1, 2 * node + 1);
            }
        }
        Ok(most)
    }
}

/// Whether the top beside the end `v` of the round `r` comes to rise over the plane through `at` with the
/// normal `n` before the feet and nowhere falls below it: read off the sides of its two faces. `false` where
/// a side is not read.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12983: only at an end that stops on one plane: the sides of its two faces up to the feet
pub(super) fn only_rises(
    body: &Brep,
    r: &Round,
    (v, at, n): (VertexId, Point3, Vec3),
    tol: f64,
    (budget, stop): (&mut Budget, &scx_num::budget::Stop),
) -> Result<bool, crate::flat::Halt> {
    let (into, feet, _) = super::at_end(r, v);
    let away = -into;
    let mut rises = false;
    let zone = body.resolution().zone().mm();
    for (face, foot) in r.faces.into_iter().zip(feet) {
        let long = foot.length();
        let (Some(w), Some(f)) = (unit(foot), body.face(face)) else {
            return Ok(false);
        };
        let mut u = None;
        for x in f.uses() {
            crate::flat::pay(1, budget, stop)?;
            if x.record().edge == r.edge {
                u = Some(x);
                break;
            }
        }
        let Some(mut u) = u else {
            return Ok(false);
        };
        let onward = u.end().id() == v;
        loop {
            crate::flat::pay(1, budget, stop)?;
            u = if onward { u.next() } else { u.prev() };
            let edge = u.record().edge;
            let Some(EdgeShape::Curve { curve, interval }) = body
                .edge(edge)
                .filter(|_| edge != r.edge)
                .map(scx_brep::Edge::shape)
            else {
                return Ok(false);
            };
            let to = if onward { u.end() } else { u.start() }.point();
            let from = if onward { u.start() } else { u.end() }.point();
            let (a, b) = ((from - at).dot(w), (to - at).dot(w));
            // what is past the foot does not end the blend: a line's part before it
            let over = |p: Point3| (p - at).dot(n) * n.dot(away).signum();
            let line = curve
                .line_within_paid(*interval, tol, || crate::opening::pay(budget, stop))?
                .is_some();
            let (low, high) = if line {
                let k = if b > long { (long - a) / (b - a) } else { 1.0 };
                let (p, q) = (over(from), over(from + (to - from) * k.clamp(0.0, 1.0)));
                (p.min(q), p.max(q))
            } else {
                match distance_range(curve, *interval, at, n * n.dot(away).signum()) {
                    Some(range) => range,
                    None => return Ok(false),
                }
            };
            if low < -tol {
                return Ok(false);
            }
            // nor does what is higher than the resolution only nearer the foot than that
            let (start, end) = (over(from), over(to));
            let up = if line && start < zone && end > start {
                a + (b - a) * (zone - start) / (end - start)
            } else {
                a
            };
            rises |= counts(high, zone) && up < long - zone;
            if b >= long - tol {
                break;
            }
            if b < a - tol {
                return Ok(false);
            }
        }
    }
    Ok(rises)
}

/// `made`, the blend that ends on the level face at each of `rises`, or at the cap its pieces begin at, run on up the
/// top there: their pieces joined, or taken.
///
/// # Errors
///
/// [`InsertError::RunOn`] where a piece is not built or something open lies beside it; a spent budget, a
/// stop, a defect.
// perf: PF12983: only at an end asked to run on: a region, a half space for each plane about it and a
// Boolean with the part for each piece
pub(crate) fn join(
    rises: &[Rise],
    body: &Brep,
    made: Blended,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut going = Going::new(made);
    let before = budget.used();
    for rise in rises {
        let follow = rise.follow.as_ref().ok_or_else(|| rise.refused())?;
        // the sides of the pieces that no face of the part met: a later piece may take one away
        let mut bare: BTreeSet<FaceId> = BTreeSet::new();
        for run in &follow.runs {
            if run.low {
                return Err(rise.refused());
            }
            let (w, sides) = piece((rise, follow), run, body, budget, cx)?;
            let op = if rise.fill {
                BooleanOp::Union
            } else {
                BooleanOp::Subtract
            };
            let step = crate::balance::nested(budget, cx, |cx| {
                boolean(&going.at, &w, op, cx).map_err(CreaseError::Boolean)
            })
            .map_err(|e| rise.of(e))?;
            // (the piece is the second operand; the part's own faces have the same ids)
            let of = |o: &Origin| match *o {
                Origin::Operand(k, Entity::Face(g)) if k.index() == 1 => Some(g),
                _ => None,
            };
            let mut rounds: Vec<FaceId> = Vec::new();
            let mut open: Vec<FaceId> = Vec::new();
            for (f, os) in &step.changes.faces.created {
                crate::insert::spend_units(budget, cx.stop, 1 + os.as_slice().len() as u64)?;
                if os.iter().any(|o| of(o).is_some_and(|g| g == sides.round)) {
                    rounds.push(*f);
                }
                if os
                    .iter()
                    .any(|o| of(o).is_some_and(|g| sides.bare.contains(&g)))
                {
                    open.push(*f);
                }
            }
            let kept = going.on(rise, step, budget, cx)?;
            let mut still: BTreeSet<FaceId> = open.into_iter().collect();
            for f in bare {
                crate::opening::pay(budget, cx.stop)?;
                still.extend(kept.of(f));
            }
            bare = still;
            going.rounds(rise, rounds, budget, cx)?;
        }
        // a hole was closed, or what stood on the slope is left hanging
        if !bare.is_empty() {
            return Err(rise.refused());
        }
    }
    going.done(budget.used() - before, budget, cx)
}

/// A blend and what was joined to it or taken from it since.
struct Going {
    at: Brep,
    changes: Changes,
    faces: Vec<MadeFace>,
    corners: Vec<crate::MadeCorner>,
    ends: Vec<crate::EndRecord>,
    /// What was said of an entity the blend used up, a pick, and what was said of the body.
    of_picks: Vec<Warning>,
    said: Report<crate::insert::NoItems>,
}

impl Going {
    fn new(made: Blended) -> Self {
        let Blended {
            done,
            made: faces,
            corners,
            ends,
        } = made;
        let mut said = done.report;
        let gone = |w: &Warning| crate::split_back::gone(&done.body, w.entity);
        let (of_picks, of_body) = said.warnings.into_iter().partition(gone);
        said.warnings = of_body;
        Self {
            at: done.body,
            changes: done.changes,
            faces,
            corners,
            ends,
            of_picks,
            said,
        }
    }

    /// Goes on to `step`, the Boolean of the piece at `rise`: where each face went.
    fn on(
        &mut self,
        rise: &Rise,
        step: Done<NoItems>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<KeptIndex<FaceId>, InsertError> {
        let mut pay = |n: usize| crate::insert::spend_units(budget, cx.stop, n as u64);
        pay(step.body.regions().len() + self.at.regions().len())?;
        if solids(&step.body) != solids(&self.at) {
            return Err(rise.refused());
        }
        let kept = step.changes.faces.kept_index(&mut pay)?;
        let mut faces: Vec<MadeFace> = Vec::with_capacity(self.faces.len());
        for m in &self.faces {
            pay(1)?;
            for face in kept.of(m.face) {
                pay(1)?;
                faces.push(MadeFace { face, ..m.clone() });
            }
        }
        self.faces = faces;
        if !self.corners.is_empty() {
            let of = self.corners.iter().flat_map(|c| c.faces().iter().copied());
            let pieces = crate::made_corner::Pieces::of(of, &step.changes, &mut pay)?;
            for c in &mut self.corners {
                c.carried_by(&pieces, &step.body, &mut pay)?;
            }
        }
        pay(self.said.warnings.len() + self.said.raised.len() + step.report.warnings.len())?;
        let said = core::mem::replace(&mut self.said, Report::empty(0));
        self.said = crate::insert::retold(said, &self.at, &step.changes, &step.body);
        self.said.extend(step.report.kind());
        let changes = core::mem::take(&mut self.changes);
        self.changes = changes.then_by(step.changes, &step.body, |o| o, &mut pay)?;
        self.at = step.body;
        Ok(kept)
    }

    /// Counts the new faces `rounds` of the piece at `rise` among the blend's.
    fn rounds(
        &mut self,
        rise: &Rise,
        rounds: Vec<FaceId>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let mut known: BTreeSet<FaceId> = BTreeSet::new();
        let mut like = None;
        for m in &self.faces {
            crate::opening::pay(budget, cx.stop)?;
            known.insert(m.face);
            if like.is_none() && (m.edge == rise.piece || m.edge == rise.edge) {
                like = Some(m.clone());
            }
        }
        let Some(like) = like else { return Ok(()) };
        for face in rounds {
            crate::opening::pay(budget, cx.stop)?;
            if known.insert(face) {
                self.faces.push(MadeFace {
                    face,
                    ..like.clone()
                });
            }
        }
        Ok(())
    }

    /// The blend as it is now, `work` more than it told.
    fn done(self, work: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<Blended, InsertError> {
        let used = budget.used();
        let changes = crate::carry_on::own_by(self.changes, &self.faces, |n| {
            crate::insert::spend_units(budget, cx.stop, n as u64)
        })?;
        let work = self.said.work + work + (budget.used() - used);
        let mut report = crate::insert::reported(&self.at, 0).then(self.said);
        report.work = work;
        report.warnings.extend(self.of_picks);
        report.warnings.sort();
        report.warnings.dedup();
        let mut out = Blended::new(
            Done::new(self.at, changes, report),
            self.faces,
            self.corners,
        );
        out.ends = self.ends;
        Ok(out)
    }
}

/// `made`, a blend that ends on each of the faces at `rises`, stopped at the level face there: what a fill has
/// past it is taken off, and what a cut took past it is given back.
///
/// # Errors
///
/// [`InsertError::RunOn`] where that is not built; a spent budget, a stop, a defect.
// perf: PF12983: only at an end that stops where a slope starts at the end itself: for each piece a region and two
// Booleans
pub(crate) fn stopped(
    rises: &[Rise],
    body: &Brep,
    made: Blended,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut going = Going::new(made);
    let before = budget.used();
    for rise in rises {
        let follow = rise.follow.as_ref().ok_or_else(|| rise.refused())?;
        // of the piece, what the blend filled and what it cut
        let (own, op) = if rise.fill {
            (BooleanOp::Subtract, BooleanOp::Subtract)
        } else {
            (BooleanOp::Intersect, BooleanOp::Union)
        };
        for run in &follow.runs {
            let (w, _) = piece((rise, follow), run, body, budget, cx)?;
            let mut step = |a: &Brep, b: &Brep, op: BooleanOp| {
                crate::balance::nested(budget, cx, |cx| {
                    boolean(a, b, op, cx).map_err(CreaseError::Boolean)
                })
                .map_err(|e| rise.of(e))
            };
            let tool = step(&w, body, own)?.body;
            let step = step(&going.at, &tool, op)?;
            going.on(rise, step, budget, cx)?;
        }
    }
    going.done(budget.used() - before, budget, cx)
}

/// The faces of a piece: the blend's, and those that must lie on the part.
struct Sides {
    round: FaceId,
    bare: BTreeSet<FaceId>,
}

/// The blend's region above the level face, or past the cap the piece begins at, and below each plane of `run`.
fn piece(
    (rise, follow): (&Rise, &Follow),
    Run { tops: run, .. }: &Run,
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Sides), InsertError> {
    let r = &follow.round;
    let fail = || rise.refused();
    let at = body
        .vertex(rise.v)
        .map(scx_brep::Vertex::point)
        .ok_or_else(fail)?;
    let size = r.feet[0].length().max(r.feet[1].length());
    let [low, high] = follow.reach;
    let room = 0.5 * size + (high - low);
    // square ends clear of the piece, in the edge's order
    let square = |past: f64, keeps: Vec3| -> Option<Cut> {
        let cap = plane_cap(r, rise.v, at + follow.out * past, follow.level.face, keeps)?;
        Some(Cut {
            normal: keeps,
            on: None,
            ..cap
        })
    };
    let (near, far) = (
        square(follow.from.unwrap_or(low - room), follow.out),
        square(high + room, -follow.out),
    );
    let (near, far) = (near.ok_or_else(fail)?, far.ok_or_else(fail)?);
    let cuts = if r.ends[0] == rise.v {
        [far, near]
    } else {
        [near, far]
    };
    let wall = |t: &Top, normal: Vec3| FillWall {
        wall: Continued::Plane { at: t.at, normal },
        face: t.face,
        within: None,
    };
    let mut walls = Vec::new();
    if follow.from.is_none() {
        walls.push(wall(&follow.level, -follow.level.n));
    }
    walls.extend(run.iter().map(|t| wall(t, t.n)));
    let (w, _) = region(r, &cuts, &walls, None, body, budget, cx)
        .map_err(|e| rise.of(e))?
        .map_err(|_| fail())?;
    let tol = cx.doc.resolution().approx().mm();
    let on = |s: &Surface, q: Point3| match s {
        Surface::Plane(p) => (q - p.frame().origin()).dot(p.frame().z().into()).abs() <= tol,
        Surface::Cylinder(c) => {
            let (z, d): (Vec3, Vec3) = (c.frame().z().into(), q - c.frame().origin());
            ((d - z * d.dot(z)).length() - c.radius().mm()).abs() <= tol
        }
        _ => true,
    };
    // the blend's own face is through both feet and not through the edge
    let feet = r.feet.map(|f| r.start + f);
    let is_round = |s: &Surface| {
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
            || (feet.iter().all(|q| on(s, *q)) && !on(s, r.start))
    };
    let is_top = |s: &Surface| {
        matches!(s, Surface::Plane(p) if run.iter().any(|t| {
            Vec3::from(p.frame().z()).cross(t.n).length() <= 1e-9 && on(s, t.at)
        }))
    };
    let mut round = None;
    let mut bare = BTreeSet::new();
    for f in w.faces() {
        if is_round(f.surface()) {
            round = Some(f.id());
        } else if !(rise.fill && is_top(f.surface())) {
            bare.insert(f.id());
        }
    }
    let round = round.ok_or_else(fail)?;
    Ok((w, Sides { round, bare }))
}

#[cfg(test)]
mod tests {
    use super::*;

    type Runs = Vec<[usize; 2]>;
    type Places = Vec<(usize, f64)>;

    /// A stretch of a drawn top: its line `h = a u + b`, or a wall.
    #[derive(Clone, Copy)]
    enum Part {
        Line(f64, f64),
        Up,
        Down,
    }

    /// The highest run at each place, each run read whole.
    fn slow(parts: &[Part], runs: &[[usize; 2]], asked: &[(usize, f64)]) -> Vec<f64> {
        let one = |r: &[usize; 2], (at, u): (usize, f64)| {
            (r[0]..r[1])
                .map(|i| match parts[i] {
                    Part::Line(a, b) => a * u + b,
                    Part::Up if at > i => f64::INFINITY,
                    Part::Down if at < i => f64::INFINITY,
                    _ => f64::NEG_INFINITY,
                })
                .fold(f64::INFINITY, f64::min)
        };
        (asked.iter())
            .map(|&q| runs.iter().map(|r| one(r, q)).fold(0.0, f64::max))
            .collect()
    }

    /// A top of `n` bends that go up and down by turns, with a step at every seventh; its lines, its runs and the
    /// ends of its stretches.
    fn drawn(n: usize) -> (Vec<Part>, Runs, Places) {
        let mut seed = 7_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            f64::from((seed >> 40) as u32) / f64::from(1_u32 << 24)
        };
        let (mut parts, mut asked) = (vec![Part::Line(0.0, 0.0)], vec![]);
        let mut runs: Vec<[usize; 2]> = vec![];
        let (mut u, mut h, mut steep) = (1.0, 0.0, 0.0);
        let mut last = 0; // of the last part: 0 a line, 1 a wall up, 2 a wall down
        for k in 0..n {
            if k % 7 == 6 {
                let by = next() - 0.5;
                h += by;
                parts.push(if by > 0.0 { Part::Up } else { Part::Down });
                last = if by > 0.0 { 1 } else { 2 };
                let i = parts.len();
                match runs.last_mut() {
                    Some([_, end]) if last == 2 => *end = i,
                    _ => runs.push([i - 1, i]),
                }
            }
            let was = steep;
            steep = 3.0 * next() - 1.5;
            let to = u + 0.1 + next();
            parts.push(Part::Line(steep, h - steep * u));
            let i = parts.len();
            match runs.last_mut() {
                Some([_, end]) if last == 1 || (last == 0 && steep < was) => *end = i,
                _ => runs.push([i - 1, i]),
            }
            asked.extend([(i - 1, u), (i - 1, to)]);
            h += steep * (to - u);
            (u, last) = (to, 0);
        }
        (parts, runs, asked)
    }

    fn quick(
        parts: &[Part],
        runs: &[[usize; 2]],
        asked: &[(usize, f64)],
        most: u64,
    ) -> Result<(Vec<f64>, u64), u64> {
        let line = |i: usize| matches!(parts[i], Part::Line(..)).then_some(i);
        let ends: Vec<_> = runs.iter().map(|r| [r[0], r[1] - 1].map(line)).collect();
        let height = |i: usize, u: f64| match parts[i] {
            Part::Line(a, b) => a * u + b,
            _ => f64::NAN,
        };
        let asked: Vec<Asked> = (asked.iter())
            .map(|&(i, u)| {
                let before = runs.iter().filter(|r| r[1] <= i).count();
                let own = runs.iter().any(|r| r[0] <= i && i < r[1]);
                Asked {
                    u,
                    own: own.then_some(i),
                    before,
                    after: before + usize::from(own),
                    is: 0.0,
                }
            })
            .collect();
        let mut paid = 0;
        let found = highest_run(&ends, &asked, &height, &mut |n| {
            paid += n;
            if paid > most { Err(paid) } else { Ok(()) }
        })?;
        Ok((found, paid))
    }

    /// The runs' ends give the height that every plane of every run gives, whichever runs are left out.
    #[test]
    fn the_highest_run_is_that_of_every_plane() {
        for n in [1, 2, 3, 8, 40, 200] {
            let (parts, runs, asked) = drawn(n);
            for leave in [usize::MAX, 2, 3] {
                let some: Vec<_> = (runs.iter().enumerate())
                    .filter(|(k, _)| k % leave != 1)
                    .map(|(_, r)| *r)
                    .collect();
                let want = slow(&parts, &some, &asked);
                let (found, _) = quick(&parts, &some, &asked, u64::MAX).unwrap();
                for (a, b) in found.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-9 * b.abs().max(1.0), "{n}: {a}, not {b}");
                }
            }
        }
    }

    /// The work grows with the bends and hardly more, and one unit less than all of it ends it.
    #[test]
    fn the_highest_run_is_paid_for() {
        let work = |n: usize, most: u64| {
            let (parts, runs, asked) = drawn(n);
            quick(&parts, &runs, &asked, most).map(|(_, paid)| paid)
        };
        let (few, many) = (work(50, u64::MAX).unwrap(), work(200, u64::MAX).unwrap());
        assert!(many < 6 * few, "{few}, {many}");
        assert_eq!(work(50, few), Ok(few));
        assert!(work(50, few - 1).is_err() && work(50, 0).is_err());
    }
}
