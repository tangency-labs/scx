// Written for solidcorex. Apache-2.0.
//! Sides of several faces that run smoothly into each other: a boss with a slot's outline, one
//! with rounded corners, a rib that leaves a boss in a fillet.
//!
//! All of them stand along one axis. Square to it a side is a chain of lines and arcs, its
//! [`Link`]s, each tangent to the next, and the ball keeps `r` from both chains: its centre is
//! where the chains, each moved out by `r`, cross in front of the gap and behind it. It touches
//! one link of each side, which in front may be another than behind. The rounds are cylinders, as
//! between two plain walls, and the filling runs along every link between its contacts.
//!
//! **Where a chain ends.** At a sharp edge, or at a face that is no wall. Where it goes on
//! smoothly past the faces asked, the next faces are read as well: a round that touches one, or
//! a filling that would run along one, is refused naming it ([`BetweenError::RunsOn`]).
//!
//! **Not built.** Faces of one side that do not run into each other
//! ([`BetweenError::SeveralWalls`]), a tapered face in a chain or beside one
//! ([`BetweenError::Wall`]), walls that touch or cross ([`BetweenError::WallsCross`]), and ends
//! that are not square to the axis ([`BetweenError::EndNotSquare`]).

use core::f64::consts::TAU;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::rc::Rc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, RegionId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::blocks::ends_along;
use super::lid::{self, Work};
use super::section::{Ball, Pair, Shape, waist};
use super::wall::{self, Cut, CutKind, End, Floors, Level, Reach, Read, Rim, STRAY, Seat};
use super::{
    Asked, BetweenAsk, BetweenError, Filled, Filling, LEAST_ZONES, MadeBetween, Placing,
    definition, named_rounds, of_the_body, placed, prism, radius, restated, shared_edges, united,
};
use crate::MadeBlend;

/// The most two links' ways out differ where the chain runs smoothly from one to the next.
const SMOOTH: f64 = 1e-6;

/// What a link is square to the axis.
#[derive(Debug, Clone, Copy)]
enum Form {
    /// A line: a point of it, and the way out of the material.
    Flat { at: Point2, out: Vec2 },
    /// A circle. `hollow` where the material is outside it.
    Round {
        centre: Point2,
        radius: f64,
        hollow: bool,
    },
}

impl Form {
    /// The way out of the material beside `p`.
    fn out(&self, p: Point2) -> Vec2 {
        match *self {
            Self::Flat { out, .. } => out,
            Self::Round { centre, hollow, .. } => {
                let away = p - centre;
                away * (if hollow { -1.0 } else { 1.0 } / away.length())
            }
        }
    }

    /// How far on `p` lies along it, with the way out on the right.
    fn along(&self, p: Point2) -> f64 {
        match *self {
            Self::Flat { at, out } => out.cross(p - at),
            Self::Round {
                centre,
                radius,
                hollow,
            } => {
                let d = p - centre;
                let angle = fmath::atan2(d.y, d.x);
                if hollow {
                    -angle * radius
                } else {
                    angle * radius
                }
            }
        }
    }

    /// The point `s` along it.
    fn point(&self, s: f64) -> Point2 {
        match *self {
            Self::Flat { at, out } => at + Vec2::new(-out.y, out.x) * s,
            Self::Round {
                centre,
                radius,
                hollow,
            } => {
                let angle = if hollow { -s / radius } else { s / radius };
                centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * radius
            }
        }
    }

    /// How far it runs before it comes round to where it was.
    fn round(&self) -> f64 {
        match self {
            Self::Flat { .. } => f64::INFINITY,
            Self::Round { radius, .. } => TAU * radius,
        }
    }

    /// Its point nearest to `p`.
    fn foot(&self, p: Point2) -> Point2 {
        match *self {
            Self::Flat { at, out } => p - out * (p - at).dot(out),
            Self::Round { centre, radius, .. } => {
                let away = p - centre;
                centre + away * (radius / away.length())
            }
        }
    }

    /// Where the centre of a ball of radius `r` that touches it runs: `None` where the ball does
    /// not go into it.
    fn moved(&self, r: f64) -> Option<Self> {
        match *self {
            Self::Flat { at, out } => Some(Self::Flat {
                at: at + out * r,
                out,
            }),
            Self::Round {
                centre,
                radius,
                hollow,
            } => {
                let radius = if hollow { radius - r } else { radius + r };
                (radius > 0.0).then_some(Self::Round {
                    centre,
                    radius,
                    hollow,
                })
            }
        }
    }

    /// Whether `other` is this one within `tol` as far as `far` from its point.
    fn is(&self, other: &Self, far: f64, tol: f64) -> bool {
        match (*self, *other) {
            (Self::Flat { at, out }, Self::Flat { at: to, out: n }) => {
                out.dot(n) > 0.0 && out.cross(n).abs() * far + (to - at).dot(out).abs() <= tol
            }
            (
                Self::Round {
                    centre,
                    radius,
                    hollow,
                },
                Self::Round {
                    centre: c,
                    radius: r,
                    hollow: h,
                },
            ) => hollow == h && (c - centre).length() <= tol && (r - radius).abs() <= tol,
            _ => false,
        }
    }

    /// Where the lines or circles of the two cross.
    fn crossings(&self, other: &Self) -> [Option<Point2>; 2] {
        // the two points `half` either way of `p` along `way`
        let either = |p: Point2, way: Vec2, half2: f64| {
            if !(half2 >= 0.0 && half2.is_finite()) {
                return [None; 2];
            }
            [half2.sqrt(), -half2.sqrt()].map(|s| Some(p + way * s))
        };
        match (*self, *other) {
            (Self::Flat { at, out }, Self::Flat { at: to, out: n }) => {
                let way = Vec2::new(-out.y, out.x);
                let s = (to - at).dot(n) / way.dot(n);
                [s.is_finite().then(|| at + way * s), None]
            }
            (Self::Flat { at, out }, Self::Round { centre, radius, .. })
            | (Self::Round { centre, radius, .. }, Self::Flat { at, out }) => {
                let d = (centre - at).dot(out);
                let way = Vec2::new(-out.y, out.x);
                either(centre - out * d, way, (radius - d) * (radius + d))
            }
            (
                Self::Round { centre, radius, .. },
                Self::Round {
                    centre: to,
                    radius: r,
                    ..
                },
            ) => {
                let d = to - centre;
                let far = d.length();
                let s = (far + (radius - r) * (radius + r) / far) / 2.0;
                let way = Vec2::new(-d.y, d.x) * (1.0 / far);
                either(centre + d * (s / far), way, (radius - s) * (radius + s))
            }
        }
    }

    /// It in the axes `x` and the one to its left, from `origin`.
    fn seen(&self, origin: Point2, x: Vec2) -> Self {
        let turned = |v: Vec2| Vec2::new(v.dot(x), x.cross(v));
        let point = |p: Point2| {
            let v = turned(p - origin);
            Point2::new(v.x, v.y)
        };
        match *self {
            Self::Flat { at, out } => Self::Flat {
                at: point(at),
                out: turned(out),
            },
            Self::Round {
                centre,
                radius,
                hollow,
            } => Self::Round {
                centre: point(centre),
                radius,
                hollow,
            },
        }
    }
}

/// One line or arc of a side square to the axis, and the faces on it.
#[derive(Debug, Clone)]
struct Link {
    form: Form,
    /// One list for all the links on one line or circle: a side of many faces apart on one line has
    /// as many links there as faces.
    faces: Rc<[FaceId]>,
    /// Its ends, in the order it runs with the way out on the right; the two are one where it is a
    /// whole circle.
    ends: [Point2; 2],
    /// How long it is.
    long: f64,
    /// Where the chain came to it from, for one the side does not name.
    past: Option<EdgeId>,
}

impl Link {
    /// How far past its start `p` lies along it, below zero for one before it.
    fn at(&self, p: Point2) -> f64 {
        let [from, _] = self.ends;
        let round = self.form.round();
        let t = self.form.along(p) - self.form.along(from);
        if round.is_infinite() {
            return t;
        }
        let t = t.rem_euclid(round);
        // nearer to its start than to its end
        if t - self.long > round - t {
            t - round
        } else {
            t
        }
    }

    /// Whether it is a whole circle.
    fn whole(&self) -> bool {
        self.long >= self.form.round()
    }

    /// Its point nearest to `p`, and how far that is.
    fn near(&self, p: Point2) -> (f64, Point2) {
        let foot = self.form.foot(p);
        let on = self.at(foot);
        let near = if self.whole() || (0.0..=self.long).contains(&on) {
            foot
        } else {
            let [a, b] = self.ends;
            if (p - a).length() <= (p - b).length() {
                a
            } else {
                b
            }
        };
        ((p - near).length(), near)
    }
}

/// The part of a link the filling runs along.
#[derive(Debug, Clone, Copy)]
struct Piece {
    link: usize,
    ends: [Point2; 2],
}

/// A side, square to the axis: its links in the order they run, each smoothly into the next.
#[derive(Debug, Clone)]
struct Chain {
    links: Vec<Link>,
    /// Whether the last runs into the first.
    closed: bool,
    /// The edges the chain does not go on past, and where they stand.
    stops: Vec<(Point2, EdgeId)>,
}

impl Chain {
    fn near(&self, p: Point2) -> f64 {
        let near = self.links.iter().map(|l| l.near(p).0);
        near.fold(f64::INFINITY, f64::min)
    }

    /// The pieces from `from` on to `to`, each a link and a point of it. Where one is shorter than
    /// `least` its neighbour runs on in its place.
    fn between(
        &self,
        from: (usize, Point2),
        to: (usize, Point2),
        least: f64,
    ) -> Option<Vec<Piece>> {
        let mut out = Vec::new();
        let (mut link, mut at) = from;
        for _ in 0..=self.links.len() {
            let on = self.links.get(link)?;
            if link == to.0 && (on.whole() || on.at(to.1) > on.at(at)) {
                out.push(Piece {
                    link,
                    ends: [at, to.1],
                });
                break;
            }
            let [_, end] = on.ends;
            out.push(Piece {
                link,
                ends: [at, end],
            });
            at = end;
            link += 1;
            if link == self.links.len() {
                if !self.closed {
                    return None;
                }
                link = 0;
            }
        }
        let long = |p: &Piece| {
            let ([a, b], link) = (p.ends, self.links.get(p.link)?);
            let t = link.form.along(b) - link.form.along(a);
            let round = link.form.round();
            Some(if round.is_infinite() {
                t
            } else {
                t.rem_euclid(round)
            })
        };
        if out.last().is_none_or(|p| p.link != to.0) {
            return None;
        }
        if out.len() > 1 && out.first().and_then(long)? <= least {
            out.remove(0);
            if let Some(first) = out.first_mut() {
                first.ends = [from.1, first.ends[1]];
            }
        }
        if out.len() > 1 && out.last().and_then(long)? <= least {
            out.pop();
            if let Some(last) = out.last_mut() {
                last.ends = [last.ends[0], to.1];
            }
        }
        Some(out)
    }
}

/// The faces of both sides, read square to one axis.
struct Reading<'a> {
    body: &'a Brep,
    sides: &'a [Vec<FaceId>; 2],
    seat: Seat,
    zone: f64,
}

/// The faces of one side that lie on one line or circle, and the stretches of it they take.
struct Same {
    form: Form,
    faces: Vec<FaceId>,
    over: Vec<[f64; 2]>,
    past: Option<EdgeId>,
}

impl<'a> Reading<'a> {
    /// Along the axis of the first round face of the two sides; `None` where there is none.
    fn new(body: &'a Brep, sides: &'a [Vec<FaceId>; 2]) -> Option<Self> {
        let frame = sides.iter().flatten().find_map(|&f| {
            let Surface::Cylinder(c) = body.face(f)?.surface() else {
                return None;
            };
            Some(c.frame())
        })?;
        let (z, x) = (Vec3::from(frame.z()), Vec3::from(frame.x()));
        let seat = Seat {
            origin: frame.origin(),
            x,
            y: z.cross(x),
            z,
        };
        Some(Self {
            body,
            sides,
            seat,
            zone: body.resolution().zone().mm(),
        })
    }

    fn flat(&self, p: Point3) -> Point2 {
        let d = p - self.seat.origin;
        Point2::new(d.dot(self.seat.x), d.dot(self.seat.y))
    }

    /// What `face` is square to the axis, and the solid it bounds.
    fn form(&self, face: FaceId) -> Result<(Form, RegionId), BetweenError> {
        let f = self.body.face(face).ok_or(BetweenError::NoFace { face })?;
        let (front, solid) =
            wall::material(self.body, face).ok_or(BetweenError::NotSolid { face })?;
        let far = wall::extent(self.body, &[face], self.seat.origin);
        let tol = self.zone * STRAY;
        let form = match f.surface() {
            Surface::Cylinder(c) => {
                let lean = Vec3::from(c.frame().z()).cross(self.seat.z).length();
                if lean * far > tol {
                    return Err(BetweenError::AxesLean {
                        angle: fmath::asin(lean.min(1.0)),
                    });
                }
                Form::Round {
                    centre: self.flat(c.frame().origin()),
                    radius: c.radius().mm(),
                    hollow: front == wall::turned_out(c),
                }
            }
            Surface::Plane(plane) => {
                let n = Vec3::from(plane.frame().z());
                if n.dot(self.seat.z).abs() * far > tol {
                    return Err(BetweenError::Wall { face });
                }
                let n = if front { -n } else { n };
                let out = Vec2::new(n.dot(self.seat.x), n.dot(self.seat.y));
                Form::Flat {
                    at: self.flat(plane.frame().origin()),
                    out: out * (1.0 / out.length()),
                }
            }
            _ => return Err(BetweenError::Wall { face }),
        };
        Ok((form, solid))
    }

    /// Where `edge` stands, for a line along the axis.
    fn upright(&self, edge: &Edge<'_>) -> Option<Point2> {
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let [p, q] = [interval.min(), interval.max()].map(|t| self.flat(line.point(t)));
        ((q - p).length() <= self.zone).then(|| p + (q - p) * 0.5)
    }

    /// Side `i` as a chain, and the solid it bounds.
    fn chain(&self, i: usize, work: &mut Work<'_>) -> Result<(Chain, RegionId), BetweenError> {
        let [asked, other] = if i == 0 {
            self.sides.each_ref()
        } else {
            let [a, b] = self.sides;
            [b, a]
        };
        let mut same: Vec<Same> = Vec::new();
        let mut solid = None;
        // the faces to read, with the edge a face not named was come to over
        work.pay(asked.len() as u64)?;
        let mut next: VecDeque<(FaceId, Option<EdgeId>)> =
            asked.iter().map(|&f| (f, None)).collect();
        let mut seen: BTreeSet<FaceId> = asked.iter().copied().collect();
        let mut stops = Vec::new();
        let mut hollow = true;
        while let Some((face, past)) = next.pop_front() {
            // its outline is walked for how far it reaches and then for its edges
            wall::outlines_paid(self.body, &[face], work.budget, work.stop)?;
            let (form, of) = self.form(face)?;
            if *solid.get_or_insert(of) != of {
                return Err(BetweenError::TwoSolids);
            }
            hollow &= past.is_some() || matches!(form, Form::Round { hollow: true, .. });
            let f = self.body.face(face).ok_or(BetweenError::NoFace { face })?;
            for edge in f.uses().map(scx_brep::Use::edge) {
                let Some(at) = self.upright(&edge) else {
                    continue;
                };
                let two = edge.fins().len() == 2;
                let across = edge.fins().map(|x| x.face).find(|g| *g != face);
                let Some(g) = across.filter(|_| two) else {
                    // (a seam is no end)
                    if !two {
                        stops.push((at, edge.id()));
                    }
                    continue;
                };
                if seen.contains(&g) {
                    continue;
                }
                let on = other.binary_search(&g).is_err() && {
                    wall::outlines_paid(self.body, &[g], work.budget, work.stop)?;
                    self.form(g).is_ok_and(|(to, s)| {
                        s == of && (to.out(at) - form.out(at)).length() <= SMOOTH
                    })
                };
                if on {
                    seen.insert(g);
                    next.push_back((g, Some(edge.id())));
                } else {
                    stops.push((at, edge.id()));
                }
            }
            let far = wall::extent(self.body, &[face], self.seat.origin);
            work.pay(same.len() as u64)?;
            let held = same.iter_mut().find(|s| {
                s.past.is_some() == past.is_some() && s.form.is(&form, far, self.zone * STRAY)
            });
            if let Some(held) = held {
                // along the line held: this face's own may start elsewhere on it
                held.over.extend(self.stretches(&held.form, f, work)?);
                held.faces.push(face);
            } else {
                let over = self.stretches(&form, f, work)?;
                same.push(Same {
                    form,
                    faces: vec![face],
                    over,
                    past,
                });
            }
        }
        let first = asked.first().copied().ok_or(BetweenError::NoFaces)?;
        if hollow {
            return Err(BetweenError::Wall { face: first });
        }
        let mut links: Vec<Link> = Vec::new();
        for s in same {
            // its faces are listed once, its stretches sorted
            let sorts = u64::from(s.over.len().checked_ilog2().unwrap_or(0)) + 1;
            work.pay(s.faces.len() as u64 + s.over.len() as u64 * sorts)?;
            links.extend(s.links(self.zone));
        }
        let chain = self.joined(&links, stops, work)?;
        Ok((chain, solid.ok_or(BetweenError::NoFaces)?))
    }

    /// The stretches of `form` the level edges of `f` run over.
    fn stretches(
        &self,
        form: &Form,
        f: Face<'_>,
        work: &mut Work<'_>,
    ) -> Result<Vec<[f64; 2]>, BetweenError> {
        let mut out = Vec::new();
        let mut last = None;
        for edge in f.uses().map(scx_brep::Use::edge) {
            if self.upright(&edge).is_some() {
                continue;
            }
            if let Some((_, over)) = self.level(form, &edge, work)? {
                out.push(over);
            } else {
                last = Some(edge.id());
            }
        }
        match last {
            Some(edge) if out.is_empty() => Err(BetweenError::EndNotSquare { edge, face: f.id() }),
            _ => Ok(out),
        }
    }

    /// The height of `edge` and the stretch of `form` it runs over, where it is square to the
    /// axis.
    fn level(
        &self,
        form: &Form,
        edge: &Edge<'_>,
        work: &mut Work<'_>,
    ) -> Result<Option<(f64, [f64; 2])>, BetweenError> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        if !matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
            return Ok(None);
        }
        let over = [interval.min(), interval.max()];
        let Some(ends) = ends_along(curve, over, self.seat.z, work.budget, work.stop)? else {
            return Ok(None);
        };
        let [low, high] = ends.map(|p| self.seat.height(p));
        if (high - low).abs() > self.zone * STRAY {
            return Ok(None);
        }
        let [a, b, c] = [interval.min(), interval.mid(), interval.max()]
            .map(|t| form.along(self.flat(curve.point(t))));
        let round = form.round();
        let stretch = if round.is_infinite() {
            [a.min(c), (c - a).abs()]
        } else {
            let turn = |from: f64, to: f64| (to - from).rem_euclid(round);
            let there = turn(a, b) + turn(b, c);
            if there <= round * (1.0 + 1e-9) {
                [a, there.min(round)]
            } else {
                [c, turn(c, b) + turn(b, a)]
            }
        };
        Ok(Some((0.5 * (low + high), stretch)))
    }

    /// `links` in the order they run into each other, from one the side names; or a face it names
    /// that does not run into the most of them.
    fn joined(
        &self,
        links: &[Link],
        stops: Vec<(Point2, EdgeId)>,
        work: &mut Work<'_>,
    ) -> Result<Chain, BetweenError> {
        // each step along the chain looks through all the links, and is paid for before it does: a
        // side in many pieces is refused after the first
        let all = links.len() as u64;
        work.pay(all)?;
        let runs = |a: &Link, b: &Link| {
            let ([_, p], [q, _]) = (a.ends, b.ends);
            !a.whole()
                && !b.whole()
                && (q - p).length() <= self.zone
                && (b.form.out(q) - a.form.out(p)).length() <= SMOOTH
        };
        let after = |i: usize| {
            let a = links.get(i)?;
            links.iter().position(|b| runs(a, b))
        };
        let before = |i: usize| {
            let b = links.get(i)?;
            links.iter().position(|a| runs(a, b))
        };
        let first = links
            .iter()
            .position(|l| l.past.is_none())
            .ok_or(BetweenError::NoFaces)?;
        let mut order = VecDeque::from([first]);
        let mut met = vec![false; links.len()];
        let mut new = |i: usize| {
            met.get_mut(i)
                .is_some_and(|met| !std::mem::replace(met, true))
        };
        new(first);
        let mut closed = links.get(first).is_some_and(Link::whole);
        let mut at = first;
        loop {
            work.pay(all)?;
            let Some(next) = after(at) else {
                break;
            };
            if next == first {
                closed = true;
                break;
            }
            if !new(next) {
                break;
            }
            order.push_back(next);
            at = next;
        }
        at = first;
        if !closed {
            loop {
                work.pay(all)?;
                let Some(next) = before(at).filter(|&i| new(i)) else {
                    break;
                };
                order.push_front(next);
                at = next;
            }
        }
        work.pay(all)?;
        let (on, off): (Vec<_>, Vec<_>) = links
            .iter()
            .enumerate()
            .filter(|(_, l)| l.past.is_none())
            .partition(|(i, _)| met.get(*i) == Some(&true));
        if !off.is_empty() {
            let fewer = if on.len() < off.len() { &on } else { &off };
            let face = fewer.first().and_then(|(_, l)| l.faces.first().copied());
            return Err(
                face.map_or(BetweenError::NoFaces, |face| BetweenError::SeveralWalls {
                    face,
                }),
            );
        }
        Ok(Chain {
            links: order
                .iter()
                .filter_map(|&i| links.get(i).cloned())
                .collect(),
            closed,
            stops,
        })
    }
}

impl Same {
    /// The links the faces make: one for each stretch without a gap.
    fn links(mut self, zone: f64) -> Vec<Link> {
        let round = self.form.round();
        if self.over.iter().any(|[_, long]| *long >= round - zone) {
            self.over = vec![[0.0, round]];
        } else if round.is_finite() {
            for [from, _] in &mut self.over {
                *from = from.rem_euclid(round);
            }
        }
        self.over.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut out: Vec<[f64; 2]> = Vec::new();
        for [from, long] in self.over {
            match out.last_mut() {
                Some([start, whole]) if from <= *start + *whole + zone => {
                    *whole = whole.max(from + long - *start);
                }
                _ => out.push([from, long]),
            }
        }
        // the last may run into the first round the circle
        if let (true, Some(&[from, long]), Some(&[start, whole])) =
            (out.len() > 1, out.last(), out.first())
            && from + long >= start + round - zone
        {
            out.pop();
            if let Some(first) = out.first_mut() {
                *first = [from, (start + round - from + whole).max(long)];
            }
        }
        let faces: Rc<[FaceId]> = self.faces.into();
        out.into_iter()
            .map(|[from, long]| Link {
                form: self.form,
                faces: Rc::clone(&faces),
                ends: [from, from + long].map(|s| self.form.point(s)),
                long: long.min(round),
                past: self.past,
            })
            .collect()
    }
}

/// The two sides across their gap: x runs from where the first is nearest to the second, on the
/// line between those two places, and a ball in front of it is at positive y.
struct Gap {
    chains: [Chain; 2],
    seat: Seat,
    /// How far apart the sides are.
    wide: f64,
    zone: f64,
}

/// A ball that touches both sides, and the link of each it touches.
#[derive(Clone, Copy)]
struct Touching {
    ball: Ball,
    links: [usize; 2],
}

impl Gap {
    /// The narrowest place between `chains`, the `sides` of `body` as `seat` sees them.
    ///
    /// # Errors
    ///
    /// [`BetweenError::TwoGaps`] where two places apart from each other are as narrow as each other
    /// within the resolution: which of them is meant the faces do not say.
    fn new(
        chains: [Chain; 2],
        (body, sides, seat): (&Brep, &[Vec<FaceId>; 2], &Seat),
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Self, BetweenError> {
        let [a, b] = &chains;
        work.pay((a.links.len() + b.links.len()) as u64)?;
        let asked = |c: &Chain| {
            let named = c.links.iter().filter(|l| l.past.is_none());
            named.cloned().collect::<Vec<_>>()
        };
        let mut near: Vec<Near> = Vec::new();
        let (named_a, named_b) = (asked(a), asked(b));
        for (i, a) in named_a.iter().enumerate() {
            for (k, b) in named_b.iter().enumerate() {
                work.pay(1)?;
                if a.form
                    .crossings(&b.form)
                    .into_iter()
                    .flatten()
                    .any(|p| a.near(p).0 <= zone && b.near(p).0 <= zone)
                {
                    return Err(BetweenError::WallsCross);
                }
                let mut found = |p: Point2, q: Point2| {
                    near.push(Near {
                        wide: (q - p).length(),
                        links: [i, k],
                        at: [p, q],
                    });
                };
                for p in places(a, b) {
                    let (_, q) = b.near(p);
                    found(a.near(q).1, q);
                }
                for q in places(b, a) {
                    let (_, p) = a.near(q);
                    found(p, b.near(p).1);
                }
            }
        }
        let wide = near.iter().map(|n| n.wide).fold(f64::INFINITY, f64::min);
        if !wide.is_finite() {
            return Err(BetweenError::NoBall);
        }
        if wide < LEAST_ZONES * zone {
            return Err(BetweenError::WallsCross);
        }
        near.retain(|n| n.wide <= wide + zone);
        // side by side they are as near all along, over as many links as run so: from the middle
        // of that
        let mut middles = Vec::new();
        for stretch in stretches(near, [&named_a, &named_b], (wide + zone, zone), work)? {
            middles.push(middle(&stretch, work)?);
        }
        if middles.len() > 1 {
            // the faces are walked for the height
            let first = sides.iter().flatten().min().ok_or(BetweenError::NoFaces)?;
            wall::outlines_paid(body, &[*first], work.budget, work.stop)?;
            let height = height(body, *first, seat).ok_or(BetweenError::NoFaces)?;
            work.pay(middles.len() as u64)?;
            let mut places: Vec<Point3> = middles
                .iter()
                .map(|[p, q]| seat.at(*p + (*q - *p) * 0.5, height))
                .collect();
            // the first two by where they are, told in steps of the zone: neither the order of the
            // faces nor the last digit counts
            let step = |v: f64| (v / zone).round();
            places.sort_by(|a, b| {
                let by = |p: &Point3| [p.x, p.y, p.z].map(step);
                let pairs = by(a).into_iter().zip(by(b));
                pairs.fold(core::cmp::Ordering::Equal, |o, (a, b)| {
                    o.then(a.total_cmp(&b))
                })
            });
            if let [p, q, ..] = places.as_slice() {
                return Err(BetweenError::TwoGaps {
                    at: [*p, *q],
                    gap: Length::from_mm(wide),
                });
            }
        }
        let [p, q] = middles.first().copied().ok_or(BetweenError::NoBall)?;
        // each faces the other there; then every link and stop is told anew from there
        let stops = a.stops.len() + b.stops.len();
        work.pay((named_a.len() + named_b.len() + a.links.len() + b.links.len() + stops) as u64)?;
        let faces = |links: &[Link], p: Point2, to: Vec2| {
            let near = links
                .iter()
                .min_by(|a, b| a.near(p).0.total_cmp(&b.near(p).0));
            near.is_some_and(|l| l.form.out(p).dot(to) > 0.0)
        };
        if !(faces(&named_a, p, q - p) && faces(&named_b, q, p - q)) {
            return Err(BetweenError::NoBall);
        }
        let x = (q - p) * (1.0 / (q - p).length());
        let y = Vec2::new(-x.y, x.x);
        let turned = |v: Vec2| seat.x * v.x + seat.y * v.y;
        let seated = Seat {
            origin: seat.at(p, 0.0),
            x: turned(x),
            y: turned(y),
            z: seat.z,
        };
        let point = |q: Point2| Point2::new((q - p).dot(x), (q - p).dot(y));
        let chains = chains.map(|c| Chain {
            links: c
                .links
                .into_iter()
                .map(|l| Link {
                    form: l.form.seen(p, x),
                    ends: l.ends.map(point),
                    ..l
                })
                .collect(),
            stops: c.stops.into_iter().map(|(q, e)| (point(q), e)).collect(),
            closed: c.closed,
        });
        Ok(Self {
            chains,
            seat: seated,
            wide,
            zone,
        })
    }

    /// The ball of radius `r` in front of the gap, or `behind` it, that touches both sides and
    /// stands clear of the rest of them; where `past`, one that touches a side past where its
    /// chain ends.
    fn ball(
        &self,
        r: f64,
        behind: bool,
        past: bool,
        work: &mut Work<'_>,
    ) -> Result<Option<Touching>, BetweenError> {
        let [a, b] = &self.chains;
        let both = (a.links.len() + b.links.len()) as u64;
        work.pay(both)?;
        let moved = |c: &Chain| {
            let links = c.links.iter().map(|l| l.form.moved(r));
            links.collect::<Vec<_>>()
        };
        let (from_a, from_b) = (moved(a), moved(b));
        let mut best: Option<Touching> = None;
        for (i, (on_a, form_a)) in a.links.iter().zip(&from_a).enumerate() {
            work.pay(b.links.len() as u64)?;
            for (k, (on_b, form_b)) in b.links.iter().zip(&from_b).enumerate() {
                let (Some(form_a), Some(form_b)) = (form_a, form_b) else {
                    continue;
                };
                for centre in form_a.crossings(form_b).into_iter().flatten() {
                    let y = if behind { -centre.y } else { centre.y };
                    let nearer = best.is_none_or(|t| y < t.ball.centre.y.abs());
                    if !(y > 0.0 && nearer) {
                        continue;
                    }
                    let feet = [on_a.form.foot(centre), on_b.form.foot(centre)];
                    let on = [
                        a.reaches(i, feet[0], past, self.zone),
                        b.reaches(k, feet[1], past, self.zone),
                    ];
                    if on != [true; 2] {
                        continue;
                    }
                    if !past {
                        // both chains are walked for how near they come
                        work.pay(both)?;
                    }
                    if past || [a, b].iter().all(|c| c.near(centre) >= r - self.zone) {
                        best = Some(Touching {
                            ball: Ball {
                                radius: r,
                                centre,
                                feet,
                            },
                            links: [i, k],
                        });
                    }
                }
            }
        }
        Ok(best)
    }

    /// The balls the asks `asked` want in front and behind.
    fn balls(
        &self,
        asked: [usize; 2],
        asks: &[BetweenAsk],
        work: &mut Work<'_>,
    ) -> Result<[Touching; 2], BetweenError> {
        let zone = self.zone;
        let [front, behind] = asked;
        let apart = |f: &Touching, b: &Touching| waist(&f.ball, &b.ball) > LEAST_ZONES * zone;
        // the least radius that fits; none where the budget ends before the search does, which
        // leaves the refusal as it is
        let fits = |ask: usize, work: &mut Work<'_>| -> Result<Option<Length>, BetweenError> {
            let at = |of: usize, r: f64| if of == ask { r } else { radius(asks, of) };
            let pair = Pair {
                shapes: [Shape::Flat; 2],
                apart: self.wide,
            };
            let mut ended = None;
            let least = pair.least(zone / (64.0 * f64::EPSILON), |r| {
                if ended.is_some() {
                    return false;
                }
                let mut ball = |ask, behind| self.ball(at(ask, r), behind, false, work);
                match ball(front, false).and_then(|f| Ok(f.zip(ball(behind, true)?))) {
                    Ok(found) => found.is_some_and(|(f, b)| apart(&f, &b)),
                    Err(e) => {
                        ended = Some(e);
                        false
                    }
                }
            });
            match ended {
                None => Ok(least.map(Length::from_mm)),
                Some(BetweenError::Exhausted(_)) => Ok(None),
                Some(e) => Err(e),
            }
        };
        let mut ball = |ask: usize, behind: bool| {
            let r = radius(asks, ask);
            if r * f64::EPSILON * 64.0 > zone {
                return Err(BetweenError::TooLarge { ask });
            }
            let Some(found) = self.ball(r, behind, false, work)? else {
                if 2.0 * r <= self.wide + zone {
                    return Err(BetweenError::TooSmall {
                        ask,
                        gap: Length::from_mm(self.wide),
                        fits: fits(ask, work)?,
                    });
                }
                return Err(self.stopped(r, behind, work)?);
            };
            if found.ball.bow() <= zone {
                return Err(BetweenError::TooLarge { ask });
            }
            Ok(found)
        };
        let (f, b) = (ball(front, false)?, ball(behind, true)?);
        if !apart(&f, &b) {
            let ask = if b.ball.radius < f.ball.radius {
                behind
            } else {
                front
            };
            return Err(BetweenError::RollsThrough {
                asks: asked,
                ask,
                fits: fits(ask, work)?,
            });
        }
        let mut feet = f.ball.feet.iter().zip(&b.ball.feet);
        if feet.any(|(p, q)| (*p - *q).length() <= LEAST_ZONES * zone) {
            let ask = if b.ball.radius > f.ball.radius {
                behind
            } else {
                front
            };
            return Err(BetweenError::TooLarge { ask });
        }
        Ok([f, b])
    }

    /// Why no ball of radius `r`, wide enough for the gap, touches both sides there: the edge a
    /// side ends at before it, if one does.
    fn stopped(
        &self,
        r: f64,
        behind: bool,
        work: &mut Work<'_>,
    ) -> Result<BetweenError, BetweenError> {
        let Some(found) = self.ball(r, behind, true, work)? else {
            return Ok(BetweenError::NoBall);
        };
        for ((chain, &link), &foot) in self.chains.iter().zip(&found.links).zip(&found.ball.feet) {
            if chain.reaches(link, foot, false, self.zone) {
                continue;
            }
            work.pay(chain.stops.len() as u64)?;
            let near = |p: &Point2| (*p - foot).length();
            let stop = chain
                .stops
                .iter()
                .min_by(|a, b| near(&a.0).total_cmp(&near(&b.0)));
            if let Some(&(_, edge)) = stop {
                return Ok(BetweenError::WallCut { edge });
            }
        }
        Ok(BetweenError::NoBall)
    }

    /// The pieces the filling runs along: of the first side from behind to in front, and of the
    /// second from in front to behind.
    fn pieces(
        &self,
        [f, b]: &[Touching; 2],
        work: &mut Work<'_>,
    ) -> Result<[Vec<Piece>; 2], BetweenError> {
        let least = LEAST_ZONES * self.zone;
        let [[f_a, f_b], [b_a, b_b]] = [f, b].map(|t| {
            let [i, k] = t.links;
            let [p, q] = t.ball.feet;
            [(i, p), (k, q)]
        });
        let [on_a, on_b] = &self.chains;
        work.pay((on_a.links.len() + on_b.links.len()) as u64)?;
        let a = on_a.between(b_a, f_a, least).ok_or(BetweenError::NoBall)?;
        let b = on_b.between(f_b, b_b, least).ok_or(BetweenError::NoBall)?;
        for (chain, pieces) in [(on_a, &a), (on_b, &b)] {
            for link in pieces.iter().filter_map(|p| chain.links.get(p.link)) {
                if let (Some(edge), Some(&face)) = (link.past, link.faces.first()) {
                    return Err(BetweenError::RunsOn { edge, face });
                }
            }
        }
        Ok([a, b])
    }
}

impl Chain {
    /// Whether `foot`, on the line or circle of link `i`, is on the link; where `past` also where
    /// it lies past an end of the chain.
    fn reaches(&self, i: usize, foot: Point2, past: bool, zone: f64) -> bool {
        let Some(link) = self.links.get(i) else {
            return false;
        };
        let at = link.at(foot);
        let open = past && !self.closed;
        link.whole()
            || (at >= -zone || open && i == 0)
                && (at <= link.long + zone || open && i + 1 == self.links.len())
    }
}

/// A place where a link of the one side is near one of the other: how far they are apart there, which
/// two they are, and the point of each.
struct Near {
    wide: f64,
    links: [usize; 2],
    at: [Point2; 2],
}

/// The places `near`, all no wider than `most`, by the stretch they are in: one place, or as many as
/// run into each other side by side. Between two stretches `sides` part by more.
fn stretches(
    near: Vec<Near>,
    [a, b]: [&[Link]; 2],
    (most, zone): (f64, f64),
    work: &mut Work<'_>,
) -> Result<Vec<Vec<Near>>, BetweenError> {
    let runs_on = |u: &Near, v: &Near| {
        let ([p, q], [to_p, to_q]) = (u.at, v.at);
        if (to_p - p).length() <= zone && (to_q - q).length() <= zone {
            return true;
        }
        let ([i, k], true) = (u.links, u.links == v.links) else {
            return false;
        };
        a.get(i).zip(b.get(k)).is_some_and(|(a, b)| {
            stays_near(a, b, [p, to_p], most) && stays_near(b, a, [q, to_q], most)
        })
    };
    let mut left = near;
    let mut out = Vec::new();
    while let Some(first) = left.pop() {
        // those that run into the first, or into one that does
        let mut stretch = Vec::new();
        let mut open = vec![first];
        while let Some(u) = open.pop() {
            work.pay(1 + left.len() as u64)?;
            let (on, off) = left.into_iter().partition(|v| runs_on(&u, v));
            left = off;
            open.extend::<Vec<_>>(on);
            stretch.push(u);
        }
        out.push(stretch);
    }
    Ok(out)
}

/// The middle of a stretch of places, on each side: half way between the two farthest from each
/// other.
fn middle(stretch: &[Near], work: &mut Work<'_>) -> Result<[Point2; 2], BetweenError> {
    let mut ends = [stretch.first().ok_or(BetweenError::NoBall)?.at; 2];
    let mut far = 0.0;
    for (i, one) in stretch.iter().enumerate() {
        work.pay((stretch.len() - i) as u64)?;
        for other in stretch.iter().skip(i + 1) {
            let [p, q] = [0, 1].map(|s| *super::one(&other.at, s) - *super::one(&one.at, s));
            let off = p.length().max(q.length());
            if off > far {
                (far, ends) = (off, [one.at, other.at]);
            }
        }
    }
    let [low, high] = &ends;
    Ok([0, 1].map(|i| {
        let (a, b) = (*super::one(low, i), *super::one(high, i));
        a + (b - a) * 0.5
    }))
}

/// Whether `a` stays within `most` of `b` all along between its points `ends`, which do. How far a
/// point of `a` is from the line or circle of `b`, or from an end of it, is greatest between them
/// where the way to it is square to `a`, or nowhere.
fn stays_near(a: &Link, b: &Link, ends: [Point2; 2], most: f64) -> bool {
    let mut far = places(a, b);
    if let Form::Round { centre, radius, .. } = a.form {
        for end in b.ends {
            let way = (end - centre) * (radius / (end - centre).length());
            far.extend([centre + way, centre - way]);
        }
    }
    let [from, to] = ends.map(|p| a.at(p));
    let (from, to) = (from.min(to), from.max(to));
    let near = |inside: bool| {
        far.iter().all(|&p| {
            let at = a.at(p);
            // a place that is no number is not between them
            let between = at > from && at < to;
            let on = (0.0..=a.long).contains(&at);
            !on || between != inside || b.near(p).0 <= most
        })
    };
    near(true) || a.whole() && near(false)
}

/// A height over which `face` stands: half way up its outline.
fn height(body: &Brep, face: FaceId, seat: &Seat) -> Option<f64> {
    let face = body.face(face)?;
    let heights = face.uses().map(|u| seat.height(u.edge().start().point()));
    let [lo, hi] = heights.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
        [lo.min(h), hi.max(h)]
    });
    Some(f64::midpoint(lo, hi)).filter(|h| h.is_finite())
}

/// The places of `a` one of which is the nearest to `b`, where that is no end of `b`.
fn places(a: &Link, b: &Link) -> Vec<Point2> {
    let mut out = a.ends.to_vec();
    let mut on = |p: Point2| {
        if a.near(p).0 <= p.x.abs().max(p.y.abs()).max(1.0) * 1e-12 {
            out.push(p);
        }
    };
    match (a.form, b.form) {
        (Form::Round { centre, radius, .. }, Form::Round { centre: to, .. }) => {
            let d = to - centre;
            let way = d * (radius / d.length());
            if way.x.is_finite() && way.y.is_finite() {
                on(centre + way);
                on(centre - way);
            }
        }
        (Form::Round { centre, radius, .. }, Form::Flat { out, .. }) => {
            on(centre + out * radius);
            on(centre - out * radius);
        }
        (Form::Flat { .. }, Form::Round { centre, .. }) => on(a.form.foot(centre)),
        (Form::Flat { .. }, Form::Flat { .. }) => {}
    }
    out
}

impl Reading<'_> {
    /// What bounds the faces of `link` over `piece` of it: its rims there and what else reaches
    /// into it, as [`wall::Wall::over`] finds them of a plain wall.
    fn over(&self, link: &Link, piece: &Piece, work: &mut Work<'_>) -> Result<Read, BetweenError> {
        let zone = self.zone;
        let [from, to] = piece.ends;
        let round = link.form.round();
        // how far past the piece's start
        let on = |s: f64| {
            let t = s - link.form.along(from);
            if round.is_infinite() {
                t
            } else {
                t.rem_euclid(round)
            }
        };
        let long = on(link.form.along(to));
        // the way across the piece's middle, which the piece lies past both its ends in, or for a
        // line the way along it
        let (way, least, most) = match link.form {
            Form::Flat { at, out } => {
                let way = Vec2::new(-out.y, out.x);
                let start = (from - at).dot(way);
                (way, start + zone, start + long - zone)
            }
            Form::Round { centre, radius, .. } => {
                let half = 0.5 * long / radius;
                let way =
                    (link.form.point(link.form.along(from) + 0.5 * long) - centre) * (1.0 / radius);
                let least = radius * fmath::cos(half.min(core::f64::consts::PI));
                (way, least + zone * fmath::sin(half).abs(), f64::INFINITY)
            }
        };
        let origin = match link.form {
            Form::Flat { at, .. } => at,
            Form::Round { centre, .. } => centre,
        };
        let (way3, origin3) = (
            self.seat.x * way.x + self.seat.y * way.y,
            self.seat.at(origin, 0.0),
        );
        let mut out = Read {
            rims: Vec::new(),
            beside: Vec::new(),
            cuts: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        let mut told: BTreeMap<FaceId, bool> = BTreeMap::new();
        work.pay(link.faces.len() as u64)?;
        let faces: BTreeSet<FaceId> = link.faces.iter().copied().collect();
        for &face in link.faces.iter() {
            let Some(f) = self.body.face(face) else {
                continue;
            };
            for edge in f.uses().map(scx_brep::Use::edge) {
                work.pay(1)?;
                let two = edge.fins().len() == 2;
                let other = edge
                    .fins()
                    .map(|x| x.face)
                    .find(|x| *x != face)
                    .filter(|_| two);
                let inner = two && other.is_none_or(|g| faces.contains(&g));
                if inner || !seen.insert(edge.id()) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let over = [interval.min(), interval.max()];
                let upright = self.upright(&edge);
                if upright.is_none()
                    && let Some(across) = other
                    && let Some((height, [start, run])) = self.level(&link.form, &edge, work)?
                {
                    let start = on(start);
                    let shared = |start: f64| (start + run).min(long) - start.max(0.0);
                    let twice = if round.is_finite() {
                        shared(start - round).max(0.0)
                    } else {
                        0.0
                    };
                    if shared(start).max(0.0) + twice > zone {
                        out.rims.push(Rim {
                            edge: edge.id(),
                            across,
                            height,
                            level: Ivl::from(height),
                            on: Vec::new(),
                            lid: None,
                            span: [start, run],
                        });
                    }
                    continue;
                }
                let within = if let Some(at) = upright {
                    let at = on(link.form.along(at));
                    at > zone && at < long - zone
                } else {
                    let [a, b] = ends_along(curve, over, way3, work.budget, work.stop)?
                        .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                        .map(|p| (p - origin3).dot(way3));
                    a.max(b) >= least && a.min(b) <= most
                };
                if !within {
                    continue;
                }
                let along = ends_along(curve, over, self.seat.z, work.budget, work.stop)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                    .map(|p| self.seat.height(p));
                let own = match other.map(|g| told.entry(g)) {
                    Some(Entry::Occupied(own)) => *own.get(),
                    Some(Entry::Vacant(own)) => {
                        let g = *own.key();
                        wall::outlines_paid(self.body, &[g], work.budget, work.stop)?;
                        let far = wall::extent(self.body, &[g], self.seat.origin);
                        let to = self.form(g);
                        *own.insert(to.is_ok_and(|(to, _)| link.form.is(&to, far, zone * STRAY)))
                    }
                    None => false,
                };
                let kind = if own {
                    CutKind::Join
                } else if upright.is_none() {
                    CutKind::End
                } else if matches!(link.form, Form::Flat { .. }) {
                    CutKind::Side
                } else {
                    CutKind::Along
                };
                out.cuts.push(Cut {
                    edge: edge.id(),
                    across: other,
                    kind,
                    span: [along[0].min(along[1]), along[0].max(along[1])],
                });
            }
        }
        out.sort();
        Ok(out)
    }

    /// The heights every piece's wall stands over, and what closes each end.
    fn reach(&self, reads: &[Read], work: &mut Work<'_>) -> Result<Reach, BetweenError> {
        let zone = self.zone;
        let mut common = vec![[f64::NEG_INFINITY, f64::INFINITY]];
        for read in reads {
            let stands = read.stretches(zone);
            work.pay((common.len() * stands.len()) as u64)?;
            let both = common.iter().flat_map(|s| {
                let both = stands.iter().map(move |t| [s[0].max(t[0]), s[1].min(t[1])]);
                both.filter(|[lo, hi]| hi - lo > zone)
            });
            common = both.collect();
        }
        let all = [f64::NEG_INFINITY, f64::INFINITY];
        let cut = |over: [f64; 2]| reads.iter().find_map(|r| r.cut_over(over, zone));
        let fills = |[lo, hi]: &&[f64; 2]| common.len() > 1 || hi - lo > LEAST_ZONES * zone;
        let Some(&heights) = common.first().filter(fills) else {
            return Err(cut(all).unwrap_or(BetweenError::Apart));
        };
        if let Some(cut) = cut(heights) {
            return Err(cut);
        }
        if common.len() > 1 {
            let edge = reads
                .iter()
                .flat_map(|r| &r.rims)
                .find(|r| (r.height - heights[1]).abs() <= zone)
                .map(|r| r.edge);
            return Err(edge.map_or(BetweenError::Apart, |edge| BetweenError::WallCut { edge }));
        }
        let mut floors = Floors::new(self.body, &self.seat);
        let mut level = |height: f64, upper: bool| -> Result<Level, BetweenError> {
            let mut end = End::Cap;
            let mut drawn_in = Vec::new();
            for r in reads {
                if r.end(&mut floors, (height, upper), zone, work)? == Some(End::Floor) {
                    end = End::Floor;
                }
                drawn_in.extend(wall::drawn_in(&mut floors, [r], height, work)?);
            }
            drawn_in.sort_unstable();
            drawn_in.dedup();
            Ok(Level {
                height,
                upper,
                end,
                lid: None,
                on: Vec::new(),
                drawn_in,
            })
        };
        let [lower, upper] = heights;
        Ok(Reach {
            lower: level(lower, false)?,
            upper: level(upper, true)?,
        })
    }
}

/// `body` with the gap between `sides`, at least one of them several faces that run into each
/// other, filled between the rounds `gap` asks; `off` is why they are no two plain walls.
pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    off: BetweenError,
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let Some(reading) = Reading::new(body, sides) else {
        return Err(off);
    };
    let zone = reading.zone;
    let before = budget.uncounted();
    let mut work = Work {
        budget,
        stop: cx.stop,
    };
    let (chain_a, solid_a) = reading.chain(0, &mut work)?;
    let (chain_b, solid_b) = reading.chain(1, &mut work)?;
    let [a, b] = sides;
    if let Some(&edge) = shared_edges(body, a, b).first() {
        return Err(BetweenError::SharedEdge { edge });
    }
    if solid_a != solid_b {
        return Err(BetweenError::TwoSolids);
    }
    let across = Gap::new(
        [chain_a, chain_b],
        (body, sides, &reading.seat),
        zone,
        &mut work,
    )?;
    let reading = Reading {
        seat: across.seat,
        ..reading
    };
    let seat = &reading.seat;
    let in_front = |at: Point3, _: &mut Budget| {
        let d = at - seat.origin;
        let y = d.dot(seat.y);
        let told = y.abs() > zone + d.length() * 64.0 * f64::EPSILON;
        Ok(told.then_some(y > 0.0))
    };
    let asked = named_rounds(in_front, gap, asks, work.budget)?;
    let found = across.balls(asked, asks, &mut work)?;
    let [pieces_a, pieces_b] = across.pieces(&found, &mut work)?;
    let [on_a, on_b] = &across.chains;
    let mut reads = Vec::with_capacity(pieces_a.len() + pieces_b.len());
    for (chain, pieces) in [(on_a, &pieces_a), (on_b, &pieces_b)] {
        for piece in pieces {
            let link = chain
                .links
                .get(piece.link)
                .ok_or(BetweenError::Definition)?;
            reads.push(reading.over(link, piece, &mut work)?);
        }
    }
    let reach = reading.reach(&reads, &mut work)?;
    // the faces each round starts on
    let mut starts = |t: &Touching| {
        let mut on = |chain: &Chain, link: usize, foot: Point2| {
            let link = chain.links.get(link).ok_or(BetweenError::Definition)?;
            let line = [0.0, zone * LEAST_ZONES].map(|h| seat.at(foot, reach.lower.height + h));
            wall::first_face(body, &link.faces, line, work.budget, work.stop)
        };
        let ([i, k], [p, q]) = (t.links, t.ball.feet);
        Ok::<_, BetweenError>([on(on_a, i, p)?, on(on_b, k, q)?])
    };
    let [front, behind] = &found;
    let on = [starts(front)?, starts(behind)?];
    let outline = |chain: &Chain, pieces: &[Piece]| -> Option<Vec<Segment>> {
        // against the way the chain runs: with the gap on the left
        let segment = |p: &Piece| {
            let [from, to] = p.ends;
            Some(match chain.links.get(p.link)?.form {
                Form::Flat { .. } => Segment::line(to, from),
                Form::Round { centre, hollow, .. } => {
                    let sense = if hollow {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    Segment::arc(centre, to, from, sense)
                }
            })
        };
        pieces.iter().rev().map(segment).collect()
    };
    let bad = || BetweenError::Definition;
    let arc = |c: Point2, s: Point2, e: Point2| Segment::arc(c, s, e, Sense::Reversed);
    let ([fa, fb], [ba, bb]) = (front.ball.feet, behind.ball.feet);
    let mut segments = vec![arc(behind.ball.centre, ba, bb)];
    segments.extend(outline(on_b, &pieces_b).ok_or_else(bad)?);
    let round = segments.len();
    segments.push(arc(front.ball.centre, fb, fa));
    segments.extend(outline(on_a, &pieces_a).ok_or_else(bad)?);
    let corners = corners(&segments);
    let heights = [reach.lower.height, reach.upper.height];
    cx.scratch
        .note_charged(budget.uncounted().saturating_sub(before));
    let made = prism(seat, segments, heights, budget, cx)?;
    let mut walls = made.faces.walls.first().cloned().unwrap_or_default();
    if walls.len() <= round {
        return Err(bad());
    }
    let round_front = walls.remove(round);
    let round_behind = walls.remove(0);
    let radii = [
        (round_front, front.ball.radius),
        (round_behind, behind.ball.radius),
    ];
    let filling = Filling {
        body: restated(made.body, &radii, cx)?,
        rounds: [round_front, round_behind],
        walls,
        ends: [made.faces.start, made.faces.end],
    };
    let united = united(body, &filling.body, budget, cx)?;
    let lies_at = |f: FaceId, level: &Level| {
        let end = (level.height, level.faces_up());
        lid::on_level(body, f, end, (seat, &corners))
    };
    let [start, end] = filling.ends;
    let faces = placed(
        [body, &united.body],
        &united.changes,
        &Placing {
            start,
            ends: &[end],
            walls: &filling.walls,
            rounds: &filling.rounds,
        },
        sides,
        (seat, lies_at),
        &reach,
        &mut Work {
            budget,
            stop: cx.stop,
        },
    )?;
    let mut out = Vec::with_capacity(2);
    for (((t, on), &ask), face) in found.iter().zip(on).zip(&asked).zip(faces) {
        let ([on_a, on_b], [foot_a, foot_b]) = (on, t.ball.feet);
        let mut feet = [(on_a, foot_a), (on_b, foot_b)];
        // the ask's own side A first
        if gap.iter().any(|g| g.ask == ask && g.turned) {
            feet.reverse();
        }
        let blend = definition(
            body,
            seat,
            (&t.ball, Section::Circle),
            feet,
            heights,
            true,
            cx,
        )
        .ok_or_else(bad)?;
        out.push(MadeBetween {
            face,
            between: feet.map(|(on, _)| on),
            ask,
            blend: MadeBlend::Rolled(blend),
            contact: None,
        });
    }
    let mut work = Work {
        budget,
        stop: cx.stop,
    };
    let changes = of_the_body(united.changes, [body, &united.body], &mut work)?;
    Ok(Filled {
        body: united.body,
        changes,
        made: out,
        warnings: united.report.warnings,
    })
}

/// The corners of a box round `outline`.
fn corners(outline: &[Segment]) -> [Point2; 4] {
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for s in outline {
        for p in [0.0, 0.25, 0.5, 0.75, 1.0].map(|t| s.point_at(t)) {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
    }
    [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};

    use super::*;

    fn link(at: Point2, to: Point2, out: Vec2) -> Link {
        Link {
            form: Form::Flat { at, out },
            faces: Rc::from([]),
            ends: [at, to],
            long: (to - at).length(),
            past: None,
        }
    }

    /// A thousand faces apart on one line are listed once, not once for each of their links.
    #[test]
    fn faces_apart_on_one_line_are_listed_once() {
        let n = 1024_u32;
        let same = Same {
            form: Form::Flat {
                at: Point2::new(0.0, 0.0),
                out: Vec2::new(1.0, 0.0),
            },
            faces: (0..n).map(FaceId::from_raw).collect(),
            over: (0..n).map(|i| [2.0 * f64::from(i), 1.0]).collect(),
            past: None,
        };
        let links = same.links(1e-5);
        assert_eq!(links.len(), n as usize);
        let first = &links[0].faces;
        assert_eq!(first.len(), n as usize);
        assert!(links.iter().all(|l| Rc::ptr_eq(&l.faces, first)));
    }

    /// Every place a ball may be at is held against both sides whole, and that is paid for: here
    /// against each of `n` ledges in turn, all but the last of them with another in the way.
    #[test]
    fn a_ball_held_against_long_sides_is_paid_for() {
        let gap = |n: u32| {
            let wall = link(
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 1e4),
                Vec2::new(1.0, 0.0),
            );
            let ledge = |i: u32| {
                let y = 10.0 + f64::from(n - i);
                let ends = [Point2::new(0.0, y), Point2::new(9.0, y)];
                link(ends[0], ends[1], Vec2::new(0.0, -1.0))
            };
            let chain = |links| Chain {
                links,
                closed: false,
                stops: Vec::new(),
            };
            Gap {
                chains: [chain(vec![wall]), chain((0..n).map(ledge).collect())],
                seat: Seat {
                    origin: Point3::new(0.0, 0.0, 0.0),
                    x: Vec3::new(1.0, 0.0, 0.0),
                    y: Vec3::new(0.0, 1.0, 0.0),
                    z: Vec3::new(0.0, 0.0, 1.0),
                },
                wide: 1.0,
                zone: 1e-5,
            }
        };
        let ball = |n: u32, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let mut work = Work {
                budget: &mut budget,
                stop,
            };
            let found = gap(n).ball(3.0, false, false, &mut work);
            found.map(|t| (t.map(|t| t.ball.centre), budget.used()))
        };
        let stop = Stop::new();
        let [few, many] = [16, 64].map(|n| {
            let (centre, used) = ball(n, u64::MAX, &stop).unwrap();
            let centre = centre.unwrap();
            assert!((centre - Point2::new(3.0, 8.0)).length() < 1e-12, "{n}");
            assert!(ball(n, used, &stop).is_ok(), "{n}");
            assert!(
                matches!(ball(n, used - 1, &stop), Err(BetweenError::Exhausted(_))),
                "{n}"
            );
            used
        });
        // `n` places, each held against `n + 1` links
        assert!(few >= 16 * 17 && many >= 64 * 65, "{few} {many}");
        stop.set();
        assert!(matches!(
            ball(16, u64::MAX, &stop),
            Err(BetweenError::Stopped)
        ));
    }
}
