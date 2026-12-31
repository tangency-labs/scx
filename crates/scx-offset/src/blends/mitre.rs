// Written for solidcorex. Apache-2.0.
//! Whether a cut reaches the mitre of a named round where the edit puts it (row `PF9819`).
//!
//! A named round that is read as none is moved as any other face, and the round it is mitred with is
//! made again up to where the two met. That is past the cut once the mitre moves over it: the body
//! was clean and its volume wrong (7810.039781 for 7802.620416). Along the axis alone the cut and the
//! mitre say little, for a mitre runs over the whole width of the other round, so they are compared
//! in space, on the surfaces the edit asks for and before anything is built.
//!
//! The other round, a ball rolled on two planes, takes off what lies outside the convex wedge that
//! the two bound, rounded by the ball. The mitre lies on that wedge's round part. An edge of a cut is
//! clear of it where the hull of a few points that holds the edge is, by more than twice the
//! resolution ([`Wedge::clears`]). The edges are read as such hulls:
//! - a corner is the point of the new surfaces of the named round, the cut and the face beside it,
//!   on the side of the round where it was. What plain arithmetic finds is a proposal: how far the
//!   three surfaces miss it, over the angles between them, bounds how far off the corner is;
//! - an edge along the axis is its two corners; any other plane section of the round is an arc of
//!   less than half a turn, inside the triangle of its corners and the tangents there. It is that
//!   arc and not the rest of the ellipse where it leaves its corner the way the edge did.
//!
//! Each point carries that bound ([`Near`]), the departure of a net from the plane it is read as and
//! the rounding in it, and the clearance is asked for on top of them.
//!
//! What a net departs from its plane by holds over its own domain, and the points and the mitre may
//! lie past that. So where a net is among the faces, what is found with it is a proposal too: it says
//! where the points and the mitre are ([`Clearance::about`]). All of it is worked out again with the
//! departure of the net, gone on along its end spans, over that whole place ([`onward`]). A net may
//! come back to the place past the parameters looked at, so the answer rests on the walls being built
//! where they were read: once they are, each face is proved to be that near to its plane over its own
//! parameters ([`Relied`]), or the edit is refused.
//!
//! A round hole square to the axis is held by its whole width and the corner of the two planes the
//! named round rolls on. What is read as none of these may reach the mitre, and the edit is refused.
use super::onward::{self, Allowance, Ball};
use super::relied::{Claim, Relied};
use super::{AskSize, Brep, Carried, Cx, FaceId, OffsetError, Section, Surface};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::line::nearest_on_segment_2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, SurfaceError, recognize};
use std::collections::BTreeSet;

/// The least sine at which surfaces are intersected here.
const STEEP: f64 = 0.05;

/// What an edit puts a face on, `None` where that is not told.
pub(crate) type Target<'a> = &'a dyn Fn(FaceId) -> Option<Surface>;

/// A named round read as none, with a cut in it and a mitre with a carried round.
#[derive(Debug, Clone)]
pub(crate) struct Mitred {
    pub(crate) round: FaceId,
    /// The named faces it rolls on.
    pub(crate) rolls: Vec<FaceId>,
    /// All the faces it rolls on.
    on: BTreeSet<FaceId>,
    cuts: Vec<FaceId>,
    with: Vec<Neighbour>,
}

/// The carried round of a mitre, by what it is made again of.
#[derive(Debug, Clone)]
pub(crate) struct Neighbour {
    pub(crate) face: FaceId,
    pub(crate) supports: [FaceId; 2],
    /// `None` where it is no constant circle.
    pub(crate) radius: Option<Length>,
}

impl Neighbour {
    pub(super) fn of(c: &Carried) -> Self {
        let round = c.section == Section::Circle && c.stretches.is_none();
        Self {
            face: c.face,
            supports: c.supports,
            radius: match &c.size {
                AskSize::Radius(r) if round => Some(*r),
                _ => None,
            },
        }
    }
}

impl Mitred {
    pub(super) const fn new(
        round: FaceId,
        rolls: Vec<FaceId>,
        on: BTreeSet<FaceId>,
        cuts: Vec<FaceId>,
        with: Vec<Neighbour>,
    ) -> Self {
        Self {
            round,
            rolls,
            on,
            cuts,
            with,
        }
    }

    /// Whether every cut is clear of the mitre where `target` puts it: `None` where one may reach it,
    /// else what that rests on, for [`Relied::hold`] once the edit is built.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`], from reading a net as its plane.
    pub(crate) fn clears(
        &self,
        body: &Brep,
        target: Target<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Vec<Relied>>, OffsetError> {
        let mut budget = cx.budget();
        super::charged(cx, &mut budget, |budget, stop| {
            let mut read = Read {
                body,
                target,
                zone: body.resolution().zone().mm(),
                net: false,
                about: None,
                relied: Vec::new(),
                budget,
                stop,
            };
            for n in &self.with {
                if !read.clear(self, n)?.unwrap_or(false) {
                    return Ok(None);
                }
            }
            let relied = read.relied.into_iter();
            Ok(Some(
                relied
                    .map(|(on, f)| {
                        Relied::new(self.round, on, Claim::Flat([f.at.to_vec(), f.n], f.off))
                    })
                    .collect(),
            ))
        })
    }
}

/// What the rounding of a length measured along `v` is within: a difference, a product with a unit
/// vector and its own length.
pub(super) fn rounding(v: Vec3) -> f64 {
    8.0 * f64::EPSILON * v.length()
}

/// What the rounding of a few sums that end at `p` is within: a point is stored by its coordinates,
/// so it is as coarse as it is far from the origin, however short the steps added to it are.
pub(super) fn stored(p: Point3) -> f64 {
    4.0 * f64::EPSILON * p.to_vec().length()
}

/// A point, and how far from it the one it stands for may be.
#[derive(Clone, Copy, Debug)]
struct Near {
    at: Point3,
    off: f64,
}

impl Near {
    fn wider(self, by: f64) -> Self {
        Self {
            off: self.off + by,
            ..self
        }
    }
}

/// A plane, its normal out of the material.
#[derive(Clone, Copy)]
struct Flat {
    at: Point3,
    n: Vec3,
    /// How far the face may be from the plane: the departure of a net read as one.
    off: f64,
}

impl Flat {
    fn high(&self, p: Point3) -> f64 {
        (p - self.at).dot(self.n)
    }

    /// How far the face may be from the height `h` over it at `p`.
    fn miss(&self, p: Point3, h: f64) -> f64 {
        (self.high(p) - h).abs() + self.off + rounding(p - self.at)
    }
}

/// The wedge between two planes rounded by a ball: what a round between them leaves.
struct Wedge {
    /// A point of the round's axis.
    axis: Near,
    /// The normals of the plane both rounds roll on, and of the other one.
    shared: Vec3,
    own: Vec3,
    radius: f64,
    clear: f64,
}

impl Wedge {
    /// Whether the hull of `points` is inside by more than [`Self::clear`] of the wedge's round part.
    /// The named round touches the shared plane, so its points may lie up to there, and the round
    /// part is not left to the convexity of the wedge: a hull with a point on the plane is not
    /// within a smaller wedge. In the section across the axis the round part is the arc from the one
    /// normal to the other. No side of the hull may come near it, and with every point below the
    /// other plane the hull does not hold the whole arc either.
    fn clears(&self, points: &[Near]) -> bool {
        let k = self.shared.dot(self.own);
        let sine = self.shared.cross(self.own).length();
        if sine.is_nan() || sine < STEEP {
            return false;
        }
        let (x, y) = (self.shared, (self.own - self.shared * k) * (1.0 / sine));
        let (mut off, mut slip) = (0.0_f64, 0.0_f64);
        let mut flat = Vec::with_capacity(points.len());
        for p in points {
            let q = p.at - self.axis.at;
            off = off.max(p.off);
            slip = slip.max(rounding(q));
            flat.push(Point2::new(q.dot(x), q.dot(y)));
        }
        let r = self.radius;
        let clear = self.clear + self.axis.off + off + 4.0 * slip / sine;
        let own = Point2::new(k, sine);
        let inside = |p: &Point2| p.x <= r + clear && p.x * own.x + p.y * own.y <= r - clear;
        let ends = [Point2::new(r, 0.0), Point2::new(r * own.x, r * own.y)];
        let side = |a: Point2, b: Point2| {
            if !ends.iter().all(|&e| apart(e, a, b) >= clear) {
                return false;
            }
            // the part of the side between the two normals, a little more of it than that
            let (mut from, mut to) = (0.0_f64, 1.0_f64);
            for (s, t) in [(a.y, b.y), (over(own, a), over(own, b))] {
                let (s, t) = (s + clear, t + clear);
                if s < 0.0 && t < 0.0 {
                    return true;
                }
                if s < 0.0 {
                    from = from.max(s / (s - t));
                } else if t < 0.0 {
                    to = to.min(s / (s - t));
                }
            }
            let at = |t: f64| {
                let p = Point2::new(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
                fmath::hypot(p.x, p.y) <= r - clear
            };
            from > to || (at(from) && at(to))
        };
        !flat.is_empty()
            && flat.iter().all(inside)
            && (flat.iter().enumerate()).all(|(i, &a)| flat.iter().skip(i).all(|&b| side(a, b)))
    }
}

/// How far `p` lies over the line along `n` on the side of the first axis.
fn over(n: Point2, p: Point2) -> f64 {
    p.x * n.y - p.y * n.x
}

/// How far `p` is from the segment between `a` and `b`.
fn apart(p: Point2, a: Point2, b: Point2) -> f64 {
    p.distance(nearest_on_segment_2d(p, a, b).0)
}

struct Read<'a, 'b> {
    body: &'a Brep,
    target: Target<'a>,
    zone: f64,
    /// Whether a face was read whose surface is a net.
    net: bool,
    /// Where a net has to be the plane it is read as; `None` for its own domain.
    about: Option<Ball>,
    /// The nets read about [`Self::about`], each with its plane.
    relied: Vec<(FaceId, Flat)>,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

/// The round part a mitre lies on, and the hulls of the cuts' edges.
struct Clearance {
    wedge: Wedge,
    hulls: Vec<Vec<Near>>,
}

impl Clearance {
    fn holds(&self) -> bool {
        self.hulls.iter().all(|h| self.wedge.clears(h))
    }

    /// A ball that holds the points and the mitre with `round`. The mitre is within its radii of both
    /// axes, so over the sine between them it is near where these pass each other.
    fn about(&self, round: &Cylinder) -> Option<Ball> {
        let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
        let way = self.wedge.shared.cross(self.wedge.own);
        let way = way * (1.0 / way.length());
        let sine = way.cross(z).length();
        if sine.is_nan() || sine < STEEP {
            return None;
        }
        let apart = self.wedge.axis.at - o;
        let k = way.dot(z);
        let along = (k * apart.dot(z) - apart.dot(way)) / (sine * sine);
        let pass = self.wedge.axis.at + way * along;
        let q = pass - o;
        let gap = (q - z * q.dot(z)).length();
        let r = self.wedge.radius;
        let mitre = (r + round.radius().mm() + gap) / sine + r;
        let far = (self.hulls.iter().flatten()).map(|p| (p.at - pass).length() + p.off);
        Some((pass, 1.01 * far.fold(mitre, f64::max)))
    }
}

impl Read<'_, '_> {
    /// Whether every cut of `m` is clear of its mitre with `n`; `None` where that is not told.
    fn clear(&mut self, m: &Mitred, n: &Neighbour) -> Result<Option<bool>, OffsetError> {
        (self.net, self.about) = (false, None);
        let Some(Surface::Cylinder(round)) = (self.target)(m.round) else {
            return Ok(None);
        };
        let Some(found) = self.clearance(m, &round, n)? else {
            return Ok(None);
        };
        if !self.net || !found.holds() {
            return Ok(Some(found.holds()));
        }
        let Some(about) = found.about(&round) else {
            return Ok(None);
        };
        self.about = Some(about);
        let Some(proved) = self.clearance(m, &round, n)? else {
            return Ok(None);
        };
        // the points are where they were, but for what the ball has room for
        let held = |p: &Near| (p.at - about.0).length() + p.off <= about.1;
        Ok(Some(
            proved.holds() && proved.hulls.iter().flatten().all(held),
        ))
    }

    /// The hulls of the cuts of `m` and what they are to be clear of for the mitre with `n`.
    fn clearance(
        &mut self,
        m: &Mitred,
        round: &Cylinder,
        n: &Neighbour,
    ) -> Result<Option<Clearance>, OffsetError> {
        let Some(radius) = n.radius else {
            return Ok(None);
        };
        // both hollow, or neither
        if !self.turns_as(n, round, radius.mm())? {
            return Ok(None);
        }
        let [a, b] = n.supports;
        let (shared, own) = match (m.on.contains(&a), m.on.contains(&b)) {
            (true, false) => (a, b),
            (false, true) => (b, a),
            _ => return Ok(None),
        };
        let (Some(shared), Some(own)) = (self.flat(shared)?, self.flat(own)?) else {
            return Ok(None);
        };
        let sign = round.sense().sign();
        let r = radius.mm();
        let Some(axis) = axis_between([shared, own], sign * r) else {
            return Ok(None);
        };
        let wedge = Wedge {
            axis,
            shared: shared.n * sign,
            own: own.n * sign,
            radius: r,
            clear: 2.0 * self.zone,
        };
        let mut hulls = Vec::new();
        for &cut in &m.cuts {
            let Some(cut) = self.hulls(m, round, cut)? else {
                return Ok(None);
            };
            hulls.extend(cut);
        }
        Ok(Some(Clearance { wedge, hulls }))
    }

    /// Whether the round `n` is hollow as `round` is, or neither: a cylinder says, and a net round
    /// is held by where its corners lie, at `r` from the axis on that side of its faces.
    fn turns_as(&mut self, n: &Neighbour, round: &Cylinder, r: f64) -> Result<bool, OffsetError> {
        let Some(face) = self.body.face(n.face) else {
            return Ok(false);
        };
        if let Surface::Cylinder(c) = face.surface() {
            return Ok(c.sense() == round.sense());
        }
        let mut flats = Vec::new();
        for id in n.supports {
            let own = self.body.face(id).map(|f| f.surface().clone());
            let Some(flat) = own.map_or(Ok(None), |s| self.plane(&s))? else {
                return Ok(false);
            };
            flats.push(flat);
        }
        let [a, b] = flats[..] else {
            return Ok(false);
        };
        let Some(axis) = axis_between([a, b], round.sense().sign() * r) else {
            return Ok(false);
        };
        let z = a.n.cross(b.n);
        let z = z * (1.0 / z.length());
        let off = |p: Point3| {
            let q = p - axis.at;
            ((q - z * q.dot(z)).length() - r).abs()
        };
        Ok(face
            .uses()
            .all(|u| off(u.start().point()) <= 10.0 * self.zone))
    }

    /// Points whose hulls hold the edges between the round, on `round` now, and `cut`.
    fn hulls(
        &mut self,
        m: &Mitred,
        round: &Cylinder,
        cut: FaceId,
    ) -> Result<Option<Vec<Vec<Near>>>, OffsetError> {
        if let Some(Surface::Cylinder(k)) = (self.target)(cut) {
            return Ok(self.hole(m, round, &k)?.map(|h| vec![h]));
        }
        let Some(wall) = self.flat(cut)? else {
            return Ok(None);
        };
        let (Some(face), Some(from)) = (self.body.face(m.round), self.body.face(cut)) else {
            return Ok(None);
        };
        let (Surface::Cylinder(old), Some(before)) = (face.surface(), self.plane(from.surface())?)
        else {
            return Ok(None);
        };
        let mut hulls = Vec::new();
        let edges = face.uses().map(scx_brep::Use::edge);
        for e in edges.filter(|e| e.fins().any(|n| n.face == cut)) {
            if e.start().id() == e.end().id() {
                return Ok(None);
            }
            let mut ends = Vec::new();
            for v in [e.start(), e.end()] {
                let Some(read) = self.corner(m, round, cut, wall, v)? else {
                    return Ok(None);
                };
                hulls.extend(read.beside);
                ends.push(read.at);
            }
            let Ok(ends) = <[Near; 2]>::try_from(ends) else {
                return Ok(None);
            };
            let way = way_of(old, before, e, self.zone);
            if way.is_none() || way != way_out(round, wall, ends) {
                return Ok(None);
            }
            let Some(arc) = arc(round, wall, ends) else {
                return Ok(None);
            };
            hulls.push(arc);
        }
        Ok((!hulls.is_empty()).then_some(hulls))
    }

    /// The corner the edit makes of `v`, where the round and `wall` meet a third face. Where the
    /// wall ends on the very line the round touches its side along, that side and the wall's own
    /// neighbour are both there, and the edit parts them: the neighbour then cuts the round too, from
    /// the corner on down to the side.
    fn corner(
        &mut self,
        m: &Mitred,
        round: &Cylinder,
        cut: FaceId,
        wall: Flat,
        v: scx_brep::Vertex<'_>,
    ) -> Result<Option<Corner>, OffsetError> {
        let near: BTreeSet<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
            .filter(|f| *f != m.round && *f != cut)
            .collect();
        let near: Vec<FaceId> = near.into_iter().collect();
        let (third, side) = match near[..] {
            [f] => (f, None),
            [f, g] | [g, f] if m.on.contains(&g) && !m.on.contains(&f) => (f, Some(g)),
            _ => return Ok(None),
        };
        let Some(next) = self.flat(third)? else {
            return Ok(None);
        };
        let Some(touched) = side else {
            let at = if m.on.contains(&third) {
                on_rail(round, wall, next)
            } else {
                self.crossing(m, round, [wall, next], v.point())
            };
            return Ok(at.map(|at| Corner { at, beside: None }));
        };
        let mut others = m.on.iter().filter(|f| **f != touched);
        let (Some(&other), None) = (others.next(), others.next()) else {
            return Ok(None);
        };
        let (Some(side), Some(other)) = (self.flat(touched)?, self.flat(other)?) else {
            return Ok(None);
        };
        // the wall along the round: it leaves the line the round touches the side along, or stays
        let z = round.frame().z().as_vec();
        if wall.n.dot(z).abs() > 1e-9 {
            return Ok(None);
        }
        let (Some(at), Some(rail)) = (
            self.crossing(m, round, [wall, next], v.point()),
            on_rail(round, next, side),
        ) else {
            return Ok(None);
        };
        // The new edge has no old one to go by. The round lies between its two rails, less than half
        // a turn apart, and with the corner between them so does the shorter arc from it to one.
        let sign = round.sense().sign();
        let [from, to] = [side.n * sign, other.n * sign];
        let out = out_of(round, at.at);
        let turn = from.cross(to);
        let slack = turning(round, [at, rail]);
        if from.cross(out).dot(turn) <= slack || out.cross(to).dot(turn) <= slack {
            return Ok(None);
        }
        Ok(arc(round, next, [at, rail]).map(|h| Corner {
            at,
            beside: Some(h),
        }))
    }

    /// Where the line of two walls crosses `round`, on the side of it where it crossed the round at
    /// `was`.
    fn crossing(
        &self,
        m: &Mitred,
        round: &Cylinder,
        [wall, side]: [Flat; 2],
        was: Point3,
    ) -> Option<Near> {
        let Surface::Cylinder(old) = self.body.face(m.round)?.surface() else {
            return None;
        };
        let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
        let r = round.radius().mm();
        let dir = wall.n.cross(side.n);
        let sine = dir.length();
        if sine < STEEP {
            return None;
        }
        let dir = dir * (1.0 / sine);
        // a point of the line, from the old corner
        let at = was + between([wall, side], [-wall.high(was), -side.high(was)]);
        let flat = |x: Vec3| x - z * x.dot(z);
        let (q, d) = (flat(at - o), flat(dir));
        let (a, b, c) = (d.dot(d), q.dot(d), q.dot(q) - r * r);
        let left = b * b - a * c;
        if a < STEEP * STEEP || left <= 0.0 {
            return None;
        }
        // the line goes into the round at one root and out at the other
        let way = out_of(old, was).dot(dir);
        let p = at + dir * ((-b + left.sqrt().copysign(way)) / a);
        if way.abs() < STEEP {
            return None;
        }
        near_crossing(round, [wall, side], p)
    }

    /// Points whose hull holds all of the round within the width of the hole `k`: at its two ends the
    /// lines it touches its sides along, and the corner of these.
    fn hole(
        &mut self,
        m: &Mitred,
        round: &Cylinder,
        k: &Cylinder,
    ) -> Result<Option<Vec<Near>>, OffsetError> {
        let mut on = Vec::new();
        for &f in &m.on {
            let Some(flat) = self.flat(f)? else {
                return Ok(None);
            };
            on.push(flat);
        }
        let [a, b] = on[..] else {
            return Ok(None);
        };
        Ok(hole(round, k, [a, b]))
    }

    /// The plane the edit puts the face `id` on, facing as it did: it may be given the other way.
    fn flat(&mut self, id: FaceId) -> Result<Option<Flat>, OffsetError> {
        let Some(to) = (self.target)(id) else {
            return Ok(None);
        };
        let Some(flat) = self.plane(&to)? else {
            return Ok(None);
        };
        let net = matches!(to, Surface::Nurbs(_));
        self.net |= net;
        let Some(to) = self.gone_on(&to, flat)? else {
            return Ok(None);
        };
        if net && self.about.is_some() {
            self.relied.push((id, to));
        }
        let Some(Surface::Plane(was)) = self.body.face(id).map(scx_brep::Face::surface) else {
            return Ok(Some(to));
        };
        let turned = was.frame().z().as_vec().dot(to.n) < 0.0;
        let n = if turned { to.n * -1.0 } else { to.n };
        Ok(Some(Flat { n, ..to }))
    }

    /// `flat`, the plane `surface` is read as, with what a net departs from it by [`Self::about`]
    /// the points and the mitre; `None` where it is not proved to stay within the resolution of it.
    /// Twice what is proved, and the rounding of the place: the face built is held to it by other
    /// boxes, on the coordinates it is stored with ([`Relied`]).
    fn gone_on(&mut self, surface: &Surface, flat: Flat) -> Result<Option<Flat>, OffsetError> {
        let (Surface::Nurbs(_), Some((centre, far))) = (surface, self.about) else {
            return Ok(Some(flat));
        };
        let on = (centre - flat.n * flat.high(centre), far);
        let left = &mut Allowance::new();
        let Some(over) = onward::reach(surface, on, &[], left, self.budget, self.stop)? else {
            return Ok(None);
        };
        let plane = [flat.at.to_vec(), flat.n];
        let zone = self.zone;
        let off = onward::departs(surface, over, plane, zone, left, self.budget, self.stop)?;
        let room = 8.0 * (stored(flat.at) + stored(centre));
        Ok(off.map(|off| Flat {
            off: 2.0 * off + room,
            ..flat
        }))
    }

    /// The plane `surface` is; a net within the resolution of one over its domain is read as it.
    fn plane(&mut self, surface: &Surface) -> Result<Option<Flat>, OffsetError> {
        let of = |s: &Surface| match s {
            Surface::Plane(p) => Some(Flat {
                at: p.frame().origin(),
                n: p.frame().z().as_vec(),
                off: 0.0,
            }),
            _ => None,
        };
        let (Surface::Nurbs(net), Some(within)) =
            (surface, Accuracy::new(Length::from_mm(self.zone)))
        else {
            return Ok(of(surface));
        };
        match recognize(surface, &net.domain(), within, self.budget, self.stop) {
            Ok(read) => Ok(read.and_then(|r| {
                let off = r.deviation.mm();
                of(&r.surface).map(|f| Flat { off, ..f })
            })),
            Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
            Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
            Err(_) => Ok(None),
        }
    }
}

/// A corner of a cut's edge on the round, and the hull of the edge its neighbour adds there.
struct Corner {
    at: Near,
    beside: Option<Vec<Near>>,
}

/// The step in the section of two planes that is `high` along their normals.
fn between([a, b]: [Flat; 2], [s, t]: [f64; 2]) -> Vec3 {
    let k = a.n.dot(b.n);
    let det = 1.0 - k * k;
    a.n * ((s - k * t) / det) + b.n * ((t - k * s) / det)
}

/// How far the point within `miss` of two planes at `sine` with each other may be across their line:
/// of two misses of opposite sign the sum counts, over the sine.
fn across([s, t]: [f64; 2], sine: f64) -> f64 {
    (1.0 + 1e-9) * (s + t) / sine
}

/// A point of the axis of a round of signed radius `r` rolled on two planes, under both by `r`.
fn axis_between([a, b]: [Flat; 2], r: f64) -> Option<Near> {
    let sine = a.n.cross(b.n).length();
    if sine < STEEP {
        return None;
    }
    let at = a.at + between([a, b], [-r - a.high(a.at), -r - b.high(a.at)]);
    let off = across([a.miss(at, -r), b.miss(at, -r)], sine);
    off.is_finite().then_some(Near { at, off })
}

/// How far `p` may be from `round`.
fn round_miss(round: &Cylinder, p: Point3) -> f64 {
    let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
    let q = p - o;
    ((q - z * q.dot(z)).length() - round.radius().mm()).abs() + 2.0 * rounding(q)
}

/// The crossing of the line of two planes with `round` that `p` was found for. A step across the
/// line takes up what the planes miss `p` by, and one along it the rest: over both the round's slope
/// along the line keeps half of what it is at `p`, so that there is one crossing there, and that near.
fn near_crossing(round: &Cylinder, [a, b]: [Flat; 2], p: Point3) -> Option<Near> {
    let line = a.n.cross(b.n);
    let sine = line.length();
    let slope = out_of(round, p).dot(line).abs() / sine;
    if sine < STEEP || slope.is_nan() || slope < STEEP {
        return None;
    }
    let aside = across([a.miss(p, 0.0), b.miss(p, 0.0)], sine);
    let off = aside + 2.0 * (round_miss(round, p) + aside) / slope;
    (off <= 0.25 * slope * round.radius().mm()).then_some(Near { at: p, off })
}

/// Where the line that `round` touches its side along meets `wall`. A round and a plane that miss
/// each other by `e` may meet `sqrt(2 r e)` beside the line.
fn on_rail(round: &Cylinder, wall: Flat, side: Flat) -> Option<Near> {
    let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
    let r = round.radius().mm();
    let slant = wall.n.dot(z);
    if slant.abs() < STEEP {
        return None;
    }
    let foot = o - side.n * side.high(o);
    let p = foot - z * (wall.high(foot) / slant);
    let e = side.miss(p, 0.0) + round_miss(round, p);
    let reach = |e: f64| {
        let beside = (2.0 * r * e).sqrt() + e;
        beside + (beside + wall.miss(p, 0.0)) / slant.abs()
    };
    // the side may lean along the axis, so that it is missed by more at the other end of `reach`
    let first = reach(e);
    let off = reach(e + 2.0 * first * side.n.dot(z).abs());
    (off <= 2.0 * first && off <= 0.25 * r).then_some(Near { at: p, off })
}

/// How far the directions out through the two points may be from those of the points they stand for,
/// together.
fn turning(round: &Cylinder, [p, q]: [Near; 2]) -> f64 {
    let o = round.frame().origin();
    let slip = rounding(p.at - o) + rounding(q.at - o);
    2.1 * (p.off + q.off + slip) / round.radius().mm()
}

/// Whether the shorter of the two ways from `p` to `q` along the section of `wall` leaves `p` along
/// `wall.n` turned towards the outside of `round`, or against it; `None` where that is not told. An
/// edit keeps this of an edge, for its two faces stay on their sides of it.
fn way_out(round: &Cylinder, wall: Flat, [p, q]: [Near; 2]) -> Option<bool> {
    let z = round.frame().z().as_vec();
    let np = out_of(round, p.at);
    let slant = wall.n.dot(z);
    let (go, least, lean) = if slant.abs() < STEEP {
        // along the axis
        let long = q.at - p.at;
        (
            long.dot(z),
            p.off + q.off + rounding(long),
            wall.n.cross(np).dot(z),
        )
    } else {
        let turn = np.cross(out_of(round, q.at)).dot(z);
        (turn, turning(round, [p, q]), slant)
    };
    (go.abs() > least && lean.abs() >= STEEP).then_some((go > 0.0) == (lean > 0.0))
}

/// [`way_out`] of the edge `e` of a cut on `wall` before the edit, `None` where the edge is not the
/// shorter way by its middle.
fn way_of(round: &Cylinder, wall: Flat, e: scx_brep::Edge<'_>, zone: f64) -> Option<bool> {
    let ends = [e.start().point(), e.end().point()];
    let [np, nq] = ends.map(|p| out_of(round, p));
    let middle = out_of(round, e.middle()?);
    let slack = 2.0 * zone / round.radius().mm();
    let half = np + nq;
    if np.dot(nq) < -0.5 || middle.dot(half) < np.dot(half) - slack {
        return None;
    }
    way_out(round, wall, ends.map(|at| Near { at, off: zone }))
}

/// Points whose hull holds the shorter edge of `wall` on `round` between `p` and `q`: the two for a
/// line, with the crossing of the tangents there for an arc.
fn arc(round: &Cylinder, wall: Flat, [p, q]: [Near; 2]) -> Option<Vec<Near>> {
    let z = round.frame().z().as_vec();
    let r = round.radius().mm();
    let [np, nq] = [p, q].map(|p| out_of(round, p.at));
    let off = turning(round, [p, q]);
    let slant = wall.n.dot(z);
    if slant.abs() < STEEP {
        // A plane along the round cuts it in two lines, one nearly along it in the long sides of an
        // ellipse. Away from the ellipse's ends the edge runs one way along the axis and turns no
        // more than its corners do, so at every height it is that near to the line between them.
        let turn = (np - nq).length() + off;
        let [s, t] = [np, nq].map(|n| wall.n.cross(n).dot(z));
        let steep = s.abs().min(t.abs()) - turn;
        if turn > 0.1 || s * t <= 0.0 || steep.is_nan() || steep < STEEP {
            return None;
        }
        let by = r * turn + wall.off / steep;
        return Some(vec![p.wider(by), q.wider(by)]);
    }
    let k = np.dot(nq);
    if k.is_nan() || k < -0.5 || off > 0.01 {
        return None;
    }
    // Across the axis the tangents meet at `r (np + nq) / (1 + np . nq)`: in the plane at that point
    // the triangle holds the arc, for the section is an affine image of the circle. With `1 + np . nq`
    // at least a half the point moves by no more than 13 times what the corners do.
    let foot = p.at + ((np + nq) * (1.0 / (1.0 + k)) - np) * r;
    let lift = wall.high(foot) / slant;
    let steep = 1.0 / slant.abs();
    let moved = 13.0 * (p.off + q.off + rounding(p.at - round.frame().origin()));
    let at = foot - z * lift;
    let summed = stored(p.at) + stored(foot) + stored(at);
    let tip = Near {
        at,
        off: (moved + summed) * (1.0 + steep)
            + (rounding(foot - wall.at) + rounding(z * lift)) * steep,
    };
    let by = wall.off * steep;
    Some([p, q, tip].map(|n| n.wider(by)).to_vec())
}

/// Points whose hull holds all of `round`, rolled on `on`, within the width of the hole `k` square to
/// it. The hole is measured where it passes the round, and not at its origin, which may be anywhere
/// along it: what it leans is counted over the round alone.
fn hole(round: &Cylinder, k: &Cylinder, on: [Flat; 2]) -> Option<Vec<Near>> {
    let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
    let r = round.radius().mm();
    let (c, d) = (k.frame().origin(), k.frame().z().as_vec());
    let lean = d.dot(z).abs() + 4.0 * f64::EPSILON;
    // the ends of the hole are not read
    if lean > 1e-9 {
        return None;
    }
    // the point of the hole's axis nearest to the round's
    let q = c - o;
    let q = q - z * q.dot(z);
    let to = d - z * d.dot(z);
    let c = c - d * (q.dot(to) / to.dot(to));
    let slip = 4.0 * (rounding(k.frame().origin() - o) + rounding(c - o)) + stored(c);
    let q = c - o;
    let middle = q.dot(z);
    let wide = k.radius().mm();
    let passes = (q - z * middle).length() + r + wide;
    let o = o + z * middle;
    let drift = slip + stored(o) + 1.01 * lean * passes;
    let [a, b] = on;
    let sine = a.n.cross(b.n).length();
    if sine < STEEP {
        return None;
    }
    let (s, t) = (-a.high(o), -b.high(o));
    let corner = o + between([a, b], [s, t]);
    // how far each plane may be from touching the round, over the width
    let miss = |f: Flat, s: f64| {
        (s.abs() - r).abs()
            + f.off
            + rounding(o - f.at)
            + rounding(q)
            + f.n.dot(z).abs() * (wide + drift)
    };
    let (ea, eb) = (miss(a, s), miss(b, t));
    let off = drift + across([ea, eb], sine) + (2.0 * r * ea.max(eb)).sqrt();
    let mut hull = Vec::new();
    for x in [-wide, wide] {
        for p in [corner, o + a.n * s, o + b.n * t] {
            // the sums back to the world, `p`'s own and this one
            let at = p + z * x;
            let off = off + stored(p) + stored(at);
            hull.push(Near { at, off });
        }
    }
    hull.iter().all(|p| p.off <= 0.25 * r).then_some(hull)
}

/// The unit vector from the axis of `round` out through `p`.
fn out_of(round: &Cylinder, p: Point3) -> Vec3 {
    let (o, z) = (round.frame().origin(), round.frame().z().as_vec());
    let q = p - o;
    let q = q - z * q.dot(z);
    q * (1.0 / q.length().max(f64::MIN_POSITIVE))
}

#[cfg(test)]
#[path = "mitre_tests.rs"]
mod tests;
