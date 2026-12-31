// Written for solidcorex. Apache-2.0.
//! Contacts of two shells along the rims of faces that share a vertex (row `PF6988`).
//!
//! Before two faces are handed to the intersector the strips beside their rims are cut off: a
//! point there is within the allowance `a` of a rim, so no crossing. A contact may be there all
//! the same: a void's edge from the shared vertex lying in the skin. So every edge of either face
//! is asked against the other face by distance ([`curve_contact`], bracketed both ways).
//!
//! **What it proves.** A point of both faces that a strip took is within `a` of an edge. Where
//! faces touch without meeting, that edge may be up to `2 a` from the other face. So:
//! - within `a` of the other face the edge touches it;
//! - farther than `2 a` it leaves nothing in its strip;
//! - between the two the pair is undecided.
//!
//! **An edge from a shared vertex** starts at the other face, and near the vertex is the vertex's
//! own ([`super::kept`]). From where it leaves that ball it has to be proved that its distance only
//! grows as long as it is within `2 a`: then what lies near the face is one stretch from the vertex, and
//! nothing comes back. That the least distance of each stretch grows does not show it (a return lies
//! inside a stretch). The distance grows along the edge's tangent `t` at a point `p` where
//! `t . (p - f) > 0` for the nearest points `f` of the face. Over a piece of the edge ([`Rim::leaves`]):
//! - *`f` inside the face.* `p - f` is along the normal there, so `f` is under the piece
//!   ([`Rim::under`]). Over a box of the parameters of every such `f` within `2 a` the piece lies on one
//!   side of the surface, the same along every normal, and `t` has a part to that side along each. Or
//!   that box lies outside the face, whose surface the edge may run on ([`Rim::beyond`], and beside an
//!   edge of a plane face at a small angle [`Rim::beside_the_face`]).
//! - *`f` on an edge of the face from the same vertex.* With `T` a box of the edge's derivatives from the
//!   vertex on and `U` one of the other's, `p` is `s T` and `f` is `u U` from the vertex, and `p - f` is
//!   square to `U`. So `t . (p - f) / s` lies in `T.T - (T.U)(U.T) / (U.U)`, the square of the sine
//!   between them, with what the two ends are apart, over `s`, added to the first `T` it is taken of.
//! - *Any other edge of the face* is farther than `2 a` from the piece.
//!
//! The rest of the edge is tried whole, then a stretch as long as the way behind it, and that halved
//! [`HALVINGS`] times. A piece not proved may be past `2 a` whole: the edge has left, and what follows
//! is asked as any other edge, a return within `a` being a touch of its own. Else the edge is undecided,
//! but where a stretch of it is proved nearer than all of one before it, within `a` and clear of the
//! vertex: it does not leave there, it comes to the face ([`Rim::comes_back`]).
//! - An edge whose far end is within `a` touches there, whatever lies between.
//! - An edge that leaves all the way and ends between `a` and `2 a` is undecided ([`Edge::Short`]).
//! - An edge between two shared vertices is asked from each to its middle. Proved to leave both ways and
//!   within `a` at the middle, it never left: a touch.
//!
//! **What it says of a branch** (row `PF7315`). The faces do not cross, so a point of both surfaces
//! within `a` of both faces is within `a` of an edge `e` of one of them, and `e` there is within
//! `2 a` of the other face. An edge is that near only where it is loose (not proved to leave), or on
//! its way out from a shared vertex. So where no edge is loose no point of a branch is a contact but
//! the vertex's own, however long a shallow departure keeps the branch beside the edge; and where
//! some are, a point beside none of them is no proof of a touch ([`Rims::vertex_owns`]).

use scx_bodyq::{ContactError, CurveGap, curve_contact};
use scx_brep::{Brep, EdgeId, Face, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Bracket, GapError, Short, Surface, point_curve_gap};

use super::corner::near_part;
use super::{Bound, Corner, Halt, Why, box_far, box_lower, boxed, boxes_lower};
use crate::clearance::Limit;
use crate::gaps::{NEAR, lift_to};

/// The most stretches one edge is cut into: 64 doublings span every ratio of lengths a body holds.
const STRETCHES: usize = 64;

/// How often a stretch is halved before the edge is left open.
const HALVINGS: u32 = 6;

/// The most work [`Rim::comes_back`] may take on one edge. One that runs along a curved face for a
/// body's length just off it takes millions to be told from it, and is left open.
const RETURN_WORK: u64 = 1 << 14;

/// The rounding of a length read off a few products and sums, for each unit of their size.
const ROUND: f64 = 64.0 * f64::EPSILON;

/// What the rims of a pair prove (module doc).
pub(super) enum Rims<'a> {
    /// Nothing within the allowance of both faces lies beside a rim, but at the shared vertices.
    Clear,
    /// This point of one face's rim is within the allowance of the other face.
    Touch(Point3),
    /// Neither was proved; the loose edges, by which a touch may still be.
    Open(Why, Vec<&'a Bound<'a>>),
}

impl Rims<'_> {
    /// Whether `p`, a point within `allowed` of both faces, is a shared vertex's own: beside an edge
    /// of `bounds` that leaves, and beside none that is loose. `width` is how finely it is asked;
    /// what cannot be told is not the vertex's.
    pub(super) fn vertex_owns(
        &self,
        p: Point3,
        bounds: [&[Bound<'_>]; 2],
        [allowed, width]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> bool {
        let Rims::Open(_, loose) = self else {
            return false;
        };
        let mut gap = |b: &Bound<'_>| {
            if box_lower(p, &b.bx) > allowed {
                return Bracket::new(allowed * 2.0, f64::INFINITY);
            }
            point_curve_gap(p, b.curve, &b.over, Aim::Width(width), budget, stop).ok()
        };
        loose
            .iter()
            .all(|b| gap(b).is_some_and(|g| g.lower() > allowed))
            && bounds
                .iter()
                .flat_map(|x| x.iter())
                .any(|b| gap(b).is_some_and(|g| g.upper() <= allowed))
    }
}

/// What one edge proves (module doc).
#[derive(Clone, Copy, Debug)]
enum Edge {
    /// Past `2 a` all along, or leaving a shared vertex to there.
    Clear,
    /// Leaving a shared vertex all the way, to an end between `a` and `2 a`.
    Short,
    /// Loose: neither proved.
    Open(Why),
    /// Within the allowance here, and no shared vertex's.
    Touch(Point3),
}

impl Edge {
    /// The verdict on an edge from those on its two halves.
    fn with(self, other: Self) -> Self {
        let rank = |x: &Self| match x {
            Self::Clear => 0,
            Self::Short => 1,
            Self::Open(_) => 2,
            Self::Touch(_) => 3,
        };
        if rank(&other) > rank(&self) {
            other
        } else {
            self
        }
    }
}

/// The rims of `faces` (their edges in `bounds`), which share the vertices `corners`, asked against
/// each other (module doc). `size` is the body's largest coordinate; a rim within `allowed` touches where `limit`
/// says the two are one place, and is open where it does not.
// perf: PF6988: a certified distance search or two for each edge of the pair near the other face; one
// that leaves a shared vertex, a few interval tests more.
pub(super) fn ask<'a>(
    body: &Brep,
    faces: [Face<'_>; 2],
    bounds: [&'a [Bound<'a>]; 2],
    corners: &[Corner],
    (allowed, size, limit): (f64, f64, Limit<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rims<'a>, Halt> {
    let [a, b] = faces;
    let (mut open, mut loose) = (None, Vec::new());
    let [ba, bb] = bounds;
    for (mine, other, rims) in [(ba, b, bb), (bb, a, ba)] {
        let near = other.bounding_box();
        for bd in mine {
            let [x, y, z] = &bd.bx;
            let apart = near.is_some_and(|n| {
                [
                    (x, n.min().x, n.max().x),
                    (y, n.min().y, n.max().y),
                    (z, n.min().z, n.max().z),
                ]
                .iter()
                .any(|&(i, lo, hi)| (lo - i.hi).max(i.lo - hi) > 3.0 * allowed)
            });
            if apart {
                continue;
            }
            let mut edge = Rim {
                body,
                bd,
                other,
                rims,
                corners,
                allowed,
                limit,
                // What a point's own search resolves at this size ([`Aim::finest`]).
                floor: match Aim::finest(size) {
                    Aim::Width(w) => w,
                    _ => NEAR * allowed,
                },
                budget: &mut *budget,
                stop,
            };
            match edge.ask()? {
                Edge::Clear => {}
                Edge::Short => open = open.or(Some(Why::AtAllowance)),
                Edge::Open(why) => {
                    open = open.or(Some(why));
                    loose.push(bd);
                }
                Edge::Touch(p) => return Ok(Rims::Touch(p)),
            }
        }
    }
    Ok(open.map_or(Rims::Clear, |why| Rims::Open(why, loose)))
}

/// A curve's point at `t`, and how far that may be off it: a line's far origin and long parameter can
/// cancel to a point near neither, so it is read off the parts, not off the point.
fn read(curve: &Curve, t: f64) -> (Point3, f64) {
    let p = curve.point(t);
    (p, box_far(p, &boxed(curve.point_over(Ivl::from(t)))))
}

/// What is between two parameters, or two coordinates, `a` less `b`: rounded outward.
fn less(a: f64, b: f64) -> Ivl {
    Ivl::from(a) - Ivl::from(b)
}

/// The parameter a share `f` of the way from `from` to `to`: never past `to`, and `to` itself at the
/// whole way, which the rounded sum can miss by all that a curve does beside a parameter near 0.
fn station(from: f64, to: f64, f: f64) -> f64 {
    if f >= 1.0 {
        return to;
    }
    (from + (to - from) * f).clamp(from.min(to), from.max(to))
}

/// A vector as intervals of no width.
fn exactly(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// A piece of an edge: every point of it is `mid` and `along` times a parameter in `way`, but for `off`.
struct Piece {
    mid: Point3,
    off: f64,
    /// The edge's derivative over it, away from the shared vertex.
    along: Vec3<Ivl>,
    /// How far its parameters are from `mid`'s, away from the shared vertex: `mid` is at the rounded
    /// middle, so not as far to one end as to the other, and on two neighbouring numbers at one of them.
    way: Ivl,
    /// Its end nearer the shared vertex, and what that is off by.
    start: (Point3, f64),
    /// A box of its points.
    bx: [Ivl; 3],
    /// No point of it is farther than this from `mid`.
    reach: f64,
}

impl Piece {
    /// The piece of `curve` from `s` to `t`, `s` the nearer the shared vertex.
    fn of(curve: &Curve, s: f64, t: f64) -> Self {
        let sign = Ivl::from(if t > s { 1.0 } else { -1.0 });
        let bx = boxed(curve.enclose_over(s.min(t), s.max(t)));
        let m = 0.5 * (s + t);
        let (mid, off) = read(curve, m);
        Self {
            mid,
            off,
            along: curve.enclose_jet_over(s.min(t), s.max(t)).d[0] * sign,
            way: (less(s, m) * sign).hull(less(t, m) * sign),
            start: read(curve, s),
            bx,
            reach: box_far(mid, &bx),
        }
    }

    /// Holds every point of the piece along the unit vector `e`, by its derivative.
    fn range_along(&self, e: Vec3<Ivl>) -> Ivl {
        let near = Ivl::new(-self.off, self.off);
        let [x, y, z] = [self.mid.x, self.mid.y, self.mid.z].map(|c| near + Ivl::from(c));
        Vec3::new(x, y, z).dot(e) + self.along.dot(e) * self.way
    }
}

/// Whether the piece of [`Rim::over_the_face`] is on one side of `surface` over `uv` and its derivative
/// has a part to that side along every normal there. What is not enclosed is not told.
fn goes_away(surface: &Surface, piece: &Piece, uv: Extent2d) -> bool {
    // Its height only grows, so it is least where the piece starts.
    let (start, off) = piece.start;
    let along = piece.along;
    let Some(normal) = surface.normal_direction_over(uv) else {
        return false;
    };
    let Some(up) = Vec3::new(normal.x.mid(), normal.y.mid(), normal.z.mid()).normalized() else {
        return false;
    };
    let up = up.as_vec();
    let Some(slope) = surface.along_form(uv).and_then(|f| f.along(up)) else {
        return false;
    };
    // The surface's point at the middle, enclosed: one near the origin can be left of parts far from it.
    let at = uv.mid();
    let Some(foot) = Extent2d::from_point(at).and_then(|at| surface.box_over(at)) else {
        return false;
    };
    // The surface's heights over that point, by its slopes.
    let from = |lo: f64, hi: f64, at: f64| Ivl::new(lo, hi) - Ivl::from(at);
    let face = slope.du * from(uv.x_min(), uv.x_max(), at.x)
        + slope.dv * from(uv.y_min(), uv.y_max(), at.y);
    let axis = exactly(up);
    let rises = axis.dot(along);
    // Which side of the surface is up has to be the same along every normal.
    if normal.dot(axis).lo <= 0.0 {
        return false;
    }
    let near = Ivl::new(-off, off);
    let over = |c: f64, lo: f64, hi: f64| near + Ivl::from(c) - Ivl::new(lo, hi);
    let edge = Vec3::new(
        over(start.x, foot.x_min(), foot.x_max()),
        over(start.y, foot.y_min(), foot.y_max()),
        over(start.z, foot.z_min(), foot.z_max()),
    )
    .dot(axis);
    let part = normal.dot(along);
    part.lo > 0.0 && rises.lo > 0.0 && edge.lo > face.hi
        || part.hi < 0.0 && rises.hi < 0.0 && edge.hi < face.lo
}

/// Whether the image of `at` on `surface` is proved within `slab` along `square`. The image is enclosed:
/// a plane's point is the sum of its origin and two scaled axes, which can cancel to a point far nearer
/// the world's origin than any of them, with an error of theirs and not of its own.
fn image_within(surface: &Surface, at: Point2, square: Vec3<Ivl>, slab: Ivl) -> bool {
    let Some(b) = Extent2d::from_point(at).and_then(|at| surface.box_over(at)) else {
        return false;
    };
    let image = Vec3::new(
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
        Ivl::new(b.z_min(), b.z_max()),
    )
    .dot(square);
    slab.lo <= image.lo && image.hi <= slab.hi
}

/// What an edge does from a shared vertex to where it was asked.
enum Way {
    /// Its distance grows all the way.
    All,
    /// The verdict on it: it left, and this is what the rest shows, or it is open.
    Gone(Edge),
}

/// The box's two sides.
fn sides(uv: Extent2d) -> [f64; 2] {
    [uv.x_max() - uv.x_min(), uv.y_max() - uv.y_min()]
}

/// The bracket a search got to.
fn reached(near: Result<CurveGap, ContactError<CurveGap>>) -> Result<CurveGap, Halt> {
    match near {
        Ok(near) => Ok(near),
        Err(ContactError::Short { reached, why }) => match why {
            Short::Stopped => Err(Halt::Cancelled),
            Short::Exhausted(_) => Err(Halt::Exhausted),
            _ => Ok(reached),
        },
        Err(ContactError::Query(e)) => Err(e.into()),
    }
}

/// An edge of one face against the other face.
struct Rim<'a, 'w> {
    body: &'a Brep,
    bd: &'a Bound<'a>,
    other: Face<'a>,
    /// The other face's edges.
    rims: &'a [Bound<'a>],
    corners: &'a [Corner],
    allowed: f64,
    limit: Limit<'a>,
    floor: f64,
    budget: &'w mut Budget,
    stop: &'a Stop,
}

impl Rim<'_, '_> {
    /// The verdict on the whole edge.
    fn ask(&mut self) -> Result<Edge, Halt> {
        let (lo, hi) = (self.bd.over.min(), self.bd.over.max());
        let id: EdgeId = self.bd.edge;
        let Some(edge) = self.body.edge(id) else {
            return Err(Halt::Enclosure);
        };
        let shared = [edge.start().id(), edge.end().id()]
            .map(|v| self.corners.iter().find(|c| c.vertex == v));
        let mid = 0.5 * (lo + hi);
        let (one, two) = match shared {
            [None, None] => return self.whole(lo, hi),
            [Some(q), None] => return self.alone(q, lo, hi),
            [None, Some(q)] => return self.alone(q, hi, lo),
            [Some(p), Some(q)] => (self.leaving(p, lo, mid)?, self.leaving(q, hi, mid)?),
        };
        match (one, two) {
            (Way::Gone(x), Way::Gone(y)) => Ok(x.with(y)),
            // The middle may be near only by the vertex whose edge is still on its way out there.
            (Way::Gone(x), Way::All) | (Way::All, Way::Gone(x)) => Ok(match x {
                Edge::Clear | Edge::Open(_) => x,
                Edge::Short | Edge::Touch(_) => Edge::Open(Why::AtAllowance),
            }),
            // Within the allowance at the middle, it is so all along.
            (Way::All, Way::All) => self.end(mid, lo),
        }
    }

    /// The verdict on an edge that ends at one shared vertex, at `from`.
    fn alone(&mut self, q: &Corner, from: f64, to: f64) -> Result<Edge, Halt> {
        let end = self.end(to, from)?;
        if matches!(end, Edge::Touch(_)) {
            return Ok(end);
        }
        Ok(match self.leaving(q, from, to)? {
            Way::Gone(x) => x,
            Way::All => end,
        })
    }

    /// The edge at its parameter `at`, read from `back`'s side: past `2 a`, a touch, or between.
    fn end(&mut self, at: f64, back: f64) -> Result<Edge, Halt> {
        let (p, off) = read(self.bd.curve, at);
        let far = 2.0 * self.allowed;
        let floor =
            self.other
                .surface()
                .distance_floor(p, self.other.uv_box().as_ref(), 1.01 * far + off);
        if floor.is_some_and(|d| d > far + off) {
            return Ok(Edge::Clear);
        }
        // A piece no longer than the width a verdict leaves open.
        let width = (NEAR * self.allowed).max(self.floor);
        let mut s = back;
        for _ in 0..60 {
            let bx = boxed(self.bd.curve.enclose_over(s.min(at), s.max(at)));
            if box_far(p, &bx) <= width {
                break;
            }
            s = 0.5 * (s + at);
        }
        if s.min(at) >= s.max(at) {
            return Ok(Edge::Open(Why::Precision));
        }
        match self.whole(s, at)? {
            Edge::Open(_) => Ok(Edge::Short),
            x => Ok(x),
        }
    }

    /// The least distance of the edge between the parameters `s` and `t` from the other face, as
    /// far as the search gets to `aim`.
    fn near(&mut self, s: f64, t: f64, aim: Aim) -> Result<CurveGap, Halt> {
        let over = Extent1d::new(s.min(t), s.max(t)).ok_or(Halt::Enclosure)?;
        let faces = [self.other.id()];
        let (curve, body) = (self.bd.curve, self.body);
        reached(curve_contact(
            curve,
            over,
            body,
            &faces,
            &[],
            aim,
            self.budget,
            self.stop,
        ))
    }

    /// `allowance` asked to the width a verdict leaves open ([`NEAR`]).
    fn against(&self, allowance: f64) -> Aim {
        Aim::Decide {
            allowance,
            width: (NEAR * self.allowed).max(self.floor),
        }
    }

    /// The point that proves a touch: within the allowance, and no shared vertex's own.
    fn touch(&mut self, near: &CurveGap) -> Option<Point3> {
        let witness = near.witness?;
        let (at, off) = (witness.on_curve, read(self.bd.curve, witness.at).1);
        let free = |c: &Corner| {
            let round = off + ROUND * (at.to_vec().length() + c.at.to_vec().length());
            (at - c.at).length() > c.reach + self.allowed + round
        };
        (near.gap.upper() <= self.allowed
            && self
                .limit
                .touches(near.gap, at, witness.on_body.point, self.budget)
            && self.corners.iter().all(free))
        .then_some(at)
    }

    /// The verdict on a part of the edge that does not start at a shared vertex.
    fn whole(&mut self, s: f64, t: f64) -> Result<Edge, Halt> {
        let far = self.near(s, t, self.against(2.0 * self.allowed))?;
        if far.gap.lower() > 2.0 * self.allowed {
            return Ok(Edge::Clear);
        }
        let near = self.near(s, t, self.against(self.allowed))?;
        Ok(self
            .touch(&near)
            .map_or(Edge::Open(Why::AtAllowance), Edge::Touch))
    }

    /// What the edge does from its end `from`, at the shared vertex `q`, to `to` (module doc).
    fn leaving(&mut self, q: &Corner, from: f64, to: f64) -> Result<Way, Halt> {
        let at = |f: f64| station(from, to, f);
        let held = q.reach + self.allowed;
        let inside = |f: f64| {
            let (s, t) = (from.min(at(f)), from.max(at(f)));
            s < t && box_far(q.at, &boxed(self.bd.curve.enclose_over(s, t))) <= held
        };
        if inside(1.0) {
            return Ok(Way::Gone(Edge::Clear));
        }
        // The share of the way the vertex holds.
        let (mut first, mut past) = (0.0, 1.0);
        for _ in 0..60 {
            let f = 0.5 * (first + past);
            if inside(f) { first = f } else { past = f }
        }
        if first <= 0.0 {
            return Ok(Way::Gone(Edge::Open(Why::Enclosure)));
        }
        if self.leaves(q, from, at(first), to)? {
            return Ok(Way::All);
        }
        for _ in 0..STRETCHES {
            let end = (2.0 * first).min(1.0);
            let (mut f, mut step) = (first, end - first);
            let least = step / f64::from(1_u32 << HALVINGS);
            while f < end {
                let next = if f + step >= end { end } else { f + step };
                let (s, t) = (at(f), at(next));
                // Shares apart at one parameter have no edge between them.
                if next > f && (s == t || self.leaves(q, from, s, t)?) {
                    f = next;
                    continue;
                }
                // A share that a step does not change has nothing to ask, and the way on from it cannot
                // be cut finer: it is not proved.
                if s != t {
                    let near = self.near(s, t, self.against(2.0 * self.allowed))?;
                    if near.gap.lower() > 2.0 * self.allowed {
                        return Ok(Way::Gone(if t == to {
                            Edge::Clear
                        } else {
                            self.whole(t, to)?
                        }));
                    }
                }
                step *= 0.5;
                if s == t || step < least {
                    return Ok(Way::Gone(
                        self.capped(|r| r.comes_back(at(first), from, to))?,
                    ));
                }
            }
            if end >= 1.0 {
                return Ok(Way::All);
            }
            first = end;
        }
        Ok(Way::Gone(Edge::Open(Why::Ceiling)))
    }

    /// `ask` with no more than [`RETURN_WORK`] of the budget: open past it.
    fn capped(&mut self, ask: impl FnOnce(&mut Self) -> Result<Edge, Halt>) -> Result<Edge, Halt> {
        let cap = RETURN_WORK.min(self.budget.remaining());
        let own = self.budget.part(cap);
        let whole = std::mem::replace(self.budget, own);
        let got = ask(self);
        let spent = std::mem::replace(self.budget, whole).used();
        self.budget
            .charge(spent.min(cap))
            .map_err(|_| Halt::Exhausted)?;
        match got {
            Err(Halt::Exhausted) if cap == RETURN_WORK => Ok(Edge::Open(Why::Ceiling)),
            got => got,
        }
    }

    /// Whether the edge comes nearer the other face again on its way from `s` to `to`, away from its end
    /// `from` at a shared vertex: a touch where the farthest a stretch comes near is proved below the
    /// least distance of one before it, at a point no shared vertex holds. Else it is open.
    // perf: PF6988: some searches a stretch, only on an edge not proved to leave.
    fn comes_back(&mut self, s: f64, from: f64, to: f64) -> Result<Edge, Halt> {
        let open = Edge::Open(Why::AtAllowance);
        let (mut s, mut farthest) = (s, 0.0_f64);
        for _ in 0..STRETCHES {
            let next = from + 2.0 * (s - from);
            let last = if to > from { next >= to } else { next <= to };
            let next = if last { to } else { next };
            let mut near = self.near(s, next, self.against(2.0 * self.allowed))?;
            if near.gap.lower() > 2.0 * self.allowed {
                // It left: only a return is a verdict on what was not proved before.
                if last {
                    return Ok(open);
                }
                return Ok(match self.whole(next, to)? {
                    touch @ Edge::Touch(_) => touch,
                    _ => open,
                });
            }
            // No finer than a verdict at the allowance.
            let want = (0.25 * near.gap.upper()).max((NEAR * self.allowed).max(self.floor));
            if near.gap.width() > want {
                near = self.near(s, next, Aim::Width(want))?;
            }
            if near.gap.upper() < farthest
                && let Some(p) = self.touch(&near)
            {
                return Ok(Edge::Touch(p));
            }
            if last {
                break;
            }
            farthest = farthest.max(near.gap.lower());
            s = next;
        }
        Ok(open)
    }

    /// Whether the edge's distance from the other face is proved to grow from `s` to `t`, where it is
    /// within `2 a`, away from its end `from` at the shared vertex `q` (module doc).
    fn leaves(&mut self, q: &Corner, from: f64, s: f64, t: f64) -> Result<bool, Halt> {
        self.stop.check().map_err(|_| Halt::Cancelled)?;
        self.budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let curve = self.bd.curve;
        let sign = Ivl::from(if t > from { 1.0 } else { -1.0 });
        let piece = Piece::of(curve, s, t);
        let (along, bx) = (piece.along, piece.bx);
        let far = 2.0 * self.allowed;
        if !self.over_the_face(&piece)? {
            return Ok(false);
        }
        // The other face's edges.
        let way = curve.enclose_jet_over(from.min(t), from.max(t)).d[0] * sign;
        let start = read(curve, from);
        // Rounded outward, and with the sign of the way.
        let [least, most] = [(less(s, from) * sign).lo, (less(t, from) * sign).hi];
        let mut close = Vec::new();
        for rim in self.rims {
            if boxes_lower(&rim.bx, &bx) <= far
                && !self.beside(q, rim, &bx, start, [along, way], [least, most])
            {
                close.push(rim.edge);
            }
        }
        if close.is_empty() {
            return Ok(true);
        }
        let over = Extent1d::new(s.min(t), s.max(t)).ok_or(Halt::Enclosure)?;
        let aim = self.against(far);
        let near = curve_contact(
            curve,
            over,
            self.body,
            &[],
            &close,
            aim,
            self.budget,
            self.stop,
        );
        Ok(reached(near)?.gap.lower() > far)
    }

    /// Whether the piece goes away from the other face's surface at every nearest point inside the face.
    fn over_the_face(&mut self, piece: &Piece) -> Result<bool, Halt> {
        let surface = self.other.surface();
        let Some(mut uv) = self.other.uv_box() else {
            return Ok(false);
        };
        let far = 2.0 * self.allowed;
        // Each pass cuts to a sixteenth of the box at best.
        for _ in 0..16 {
            let Some(cut) = near_part(surface, uv, piece.mid, (piece.reach + far) * (1.0 + ROUND))
            else {
                return Ok(true);
            };
            let ([w, h], [cw, ch]) = (sides(uv), sides(cut));
            let small = cw <= 0.5 * w || ch <= 0.5 * h;
            uv = cut;
            if !small {
                break;
            }
        }
        if goes_away(surface, piece, uv) {
            return Ok(true);
        }
        // perf: PF6988: a few dozen ranges, only on a piece the box above does not prove: where the edge
        // is tangent to the face the face turns more over `2 a` than the edge has left it.
        for _ in 0..3 {
            let Some(cut) = self.under(piece, uv) else {
                return Ok(true);
            };
            if cut == uv {
                break;
            }
            uv = cut;
            if goes_away(surface, piece, uv) {
                return Ok(true);
            }
        }
        Ok(self.beside_the_face(piece, uv)? || self.beyond(uv)?)
    }

    /// Whether no nearest point of the piece inside the face is on a plane face it runs beside, `uv`
    /// holding them all. [`Rim::beyond`] keeps the face's edges off a ball about `uv`, which a long piece
    /// at a small angle to one of them does not allow. On a plane the nearest points lie in what is
    /// common to `uv` and, for each edge of the face, the slab square to the edge that holds the piece:
    /// a convex part of the plane. Where every edge is off its own slab by more than its image may be off
    /// it, no edge comes into that part, and one point of it outside the face puts all of it outside.
    /// That point is the middle of `uv`, whose image has to be proved in every slab ([`image_within`]).
    /// What is not proved is not told, and is left to [`Rim::beyond`].
    // perf: PF6547: two ranges and a lift for each edge of the face, only on a piece in or near the
    // plane of a plane face.
    fn beside_the_face(&self, piece: &Piece, uv: Extent2d) -> Result<bool, Halt> {
        let (face, surface) = (self.other, self.other.surface());
        if !matches!(surface, Surface::Plane(_)) || self.rims.is_empty() {
            return Ok(false);
        }
        let Some(normal) = surface.normal_direction_over(uv) else {
            return Ok(false);
        };
        let up = Vec3::new(normal.x.mid(), normal.y.mid(), normal.z.mid());
        let far = Ivl::from(2.0 * self.allowed * (1.0 + ROUND));
        let long = normal.dot(normal).sqrt();
        let mut clear = f64::INFINITY;
        for rim in self.rims {
            let edge = Piece::of(rim.curve, rim.over.min(), rim.over.max());
            let along = Vec3::new(edge.along.x.mid(), edge.along.y.mid(), edge.along.z.mid());
            let Some(square) = up.cross(along).normalized() else {
                return Ok(false);
            };
            let square = exactly(square.as_vec());
            // A nearest point is off its own by no more than `2 a`, along the normal.
            let pad = (far * Ivl::from(normal.dot(square).mag()) / long
                + Ivl::from(ROUND * piece.mid.to_vec().length()))
            .hi;
            let slab = piece.range_along(square) + Ivl::new(-pad, pad);
            let off = edge.range_along(square);
            // How far apart they are in space, at the least: `square` is of unit length by rounding only.
            let apart = less(off.lo, slab.hi).lo.max(less(slab.lo, off.hi).lo);
            let gap = (Ivl::from(apart) / square.dot(square).sqrt()).lo;
            if !pad.is_finite()
                || gap.is_nan()
                || gap <= 0.0
                || !image_within(surface, uv.mid(), square, slab)
            {
                return Ok(false);
            }
            clear = clear.min(gap);
        }
        if face.contains_uv(uv.mid()) != Some(UvSide::Outside) {
            return Ok(false);
        }
        // The face ends at its edges' images on the plane, not at the edges.
        for e in face.uses() {
            self.stop.check().map_err(|_| Halt::Cancelled)?;
            if lift_to(e, 0.25 * clear).is_none_or(|off| off >= clear) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the surface over `uv` lies wholly outside the face: its middle does, and no edge of the
    /// face comes into it. An edge may run on the face's own surface, past the face's end: the line a
    /// wall's rim was slid along.
    // perf: PF6988: a distance for each edge of the face near it and a lift of each, only on a piece
    // whose side of the surface is not told.
    fn beyond(&mut self, uv: Extent2d) -> Result<bool, Halt> {
        let (face, surface) = (self.other, self.other.surface());
        let Some(cell) = surface.box_over(uv) else {
            return Ok(false);
        };
        if face.contains_uv(uv.mid()) != Some(UvSide::Outside) {
            return Ok(false);
        }
        let middle = surface.point(uv.mid());
        let cell = [
            Ivl::new(cell.x_min(), cell.x_max()),
            Ivl::new(cell.y_min(), cell.y_max()),
            Ivl::new(cell.z_min(), cell.z_max()),
        ];
        let size = box_far(middle, &cell) * (1.0 + ROUND) + ROUND * middle.to_vec().length();
        let mut clear = f64::INFINITY;
        for rim in self.rims {
            let mut far = box_lower(middle, &rim.bx);
            if far <= 2.0 * size {
                let aim = Aim::Width((0.125 * size).max(self.floor));
                let (budget, stop) = (&mut *self.budget, self.stop);
                match point_curve_gap(middle, rim.curve, &rim.over, aim, budget, stop) {
                    Ok(gap) => far = far.max(gap.lower()),
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    }) => {
                        return Err(Halt::Cancelled);
                    }
                    Err(GapError::Undecided {
                        why: Short::Exhausted(_),
                        ..
                    }) => {
                        return Err(Halt::Exhausted);
                    }
                    Err(_) => {}
                }
            }
            clear = clear.min(far - size);
            if clear.is_nan() || clear <= 0.0 {
                return Ok(false);
            }
        }
        // The face ends at its edges' images on the surface, not at the edges.
        for e in face.uses() {
            self.stop.check().map_err(|_| Halt::Cancelled)?;
            if lift_to(e, 0.25 * clear).is_none_or(|off| off >= clear) {
                return Ok(false);
            }
        }
        Ok(!self.rims.is_empty())
    }

    /// The part of `uv` that holds every nearest point `f` inside the face of a point `p` of the piece
    /// within `2 a` of it; `None` where there is none. `p - f` is along the normal at `f`, so along a
    /// direction square to the normals' middle they are apart by no more than `2 a` times how far the
    /// normals lean that way: quarters of the box whose range there is farther are cut off.
    fn under(&self, piece: &Piece, uv: Extent2d) -> Option<Extent2d> {
        let surface = self.other.surface();
        let Some(normal) = surface.normal_direction_over(uv) else {
            return Some(uv);
        };
        let middle = Vec3::new(normal.x.mid(), normal.y.mid(), normal.z.mid());
        let Some([e, g]) = middle.normalized().and_then(scx_curve::plane_axes) else {
            return Some(uv);
        };
        let long = normal.dot(exactly(middle * (1.0 / middle.length()))).lo;
        if long <= 0.0 {
            return Some(uv);
        }
        let far = 2.0 * self.allowed * (1.0 + ROUND);
        let windows = [e, g].map(|e| {
            let axis = exactly(e);
            let lean = far * normal.dot(axis).mag() / long;
            let pad = lean * (1.0 + ROUND) + ROUND * piece.mid.to_vec().length();
            let at = piece.range_along(axis);
            // The box holds it too, and does not grow with the speed the piece is run through at.
            let [x, y, z] = piece.bx;
            let held = Vec3::new(x, y, z).dot(axis);
            let at = Ivl::new(at.lo.max(held.lo), at.hi.min(held.hi));
            (e, at + Ivl::new(-pad, pad))
        });
        let off = |cell: Extent2d| {
            windows.iter().any(|(e, w)| {
                let at = surface.range_along(*e, cell);
                at.is_some_and(|r| r.lo > w.hi || r.hi < w.lo)
            })
        };
        if off(uv) {
            return None;
        }
        let mut uv = uv;
        for _ in 0..64 {
            let before = uv;
            for side in 0..4 {
                let (x0, y0, x1, y1) = (uv.x_min(), uv.y_min(), uv.x_max(), uv.y_max());
                let (x, y) = (0.25 * (x1 - x0), 0.25 * (y1 - y0));
                let (cell, rest) = match side {
                    0 => ((x0, y0, x0 + x, y1), (x0 + x, y0, x1, y1)),
                    1 => ((x1 - x, y0, x1, y1), (x0, y0, x1 - x, y1)),
                    2 => ((x0, y0, x1, y0 + y), (x0, y0 + y, x1, y1)),
                    _ => ((x0, y1 - y, x1, y1), (x0, y0, x1, y1 - y)),
                };
                let [cell, rest] =
                    [cell, rest].map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d));
                if let (Some(cell), Some(rest)) = (cell, rest)
                    && off(cell)
                {
                    uv = rest;
                }
            }
            if uv == before {
                break;
            }
        }
        Some(uv)
    }

    /// Whether the edge, from `start` at the shared vertex `q` with its derivatives in `way`, `least`
    /// parameters along or more and `most` or fewer, and in the box `bx` with its derivative in `along`, goes away from every
    /// nearest point of `rim`, an edge of the other face from `q`.
    fn beside(
        &self,
        q: &Corner,
        rim: &Bound<'_>,
        bx: &[Ivl; 3],
        (start, off): (Point3, f64),
        [along, way]: [Vec3<Ivl>; 2],
        [least, most]: [f64; 2],
    ) -> bool {
        let Some(edge) = self.body.edge(rim.edge) else {
            return false;
        };
        let (lo, hi) = (rim.over.min(), rim.over.max());
        let (from, to) = match [edge.start().id(), edge.end().id()].map(|v| v == q.vertex) {
            [true, false] => (lo, hi),
            [false, true] => (hi, lo),
            _ => return false,
        };
        // The part of it that comes within `2 a` of the piece.
        let far = 2.0 * self.allowed;
        let reach = (box_far(q.at, bx) + far) * (1.0 + ROUND);
        let mut end = to;
        for _ in 0..60 {
            let half = 0.5 * (from + end);
            let (s, t) = (half.min(end), half.max(end));
            if s >= t || box_lower(q.at, &boxed(rim.curve.enclose_over(s, t))) <= reach {
                break;
            }
            end = half;
        }
        let tip = read(rim.curve, end);
        if box_lower(tip.0, bx) <= far + tip.1 {
            return false;
        }
        let sign = Ivl::from(if to > from { 1.0 } else { -1.0 });
        let other = rim.curve.enclose_jet_over(from.min(end), from.max(end)).d[0] * sign;
        // The edge's point from `rim`'s end, for each parameter it is along: `way`, and what the two
        // ends are apart for each parameter.
        let (foot, foot_off) = read(rim.curve, from);
        let round = off + foot_off + ROUND * (start.to_vec().length() + foot.to_vec().length());
        let apart = {
            let d = start - foot;
            let near = Ivl::new(-round, round);
            Vec3::new(
                near + Ivl::from(d.x),
                near + Ivl::from(d.y),
                near + Ivl::from(d.z),
            )
        };
        let each = Ivl::from(1.0) / Ivl::new(least, most);
        let out = Vec3::new(
            way.x + apart.x * each,
            way.y + apart.y * each,
            way.z + apart.z * each,
        );
        let square = other.dot(other);
        if square.lo <= 0.0 {
            return false;
        }
        // The nearest point is `rim`'s end, or inside it.
        let from_end = along.dot(out);
        let from_inside = from_end - along.dot(other) * other.dot(out) / square;
        // One that runs the other way has none inside it.
        from_end.lo > 0.0 && (from_inside.lo > 0.0 || other.dot(out).hi < 0.0)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::{Document, FaceId};
    use scx_num::eft::{two_prod, two_sum};
    use scx_num::fmath::powi;
    use scx_num::frame::Frame;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;
    use scx_testkit::bodies::{Kind, generate};

    use super::super::bounds;
    use super::*;

    const ALLOWED: f64 = 1e-5;

    /// The box `[0, 3]^3`, its top flat, or a biquadratic net `c (4 u (1 - u) v (1 - v))` over it.
    fn boxed_top(c: f64) -> (Brep, FaceId) {
        let made = generate(Kind::Cavity, 0, 1).unwrap().draft;
        let b = made
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let top = b
            .faces()
            .find(|f| f.uses().all(|u| u.edge().start().point().z == 3.0))
            .unwrap()
            .id();
        if c == 0.0 {
            return (b, top);
        }
        let face = b.face(top).unwrap();
        let bx = face.uv_box().unwrap();
        let (lo, hi) = (bx.min(), bx.max());
        let at = |i: usize, lo: f64, hi: f64| lo + (hi - lo) * i as f64 / 2.0;
        let mut points = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                let uv = Point2::new(at(i, lo.x, hi.x), at(j, lo.y, hi.y));
                let p = face.surface().point(uv);
                points.push([p.x, p.y, p.z + if i == 1 && j == 1 { c } else { 0.0 }]);
            }
        }
        let knots = |lo: f64, hi: f64| KnotVector::new(2, [[lo; 3], [hi; 3]].concat()).unwrap();
        let net = NurbsSurface::new(
            knots(lo.x, hi.x),
            knots(lo.y, hi.y),
            Net::new(3, 3, points).unwrap(),
            None,
        )
        .unwrap();
        let mut d = b.into_draft();
        d.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let b = d
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        (b, top)
    }

    /// The edge from the top's corner along its diagonal, `long` in x and in y, over the top by
    /// `heights` allowances (value and slope at each parameter, a cubic between), as a curve of degree
    /// four in one piece between each two of them, and `cut` pieces of each.
    fn over_the_top(c: f64, long: f64, heights: &[[f64; 3]], cut: usize, back: bool) -> Curve {
        let k = long / 3.0;
        let choose =
            |n: usize, r: usize| (0..r).fold(1.0, |x, i| x * (n - i) as f64 / (i + 1) as f64);
        let mut points: Vec<[f64; 3]> = Vec::new();
        let mut breaks = vec![0.0];
        for w in heights.windows(2) {
            let [[t0, h0, m0], [t1, h1, m1]] = [w[0], w[1]];
            let l = t1 - t0;
            // In `x = (t - t0) / l`.
            let cubic = [
                h0,
                m0 * l,
                3.0 * (h1 - h0) - (2.0 * m0 + m1) * l,
                2.0 * (h0 - h1) + (m0 + m1) * l,
            ];
            for n in 0..cut {
                let (x0, dx) = (n as f64 / cut as f64, 1.0 / cut as f64);
                let (a, b) = (t0 + l * x0, l * dx);
                // `c (2 u (1 - u))^2`, `u = k (a + b y)`.
                let (p, q) = (k * a, k * b);
                let root = [2.0 * p * (1.0 - p), 2.0 * q * (1.0 - 2.0 * p), -2.0 * q * q];
                let mut z = [3.0, 0.0, 0.0, 0.0, 0.0];
                for (i, x) in root.iter().enumerate() {
                    for (j, y) in root.iter().enumerate() {
                        z[i + j] += c * x * y;
                    }
                }
                for (e, h) in cubic.iter().enumerate() {
                    for (r, z) in z.iter_mut().enumerate().take(e + 1) {
                        *z += ALLOWED
                            * h
                            * choose(e, r)
                            * powi(x0, (e - r) as i32)
                            * powi(dx, r as i32);
                    }
                }
                for i in 0..5 {
                    if i == 0 && !points.is_empty() {
                        continue;
                    }
                    let x = long * (a + b * i as f64 / 4.0);
                    let z = (0..=i).map(|r| choose(i, r) / choose(4, r) * z[r]).sum();
                    points.push([x, x, z]);
                }
                breaks.push(a + b);
            }
        }
        if back {
            points.reverse();
            breaks.reverse();
            for t in &mut breaks {
                *t = 1.0 - *t;
            }
        }
        let last = breaks.len() - 1;
        let knots = breaks
            .iter()
            .enumerate()
            .flat_map(|(i, &t)| vec![t; if i == 0 || i == last { 5 } else { 4 }])
            .collect();
        let knots = KnotVector::new(4, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn verdict(c: f64, long: f64, heights: &[[f64; 3]], cut: usize, back: bool) -> Edge {
        judged(c, &over_the_top(c, long, heights, cut, back), back)
    }

    /// `curve`, a spline over `[0, 1]`, over `[by, by + 1]`.
    fn shifted(curve: &Curve, by: f64) -> Curve {
        let Curve::Nurbs(n) = curve else {
            panic!("a spline")
        };
        let knots = n.knots().iter().map(|&t| by + t).collect();
        let knots = KnotVector::new(4, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, n.points().to_vec(), None).unwrap(),
        ))
    }

    /// The verdict on `curve`, from the top's corner at its start, or at its end where it runs `back`.
    fn judged(c: f64, curve: &Curve, back: bool) -> Edge {
        judged_over(c, curve, [0.0, 1.0], back)
    }

    /// [`judged`] for a curve over `[lo, hi]`.
    fn judged_over(c: f64, curve: &Curve, [lo, hi]: [f64; 2], back: bool) -> Edge {
        let (body, top) = boxed_top(c);
        let face = body.face(top).unwrap();
        let over = Extent1d::new(lo, hi).unwrap();
        let (mut budget, stop) = (Budget::new(10_000_000), Stop::new());
        let rims = bounds(face).unwrap();
        let corner = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 3.0)).length() < 1e-9)
            .unwrap();
        let corners = [Corner {
            vertex: corner.id(),
            at: corner.point(),
            reach: 1e-6,
            gap: 0.0,
            recorded: None,
            run: None,
        }];
        let bd = Bound {
            edge: body.edges().next().unwrap().id(),
            curve,
            over,
            bx: boxed(curve.enclose_over(lo, hi)),
            uv: None,
        };
        let far = crate::clearance::Extent::known([c.abs() + 10.0; 3]);
        let mut rim = Rim {
            body: &body,
            bd: &bd,
            other: face,
            rims: &rims,
            corners: &corners,
            allowed: ALLOWED,
            limit: Limit::new(ALLOWED, scx_num::units::Resolution::default(), &far),
            floor: 1e-12,
            budget: &mut budget,
            stop: &stop,
        };
        let (from, to) = if back { (hi, lo) } else { (lo, hi) };
        let got = rim.alone(&corners[0], from, to).unwrap();
        // An open edge costs its searches and no more, however long it runs beside the face.
        assert!(budget.used() < 100_000, "{c}: {}", budget.used());
        got
    }

    /// Row PF6547: a plane whose origin is 1e12 out, read where its axes cancel that. The point comes
    /// out at nought, but the stored origin and axis put it 2e-5 and more off in `x` and in `y`: a slab
    /// about nought narrower than that is not proved to hold it, and one that is wide enough is.
    #[test]
    fn a_point_far_along_a_far_plane_is_not_taken_where_it_rounds_to() {
        let frame = Frame::new(
            Point3::new(6e11, 8e11, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.6, 0.8, 0.0),
        )
        .unwrap();
        let axis: Vec3 = frame.x().into();
        let plane = Surface::Plane(Plane::new(frame));
        let at = Point2::new(-1e12, 0.0);
        let read = plane.point(at);
        for (e, from, along, read) in [
            (Vec3::new(1.0, 0.0, 0.0), 6e11, axis.x, read.x),
            (Vec3::new(0.0, 1.0, 0.0), 8e11, axis.y, read.y),
        ] {
            // where it is: the product and the sum without their rounding
            let (p, p_off) = two_prod(-1e12, along);
            let (q, q_off) = two_sum(from, p);
            let truth = q + (q_off + p_off);
            assert!((read - truth).abs() > 1e-5, "{read} {truth}");
            let around = |c: f64, w: f64| Ivl::new(c - w, c + w);
            assert!(!image_within(&plane, at, exactly(e), around(read, 1e-6)));
            assert!(!image_within(&plane, at, exactly(e), around(truth, 1e-6)));
            assert!(image_within(&plane, at, exactly(e), around(read, 1.0)));
        }
        // near its origin the same plane's point is known closely enough for the coordinates' size
        let near = Point2::new(1.0, 0.0);
        let y = plane.point(near).y;
        let slab = Ivl::new(y - 1.0, y + 1.0);
        assert!(image_within(&plane, near, exactly(Vec3::Y), slab));
    }

    /// Row PF6988: an edge that leaves the face to four allowances and comes back to three quarters of
    /// one touches it there, though the least distance of each stretch as long as the way before it is
    /// past the last one's; one that only leaves does not. Either way along and in one piece or several.
    /// Over a plane at the scale of the vertex's ball and at the body's; over a bowed net at the ball's.
    /// An edge that follows the bow for a body's length a hundred-thousandth of a turn off it is not told
    /// from one that comes back to it, and both are left open.
    #[test]
    fn an_edge_that_comes_back_to_the_face_touches_it_and_one_that_leaves_does_not() {
        let returns = [
            [0.0, 0.0, 1.0],
            [0.55, 0.55, 1.0],
            [0.65, 4.0, 0.0],
            [0.8, 0.75, 0.0],
            [1.0, 3.0, 0.0],
        ];
        let leaves = [[0.0, 0.0, 1.0], [0.55, 0.55, 1.0], [1.0, 4.0, 8.0]];
        let ball = 32.0 * 1.1e-5 / 2.0_f64.sqrt();
        for (c, long) in [
            (0.0, ball),
            (0.4, ball),
            (-0.4, ball),
            (0.0, 1.0),
            (0.4, 1.0),
        ] {
            for (cut, back) in [(1, false), (1, true), (3, false), (3, true)] {
                let what = format!("{c} {long} {cut} {back}");
                let back_to_it = verdict(c, long, &returns, cut, back);
                let away = verdict(c, long, &leaves, cut, back);
                if c != 0.0 && long == 1.0 {
                    assert!(
                        matches!(back_to_it, Edge::Open(_)),
                        "{what}: {back_to_it:?}"
                    );
                    assert!(matches!(away, Edge::Open(_)), "{what}: {away:?}");
                    continue;
                }
                let Edge::Touch(p) = back_to_it else {
                    panic!("{what}: {back_to_it:?}")
                };
                let t = p.x / long;
                assert!(t > 0.72 && t < 0.9, "{what}: {t}");
                assert!(matches!(away, Edge::Clear), "{what}: {away:?}");
            }
        }
    }

    /// The same two edges with their knots from 4096 and from -1000: nothing hangs on where a curve's
    /// parameter starts, though it is rounded more coarsely there.
    #[test]
    fn an_edge_leaves_or_comes_back_wherever_its_parameter_starts() {
        let returns = [
            [0.0, 0.0, 1.0],
            [0.55, 0.55, 1.0],
            [0.65, 4.0, 0.0],
            [0.8, 0.75, 0.0],
            [1.0, 3.0, 0.0],
        ];
        let leaves = [[0.0, 0.0, 1.0], [0.55, 0.55, 1.0], [1.0, 4.0, 8.0]];
        let ball = 32.0 * 1.1e-5 / 2.0_f64.sqrt();
        for c in [0.0, 0.4, -0.4] {
            for by in [4096.0, -1000.0] {
                for back in [false, true] {
                    let of = |heights: &[[f64; 3]]| {
                        let curve = shifted(&over_the_top(c, ball, heights, 1, back), by);
                        judged_over(c, &curve, [by, by + 1.0], back)
                    };
                    let (there, away) = (of(&returns), of(&leaves));
                    assert!(
                        matches!(there, Edge::Touch(_)),
                        "{c} {by} {back}: {there:?}"
                    );
                    assert!(matches!(away, Edge::Clear), "{c} {by} {back}: {away:?}");
                }
            }
        }
    }

    /// An edge over `[-1, hi]` that stays in the vertex's ball to 0 and does the rest of its way past it:
    /// out to a tenth over the face, back onto it at three quarters, and to a tenth again. Of the second
    /// degree and of the first, its knots reflected and its points reversed where it runs `back`.
    fn late(degree: usize, hi: f64, back: bool) -> (Curve, [f64; 2]) {
        let (mut knots, mut points) = if degree == 1 {
            let points = [
                (0.0, 3.0),
                (2e-6, 3.000_001),
                (0.2, 3.1),
                (0.3, 3.0),
                (0.4, 3.1),
            ];
            (
                vec![-1.0, -1.0, 0.0, 0.5 * hi, 0.75 * hi, hi, hi],
                points.to_vec(),
            )
        } else {
            let points = [
                (0.0, 3.0),
                (2e-6, 3.000_001),
                (3e-6, 3.000_002),
                (0.2, 3.1),
                (0.3, 3.0),
                (0.4, 3.0),
                (0.5, 3.1),
            ];
            let inner = [0.0, 0.25 * hi, 0.5 * hi, 0.75 * hi];
            ([&[-1.0; 3][..], &inner, &[hi; 3]].concat(), points.to_vec())
        };
        let mut over = [-1.0, hi];
        if back {
            knots.reverse();
            for t in &mut knots {
                *t = -*t;
            }
            points.reverse();
            over = [-hi, 1.0];
        }
        let points = points.iter().map(|&(x, z)| [x, x, z]).collect();
        let knots = KnotVector::new(degree, knots).unwrap();
        let curve = NurbsCurve::new(knots, points, None).unwrap();
        (Curve::Nurbs(Arc::new(curve)), over)
    }

    /// Row PF6988: from -1 to 2^-54 is 1 when rounded, and -1 and 1 are 0: an end made again from its
    /// distance leaves out all the edge does past 0, a second contact with the face among it. No number
    /// is there to cut the way on at: it is left open, as a verdict and not a failed search. Over
    /// `[-1, 1]`, where nothing rounds, the edge is not cleared either.
    #[test]
    fn an_edge_is_asked_to_its_own_end_where_its_length_is_rounded() {
        let short = powi(2.0, -54);
        assert_eq!(-1.0 + (short - -1.0), 0.0);
        let mut wrong = Vec::new();
        for degree in [1, 2] {
            for back in [false, true] {
                let of = |hi: f64| {
                    let (curve, over) = late(degree, hi, back);
                    judged_over(0.0, &curve, over, back)
                };
                for hi in [short, 1.0] {
                    let got = of(hi);
                    if !matches!(got, Edge::Touch(_) | Edge::Open(_)) {
                        wrong.push(format!("{degree} {back} {hi}: {got:?}"));
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:?}");
    }

    /// The stations of an edge keep between its ends, in order, and the last is its end.
    #[test]
    fn the_stations_of_an_edge_keep_within_it_and_end_at_its_end() {
        let small = powi(2.0, -54);
        for (lo, hi) in [
            (-1.0, small),
            (-1.0, -small),
            (0.1, 0.7),
            (-0.3, 1e-17),
            (4096.0, 4096.0_f64.next_up()),
            (-1e9, 1e-9),
        ] {
            for (from, to) in [(lo, hi), (hi, lo)] {
                let mut last = from;
                let near_whole = [1.0_f64.next_down().next_down(), 1.0_f64.next_down(), 1.0];
                let shares = (0..64).map(|i| f64::from(i) / 64.0).chain(near_whole);
                for f in shares {
                    let t = station(from, to, f);
                    assert!(t >= lo && t <= hi, "{from} {to} {f}: {t}");
                    let on = if to > from { t >= last } else { t <= last };
                    assert!(on, "{from} {to} {f}: {t} after {last}");
                    last = t;
                }
                assert_eq!(last, to, "{from} {to}");
            }
        }
    }

    /// A piece between neighbouring numbers has its rounded middle at one of its ends: read by its
    /// derivative it still holds both, whichever end that is and whichever way it is run.
    #[test]
    fn a_piece_holds_both_its_ends_where_its_middle_is_rounded() {
        let axis = exactly(Vec3::X);
        let mut at_end = [0, 0];
        for from in [1.0_f64, 1.0_f64.next_up(), 4096.0, -3.0, 1e9 + 1.0] {
            for steps in 1..=3 {
                let to = (0..steps).fold(from, |t, _| t.next_up());
                let knots = KnotVector::new(1, vec![from, from, to, to]).unwrap();
                let ends = vec![[0.0; 3], [1.0, 0.0, 0.0]];
                let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()));
                for (s, t) in [(from, to), (to, from)] {
                    let piece = Piece::of(&curve, s, t);
                    let held = piece.range_along(axis);
                    assert!(held.lo <= 0.0 && held.hi >= 1.0, "{s} {t}: {held:?}");
                    assert!(held.lo >= -0.01 && held.hi <= 1.01, "{s} {t}: {held:?}");
                    at_end[0] += usize::from(steps == 1 && piece.mid.x == 0.0);
                    at_end[1] += usize::from(steps == 1 && piece.mid.x == 1.0);
                }
            }
        }
        assert!(at_end.iter().all(|&n| n > 0), "{at_end:?}");
    }

    /// A plane whose origin is 1e9 away has points beside the world's, left of parts that cancel: the
    /// one computed is up to 1e-7 off, on either side. An edge that starts between the computed point
    /// and the plane, and goes away from the first, goes through the plane: no proof that it leaves. One
    /// that starts 1e-5 away does.
    #[test]
    fn an_edge_within_the_rounding_of_a_surface_point_is_not_told_to_leave_it() {
        let (n, x) = (Vec3::new(-0.8, 0.0, 0.6), Vec3::new(0.6, 0.0, 0.8));
        let frame = Frame::new(Point3::ORIGIN + x * -1e9, n, x).unwrap();
        let (o, x, n) = (frame.origin(), frame.x().as_vec(), frame.z().as_vec());
        let plane = Surface::Plane(Plane::new(frame));
        let mut asked = [0, 0];
        for k in 0..200 {
            let u = 1e9 + f64::from(k);
            let foot = plane.point(Point2::new(u, 0.0));
            // The plane's own point less the computed one, by exact products and sums.
            let off = |o: f64, x: f64, foot: f64| {
                let (p, low) = two_prod(u, x);
                let (sum, rest) = two_sum(o, p);
                (sum - foot) + rest + low
            };
            let off = Vec3::new(off(o.x, x.x, foot.x), 0.0, off(o.z, x.z, foot.z));
            let high = off.dot(n);
            if high.abs() < 2e-8 {
                continue;
            }
            let way = n * high.signum();
            let uv = Extent2d::from_bounds(u - 1e-6, -1e-6, u + 1e-6, 1e-6).unwrap();
            let leaves = |start: Point3| {
                let line = Curve::Line(scx_curve::Line::new(start, way).unwrap());
                goes_away(&plane, &Piece::of(&line, 0.0, 1.0), uv)
            };
            assert!(!leaves(foot + n * (0.5 * high)), "{u}: {high}");
            assert!(leaves(foot + way * 1e-5), "{u}: {high}");
            asked[usize::from(high > 0.0)] += 1;
        }
        assert!(asked.iter().all(|&n| n > 0), "{asked:?}");
    }

    /// Row PF6988: the last three tenths of the edge run through in 1e-10 of its parameter. What the
    /// edge does there is read by where it is, not by its parameter: it left, and does not touch.
    #[test]
    fn an_edge_run_through_at_uneven_speed_leaves_all_the_same() {
        let leaves = [[0.0, 0.0, 1.0], [0.7, 0.7, 1.0], [1.0, 4.0, 11.0]];
        let Curve::Nurbs(even) = over_the_top(0.0, 3.5e-4, &leaves, 1, false) else {
            panic!("a spline")
        };
        let squeeze = |t: f64| match t {
            t if t >= 1.0 => 1.0,
            t => t / 0.7 * (1.0 - 1e-10),
        };
        let knots = even.knots().iter().map(|&t| squeeze(t)).collect();
        let points = even.points().to_vec();
        let knots = KnotVector::new(4, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let got = judged(0.0, &curve, false);
        assert!(matches!(got, Edge::Clear), "{got:?}");
    }

    /// A line whose origin is 1e9 away is off by more than its point's own size tells.
    #[test]
    fn a_point_of_a_line_is_read_to_the_rounding_of_its_parts() {
        let (o, d) = (Point3::new(1e9 + 0.1, 0.0, 3.0), Vec3::new(-1.0, 0.0, 0.0));
        let line = Curve::Line(scx_curve::Line::new(o, d).unwrap());
        let (p, off) = read(&line, 1e9);
        assert!((p.x - 0.1).abs() <= 2.0 * off.max(1e-7), "{p:?} {off}");
        assert!((1e-8..1e-5).contains(&off), "{off}");
    }
}
