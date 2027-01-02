// Written for solidcorex. Apache-2.0.
//! The split of a vertex where four plane faces met and the moved ones leave no one point
//! (row `LO15`, the pin's extended offset rebuilding a pyramid's apex: `local_operation`'s
//! `a_pyramid_side_moved_past_its_apex_splits_it_on_the_planes_beside`, gen0091).
//!
//! Four faces `F0..F3` round the vertex in order, edge `e_i` between `F_i` and `F_{i+1}`,
//! all on planes once replaced (a kept net on a plane continues as it, [`super::continued`]).
//! The old edges span a cone at the vertex: each face's plane, its normal oriented as the
//! old face's, has the two edges off it on one side, its cone side (both far ends past the
//! tolerance from the old vertex along the normal, on the same side; else this is no such
//! vertex). Moved, the four planes meet in no
//! one point, and the cone they bound has an edge more: the vertex becomes two, joined by a
//! new straight edge on the planes of two opposite faces `F_k` and `F_{k+2}`. The edges of
//! `F_{k+1}` end at `A = F_k ∩ F_{k+1} ∩ F_{k+2}`, the vertex kept; those of `F_{k+3}` at
//! `B = F_{k+2} ∩ F_{k+3} ∩ F_k`, a new vertex. Of the two pairs `k`, the split is the
//! one whose `A` stands past the tolerance on the cone side of `F_{k+3}`'s new plane and
//! whose `B` on that of `F_{k+1}`'s: the corners of the new cone (whether the body is
//! inside it, a pyramid's apex, or outside, a pocket's floor). Neither or both, and the gap
//! goes on to the cap ([`super::cap`]) or its refusal.
//!
//! Every point is three planes' meet in closed form, held on each within the tolerance,
//! and the new edge is the line between them: nothing is sampled.
//!
//! A saddle (row PF3063): two opposite faces `F_{k+1}` and `F_{k+3}` lie on one plane, the
//! other two cross it (a box on a box overhanging it, shelled open at the upper box's side:
//! the lower box's top and the overhang's underside meet at the corner under the open face).
//! No edge has a cone side, but moved apart the two coplanar faces' planes are parallel and
//! have no line, so only the other pair can take the new edge: `A` on `F_{k+1}`'s new plane,
//! `B` on `F_{k+3}`'s, both on the line of `F_k` and `F_{k+2}`. Taken where exactly one pair
//! is so, before the cone test.
//!
//! A saddle with a curved face, or with planes kept as nets (row PF12993: a cylinder standing on a
//! box and hanging over its side, shelled inward) is the same corner. The two opposite faces are
//! told by their normals out of the solid at the old vertex, one line and opposite ways, and the
//! corners are where the edges' sections cross the third face, as below. Each corner stands
//! outside the other face, which the rule for curved faces below takes for no corner, so the
//! saddle is asked first. Where the two faces move towards each other (the same body
//! shelled outward) each corner stands inside the other face, and the rule below takes it.
//!
//! Curved faces (the pin's `curved_corner_split`, #24317; #21215's offset tube and flare
//! rounds): any of the four faces may be curved. `A` and `B` are then where the edges' new
//! sections cross the third face: `A` is edge `k`'s section on `F_{k+2}` (or edge `k + 1`'s
//! on `F_k`), `B` edge `k + 2`'s on `F_k` (or edge `k + 3`'s on `F_{k+2}`); of the hits held
//! on all three surfaces within the tolerance, a crossing before a tangential hit, then the
//! nearest the old vertex (`placed`; the pin's `triple_point` keeps the nearest of its
//! candidates, docs/12 `corner-split-keeps-a-tangential-hit`). The pin solves three
//! surfaces from a fitted section of the two costliest; the edges' sections are the same
//! curves, already made, and a plane meets a curved surface tangent to it (as a round's
//! offset meets the side it rolls on) in a root as wide as the square root of the zone,
//! which a three-surface solve cannot hold. Where `F_k` and `F_{k+2}` are both planes the
//! new edge is their exact line; where one is curved it is the piece of the two faces'
//! section (replace's own, over the corners' box) through both corners, run from `A` to
//! `B`.
//!
//! With a curved face, a corner is inside a face where it stands past the tolerance below
//! the face's outward normal at its foot, as the pin's `inside_surf` reads every face: an
//! edge off a round may leave on either side of its continued surface, so the edges' far
//! ends tell nothing. That test counts only on the face's own side of an edge at the vertex
//! across which the two faces are tangent (proved all along within `TANGENT_ANGLE`): a face
//! continued past its tangent edge is not the body there, its tangent neighbour is. The
//! face's side comes from its old normal and its old edge directions at the vertex, the
//! corner's from its foot on the edge's new curve; within the tolerance of that curve it is
//! not proved, and the pair is not taken. At #21215's split corners only one pair passes,
//! the pin's topology.
//!
//! **A corner of the air** (row PF9234). The two corners stand inside or outside the other two faces
//! together: the same faces bound the body's complement, and part there alike. A step's fillet with a
//! chamfer on its end, stopped square, and the step's floor raised: the fillet and the flat meet at
//! the corner with the air between them, and both new corners stand on the air's side. Told from the
//! plane faces there, as with four planes: one whose two edges off it both leave to its outer side
//! (one may run in it, a tangent edge), and none with both to its inner side. Where no plane face
//! tells, inside is read as the pin does.
//!
//! **One edge unlike the other three** (row PF11003): the sides are the pin's `side_of_other`'s, and
//! told by [`odd_corner`](super::odd_corner).
//!
//! **At the mitre** (row PF4402, SolidCraft's shell of a plate whose front runs tangent into
//! a round, with a lip ending on the tangent line). Where neither pair passes the cone test,
//! the pin's vertex still has a place: its mitre (`construction::mitres::vertices::
//! solve_vertex_mitre`) meets the faces' offset tangent planes at the old point, which
//! concur there, two of them one plane across the tangent edge. The edges whose faces meet
//! there end at that point; the round's edges end where their own sections end, and the
//! pin closes the two faces' loops between them with a segment each
//! (`step_gaps::close_loop_gap`), on one line: an edge between those two faces. So the pair
//! taken is the one whose `A` lies on all four new tangent planes at the old point's foot,
//! within the tolerance, where exactly one does; its `B` is the triple point as above, and
//! the new edge runs on `F_k` and `F_{k+2}` as above. The cone test is not asked: at a lip
//! standing on the face beside the round, the lip's end face bounds the body on neither side
//! of the corner, and the pin's own `curved_corner_split` declines there too. It is asked of a corner with
//! one edge unlike the others as well: a pair whose two places stand, but not on the sides that rule asks
//! for, may still be taken here.
//!
//! **On every face and off an edge** (#2996). Where two of the four faces are tangent, and the
//! other two are, the two corners stand near each other and near all four surfaces: a bar's top runs
//! into the round of a leaning end, and the chamfer along both runs from a flat into a ruled part.
//! Moved by 0.2, the two smooth edges miss each other by 0.008, and each corner is within the
//! tolerance of the face it is not on. The crossing that places the vertex is then on every face and
//! off an edge that ends there, which no curve could reach. Such a corner is split as one with no
//! place is ([`Work::came_apart`]). How high its two corners stand over a face tells nothing there, so
//! a plane face is asked for its tangent edges as a curved one is: the end may lean either way.
//! Only an edge along which the new faces still touch says so: two that were tangent and now cross
//! by a hair leave their old edge as far, and that is no such corner.
//!
//! A given edge whose curve misses its vertex's new place (row `PF2667`, a chord a Boolean's
//! lens collapse left within its stated accuracy of one face but not on it, moved by the
//! caller with the other): the vertex splits into that place and the curve's crossing with
//! the face it is off, joined by the two faces' own section ([`Work::given_split`]).

use scx_brep::op::Removed;
use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceSide, Fin, Origin, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_curve_gap, curve_surface_gap};

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_nurbs::{Approach, NurbsCurve};

use super::odd_corner::Odd;
use super::shared_corner::{self, CornerEdge};
use super::{NewCurve, Taken, Work, absent, nearest_piece};
use crate::error::{LocalDefect, LocalError};
use crate::feet::Feet;
use crate::motion::TANGENT_ANGLE;
use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_num::budget::{Budget, Stop};
use scx_ssi::analytic::IntersectionCurve;

/// A vertex split, planned.
pub(super) struct Split {
    /// The vertex; it is kept at `a`.
    pub(super) v: VertexId,
    pub(super) a: Point3,
    /// The new vertex's point.
    pub(super) b: Point3,
    /// The edges that now end at `b`: two, or three at a corner of coplanar faces.
    pub(super) far: Vec<EdgeId>,
    /// The two faces the new edge runs between, each with the use of its loop after which
    /// the new edge's use goes, and that use's sense.
    pub(super) ridge: [(FaceId, (EdgeId, Sense), Sense); 2],
    /// The new edge's curve, running from `a` to `b`, where a ridge face is curved: the
    /// two faces' section between the corners. `None`: the planes' line.
    pub(super) curve: Option<(Curve, Extent1d)>,
    /// What the new edge records where its section was taken by samples.
    pub(super) taken: Option<Taken>,
    /// A step under the resolution the new edge closes ([`super::cap`]).
    pub(super) step: Option<Narrow>,
    /// Beside a tangent edge, or on an arc of a closed section: a plane face at
    /// it is asked whether its loop crosses itself.
    pub(super) beside: bool,
    /// Of a ring's one vertex where two seams part, the ring's own edge ([`super::seams_part`]).
    pub(super) ring: Option<super::seams_part::Ring>,
}

/// What [`Work::ridge_curve`] found.
pub(super) struct Ridge {
    pub(super) curve: (Curve, Extent1d),
    pub(super) taken: Option<Taken>,
    /// An arc of a closed section ([`Work::loop_arc`]).
    looped: bool,
}

/// A step thinner than the resolution, left out: the new edge runs between its two faces, off them
/// by at most `dev`.
#[derive(Clone, Copy)]
pub(super) struct Narrow {
    pub(super) dev: Accuracy,
    pub(super) left: Removed,
}

impl Split {
    /// Its new edge runs on `r`.
    pub(super) fn runs_on(&mut self, r: Ridge) {
        (self.curve, self.taken) = (Some(r.curve), r.taken);
        self.beside |= r.looped;
    }

    /// Whether the pcurves of its ridge faces are fitted: the new edge is a traced curve, or
    /// stands off them within its record.
    pub(super) const fn fits(&self) -> bool {
        self.step.is_some() || matches!(self.curve, Some((Curve::Nurbs(_), _)))
    }
}

/// A face's new surface at the vertex: a plane in closed form, or curved.
enum Side {
    Flat(Flat),
    Curved(Surface),
}

/// A plane as a unit normal and its offset: `n · x = d`.
#[derive(Clone, Copy)]
struct Flat {
    n: Vec3,
    d: f64,
}

impl Flat {
    fn of(s: &Surface) -> Option<Self> {
        let Surface::Plane(p) = s else {
            return None;
        };
        let n = p.normal(Point2::new(0.0, 0.0)).as_vec();
        Some(Self {
            n,
            d: n.dot(p.frame().origin().to_vec()),
        })
    }

    /// How far `x` stands from the plane, along its normal.
    fn height(self, x: Point3) -> f64 {
        self.n.dot(x.to_vec()) - self.d
    }
}

/// Which side of a plane of unit normal `out` a curve is on as it leaves a point of the plane with the
/// derivatives `d1` and `d2`: 1 over it, -1 under it, 0 in it. Told at that point alone, so that it is one
/// answer wherever the curve ends or is split. Its direction tells it, and its bend only where the direction
/// is in the plane: within [`TANGENT_ANGLE`], or so near that a line would leave the plane by no more
/// than `tol` across a part of `size`. `None` where the two tell against each other and, by the
/// curve's quadratic at that point, it is back in the plane before it has risen by `tol`. That is a local
/// estimate: how high a general curve rises before it comes back, no two derivatives at one end bound.
fn side_left_to(out: Vec3, [d1, d2]: [Vec3; 2], size: f64, tol: f64) -> Option<i8> {
    let speed = d1.length();
    if speed.is_nan() || speed <= 0.0 {
        return None;
    }
    let sign = |x: f64| if x > 0.0 { 1 } else { -1 };
    let way = d1 * (1.0 / speed);
    let slope = out.dot(way);
    let bend = out.dot(d2 - way * d2.dot(way)) / (speed * speed);
    if slope.abs() <= TANGENT_ANGLE.max(tol / size) {
        let sag = 0.5 * bend * size * size;
        return Some(if sag.abs() > tol { sign(bend) } else { 0 });
    }
    // the most it rises before it turns back
    if slope * bend < 0.0 && slope * slope <= 2.0 * bend.abs() * tol {
        return None;
    }
    Some(sign(slope))
}

/// Where three planes meet, by Cramer's rule, held on each within `tol`; `None` where they
/// share a direction.
fn meet([p, q, r]: [Flat; 3], tol: f64) -> Option<Point3> {
    let det = p.n.dot(q.n.cross(r.n));
    let x = (q.n.cross(r.n) * p.d + r.n.cross(p.n) * q.d + p.n.cross(q.n) * r.d) * (1.0 / det);
    let x = Point3::new(x.x, x.y, x.z);
    let finite = x.x.is_finite() && x.y.is_finite() && x.z.is_finite();
    (finite && [p, q, r].iter().all(|f| f.height(x).abs() <= tol)).then_some(x)
}

impl Work<'_, '_> {
    /// The split of vertex `v` (module docs), or `None` where it is not one.
    pub(super) fn split(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Split>, LocalError> {
        self.split_of(v, curves, corners, false)
    }

    /// [`Self::split`], also for a corner on every face (`near`): how high its two corners stand over
    /// a face tells nothing there, so a plane face is asked for its tangent edges too.
    fn split_of(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
        near: bool,
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        // The edges with their two faces and far points.
        let mut round: Vec<(EdgeId, [FaceId; 2], Point3)> = Vec::new();
        for e in vx.edges() {
            // A net's pole whose faces all take planes goes with the net (PF2813).
            if matches!(e.geometry().shape, EdgeShape::Collapsed) && self.pole_flattens(e.id())? {
                continue;
            }
            let [a, b] = e.geometry().ends;
            let [f, g] = self.fins(e.id())?;
            if a == b || f == g {
                return Ok(None);
            }
            let far = body
                .vertex(if a == v { b } else { a })
                .ok_or_else(|| absent(e.id().into()))?
                .point();
            round.push((e.id(), [f, g], far));
        }
        let n = round.len();
        if n != 4 && n != 6 {
            return Ok(None);
        }
        // The faces in order round the vertex, `edges[i]` between `faces[i]` and the next.
        let Some(&(e0, [f0, f1], _)) = round.first() else {
            return Ok(None);
        };
        let (mut faces, mut edges) = (vec![f0, f1], vec![e0]);
        while edges.len() < n {
            let (Some(&last), Some(&at)) = (edges.last(), faces.last()) else {
                return Ok(None);
            };
            let mut next = round
                .iter()
                .filter(|(e, fs, _)| *e != last && fs.contains(&at));
            let (Some(&(e, [f, g], _)), None) = (next.next(), next.next()) else {
                return Ok(None);
            };
            edges.push(e);
            faces.push(if f == at { g } else { f });
        }
        if faces.pop() != Some(f0) || {
            let mut sorted = faces.clone();
            sorted.sort_unstable();
            sorted.dedup();
            sorted.len() != n
        } {
            return Ok(None);
        }
        if n == 6 {
            return self.coplanar_corner(v, old, &faces, &edges, &round);
        }
        // An end that leaves its corner to stop on the face behind it: no split of the corner
        // uncovers that face (row PF9536).
        for (&f, to) in &self.new {
            if let Some(face) = body.face(f)
                && faces.contains(&f)
                && crate::corner_stop::uncovers_the_next(
                    body,
                    face,
                    to,
                    |w| self.new.contains_key(&w),
                    self.tol,
                )
            {
                return Ok(None);
            }
        }
        let at = |i: usize| faces.get(i % 4).copied().ok_or_else(|| absent(v.into()));
        let edge = |i: usize| edges.get(i % 4).copied().ok_or_else(|| absent(v.into()));
        // Each face's new surface.
        let mut new: Vec<Side> = Vec::new();
        for i in 0..4 {
            let now = self.surface_of(at(i)?)?.clone();
            new.push(match Flat::of(&now) {
                Some(f) => Side::Flat(f),
                None => Side::Curved(now),
            });
        }
        let reach = round.iter().map(|r| r.2.distance(old)).fold(0.0, f64::max);
        if new.iter().all(|s| matches!(s, Side::Flat(_))) {
            // A saddle of two faces of one plane moved apart (PF3063).
            if let Some(split) = self.saddle(v, &new, reach, &at, &edge, &edges)? {
                return Ok(Some(split));
            }
            // One edge unlike the others: the sides its rule asks for (module docs).
            if let Some(Odd { signs, .. }) = self.odd(v, (old, reach), &at, &edge)? {
                return self.flat_corners(v, &new, &signs, &at, &edge, &edges);
            }
            // Each plane's cone side: the side both edges off it leave to.
            let mut side: Vec<f64> = Vec::new();
            for (i, s) in new.iter().enumerate() {
                let Side::Flat(f) = s else {
                    return Ok(None);
                };
                // The edges off face `i`: `i + 1` and `i + 2`.
                let mut sign = 0.0;
                for j in [i + 1, i + 2] {
                    let e = edge(j)?;
                    let Some(&(_, _, far)) = round.iter().find(|r| r.0 == e) else {
                        return Ok(None);
                    };
                    let h = f.n.dot(far - old);
                    if h.abs() <= self.tol || sign * h < 0.0 {
                        return Ok(None);
                    }
                    sign = h.signum();
                }
                side.push(sign);
            }
            return self.flat_corners(v, &new, &side, &at, &edge, &edges);
        }
        // A saddle of two faces of one plane moved apart, beside a curved face.
        if let Some((k, a, b)) =
            self.curved_saddle((old, reach), &new, curves, corners, &at, &edge)?
        {
            return self.run_on(v, (k, a, b), &new, curves, &at, &edge, &edges);
        }
        // With a curved face, inside is below every face's outward normal, as the pin's
        // `inside_surf` reads it: an edge off a round may leave on either side of its
        // continued surface, so the edges tell nothing. Where the plane faces tell which side of
        // them the corner is on, it is that side of every face, seen from the solid (module docs,
        // "A corner of the air").
        let mut side = [-1.0; 4];
        if let Some(air) = self.of_air(v, &at, &edge)? {
            for (i, s) in side.iter_mut().enumerate() {
                // a face may be stored with the solid on either side of its normal
                *s = if (self.solid_behind(at(i)?) == Some(false)) == air {
                    -1.0
                } else {
                    1.0
                };
            }
        }
        // One edge unlike the others (module docs): its sides in place of the corner's one.
        let odd = self.odd(v, (old, reach), &at, &edge)?;
        let side = odd.as_ref().map_or(side, |o| o.signs);
        let mut found: Option<(usize, Point3, Point3)> = None;
        let mut pairs: Vec<(usize, Point3, Point3)> = Vec::new();
        for k in 0..2 {
            // `A` on `F_k, F_{k+1}, F_{k+2}`: edge `k`'s section on `F_{k+2}`, or edge
            // `k + 1`'s on `F_k`; `B` on `F_{k+2}, F_{k+3}, F_k`: edge `k + 2`'s on `F_k`, or
            // edge `k + 3`'s on `F_{k+2}`.
            let a = self.triple(
                &[(edge(k)?, at(k + 2)?), (edge(k + 1)?, at(k)?)],
                [at(k)?, at(k + 1)?, at(k + 2)?],
                old,
                curves,
                corners,
            )?;
            let b = self.triple(
                &[(edge(k + 2)?, at(k)?), (edge(k + 3)?, at(k + 2)?)],
                [at(k + 2)?, at(k + 3)?, at(k)?],
                old,
                curves,
                corners,
            )?;
            let (a, b) = match &odd {
                Some(odd) => {
                    let mut stands = |i: usize, p| {
                        let faces = [at(i)?, at(i + 1)?, at(i + 2)?];
                        let ends = [(edge(i)?, odd.turn(i)), (edge(i + 1)?, odd.turn(i + 1))];
                        self.still_turns(v, faces, ends, p, curves, corners)
                    };
                    (stands(k, a)?, stands(k + 2, b)?)
                }
                None => (a, b),
            };
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            if a.distance(b) <= self.tol {
                continue;
            }
            pairs.push((k, a, b));
            let inside = |me: &mut Self, i: usize, x: Point3| -> Result<bool, LocalError> {
                let s = side.get(i % 4).copied().ok_or_else(|| absent(v.into()))?;
                let h = match new.get(i % 4) {
                    Some(Side::Flat(f)) => Some(f.height(x)),
                    Some(Side::Curved(c)) => me.height(c, x)?,
                    None => None,
                };
                if h.is_some_and(|h| s * h > me.tol) {
                    return Ok(true);
                }
                // A curved face continued past its own tangent edge is not the body there: a
                // corner past it is not reached by the face (module docs).
                let curved = matches!(new.get(i % 4), Some(Side::Curved(_)));
                if odd.is_none() && (curved || near) {
                    let (f, ends) = (at(i)?, [edge(i + 3)?, edge(i)?]);
                    for (e, other) in [(ends[0], ends[1]), (ends[1], ends[0])] {
                        if me.past_tangent(v, f, [e, other], x, curves)? == Some(true) {
                            return Ok(true);
                        }
                    }
                }
                Ok(false)
            };
            let (ia, ib) = (inside(self, k + 3, a)?, inside(self, k + 1, b)?);
            let holds = match (ia, ib) {
                (true, true) => true,
                (false, false) => false,
                _ if odd.is_some() => false,
                (false, true) => {
                    self.bevel_stop([at(k)?, at(k + 1)?, at(k + 2)?, at(k + 3)?], old, a, b)
                }
                (true, false) => {
                    self.bevel_stop([at(k + 2)?, at(k + 3)?, at(k)?, at(k + 1)?], old, b, a)
                }
            };
            if holds {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((k, a, b));
            }
        }
        let found = match found {
            Some(f) => Some(f),
            None => self.at_mitre(old, &new, &pairs)?,
        };
        let Some((k, a, b)) = found else {
            return Ok(None);
        };
        self.run_on(v, (k, a, b), &new, curves, &at, &edge, &edges)
    }

    /// The split at `v` with ridge pair `k` and corners `a`, `b`, a face there curved: the new edge is the
    /// ridge pair's section between the two, or their line where both are planes (module docs). `None`
    /// where there is no one such piece.
    #[allow(clippy::too_many_arguments)]
    fn run_on(
        &mut self,
        v: VertexId,
        (k, a, b): (usize, Point3, Point3),
        new: &[Side],
        curves: &BTreeMap<EdgeId, NewCurve>,
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
        edges: &[EdgeId],
    ) -> Result<Option<Split>, LocalError> {
        let Some(mut split) = self.planned(v, k, a, b, at, edge, edges)? else {
            return Ok(None);
        };
        if !matches!(
            (new.get(k), new.get(k + 2)),
            (Some(Side::Flat(_)), Some(Side::Flat(_)))
        ) {
            let Some(c) = self.ridge_curve(edge(k)?, [at(k)?, at(k + 2)?], [a, b])? else {
                return Ok(None);
            };
            split.runs_on(c);
        }
        // one of its edges runs along a tangent meet
        split.beside |= edges.iter().any(|e| {
            let picks = curves.get(e).and_then(NewCurve::picks);
            picks.is_some_and(|ps| ps.certified().iter().any(|p| p.contact == Contact::Tangent))
        });
        Ok(Some(split))
    }

    /// The split of the corner `v` of four faces placed at `p`, where `p` misses one of its edges along
    /// which the new faces touch (module docs, "On every face and off an edge"); `None` where it lies
    /// on each, or the split is none.
    pub(super) fn came_apart(
        &mut self,
        v: VertexId,
        p: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Split>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        // One more than the four asked for tells a corner of more.
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).take(5).collect();
        if edges.len() != 4 {
            return Ok(None);
        }
        let mut smooth: Vec<CornerEdge> = Vec::with_capacity(4);
        for e in edges {
            let picks = curves.get(&e).and_then(NewCurve::picks);
            for piece in picks.map_or(&[][..], super::kept::Picks::certified) {
                shared_corner::pay(self.budget, self.stop)?;
                if piece.contact == Contact::Tangent {
                    smooth.push(CornerEdge::Section(e));
                    break;
                }
            }
        }
        let at = (p, self.tol);
        let edges = (smooth.as_slice(), curves);
        if shared_corner::on_edges(edges, at, &mut self.feet, self.budget, self.stop)? {
            return Ok(None);
        }
        self.split_of(v, curves, corners, true)
    }

    /// Whether the corner `v` at `old` with a curved face is one of the air (module docs): on which side
    /// of the solid each plane face there has the two edges off it, as they leave the corner
    /// ([`side_left_to`]): where one ends says nothing of it. `None` where no plane face has
    /// both on one side, or two disagree.
    fn of_air(
        &self,
        v: VertexId,
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
    ) -> Result<Option<bool>, LocalError> {
        let size = (self.body.bounding_box()).map_or(0.0, |b| (b.max() - b.min()).length());
        let mut told = None;
        for i in 0..4 {
            let f = at(i)?;
            let was = self.body.face(f).and_then(|f| Flat::of(f.surface()));
            let (Some(was), Some(behind)) = (was, self.solid_behind(f)) else {
                continue;
            };
            let out = if behind { was.n } else { -was.n };
            // the edges off face `i`: `i + 1` and `i + 2`
            let mut sides = [None; 2];
            for (side, j) in sides.iter_mut().zip([i + 1, i + 2]) {
                let Some(leaves) = self.leaving(edge(j)?, v) else {
                    return Ok(None);
                };
                *side = side_left_to(out, leaves, size, self.tol);
            }
            // an edge that tells no side leaves the face no vote
            let air = match sides {
                [Some(a), Some(b)] if a.min(b) < 0 && a.max(b) <= 0 => false,
                [Some(a), Some(b)] if a.max(b) > 0 && a.min(b) >= 0 => true,
                _ => continue,
            };
            if told.is_some_and(|t| t != air) {
                return Ok(None);
            }
            told = Some(air);
        }
        Ok(told)
    }

    /// A bevel ending at an axial wall. The cylinder and the cone share
    /// a ring. Their fixed corner A on the wall remains where it was
    /// when the radial stop moves into the stock. Between A and the
    /// new stop at B the cone cuts the wall, outside the stop's
    /// continuation. The stop only bounds the stock on the narrow
    /// side of that cut. Its infinite plane must not discard A.
    pub(super) fn bevel_stop(&self, faces: [FaceId; 4], old: Point3, a: Point3, b: Point3) -> bool {
        let [left, barrel, right, tip] = faces;
        if !self.new.contains_key(&tip) || self.new.contains_key(&barrel) {
            return false;
        }
        // The wall may move with the stop, in the same edit. A is then
        // the wall's new corner on the barrel, not the old one.
        let kept = |f: FaceId| !self.new.contains_key(&f);
        if kept(left) && kept(right) && old.distance(a) > self.tol {
            return false;
        }
        let (Ok(Surface::Cylinder(c)), Ok(Surface::Plane(p))) =
            (self.surface_of(barrel), self.surface_of(tip))
        else {
            return false;
        };
        let Some(original) = self.body.face(tip).and_then(|f| Flat::of(f.surface())) else {
            return false;
        };
        let (Ok(x), Ok(y)) = (self.surface_of(left), self.surface_of(right)) else {
            return false;
        };
        let (side, blend) = if matches!(x, Surface::Plane(_)) {
            (left, right)
        } else {
            (right, left)
        };
        let Some(before) = self.body.face(side).and_then(|f| Flat::of(f.surface())) else {
            return false;
        };
        if !kept(blend) || self.new.keys().any(|&f| f != tip && f != side) {
            return false;
        }
        let ((Surface::Plane(wall), Surface::Cone(cone))
        | (Surface::Cone(cone), Surface::Plane(wall))) = (x, y)
        else {
            return false;
        };
        // The faces of a cavity bound the same shape from outside. Each
        // side is read from the solid, as a face may be stored either way.
        let (Some(solid), Some(l), Some(r), Some(t)) = (
            self.solid_behind(barrel),
            self.solid_behind(left),
            self.solid_behind(right),
            self.solid_behind(tip),
        ) else {
            return false;
        };
        let (flat, bevel) = if matches!(x, Surface::Plane(_)) {
            (l, r)
        } else {
            (r, l)
        };
        // On which side of the barrel and of the cone the stock lies.
        let round = (c.sense() == Sense::Forward) == solid;
        let bevel = (cone.sense() == Sense::Forward) == bevel;
        let sided = |n: Vec3, behind: bool| if behind == round { n } else { -n };
        let natural = p.normal(Point2::new(0., 0.)).as_vec();
        let tip_normal = sided(natural, t);
        let wall_normal = sided(wall.normal(Point2::new(0., 0.)).as_vec(), flat);
        let axis = c.frame().z().as_vec();
        let z = cone.frame().z().as_vec();
        let eps = 128. * f64::EPSILON;
        if bevel != round
            || tip_normal.dot(axis).abs() > eps
            || wall_normal.dot(axis).abs() > eps
            || axis.cross(z).length() > eps
            || natural.cross(original.n).length() > eps
            || natural.dot(original.n) <= 0.
            || wall_normal.cross(before.n).length() > eps
            || wall_normal.dot(tip_normal) >= -eps
            || (cone.frame().origin() - c.frame().origin())
                .cross(axis)
                .length()
                > self.tol
            || (a - b).dot(tip_normal) <= self.tol
        {
            return false;
        }
        let radial = |p: Point3| {
            let d = p - c.frame().origin();
            d - axis * d.dot(axis)
        };
        let (ra, rb) = (radial(a), radial(b));
        let r = c.radius().mm();
        if tip_normal.dot(radial(old)).abs() > self.tol || wall_normal.dot(ra) <= self.tol {
            return false;
        }
        // The projected ridge is a line on the wall. Its distance
        // from the axis must increase strictly from B to A.
        (ra.length() - r).abs() <= self.tol
            && rb.length() < r - self.tol
            && rb.dot(ra - rb) > self.tol * r
            && (a - b).dot(z) * cone.slope_along_z() > self.tol
    }

    /// Whether the solid lies behind face `f`, against its natural normal. `None` for a face
    /// with solid on both sides or on neither.
    pub(super) fn solid_behind(&self, f: FaceId) -> Option<bool> {
        let face = self.body.face(f)?;
        let solid = |side| face.shell(side).region().is_solid();
        let (front, back) = (solid(FaceSide::Front), solid(FaceSide::Back));
        (front != back).then_some(back)
    }

    /// The given split of vertex `v` placed at `a` (row `PF2667`): an edge given by the
    /// caller ([`super::replace_faces_given`]) whose curve misses `a`, the edge a Boolean's
    /// lens collapse left within its stated accuracy of one of its faces but not on it (a
    /// chord on a block's side plane, off the cylinder of a boss standing a hair over the
    /// side). Moved, the faces still meet at `a` (the other edges' new curves place it), but
    /// the given curve no longer runs through it: the side's and the cylinder's offsets meet
    /// in lines across the chord, so the chord's moved ends stand off them.
    ///
    /// Applies where exactly one edge at `v` is given, its curve misses `a` by more than the
    /// tolerance, and crosses the
    /// new surface of one of its two faces at a point `W` (the crossing nearest the old
    /// vertex) held on the other within the tolerance as well. The vertex becomes two: `a`,
    /// where the other edges end, and `W`, where the given edge now ends, joined by the piece
    /// of the given edge's two faces' section between them (replace's own section, held
    /// through both within the tolerance, [`Work::held_between`]). `W` is on the given curve,
    /// so the given edge keeps its caller's record: its curve runs within that bound (the
    /// edge's stated accuracy, its caller's certificate) of the face it is off, between its
    /// two `W`s as over its whole run. The new edge lies on both faces' sections, exact. The
    /// pin links the moved vertices to its moved chord by fitted edges.
    ///
    /// `None` where none applies, or where the section holds no one piece through both.
    pub(super) fn given_split(
        &mut self,
        v: VertexId,
        a: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let mut given = vx.edges().filter_map(|e| match curves.get(&e.id()) {
            Some(NewCurve::Given(c)) => Some((e, c)),
            _ => None,
        });
        let (Some((e, c)), None) = (given.next(), given.next()) else {
            return Ok(None);
        };
        let inv = self.feet.invert(c, a, None, self.budget, self.stop)?;
        if c.point(inv.foot().at).distance(a) <= self.tol {
            return Ok(None);
        }
        let [f, g] = self.fins(e.id())?;
        if f == g {
            return Ok(None);
        }
        // `W`: where the curve crosses the face it is off (the one it is carried on holds it
        // and gives no crossing that the section through `a` holds), nearest the old vertex.
        let mut found = None;
        'cuts: for (cut, other) in [(f, g), (g, f)] {
            let s = self.surface_of(cut)?.clone();
            if self.carries(c, &s, old, corners)? {
                continue;
            }
            let o = self.surface_of(other)?.clone();
            for p in self.hits(c, &s, old, corners)? {
                if a.distance(p) <= self.tol
                    || !self.height(&o, p)?.is_some_and(|h| h.abs() <= self.tol)
                {
                    continue;
                }
                if let Held::One(link, run, _) = self.held_between(e.id(), [f, g], [a, p])? {
                    found = Some((p, link, run));
                    break 'cuts;
                }
            }
        }
        let Some((w, link, run)) = found else {
            return Ok(None);
        };
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        let Some(mut split) = self.planned_on(v, [a, w], [f, g], vec![e.id()], &edges)? else {
            return Ok(None);
        };
        split.curve = Some((link, run));
        Ok(Some(split))
    }

    /// Whether the given curve `c` lies on surface `s` over the run [`Work::hits`] asks about
    /// ([`Work::run_about`]): [`carried_on`] at the zone (row `PF2752`).
    pub(crate) fn carries(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<bool, LocalError> {
        if c.as_line().is_some() {
            return Ok(false);
        }
        let Some(run) = self.run_about(c, old, corners)? else {
            return Ok(false);
        };
        carried_on(c, &run, s, self.res.zone().mm(), self.budget, self.stop)
    }

    /// Whether surface `s` holds the edge curve `c` over `over`, a line too, proved within the
    /// tolerance by the certified gap ([`curve_surface_gap`]); `false` where it is not proved.
    pub(crate) fn holds(
        &mut self,
        c: &Curve,
        over: Extent1d,
        s: &Surface,
    ) -> Result<bool, LocalError> {
        proved_on(c, &over, s, self.tol, self.budget, self.stop)
    }

    /// Whether curve `a` over `part` lies on curve `b` over `over`, proved within the tolerance
    /// by the certified gap ([`curve_curve_gap`]); `false` where it is not proved.
    pub(crate) fn lies_along(
        &mut self,
        a: &Curve,
        part: Extent1d,
        b: &Curve,
        over: Extent1d,
    ) -> Result<bool, LocalError> {
        let aim = Aim::near(self.tol);
        shown(
            curve_curve_gap(a, &part, b, &over, aim, self.budget, self.stop),
            self.tol,
        )
    }

    /// The new edge's curve where a ridge face is curved: the piece of the two faces'
    /// section (replace's own, [`Work::section`], over the corners' box) through both corners within the
    /// tolerance, run from `a` to `b` between them, and its record where a sampled trace made
    /// it; `None` where no piece holds both.
    pub(super) fn ridge_curve(
        &mut self,
        e: EdgeId,
        faces: [FaceId; 2],
        ends: [Point3; 2],
    ) -> Result<Option<Ridge>, LocalError> {
        let mut held = self.held_between(e, faces, ends)?;
        let looped = matches!(held, Held::None);
        if looped {
            held = self.loop_arc(e, faces, ends)?;
        }
        Ok(match held {
            Held::One(c, i, taken) => Some(Ridge {
                curve: (c, i),
                taken: taken.map(|t| *t),
                looped,
            }),
            Held::None | Held::Two => None,
        })
    }

    /// The arc between the corners of a closed section of the two faces ([`looped_piece`]).
    fn loop_arc(
        &mut self,
        e: EdgeId,
        [f, g]: [FaceId; 2],
        [a, b]: [Point3; 2],
    ) -> Result<Held, LocalError> {
        let (lo, hi) = around([a, b]);
        let NewCurve::Pieces(ps, _) = self.section(e, f, g, &box_corners((lo, hi)))? else {
            return Ok(Held::None);
        };
        looped_piece(
            &ps,
            self.sampled.as_ref().map_or(&[], |s| s.curves.as_slice()),
            [a, b],
            self.tol,
            &mut self.feet,
            self.budget,
            self.stop,
        )
    }

    /// The pieces of faces `f`'s and `g`'s section (replace's own, [`Work::section`], over
    /// the box of `a` and `b` grown by their distance) that run through both within the
    /// tolerance ([`held_piece`]); `e` names the section where it is not certified. Shared by
    /// the split's ridge and the cap's bridge ([`super::cap`]).
    pub(super) fn held_between(
        &mut self,
        e: EdgeId,
        [f, g]: [FaceId; 2],
        ends: [Point3; 2],
    ) -> Result<Held, LocalError> {
        let (sf, sg) = (self.surface_of(f)?.clone(), self.surface_of(g)?.clone());
        self.held_on(e, [&sf, &sg], ends)
    }

    /// [`held_between`](Self::held_between), of two surfaces.
    pub(super) fn held_on(
        &mut self,
        e: EdgeId,
        [f, g]: [&Surface; 2],
        [a, b]: [Point3; 2],
    ) -> Result<Held, LocalError> {
        // Over the corners' box grown by their distance, not the work's: the piece wanted runs
        // between them, and the faces' whole section may be far longer.
        let near = box_corners(around([a, b]));
        let NewCurve::Pieces(ps, _) = self.section_of(e, f, g, &near)? else {
            return Ok(Held::None);
        };
        held_piece(
            &ps,
            self.sampled.as_ref().map_or(&[], |s| s.curves.as_slice()),
            [a, b],
            self.tol,
            &mut self.feet,
            self.budget,
            self.stop,
        )
    }

    /// The split of four plane faces (module docs): every point three planes' meet.
    fn flat_corners(
        &self,
        v: VertexId,
        new: &[Side],
        side: &[f64],
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
        edges: &[EdgeId],
    ) -> Result<Option<Split>, LocalError> {
        let plane = |i: usize| match new.get(i % 4) {
            Some(Side::Flat(f)) => Ok(*f),
            _ => Err(absent(v.into())),
        };
        let inside = |i: usize, x: Point3| -> Result<bool, LocalError> {
            let s = side.get(i % 4).copied().ok_or_else(|| absent(v.into()))?;
            Ok(s * plane(i)?.height(x) > self.tol)
        };
        let mut found: Option<(usize, Point3, Point3)> = None;
        for k in 0..2 {
            let a = meet([plane(k)?, plane(k + 1)?, plane(k + 2)?], self.tol);
            let b = meet([plane(k + 2)?, plane(k + 3)?, plane(k)?], self.tol);
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            if inside(k + 3, a)? && inside(k + 1, b)? {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((k, a, b));
            }
        }
        let Some((k, a, b)) = found else {
            return Ok(None);
        };
        self.planned(v, k, a, b, at, edge, edges)
    }

    /// The split of a saddle (module docs; `reach` the farthest edge end from `v`): of the four
    /// faces round `v`, two opposite ones `F_{k+1}` and `F_{k+3}` lie on one plane faced
    /// opposite ways, their new planes parallel and moved apart (each corner outside the
    /// other's), and the other two cross that plane. `F_{k+1}`'s and `F_{k+3}`'s new planes
    /// have no line, so the new edge runs on the other pair, `F_k` and `F_{k+2}`, between `A`
    /// on `F_{k+1}`'s new plane and `B` on `F_{k+3}`'s. `None` where no pair, or both, is so.
    fn saddle(
        &self,
        v: VertexId,
        new: &[Side],
        reach: f64,
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
        edges: &[EdgeId],
    ) -> Result<Option<Split>, LocalError> {
        let gone = || absent(v.into());
        let old = |i: usize| -> Result<Option<Flat>, LocalError> {
            let f = at(i)?;
            Ok(Flat::of(
                self.body.face(f).ok_or_else(|| absent(f.into()))?.surface(),
            ))
        };
        let now = |i: usize| match new.get(i % 4) {
            Some(Side::Flat(f)) => Ok(*f),
            _ => Err(gone()),
        };
        // Parallel over the edges' reach from the vertex: apart there by no more than the
        // tolerance.
        let parallel = |p: Flat, q: Flat| p.n.cross(q.n).length() * reach <= self.tol;
        let mut found: Option<(usize, Point3, Point3)> = None;
        for k in 0..2 {
            let (Some(w1), Some(w3), Some(w0), Some(w2)) =
                (old(k + 1)?, old(k + 3)?, old(k)?, old(k + 2)?)
            else {
                return Ok(None);
            };
            // One plane before (both hold the vertex), faced opposite ways (outward normals,
            // as the curved case reads them); the other two cross it.
            if !parallel(w1, w3) || w1.n.dot(w3.n) >= 0.0 || parallel(w0, w1) || parallel(w2, w1) {
                continue;
            }
            // Parallel after, and apart.
            let (n1, n3) = (now(k + 1)?, now(k + 3)?);
            if !parallel(n1, n3) {
                continue;
            }
            let a = meet([now(k)?, n1, now(k + 2)?], self.tol);
            let b = meet([now(k + 2)?, n3, now(k)?], self.tol);
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            // Apart, not through each other: each corner past the tolerance outside the other
            // face's new plane. Moved towards each other the faces' material overlaps there,
            // which is no split of `v`.
            if a.distance(b) <= self.tol || n3.height(a) <= self.tol || n1.height(b) <= self.tol {
                continue;
            }
            if found.is_some() {
                return Ok(None);
            }
            found = Some((k, a, b));
        }
        let Some((k, a, b)) = found else {
            return Ok(None);
        };
        self.planned(v, k, a, b, at, edge, edges)
    }

    /// [`saddle`](Self::saddle) where a face of the corner is curved, or a plane kept as a net: the ridge
    /// pair `k` and the two corners. The faces `F_{k+1}` and `F_{k+3}` have one tangent plane at the old
    /// corner, over the edges' `reach`, and face opposite ways, out of the solid; the other two cross it.
    /// Moved, each corner stands outside the other's face. The corners are the edges' sections' own
    /// crossings ([`triple`](Self::triple)). `None` where no pair, or both, is so.
    #[allow(clippy::too_many_arguments)]
    fn curved_saddle(
        &mut self,
        (old, reach): (Point3, f64),
        new: &[Side],
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
    ) -> Result<Option<(usize, Point3, Point3)>, LocalError> {
        let mut out = [Vec3::ZERO; 4];
        for (i, n) in out.iter_mut().enumerate() {
            let Some(w) = self.outward(at(i)?, old)? else {
                return Ok(None);
            };
            *n = w;
        }
        let turned = |i: usize| out.get(i % 4).copied().unwrap_or(Vec3::ZERO);
        let mut found = None;
        for k in 0..2 {
            let (w1, w3) = (turned(k + 1), turned(k + 3));
            let crosses = |w: Vec3| w.cross(w1).length() > TANGENT_ANGLE;
            if w1.dot(w3) >= 0.0
                || w1.cross(w3).length() * reach > self.tol
                || !crosses(turned(k))
                || !crosses(turned(k + 2))
            {
                continue;
            }
            let a = self.triple(
                &[(edge(k)?, at(k + 2)?), (edge(k + 1)?, at(k)?)],
                [at(k)?, at(k + 1)?, at(k + 2)?],
                old,
                curves,
                corners,
            )?;
            let b = self.triple(
                &[(edge(k + 2)?, at(k)?), (edge(k + 3)?, at(k + 2)?)],
                [at(k + 2)?, at(k + 3)?, at(k)?],
                old,
                curves,
                corners,
            )?;
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            if a.distance(b) <= self.tol
                || !self.outside(at(k + 3)?, new.get((k + 3) % 4), a)?
                || !self.outside(at(k + 1)?, new.get((k + 1) % 4), b)?
            {
                continue;
            }
            if found.replace((k, a, b)).is_some() {
                return Ok(None);
            }
        }
        Ok(found)
    }

    /// Whether `x` stands more than the tolerance out of the solid from face `f`, moved to `new`.
    fn outside(&mut self, f: FaceId, new: Option<&Side>, x: Point3) -> Result<bool, LocalError> {
        let h = match new {
            Some(Side::Flat(s)) => Some(s.height(x)),
            Some(Side::Curved(s)) => self.height(s, x)?,
            None => None,
        };
        let behind = self.solid_behind(f);
        Ok(matches!((h, behind), (Some(h), Some(b)) if (if b { h } else { -h }) > self.tol))
    }

    /// The unit normal of face `f` as given, out of the solid, at the foot of `x`.
    pub(super) fn outward(&mut self, f: FaceId, x: Point3) -> Result<Option<Vec3>, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let Some(behind) = self.solid_behind(f) else {
            return Ok(None);
        };
        let s = face.surface().clone();
        let (uv, _) = self.foot(&s, x)?;
        let n = s
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec);
        Ok(n.map(|n| if behind { n } else { -n }))
    }

    /// The point where three faces' new surfaces meet, from the two edges' sections given
    /// with the face each crosses (`(e, f)`: edge `e`'s section hit on `f`'s surface): of the
    /// hits held on all three surfaces within the tolerance, the one [`placed`] ranks first;
    /// `None` where neither is. Both are read, neither is a fallback for the other. An edge
    /// between two kept faces is read on its own curve. The pin's further step, a fitted
    /// section of the two costliest surfaces cut by the third, is not taken: a plane meets a
    /// round's offset tangent to it in a root as wide as the square root of the zone (module
    /// docs).
    pub(super) fn triple(
        &mut self,
        tries: &[(EdgeId, FaceId)],
        three: [FaceId; 3],
        old: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        let mut held: Vec<(Point3, bool)> = Vec::with_capacity(2);
        let mut undecided = None;
        'hits: for &(e, f) in tries {
            let Some(c) = self.new_curve(e, old, curves)? else {
                continue;
            };
            let s = self.surface_of(f)?.clone();
            // Hits as near as each other (a line along a round's rail plane, offset: one on
            // each side of the rail) are told apart by the way the edge runs.
            let far = self.far_end(e, old)?;
            let hit = match self.hit_toward(&c, &s, old, far, corners) {
                Err(e) if leaves_open(&e) => {
                    undecided.get_or_insert(e);
                    continue;
                }
                hit => hit?,
            };
            let Some(p) = hit else {
                continue;
            };
            for g in three {
                let s = self.surface_of(g)?.clone();
                if self.foot(&s, p)?.1 > self.tol {
                    continue 'hits;
                }
            }
            held.push((p, self.touches(&c, &s, p)?));
        }
        match undecided {
            Some(e) if held.iter().all(|&(_, touch)| touch) => Err(e),
            _ => Ok(placed(&held, old)),
        }
    }

    /// The old point of edge `e`'s end farther from `old`, one of its ends; `None` for a closed
    /// edge.
    pub(super) fn far_end(&self, e: EdgeId, old: Point3) -> Result<Option<Point3>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let [a, b] = edge.geometry().ends;
        if a == b {
            return Ok(None);
        }
        let ends = [a, b].map(|v| self.body.vertex(v).map(scx_brep::Vertex::point));
        Ok(ends
            .into_iter()
            .flatten()
            .max_by(|p, q| p.distance(old).total_cmp(&q.distance(old))))
    }

    /// Whether curve `c` meets surface `s` tangentially at its hit `p` ([`touches`] at the
    /// hit's feet on both).
    fn touches(&mut self, c: &Curve, s: &Surface, p: Point3) -> Result<bool, LocalError> {
        let t = self.foot_on(c, p)?.foot().at;
        let (uv, _) = self.foot(s, p)?;
        Ok(touches(c, t, s, uv, self.tol))
    }

    /// Edge `e`'s new curve near `near`: its section's piece nearest there, or its own curve
    /// where both its faces are kept; `None` where it has none (coincident faces, no piece).
    fn new_curve(
        &mut self,
        e: EdgeId,
        near: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Curve>, LocalError> {
        Ok(match curves.get(&e) {
            Some(NewCurve::Seam(c) | NewCurve::Carried(c, _) | NewCurve::Given(c)) => {
                Some(c.clone())
            }
            Some(c @ (NewCurve::Pieces(..) | NewCurve::Kept(_))) => c
                .picks()
                .map(|ps| {
                    ps.try_pick(e, |ps| {
                        nearest_piece(ps, near, &mut self.feet, self.budget, self.stop)
                    })
                })
                .transpose()?
                .flatten()
                .map(|pc| pc.curve.clone()),
            Some(NewCurve::Coincident) => None,
            // An edge between two kept faces keeps its curve.
            None => match &self
                .body
                .edge(e)
                .ok_or_else(|| absent(e.into()))?
                .geometry()
                .shape
            {
                EdgeShape::Curve { curve, .. } => Some(curve.clone()),
                EdgeShape::Collapsed => None,
            },
        })
    }

    /// Whether `x` lies past face `f`'s edge `e` at `v` where the two faces across `e` are
    /// tangent (module docs): `Some(true)` on the neighbour's side of `e`'s new curve,
    /// `Some(false)` on `f`'s own side or where `e` is proved not tangent, `None` where that
    /// is not proved (the tangency, `f`'s side between its edges `e` and `other` at the old
    /// vertex, or `x`'s side, within the tolerance of the new curve).
    pub(super) fn past_tangent(
        &mut self,
        v: VertexId,
        f: FaceId,
        [e, other]: [EdgeId; 2],
        x: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<bool>, LocalError> {
        match tangent_all_along(self.body, e, TANGENT_ANGLE, self.budget, self.stop) {
            Ok(Tangency::Tangent { .. }) => {}
            Ok(Tangency::NotTangent { .. }) => return Ok(Some(false)),
            // Undecided, or its budget spent: the tangency is not proved, a typed answer.
            Ok(_) | Err(BodyqError::Exhausted { .. }) => return Ok(None),
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        }
        let body = self.body;
        // The edges' directions off the old vertex, and the old face's normal there.
        let leaving = |e: EdgeId| -> Option<Vec3> {
            let g = body.edge(e)?.geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return None;
            };
            if g.ends[0] == v {
                curve
                    .tangent_dir(interval.min(), Approach::Above)
                    .map(scx_num::math::UnitVec3::as_vec)
            } else {
                curve
                    .tangent_dir(interval.max(), Approach::Below)
                    .map(|d| -d.as_vec())
            }
        };
        let (Some(t_old), Some(d_old)) = (leaving(e), leaving(other)) else {
            return Ok(None);
        };
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let at_v = |g: &EdgeGeom| match &g.shape {
            EdgeShape::Curve { interval, .. } if g.ends[0] == v => Some(interval.min()),
            EdgeShape::Curve { interval, .. } => Some(interval.max()),
            EdgeShape::Collapsed => None,
        };
        let Some(n_old) = body
            .edge(e)
            .and_then(|x| at_v(x.geometry()))
            .and_then(|t| face.uv_on_edge(e, t))
            .and_then(|uv| face.surface().normal(uv, [Approach::Above; 2]))
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        // `f`'s side of `e` at the old vertex: where its other edge leaves to.
        let own = n_old.cross(t_old).dot(d_old);
        if own.abs() <= TANGENT_ANGLE {
            return Ok(None);
        }
        // `x`'s side of `e`'s new curve, across it on `f`'s new surface, with the curve and
        // the normal turned as the old ones.
        let Some(c) = self.new_curve(e, x, curves)? else {
            return Ok(None);
        };
        let inv = self.feet.invert(&c, x, None, self.budget, self.stop)?;
        let foot = inv.foot();
        let q = foot.point;
        let s_new = self.surface_of(f)?.clone();
        let (uv, _) = self.foot(&s_new, q)?;
        let (Some(t), Some(n)) = (
            c.tangent_dir(foot.at, Approach::Above)
                .map(scx_num::math::UnitVec3::as_vec),
            s_new
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec),
        ) else {
            return Ok(None);
        };
        let t = if t.dot(t_old) < 0.0 { -t } else { t };
        let n = if n.dot(n_old) < 0.0 { -n } else { n };
        let across = n.cross(t).dot(x - q);
        if across.abs() <= self.tol {
            return Ok(None);
        }
        Ok(Some(across * own < 0.0))
    }

    /// The pair of a curved corner whose cone test took neither (module docs, "At the
    /// mitre"): the one whose `A` is where the four faces' new tangent planes at the old
    /// point meet, the pin's mitre vertex. `None` where those planes do not concur there for
    /// exactly one pair.
    fn at_mitre(
        &mut self,
        old: Point3,
        new: &[Side],
        pairs: &[(usize, Point3, Point3)],
    ) -> Result<Option<(usize, Point3, Point3)>, LocalError> {
        if pairs.is_empty() {
            return Ok(None);
        }
        // Each face's new tangent plane at the old point's foot.
        let mut planes: Vec<Flat> = Vec::new();
        for side in new {
            match side {
                Side::Flat(f) => planes.push(*f),
                Side::Curved(c) => {
                    let (uv, _) = self.foot(c, old)?;
                    let Some(n) = c.normal(uv, [Approach::Above; 2]) else {
                        return Ok(None);
                    };
                    let n = n.as_vec();
                    planes.push(Flat {
                        n,
                        d: n.dot(c.point(uv).to_vec()),
                    });
                }
            }
        }
        let mut hit = pairs
            .iter()
            .filter(|(_, a, _)| planes.iter().all(|f| f.height(*a).abs() <= self.tol));
        Ok(match (hit.next(), hit.next()) {
            (Some(&p), None) => Some(p),
            _ => None,
        })
    }

    /// How far `x` stands from curved surface `s` along its normal at `x`'s foot; `None`
    /// where it has no normal there.
    fn height(&mut self, s: &Surface, x: Point3) -> Result<Option<f64>, LocalError> {
        let (uv, _) = self.foot(s, x)?;
        Ok(s.normal(uv, [Approach::Above; 2])
            .map(|n| n.as_vec().dot(x - s.point(uv))))
    }

    /// The split of a corner of three planes, each of two faces that touch there only (a
    /// boss under a plate whose back face stands in the boss's back plane, #26124): six
    /// plane faces round `v`, each opposite pair (`F_i`, `F_{i+3}`) of one plane, one side
    /// of a pair moved. The pin closes the moved face's neighbour's loop with a gap segment
    /// along the coplanar face's edge and splits that edge at its end
    /// (`step_gaps::close_loop_gaps`, `split_edges_at_step_corners`); here the vertex is
    /// split as four planes split it, the new edge on an unmoved pair `F_k`, `F_{k+3}`
    /// between `A = F_k ∩ F_{k+1} ∩ F_{k+2}` (the vertex kept, with edges `k..k+2`) and
    /// `B = F_{k+3} ∩ F_{k+4} ∩ F_{k+5}` (a new vertex, with edges `k+3..k+5`). Of the two
    /// unmoved pairs, the one whose edges between kept faces reach their new corner along
    /// their own runs: an edge of two kept faces keeps its line, so its corner must stand on
    /// it, between its ends (the pin's gap end on the edge between its vertices). Every
    /// point is three planes' meet; `None` where not exactly one pair holds.
    fn coplanar_corner(
        &self,
        v: VertexId,
        old: Point3,
        faces: &[FaceId],
        edges: &[EdgeId],
        round: &[(EdgeId, [FaceId; 2], Point3)],
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let tol = self.tol;
        let mut was: Vec<Flat> = Vec::new();
        let mut now: Vec<Flat> = Vec::new();
        let mut moved: Vec<bool> = Vec::new();
        for &f in faces {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let (Some(w), Some(n)) = (Flat::of(face.surface()), Flat::of(self.surface_of(f)?))
            else {
                return Ok(None);
            };
            was.push(w);
            now.push(n);
            moved.push(self.new.contains_key(&f) && face.surface() != self.surface_of(f)?);
        }
        let far_of = |e: EdgeId| round.iter().find(|r| r.0 == e).map(|r| r.2);
        let gone = || absent(v.into());
        let face = |i: usize| faces.get(i % 6).copied().ok_or_else(gone);
        let edge = |i: usize| edges.get(i % 6).copied().ok_or_else(gone);
        let flat = |of: &[Flat], i: usize| of.get(i % 6).copied().ok_or_else(gone);
        let is_moved = |i: usize| moved.get(i % 6).copied().ok_or_else(gone);
        // Each opposite pair of one plane, faced one way: the far ends of each face's edges
        // at `v` (edges `i - 1` and `i`) on its partner's old plane.
        for i in 0..6 {
            let (p, q) = (flat(&was, i)?, flat(&was, i + 3)?);
            if p.n.dot(q.n) <= 0.0 {
                return Ok(None);
            }
            for e in [edge(i + 5)?, edge(i)?] {
                let Some(far) = far_of(e) else {
                    return Ok(None);
                };
                if q.height(far).abs() > tol {
                    return Ok(None);
                }
            }
        }
        if !moved.iter().any(|&m| m) {
            return Ok(None);
        }
        // Whether edge `e`, of two kept faces, reaches `x` along its own line between its
        // ends; any other edge is met at its corner by its new section.
        let reaches = |e: EdgeId, x: Point3| -> Result<bool, LocalError> {
            let [f, g] = self.fins(e)?;
            if self.new.contains_key(&f) || self.new.contains_key(&g) || x.distance(old) <= tol {
                return Ok(true);
            }
            let Some(far) = far_of(e) else {
                return Ok(false);
            };
            let ge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, .. } = &ge.geometry().shape else {
                return Ok(false);
            };
            if curve.as_line().is_none() {
                return Ok(false);
            }
            let d = far - old;
            let len = d.length();
            let t = (x - old).dot(d) / (len * len);
            let off = ((x - old) - d * t).length();
            Ok(off <= tol && t * len > tol && (1.0 - t) * len > tol)
        };
        let mut found: Option<(usize, Point3, Point3)> = None;
        for k in 0..3 {
            if is_moved(k)? || is_moved(k + 3)? {
                continue;
            }
            let a = meet(
                [flat(&now, k)?, flat(&now, k + 1)?, flat(&now, k + 2)?],
                tol,
            );
            let b = meet(
                [flat(&now, k + 3)?, flat(&now, k + 4)?, flat(&now, k + 5)?],
                tol,
            );
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            if a.distance(b) <= tol {
                continue;
            }
            let mut holds = true;
            for j in 0..3 {
                holds &= reaches(edge(k + j)?, a)? && reaches(edge(k + 3 + j)?, b)?;
            }
            if holds {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((k, a, b));
            }
        }
        let Some((k, a, b)) = found else {
            return Ok(None);
        };
        let far = (3..6).map(|j| edge(k + j)).collect::<Result<_, _>>()?;
        self.planned_on(v, [a, b], [face(k)?, face(k + 3)?], far, edges)
    }

    /// The split at `v` with ridge pair `k` and corners `a`, `b` (module docs).
    #[allow(clippy::too_many_arguments)]
    fn planned(
        &self,
        v: VertexId,
        k: usize,
        a: Point3,
        b: Point3,
        at: &dyn Fn(usize) -> Result<FaceId, LocalError>,
        edge: &dyn Fn(usize) -> Result<EdgeId, LocalError>,
        edges: &[EdgeId],
    ) -> Result<Option<Split>, LocalError> {
        // `F_{k+1}`'s edges end at `a`, `F_{k+3}`'s at `b`.
        let far = vec![edge(k + 2)?, edge(k + 3)?];
        self.planned_on(v, [a, b], [at(k)?, at(k + 2)?], far, edges)
    }

    /// The split at `v` with corners `a`, `b`, the new edge between faces `ridge` and the
    /// edges `far` ending at `b`; `None` where a ridge face passes `v` other than once.
    pub(super) fn planned_on(
        &self,
        v: VertexId,
        [a, b]: [Point3; 2],
        ridge_faces: [FaceId; 2],
        far: Vec<EdgeId>,
        edges: &[EdgeId],
    ) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let mut ridge = Vec::new();
        for f in ridge_faces {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let mut passage = None;
            for lp in &face.record().loops {
                for u in &lp.uses {
                    let g = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                    if g.geometry().end(u.sense) == v && edges.contains(&u.edge) {
                        // The new edge runs from `a` to `b`: from the end of a use that now
                        // ends at `a`, forward.
                        let sense = if far.contains(&u.edge) {
                            Sense::Reversed
                        } else {
                            Sense::Forward
                        };
                        if passage.replace((u.edge, u.sense, sense)).is_some() {
                            return Ok(None);
                        }
                    }
                }
            }
            let Some((e, s, sense)) = passage else {
                return Ok(None);
            };
            ridge.push((f, (e, s), sense));
        }
        let [r0, r1]: [_; 2] = ridge.try_into().map_err(|_| absent(v.into()))?;
        Ok(Some(Split {
            v,
            a,
            b,
            far,
            ridge: [r0, r1],
            curve: None,
            taken: None,
            step: None,
            beside: false,
            ring: None,
        }))
    }
}

/// Builds `split` into `draft`: the new vertex, the far edges' ends at it, and the new edge
/// in its two faces' loops. The pcurves are the caller's.
///
/// # Errors
///
/// A [`LocalDefect`] when the draft lacks what the plan read, or its tables are full.
/// What [`held_piece`] found among a section's pieces.
#[derive(Debug)]
pub(super) enum Held {
    /// No open piece holds both corners.
    None,
    /// The one piece holding both, run from the first corner to the second over the interval.
    /// The run, and the piece's record where a sampled trace made it.
    One(Curve, Extent1d, Option<Box<Taken>>),
    /// Two pieces or more hold both: the new edge is ambiguous.
    Two,
}

/// How many cells each arc of a loop is read in ([`Work::loop_arc`]).
const LOOP_CELLS: u32 = 64;

/// The box of two corners grown by their distance, as its two ends.
fn around([a, b]: [Point3; 2]) -> (Point3, Point3) {
    let r = a.distance(b);
    (
        Point3::new(a.x.min(b.x) - r, a.y.min(b.y) - r, a.z.min(b.z) - r),
        Point3::new(a.x.max(b.x) + r, a.y.max(b.y) + r, a.z.max(b.z) + r),
    )
}

fn box_corners((lo, hi): (Point3, Point3)) -> [Point3; 8] {
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// The one piece of a section `ps` through both corners `[a, b]` (the pin's
/// `step_gaps::held_section`, #21215): an open piece (a closed one, its ends within `tol`
/// of each other, has two ways between the corners) whose feet of both corners on its span
/// lie within `tol` of them at distinct parameters, run from `a` to `b`. Two such pieces
/// leave the edge ambiguous, as the pin refuses its bridge there. The pin also asks its
/// B-spline piece's control polygon to lie within `tol` of the holding plane; a piece here is
/// the two faces' own section, on both surfaces by its construction.
fn held_piece(
    ps: &[IntersectionCurve],
    taken: &[(Arc<NurbsCurve<3>>, Taken)],
    [a, b]: [Point3; 2],
    tol: f64,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Held, LocalError> {
    let mut found: Option<(Curve, Extent1d, Option<Taken>)> = None;
    for pc in ps {
        let c = &pc.curve;
        if c.point(pc.span.min()).distance(c.point(pc.span.max())) <= tol {
            continue;
        }
        let ia = feet.invert(c, a, Some(&pc.span), budget, stop)?;
        let ib = feet.invert(c, b, Some(&pc.span), budget, stop)?;
        let (fa, fb) = (
            c.foot_within(&pc.span, a, ia),
            c.foot_within(&pc.span, b, ib),
        );
        if fa.distance > tol || fb.distance > tol {
            continue;
        }
        let piece = if fa.at <= fb.at {
            Extent1d::new(fa.at, fb.at).map(|i| (c.clone(), i))
        } else {
            Extent1d::new(-fa.at, -fb.at).map(|i| (c.reversed(), i))
        };
        let Some(piece) = piece.filter(|(_, i)| i.length() > 0.0) else {
            continue;
        };
        if found.is_some() {
            return Ok(Held::Two);
        }
        found = Some((piece.0, piece.1, record_of(c, taken)));
    }
    Ok(found.map_or(Held::None, |(c, i, t)| Held::One(c, i, t.map(Box::new))))
}

/// The record of the section's piece `c` where a sampled trace made it, by the curve itself.
fn record_of(c: &Curve, taken: &[(Arc<NurbsCurve<3>>, Taken)]) -> Option<Taken> {
    match c {
        Curve::Nurbs(n) => taken.iter().find(|(t, _)| Arc::ptr_eq(t, n)).map(|t| t.1),
        _ => None,
    }
}

/// The arc from `a` to `b` of the one closed piece of the section `ps` through both: the one that
/// lies in the corners' box grown by their distance, where the other leaves it (a round rising out
/// of a log, its section with the log the whole loop round it, row `PF9478`). [`Held::Two`] where
/// two closed pieces hold the corners, whichever comes first and whatever their arcs do, or the
/// other arc is not shown to leave the box; [`Held::None`] where the arc is not shown to stay in
/// it, as where it runs through the loop's own start.
fn looped_piece(
    ps: &[IntersectionCurve],
    taken: &[(Arc<NurbsCurve<3>>, Taken)],
    [a, b]: [Point3; 2],
    tol: f64,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Held, LocalError> {
    let mut through: Option<(&IntersectionCurve, [f64; 2])> = None;
    for pc in ps {
        let (c, span) = (&pc.curve, &pc.span);
        if c.point(span.min()).distance(c.point(span.max())) > tol {
            continue;
        }
        let ia = feet.invert(c, a, Some(span), budget, stop)?;
        let ib = feet.invert(c, b, Some(span), budget, stop)?;
        let (fa, fb) = (c.foot_within(span, a, ia), c.foot_within(span, b, ib));
        if fa.distance > tol || fb.distance > tol {
            continue;
        }
        if through.replace((pc, [fa.at, fb.at])).is_some() {
            return Ok(Held::Two);
        }
    }
    let Some((pc, [ta, tb])) = through else {
        return Ok(Held::None);
    };
    let (c, span) = (&pc.curve, &pc.span);
    let (lo, hi) = around([a, b]);
    let (from, to) = (ta.min(tb), ta.max(tb));
    let stays = |from: f64, to: f64| {
        cells(from, to).is_some_and(|ts| {
            ts.iter().zip(ts.iter().skip(1)).all(|(&s, &t)| {
                let q = c.enclose_over(s, t);
                let within = |v: Ivl, lo: f64, hi: f64| v.lo >= lo && v.hi <= hi;
                within(q.x, lo.x, hi.x) && within(q.y, lo.y, hi.y) && within(q.z, lo.z, hi.z)
            })
        })
    };
    // one point proved outside is enough
    let leaves = |from: f64, to: f64| {
        cells(from, to).is_some_and(|ts| {
            ts.iter().any(|&t| {
                let q = c.point_over(Ivl::from(t));
                let past = |v: Ivl, lo: f64, hi: f64| v.hi < lo || v.lo > hi;
                past(q.x, lo.x, hi.x) || past(q.y, lo.y, hi.y) || past(q.z, lo.z, hi.z)
            })
        })
    };
    if !stays(from, to) {
        return Ok(Held::None);
    }
    if !(leaves(span.min(), from) || leaves(to, span.max())) {
        return Ok(Held::Two);
    }
    let piece = if ta <= tb {
        Extent1d::new(from, to).map(|i| (c.clone(), i))
    } else {
        Extent1d::new(-to, -from).map(|i| (c.reversed(), i))
    };
    Ok(piece.map_or(Held::None, |(run, i)| {
        Held::One(run, i, record_of(c, taken).map(Box::new))
    }))
}

/// The bounds of [`LOOP_CELLS`] cells that cover `[from, to]` whole: each cell ends on the number
/// the next begins on, the first and the last bound are `from` and `to`. `None` where they do not
/// rise from each to the next.
fn cells(from: f64, to: f64) -> Option<Vec<f64>> {
    let step = (to - from) / f64::from(LOOP_CELLS);
    let mut ts: Vec<f64> = (0..LOOP_CELLS)
        .map(|i| from + f64::from(i) * step)
        .collect();
    ts.push(to);
    (ts.iter().zip(ts.iter().skip(1)))
        .all(|(s, t)| s < t)
        .then_some(ts)
}

pub(super) fn build(draft: &mut Draft, split: &Split) -> Result<(), LocalError> {
    let v = split.v;
    let lineage = |_| absent(v.into());
    let w = draft.add_vertex(VertexRecord::new(split.b))?;
    draft.derive(w, Origin::Vertex(v)).map_err(lineage)?;
    for &e in &split.far {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == v {
                *end = w;
            }
        }
    }
    // the ring's other arc is the same section, with its record
    let mut same = None;
    if let Some(ring) = &split.ring {
        let geom = (draft.edge_mut(ring.edge)).ok_or_else(|| absent(ring.edge.into()))?;
        let end = geom.ends.get_mut(ring.end);
        *end.ok_or_else(|| absent(ring.edge.into()))? = w;
        same.clone_from(&geom.accuracy);
    }
    let (curve, interval) = if let Some(c) = &split.curve {
        c.clone()
    } else {
        let line = Line::new(split.a, split.b - split.a).map_err(LocalDefect::Curve)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(v.into()))?;
        (Curve::Line(line), unit)
    };
    let mut geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [v, w]);
    geom.accuracy = match split.step {
        Some(step) => Some(super::cap::record(step.dev)),
        None => same.or_else(|| split.taken.map(Taken::record)),
    };
    let e = draft.add_edge(geom)?;
    draft.derive(e, Origin::Vertex(v)).map_err(lineage)?;
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    for &(f, after, sense) in &split.ridge {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        let mut placed = false;
        for lp in &mut rec.loops {
            if let Some(i) = lp.uses.iter().position(|u| (u.edge, u.sense) == after) {
                lp.uses
                    .insert(i + 1, EdgeUse::new(e, sense, placeholder.clone()));
                placed = true;
                break;
            }
        }
        if !placed {
            return Err(absent(after.0.into()));
        }
        draft
            .adjacency_mut(e)
            .ok_or_else(|| absent(e.into()))?
            .fins
            .push(Fin::new(f, sense));
    }
    Ok(())
}

/// Where a curved corner stands, from the hits held on all three surfaces (each with whether
/// it is a tangential hit, [`touches`]), by one rule over every corner: a crossing before a
/// tangential hit, then the nearer `old` (the first of equals). The pin's `triple_point`
/// keeps the nearest of its candidates; a tangential hit's root runs far past the tolerance
/// along its curve, every point of it held on all three surfaces, so its nearest point is no
/// better placed than any other and may stand past the tolerance from the corner a crossing
/// pins down (#21215 shelled 2, faces 4, 5 and 15: the tangential hit 3.2e-5 from the
/// corner, the crossing on it to rounding; docs/12 `corner-split-keeps-a-tangential-hit`).
/// Where every held hit is tangential the nearest stands: each is held on all three surfaces
/// within the tolerance, and no crossing places the corner better.
fn placed(held: &[(Point3, bool)], old: Point3) -> Option<Point3> {
    held.iter()
        .min_by(|(p, tp), (q, tq)| tp.cmp(tq).then(p.distance(old).total_cmp(&q.distance(old))))
        .map(|&(p, _)| p)
}

/// Whether `e` says that a curve's crossings with a surface were not decided, which another curve
/// through the same point may answer.
const fn leaves_open(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Defect(LocalDefect::Surface(
            scx_surface::SurfaceError::NurbsIntersection
                | scx_surface::SurfaceError::Undecided { .. }
        ))
    )
}

/// Whether curve `c` meets surface `s` tangentially at its hit (`c` at `t`, its foot on `s`
/// at `uv`), proved: over the curve's run within `tol` of the hit (in length, from its speed
/// there) and the surface's uv box within `tol` of the foot, the enclosed tangent `c'` and
/// normal `N = S_u x S_v` keep `|c' . N| <= sin(MARGIN_ANGLE) |c'| |N|`. The curve then stays
/// within the pin's tangent angle of the surface, its distance from it changes by at most
/// `sin(MARGIN_ANGLE)` of the length run, and the hit's root (the curve's points within `tol`
/// of the surface) runs at least `1 / sin(MARGIN_ANGLE)` (about 29) times `tol` each way: its
/// place is not held to `tol`. Outward interval arithmetic throughout, never samples; `false`
/// where anything is not enclosed.
fn touches(c: &Curve, t: f64, s: &Surface, uv: Point2, tol: f64) -> bool {
    let speed = c.jet::<1>(t, Approach::Above).d[0].length();
    if !(speed.is_finite() && speed > 0.0) {
        return false;
    }
    let dt = tol / speed;
    let d = c.enclose_derivs_over::<1>(Ivl::new(t - dt, t + dt)).d[0];
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return false;
    };
    let (lu, lv) = (su.length(), sv.length());
    if !(lu > 0.0 && lv > 0.0) {
        return false;
    }
    let (du, dv) = (tol / lu, tol / lv);
    let Some(n) = Extent2d::from_corners(
        Point2::new(uv.x - du, uv.y - dv),
        Point2::new(uv.x + du, uv.y + dv),
    )
    .and_then(|bx| s.normal_over(bx)) else {
        return false;
    };
    let along = d.dot(n).mag();
    let lengths = d.dot(d).sqrt().mig() * n.dot(n).sqrt().mig();
    along.is_finite() && lengths > 0.0 && along <= fmath::sin(scx_surface::MARGIN_ANGLE) * lengths
}

/// Whether curve `c`, not a line, lies on surface `s` within `zone` over `run`, proved by the
/// certified gap ([`curve_surface_gap`], row `PF2752`): the face a given curve is carried on,
/// which gives no crossing, as [`intersect_curve`](scx_surface::intersect_curve) answers such
/// a curve by an overlap. On a NURBS surface the intersector reads it by the pin's coincidence
/// check, sampled, and leaves it undecided ([`SurfaceError::Undecided`](scx_surface::SurfaceError));
/// the gap decides it. A line is `false` here: it keeps the intersector's own answer (the pin's
/// line intersector answers it before any coincidence check). So is a curve the gap does not
/// prove on (refuted, straddling the zone, or a surface the gap has no arm for): it goes to the
/// intersector as any curve off the face does. The route is chosen by the proof, up front; it
/// is not a retry.
///
/// # Errors
///
/// [`LocalError::Stopped`] when stopped; the budget running out.
fn carried_on(
    c: &Curve,
    run: &Extent1d,
    s: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    if c.as_line().is_some() {
        return Ok(false);
    }
    proved_on(c, run, s, zone, budget, stop)
}

/// Whether curve `c` lies on surface `s` within `zone` over `run`, proved by the certified gap;
/// `false` where the gap does not prove it.
fn proved_on(
    c: &Curve,
    run: &Extent1d,
    s: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    shown(
        curve_surface_gap(c, run, s, Aim::near(zone), budget, stop),
        zone,
    )
}

/// Whether the gap found is proved within `zone`; a spent budget or a stop as itself.
fn shown(gap: Result<Bracket, GapError>, zone: f64) -> Result<bool, LocalError> {
    match gap {
        Ok(gap) => Ok(gap.exceeds(zone) == Some(false)),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(scx_curve::CurveError::Exhausted(x).into()),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(LocalError::Stopped),
        Err(_) => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Circle;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::Plane;

    const TOL: f64 = 2e-5;

    /// How the curve `c` leaves its point at `t`, towards greater parameters or, `back`, to smaller ones, as
    /// [`Work::leaving`] reads it.
    fn leaves(c: &Curve, t: f64, back: bool) -> [Vec3; 2] {
        let [d1, d2] = c.jet::<2>(t, Approach::Above).d;
        [if back { -d1 } else { d1 }, d2]
    }

    /// The circle of `radius` that leaves the origin at the parameter 0 with the slope `s` over the plane z = 0,
    /// and bends down; `turned`, the same circle run the other way.
    fn dome(radius: f64, s: f64, turned: bool) -> Curve {
        let c = (1.0 - s * s).sqrt();
        let from = Vec3::new(-s, 0.0, c);
        let way = Vec3::new(c, 0.0, s);
        let frame = Frame::new(
            Point3::new(s * radius, 0.0, -c * radius),
            if turned {
                way.cross(from)
            } else {
                from.cross(way)
            },
            from,
        )
        .unwrap();
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap();
        Curve::Circle(circle)
    }

    /// The side an edge leaves to is one answer wherever it ends, however it is split and whichever way it is
    /// stored. t2's arc rises by 1.25e-7 before it turns down: it tells no side, trimmed at 0.1, where it ends
    /// under the plane by more than the tolerance, or at 0.01. One that rises by more than the tolerance is
    /// over the plane, wherever it goes after; one that leaves along the plane is on the side it bends to.
    #[test]
    fn an_edge_is_on_the_side_it_leaves_to_wherever_it_ends() {
        use core::f64::consts::{FRAC_PI_2, PI};

        const TOL: f64 = 1e-5;
        let up = Vec3::new(0.0, 0.0, 1.0);
        for (radius, slope, ends, want) in [
            (1.0, 0.0005, [0.1, 0.01], None),
            (1.0, 0.01, [0.1, 0.01], Some(1)),
            (10.0, 1.0, [1.5 * PI, FRAC_PI_2], Some(1)),
            (10.0, 0.0, [0.1, 0.01], Some(-1)),
            (10.0, -0.0005, [0.1, 0.01], Some(-1)),
        ] {
            let [whole, turned] = [false, true].map(|t| dome(radius, slope, t));
            assert!(whole.point(0.0).to_vec().length() < 1e-12);
            if want.is_none() {
                assert!(whole.point(ends[0]).z < -TOL);
            }
            for out in [up, -up] {
                let want = want.map(|w: i8| if out.z > 0.0 { w } else { -w });
                for end in ends {
                    // the piece as trimmed there, and the same stored from its far end
                    assert!(whole.point(end).distance(turned.point(-end)) < 1e-12);
                    let there = side_left_to(out, leaves(&whole, 0.0, false), 30.0, TOL);
                    assert_eq!(there, want, "{radius} {slope} to {end}");
                    let back = side_left_to(out, leaves(&turned, 0.0, true), 30.0, TOL);
                    assert_eq!(back, want, "{radius} {slope} back from {end}");
                }
            }
        }
        // a line in the plane is on neither side
        let line = [Vec3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)];
        assert_eq!(side_left_to(up, line, 30.0, TOL), Some(0));
    }

    /// The plane z = 98, its uv the point's x and y.
    fn top() -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 98.0), Vec3::Z, Vec3::X).unwrap(),
        ))
    }

    fn on_top(c: &Curve, t: f64) -> bool {
        let p = c.point(t);
        touches(c, t, &top(), Point2::new(p.x, p.y), TOL)
    }

    /// #21215 shelled 2's corner (faces 4, 5 and 15): a section that rises to the face's
    /// plane tangent to it, a circle of radius 2 touching z = 98, hit 3.2e-5 along it from
    /// the touch, is a tangential hit: its root runs far past the tolerance. A section that
    /// crosses the plane square to it (the corner's other section, e17's), or at 45 degrees,
    /// is not; one at one degree, inside the pin's tangent angle of two, is.
    #[test]
    fn a_section_rising_to_a_plane_tangent_to_it_touches_and_one_crossing_it_does_not() {
        let circle = Curve::Circle(
            Circle::new(
                Frame::new(Point3::new(0.0, 0.0, 96.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let half = core::f64::consts::FRAC_PI_2;
        let t0 = if circle.point(half).z > 97.0 {
            half
        } else {
            -half
        };
        assert!((circle.point(t0).z - 98.0).abs() < 1e-12);
        let t = t0 + 1.6e-5;
        assert!((circle.point(t).distance(circle.point(t0)) - 3.2e-5).abs() < 1e-9);
        assert!(on_top(&circle, t), "the tangential hit");
        let line = |d: Vec3| Curve::Line(Line::new(Point3::new(0.0, 0.0, 98.0), d).unwrap());
        assert!(!on_top(&line(Vec3::Z), 0.0), "the square crossing");
        assert!(!on_top(&line(Vec3::new(1.0, 0.0, 1.0)), 0.0), "45 degrees");
        let deg = core::f64::consts::PI / 180.0;
        let shallow = Vec3::new(fmath::cos(deg), 0.0, fmath::sin(deg));
        assert!(on_top(&line(shallow), 0.0), "one degree");
    }

    /// The one rule [`placed`] ranks a curved corner's held hits by, on #21215 shelled 2's
    /// corner (faces 4, 5 and 15): the tangential hit 3.2e-5 from the old vertex (edge 16's
    /// section) gives way to the crossing farther off (edge 17's), whichever is read first; of
    /// two crossings, or of two tangential hits with no crossing, the nearer stands, the
    /// first of equals; nothing held places nothing.
    #[test]
    fn a_crossing_places_a_curved_corner_before_a_nearer_tangential_hit() {
        let old = Point3::new(0.0, 0.0, 98.0);
        let touch = Point3::new(3.2e-5, 0.0, 98.0);
        let cross = Point3::new(0.0, 4e-5, 98.0);
        let far = Point3::new(0.0, 0.0, 98.0 + 9e-5);
        assert_eq!(placed(&[(touch, true), (cross, false)], old), Some(cross));
        assert_eq!(placed(&[(cross, false), (touch, true)], old), Some(cross));
        assert_eq!(placed(&[(far, false), (cross, false)], old), Some(cross));
        assert_eq!(placed(&[(far, true), (touch, true)], old), Some(touch));
        let twin = Point3::new(-3.2e-5, 0.0, 98.0);
        assert_eq!(placed(&[(touch, true), (twin, true)], old), Some(touch));
        assert_eq!(placed(&[(twin, true), (touch, true)], old), Some(twin));
        assert_eq!(placed(&[], old), None);
    }

    /// A circle of radius 2 about the z axis in z = 98, over `[lo, hi]`, as a section piece.
    fn arc(lo: f64, hi: f64) -> IntersectionCurve {
        let c = Curve::Circle(
            Circle::new(
                Frame::new(Point3::new(0.0, 0.0, 98.0), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        IntersectionCurve::new(c, Extent1d::new(lo, hi).unwrap(), Contact::Transversal)
    }

    fn held(ps: &[IntersectionCurve], ends: [Point3; 2]) -> Held {
        held_piece(
            ps,
            &[],
            ends,
            TOL,
            &mut Feet::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The pin's `held_section` (#21215): the one open piece through both corners, run from
    /// the first to the second, either way round its parameter.
    #[test]
    fn a_section_piece_through_both_corners_is_the_ridge_run_from_the_first() {
        let half = core::f64::consts::FRAC_PI_2;
        let a = Point3::new(2.0, 0.0, 98.0);
        let b = Point3::new(0.0, 2.0, 98.0);
        for (ends, from, to) in [([a, b], a, b), ([b, a], b, a)] {
            let Held::One(c, i, _) = held(&[arc(-half, 2.0 * half)], ends) else {
                panic!("one piece");
            };
            assert!(c.point(i.min()).distance(from) < 1e-9);
            assert!(c.point(i.max()).distance(to) < 1e-9);
            assert!((i.length() - half).abs() < 1e-9);
        }
    }

    /// A closed piece has two ways between the corners and is passed over; two pieces through
    /// both leave the ridge ambiguous; a piece off a corner holds nothing (the pin's
    /// `held_section`, which refuses the bridge for all three).
    #[test]
    fn a_closed_piece_a_second_piece_or_one_off_a_corner_is_no_ridge() {
        let half = core::f64::consts::FRAC_PI_2;
        let a = Point3::new(2.0, 0.0, 98.0);
        let b = Point3::new(0.0, 2.0, 98.0);
        assert!(matches!(held(&[arc(0.0, 4.0 * half)], [a, b]), Held::None));
        assert!(matches!(
            held(
                &[arc(-half, 2.0 * half), arc(-0.5 * half, 2.0 * half)],
                [a, b]
            ),
            Held::Two
        ));
        assert!(matches!(
            held(&[arc(0.0, 4.0 * half), arc(-half, 2.0 * half)], [a, b]),
            Held::One(..)
        ));
        let off = Point3::new(0.0, 2.0, 98.0 + 10.0 * TOL);
        assert!(matches!(
            held(&[arc(-half, 2.0 * half)], [a, off]),
            Held::None
        ));
    }

    fn looped(ps: &[IntersectionCurve], ends: [Point3; 2]) -> Held {
        looped_piece(
            ps,
            &[],
            ends,
            TOL,
            &mut Feet::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// A closed piece holds the corners by the arc that stays beside them, run from the first to the
    /// second. A second closed piece through both leaves the ridge ambiguous, also where its own arc
    /// is none (its start lies between the corners), whichever of the two comes first.
    #[test]
    fn a_closed_piece_is_the_ridge_by_its_near_arc_and_two_are_none_in_either_order() {
        let whole = 2.0 * core::f64::consts::PI;
        let at = |t: f64| Point3::new(2.0 * fmath::cos(t), 2.0 * fmath::sin(t), 98.0);
        let (a, b) = (at(1.0), at(1.5));
        let (good, between) = (arc(0.0, whole), arc(1.25, 1.25 + whole));
        for (ends, from, to) in [([a, b], a, b), ([b, a], b, a)] {
            let Held::One(c, i, _) = looped(core::slice::from_ref(&good), ends) else {
                panic!("one arc");
            };
            assert!(c.point(i.min()).distance(from) < 1e-9);
            assert!(c.point(i.max()).distance(to) < 1e-9);
            assert!((i.length() - 0.5).abs() < 1e-9);
            assert!(matches!(
                looped(core::slice::from_ref(&between), ends),
                Held::None
            ));
            for two in [
                [good.clone(), between.clone()],
                [between.clone(), good.clone()],
            ] {
                assert!(matches!(looped(&two, ends), Held::Two));
            }
        }
        // both ways round stay in the box of two corners half a turn apart
        assert!(matches!(
            looped(&[good], [at(1.0), at(1.0 + whole / 2.0)]),
            Held::Two
        ));
        // an open piece is no loop
        assert!(matches!(looped(&[arc(0.0, 3.0)], [a, b]), Held::None));
    }

    /// The cells cover their interval whole: from 0.1 to 0.9 the fifteenth would end at 0.3 and the
    /// next begin past it, were each end reckoned by itself.
    #[test]
    fn the_cells_of_an_arc_leave_no_gap() {
        let ts = cells(0.1, 0.9).unwrap();
        assert_eq!(ts.len(), 65);
        assert_eq!((ts[0], ts[64]), (0.1, 0.9));
        assert!(ts.windows(2).all(|w| w[0] < w[1]));
        let step = (0.9 - 0.1) / 64.0;
        assert!((0..64).any(|i| ts[i] + step < ts[i + 1]), "no gap to close");
        // no room for as many cells, and no interval
        assert!(cells(1.0, 1.0 + 8.0 * f64::EPSILON).is_none());
        assert!(cells(1.0, 1.0).is_none() && cells(0.0, f64::NAN).is_none());
    }

    /// The zone the `PF2752` tests decide at (the scx default resolution's order).
    const ZONE: f64 = 1e-5;

    fn decided(c: &Curve, run: [f64; 2], s: &Surface) -> bool {
        let run = Extent1d::new(run[0], run[1]).unwrap();
        carried_on(c, &run, s, ZONE, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The whole domain of `s`, its open direction `-h..h`.
    fn whole(s: &Surface, h: f64) -> Extent2d {
        let side = |d: scx_num::domain::ParamDomain| match d {
            scx_num::domain::ParamDomain::Periodic { period, base, .. } => (base, base + period),
            scx_num::domain::ParamDomain::Bounded(e) => (e.min(), e.max()),
            _ => (-h, h),
        };
        let d = s.domain();
        let (u, v) = (side(d.u), side(d.v));
        Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
    }

    /// What the intersector answers `c` over `run` on `s` (over all of `s`).
    fn met(
        c: &Curve,
        run: [f64; 2],
        s: &Surface,
    ) -> Result<Vec<scx_surface::CurveSurfaceHit>, scx_surface::SurfaceError> {
        let res = scx_num::units::Resolution::new(Length::from_mm(ZONE)).unwrap();
        scx_surface::intersect_curve(
            c,
            &Extent1d::new(run[0], run[1]).unwrap(),
            s,
            &whole(s, 10.0),
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// Row PF2752: an arc of a circle round a cylinder of radius 3 at height 1.5, on the
    /// cylinder itself and on its exact rational NURBS form, is proved on both by the gap. On
    /// the NURBS form the intersector's search reads it by the pin's coincidence check and
    /// leaves it undecided, the refusal `given_split` met; on the cylinder it answers the
    /// overlap. The same arc of radius 3 + 10 zones is proved off both.
    #[test]
    fn an_arc_round_a_cylinder_is_proved_on_it_and_one_beside_it_off() {
        let axis = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let cyl = Surface::from(
            scx_surface::Cylinder::new(axis, Length::from_mm(3.0), Sense::Forward).unwrap(),
        );
        let net = Surface::from(cyl.to_nurbs(&whole(&cyl, 10.0)).unwrap());
        let arc = |r: f64| {
            Curve::Circle(
                Circle::new(
                    Frame::new(Point3::new(0.0, 0.0, 1.5), Vec3::Z, Vec3::X).unwrap(),
                    Length::from_mm(r),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let run = [0.3, 2.1];
        assert!(decided(&arc(3.0), run, &cyl), "on the cylinder");
        assert!(decided(&arc(3.0), run, &net), "on its NURBS form");
        assert!(
            !decided(&arc(3.0 + 10.0 * ZONE), run, &cyl),
            "beside the cylinder"
        );
        assert!(
            !decided(&arc(3.0 + 10.0 * ZONE), run, &net),
            "beside its NURBS form"
        );
        assert!(
            matches!(
                met(&arc(3.0), run, &net),
                Err(scx_surface::SurfaceError::Undecided { .. })
            ),
            "the search leaves it undecided"
        );
        let on_cyl = met(&arc(3.0), run, &cyl).unwrap();
        assert!(
            on_cyl
                .iter()
                .all(|h| matches!(h, scx_surface::CurveSurfaceHit::Overlap { .. })),
            "{on_cyl:?}"
        );
    }

    /// Row PF2752: the parabola `(s, s, s^2)`, a quadratic Bezier spline, lies on the saddle
    /// `z = u v` over the unit square (its diagonal `u = v`): proved on by the gap, where the
    /// intersector's search leaves it undecided. Raised by 10 zones it is proved off; a line
    /// on the saddle (its ruling `u = 1`) is left to the intersector, which answers it.
    #[test]
    fn a_spline_on_a_nurbs_face_is_proved_on_it_and_one_beside_it_off() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
        ];
        let saddle = Surface::from(
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap(),
        );
        let spline = |lift: f64| {
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                    vec![[0.0, 0.0, lift], [0.5, 0.5, lift], [1.0, 1.0, 1.0 + lift]],
                    None,
                )
                .unwrap(),
            ))
        };
        let run = [0.0, 1.0];
        for s in [0.0, 0.25, 0.5, 1.0] {
            let p = spline(0.0).point(s);
            assert!((p.z - p.x * p.y).abs() < 1e-15, "{p:?}");
        }
        assert!(decided(&spline(0.0), run, &saddle), "on the saddle");
        assert!(!decided(&spline(10.0 * ZONE), run, &saddle), "above it");
        assert!(
            matches!(
                met(&spline(0.0), run, &saddle),
                Err(scx_surface::SurfaceError::Undecided { .. })
            ),
            "the search leaves it undecided"
        );
        let ruling = Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Y).unwrap());
        assert!(
            !decided(&ruling, run, &saddle),
            "a line is the intersector's"
        );
    }
}
