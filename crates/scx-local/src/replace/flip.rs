// Written for solidcorex. Apache-2.0.
//! An edge whose new ends meet or cross (the pin's #1126,
//! `offset_executive::step_gaps::edge_flip`, the closed edge `close_loop_gap` squeezes and the
//! split `split_corner_vertices` makes of each end).
//!
//! The prism of a trapezoid whose slanted sides converge on a line past its short wall: the
//! wall drafted about its top leans out below, and its foot runs toward where the sides meet.
//! The wall's foot edge (between the wall and the bottom) ends where the wall, the bottom and
//! each side meet. Those two points close up as the foot reaches the sides' meeting line, and
//! past it they cross.
//!
//! - **Closed** (the ends within the tolerance): the edge is squeezed out, its two vertices
//!   one, as the pin squeezes an edge whose vertices met (`squeeze_closed_edge`, for a straight
//!   edge, `squeezes_to_its_vertex`).
//!   A fixed hyperbolic ridge can also shrink back to a bevel stop on a round wall.
//! - **Crossed** (by more than the tolerance): the edge flips. Its faces, `wall` and `across`,
//!   part, and the two faces at its ends (`sides`, one more at each end, which joins exactly
//!   three edges) meet instead, along their planes' line from where it meets the wall's plane
//!   (`p`) to where it meets the other's (`q`). The end vertices become `p` (with the wall's
//!   edges) and `q` (with the other face's). Between four planes or at a round stop, no end shared by two
//!   flips, as in the pin; anything else leaves the gap refused as before.
//!
//! At a wall cutting a ring fillet opposite a conical bevel the two ridges are
//! curved. Only a run proved monotone on its own axis can close. Past the
//! stop, the same two triple intersections as for a split give the other
//! ridge, with its own section and an independent monotonicity check.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Meeting, Near, OutwardPlane, planes_meeting};
use scx_brep::{Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, UseGeom, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, Torus};

use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

/// An edge whose new ends cross, flipped (module docs).
pub(super) struct Flip {
    /// The edge; it goes.
    pub(super) edge: EdgeId,
    /// Its end vertices, the first becoming `p`, the second `q`.
    pub(super) ends: [VertexId; 2],
    /// At each end, the edge on `wall` and the edge on `across`.
    pub(super) wall_edges: [EdgeId; 2],
    pub(super) across_edges: [EdgeId; 2],
    /// The face at each end that the new edge runs between.
    pub(super) sides: [FaceId; 2],
    /// Where the sides' line meets the wall's plane and the other face's.
    pub(super) p: Point3,
    pub(super) q: Point3,
    /// The new intersection, only for a curved flip.
    section: Option<Box<super::split::Ridge>>,
}

/// What the new ends of the changed edges reshape.
#[derive(Default)]
pub(super) struct Reshape {
    /// Edges squeezed out, in order: the edge, the vertex kept and the vertex merged into it,
    /// each as the squeezes before it left them (the same vertex twice where they already
    /// merged its ends).
    pub(super) squeezed: Vec<(EdgeId, VertexId, VertexId)>,
    pub(super) flips: Vec<Flip>,
}

impl Reshape {
    /// The edges that go.
    pub(super) fn gone(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.squeezed
            .iter()
            .map(|s| s.0)
            .chain(self.flips.iter().map(|f| f.edge))
    }

    /// Both old ends name the planes that now meet the curved edge.
    pub(super) fn curved_ends(&self) -> impl Iterator<Item = VertexId> + '_ {
        self.flips
            .iter()
            .filter(|f| f.section.is_some())
            .flat_map(|f| f.ends)
    }

    pub(super) fn fitted(&self, face: FaceId) -> bool {
        self.flips.iter().any(|f| {
            f.sides.contains(&face)
                && f.section
                    .as_ref()
                    .is_some_and(|s| matches!(s.curve.0, Curve::Nurbs(_)))
        })
    }

    /// The ends edge `e` has after the reshape, its old ones `ends`.
    pub(super) fn ends(&self, e: EdgeId, ends: [VertexId; 2]) -> [VertexId; 2] {
        let mut out = ends;
        for &(_, keep, gone) in &self.squeezed {
            for v in &mut out {
                if *v == gone {
                    *v = keep;
                }
            }
        }
        for f in &self.flips {
            // The wall's edge at the second end now ends at the first (`p`); the other face's
            // edge at the first end, at the second (`q`).
            for (edge, from, to) in [
                (f.wall_edges[1], f.ends[1], f.ends[0]),
                (f.across_edges[0], f.ends[0], f.ends[1]),
            ] {
                if e == edge {
                    for v in &mut out {
                        if *v == from {
                            *v = to;
                        }
                    }
                }
            }
        }
        out
    }
}

/// A plane surface's point and normal.
pub(super) fn plane(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), *p.frame().z())),
        _ => None,
    }
}

/// The third face at an ordinary corner of an edge, and the two
/// rails in the order of the incident faces.
fn corner(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    [w, a]: [FaceId; 2],
) -> Result<Option<(FaceId, EdgeId, EdgeId)>, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let others: Vec<EdgeId> = vx
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    let mut unique = others.clone();
    unique.sort_unstable();
    unique.dedup();
    if unique.len() != 2 || others.len() != 2 {
        return Ok(None);
    }
    let mut side = None;
    let (mut on_w, mut on_a) = (None, None);
    for &x in &unique {
        let fins: Vec<FaceId> = body
            .edge(x)
            .ok_or_else(|| absent(x.into()))?
            .fins()
            .map(|f| f.face)
            .collect();
        let [f, g] = fins[..] else {
            return Ok(None);
        };
        let (here, other) = if f == w || f == a { (f, g) } else { (g, f) };
        if other == w || other == a || (here != w && here != a) {
            return Ok(None);
        }
        if side.is_some_and(|s| s != other) {
            return Ok(None);
        }
        side = Some(other);
        if here == w {
            on_w = Some(x);
        } else {
            on_a = Some(x);
        }
    }
    let (Some(s), Some(x), Some(y)) = (side, on_w, on_a) else {
        return Ok(None);
    };
    Ok(Some((s, x, y)))
}

/// The entire run advances in one direction, including between knots, by more than `zone`.
/// A fold, a complete turn or an undecided bound gives no permission.
fn advances(c: &Curve, span: Extent1d, axis: Vec3, zone: f64) -> bool {
    let run = (c.point(span.max()) - c.point(span.min())).dot(axis);
    if run.abs() <= zone {
        return false;
    }
    let d = (axis * run.signum()).map(Ivl::from);
    c.enclose_derivs_over::<1>(Ivl::new(span.min(), span.max()))
        .d[0]
        .dot(d)
        .lo
        > 0.
}

/// A plane by both readings of its frame: the normal it stores (Z), and that of the sheet its
/// points follow (`O + u X + v Y`, normal X x Y). `Frame::from_axes` keeps an X a hair off square
/// to Z, and far from the origin the two part by the distance times that lean. What a plane
/// permits here, it has to permit by both.
#[derive(Clone, Copy, Debug)]
struct Sheet {
    at: Point3,
    /// Z as stored, or turned round: for the orientation and the test for parallel planes.
    z: Vec3,
    /// Z and X x Y, enclosed, the same way.
    normals: [Vec3<Ivl>; 2],
}

impl Sheet {
    fn of(plane: &Plane) -> Self {
        let f = plane.frame();
        let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| a.map(Ivl::from));
        Self {
            at: f.origin(),
            z: f.z().as_vec(),
            normals: [z, x.cross(y)],
        }
    }

    /// The same plane seen from its other side.
    fn turned(self) -> Self {
        let back = |n: Vec3<Ivl>| n.map(|c| Ivl::new(-c.hi, -c.lo));
        Self {
            at: self.at,
            z: -self.z,
            normals: self.normals.map(back),
        }
    }

    /// The signed distance of `x` along each normal, enclosed: an origin far out in the plane
    /// widens it, and never moves it.
    fn stands(&self, x: Point3) -> [Ivl; 2] {
        let d = apart(x, self.at);
        self.normals.map(|n| d.dot(n) / n.norm())
    }

    /// The most `x` stands off by either reading.
    fn off(&self, x: Point3) -> f64 {
        let [z, sheet] = self.stands(x);
        z.mag().max(sheet.mag())
    }
}

/// `x - o`, enclosed.
fn apart(x: Point3, o: Point3) -> Vec3<Ivl> {
    Vec3::new(
        Ivl::difference(x.x, o.x),
        Ivl::difference(x.y, o.y),
        Ivl::difference(x.z, o.z),
    )
}

/// The ring's axes as its points are evaluated (`O + w (cos u X + sin u Y) + s Z`): X and Z as
/// stored, which may be a hair off square (`Frame::from_axes`), and Y as the frame makes it.
fn axes(ring: &Torus) -> [Vec3<Ivl>; 3] {
    let f = ring.frame();
    [f.x(), f.y(), f.z()].map(|a| a.map(Ivl::from))
}

/// The wall cuts the ring in two disjoint ovals, one on either side of the plane [`beside`]
/// measures from.
///
/// For each minor angle the wall cuts the corresponding parallel circle twice: with `n` the
/// wall's unit normal the circle at the tube's centre reaches `R |(X . n, Y . n)|` along it, and
/// the minor angle moves either extreme by at most `r |(X . n, Y . n, Z . n)|`. An enclosure that
/// leaves this open says no.
fn two_ovals(ring: &Torus, wall: &Sheet, tol: f64) -> bool {
    let off = wall.stands(ring.frame().origin());
    wall.normals.iter().zip(off).all(|(n, off)| {
        let Some(n) = n.unit() else {
            return false;
        };
        let [a, b, c] = axes(ring).map(|x| x.dot(n));
        let tube = Ivl::from(ring.minor().mm()) * Vec3::new(a, b, c).norm();
        let reach = Ivl::from(ring.major().mm()) * Vec3::new(a, b, Ivl::from(0.0)).norm();
        (Ivl::from(off.mag()) + tube + Ivl::from(tol)).hi < reach.lo
    })
}

/// The lid, square to the ring's axis, touches the ring along a circle: the whole upper or the
/// whole lower circle `O +- r Z + R (cos u X + sin u Y)` of the ring lies within `tol` of it.
///
/// Along the lid's unit normal `m` a point of that circle stands off by the circle's centre's
/// own distance and `R (cos u (X . m) + sin u (Y . m))`, which over the turn reaches
/// `R |(X . m, Y . m)|`: a lean too small to see at the centre counts by the ring's radius, the
/// lid's or that of the ring's own X.
fn rests(ring: &Torus, lid: &Sheet, tol: f64) -> bool {
    let centre = lid.stands(ring.frame().origin());
    // One circle by both readings: the upper, or the lower.
    [1.0, -1.0].iter().any(|&side| {
        lid.normals.iter().zip(centre).all(|(m, h)| {
            let Some(m) = m.unit() else {
                return false;
            };
            let [a, b, c] = axes(ring).map(|x| x.dot(m));
            let lean = Ivl::from(ring.major().mm()) * Vec3::new(a, b, Ivl::from(0.0)).norm();
            let rise = Ivl::from(side * ring.minor().mm()) * c;
            (Ivl::from((h + rise).mag()) + lean).hi <= tol
        })
    })
}

/// How far `x` lies to one side of the plane that parts the two ovals of [`two_ovals`].
///
/// With `(a, b) = (X . n, Y . n)` the wall meets a parallel circle of radius `w` at two angles
/// alike on either side of `(a, b)`'s own. The measure is `w` times the sine of the angle from
/// there: `w (a sin u - b cos u) / |(a, b)|`, the parts of `x` along X and Y read with the axes'
/// dual, as they need not be square. It holds what either reading of the wall gives.
fn beside(x: Point3, ring: &Torus, wall: &Sheet) -> Ivl {
    let [ex, ey, ez] = axes(ring);
    let (yz, zx) = (ey.cross(ez), ez.cross(ex));
    let d = apart(x, ring.frame().origin());
    let [z, sheet] = wall.normals.map(|n| {
        let (a, b) = (ex.dot(n), ey.dot(n));
        let reach = Vec3::new(a, b, Ivl::from(0.0)).norm();
        (d.dot(zx) * a - d.dot(yz) * b) / (reach * ex.dot(yz))
    });
    z.hull(sheet)
}

/// The wall went from one side of `x` to the other, by more than `off` on either: `old` and
/// `new` its planes, their normals the same way.
fn swept(x: Point3, [old, new]: &[Sheet; 2], off: f64) -> bool {
    let (before, after) = (old.stands(x), new.stands(x));
    let over = |h: &[Ivl; 2]| h.iter().all(|h| h.lo > off);
    let under = |h: &[Ivl; 2]| h.iter().all(|h| h.hi < -off);
    (over(&before) && under(&after)) || (under(&before) && over(&after))
}

/// A direction an arc at a stop runs one way along, for one place of the wall.
#[derive(Clone, Copy)]
struct Way {
    dir: Vec3,
    /// By either reading of the wall.
    read: [Vec3<Ivl>; 2],
}

impl Way {
    /// How far `b` lies along it from `a`, holding what either reading gives.
    fn run(&self, a: Point3, b: Point3) -> Ivl {
        let [z, sheet] = self.read.map(|w| apart(b, a).dot(w));
        z.hull(sheet)
    }
}

impl Work<'_, '_> {
    /// The one moved wall, a plane moved along itself: its planes before and after, each with
    /// its own normal, the new one turned to the old one's side where its chart is reversed.
    fn moved_wall(&self) -> Option<(FaceId, [Sheet; 2])> {
        if self.new.len() != 1 {
            return None;
        }
        let (&wall, now) = self.new.iter().next()?;
        let (Surface::Plane(old), Surface::Plane(now)) = (self.body.face(wall)?.surface(), now)
        else {
            return None;
        };
        let (old, now) = (Sheet::of(old), Sheet::of(now));
        let new = if now.z.dot(old.z) < 0. {
            now.turned()
        } else {
            now
        };
        (old.z.cross(new.z).length() <= 128. * f64::EPSILON).then_some((wall, [old, new]))
    }

    /// Whether the edge between `pair`, its ends at `ends`, is such a stop: the direction it can
    /// run one way along, on the wall before and on the wall after.
    // The wall cuts the ring in two disjoint ovals ([`two_ovals`]).
    // The cap touches the
    // ring along a circle. From that contact to the bevel, only the
    // arc on one side of the tube can run monotonically along the
    // cap/wall line. The rest of the oval goes past a turning point.
    fn round_stop(&self, pair: [FaceId; 2], ends: [FaceId; 2]) -> Option<[Way; 2]> {
        let (wall, walls) = self.moved_wall()?;
        let (across, along, along_wall) = if pair.contains(&wall) {
            (pair, ends, true)
        } else {
            (ends, pair, false)
        };
        let round = across.into_iter().find(|&f| f != wall)?;
        let Surface::Torus(ring) = self.surface(round)? else {
            return None;
        };
        let ((Surface::Cone(c), Surface::Plane(cap)) | (Surface::Plane(cap), Surface::Cone(c))) =
            (self.surface(along[0])?, self.surface(along[1])?)
        else {
            return None;
        };
        let z = ring.frame().z().as_vec();
        let lid = Sheet::of(cap);
        let eps = 128. * f64::EPSILON;
        if !across.contains(&wall)
            || walls[0].z.cross(c.frame().z().as_vec()).length() > eps
            || z.cross(lid.z).length() > eps
            || !rests(ring, &lid, self.tol)
            || !walls.iter().all(|w| two_ovals(ring, w, self.tol))
        {
            return None;
        }
        let axis = z.map(Ivl::from);
        Some(walls.map(|w| {
            if along_wall {
                Way {
                    dir: z.cross(w.z),
                    read: w.normals.map(|n| axis.cross(n)),
                }
            } else {
                Way {
                    dir: w.z,
                    read: w.normals,
                }
            }
        }))
    }

    /// The squeezes and flips of the touched edges, or of the changed ones alone
    /// ([`Work::passing`]), `vertices` their ends' new places
    /// (module docs). A flip's ends are moved to `p` and `q` in `vertices`.
    pub(super) fn reshape(
        &mut self,
        curves: &BTreeMap<EdgeId, super::NewCurve>,
        bounds: Option<&[Point3; 8]>,
        touched: &BTreeSet<EdgeId>,
        changed: &BTreeSet<EdgeId>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        fixed: &BTreeSet<VertexId>,
    ) -> Result<Reshape, LocalError> {
        let body = self.body;
        let mut out = Reshape::default();
        let mut flips: Vec<Flip> = Vec::new();
        let zone = self.res.zone().mm();
        for &e in if self.passing { touched } else { changed } {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.geometry().ends;
            // An end another change places (a split or a step) is decided there.
            if v0 == v1 || fixed.contains(&v0) || fixed.contains(&v1) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            // A fixed cap/cone branch can close back onto the round
            // and reopen on the wall. The barrel stop below only closes.
            if matches!(curve, Curve::Hyperbola(_)) && !changed.contains(&e) {
                let (held, moving, p) = match (vertices.get(&v0), vertices.get(&v1)) {
                    (Some(&p), None) => (edge.end(), edge.start(), p),
                    (None, Some(&p)) => (edge.start(), edge.end(), p),
                    _ => continue,
                };
                if edge.fins().len() != 2 {
                    continue;
                }
                let gap = p.distance(held.point());
                if gap > zone {
                    let places = if v0 == held.id() {
                        [held.point(), p]
                    } else {
                        [p, held.point()]
                    };
                    if let Some(f) = self.round_flip(e, places, curves, bounds)? {
                        flips.push(f);
                        continue;
                    }
                }
                if gap > self.tol {
                    continue;
                }
                let mut fins = edge.fins();
                let (Some(l), Some(r)) = (fins.next(), fins.next()) else {
                    continue;
                };
                let sides = [l.face, r.face];
                if gap <= zone
                    && let Some((round, _, _)) = corner(body, e, held.id(), sides)?
                    && let Some((wall, _, _)) = corner(body, e, moving.id(), sides)?
                    && self.new.contains_key(&wall)
                    && let Some([dir, _]) = self.round_stop(sides, [round, wall])
                    && advances(curve, *interval, dir.dir, zone)
                {
                    out.squeezed.push((e, held.id(), moving.id()));
                    continue;
                }
                if let Some((barrel, _, _)) = corner(body, e, held.id(), sides)?
                    && let Some((stop, _, _)) = corner(body, e, moving.id(), sides)?
                    && self.bevel_stop(
                        [l.face, barrel, r.face, stop],
                        p,
                        held.point(),
                        moving.point(),
                    )
                {
                    out.squeezed.push((e, held.id(), moving.id()));
                }
                continue;
            }
            // On a fixed line one end can pass the other even
            // when only one transverse plane moves. The far end
            // then has no entry in the vertex plan.
            let (p0, p1, far) = match (vertices.get(&v0), vertices.get(&v1)) {
                (Some(&p), Some(&q)) => (p, q, None),
                (Some(&p), None) if matches!(curve, Curve::Line(_)) => {
                    (p, edge.end().point(), Some(edge.end()))
                }
                (None, Some(&q)) if matches!(curve, Curve::Line(_)) => {
                    (edge.start().point(), q, Some(edge.start()))
                }
                _ => continue,
            };
            // Only collisions need the incidence and support checks.
            let run = curve.point(interval.max()) - curve.point(interval.min());
            let length = run.length();
            // An arc on a ring is an edge as long as it is longer than the zone, and the ring's
            // own cases below ask for no more.
            let ring = far.is_none()
                && changed.contains(&e)
                && edge
                    .fins()
                    .any(|u| matches!(self.surface(u.face), Some(Surface::Torus(_))));
            let least = if ring { zone } else { self.tol };
            if length <= least {
                continue;
            }
            let closed = p0.distance(p1) <= least;
            let crossed = (p1 - p0).dot(run) / length < -least;
            if !closed && !crossed {
                continue;
            }
            // The additional corner lies outside the original
            // trimming set. Admit only an ordinary planar corner
            // whose two other straight runs can be retrimmed.
            if let Some(v) = far
                && (changed.contains(&e)
                    || v.edges().count() != 3
                    || !v.edges().all(|rail| {
                        matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        ) && rail.fins().len() == 2
                            && rail.fins().all(|fin| {
                                body.face(fin.face)
                                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                            })
                    }))
            {
                continue;
            }
            let mut fins = edge.fins();
            let (Some(first), Some(second), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [w, a] = [first.face, second.face];
            if w == a {
                continue;
            }
            if crossed
                && !closed
                && changed.contains(&e)
                && matches!(curve, Curve::Nurbs(_))
                && far.is_none()
                && let Some(f) = self.round_flip(e, [p0, p1], curves, bounds)?
            {
                flips.push(f);
                continue;
            }
            if closed
                && changed.contains(&e)
                && far.is_none()
                && let Some((end0, _, _)) = corner(body, e, v0, [w, a])?
                && let Some((end1, _, _)) = corner(body, e, v1, [w, a])?
                && let Some([dir, _]) = self.round_stop([w, a], [end0, end1])
                && advances(curve, *interval, dir.dir, zone)
            {
                out.squeezed.push((e, v0, v1));
                continue;
            }
            let (Some(pw), Some(pa)) = (plane(self.surface_of(w)?), plane(self.surface_of(a)?))
            else {
                continue;
            };
            // A stationary section may wrap through a seam. Only
            // a straight run is ordered by its chord.
            if !changed.contains(&e) && !matches!(curve, Curve::Line(_)) {
                continue;
            }
            if closed {
                out.squeezed.push((e, v0, v1));
            } else if let Some(flip) = self.flip(body, e, [v0, v1], [w, a], [pw, pa], [p0, p1])? {
                flips.push(flip);
            }
        }
        // An unchanged edge is judged above by where its ends would go of themselves. Where a
        // changed edge flips at one of them, the flip places that end instead (`p` or `q`), so
        // the edge has not met or passed its far end there: the flip alone is the event.
        let placed: BTreeSet<VertexId> = flips
            .iter()
            .filter(|f| changed.contains(&f.edge))
            .flat_map(|f| f.ends)
            .collect();
        let own = |e: &EdgeId, ends: [VertexId; 2]| {
            changed.contains(e) || !ends.iter().any(|v| placed.contains(v))
        };
        flips.retain(|f| own(&f.edge, f.ends));
        out.squeezed.retain(|s| own(&s.0, [s.1, s.2]));
        // A short loop cannot borrow edges from another loop of
        // the same face. Charge all disappearing edges to the
        // actual contour before accepting any of its changes.
        let mut lost = BTreeMap::<FaceId, BTreeSet<EdgeId>>::new();
        for e in out
            .squeezed
            .iter()
            .map(|s| s.0)
            .chain(flips.iter().map(|f| f.edge))
        {
            for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                lost.entry(fin.face).or_default().insert(e);
            }
        }
        let mut blocked = BTreeSet::new();
        for (f, removed) in lost {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for lp in face.loops() {
                if lp.len() >= 3 + removed.len() {
                    continue;
                }
                let losses = || {
                    lp.uses()
                        .map(|u| u.edge().id())
                        .filter(|id| removed.contains(id))
                };
                if lp.len() < 3 + losses().count() {
                    blocked.extend(losses());
                }
            }
        }
        out.squeezed.retain(|s| !blocked.contains(&s.0));
        flips.retain(|f| !blocked.contains(&f.edge));
        // Only a retained squeeze can fold its rails. Opposite short
        // sides of a narrow wall can both be candidates and both stay:
        // the section test then decides each span at the body zone.
        let mut stationary = BTreeSet::new();
        for &(e, v0, v1) in &out.squeezed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            // Add a stationary endpoint only once the squeeze is
            // retained. Its other incident edges are retrimmed too.
            for v in [v0, v1] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(v) {
                    stationary.insert(v);
                    slot.insert(body.vertex(v).ok_or_else(|| absent(v.into()))?.point());
                }
            }
            let p0 = *vertices.get(&v0).ok_or_else(|| absent(v0.into()))?;
            let p1 = *vertices.get(&v1).ok_or_else(|| absent(v1.into()))?;
            // Two parallel rails running in the same direction from
            // this short side would be folded onto one another by
            // the squeeze. The end of a thin strip is not an apex.
            for face in edge.fins().map(|fin| fin.face) {
                let ray = |v, p| {
                    let mut edges = body
                        .vertex(v)?
                        .edges()
                        .filter(|x| x.id() != e && x.fins().any(|u| u.face == face));
                    let rail = edges.next()?;
                    if edges.next().is_some()
                        || !matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        )
                    {
                        return None;
                    }
                    let far = if rail.start().id() == v {
                        rail.end()
                    } else {
                        rail.start()
                    };
                    let q = vertices
                        .get(&far.id())
                        .copied()
                        .unwrap_or_else(|| far.point());
                    let dir: Vec3 = q - p;
                    (dir.length() > self.tol).then_some(dir)
                };
                if let (Some(a), Some(b)) = (ray(v0, p0), ray(v1, p1))
                    && a.dot(b) > 0.
                    && a.cross(b).length() <= 128. * f64::EPSILON * a.length() * b.length()
                {
                    return Err(
                        super::gap(vec![face], super::GapCause::EdgeVanishes { edge: e }).into(),
                    );
                }
            }
        }
        // Squeezes that share a vertex chain into one point (two short edges at a corner,
        // each closing onto it): each merges the vertices its ends have become so far, as the
        // pin's `squeeze_closed_edge` squeezes one edge after another on the body as it then
        // is. An edge whose ends are one already goes with nothing more to merge (row PF5588).
        let mut into: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let root = |into: &BTreeMap<VertexId, VertexId>, mut v: VertexId| {
            while let Some(&w) = into.get(&v) {
                v = w;
            }
            v
        };
        // Keep a stationary corner exactly on its original supports,
        // even if the moving end is within tolerance. Otherwise prefer
        // the corner shared by more squeezes, then the first end.
        let mut shared: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in out.squeezed.iter().flat_map(|s| [s.1, s.2]) {
            *shared.entry(v).or_default() += 1;
        }
        let priority = |v: VertexId| {
            (
                stationary.contains(&v),
                shared.get(&v).copied().unwrap_or(0),
            )
        };
        for s in &mut out.squeezed {
            let (mut keep, mut gone) = (root(&into, s.1), root(&into, s.2));
            if priority(gone) > priority(keep) {
                (keep, gone) = (gone, keep);
            }
            if keep != gone {
                into.insert(gone, keep);
            }
            *s = (s.0, keep, gone);
        }
        // An end shared by two flips, or by a flip and a squeeze, has more changes than one
        // edge: those stay as they are (and refuse as before).
        let mut uses: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in flips
            .iter()
            .flat_map(|f| f.ends)
            .chain(out.squeezed.iter().flat_map(|s| [s.1, s.2]))
        {
            *uses.entry(v).or_default() += 1;
        }
        flips.retain(|f| f.ends.iter().all(|v| uses.get(v) == Some(&1)));
        for f in &flips {
            vertices.insert(f.ends[0], f.p);
            vertices.insert(f.ends[1], f.q);
        }
        for &(_, keep, gone) in &out.squeezed {
            if let Some(&p) = vertices.get(&keep) {
                vertices.insert(gone, p);
            }
        }
        out.flips = flips;
        Ok(out)
    }

    /// A translated wall crosses the point shared by the bevel, round
    /// and cap. Each end of the old ridge has a rail on either side.
    /// Pair those rails the other way, exactly as for a four-face split.
    fn round_flip(
        &mut self,
        e: EdgeId,
        places: [Point3; 2],
        curves: &BTreeMap<EdgeId, super::NewCurve>,
        bounds: Option<&[Point3; 8]>,
    ) -> Result<Option<Flip>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let ends = edge.geometry().ends;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let faces = self.fins(e)?;
        let [w, a] = faces;
        let Some((s0, w0, a0)) = corner(body, e, ends[0], faces)? else {
            return Ok(None);
        };
        let Some((s1, w1, a1)) = corner(body, e, ends[1], faces)? else {
            return Ok(None);
        };
        let sides = [s0, s1];
        let Some([axis, new_axis]) = self.round_stop(faces, sides) else {
            return Ok(None);
        };
        // The other ridge runs between the other two faces.
        let Some([_, link_axis]) = self.round_stop(sides, faces) else {
            return Ok(None);
        };
        let zone = self.res.zone().mm();
        let from = edge.start().point();
        let to = edge.end().point();
        // The new ends stand the other way round than the old ones did.
        let (was, now) = (axis.run(from, to), new_axis.run(places[0], places[1]));
        let crossed = (was.lo > 0. && now.hi < -zone) || (was.hi < 0. && now.lo > zone);
        if !crossed || !advances(curve, *interval, axis.dir, zone) {
            return Ok(None);
        }
        let Some(bounds) = bounds else {
            return Ok(None);
        };
        let near = from + (to - from) * 0.5;
        let Some(p) = self.triple(&[(w0, s1), (w1, s0)], [w, s0, s1], near, curves, bounds)? else {
            return Ok(None);
        };
        let Some(q) = self.triple(&[(a0, s1), (a1, s0)], [a, s0, s1], near, curves, bounds)? else {
            return Ok(None);
        };
        // The stationary triple point must actually have been swept
        // by the wall. Both ridges stay on its side of the ring.
        let Some((wall, walls)) = self.moved_wall() else {
            return Ok(None);
        };
        let fixed = if w == wall {
            q
        } else if a == wall {
            p
        } else if s0 == wall {
            to
        } else {
            from
        };
        // How far the point found stands off its three surfaces, the faces of the ridge that
        // are not the wall and the one across. That is a residual at this point and no bound on
        // where a nearly tangent corner lies: a wall nearer to it than that is not decided.
        let mut off = 0.0_f64;
        for f in [w, a, s0, s1].into_iter().filter(|&f| f != wall) {
            let s = self.surface_of(f)?.clone();
            off = off.max(match &s {
                Surface::Plane(p) => Sheet::of(p).off(fixed),
                _ => self.foot(&s, fixed)?.1,
            });
        }
        if !swept(fixed, &walls, off) {
            return Ok(None);
        }
        let support = if faces.contains(&wall) { faces } else { sides };
        let Some(round) = support.into_iter().find(|&f| f != wall) else {
            return Ok(None);
        };
        let Surface::Torus(ring) = self.surface_of(round)? else {
            return Ok(None);
        };
        // Every end on one oval's side, the old ends by the old wall and the new by the new.
        let [old, new] = walls;
        let at = [
            (from, old),
            (to, old),
            (p, new),
            (q, new),
            (places[0], new),
            (places[1], new),
        ]
        .map(|(x, wall)| beside(x, ring, &wall));
        if !(at.iter().all(|s| s.lo > self.tol) || at.iter().all(|s| s.hi < -self.tol)) {
            return Ok(None);
        }
        let Some(section) = self.ridge_curve(e, sides, [p, q])? else {
            return Ok(None);
        };
        let (link, span) = &section.curve;
        if !advances(link, *span, link_axis.dir, zone) {
            return Ok(None);
        }
        Ok(Some(Flip {
            edge: e,
            ends,
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides,
            p,
            q,
            section: Some(Box::new(section)),
        }))
    }

    /// The flip of edge `e` between the planes of `faces`, or `None` where its ends are not
    /// each a vertex of three edges with one more plane face, two different ones, whose line
    /// meets both planes.
    fn flip(
        &self,
        body: &Brep,
        e: EdgeId,
        ends: [VertexId; 2],
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        at_ends: [Point3; 2],
    ) -> Result<Option<Flip>, LocalError> {
        let Some((s0, w0, a0)) = corner(body, e, ends[0], faces)? else {
            return Ok(None);
        };
        let Some((s1, w1, a1)) = corner(body, e, ends[1], faces)? else {
            return Ok(None);
        };
        if s0 == s1 {
            return Ok(None);
        }
        let (Some(q0), Some(q1)) = (plane(self.surface_of(s0)?), plane(self.surface_of(s1)?))
        else {
            return Ok(None);
        };
        let Some(line) = self.planes_line(q0, q1, at_ends) else {
            return Ok(None);
        };
        let (Some(p), Some(q)) = (
            meet(line, planes[0], self.tol),
            meet(line, planes[1], self.tol),
        ) else {
            return Ok(None);
        };
        Ok(Some(Flip {
            edge: e,
            ends,
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides: [s0, s1],
            p,
            q,
            section: None,
        }))
    }

    /// The line of two planes, from [`planes_meeting`] held to the tolerance over the body's
    /// reach (the planes' and the edge ends' spread); `None` where they are parallel or no point of it can be placed.
    pub(super) fn planes_line(
        &self,
        a: (Point3, Vec3),
        b: (Point3, Vec3),
        at: [Point3; 2],
    ) -> Option<(Point3, Vec3)> {
        let reach = a.0.distance(b.0) + a.0.distance(at[0]) + a.0.distance(at[1]);
        let near = Near::new(
            Length::from_mm(self.tol),
            Length::from_mm(reach.max(self.tol)),
        )
        .ok()?;
        let plane = |(point, outward): (Point3, Vec3)| OutwardPlane { point, outward };
        match planes_meeting(&plane(a), &plane(b), &near) {
            Ok(Meeting::Line(l)) => Some((l.point, l.direction)),
            _ => None,
        }
    }
}

/// Where the line `(point, unit direction)` meets the plane, `None` where it runs along it or
/// the point found is not on the plane within `tol`.
pub(super) fn meet(line: (Point3, Vec3), plane: (Point3, Vec3), tol: f64) -> Option<Point3> {
    let ((o, d), (q, n)) = (line, plane);
    let across = d.dot(n);
    if across == 0.0 {
        return None;
    }
    let p = o + d * ((q - o).dot(n) / across);
    (p.is_finite() && (p - q).dot(n).abs() <= tol * n.length()).then_some(p)
}

/// Writes the reshape into `draft`: each squeezed edge's vertices merged, and each flip's
/// edges rewired and its new edge put into its sides' loops. The gone edges are already
/// removed with their uses.
pub(super) fn build(draft: &mut Draft, reshape: &Reshape) -> Result<(), LocalError> {
    for &(_, keep, gone) in &reshape.squeezed {
        if keep == gone {
            continue;
        }
        rewire(draft, gone, keep, None)?;
        draft
            .merge_vertex(gone, keep)
            .ok_or_else(|| absent(gone.into()))?;
    }
    for f in &reshape.flips {
        let [v0, v1] = f.ends;
        rewire(draft, v1, v0, Some(f.wall_edges[1]))?;
        rewire(draft, v0, v1, Some(f.across_edges[0]))?;
        let (curve, interval) = if let Some(section) = &f.section {
            section.curve.clone()
        } else {
            let line = Line::new(f.p, f.q - f.p).map_err(LocalDefect::Curve)?;
            let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(f.edge.into()))?;
            (Curve::Line(line), unit)
        };
        let mut geometry = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [v0, v1]);
        geometry.accuracy = f
            .section
            .as_ref()
            .and_then(|s| s.taken)
            .map(super::Taken::record);
        let e = draft.add_edge(geometry)?;
        for (side, pair) in [
            (f.sides[0], [f.wall_edges[0], f.across_edges[0]]),
            (f.sides[1], [f.wall_edges[1], f.across_edges[1]]),
        ] {
            let sense = place(draft, side, pair, e, v0)?;
            draft
                .adjacency_mut(e)
                .ok_or_else(|| absent(e.into()))?
                .fins
                .push(Fin::new(side, sense));
        }
    }
    Ok(())
}

/// Every end at `from` of `only` (or of every edge) moved to `to`.
pub(super) fn rewire(
    draft: &mut Draft,
    from: VertexId,
    to: VertexId,
    only: Option<EdgeId>,
) -> Result<(), LocalError> {
    let edges: Vec<EdgeId> = match only {
        Some(e) => vec![e],
        None => draft.edges().map(scx_brep::Edge::id).collect(),
    };
    for e in edges {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == from {
                *end = to;
            }
        }
    }
    Ok(())
}

/// Puts a use of the new edge `e` (from `start`) into `side`'s loop between the uses of the
/// two edges `pair`, running on from where the first of them ends; the use's sense. Where the
/// two edges meet twice in the loop (a loop of just the two, as a piece's arc and its edge
/// across a side), the meeting at one of `e`'s ends.
pub(super) fn place(
    draft: &mut Draft,
    side: FaceId,
    pair: [EdgeId; 2],
    e: EdgeId,
    start: VertexId,
) -> Result<Sense, LocalError> {
    let face = draft.face(side).ok_or_else(|| absent(side.into()))?;
    let mut found = Vec::new();
    for (l, lp) in face.record().loops.iter().enumerate() {
        let nexts = lp.uses.iter().cycle().skip(1);
        for (i, (u, next)) in lp.uses.iter().zip(nexts).enumerate() {
            if pair.contains(&u.edge) && pair.contains(&next.edge) && u.edge != next.edge {
                let ends = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                let [s, t] = ends.geometry().ends;
                let end = if u.sense == Sense::Forward { t } else { s };
                found.push((l, i + 1, end));
            }
        }
    }
    if found.len() > 1 {
        let own = draft
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .ends;
        found.retain(|&(_, _, end)| own.contains(&end));
    }
    let Some(&(l, i, end)) = found.last() else {
        return Err(absent(pair[0].into()));
    };
    let sense = if end == start {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let rec = draft.face_mut(side).ok_or_else(|| absent(side.into()))?;
    let lp = rec.loops.get_mut(l).ok_or_else(|| absent(side.into()))?;
    lp.uses.insert(
        i,
        EdgeUse::new(e, sense, UseGeom::Point(Point2::new(0.0, 0.0))),
    );
    Ok(sense)
}

#[cfg(test)]
mod tests {
    use scx_num::frame::Frame;

    use super::*;

    /// A plane whose two readings are one.
    fn flat(at: Point3, z: Vec3) -> Sheet {
        let normals = [z.map(Ivl::from); 2];
        Sheet { at, z, normals }
    }

    /// A plane by its axes just as given.
    fn given(at: Point3, x: Vec3, z: Vec3) -> Sheet {
        Sheet::of(&Plane::new(Frame::from_axes(at, x, z).unwrap()))
    }

    /// 2^-13 and 2^34.
    const SMALL: f64 = 1.0 / 8192.0;
    const FAR: f64 = 17_179_869_184.0;

    /// A wall turned by 2^-46 with its origin 2^34 down in it passes the origin on the side it
    /// came from, 2^-13 away: read along the old wall's normal it had gone past.
    #[test]
    fn a_wall_with_a_far_origin_is_read_along_its_own_normal() {
        let tilt = Vec3::new(1.0, 1.0 / 70_368_744_177_664.0, 0.0);
        let o = Point3::new(0.0, 0.0, 0.0);
        let old = flat(Point3::new(-0.1, 0.0, 0.0), Vec3::X);
        // Short of the point, and past it: the same two planes by a far origin and by a near one.
        for (x, passed) in [(-SMALL, false), (SMALL, true)] {
            let far = flat(Point3::new(x + 2.0 * SMALL, -FAR, 0.0), tilt);
            let near = flat(Point3::new(x, 0.0, 0.0), tilt);
            for new in [far, near] {
                assert_eq!(swept(o, &[old, new], 0.0), passed, "{new:?}");
            }
            assert!((far.stands(o)[0].mid() + x).abs() < 1e-15);
        }
    }

    /// A wall 9.00005 from the centre of a ring of 10 with a tube of 1 misses the ring's inner
    /// circle. Rounded from an origin 5e12 out it stood 8.9995 away.
    #[test]
    fn a_wall_with_a_far_origin_does_not_cut_the_ring_twice_by_rounding() {
        let ring = |x: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Torus::new(
                f,
                Length::from_mm(10.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap()
        };
        let n = Vec3::new(0.6, 0.8, 0.0);
        let far = flat(
            Point3::new(4_398_046_511_104.0, -3_298_534_883_316.751_5, 0.0),
            n,
        );
        let c = ring(-0.002_44);
        let [off, _] = far.stands(c.frame().origin());
        assert!(
            off.lo <= -9.000_047_984_375 && -9.000_047_984_375 <= off.hi,
            "{off:?}"
        );
        let near = flat(c.frame().origin() + n * 9.000_047_984_375, n);
        assert!(!two_ovals(&c, &far, 2e-5) && !two_ovals(&c, &near, 2e-5));
        // The ring 0.1 mm nearer to the wall: cut twice, by either origin.
        let c = ring(0.164_226_666);
        let near = flat(c.frame().origin() + n * 8.900_047_984, n);
        assert!(two_ovals(&c, &far, 2e-5) && two_ovals(&c, &near, 2e-5));
    }

    /// A lid turned by 2^-46 with its origin 2^34 out lies 2^-12 from where its height along the
    /// ring's axis puts it; an origin too far out to decide says no.
    #[test]
    fn a_lid_with_a_far_origin_is_read_along_its_own_normal() {
        let ring = Torus::new(
            Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let tilt = Vec3::new(0.0, 1.0 / 70_368_744_177_664.0, 1.0);
        let lid = |z: f64, y: f64| flat(Point3::new(0.0, y, z), tilt);
        assert!(rests(&ring, &lid(1.0 + 2.0 * SMALL, -FAR), 2e-5));
        assert!(rests(&ring, &lid(1.0, 0.0), 2e-5));
        assert!(!rests(&ring, &lid(1.0, -FAR), 2e-5));
        assert!(!rests(&ring, &lid(1.0 + 2.0 * SMALL, 0.0), 2e-5));
        let n = Vec3::new(0.0, 0.6, 0.8);
        let far = flat(Point3::new(0.0, -4e15, 3e15), n);
        assert!(!rests(&ring, &far, 2e-5));
    }

    /// A lid through the top of a ring of 2^31 that leans by 2^-46 stands 3.05e-5 off the circle
    /// where it should rest, on one side out and on the other in: seen from the ring's centre it
    /// is right. The parallel lid rests, on the upper circle and on the lower one.
    #[test]
    fn a_lean_of_the_lid_counts_by_the_rings_radius() {
        let major = 2_147_483_648.0;
        let ring = |major: f64| {
            let (r, t) = (Length::from_mm(major), Length::from_mm(1.0));
            Torus::new(Frame::WORLD, r, t, Sense::Forward).unwrap()
        };
        let lean = 1.0 / 70_368_744_177_664.0;
        for top in [1.0, -1.0] {
            let at = Point3::new(0.0, 0.0, top);
            for y in [lean, -lean] {
                let lid = flat(at, Vec3::new(0.0, y, 1.0));
                let [off, _] = lid.stands(Point3::new(0.0, major, top));
                assert!(off.mig() > 3.0e-5 && off.mag() < 3.1e-5, "{off:?}");
                assert!(!rests(&ring(major), &lid, 2e-5));
                // The same lean across a ring of 10 is nothing.
                assert!(rests(&ring(10.0), &lid, 2e-5));
            }
            for z in [Vec3::Z, -Vec3::Z] {
                assert!(rests(&ring(major), &flat(at, z), 2e-5));
            }
        }
        // Through the ring's centre plane it rests on neither.
        assert!(!rests(
            &ring(10.0),
            &flat(Point3::new(0.0, 0.0, 0.0), Vec3::Z),
            2e-5
        ));
    }

    /// `Frame::from_axes` keeps an X a hair off square to Z, and the ring's points follow it. On
    /// a ring of 2^31 an X that leans by 2^-49 and a lid that leans the other way by 9 * 2^-50
    /// part by 2.1e-5 where the lid should rest. Square, or leaning the same way, they stay
    /// within 2e-5.
    #[test]
    fn a_ring_whose_x_leans_is_read_by_its_own_axes() {
        let unit = 1.0 / 1_125_899_906_842_624.0; // 2^-50
        let (r, t) = (Length::from_mm(2_147_483_648.0), Length::from_mm(1.0));
        let ring = |lean: f64| {
            let x = Vec3::new(1.0, 0.0, lean * unit);
            let f = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), x, Vec3::Z).unwrap();
            Torus::new(f, r, t, Sense::Forward).unwrap()
        };
        let lid = |lean: f64| {
            let n = Vec3::new(lean * unit, 0.0, 1.0);
            let f = Frame::new(Point3::new(0.0, 0.0, 1.0), n, Vec3::Y).unwrap();
            Sheet::of(&Plane::new(f))
        };
        for side in [1.0, -1.0] {
            for (x, z, off, holds) in [
                (2.0, 9.0, 2.098_08e-5, false),
                (0.0, 9.0, 1.716_61e-5, true),
                (2.0, -9.0, 1.335_14e-5, true),
            ] {
                let (ring, lid) = (ring(side * x), lid(side * z));
                // The ring's own points, on opposite sides of the lid.
                let at = |u: f64| lid.stands(ring.point(Point2::new(u, 0.25)))[0].mid();
                assert!((at(0.0).abs() - off).abs() < 1e-9, "{}", at(0.0));
                assert!((at(0.0) + at(0.5)).abs() < 1e-9);
                assert_eq!(rests(&ring, &lid, 2e-5), holds, "{side} {x} {z}");
            }
        }
    }

    /// The reach of the ring along a wall leaning over it takes the ring's own X too. On a ring
    /// of 2^40 along a normal (2^-10, 0, -1) it is 2^30 with a square frame, and 2^-9 less with
    /// an X that leans by 2^-49: a wall 1e-3 inside the first misses the inner circle.
    #[test]
    fn a_ring_whose_x_leans_reaches_no_further_than_its_points() {
        let two_ovals_at = |lean: f64, inside: f64| {
            let x = Vec3::new(1.0, 0.0, lean / 562_949_953_421_312.0);
            let f = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), x, Vec3::Z).unwrap();
            let (r, t) = (1_099_511_627_776.0, 1.0);
            let (r, t) = (Length::from_mm(r), Length::from_mm(t));
            let ring = Torus::new(f, r, t, Sense::Forward).unwrap();
            let at = (1_073_741_824.0 - 1.0 - inside) * 1024.0;
            let n = Vec3::new(1.0 / 1024.0, 0.0, -1.0);
            two_ovals(&ring, &flat(Point3::new(at, 0.0, 0.0), n), 2e-5)
        };
        assert!(two_ovals_at(0.0, 1e-3));
        assert!(two_ovals_at(-1.0, 1e-3));
        assert!(!two_ovals_at(1.0, 1e-3));
        assert!(two_ovals_at(1.0, 1e-2));
    }

    /// The side of a point of the ring is the sine of its angle from the wall's normal, times
    /// its distance from the axis, a leaning wall and a leaning X alike.
    #[test]
    fn the_side_of_a_point_is_its_sine_from_the_walls_normal() {
        let x = Vec3::new(1.0, 0.0, 1.0 / 562_949_953_421_312.0);
        let o = Point3::new(3.0, -2.0, 5.0);
        let f = Frame::from_axes(o, x, Vec3::Z).unwrap();
        let (r, t) = (Length::from_mm(10.0), Length::from_mm(1.0));
        let ring = Torus::new(f, r, t, Sense::Forward).unwrap();
        let wall = flat(o, Vec3::new(0.6, 0.0, 0.8));
        for (u, side) in [(0.0, 0.0), (0.25, 10.0), (0.5, 0.0), (0.75, -10.0)] {
            let s = beside(ring.point(Point2::new(u, 0.25)), &ring, &wall);
            assert!(
                (s.mid() - side).abs() < 1e-12 && s.hi - s.lo < 1e-12,
                "{u}: {s:?}"
            );
        }
    }

    /// 2^-50, and 2^-49, all that `Frame::from_axes` allows of X . Z.
    const UNIT: f64 = 1.0 / 1_125_899_906_842_624.0;
    const LEAN: f64 = 2.0 * UNIT;

    fn ring(major: f64) -> Torus {
        let (r, t) = (Length::from_mm(major), Length::from_mm(1.0));
        Torus::new(Frame::WORLD, r, t, Sense::Forward).unwrap()
    }

    /// The points of a lid follow its X and Y. On a ring of 2^31 a lid whose Z leans by 9 * 2^-50
    /// and whose X by 11 * 2^-50 lies 2.098e-5 off the circle where its Z alone says 1.717e-5.
    /// With X square to Z it is that by both.
    #[test]
    fn a_lid_whose_x_leans_is_read_by_its_points_too() {
        let ring = ring(2_147_483_648.0);
        for side in [1.0, -1.0] {
            for (x, off, holds) in [(11.0, 2.098_083e-5, false), (9.0, 1.716_614e-5, true)] {
                let f = Frame::from_axes(
                    Point3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, -side * x * UNIT),
                    Vec3::new(side * 9.0 * UNIT, 0.0, 1.0),
                )
                .unwrap();
                let plane = Plane::new(f);
                let lid = Sheet::of(&plane);
                let at = Point3::new(ring.major().mm(), 0.0, 1.0);
                // The plane's own point over there.
                let under = plane.point(Point2::new(at.x, 0.0));
                assert!(((under.z - at.z).abs() - off).abs() < 1e-9, "{under:?}");
                let [by_z, by_points] = lid.stands(at).map(Ivl::mag);
                assert!((by_z - 1.716_614e-5).abs() < 1e-10, "{by_z}");
                assert!((by_points - off).abs() < 1e-10, "{by_points}");
                assert_eq!(rests(&ring, &lid, 2e-5), holds, "{side} {x}");
                assert_eq!(rests(&ring, &lid.turned(), 2e-5), holds);
            }
        }
    }

    /// A wall whose origin lies 2^34 down in it and whose X leans by 2^-49 stands 3.05e-5 to one
    /// side of where its Z puts it. It passed a point only if it did by both.
    #[test]
    fn a_wall_whose_x_leans_passes_a_point_by_both_readings() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let old = flat(Point3::new(-0.1, 0.0, 0.0), Vec3::X);
        for (lean, by, passed) in [
            (LEAN, 1e-5, true),
            (-LEAN, 1e-5, false),
            (0.0, 1e-5, true),
            (-LEAN, 1e-4, true),
            (LEAN, -1e-5, false),
            (0.0, -1e-5, false),
        ] {
            let new = given(
                Point3::new(by, -FAR, 0.0),
                Vec3::new(lean, 1.0, 0.0),
                Vec3::X,
            );
            assert_eq!(swept(o, &[old, new], 0.0), passed, "{lean} {by}");
        }
    }

    /// The same wall 1e-5 inside the reach of a ring of 10 misses it by its points if it leans
    /// away, and cuts it twice if it is square, leans the other way or lies further in.
    #[test]
    fn a_wall_whose_x_leans_cuts_a_ring_twice_by_both_readings() {
        let ring = ring(10.0);
        let wall = |lean: f64, inside: f64| {
            let at = Point3::new(9.0 - 2e-5 - inside, -FAR, 0.0);
            given(at, Vec3::new(lean, 1.0, 0.0), Vec3::X)
        };
        assert!(two_ovals(&ring, &wall(0.0, 1e-5), 2e-5));
        assert!(two_ovals(&ring, &wall(-LEAN, 1e-5), 2e-5));
        assert!(!two_ovals(&ring, &wall(LEAN, 1e-5), 2e-5));
        assert!(two_ovals(&ring, &wall(LEAN, 1e-4), 2e-5));
    }

    /// On a ring of 2^40 the plane between the ovals turns with the wall's X by 2^-9 mm: the side
    /// of a point holds both readings, and so does the way an arc runs along the wall.
    #[test]
    fn the_side_of_a_point_holds_both_readings_of_the_wall() {
        let major = 1_099_511_627_776.0;
        let ring = ring(major);
        let x = Point3::new(major, 0.0, 1.0);
        let turn: f64 = 1.0 / 512.0;
        for lean in [LEAN, -LEAN] {
            let wall = given(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(lean, 1.0, 0.0),
                Vec3::X,
            );
            let s = beside(x, &ring, &wall);
            let by_points = turn.copysign(lean);
            let (lo, hi) = (by_points.min(0.0), by_points.max(0.0));
            assert!(
                (s.lo - lo).abs() < 1e-9 && (s.hi - hi).abs() < 1e-9,
                "{s:?}"
            );
            let way = Way {
                dir: Vec3::Y,
                read: wall.normals.map(|n| Vec3::Z.map(Ivl::from).cross(n)),
            };
            let run = way.run(Point3::new(0.0, 0.0, 1.0), x);
            assert!(
                (run.lo - lo).abs() < 1e-9 && (run.hi - hi).abs() < 1e-9,
                "{run:?}"
            );
        }
    }
}
