// Written for solidcorex. Apache-2.0.
//! A cap can travel off the narrow end of a conical land and onto
//! the cylinder behind it. At the shared parallel the cone has no
//! area left. Remove it before asking for the move, which then goes on
//! as it would on the post with a sharp end, however far: also past the
//! cylinder's own far end (row PF7789). A stopped arc is handled
//! only while its cylindrical wall continues beyond the target.
//! A receding plane can likewise use up a flat bevel at its far rail.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::Circle;
use scx_local::room::Faces;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use std::collections::{BTreeMap, BTreeSet};

const EPS: f64 = 64. * f64::EPSILON;

/// The plane a cap is asked to go to: through `at` pushed `by` along `out`, which points
/// away from the material as the cap's own normal does.
pub(super) struct Target {
    at: Point3,
    out: Vec3,
    by: Ivl,
}

/// `a . b`, rounded outward.
pub(super) fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let ([x, y, z], [u, v, w]) = (a, b);
    x * u + y * v + z * w
}

/// `a - b`, rounded outward.
pub(super) fn apart(a: [f64; 3], b: [f64; 3]) -> [Ivl; 3] {
    let gap = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    [gap(a[0], b[0]), gap(a[1], b[1]), gap(a[2], b[2])]
}

pub(super) fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

pub(super) fn exact(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

impl Target {
    /// How far the plane stands proud of the points of `ring`, over all of it: the value at
    /// the centre, and to either side what the plane's tilt makes of the radius. Every step
    /// is rounded outward, so the same plane through another origin reads the same but for
    /// the width of that rounding.
    fn above(&self, ring: &Circle) -> Ivl {
        let frame = ring.frame();
        let from = frame.origin();
        let out = exact(self.out);
        let centre = dot(apart(xyz(self.at), xyz(from)), out) + self.by;
        let lean = |v: Vec3| dot(exact(v), out).mag();
        let lean = norm3_upper([lean(frame.x().as_vec()), lean(frame.y().as_vec()), 0.]);
        let swing = (Ivl::from(ring.radius().mm()) * Ivl::from(lean)).hi;
        centre + Ivl::new(-swing, swing)
    }

    /// How far along `n`, the old outward normal, the plane stands from the old one through
    /// `p`, over the corners of `patch` on the old plane. Read there and not at the new plane's
    /// own origin: the two may differ by a tilt within rounding, and an origin far out turns
    /// that into travel.
    pub(super) fn travel(
        &self,
        patch: Face<'_>,
        p: Point3,
        n: Vec3,
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<Ivl> {
        let shift = dot(apart(xyz(self.at), xyz(p)), exact(self.out)) + self.by;
        if self.out == n {
            return Some(shift);
        }
        let m = self.out;
        let turn = apart([m.x, m.y, m.z], [n.x, n.y, n.z]);
        let mut over: Option<Ivl> = None;
        for u in patch.uses() {
            tick()?;
            let q = u.start().point();
            let here = shift - dot(apart(xyz(q), xyz(p)), turn);
            over = Some(over.map_or(here, |o| o.hull(here)));
        }
        over
    }

    /// The outward normal, as it is stored.
    pub(super) fn normal(&self) -> Vec3 {
        self.out
    }

    /// The outward normal.
    pub(super) fn out(&self) -> Vec3<Ivl> {
        self.out.map(Ivl::from)
    }

    /// How far the point `off` from `p` stands proud of the plane: what the plane is still
    /// short of it.
    pub(super) fn under(&self, p: Point3, off: Vec3) -> Ivl {
        height((self.at, self.out), p, off) - self.by
    }
}

/// How far the point `off` from `p` stands off the plane `(x, u)`, along `u`: the sum of stored
/// numbers it is, enclosed to a double. It reads the same through any origin that holds the
/// same plane.
pub(super) fn height((x, u): (Point3, Vec3), p: Point3, off: Vec3) -> Ivl {
    let mut sum = Expansion::of(0.);
    for (u, p, x, off) in [
        (u.x, p.x, x.x, off.x),
        (u.y, p.y, x.y, off.y),
        (u.z, p.z, x.z, off.z),
    ] {
        let from = Expansion::difference(p, x).add(&Expansion::of(off));
        sum = sum.add(&from.mul(&Expansion::of(u)));
    }
    sum.enclosure()
}

/// The plane face `id`, number `index` of the request, is asked to go to from the plane
/// through `p` with outward normal `n`. `None` for a turn and for a plane not parallel to
/// the old one to rounding.
pub(super) fn target(
    request: Request<'_>,
    index: usize,
    id: FaceId,
    p: Point3,
    n: Vec3,
) -> Option<Target> {
    let pushed = |by| Some(Target { at: p, out: n, by });
    match request {
        Request::Motion(Motion::Offset(d)) => pushed(Ivl::from(d.mm())),
        // It need not run along the normal: where its components cancel, what is left of them
        // can be less than the rounding of their products.
        Request::Motion(Motion::Translate(v)) => pushed(dot(exact(v), exact(n))),
        Request::Supports(with) => {
            let (key, Surface::Plane(asked)) = with.get(index)? else {
                return None;
            };
            let z = asked.frame().z().as_vec();
            (*key == id && z.cross(n).length() <= EPS).then(|| Target {
                at: asked.frame().origin(),
                out: if z.dot(n) < 0. { -z } else { z },
                by: Ivl::from(0.),
            })
        }
        Request::Motion(_) => None,
    }
}

// A chamfer on an arc can end in two triangular planes. Each runs
// from the cap to one end of the far parallel. Both shrink to points
// when that parallel is reached, so close them with the cone.
struct Tip {
    face: FaceId,
    side: FaceId,
    at: Point3,
}

struct Sector<'a> {
    rim: EdgeId,
    wall: FaceId,
    ring: &'a Circle,
    tips: [Tip; 2],
}

fn sector<'a>(
    body: &'a Brep,
    land: Face<'a>,
    cap: FaceId,
    from: EdgeId,
    n: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Sector<'a>> {
    use super::step_bevel::{line, neighbour};
    if land.loops().len() != 1 || land.loops().next()?.len() != 4 {
        return None;
    }
    let mut rim = None;
    let mut tips = Vec::new();
    for u in land.uses() {
        tick()?;
        let edge = u.edge();
        let other = neighbour(body, edge, land.id())?;
        if let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } = edge.shape()
        {
            if c.frame().z().as_vec().cross(n).length() > EPS {
                return None;
            }
            if edge.id() != from && rim.replace((edge, other, c)).is_some() {
                return None;
            }
            continue;
        }
        let (_, v) = crate::thin::outward_plane(other)?;
        if !line(edge)
            || v.dot(n).abs() > EPS
            || other.loops().len() != 1
            || other.loops().next()?.len() != 3
        {
            return None;
        }
        let mut side = None;
        let mut foot = None;
        for t in other.uses() {
            tick()?;
            let e = t.edge();
            if e.id() == edge.id() {
                continue;
            }
            if !line(e) {
                return None;
            }
            let f = neighbour(body, e, other.id())?;
            if f.id() == cap {
                let on = |a| [e.start().id(), e.end().id()].contains(&a);
                foot = match (on(edge.start().id()), on(edge.end().id())) {
                    (true, false) => Some(edge.end()),
                    (false, true) => Some(edge.start()),
                    _ => return None,
                };
            } else {
                let (_, w) = crate::thin::outward_plane(f)?;
                if w.dot(n).abs() > EPS || side.replace(f.id()).is_some() {
                    return None;
                }
            }
        }
        tips.push((other.id(), side?, foot?));
    }
    let (edge, wall, ring) = rim?;
    let ends = [edge.start().id(), edge.end().id()];
    let [a, b] = tips.as_slice() else {
        return None;
    };
    if a.0 == b.0
        || a.1 == b.1
        || a.2.id() == b.2.id()
        || !ends.contains(&a.2.id())
        || !ends.contains(&b.2.id())
    {
        return None;
    }
    let tips = [*a, *b].map(|(face, side, vertex)| Tip {
        face,
        side,
        at: vertex.point(),
    });
    Some(Sector {
        rim: edge.id(),
        wall: wall.id(),
        ring,
        tips,
    })
}

// The same two side planes must continue beside the cylinder.
// Keep the opposite end intact and refuse a cut across this strip.
fn on_wall(
    wall: Face<'_>,
    rim: EdgeId,
    tips: [&Tip; 2],
    target: &Target,
    zone: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    if wall.loops().len() != 1 || wall.loops().next()?.len() != 4 {
        return Some(false);
    }
    let mut sides = 0;
    let mut far = false;
    for u in wall.uses() {
        tick()?;
        let e = u.edge();
        if e.id() == rim {
            continue;
        }
        if let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } = e.shape()
        {
            let above = target.above(c);
            if far || !above.is_finite() || above.lo <= zone {
                return Some(false);
            }
            far = true;
        } else if super::step_bevel::line(e) && e.fins().len() == 2 {
            let other = e.fins().find(|f| f.face != wall.id())?.face;
            let Some(i) = tips.iter().position(|t| {
                t.side == other && [e.start().point(), e.end().point()].contains(&t.at)
            }) else {
                return Some(false);
            };
            sides |= 1 << i;
        } else {
            return Some(false);
        }
    }
    Some(far && sides == 3)
}

// Read a complete band. A seam has two uses on this face. A real
// lateral trim, a hole or a split parallel rules out this construction.
fn other_end<'a>(
    face: Face<'a>,
    from: EdgeId,
    n: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(EdgeId, FaceId, &'a Circle)> {
    let mut end = None;
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        let mut fins = edge.fins();
        let (a, b) = (fins.next()?.face, fins.next()?.face);
        if fins.next().is_some() {
            return None;
        }
        if a == b {
            continue;
        }
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            return None;
        };
        if edge.start().id() != edge.end().id() || c.frame().z().as_vec().cross(n).length() > EPS {
            return None;
        }
        if edge.id() != from {
            if end.is_some() {
                return None;
            }
            let next = if a == face.id() { b } else { a };
            end = Some((edge.id(), next, c));
        }
    }
    end
}

/// The lands the caps pass.
struct Passed {
    /// Each with where it closed, on the parallel its cap and the cylinder behind it then
    /// share, and how far along its normal the cap had gone.
    lands: Lands,
    /// Whether a cap reaches the far end of the cylinder behind its land,
    /// or that end is no circle to read it by.
    beyond: bool,
}

/// The picked faces, to ask whether a face is one of them.
fn indexed(faces: &[FaceId], tick: &mut dyn FnMut() -> Option<()>) -> Option<BTreeSet<FaceId>> {
    let mut picks = BTreeSet::new();
    for &face in faces {
        tick()?;
        picks.insert(face);
    }
    Some(picks)
}

fn passed(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Passed> {
    let mut gone = BTreeMap::new();
    let mut beyond = false;
    let picks = indexed(faces, tick)?;
    for (i, &id) in faces.iter().enumerate() {
        tick()?;
        let cap = body.face(id)?;
        let (p, n) = crate::thin::outward_plane(cap)?;
        let target = target(request, i, id, p, n)?;
        if target.by.lo > 0. {
            continue;
        }
        for u in cap.uses() {
            tick()?;
            let edge = u.edge();
            let arc = if edge.start().id() == edge.end().id() {
                None
            } else if let EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = edge.shape()
            {
                Some(c)
            } else {
                continue;
            };
            let other = edge.fins().take(2).find(|f| f.face != id)?.face;
            let land = body.face(other)?;
            let Surface::Cone(cone) = land.surface() else {
                continue;
            };
            // Leave a band that cannot be read, or that the cap does not
            // reach: a tapered hole elsewhere on the lid is no obstacle.
            // The move itself refuses one that it would pass.
            if cone.frame().z().as_vec().cross(n).length() > EPS {
                continue;
            }
            let (rim, wall, ring, tips) = if arc.is_some() {
                let Some(s) = sector(body, land, id, edge.id(), n, tick) else {
                    continue;
                };
                // Another cap may move with this one. What bounds the
                // sector may not: it would not close where it is read.
                let [a, b] = &s.tips;
                let mut moves = false;
                for f in [other, s.wall, a.face, b.face, a.side, b.side] {
                    tick()?;
                    moves |= picks.contains(&f);
                }
                if moves {
                    continue;
                }
                (s.rim, s.wall, s.ring, Some(s.tips))
            } else {
                let Some((rim, wall, ring)) = other_end(land, edge.id(), n, tick) else {
                    continue;
                };
                (rim, wall, ring, None)
            };
            let q = ring.frame().origin();
            // Measure a translating sector from its own cap arc. The
            // plane's chart origin can be on the other side of a wide
            // cap, rounded independently of both parallels. For an
            // actual tilt keep the full height test in the target frame.
            let shifted;
            let (start, goal) = if let Some(c) = arc
                && target.normal() == n
            {
                let origin = c.frame().origin();
                shifted = Target {
                    at: origin,
                    out: n,
                    by: -target.under(p, Vec3::ZERO),
                };
                (origin, &shifted)
            } else {
                (p, &target)
            };
            let reach = (start - q).dot(n);
            let zone = body.resolution().zone().mm();
            let above = goal.above(ring);
            if !reach.is_finite() || reach <= zone || !above.is_finite() || above.hi > zone {
                continue;
            }
            let wall = body.face(wall)?;
            let Surface::Cylinder(c) = wall.surface() else {
                return None;
            };
            if c.frame().z().as_vec().cross(n).length() > EPS {
                return None;
            }
            // Subtracting transformed origins can lose one representable
            // step in the travel direction. Never use a modelling zone
            // of travel, or absorb a resolvable radial change on a steep cone.
            // The highest point of the asked plane over the circle decides: a
            // plane that may stop short of any of it leaves the band.
            let noise = contact_roundoff(q, n, c.radius().mm(), zone);
            if above.hi * cone.slope().abs().max(1.) > noise {
                continue;
            }
            if let Request::Supports(with) = request {
                let (_, asked) = with.get(i)?;
                let travel = n * (above.mid() - reach);
                if !super::parallel_target(body, cap.surface(), asked, travel) {
                    return None;
                }
            }
            let at = if let Some([a, b]) = tips {
                if !on_wall(wall, rim, [&a, &b], &target, zone, tick)? {
                    continue;
                }
                let at = a.at;
                for tip in [a, b] {
                    let p = tip.at;
                    let used = UsedUp {
                        face: tip.face,
                        at: [p.x, p.y, p.z].map(Mm::new),
                        // all three, so that it is said at their corner and not
                        // half way along the side
                        met: vec![id, tip.side, wall.id()],
                        asked: None,
                    };
                    gone.insert(tip.face, (used, reach));
                }
                at
            } else {
                beyond |= other_end(wall, rim, n, tick).is_none_or(|(_, _, stop)| {
                    let left = target.above(stop);
                    !left.is_finite() || left.lo <= zone
                });
                q + ring.frame().x().as_vec() * ring.radius().mm()
            };
            let used = UsedUp {
                face: other,
                at: [at.x, at.y, at.z].map(Mm::new),
                met: vec![id, wall.id()],
                asked: None,
            };
            gone.entry(other).or_insert((used, reach));
        }
    }
    (!gone.is_empty()).then_some(Passed {
        lands: gone,
        beyond,
    })
}

/// `body` without the lands that `faces` pass on the way; `None` where they
/// pass none, or, asked for those `beyond` alone, where no cap reaches the
/// far end of the cylinder behind its land.
pub(super) fn heal(
    body: &Brep,
    faces: &[FaceId],
    (request, beyond): (Request<'_>, bool),
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // A whole parallel is a loop. A stopped arc also needs the
    // two feet and the two side rails on the cap.
    if let [id] = faces
        && let Some(cap) = body.face(*id)
        && cap.loops().len() == 1
        && cap
            .loops()
            .next()
            .is_some_and(|ring| (2..5).contains(&ring.len()))
    {
        return Ok(None);
    }
    let Some(gone) = super::end::scan(cx, budget, |tick| passed(body, faces, request, tick))?
    else {
        return Ok(None);
    };
    if beyond && !gone.beyond {
        return Ok(None);
    }
    let gone = gone.lands;
    close(body, faces, gone, cx, budget)
}

type Lands = BTreeMap<FaceId, (UsedUp, f64)>;

fn close(
    body: &Brep,
    faces: &[FaceId],
    gone: Lands,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let ids: Vec<_> = gone.keys().copied().collect();
    let mut healed = super::stage(
        cx,
        budget,
        |cx| {
            scx_local::delete_picks_alone(body, &ids, cx).map_err(|e| match e {
                scx_local::LocalError::Stopped => OffsetError::Stopped,
                other => OffsetError::Local(other),
            })
        },
        |d| Some(&d.report),
    )?;
    // A private repair must leave the actual selected supports intact.
    let intact = super::end::scan(cx, budget, |tick| {
        let mut read = |n| (0..n).try_for_each(|_| tick()).ok_or(());
        let kept = healed.changes.faces.kept_index(&mut read).ok()?;
        for &id in faces {
            read(1).ok()?;
            if !kept.of(id).eq([id])
                || healed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
            {
                return Some(false);
            }
        }
        Some(true)
    })?;
    if intact != Some(true) {
        return Err(super::topology(faces));
    }
    cx.metered(budget, |cx| crate::join::gate_moved(&mut healed.body, cx))?;
    let zone = body.resolution().zone().mm();
    healed.report.closed = Closure::events(body, gone.into_values().collect(), zone);
    Ok(Some(healed.kind()))
}

// One representable step at a point on the far rail, projected
// along the travel direction. Shared by straight and circular lands.
pub(super) fn spacing(q: Point3, n: Vec3) -> f64 {
    let step = |t: f64| t.abs().next_up() - t.abs();
    step(q.x) * n.x.abs() + step(q.y) * n.y.abs() + step(q.z) * n.z.abs()
}

/// A coordinate step along the normal, or roundoff at the radius.
/// Cap it well below the modelling zone even at a distant origin.
pub(super) fn contact_roundoff(q: Point3, n: Vec3, radius: f64, zone: f64) -> f64 {
    (EPS * radius).max(spacing(q, n)).min(zone * 1e-4)
}

// A straight land between two supporting planes. The cap travels inward,
// exposing the wall when it reaches the opposite rail. Other trims can
// include the end of a round or a recess cutting across the land.
struct Cut {
    cap: FaceId,
    target: Target,
    origin: Point3,
    normal: Vec3,
}

impl Cut {
    // At every point in the stock, write the signed height over the new
    // cap as a B - c W + residual, where B and W are the heights over the
    // bevel and the wall. Both coefficients must be positive. The wedge
    // recovered by healing has B >= 0 and W <= 0, so a lower bound on
    // the affine residual proves that the cut takes the whole wedge.
    // Test the box corners to include drift along a nearly parallel rail.
    // `bounds` is the body's own box.
    fn clears(
        &self,
        (body, bounds): (&Brep, scx_num::extent3d::Extent3d),
        bevel: (Point3, Vec3),
        wall: (Point3, Vec3),
        (a, c): (f64, f64),
        q: Point3,
    ) -> bool {
        let n = self.target.normal();
        let noise = (EPS * bounds.max_length())
            .max(spacing(q, n))
            .min(body.resolution().zone().mm() * 1e-4);
        bounds.corners().into_iter().all(|p| {
            let r = self.target.under(p, Vec3::ZERO) - Ivl::from(a) * height(bevel, p, Vec3::ZERO)
                + Ivl::from(c) * height(wall, p, Vec3::ZERO);
            r.is_finite() && r.lo >= -noise * c.min(1.)
        })
    }

    /// `a` and `c` of [`Cut::clears`]: the asked plane's normal is `a` of the bevel's less `c` of the
    /// wall's. `None` where those two are too near parallel to say.
    fn shares(&self, b: Vec3, w: Vec3) -> Option<(f64, f64)> {
        let n = self.target.normal();
        let d = b.cross(w);
        let dd = d.dot(d);
        (dd > scx_local::TANGENT_ANGLE * scx_local::TANGENT_ANGLE)
            .then(|| (n.cross(w).dot(d) / dd, n.cross(b).dot(d) / dd))
    }

    fn land<'a>(
        &self,
        body: &'a Brep,
        edge: scx_brep::Edge<'_>,
        picks: &BTreeSet<FaceId>,
        stock: &mut Option<Faces<'a>>,
        tick: &mut dyn FnMut() -> Option<()>,
    ) -> Option<(FaceId, FaceId, Point3, f64)> {
        use crate::thin::outward_plane;
        use scx_curve::Curve;
        let straight = |e: scx_brep::Edge<'_>| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        };
        let convex = |e| {
            matches!(
                scx_bodyq::convex_mid(body, e, scx_local::TANGENT_ANGLE),
                Ok(scx_bodyq::Convexity::Convex)
            )
        };
        if !straight(edge) || edge.fins().len() != 2 {
            return None;
        }
        let id = edge.fins().find(|f| f.face != self.cap)?.face;
        let land = body.face(id)?;
        let bevel = outward_plane(land)?;
        if picks.contains(&id)
            || land.loops().len() != 1
            || self.normal.dot(bevel.1) <= scx_local::TANGENT_ANGLE
            || !convex(edge.id())
        {
            return None;
        }
        let axis = self.normal.cross(bevel.1).normalized()?.as_vec();
        let zone = body.resolution().zone().mm();
        let mut opposite: Option<(FaceId, FaceId, Point3, f64)> = None;
        let mut farthest = 0_f64;
        for u in land.uses() {
            tick()?;
            let e = u.edge();
            if e.fins().len() != 2 {
                return None;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            // The whole planar patch lies between its boundary extrema.
            // Endpoints alone miss the low point of a circular cut.
            let (lo, hi) =
                scx_curve::circle_gap::distance_range(curve, *interval, self.origin, self.normal)?;
            if !lo.is_finite() || !hi.is_finite() || hi > zone {
                return None;
            }
            farthest = farthest.max(-lo);
            let wall = e.fins().find(|f| f.face != id)?.face;
            if !matches!(curve, Curve::Line(_)) || wall == self.cap {
                continue;
            }
            let Some(plane) = outward_plane(body.face(wall)?) else {
                continue;
            };
            // Both rail directions come from their supports. A line
            // fitted through two distant rounded positions can tilt
            // even when the planes still meet along parallel lines.
            let along = bevel.1.cross(plane.1).normalized()?.as_vec();
            if along.cross(axis).length() > EPS {
                continue;
            }
            if picks.contains(&wall) || !convex(e.id()) {
                return None;
            }
            // The roof of a recess in the cap ends the bevel from below, along
            // the near rail. It is no wall that the cap will come to.
            let share @ (a, c) = self.shares(bevel.1, plane.1)?;
            if !(a > 0. && c > 0.) {
                continue;
            }
            // A recess or a step cuts the far side into several rails. The
            // cap has to pass each of them, and the deepest is the last.
            let q = curve.point(interval.mid());
            let reach = (self.origin - q).dot(self.normal);
            // A bevel no wider than the zone is passed like any other. Held to the
            // zone, one half of it could go and the other stay by their rounding.
            if reach <= 0. {
                return None;
            }
            // The body's boxes are read once, for the first bevel that comes so far.
            if stock.is_none() {
                let mut pay = |n: usize| (0..n).try_for_each(|_| tick()).ok_or(());
                *stock = Some(Faces::of(body, &mut pay).ok()?);
            }
            let bounds = stock.as_ref()?.bounds()?;
            if !self.clears((body, bounds), bevel, plane, share, q) {
                return None;
            }
            if opposite.is_none_or(|(.., other)| reach > other) {
                opposite = Some((id, wall, q, reach));
            }
        }
        let hit @ (_, _, q, reach) = opposite?;
        let noise = (EPS * reach.max(1.))
            .max(spacing(q, self.normal))
            .min(zone * 1e-4);
        (farthest <= reach + noise).then_some(hit)
    }
}

pub(super) fn flats(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    match request {
        Request::Supports(_) | Request::Motion(Motion::Translate(_)) => {}
        Request::Motion(Motion::Offset(d)) if d.mm() < 0. => {}
        Request::Motion(_) => return Ok(None),
    }
    let mut stock = None;
    let Some(lands) = super::end::scan(cx, budget, |tick| {
        let mut gone = Lands::new();
        let picks = indexed(faces, tick)?;
        for (i, &cap) in faces.iter().enumerate() {
            tick()?;
            let face = body.face(cap)?;
            let (origin, normal) = crate::thin::outward_plane(face)?;
            let target = target(request, i, cap, origin, normal)?;
            if target.under(origin, Vec3::ZERO).lo <= 0. {
                return None;
            }
            let cut = Cut {
                cap,
                target,
                origin,
                normal,
            };
            for u in face.uses() {
                tick()?;
                if let Some((id, wall, q, reach)) =
                    cut.land(body, u.edge(), &picks, &mut stock, tick)
                {
                    let used = UsedUp {
                        face: id,
                        at: [q.x, q.y, q.z].map(Mm::new),
                        met: vec![cap, wall],
                        asked: None,
                    };
                    if gone.insert(id, (used, reach)).is_some() {
                        return None;
                    }
                }
            }
        }
        // A connected set needs a construction for its shared corner.
        if gone.is_empty() {
            return None;
        }
        // Nor can the gap be closed where one face comes to it twice, as a wall
        // does on both sides of a bore through the rail. The move goes on with
        // all the lands in place there: none is taken away alone.
        for &id in gone.keys() {
            let mut round = BTreeSet::new();
            for u in body.face(id)?.uses() {
                tick()?;
                let other = u.edge().fins().find(|f| f.face != id)?.face;
                if gone.contains_key(&other) || !round.insert(other) {
                    return None;
                }
            }
        }
        Some(gone)
    })?
    else {
        return Ok(None);
    };
    // A move that goes from closing to closing (`crate::between`) takes these bevels
    // out in their turn, and with them one that closes only where the move ends.
    if let Some(asks) = super::levels(body, faces, request, budget, cx)?
        && super::walked(body, &asks, &mut Vec::new(), budget, cx)?
    {
        return Ok(None);
    }
    // Another face may stand where the gap would close, as a small round just
    // beside the end of a bevel does. The bevels stay in place there too. No two
    // of them touch, so each is asked for alone.
    let Some(stock) = stock else {
        return Ok(None);
    };
    let before = budget.used();
    let free = wedges_free(body, &stock, &lands, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    if !free.map_err(|e| OffsetError::of_spent(e.kind()).unwrap_or(OffsetError::Local(e)))? {
        return Ok(None);
    }
    close(body, faces, lands, cx, budget)
}

/// Whether nothing stands in the wedges that taking `lands` away fills for the time being, up to
/// where each one's cap and walls meet: neither a face that crosses one nor a solid within. The
/// cap may stop far short of that. One lookup of the body's faces serves them all; its work is
/// charged before it is done. A wedge that is not read counts as filled.
fn wedges_free(
    body: &Brep,
    faces: &Faces<'_>,
    lands: &Lands,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, scx_local::LocalError> {
    for (&id, (used, _)) in lands {
        let mut spent = None;
        let mut pay = |n| {
            let paid = scx_local::room::pay(n, budget, stop);
            paid.map_err(|e| spent = Some(e)).ok()
        };
        let cap = used.met.first();
        let wedge = cap.and_then(|&cap| Wedge::of(body, id, cap, &mut pay));
        if let Some(e) = spent {
            return Err(e);
        }
        let Some(w) = wedge else {
            return Ok(false);
        };
        if !faces.keep_clear(&w.corners, &w.axes, &w.own, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// What taking a flat bevel away fills, within the convex body over `corners`.
struct Wedge {
    corners: Vec<Point3>,
    axes: Vec<Vec3>,
    /// The bevel and the faces round it, which bound the wedge.
    own: BTreeSet<FaceId>,
}

impl Wedge {
    /// Between the bevel `id`, its cap and each wall along it, from end to end. A flat end runs on
    /// to where cap and wall meet. A ball, a ring or a bore square to the bevel ends the wedge
    /// somewhere on itself ([`Round::ends`]). `None` for any other end.
    /// Two units for each edge of the bevel, and one for each wall, once and again at each end and
    /// for each ball, ring or bore.
    fn of(
        body: &Brep,
        id: FaceId,
        cap: FaceId,
        pay: &mut dyn FnMut(usize) -> Option<()>,
    ) -> Option<Self> {
        use crate::thin::outward_plane;
        let land = body.face(id)?;
        let bevel = outward_plane(land)?;
        let top = outward_plane(body.face(cap)?)?;
        let axis = top.1.cross(bevel.1).normalized()?.as_vec();
        pay(land.loops().len())?;
        pay(2 * land.loops().map(scx_brep::Loop::len).sum::<usize>())?;
        let mut own = BTreeSet::from([id, cap]);
        let mut corners: Vec<Point3> = land.uses().map(|u| u.start().point()).collect();
        let from = *corners.first()?;
        let over = along(land, from, axis);
        let mut axes = vec![axis, bevel.1, top.1];
        let (mut walls, mut ends, mut rounds) = (Vec::new(), Vec::new(), Vec::new());
        for u in land.uses() {
            let next = u.edge().fins().find(|f| f.face != id)?.face;
            if !own.insert(next) {
                continue;
            }
            let face = body.face(next)?;
            if let Some(plane) = outward_plane(face) {
                axes.push(plane.1);
                if plane.1.dot(axis).abs() > scx_local::TANGENT_ANGLE {
                    ends.push(plane);
                } else if plane.1.cross(top.1).length() > scx_local::TANGENT_ANGLE {
                    walls.push(plane);
                }
                continue;
            }
            let (at, far, kind) = match face.surface() {
                Surface::Sphere(s) => (s.frame().origin(), s.radius().mm(), Kind::Ball),
                Surface::Torus(t) => {
                    let far = t.major().mm() + t.minor().mm();
                    (t.frame().origin(), far, Kind::Ring)
                }
                Surface::Cylinder(c) if c.frame().z().as_vec().dot(axis).abs() <= EPS => {
                    let along = Kind::Bore(c.frame().z().as_vec());
                    (c.frame().origin(), c.radius().mm(), along)
                }
                _ => return None,
            };
            rounds.push(Round { at, far, kind });
        }
        if !rounds.is_empty() {
            // Where the lines that the cap, the bevel and each wall meet in pass `from`: all of the
            // wedge lies between them.
            pay(1 + walls.len())?;
            let here = (from, axis);
            let mut lines = vec![scx_local::room::meet(top, bevel, here)?];
            for &wall in &walls {
                lines.push(scx_local::room::meet(wall, bevel, here)?);
                lines.push(scx_local::room::meet(top, wall, here)?);
            }
            // The bevel's rim is where its edges say to their accuracy.
            let off = land.rim_accuracy().map_or(0., |a| a.length().mm());
            for round in &rounds {
                pay(1 + walls.len())?;
                let [near, last] =
                    round.ends(here, &lines, over, off, body.resolution().zone().mm());
                ends.extend([near, last].map(|h| (from + axis * h, axis)));
            }
        }
        for &end in &ends {
            pay(1 + walls.len())?;
            corners.push(scx_local::room::meet(top, bevel, end)?);
            for &wall in &walls {
                corners.push(scx_local::room::meet(wall, bevel, end)?);
                corners.push(scx_local::room::meet(top, wall, end)?);
            }
        }
        for wall in &walls {
            axes.push(wall.1.cross(axis));
        }
        axes.extend([bevel.1.cross(axis), top.1.cross(axis)]);
        Some(Self { corners, axes, own })
    }
}

/// How far the flat face `land` reaches along `axis` from `from`, all of its edges and not their
/// ends alone; `None` where one is not read.
fn along(land: Face<'_>, from: Point3, axis: Vec3) -> Option<Extent1d> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for u in land.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let (a, b) = scx_curve::circle_gap::distance_range(curve, *interval, from, axis)?;
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        (lo, hi) = (lo.min(a), hi.max(b));
    }
    Extent1d::new(lo, hi)
}

/// A round face that ends a bevel: no point of it is farther than `far` along the bevel from its
/// middle there.
struct Round {
    at: Point3,
    far: f64,
    kind: Kind,
}

enum Kind {
    Ball,
    Ring,
    /// Along this unit vector, square to the bevel.
    Bore(Vec3),
}

impl Round {
    /// Between which heights along `axis` from `from` it ends the wedge whose edges run along
    /// `axis` through `lines`, points level with `from`: between its two extremes, or between one
    /// of them and its middle.
    ///
    /// The half is enough where the bevel, which reaches `over`, lies on that side of the middle
    /// and each of the wedge's lines goes through the ball or bore. How far off the middle a line
    /// along `axis` passes is a convex function of where it goes, so every line in the wedge goes
    /// through it too, and between the two places where it does lies the middle. The end that runs on
    /// from the bevel's own, on its side, stays there until cap and wall meet.
    ///
    /// The middle of a bore not quite square to the bevel moves along it: it is taken over the
    /// whole wedge, wherever on its axis the bore is said from. `off` is how far the bevel's rim may
    /// be from its edges, `zone` the body's.
    fn ends(
        &self,
        (from, axis): (Point3, Vec3),
        lines: &[Point3],
        over: Option<Extent1d>,
        off: f64,
        zone: f64,
    ) -> [f64; 2] {
        let to = self.at - from;
        let size = [from, self.at]
            .iter()
            .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
            .fold(self.far, f64::max);
        let noise = off + scx_num::tol::rounding_of_copies(size).mm();
        let mid = to.dot(axis);
        let (mut lo, mut hi) = (mid, mid);
        let mut through = !matches!(self.kind, Kind::Ring);
        if let Kind::Bore(z) = self.kind {
            (lo, hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &p in lines {
                let here = mid + (p - self.at).dot(z) * z.dot(axis);
                (lo, hi) = (lo.min(here), hi.max(here));
            }
        }
        (lo, hi) = (lo - noise, hi + noise);
        for &p in lines {
            let d = p - self.at;
            let aside = match self.kind {
                Kind::Bore(z) => d.dot(axis.cross(z)).abs(),
                _ => (d - axis * d.dot(axis)).length(),
            };
            through &= aside + noise + zone <= self.far;
        }
        let half = |on: bool| through && on;
        [
            if half(over.is_some_and(|o| o.min() >= hi)) {
                lo
            } else {
                lo - self.far
            },
            if half(over.is_some_and(|o| o.max() <= lo)) {
                hi
            } else {
                hi + self.far
            },
        ]
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    /// `n` bars side by side, each with a bevel of 1 between its end x = 10 and its top, and a
    /// small block in the corner before the bevel of the bar `blocked`; the ends.
    fn bars(n: usize, blocked: Option<usize>) -> (Brep, Vec<FaceId>) {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut all: Option<Brep> = None;
        let mut add = |b: Brep, cx: &mut Cx<'_>| {
            all = Some(match all.take() {
                Some(a) => boolean(&a, &b, BooleanOp::Union, cx).unwrap().body,
                None => b,
            });
        };
        let section = [[0., 0.], [10., 0.], [10., 9.], [9., 10.], [0., 10.]];
        let mut loops = vec![(0..5).collect::<Vec<_>>(), (5..10).rev().collect()];
        loops.extend((0..5).map(|i| vec![i, i + 5, (i + 1) % 5 + 5, (i + 1) % 5]));
        for i in 0..n {
            let y = 30. * i as f64;
            let points: Vec<Point3> = [y, y + 20.]
                .iter()
                .flat_map(|&y| section.map(|[x, z]| Point3::new(x, y, z)))
                .collect();
            add(scx_make::polyhedron(&points, &loops, cx).unwrap().body, cx);
            if blocked == Some(i) {
                let at = Frame::new(Point3::new(9.7, y + 5., 9.7), Vec3::Z, Vec3::X).unwrap();
                let size = [0.2; 3].map(Length::from_mm);
                add(scx_make::block(&at, size, cx).unwrap().body, cx);
            }
        }
        // Something round far off: a body of flat faces alone goes from closing to closing instead.
        let at = Frame::new(Point3::new(-50., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let (radius, height) = (Length::from_mm(1.), Length::from_mm(5.));
        add(
            scx_make::cylinder(&at, radius, height, cx).unwrap().body,
            cx,
        );
        let b = all.unwrap();
        let ends = b.faces().filter(|f| {
            f.outward_flat()
                .is_some_and(|(o, n)| n.x > 0.99 && (o.x - 10.).abs() < 1e-9)
        });
        let ends = ends.map(Face::id).collect();
        (b, ends)
    }

    fn read_flats(
        b: &Brep,
        ends: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, ErrorKind> {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let request = Request::Motion(Motion::Offset(Length::from_mm(-1.4)));
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let made = flats(b, ends, request, cx, budget);
        made.map(|m| m.is_some()).map_err(|e| e.kind())
    }

    /// What asking for the walk from closing to closing costs, which reads every pick for each
    /// bevel.
    fn walk(b: &Brep, ends: &[FaceId]) -> u64 {
        let doc = Document::default();
        let asks: Vec<_> = ends.iter().map(|&f| (f, Length::from_mm(-1.4))).collect();
        let mut budget = Budget::unlimited();
        let cx = &mut PlainCx::new();
        let taken = crate::direct::walked(b, &asks, &mut Vec::new(), &mut budget, &mut cx.cx(&doc))
            .unwrap();
        assert!(!taken);
        budget.used()
    }

    /// What stands in the corner of one bevel of many is found wherever it is, for work that
    /// but for [`walk`] grows as the bars do, and each limit under that work and a stop end the search.
    #[test]
    fn many_bevels_are_asked_for_room_in_one_pass() {
        let go = Stop::new();
        let work = |n: usize, blocked| {
            let (b, ends) = bars(n, blocked);
            assert_eq!(ends.len(), n);
            let mut budget = Budget::unlimited();
            let taken = read_flats(&b, &ends, &mut budget, &go).unwrap();
            assert_eq!(taken, blocked.is_none(), "{n} {blocked:?}");
            (budget.used(), b, ends)
        };
        work(3, None);
        for at in 0..3 {
            work(3, Some(at));
        }
        // The block is found last: its bar's bevel is the last one read.
        let [two, four, eight] = [2, 4, 8].map(|n| {
            let (used, b, ends) = work(n, Some(n - 1));
            used - walk(&b, &ends)
        });
        // Linear, but for a candidate or two that the tree of boxes brings in another order.
        let off = (eight - four).abs_diff(2 * (four - two));
        assert!(off <= 4, "{two} {four} {eight}");
        let (used, b, ends) = work(4, Some(3));
        for limit in 0..used {
            let got = read_flats(&b, &ends, &mut Budget::new(limit), &go);
            assert_eq!(got, Err(ErrorKind::Exhausted), "{limit} of {used}");
        }
        assert_eq!(
            read_flats(&b, &ends, &mut Budget::new(used), &go),
            Ok(false)
        );
        let stopped = Stop::new();
        stopped.set();
        let got = read_flats(&b, &ends, &mut Budget::unlimited(), &stopped);
        assert_eq!(got, Err(ErrorKind::Cancelled));
    }

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let [x, y, z] = at;
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    fn joined(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
        boolean(a, b, op, cx).unwrap().body
    }

    /// A bar along Y from y = 0.3 with a bevel 1.6 wide, and a ball of 1 about (_, 0, _) on the bevel's
    /// middle line over its end. The bevel meets the ball at y = 0.6 on both rails and runs round
    /// between them to y = -1: its corners alone all lie before the middle.
    #[test]
    fn a_bevel_that_runs_round_a_ball_reaches_past_its_corners() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let leg = 1.6 / 2_f64.sqrt();
        let c = 10. - 0.5 * leg;
        let bar = block([0., 0.3, 0.], [10., 9.7, 10.], cx);
        let n = Vec3::new(1., 0., 1.).normalized().unwrap().as_vec();
        // The ball's seam comes to the bevel's plane within the bar: no corner on the arc.
        let at = Frame::new(Point3::new(c, 0., c), n, Vec3::Y).unwrap();
        let ball = scx_make::sphere(&at, Length::from_mm(1.), cx).unwrap().body;
        let whole = joined(&bar, &ball, BooleanOp::Union, cx);
        let over = Frame::new(Point3::new(c, -20., c) - n.cross(Vec3::Y) * 20., n, Vec3::Y);
        let size = [40.; 3].map(Length::from_mm);
        let tool = scx_make::block(&over.unwrap(), size, cx).unwrap().body;
        let b = joined(&whole, &tool, BooleanOp::Subtract, cx);
        let flat = |m: Vec3| {
            let on = |f: &Face<'_>| {
                f.outward_flat()
                    .is_some_and(|(_, o)| (o - m).length() < 1e-9)
            };
            b.faces().find(on).unwrap().id()
        };
        let (land, cap) = (flat(n), flat(Vec3::X));
        assert!(
            b.face(land)
                .unwrap()
                .uses()
                .all(|u| u.start().point().y > 0.59)
        );
        let w = Wedge::of(&b, land, cap, &mut |_| Some(())).unwrap();
        let least = w.corners.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
        assert!(least <= -1. && least > -1.001, "{least}");
    }

    /// One bore across a bevel along X, said from its place there and from 1e15 off along an axis
    /// 1e-14 from square, where its frame stands at x = 10. What stands where it ends the wedge is
    /// found from either.
    #[test]
    fn a_bore_ends_a_wedge_where_it_is_and_not_where_its_frame_stands() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let from = Point3::new(5., 0., 0.);
        let lines = [from, from + Vec3::Y * 0.5, from + Vec3::Z * 0.5];
        let over = Extent1d::new(-4.1, 5.);
        let small = |cx: &mut Cx<'_>| block([0.2, 0.1, 0.1], [0.4, 0.1, 0.1], cx);
        let past = block([30.; 3], [1.; 3], cx);
        let solid = joined(&past, &small(cx), BooleanOp::Union, cx);
        let slot = block([0.2, 0.1, 0.1], [0.4, 0.1, 9.], cx);
        let stock = block([-20., -5., -5.], [40., 10., 10.], cx);
        let pocket = joined(&stock, &slot, BooleanOp::Subtract, cx);
        let clear = |b: &Brep, [near, last]: [f64; 2]| {
            let corners: Vec<_> = lines
                .iter()
                .flat_map(|&p| [near, last].map(|h| p + Vec3::X * h))
                .collect();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let faces = Faces::of(b, &mut |_| Ok::<(), ()>(())).unwrap();
            let axes = [Vec3::X, Vec3::Y, Vec3::Z];
            faces
                .keep_clear(&corners, &axes, &BTreeSet::new(), &mut budget, &stop)
                .unwrap()
        };
        let z = Vec3::new(1e-14, 0., 1.);
        for at in [Point3::ORIGIN, Point3::new(10., 0., 1e15)] {
            let kind = Kind::Bore(z);
            let round = Round { at, far: 1., kind };
            let ends = round.ends((from, Vec3::X), &lines, over, 0., 1e-5);
            assert!(ends[0] <= -5. && ends[1] >= -4., "{at:?} {ends:?}");
            assert!(!clear(&solid, ends) && !clear(&pocket, ends), "{at:?}");
        }
        // Where the far frame stands there is nothing.
        assert!(clear(&solid, [4., 6.]) && clear(&pocket, [4., 6.]));
        // From near by the half before the middle is enough; a bore that a line of the wedge
        // passes by has no such half.
        for (far, least) in [(1., -5.), (0.4, -5.4)] {
            let kind = Kind::Bore(z);
            let at = Point3::ORIGIN;
            let round = Round { at, far, kind };
            let ends = round.ends((from, Vec3::X), &lines, over, 0., 1e-5);
            assert!((ends[0] - least).abs() < 1e-9, "{far} {ends:?}");
        }
    }

    /// A face of many sides far from every bevel is read for its box all the same. Its sides are
    /// asked for before that, and a refusal or a stop at any time ends the reading there.
    #[test]
    fn a_far_face_of_many_sides_is_paid_for_before_it_is_read() {
        const SIDES: usize = 3000;
        let (bar, ends) = bars(1, None);
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let points: Vec<Point3> = [0., 5.]
            .iter()
            .flat_map(|&z| {
                (0..SIDES).map(move |i| {
                    let (s, c) =
                        scx_num::fmath::sin_cos(std::f64::consts::TAU * i as f64 / SIDES as f64);
                    Point3::new(-500. + 100. * c, 100. * s, z)
                })
            })
            .collect();
        let mut loops = vec![
            (0..SIDES).rev().collect::<Vec<_>>(),
            (SIDES..2 * SIDES).collect(),
        ];
        loops.extend((0..SIDES).map(|i| {
            let j = (i + 1) % SIDES;
            vec![i, j, j + SIDES, i + SIDES]
        }));
        let cx = &mut pc.cx(&doc);
        let far = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
        let b = joined(&bar, &far, BooleanOp::Union, cx);
        let ends: Vec<_> = ends
            .iter()
            .map(|&e| {
                let (o, n) = bar.face(e).unwrap().outward_flat().unwrap();
                let same = |f: &Face<'_>| {
                    f.outward_flat().is_some_and(|(p, m)| {
                        (m - n).length() < 1e-9 && (p - o).dot(n).abs() < 1e-9
                    })
                };
                let near = |f: &Face<'_>| f.uses().all(|u| u.start().point().x > -400.);
                b.faces().find(|f| near(f) && same(f)).unwrap().id()
            })
            .collect();
        let read = |limit: usize| {
            let mut asked = Vec::new();
            let got = Faces::of(&b, &mut |n| {
                asked.push(n);
                if asked.len() > limit { Err(()) } else { Ok(()) }
            });
            (got.is_ok(), asked)
        };
        let (done, asked) = read(usize::MAX);
        assert!(done && asked.iter().filter(|&&n| n == SIDES).count() >= 2);
        assert!(asked.iter().sum::<usize>() >= 2 * 6 * SIDES);
        for limit in [0, 1, 5, asked.len() / 2, asked.len() - 1] {
            assert_eq!(read(limit), (false, asked[..=limit].to_vec()));
        }
        let go = Stop::new();
        let mut budget = Budget::unlimited();
        assert_eq!(read_flats(&b, &ends, &mut budget, &go), Ok(true));
        let used = budget.used();
        for limit in [0, 100, SIDES as u64, 6 * SIDES as u64, used / 2, used - 1] {
            let got = read_flats(&b, &ends, &mut Budget::new(limit), &go);
            assert_eq!(got, Err(ErrorKind::Exhausted), "{limit} of {used}");
        }
        let stopped = Stop::new();
        stopped.set();
        let got = read_flats(&b, &ends, &mut Budget::unlimited(), &stopped);
        assert_eq!(got, Err(ErrorKind::Cancelled));
    }
}

#[cfg(test)]
mod arc_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_blend::{BlendAsk, Size};
    use scx_brep::{Document, op::PlainCx};
    use scx_num::budget::Budget;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    /// `n` blocks side by side, each with one upright edge rounded and the round part of its
    /// bottom edge chamfered; and their bottoms.
    fn pieces(n: u32, doc: Document) -> (Brep, Vec<FaceId>) {
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let mut all: Option<Brep> = None;
        for i in 0..n {
            let at = Point3::new(10. * f64::from(i), 0., 0.);
            let place = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let block = scx_make::block(&place, [mm(4.); 3], cx).unwrap().body;
            let upright = block
                .edges()
                .find(|e| (e.start().point().z - e.end().point().z).abs() > 3.)
                .unwrap()
                .id();
            let blend = |b: &Brep, edge, size, section, cx: &mut Cx<'_>| {
                let edges = vec![edge];
                let ask = BlendAsk {
                    edges,
                    size,
                    section,
                };
                scx_blend::blend(b, &[ask], cx).unwrap().done.body
            };
            let circle = scx_surface::blend::Section::Circle;
            let b = blend(&block, upright, Size::Radius(mm(1.)), circle, cx);
            let arc = b
                .edges()
                .find(|e| {
                    let line = super::super::step_bevel::line(*e);
                    !line && e.start().point().z.abs() < 1e-9
                })
                .unwrap()
                .id();
            let size = Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.25)));
            let b = blend(&b, arc, size, scx_surface::blend::Section::Chord, cx);
            all = Some(match all {
                None => b,
                Some(before) => {
                    let mut draft = before.edit();
                    draft.append(&b).unwrap();
                    draft.finish(&doc).unwrap().0
                }
            });
        }
        let all = all.unwrap();
        let caps: Vec<_> = all
            .faces()
            .filter(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
            .map(Face::id)
            .collect();
        assert_eq!(u32::try_from(caps.len()), Ok(n));
        (all, caps)
    }

    /// Whether a sector's faces are picked is asked of one index: each cap more costs what the
    /// first did. A grant may run out and a stop may come at any unit.
    #[test]
    fn many_caps_on_arcs_are_read_at_one_cost_each() {
        let doc = Document::default();
        let request = Request::Motion(Motion::Offset(Length::from_mm(-0.3)));
        let read = |n: u32| {
            let (b, caps) = pieces(n, doc);
            let mut asked = 0_u32;
            let mut tick = || {
                asked += 1;
                Some(())
            };
            let gone = passed(&b, &caps, request, &mut tick).unwrap();
            assert_eq!(gone.lands.len(), 3 * caps.len());
            asked
        };
        let one = read(1);
        for n in [2, 4, 8] {
            assert_eq!(read(n), n * one);
        }
        let (b, caps) = pieces(3, doc);
        for last in 0..3 * one {
            let mut budget = Budget::new(last.into());
            let mut pc = PlainCx::new();
            let got = heal(&b, &caps, (request, false), &mut pc.cx(&doc), &mut budget);
            assert!(matches!(got, Err(OffsetError::Exhausted)), "{last}");
            assert_eq!(budget.used(), pc.charged());
        }
        for last in 1..=3 * one {
            let (mut pc, mut budget) = (PlainCx::new(), Budget::unlimited());
            let cx = &mut pc.cx(&doc);
            let stop = cx.stop;
            let mut asked = 0;
            let got = super::super::end::scan(cx, &mut budget, |tick| {
                passed(&b, &caps, request, &mut || {
                    asked += 1;
                    if asked == last {
                        stop.set();
                    }
                    tick()
                })
            });
            assert!(matches!(got, Err(OffsetError::Stopped)), "{last}");
            assert_eq!(budget.used(), u64::from(last) - 1);
        }
    }
}
