// Written for solidcorex. Apache-2.0.
//! A cap can travel off the narrow end of a conical land and onto
//! the cylinder behind it. At the shared parallel the cone has no
//! area left. Remove it before asking for the move, which then goes on
//! as it would on the post with a sharp end, however far: also past the
//! cylinder's own far end (row PF7789). A stopped arc is handled
//! only while its cylindrical wall continues beyond the target.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::Circle;
use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use std::collections::BTreeMap;

const EPS: f64 = 64. * f64::EPSILON;

/// The plane a cap is asked to go to: through `at` pushed `by` along `out`, which points
/// away from the material as the cap's own normal does.
pub(super) struct Target {
    at: Point3,
    out: Vec3,
    by: Ivl,
}

/// `a . b`, rounded outward.
fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let ([x, y, z], [u, v, w]) = (a, b);
    x * u + y * v + z * w
}

/// `a - b`, rounded outward.
fn apart(a: [f64; 3], b: [f64; 3]) -> [Ivl; 3] {
    let gap = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    [gap(a[0], b[0]), gap(a[1], b[1]), gap(a[2], b[2])]
}

fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn exact(v: Vec3) -> [Ivl; 3] {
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
    lands: BTreeMap<FaceId, (UsedUp, f64)>,
    /// Whether a cap reaches the far end of the cylinder behind its land,
    /// or that end is no circle to read it by.
    beyond: bool,
}

fn passed(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Passed> {
    let mut gone = BTreeMap::new();
    let mut beyond = false;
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
                && faces.len() == 1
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
            let step = |t: f64| t.abs().next_up() - t.abs();
            let space = step(q.x) * n.x.abs() + step(q.y) * n.y.abs() + step(q.z) * n.z.abs();
            let noise = (EPS * c.radius().mm()).max(space).min(zone * 1e-4);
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
                        met: vec![id, tip.side],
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
    for &id in faces {
        if healed.changes.faces.kept(id) != [id]
            || healed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
        {
            return Err(super::topology(faces));
        }
    }
    cx.metered(budget, |cx| crate::join::gate_moved(&mut healed.body, cx))?;
    let zone = body.resolution().zone().mm();
    healed.report.closed = Closure::events(body, gone.into_values().collect(), zone);
    Ok(Some(healed.kind()))
}
