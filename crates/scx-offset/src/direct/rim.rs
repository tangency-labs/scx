// Written for solidcorex. Apache-2.0.
//! A cap can travel off the narrow end of a conical land and onto
//! the cylinder behind it. At the shared parallel the cone has no
//! area left. Remove it before asking for the move, which then goes on
//! as it would on the post with a sharp end, however far: also past the
//! cylinder's own far end (row PF7789).
//! A receding plane can likewise use up a flat bevel at its far rail.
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
            if edge.start().id() != edge.end().id() {
                continue;
            }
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
            let Some((rim, wall, ring)) = other_end(land, edge.id(), n, tick) else {
                continue;
            };
            let q = ring.frame().origin();
            let reach = (p - q).dot(n);
            let zone = body.resolution().zone().mm();
            let above = target.above(ring);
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
            let space = spacing(q, n);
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
            beyond |= other_end(wall, rim, n, tick).is_none_or(|(_, _, stop)| {
                let left = target.above(stop);
                !left.is_finite() || left.lo <= zone
            });
            let at = q + ring.frame().x().as_vec() * ring.radius().mm();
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
    // Every qualifying parallel is a whole loop on its cap. A single
    // polygonal loop rules this out without scanning any of its edges.
    if let [id] = faces
        && let Some(cap) = body.face(*id)
        && cap.loops().len() == 1
        && cap.loops().next().is_some_and(|ring| ring.len() != 1)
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

// One representable step at a point on the far rail, projected
// along the travel direction. Shared by straight and circular lands.
fn spacing(q: Point3, n: Vec3) -> f64 {
    let step = |t: f64| t.abs().next_up() - t.abs();
    step(q.x) * n.x.abs() + step(q.y) * n.y.abs() + step(q.z) * n.z.abs()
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
    fn clears(&self, body: &Brep, bevel: (Point3, Vec3), wall: (Point3, Vec3), q: Point3) -> bool {
        let n = self.target.normal();
        let (b, w) = (bevel.1, wall.1);
        let d = b.cross(w);
        let dd = d.dot(d);
        if dd <= scx_local::TANGENT_ANGLE * scx_local::TANGENT_ANGLE {
            return false;
        }
        let a = n.cross(w).dot(d) / dd;
        let c = n.cross(b).dot(d) / dd;
        if !(a > 0. && c > 0.) {
            return false;
        }
        let Some(bounds) = body.bounding_box() else {
            return false;
        };
        let noise = (EPS * bounds.max_length())
            .max(spacing(q, n))
            .min(body.resolution().zone().mm() * 1e-4);
        bounds.corners().into_iter().all(|p| {
            let r = self.target.under(p, Vec3::ZERO) - Ivl::from(a) * height(bevel, p, Vec3::ZERO)
                + Ivl::from(c) * height(wall, p, Vec3::ZERO);
            r.is_finite() && r.lo >= -noise * c.min(1.)
        })
    }

    fn land(
        &self,
        body: &Brep,
        edge: scx_brep::Edge<'_>,
        picks: &std::collections::BTreeSet<FaceId>,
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
        let mut opposite = None;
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
            if !matches!(curve, Curve::Line(_)) || e.id() == edge.id() {
                continue;
            }
            let wall = e.fins().find(|f| f.face != id)?.face;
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
            let q = curve.point(interval.mid());
            let reach = (self.origin - q).dot(self.normal);
            if opposite.is_some()
                || picks.contains(&wall)
                || reach <= zone
                || !convex(e.id())
                || !self.clears(body, bevel, plane, q)
            {
                return None;
            }
            opposite = Some((id, wall, q, reach));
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
    let Some(lands) = super::end::scan(cx, budget, |tick| {
        let mut gone = Lands::new();
        let mut picks = std::collections::BTreeSet::new();
        for &face in faces {
            tick()?;
            picks.insert(face);
        }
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
                if let Some((id, wall, q, reach)) = cut.land(body, u.edge(), &picks, tick) {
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
        for &id in gone.keys() {
            for u in body.face(id)?.uses() {
                tick()?;
                if u.edge()
                    .fins()
                    .any(|f| f.face != id && gone.contains_key(&f.face))
                {
                    return None;
                }
            }
        }
        Some(gone)
    })?
    else {
        return Ok(None);
    };
    close(body, faces, lands, cx, budget)
}
