// Written for solidcorex. Apache-2.0.
//! Return a bevel or a straight end across a round recess. The extra
//! material is a trapezoidal prism between the stationary sides,
//! less the recess. At the intersection of the sides it becomes a
//! triangular prism and the bevel disappears (row PF6506: also where
//! the recess lies wholly inside it, a ring in the bevel). A bevel
//! clear of any recess is not read here: `super::vanish` closes it at
//! its ridge, and short of that it is the local edit's.
use super::end::flat::travel;
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{FaceSide, Origin, Origins};
use scx_num::{frame::Frame, interval::Ivl, units::Length, vector2d::Point2, vector3d::Point3};
use scx_planar::{Region, Segment};

const EPS: f64 = 128. * f64::EPSILON;
enum Tool {
    Ball(Frame, Length),
    Bore(Frame, Length, Length),
}

struct Patch {
    frame: Frame,
    span: scx_make::Span,
    boundary: Vec<Segment>,
    tool: Tool,
    /// Where the bevel closes, if it does.
    closed: Option<(UsedUp, f64)>,
}

/// The rounding allowed for at a ridge: how far short of `limit` it can lie when every stored
/// number of the moving plane `(p, n)` and of the two `sides` was rounded once, each on its
/// own. It does not know which planes were meant. A coordinate rounded once lies between the
/// neighbours of the double it gave, a normal's component within half an epsilon of it. A
/// normal is off over the whole way from its plane's own origin. `y` only names the direction
/// across.
fn ridge_error(limit: f64, (p, n): (Point3, Vec3), sides: [(Point3, Vec3); 2], y: Vec3) -> f64 {
    let half = f64::EPSILON / 2.;
    let at = |q: Point3| [q.x, q.y, q.z].map(|c| Ivl::outward_ulp(c, c));
    let unit = |v: Vec3| [v.x, v.y, v.z].map(|c| Ivl::outward_ulp(c - half, c + half));
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (p, n) = (at(p), unit(n));
    let [left, right] = sides.map(|(q, v)| {
        let (q, v) = (at(q), unit(v));
        let t = dot(v, [y.x, y.y, y.z].map(Ivl::from));
        let off = dot([q[0] - p[0], q[1] - p[1], q[2] - p[2]], v);
        (off / t, dot(v, n) / t)
    });
    limit - ((right.0 - left.0) / (right.1 - left.1)).lo
}

/// Allow just roundoff at contact, `error` of it in the ridge's place. Bound the displacement
/// along either rail and the remaining width, even on very oblique sides.
fn closes_at(d: f64, (limit, error): (f64, f64), da: f64, dc: f64, zone: f64) -> bool {
    let speed = scx_num::fmath::hypot(da.abs().max(dc.abs()), 1.).max(da - dc);
    d >= limit || (limit - d <= error && (limit - d) * speed <= zone * 1e-6)
}

/// Whether point `q` of the sphere of recess `g` is where the recess opens through a wall, so
/// off its face: in front of a plane whose whole circle on the sphere bounds `g`. The
/// face, in the material behind that wall, has none of the sphere in front of it. Then the
/// face reaches farthest toward `q` on its boundary.
fn opens_at(
    b: &Brep,
    g: scx_brep::Face<'_>,
    q: Point3,
    zone: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let Surface::Sphere(s) = g.surface() else {
        return Some(false);
    };
    if g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
        return Some(false);
    }
    // The arcs of each wall's circle on the ball: whole when they go once round.
    let mut round = std::collections::BTreeMap::new();
    for u in g.uses() {
        tick()?;
        let e = u.edge();
        if let scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(_),
            interval,
        } = e.shape()
            && let Some(wall) = e.fins().map(|f| f.face).find(|&f| f != g.id())
        {
            *round.entry(wall).or_insert(0.) += interval.max() - interval.min();
        }
    }
    for (wall, arc) in round {
        tick()?;
        if arc >= core::f64::consts::TAU * (1. - EPS)
            && b.face(wall)
                .and_then(outward_plane)
                .is_some_and(|(at, v)| (q - at).dot(v) > zone)
        {
            return Some(true);
        }
    }
    Some(false)
}

/// Whether the solid lies outside the round face `g`, whose normal points away from its
/// axis or centre where `sense` is positive.
fn hollow(g: scx_brep::Face<'_>, sense: f64) -> bool {
    g.shell(FaceSide::Front).region().is_solid() == (sense > 0.)
}

fn circular(e: scx_brep::Edge<'_>) -> bool {
    matches!(
        e.shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(_),
            ..
        }
    )
}

fn plan(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Patch> {
    let zone = b.resolution().zone().mm();
    let face = b.face(id)?;
    // A recess wholly inside the bevel leaves a ring in it. Its other
    // boundary is one loop.
    let mut outside = false;
    for lp in face.loops() {
        tick()?;
        let mut ring = true;
        for u in lp.uses() {
            tick()?;
            if u.edge().fins().any(|f| {
                f.face != id
                    && !matches!(
                        b.face(f.face).map(scx_brep::Face::surface),
                        Some(Surface::Sphere(_))
                    )
            }) {
                ring = false;
                break;
            }
        }
        if !ring && core::mem::replace(&mut outside, true) {
            return None;
        }
    }
    if !outside {
        return None;
    }
    let mut circle = false;
    let mut ball = None;
    let mut bore = None;
    let mut sides = Vec::new();
    let mut caps = Vec::new();
    let mut local = std::collections::BTreeSet::from([id]);
    for u in face.uses() {
        tick()?;
        let e = u.edge();
        circle |= circular(e);
        let w = e.fins().find(|f| f.face != id)?.face;
        if !local.insert(w) {
            continue;
        }
        let g = b.face(w)?;
        if let Surface::Sphere(s) = g.surface() {
            if ball.is_some() || !hollow(g, s.sense().sign()) {
                return None;
            }
            ball = Some((*s.frame(), s.radius()));
            continue;
        }
        if let Surface::Cylinder(c) = g.surface() {
            if bore.is_some() || !hollow(g, c.sense().sign()) {
                return None;
            }
            bore = Some((g, *c.frame(), c.radius()));
            continue;
        }
        let (a, v) = outward_plane(g)?;
        let c = v.dot(n);
        if c.abs() <= EPS {
            caps.push((a, v, w));
        } else if c > EPS && v.cross(n).length() > EPS {
            sides.push((a, v, w));
        } else {
            return None;
        }
    }
    // A bore whose rim just touches a rail shares that point with
    // the bevel and no edge.
    let touched = ball.is_none() && bore.is_none();
    if touched {
        for u in face.uses() {
            for e in u.start().edges() {
                tick()?;
                if !circular(e) {
                    continue;
                }
                for f in e.fins() {
                    let g = b.face(f.face)?;
                    let Surface::Cylinder(c) = g.surface() else {
                        continue;
                    };
                    if !local.insert(f.face) {
                        continue;
                    }
                    if bore.is_some() || !hollow(g, c.sense().sign()) {
                        return None;
                    }
                    bore = Some((g, *c.frame(), c.radius()));
                }
            }
        }
    }
    if !matches!(
        (ball, bore, circle),
        (Some(_), None, true) | (None, Some(_), _)
    ) {
        return None;
    }
    // A recess crossing the outside edge of a planar end can
    // become an isolated window as the end advances. The same
    // sweep applies, with two parallel rails and no ridge.
    let straight = caps.len() == 4 && sides.is_empty();
    if straight {
        if bore.is_some() || face.loops().len() != 1 {
            return None;
        }
        let z = caps.first()?.1;
        let y = z.cross(n);
        caps.retain(|&(a, v, w)| {
            if v.dot(z).abs() <= EPS && v.cross(y).length() <= EPS {
                sides.push((a, v, w));
                false
            } else {
                true
            }
        });
    }
    let &[(base, z, _), (top, other, _)] = caps.as_slice() else {
        return None;
    };
    if (z + other).length() > EPS || b.lumps().take(2).count() != 1 {
        return None;
    }
    let y = z.cross(n);
    let frame = Frame::new(p, z, n)?;
    // How far the stationary planes' own origins lie.
    let mut origins = (base - p).length().max((top - p).length());
    // Each distance to a stationary plane is read along that plane's
    // own normal and rounded once: its origin can lie far out in it.
    let hi = travel(base, p, z);
    let lo = -travel(top, p, other);
    if hi - lo <= zone {
        return None;
    }
    let (mut l, mut r) = (None, None);
    let mut met = Vec::new();
    for (a, v, w) in sides {
        met.push(w);
        tick()?;
        origins = origins.max((a - p).length());
        let t = v.dot(y);
        if v.dot(z).abs() > EPS || t.abs() <= EPS {
            return None;
        }
        let line = (
            travel(a, p, v) / t,
            if straight { 0. } else { -v.dot(n) / t },
            t,
            (a, v),
        );
        let slot = if t < 0. { &mut l } else { &mut r };
        if let Some((at, slope, _, _)) = *slot {
            // A cut through a rail can leave two planar neighbours
            // on that side. They must be parts of the same plane.
            if f64::abs(at - line.0) > zone || f64::abs(slope - line.1) > EPS {
                return None;
            }
        } else {
            *slot = Some(line);
        }
    }
    let ((a, da, ta, sa), (c, dc, tc, sc)) = (l?, r?);
    if c - a <= zone {
        return None;
    }
    if straight {
        // Bound the error in treating the rails as parallel over
        // the swept rectangle. Nothing here depends on the size
        // of the rest of the solid or needs its spatial index.
        let reach = p.max_dimension() + a.abs().max(c.abs()) + lo.abs().max(hi.abs()) + d;
        if !reach.is_finite() || EPS * reach > zone {
            return None;
        }
    }
    let ridge = if straight {
        None
    } else {
        let limit = (c - a) / (da - dc);
        if !limit.is_finite() || limit <= zone {
            return None;
        }
        Some(limit)
    };
    // Keep small retrims on the local path. For a ball, in the moving plane the
    // clipped rectangle changes topology at a sphere tangency to
    // its interior, a rail, or a corner. Squared distance along each
    // of those trajectories is a convex quadratic in the offset.
    // Between events the same four stationary planes bound the
    // rectangle and its arcs stay on the same sphere. Retrimming
    // those supports thus sweeps exactly the prism minus the ball.
    // Choose once, before constructing either result.
    let error = |limit| ridge_error(limit, (p, n), [sa, sc], y);
    let reached = ridge.filter(|&limit| closes_at(d, (limit, error(limit)), da, dc, zone));
    let closes = reached.is_some();
    // Short of the ridge a bevel that is only touched is a local retrim.
    if touched && !closes {
        return None;
    }
    if let Some(ball) = ball
        && !closes
    {
        let q = frame.to_local(ball.0.origin());
        let r = ball.1.mm();
        // An oblique notch can cross a chart pole before it clears
        // a rail. Even just inside the stock the pole can make the
        // joined trim hard to certify. Use the sweep for poles on
        // the removed side or within one cap height of the cut.
        // This only chooses the construction, never the tolerance.
        let axis = ball.0.z().as_vec();
        let height = (r + q.x).max(0.);
        let mut event = straight
            && q.x + r * axis.dot(n).abs() >= -height - zone
            && [n, y, z].iter().all(|&v| axis.cross(v).length() > EPS);
        for (dy, slope) in [(0., 0.), (a - q.y, da), (c - q.y, dc)] {
            for dz in [0., lo - q.z, hi - q.z] {
                let distance = |x: f64| Vec3::new(x - q.x, dy + slope * x, dz).length();
                let at = ((q.x - slope * dy) / (1. + slope * slope)).clamp(0., d);
                if distance(at) <= r + zone && distance(0.).max(distance(d)) >= r - zone {
                    event = true;
                }
            }
        }
        if !event {
            return None;
        }
    }
    let tool = if let Some((wall, axis, radius)) = bore {
        // A bore normal to one side opens through that rail alone.
        // In a section perpendicular to its axis, either rail projects
        // to a line parallel to z. Its signed distance from the centre
        // varies linearly up to the ridge. Keep ordinary retrims local.
        let mut v = axis.z().as_vec();
        if v.dot(n) < 0. {
            v = -v;
        }
        let (near, slope, far) = if v.dot(y) > 0. {
            (c, dc, a)
        } else {
            (a, da, c)
        };
        if v.dot(z).abs() > EPS || (v.dot(n) + slope * v.dot(y)).abs() > EPS {
            return None;
        }
        // A circular opening on that same support is essential. Do
        // not extend an unrelated or stopped cylinder through it.
        let mut open = false;
        for u in wall.uses() {
            tick()?;
            if circular(u.edge())
                && let Some(adj) = u.edge().fins().find(|f| f.face != wall.id())
                && local.contains(&adj.face)
                && let Some((_, normal)) = b.face(adj.face).and_then(outward_plane)
                && (normal - v).length() <= EPS
            {
                open = true;
                break;
            }
        }
        if !open {
            return None;
        }
        let r = radius.mm();
        let delta = p - axis.origin();
        let towards = (n * v.dot(y) - y * v.dot(n)) * v.dot(y).signum();
        let gap = |x, t| (delta + n * x + y * t).dot(towards);
        let limit = ridge?;
        // A side nearly parallel to the bevel has a small `t`. The
        // roundoff of its normal is divided by it, in the rail's place
        // and in its slope, and moves the ridge along both rails.
        let loose = |at: f64, slope: f64, t: f64| {
            EPS * (at.abs() + scx_num::fmath::hypot(slope, 1.) * limit) / t.abs()
        };
        let spread = 1. + (da.abs() + dc.abs()) / (da - dc);
        let off = (loose(a, da, ta) + loose(c, dc, tc)) * spread;
        if !off.is_finite() || off > zone {
            return None;
        }
        let x = reached.unwrap_or(d);
        if -delta.dot(z) - r <= lo + zone
            || -delta.dot(z) + r >= hi - zone
            || gap(0., near).abs() > r + zone
            || gap(0., far) <= r + zone
            || gap(limit, near + limit * slope) <= r + zone
            || gap(x, near + x * slope) < r - zone
        {
            return None;
        }
        // The replacement prism lies inside this box in the bevel
        // frame. Keep both artificial ends outside even at closure.
        let extent = x + a.abs().max(c.abs()) + lo.abs().max(hi.abs()) + r;
        // Beyond this a plane's origin does not hold its place to the zone.
        let reach = p.max_dimension() + delta.length() + extent + origins;
        if !reach.is_finite() || EPS * reach > zone {
            return None;
        }
        let dir = axis.z().as_vec();
        let start = axis.origin() + dir * (delta.dot(dir) - extent);
        Tool::Bore(
            Frame::new(start, dir, axis.x().as_vec())?,
            radius,
            Length::from_mm(2. * extent),
        )
    } else {
        let (frame, radius) = ball?;
        Tool::Ball(frame, radius)
    };
    // The old trim must lie inside the rectangle. Check the
    // extrema of circular and elliptical trims as well as their endpoints.
    for u in face.uses() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        for (axis, min, max) in [(y, a, c), (z, lo, hi)] {
            let (left, right) = scx_curve::circle_gap::distance_range(curve, *interval, p, axis)?;
            if left < min - zone || right > max + zone {
                return None;
            }
        }
    }
    // A different patch at the picked height could be another
    // island of the same bevel. Never extend it by association.
    for g in b.faces() {
        tick()?;
        if local.contains(&g.id()) {
            continue;
        }
        super::end::charge_trim(g, tick)?;
        if g.bounding_box()
            .is_some_and(|bx| bx.span_along(p, n)[1] < -zone)
        {
            continue;
        }
        // The box of a recess reaches past the recess itself.
        let bounded = match g.surface() {
            Surface::Plane(_) => true,
            Surface::Sphere(s) => {
                let pole = s.frame().origin() + n * s.radius().mm();
                (pole - p).dot(n) < -zone || opens_at(b, g, pole, zone, tick)?
            }
            _ => false,
        };
        if !bounded {
            return None;
        }
        for u in g.uses() {
            tick()?;
            let far = match u.edge().shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    scx_curve::circle_gap::distance_range(curve, *interval, p, n)?.1
                }
                // A pole of a ball.
                scx_brep::EdgeShape::Collapsed => (u.start().point() - p).dot(n),
            };
            if far >= -zone {
                return None;
            }
        }
    }
    let x = reached.unwrap_or(d);
    let mut points = vec![Point2::new(0., a), Point2::new(x, a + x * da)];
    if !closes {
        points.push(Point2::new(x, c + x * dc));
    }
    points.push(Point2::new(0., c));
    let boundary = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let closed = reached.map(|limit| {
        let at = p + n * limit + y * (a + limit * da) + z * (0.5 * (lo + hi));
        let used = UsedUp {
            face: id,
            at: [at.x, at.y, at.z].map(Mm::new),
            met,
            asked: Some(Mm::new(d)),
        };
        (used, limit.min(d))
    });
    Some(Patch {
        frame,
        span: scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi)),
        boundary,
        tool,
        closed,
    })
}

pub(super) fn restore(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    request: super::Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(a) = super::end::scan(cx, &mut budget, |tick| plan(b, id, p, n, d, tick))? else {
        return Ok(None);
    };
    // When a straight wall parts two mouths, the patch union would
    // splice its rim into the old one. Recut the stationary ball on
    // the moved stock instead, as for a group of selected walls.
    if a.closed.is_none()
        && let Some(mut made) = super::feature::ridge::recut(b, &[id], request, cx, &mut budget)?
    {
        made.report = scx_brep::op::Report {
            work: budget.used(),
            ..made.report
        };
        return Ok(Some(made));
    }
    let invalid = || super::topology(&[id]);
    let profile = Region::new(a.boundary, Vec::new(), b.resolution()).map_err(|_| invalid())?;
    let prism = cx
        .metered(&mut budget, |cx| {
            scx_make::extrude(&profile, &a.frame, a.span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    let cutter = cx
        .metered(&mut budget, |cx| match a.tool {
            Tool::Ball(f, r) => scx_make::sphere(&f, r, cx).map(|m| m.body),
            Tool::Bore(f, r, h) => scx_make::cylinder(&f, r, h, cx).map(|m| m.body),
        })
        .map_err(|e| super::feature::construction(&e))?;
    let mut combine = |left: &Brep, right: &Brep, op| {
        super::stage(
            cx,
            &mut budget,
            |cx| crate::shell::solid_boolean(left, right, op, cx).map_err(OffsetError::Boolean),
            |d| Some(&d.report),
        )
    };
    let patch = combine(&prism.body, &cutter, scx_boolean::BooleanOp::Subtract)?;
    let mut made: Done<Moved> = combine(b, &patch.body, scx_boolean::BooleanOp::Union)?.kind();
    made.report = patch.report.kind().then(made.report);
    if a.closed.is_none() {
        for (g, src) in &mut made.changes.faces.created {
            if src.iter().any(|o| matches!(o, Origin::Operand(..)))
                && made
                    .body
                    .face(*g)
                    .and_then(outward_plane)
                    .is_some_and(|(q, v)| {
                        (v - n).length() <= EPS
                            && ((q - p).dot(n) - d).abs() <= b.resolution().zone().mm()
                    })
            {
                *src = Origins::new(vec![Origin::Face(id)]);
            }
        }
        if made.changes.faces.kept(id).is_empty() {
            return Err(invalid());
        }
    }
    if made.body.face(id).is_some() {
        return Err(invalid());
    }
    made = super::support_chart(made, id, request, cx, &mut budget)?;
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    let zone = b.resolution().zone().mm();
    made.report = scx_brep::op::Report {
        work: budget.used(),
        closed: Closure::events(b, a.closed.into_iter().collect(), zone),
        ..made.report
    };
    Ok(Some(made))
}

#[cfg(test)]
mod tests {
    use scx_brep::{
        Brep, Document, FaceId,
        op::{PlainCx, Scratch},
    };
    use scx_num::{
        budget::{Budget, Stop},
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::Surface;

    use super::{Segment, closes_at, opens_at, plan, ridge_error, travel};

    /// The block 20 x 20 x 20 at the origin less the ball of radius 3 at `at`, and the recess.
    #[allow(clippy::unwrap_used)]
    fn recessed(at: [f64; 3]) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let block = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx).unwrap();
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&at, mm(3.), cx).unwrap();
        let cut = scx_boolean::BooleanOp::Subtract;
        let cut = scx_boolean::boolean(&block.body, &ball.body, cut, cx)
            .unwrap()
            .body;
        let round: Vec<FaceId> = cut
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(round.len(), 1);
        (cut, round[0])
    }

    /// The sphere's point past a wall is off the recess only where the wall's whole circle
    /// bounds it: one arc, or two where the ball's seam splits it. A ball that opens through
    /// two walls at their edge has part of each circle, and its box is kept. A point the wall
    /// does not cut off is on the face.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_recess_is_read_on_its_rim_only_where_it_opens_by_a_whole_circle() {
        let rim = |b: &Brep, id| {
            let uses = b.face(id).unwrap().uses();
            uses.filter(|u| u.edge().fins().any(|f| f.face != id))
                .count()
        };
        let read =
            |b: &Brep, id, q| opens_at(b, b.face(id).unwrap(), q, 1e-5, &mut || Some(())).unwrap();
        // out of y = 20 by 1: the seam is on the +x side, clear of the wall
        let (b, id) = recessed([10., 18., 10.]);
        assert_eq!(rim(&b, id), 1);
        assert!(read(&b, id, Point3::new(10., 21., 10.)));
        assert!(!read(&b, id, Point3::new(10., 15., 10.)));
        let face = b.face(id).unwrap();
        let mut visits = face.uses().count();
        let at = Point3::new(10., 21., 10.);
        // Even after scanning the arcs, reading the wall costs work.
        assert_eq!(
            opens_at(&b, face, at, 1e-5, &mut || {
                visits = visits.checked_sub(1)?;
                Some(())
            }),
            None
        );
        assert_eq!(visits, 0);
        // out of x = 20 by 1: the seam crosses the rim twice
        let (b, id) = recessed([18., 10., 10.]);
        assert_eq!(rim(&b, id), 2);
        assert!(read(&b, id, Point3::new(21., 10., 10.)));
        assert!(!read(&b, id, Point3::new(15., 10., 10.)));
        // out of both, over their edge
        let (b, id) = recessed([18., 18., 10.]);
        assert!(!read(&b, id, Point3::new(21., 18., 10.)));
        assert!(!read(&b, id, Point3::new(18., 21., 10.)));
    }

    #[test]
    fn a_small_normal_gap_can_leave_a_wide_bevel() {
        let zone = 1e-5;
        let closes = |d| closes_at(d, (1., f64::EPSILON), 40., -0.5, zone);
        assert!(!closes(1. - zone / 2.));
        assert!(closes(1. - f64::EPSILON));
        assert!(closes(1.));
        assert!(closes(2.));
        assert!(!closes_at(
            1. - f64::EPSILON,
            (1., f64::EPSILON),
            1e6,
            -0.5,
            zone
        ));
    }

    /// A 45 degree bevel at `h = 1024`, whose neighbours are `h - u` and `h + 2 u`. All
    /// three origins read `h`, but the bevel's was `h + 15 u / 16` and the sides'
    /// `h - 7 u / 16`: the ridge is `1.375 u` nearer than the doubles say. Three `u` are
    /// allowed for in all, and the cap is far off.
    #[test]
    fn a_ridge_is_allowed_the_whole_rounding_of_its_origins() {
        let (h, b, zone) = (1024., 0.208_496_093_75, 1e-5);
        let u = h * f64::EPSILON / 2.;
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let side = |z: f64| (Point3::new(h, 0., z * b), Vec3::new(s, 0., z * s));
        let bevel = (Point3::new(h, 0., 0.), Vec3::new(1., 0., 0.));
        let error = ridge_error(b, bevel, [side(-1.), side(1.)], Vec3::new(0., 0., 1.));
        let closes = |short: f64| closes_at(b - short * u, (b, error), 1., -1., zone);
        assert!(closes(0.) && closes(1.375) && closes(3.));
        assert!(!closes(3.25), "{}", error / u);
        assert!(closes_at(b - 3.25 * u, (b, 4. * u), 1., -1., zone));
    }

    /// A bored block with its ridge on the y axis, a side on `x + z = 0` and one on
    /// `x = z`, and the bevel between them on `x = -B`. The bore, of radius 1 and square
    /// to the first side, comes within 0.1 of the ridge. Every plane is stored through the
    /// origin or the point given; `flip` swaps the two sides, and with them the order
    /// in which the bevel's outline meets the ends.
    #[allow(clippy::unwrap_used)]
    fn bored(flip: bool, out: &[(Vec3, Vec3)]) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let (up, along) = sides(flip);
        let (v, m) = (up * c, along * c);
        let y = v.cross(m);
        let corner = Point3::ORIGIN - v * 4. - m * 10. - y * 5.;
        let block = scx_make::block(
            &Frame::new(corner, v, m).unwrap(),
            [mm(10.), mm(10.), mm(4.)],
            cx,
        )
        .unwrap();
        let drill = Frame::new(Point3::ORIGIN - m * 1.1 - v * 6., v, m).unwrap();
        let drill = scx_make::cylinder(&drill, mm(1.), mm(8.), cx).unwrap();
        let slab = Point3::new(-B, -20., -20.);
        let slab = Frame::new(slab, Vec3::X, Vec3::Y).unwrap();
        let slab = scx_make::block(&slab, [mm(40.), mm(40.), mm(5.)], cx).unwrap();
        let mut body = block.body;
        for tool in [&drill.body, &slab.body] {
            let cut = scx_boolean::BooleanOp::Subtract;
            body = scx_boolean::boolean(&body, tool, cut, cx).unwrap().body;
        }
        let mut d = body.edit();
        let mut bevel = None;
        for f in body.faces() {
            let Some((_, n)) = super::outward_plane(f) else {
                continue;
            };
            let Surface::Plane(old) = f.surface() else {
                unreachable!()
            };
            let near = |w: Vec3| (n - w).length() < 1e-9;
            let (at, w) = if near(v) {
                (Point3::ORIGIN, up)
            } else if near(m) {
                (Point3::ORIGIN, along)
            } else if near(Vec3::X) {
                bevel = Some(f.id());
                (Point3::new(-B, 0., 0.), Vec3::X)
            } else if near(Vec3::Y) || near(-Vec3::Y) {
                (Point3::ORIGIN + n * 5., n)
            } else {
                continue;
            };
            let far = out.iter().find(|(k, _)| near(*k * (1. / k.length())));
            let at = far.map_or(at, |(_, by)| at + *by);
            let w = if old.frame().z().as_vec().dot(n) < 0. {
                -w
            } else {
                w
            };
            let to = Frame::new(at, w, old.frame().x().as_vec()).unwrap();
            d.face_mut(f.id()).unwrap().surface = Surface::Plane(scx_surface::Plane::new(to));
        }
        for f in body.faces() {
            d.write_pcurves(f.id(), &doc).unwrap();
        }
        (d.finish(&doc).unwrap().0, bevel.unwrap())
    }

    const B: f64 = 0.208_496_093_75;
    /// How far from the ridge, across the bevel, a bevel lies that touches the bore.
    const TOUCH: f64 = 0.1 * core::f64::consts::FRAC_1_SQRT_2;

    /// The normals of the bored side and of the other, not of unit length.
    fn sides(flip: bool) -> (Vec3, Vec3) {
        let (a, b) = (Vec3::new(1., 0., 1.), Vec3::new(1., 0., -1.));
        if flip { (b, a) } else { (a, b) }
    }

    /// Each stationary plane in turn, then all, through a point `h` out in it either way.
    fn charts(flip: bool, h: f64) -> Vec<Vec<(Vec3, Vec3)>> {
        let (up, along) = sides(flip);
        let ends = [Vec3::Y, -Vec3::Y].map(|y| (y, Vec3::new(h, 0., h)));
        vec![
            vec![(up, along * h)],
            vec![(up, along * -h)],
            vec![(along, up * h)],
            vec![(along, up * -h)],
            vec![ends[0]],
            vec![ends[1]],
            vec![(up, along * h), (along, up * h), ends[0], ends[1]],
        ]
    }

    /// The plane is the same whatever point of it is stored, and so are the rails, the ridge
    /// and the ends, in either order of the ends. Differences rounded first put them
    /// 1e-8 off at `2^27`, where the bevel stayed at its ridge, and at `2^41`, where no body
    /// has trims, three resolutions off. From `2^29` the point is not held to the
    /// resolution, and nothing is read.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn the_rails_are_the_same_from_any_origin() {
        let mut turns = std::collections::BTreeSet::new();
        let at = Point3::new(-B, 0., 0.);
        let h = scx_num::fmath::powi(2., 41);
        for m in [Vec3::new(1., 0., -1.), Vec3::new(1., 0., 1.)] {
            let far = Point3::ORIGIN + Vec3::new(h, 0., -h * m.z);
            let m = m * core::f64::consts::FRAC_1_SQRT_2;
            assert!((travel(far, at, m) - B * m.x).abs() < 1e-15);
        }
        for flip in [false, true] {
            for h in [0., 27., 30.].map(|e| scx_num::fmath::powf(2., e)) {
                for chart in charts(flip, h) {
                    let (b, id) = bored(flip, &chart);
                    for (left, closes) in [(TOUCH, false), (0.05, false), (0., true), (-0.1, true)]
                    {
                        let a = plan(&b, id, at, Vec3::X, B - left, &mut || Some(()));
                        if h > 5e8 {
                            assert!(a.is_none(), "{flip} {chart:?} {left}");
                            continue;
                        }
                        let a = a.unwrap();
                        assert_eq!(a.closed.is_some(), closes, "{flip} {chart:?} {left}");
                        turns.insert(a.frame.z().as_vec().y > 0.);
                        for (got, want) in [(a.span.start, -5.), (a.span.end, 5.)] {
                            assert!((got.mm() - want).abs() < 1e-12);
                        }
                        for q in a.boundary.iter().map(Segment::start) {
                            let rail = q.y.abs() - (B - q.x);
                            assert!(rail.abs() < 1e-12, "{flip} {chart:?} {left}: {rail:e}");
                        }
                    }
                }
            }
        }
        assert_eq!(turns.len(), 2, "both orders of the ends");
    }

    /// The same moves made: the bore is whole from its contact on, and the bevel gone
    /// at the ridge and past it.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_bevel_leaves_a_bore_the_same_from_any_origin() {
        for flip in [false, true] {
            for chart in charts(flip, scx_num::fmath::powf(2., 27.)) {
                let (b, id) = bored(flip, &chart);
                let doc = Document::default();
                let mut pc = PlainCx::new();
                let cx = &mut pc.cx(&doc);
                for left in [TOUCH, 0.05, 0., -0.1] {
                    let by = crate::direct::Motion::Offset(Length::from_mm(B - left));
                    let made = crate::direct::move_faces(&b, &[id], by, cx).unwrap().body;
                    let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
                    assert!(check.is_clean(), "{flip} {chart:?} {left}: {check:?}");
                    assert_eq!(made.faces().len(), if left > 0. { 8 } else { 7 });
                    let volume = scx_mass::volume(
                        &made,
                        scx_mass::RelAccuracy::new(1e-10).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    // The trims on a face stored from so far out hold 1e-8 of their place.
                    let bevel = f64::max(left, 0.);
                    let want = 400. - 4. * core::f64::consts::PI - 10. * bevel * bevel;
                    assert!((volume.unwrap().value - want).abs() < 1e-5);
                }
            }
        }
    }
}
