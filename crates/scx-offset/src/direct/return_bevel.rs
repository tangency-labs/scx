// Written for solidcorex. Apache-2.0.
//! Return a bevel or a straight end across a round recess. The extra
//! material is a trapezoidal prism between the stationary sides,
//! less the recess. At the intersection of the sides it becomes a
//! triangular prism and the bevel disappears (row PF6506: also where
//! the recess lies wholly inside it, a ring in the bevel). A bevel
//! clear of any recess is not read here: `super::vanish` closes it at
//! its ridge, and short of that it is the local edit's.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{FaceSide, Origin, Origins};
use scx_num::{frame::Frame, units::Length, vector2d::Point2, vector3d::Point3};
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

/// Allow just roundoff at contact. Bound the displacement along
/// either rail and the remaining width, even on very oblique sides.
fn closes_at(d: f64, limit: f64, da: f64, dc: f64, zone: f64) -> bool {
    let speed = scx_num::fmath::hypot(da.abs().max(dc.abs()), 1.).max(da - dc);
    d >= limit || (limit - d <= EPS * limit && (limit - d) * speed <= zone * 1e-6)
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
    let hi = (base - p).dot(z);
    let lo = (top - p).dot(z);
    if hi - lo <= zone {
        return None;
    }
    let (mut l, mut r) = (None, None);
    let mut met = Vec::new();
    for (a, v, w) in sides {
        met.push(w);
        tick()?;
        let t = v.dot(y);
        if v.dot(z).abs() > EPS || t.abs() <= EPS {
            return None;
        }
        let line = (
            (a - p).dot(v) / t,
            if straight { 0. } else { -v.dot(n) / t },
        );
        let slot = if t < 0. { &mut l } else { &mut r };
        if let Some((at, slope)) = *slot {
            // A cut through a rail can leave two planar neighbours
            // on that side. They must be parts of the same plane.
            if f64::abs(at - line.0) > zone || f64::abs(slope - line.1) > EPS {
                return None;
            }
        } else {
            *slot = Some(line);
        }
    }
    let ((a, da), (c, dc)) = (l?, r?);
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
    let reached = ridge.filter(|&limit| closes_at(d, limit, da, dc, zone));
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
        if !extent.is_finite() || EPS * (p.max_dimension() + delta.length() + extent) > zone {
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
    use scx_brep::{Brep, Document, FaceId, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::Surface;

    use super::{closes_at, opens_at};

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
        let closes = |d| closes_at(d, 1., 40., -0.5, zone);
        assert!(!closes(1. - zone / 2.));
        assert!(closes(1. - f64::EPSILON));
        assert!(closes(1.));
        assert!(closes(2.));
        assert!(!closes_at(1. - f64::EPSILON, 1., 1e6, -0.5, zone));
    }
}
