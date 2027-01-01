// Written for solidcorex. Apache-2.0.
//! The two crossings of a circle edge with a round wall it dips through by less than the
//! resolution (PF8129).
//!
//! A bar of radius 10 cut by a 45 degree cone whose circle in the bar's cap has radius 9.25 and
//! passes the bar's wall by `d`: the two circles cross twice, `2 (2 R d)^(1/2)` apart with `R` their
//! relative radius of curvature (`3.1e-3` for `d` 1e-8, `R` 123). The intersector reads a dip
//! shallower than the reach as one touch at its deepest point, while the sections of the faces end
//! at the crossings: the loops then lay open, or closed on one vertex too many. The crossings are
//! places of their own as far as they stand apart, as they do where a seam happens to part the
//! edge between them. So the edge meets the wall at its two crossings where they are proved farther
//! apart than the reach. Nearer than that, or where rounding explains the dip, the touch stands.
//! The proof is of the places handed back, not of the exact roots alone: each at the edge's own
//! parameter, a turn count and its rounding included, stands within half the reach of its root
//! ([`PLACED`]), and the two farther apart than the reach. An edge whose parameters are too coarse
//! for that keeps its touch.
//!
//! Asked only where the faces beside the edge cross the wall too: the edge's plane is square to
//! the wall's axis, and its own wall is the other kind, a cylinder against a cone or a cone
//! against a cylinder, not read as one touch with it ([`crate::crescent`]). Two cylinders side by
//! side are one touch over a lens that thin, and their rims touch with them. Where a face is a
//! NURBS face, the faces' normals at the crossings choose ([`parts`], which proves nothing), and
//! on a NURBS wall both crossings are proved by the curve-net solve ([`on_net`]).
//!
//! The touch stands, too, where no section leads away from the crossings:
//! - the edge's own wall comes back through the other as it leaves the edge ([`opens`]): the dip
//!   closes over a lens (a rod's foot a hair inside a cone that narrows beside it);
//! - the other wall ends on its rim in the edge's plane and the two stand on opposite sides of it
//!   ([`one_side`]): a boss standing on a frustum's top a hair over its rim.
//!
//! Left as a touch without that reason: a cone held as a NURBS face that ends on its rim in the edge's
//! plane. The two rims cross each other there, and only one of them would be read at the crossings.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, Edge, EdgeShape, Face, UvSide};
use scx_curve::{Circle, Curve, CurveError, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Contact, CurveSurfaceHit, Cylinder, NetCrossing, Surface, SurfaceError, intersect_curve_apart,
};

use crate::contact::{off_the_section, part_either_way};
use crate::crescent;
use crate::faceface::{LineDip, line_cylinder_roots, net_crossings};
use crate::removed::leaning;

/// The share of the reach a crossing handed back may stand from its root. The other half is left
/// to the section that ends there.
const PLACED: f64 = 0.5;

/// The parameters where the circle edge `ed` crosses `wall`, the surface the face `fc` is read
/// as, either side of its touch at `at` (the module's doc). `None` where the touch stands.
///
/// # Errors
///
/// The drops' onto a NURBS face beside the edge.
// perf: one closed form per tangent hit of a circle on a cone or a cylinder; where the edge's own
// wall is a net, one drop onto it at each crossing.
pub(crate) fn crossings(
    (body, ed): (&Brep, Edge<'_>),
    fc: Face<'_>,
    wall: &Surface,
    at: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, SurfaceError> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = ed.shape()
    else {
        return Ok(None);
    };
    let (mut own, mut net) = (false, false);
    for fin in ed.fins() {
        let Some(g) = body.face(fin.face) else {
            return Ok(None);
        };
        match g.surface() {
            Surface::Plane(_) => {}
            Surface::Nurbs(_) => net = true,
            s if crescent::cone_cylinder(s, wall) => {
                if crescent::touch([g, fc], reach).is_some() {
                    return Ok(None);
                }
                own = true;
            }
            _ => return Ok(None),
        }
    }
    if !(own || net) {
        return Ok(None);
    }
    let Some(ts) = roots(c, *interval, wall, at, reach) else {
        return Ok(None);
    };
    let at = ts.map(|t| curve.point(t));
    if net && !parts((body, ed), wall, at, reach, budget, stop)? {
        return Ok(None);
    }
    Ok(Some(ts))
}

/// `t` or the lift of it by a turn that lies inside `interval`.
fn on(interval: Extent1d, t: f64) -> Option<f64> {
    [t, t - TAU, t + TAU]
        .into_iter()
        .find(|&t| interval.min() < t && t < interval.max())
}

/// The circle `c`'s two crossings with `wall` about its parameter `at`, as parameters inside
/// `interval`. The points of `c` there are proved within [`PLACED`] of the reach of the crossings,
/// which are on the wall, and farther apart than `reach`.
fn roots(c: &Circle, interval: Extent1d, wall: &Surface, at: f64, reach: f64) -> Option<[f64; 2]> {
    let i = Ivl::from;
    let (frame, base, slope) = match wall {
        Surface::Cylinder(k) => (k.frame(), k.radius().mm(), 0.0),
        Surface::Cone(k) => (k.frame(), k.radius().mm(), k.slope()),
        _ => return None,
    };
    let (z, n) = (frame.z().as_vec(), c.frame().z().as_vec());
    let r = c.radius().mm();
    let w = c.frame().origin() - frame.origin();
    // Square to the axis: over the circle the wall's section stays a circle to rounding.
    if z.cross(n).length() > 8.0 * f64::EPSILON {
        return None;
    }
    let dot = |a: Vec3, b: Vec3| i(a.x) * i(b.x) + i(a.y) * i(b.y) + i(a.z) * i(b.z);
    let height = dot(w, z);
    // What the axes and their tilt within that rounding may move the section's radius and centre by.
    let size = (r + base.abs() + w.length()) * (1.0 + slope.abs());
    let slack = 16.0 * f64::EPSILON * size;
    let big = i(base) + i(slope) * height + Ivl::new(-slack, slack);
    // From the circle's centre to the wall's axis, in the circle's plane.
    let (cx, cy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
    let (px, py) = (-dot(w, cx), -dot(w, cy));
    let d = (px * px + py * py).sqrt();
    let r = i(r);
    let four = i(4.0) * d * r;
    if big.lo <= 0.0 || four.lo <= 0.0 {
        return None;
    }
    // The square of the sine of half the angle from the direction to the axis to a crossing,
    // and from the opposite direction.
    let near = (big - d + r) * (big + d - r) / four;
    let far = (d + r - big) * (d + r + big) / four;
    let (q, turn) = if near.hi < far.hi {
        (near, 0.0)
    } else {
        (far, PI)
    };
    if !(q.lo > 0.0 && q.hi < 0.25) {
        return None;
    }
    let s = q.sqrt();
    // The chord between them, `2 r sin h` with `h` twice the half angle.
    let chord = i(4.0) * r * s * (i(1.0) - q).sqrt();
    if chord.lo <= reach {
        return None;
    }
    let half = 2.0 * fmath::asin(s.mid());
    let mid = c.sense().sign() * (fmath::atan2(py.mid(), px.mid()) + turn);
    let mid = mid + TAU * ((at - mid) / TAU).round();
    let off = (at - mid).abs();
    if off.is_nan() || off >= half {
        return None;
    }
    let ts = [on(interval, mid - half)?, on(interval, mid + half)?];
    // The places handed back, after the lift and its rounding, against the enclosed crossings:
    // the direction above turned by the half angle, in the circle's own axes. In all three
    // coordinates: far from the origin the rounding takes a place off the circle's plane too.
    let places = ts.map(|t| c.point(t));
    let (cos, sin) = (i(1.0) - i(2.0) * q, i(2.0) * s * (i(1.0) - q).sqrt());
    let towards = if turn == 0.0 { i(1.0) } else { i(-1.0) };
    let (ux, uy) = (towards * px / d, towards * py / d);
    let between = |a: Point3, b: Point3| [i(b.x) - i(a.x), i(b.y) - i(a.y), i(b.z) - i(a.z)];
    let axes = [(cx.x, cy.x), (cx.y, cy.y), (cx.z, cy.z)];
    for (p, side) in places.into_iter().zip([-1.0, 1.0]) {
        let turned = i(side * c.sense().sign()) * sin;
        let (a, b) = (r * (ux * cos - uy * turned), r * (uy * cos + ux * turned));
        let mut off = [0.0; 3];
        for ((off, v), (x, y)) in off.iter_mut().zip(between(c.frame().origin(), p)).zip(axes) {
            *off = (v - (a * i(x) + b * i(y))).mag();
        }
        let off = norm3_upper(off) + slack;
        if off.is_nan() || off > PLACED * reach {
            return None;
        }
    }
    let [x, y, z] = between(places[0], places[1]);
    ((x * x + y * y + z * z).sqrt().lo > reach).then_some(ts)
}

/// Where the line `l`, the seam of the cylinder `wall` over `interval`, crosses the cylinder `k` held over
/// `over`, a cylinder that leans to it, where a rim cuts the dip between the two crossings of the
/// line and the whole cylinder: the one crossing on the edge and between the rims, and the dip, from
/// crossing to crossing. The other is past a rim of `k`. Where it is past the edge's own end the
/// sections' ends on the edge place the point already.
///
/// However shallow the dip, the walls' lens is open there, so a union, which keeps the lens as the walls'
/// crossing, has a section that runs over the seam from the rim and back, and must cut the seam where the
/// two meet (PF11532). `None` where the walls' lens is thicker than `reach` ([`thin_lens`]), where both crossings are between the rims, or neither, and where they are
/// not farther apart than `reach`.
// perf: one closed-form root pair per seam of a cylinder and cylinder leaning to it, in a union.
pub(crate) fn past_a_rim(
    wall: &Surface,
    (l, interval): (&Line, Extent1d),
    (k, over): (&Cylinder, &Extent2d),
    reach: f64,
) -> Option<(f64, Extent1d)> {
    if !thin_lens(wall, &Surface::Cylinder(*k), reach) {
        return None;
    }
    let (c, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
    let [lo, hi] = line_cylinder_roots(l.origin(), l.direction(), c, z, r)?;
    if (hi.lo - lo.hi) * l.direction().length() <= reach {
        return None;
    }
    let between_rims = |t: f64| (over.y_min()..=over.y_max()).contains(&(l.point(t) - c).dot(z));
    let (a, b) = (lo.mid(), hi.mid());
    let at = match (between_rims(a), between_rims(b)) {
        (true, false) => a,
        (false, true) => b,
        _ => return None,
    };
    (interval.min() < at && at < interval.max()).then_some((at, Extent1d::new(a, b)?))
}

/// Where the seam `ed` of the ring `own` crosses the face `fc`, read as another ring `wall` over `over`, where the
/// seam dips through that ring by less than the reach and is deepest past a rim of `fc` (#3604). Two
/// rounds whose rails cross, the wider one's seam starting a hair inside the narrower one's rail: it goes
/// through the narrower round, is past its rail 1e-3 on, and comes back through the rest of that ring.
/// The dip is read as one touch at its deepest, off the face, or as nothing where that is out of the
/// face's box.
///
/// The rings part to either side of each other there ([`part_either_way`]), so their section does not close
/// round a lens about the touch. It goes through the seam at the one crossing on `fc`, and runs out over
/// the rim. Each such crossing is given with the parameter of its touch. None is where the touch is not
/// outside `fc`, where not just one of the two crossings is inside it, where that one is within the
/// reach (`res`) of the touch or of an end of the seam, and where the section may come within the reach of an end
/// ([`off_the_section`]). `gap` is how far the two faces' nets may be from the rings, 0 for faces that are
/// rings themselves.
///
/// # Errors
///
/// The readings'.
// perf: once per ring's own seam and ring face beside it: a reading of the seam; two more per touch
// off the face; four closed-form feet per end for a crossing found.
pub(crate) fn seam_past_a_rim(
    (body, ed, own): (&Brep, Edge<'_>, &Surface),
    (fc, wall, over): (Face<'_>, &Surface, &Extent2d),
    (res, gap): (Resolution, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, CurveSurfaceHit)>, SurfaceError> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = ed.shape()
    else {
        return Ok(Vec::new());
    };
    let (Surface::Torus(_), Surface::Torus(_)) = (own, wall) else {
        return Ok(Vec::new());
    };
    // The whole ring, from the sides of the face's box on.
    let (lo, hi) = (over.min(), over.max());
    let (right, top) = (hi.x.max(lo.x + 1.0), hi.y.max(lo.y + 1.0));
    let Some(whole) = Extent2d::from_bounds(lo.x, lo.y, right, top) else {
        return Ok(Vec::new());
    };
    let reach = res.zone().mm();
    // An end within the reach of the ring is in the dip's run, and stands for none of its roots here.
    let read = |over: &Extent1d, budget: &mut Budget| {
        intersect_curve_apart(curve, over, wall, &whole, res, [true; 2], budget, stop)
    };
    let hits = read(interval, budget)?;
    let near = |p: Point3| move |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Point { point, .. } if point.distance(p) <= reach);
    let mut out = Vec::new();
    for h in &hits {
        let CurveSurfaceHit::Point {
            t: touch,
            uv,
            point: deepest,
            contact: Contact::Tangent,
        } = *h
        else {
            continue;
        };
        if side_of(fc, (uv, deepest), reach, budget, stop)? != Some(UvSide::Outside) {
            continue;
        }
        // Each side is read from the reach off the touch, so that the turn there is not in its run.
        let off = reach / c.radius().mm();
        let mut inside = Vec::with_capacity(2);
        for (from, to) in [(interval.min(), touch - off), (touch + off, interval.max())] {
            let Some(side) = Extent1d::new(from, to).filter(|_| from < to) else {
                continue;
            };
            let nearest = read(&side, budget)?.into_iter().min_by(|x, y| {
                let away = |h: &CurveSurfaceHit| match h {
                    CurveSurfaceHit::Point { t, .. } => (t - touch).abs(),
                    CurveSurfaceHit::Overlap { .. } => 0.0,
                };
                away(x).total_cmp(&away(y))
            });
            if let Some(
                h @ CurveSurfaceHit::Point {
                    uv,
                    point,
                    contact: Contact::Crossing,
                    ..
                },
            ) = nearest
                // one that is a hit of the whole seam is another run's
                && !hits.iter().any(near(point))
                && side_of(fc, (uv, point), reach, budget, stop)? == Some(UvSide::Inside)
            {
                inside.push((h, point));
            }
        }
        if let [(h, point)] = inside[..]
            && point.distance(deepest) > reach
            && part_either_way(own, wall, deepest, budget, stop)
        {
            out.push((touch, h, point));
        }
    }
    if out.is_empty() {
        return Ok(Vec::new());
    }
    let mut ends = Vec::with_capacity(2);
    for v in ed.ends() {
        let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
            return Ok(Vec::new());
        };
        if !off_the_section(own, wall, p, (reach, gap), budget, stop) {
            return Ok(Vec::new());
        }
        ends.push(p);
    }
    out.retain(|(_, _, p)| ends.iter().all(|e| e.distance(*p) > reach));
    Ok(out.into_iter().map(|(t, h, _)| (t, h)).collect())
}

/// Where the point `p` of a ring lies against the region of `f`: at `uv` where `f` is that ring itself, and at its
/// foot where `f` is a net read as the ring. A net ends where its face does, so a point farther than `reach`
/// from it is outside. The boundary and the look are paid for before they are read.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
fn side_of(
    f: Face<'_>,
    (uv, p): (Point2, Point3),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<UvSide>, SurfaceError> {
    let uv = if matches!(f.surface(), Surface::Torus(_)) {
        uv
    } else {
        let foot = (f.surface())
            .invert(p, None, None, budget, stop)?
            .into_foot();
        if foot.point.distance(p) > reach {
            return Ok(Some(UvSide::Outside));
        }
        foot.at
    };
    match f.read_region_within(budget, stop) {
        Ok(()) => {}
        Err(CurveError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(SurfaceError::Stopped),
        Err(_) => return Ok(None),
    }
    f.contains_uv_by(uv, |units| {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(units).map_err(SurfaceError::Exhausted)
    })
}

/// Whether `a` and `b` are cylinders that lean to each other and lie no deeper than `reach` in each other, one
/// beside the other, where their axes pass nearest: how deep their lens is, wherever a rim cuts it.
/// Axes that cross have no such lens, however little the walls dip into each other at a rim, and neither has a
/// rod in a bore, which goes deeper the farther it is from that place.
pub(crate) fn thin_lens(a: &Surface, b: &Surface, reach: f64) -> bool {
    let (Surface::Cylinder(x), Surface::Cylinder(y)) = (a, b) else {
        return false;
    };
    if !leaning(a, b) {
        return false;
    }
    let across = x.frame().z().as_vec().cross(y.frame().z().as_vec());
    let between = y.frame().origin() - x.frame().origin();
    let deep = x.radius().mm() + y.radius().mm() - between.dot(across).abs() / across.length();
    0.0 < deep && deep <= reach
}

/// The unit normal of `s` at its point nearest `p`.
fn normal(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, SurfaceError> {
    let at = s.invert(p, None, None, budget, stop)?.into_foot().at;
    Ok(s.normal(at, [Approach::Above; 2]).map(UnitVec3::as_vec))
}

/// Whether each face beside `ed` looks to part from `wall` by more than `reach` between the
/// crossings `at`. This chooses between two readings from the normals at the crossings; it is no
/// proof, least of all on a net, which may bend between them. The crossings are proved apart from it.
/// Two arcs that cross at both ends of a chord `c`, at a small angle `a`, stand `c a / 4` apart at
/// most. Under the reach the two faces are one touch over that lens, as two cylinders side by side
/// are, and the edge touches with them.
fn parts(
    (body, ed): (&Brep, Edge<'_>),
    wall: &Surface,
    at: [Point3; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let chord = at[0].distance(at[1]);
    for p in at {
        let Some(n) = normal(wall, p, budget, stop)? else {
            return Ok(false);
        };
        for fin in ed.fins() {
            let Some(g) = body.face(fin.face) else {
                return Ok(false);
            };
            let Some(m) = normal(g.surface(), p, budget, stop)? else {
                return Ok(false);
            };
            if m.cross(n).length() * chord <= 4.0 * reach {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The crossings of the circle edge `ed` with the NURBS face `fc` either side of its touch at
/// `at`, each proved ([`net_crossings`]) and farther apart than `reach`, where the faces beside
/// the edge cross the net there too ([`parts`]). `None` where the touch stands.
///
/// # Errors
///
/// The drops' onto the surfaces.
// perf: per tangent hit of a circle on a net, one proof ([`net_crossings`]), and where it holds
// one drop per face at each crossing.
pub(crate) fn on_net(
    (body, ed): (&Brep, Edge<'_>),
    fc: Face<'_>,
    at: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<NetCrossing>>, SurfaceError> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = ed.shape()
    else {
        return Ok(None);
    };
    let out = curve.point(at) - c.frame().origin();
    let step = (c.frame().z().as_vec().cross(out) * c.sense().sign(), -out);
    let wall = fc.surface();
    let dip = net_crossings(curve, step, *interval, wall, at, reach, budget, stop)?;
    let Some(LineDip::Two([x, y])) = dip else {
        return Ok(None);
    };
    // Proved apart by more than the reach and both bounds; each must be near its root as well.
    let far = x.bound.max(y.bound);
    if far.is_nan() || far > PLACED * reach {
        return Ok(None);
    }
    let places = [x.point, y.point];
    Ok(parts((body, ed), wall, places, reach, budget, stop)?.then(|| vec![x, y]))
}

/// Whether `fc` and every curved face beside the circle edge `ed` stand on one side of the edge's
/// plane, each read at the middle of its box.
pub(crate) fn one_side((body, ed): (&Brep, Edge<'_>), fc: Face<'_>) -> bool {
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = ed.shape()
    else {
        return false;
    };
    let Some(h) = height(c, fc) else {
        return false;
    };
    ed.fins()
        .filter_map(|x| body.face(x.face))
        .filter(|g| !matches!(g.surface(), Surface::Plane(_)))
        .all(|g| height(c, g).is_some_and(|k| h * k > 0.0))
}

/// Whether the walls beside the circle edge `ed`, a hair through `wall` at its point `p`, go deeper
/// through it as they leave the edge, so that the sections lead away from the crossings. `false`
/// too where the rounding of the coordinates explains the dip.
///
/// # Errors
///
/// The drops' onto the surfaces.
// perf: two drops, asked only where the crossings are proved.
pub(crate) fn opens(
    (body, ed): (&Brep, Edge<'_>),
    wall: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = ed.shape()
    else {
        return Ok(false);
    };
    let above = [Approach::Above; 2];
    let at = wall.invert(p, None, None, budget, stop)?.into_foot().at;
    let Some(n) = wall.normal(at, above).map(UnitVec3::as_vec) else {
        return Ok(false);
    };
    let dip = (p - wall.point(at)).dot(n);
    // Each operand's placement rounds its coordinates on its own: a few roundings of their size.
    let size = [p, c.frame().origin()]
        .into_iter()
        .map(|q| (q - Point3::ORIGIN).length())
        .fold(c.radius().mm(), f64::max);
    if dip.abs() <= 16.0 * f64::EPSILON * size {
        return Ok(false);
    }
    let z = c.frame().z().as_vec();
    let along = z.cross(p - c.frame().origin());
    for g in ed.fins().filter_map(|x| body.face(x.face)) {
        if matches!(g.surface(), Surface::Plane(_)) {
            continue;
        }
        let (Some(m), Some(k)) = (normal(g.surface(), p, budget, stop)?, height(c, g)) else {
            return Ok(false);
        };
        // Along the wall, square to the edge, into the face.
        let into = m.cross(along);
        let into = into * (into.dot(z) * k).signum();
        if into.dot(n) * dip <= 0.0 {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far the middle of the face `g`'s box stands from the plane of `c`, along its normal.
fn height(c: &Circle, g: Face<'_>) -> Option<f64> {
    let at = g.surface().point(g.uv_box()?.mid());
    Some((at - c.frame().origin()).dot(c.frame().z().as_vec()))
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    const REACH: f64 = 1e-5;
    const R: f64 = 10.0;
    const WALL: f64 = 9.25;
    const DIP: f64 = 1e-8;

    /// A circle of radius 10 and a wall of radius 9.25 that it dips through by 1e-8, deepest at
    /// the circle's parameter `t`.
    fn rim(sense: Sense, t: f64) -> (Circle, Surface) {
        let c = Circle::new(Frame::WORLD, Length::from_mm(R), sense).unwrap();
        let out = (c.point(t) - Point3::ORIGIN) * (1.0 / R);
        let at = Point3::ORIGIN + out * (R - WALL + DIP);
        let axis = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(WALL), Sense::Forward).unwrap());
        (c, wall)
    }

    /// The crossings the two radii and the axes' distance give: half their chord.
    fn half_chord() -> f64 {
        let d = R - WALL + DIP;
        let x = (d * d + (R - WALL) * (R + WALL)) / (2.0 * d);
        ((R - x) * (R + x)).sqrt()
    }

    /// Both senses, plain and many turns on: two places on both circles, each its share of the
    /// chord from the deepest point, in the order of the parameter.
    #[test]
    fn the_places_handed_back_are_the_crossings() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for t in [0.0, 0.7, 4.0, TAU * 1024.0, -TAU * 65536.0] {
                let (c, wall) = rim(sense, t);
                let whole = Extent1d::new(t - 1.0, t + 1.0).unwrap();
                let ts = roots(&c, whole, &wall, t, REACH).unwrap();
                assert!(ts[0] < t && t < ts[1], "{sense:?} {t}: {ts:?}");
                let Surface::Cylinder(k) = &wall else {
                    unreachable!()
                };
                for x in ts {
                    let p = c.point(x);
                    let on_wall = (p - k.frame().origin()).length() - WALL;
                    assert!(
                        on_wall.abs() < 1e-9,
                        "{sense:?} {t}: {on_wall:e} off the wall"
                    );
                    let half = p.distance(c.point(t));
                    assert!(
                        (half - half_chord()).abs() < 1e-6,
                        "{sense:?} {t}: {half:e}"
                    );
                }
            }
        }
    }

    /// The deepest point on the edge's own seam: one crossing is found a turn on, and is the same
    /// place.
    #[test]
    fn a_crossing_past_the_seam_is_handed_back_a_turn_on() {
        for sense in [Sense::Forward, Sense::Reversed] {
            let (c, wall) = rim(sense, 0.0);
            let turn = Extent1d::new(0.0, TAU).unwrap();
            let [lo, hi] = roots(&c, turn, &wall, 0.0, REACH).unwrap();
            assert!(turn.max() - lo < 1e-3 && hi < 1e-3, "{sense:?}: {lo} {hi}");
            let apart = c.point(lo).distance(c.point(hi));
            assert!(
                (apart - 2.0 * half_chord()).abs() < 1e-6,
                "{sense:?}: {apart:e}"
            );
        }
    }

    /// 2^40 turns on, two neighbouring parameters stand 1e-2 mm apart, wider than the crossings:
    /// none can be handed back. At 2^33 they stand 7.6e-5 apart, so two different ones would be
    /// found, each farther from its crossing than half the reach may allow: still a touch.
    #[test]
    fn parameters_too_coarse_for_the_crossings_keep_the_touch() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for turns in [40, 33] {
                let t = TAU * fmath::powi(2.0, turns);
                let (c, wall) = rim(sense, t);
                let near = Extent1d::new(t - 1.0, t + 1.0).unwrap();
                let half = half_chord() / R;
                assert_eq!(t - half == t + half, turns == 40);
                assert_eq!(roots(&c, near, &wall, t, REACH), None, "{sense:?} {turns}");
                // and with the crossings sought a turn on
                let turn = Extent1d::new(t, t + TAU).unwrap();
                assert_eq!(roots(&c, turn, &wall, t, REACH), None, "{sense:?} {turns}");
            }
        }
    }

    /// A leaning circle 2^40 out along X, where neighbouring coordinates stand 2.4e-4 apart: the
    /// crossings' 3.1e-5 in X rounds away, nearly all of it square to the circle's plane. In that
    /// plane they are 6.3e-7 off, so only the third coordinate tells. The same circle at the
    /// origin gives both.
    #[test]
    fn places_rounded_off_the_circles_plane_keep_the_touch() {
        let z = Vec3::new((1.0_f64 - 0.02 * 0.02).sqrt(), 0.0, 0.02);
        for sense in [Sense::Forward, Sense::Reversed] {
            for (out, found) in [(0.0, true), (fmath::powi(2.0, 40), false)] {
                let at = |y| Frame::from_axes(Point3::new(out, y, 0.0), Vec3::Y, z).unwrap();
                let c = Circle::new(at(0.0), Length::from_mm(R), sense).unwrap();
                let wall = Cylinder::new(at(R - WALL + DIP), Length::from_mm(WALL), Sense::Forward);
                let wall = Surface::Cylinder(wall.unwrap());
                let near = Extent1d::new(-1.0, 1.0).unwrap();
                let ts = roots(&c, near, &wall, 0.0, REACH);
                assert_eq!(ts.is_some(), found, "{sense:?} {out}: {ts:?}");
            }
        }
    }
}
