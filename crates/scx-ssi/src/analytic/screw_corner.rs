// Written for solidcorex. Apache-2.0.
//! The walls one screw stands on the edges of one profile face that meet at a corner, in
//! closed form (BB2: brep-bench `fine-thread-with-sharp-crests`). On a fine screw the walls
//! of two such edges are nearly tangent along the corner's path (their normals are apart by
//! about the lift's angle, `lambda` over the corner's distance from the axis), and the general
//! tracer cannot follow them. The screw with no law moves every profile point rigidly, so:
//!
//! - **two lines square to the axis** ([`square_pair`]): the screw carries the plane square
//!   to its axis at the height `h` to the plane at `h + lambda theta`, so the first wall at
//!   the angle `theta` and the second at `theta'` share a plane only where `theta' = theta +
//!   delta`, `delta` the second's height below the first's over `lambda` (`lambda` is not
//!   zero for a screw), and there they are the first generator and the second turned by
//!   `delta`, both turned by `theta`, which meet only at their crossing turned with them. The
//!   intersection is that crossing's path, exactly: [`scx_surface::Screw::path`], on the
//!   net's `u`. At one height (`delta = 0`) it is the corner's path, the edge the screw build
//!   gives the corner; lines that so turned stay apart do not meet.
//! - **a wall against a line along the axis** ([`axial_band`]): the second wall is the band
//!   of the cylinder of the line's radius `rho` between the heights its generator spans,
//!   lifted by `lambda theta'`. A point of the first wall is at `rho` only on its profile's
//!   crossings of that radius, so the intersection is those crossings' paths (the rows the
//!   screw cylinder section takes, [`super::screw::screw_cylinder`]), each where its height
//!   falls in the band: the row at the angle `theta` meets the band's row at `theta + phi +
//!   tau n` (`phi` the crossing's angle from the line's) at one height of the line, the
//!   same for the whole row, so per whole turn `n` a row lies on the band over the turns
//!   both windows share, or nowhere. A face's top edge against its upright side edge gives
//!   the corner's path (`n = 0`) and the far crossing's row a turn on.
//!
//! The pin traces these pairs with its general intersector on its nets; here the answer is the
//! same curves in closed form (the corner's path is the edge the screw build gives the
//! corner).

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Definition, Motion, Procedural, Screw, phased_helix};

use super::screw::{ARC_SLACK, MAX_TURNS, MIN_SINE, crossings, on_cylinder, straight_spans};
use super::twin;
use super::{Contact, GivenPcurve, Intersection, IntersectionCurve};

/// A sweep of a line by a screw with no law: the screw, the generator's `o + t d`.
pub(super) fn screwed_line(p: &Procedural) -> Option<(&Screw, Point3, Vec3)> {
    twin::screwed_line(p).filter(|(m, _, _)| m.law().is_none())
}

/// The side of `[v0, v1]` a parameter `v` at or near one of its ends is approached from.
pub(super) fn side(v: f64, v0: f64, v1: f64) -> Approach {
    if (v - v1).abs() < (v - v0).abs() {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// One wall's side of a corner path ([`given`]): the wall, its profile point the path is the
/// helix of (on the first) or passes through (on the second), that point's generator
/// parameter, and the generator's speed there (a line's direction's length; NaN where not
/// known, which refuses a parameter past the range).
pub(super) struct OnWall<'a> {
    pub(super) wall: &'a Procedural,
    pub(super) at: Point3,
    pub(super) v: f64,
    pub(super) speed: f64,
}

/// The exact pcurves of the path `m` gives `first.at` (its net row, the curve a closed form
/// here answers) on both walls, over the curve's `span`, the curve read forward (`u` the
/// first's net `u`) or reversed (`-u`): on the first wall the iso line `(u, v)`, on the second
/// the helix's row at its own `v`, `u' = param_at(turn_at(u) - phi)` ([`phased_helix`], exact
/// to the rounding). The fitter's foot on the second wall's net would sit up to both nets'
/// bounds off the path, past the warm foot's acceptance, and so be found by global inversion
/// per sample (`sweep-solid6` handoff); the closed form knows the exact `(u, v)` and gives
/// it. A generator parameter past its wall's range is taken at the range's end, the move
/// added to the gap. Each gap bounds `|S(p(t)) - C(t)|` on the definition and on the net:
/// the curve is the first's net row (within the first's bound of the definition, which is
/// the helix), the second's definition is that helix to [`PhasedRow::apart`], and its net
/// within its bound of it; `rounding` is the construction's. `None` where the helix leaves
/// the second's turn by more than `reach` (the general method answers those). The second wall
/// is read on its own screw `mb`, one motion with `m` (one axis line and pitch; its net's `u`
/// may differ), which [`phased_helix`] checks.
///
/// [`PhasedRow::apart`]: scx_surface::PhasedRow::apart
pub(super) fn given(
    [m, mb]: [&Screw; 2],
    first: &OnWall<'_>,
    second: &OnWall<'_>,
    forward: bool,
    span: Extent1d,
    reach: f64,
    rounding: f64,
) -> Option<[GivenPcurve; 2]> {
    // A generator parameter within its sweep's range, and how far that moves its point.
    let held = |w: &OnWall<'_>| -> Option<(f64, f64)> {
        let Definition::Sweep(sw) = w.wall.definition() else {
            return None;
        };
        let r = sw.range();
        let v = w.v.clamp(r.min(), r.max());
        let moved = if v == w.v {
            0.0
        } else {
            (v - w.v).abs() * w.speed
        };
        Some((v, moved))
    };
    let ((va, moved_a), (vb, moved_b)) = (held(first)?, held(second)?);
    let su = if forward { 1.0 } else { -1.0 };
    let on_first = NurbsCurve::new(
        KnotVector::new(1, vec![span.min(), span.min(), span.max(), span.max()]).ok()?,
        vec![[su * span.min(), va], [su * span.max(), va]],
        None,
    )
    .ok()?;
    let row = phased_helix(m, first.at, mb, (second.at, vb), (0.0, su), span, reach)?;
    let Curve2::Nurbs(on_second) = row.pcurve else {
        return None;
    };
    let (ba, bb) = (first.wall.bound(), second.wall.bound());
    let gap_a = ba + moved_a + rounding;
    let gap_b = ba + bb + row.apart + moved_b + rounding;
    if !(gap_a.is_finite() && gap_b.is_finite()) {
        return None;
    }
    Some([
        GivenPcurve {
            curve: on_first,
            gap: Length::from_mm(gap_a),
        },
        GivenPcurve {
            curve: std::sync::Arc::unwrap_or_clone(on_second),
            gap: Length::from_mm(gap_b),
        },
    ])
}

/// The distance between the segments `[p0, p1]` and `[q0, q1]`, all square to the axis
/// (flat parts): zero where they cross, else the least of the ends' distances to the other.
fn segments_apart(p0: Vec3, p1: Vec3, q0: Vec3, q1: Vec3) -> f64 {
    let to_segment = |x: Vec3, a: Vec3, b: Vec3| {
        scx_num::line::distance_to_segment(x.to_point(), a.to_point(), b.to_point())
    };
    let (dp, dq) = (p1 - p0, q1 - q0);
    let n = dp.cross(dq);
    let nn = n.dot(n);
    if nn > 0.0 {
        let w = q0 - p0;
        let s = w.cross(dq).dot(n) / nn;
        let t = w.cross(dp).dot(n) / nn;
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            return 0.0;
        }
    }
    to_segment(p0, q0, q1)
        .min(to_segment(p1, q0, q1))
        .min(to_segment(q0, p0, p1))
        .min(to_segment(q1, p0, p1))
}

/// Two sweeps by one screw (equal records, no law) of lines square to its axis, `x` over
/// `ae` and `y` over `be` (module docs): the path of the point where the first line meets
/// the second turned by `delta`, the turn that brings the second's height to the first's.
/// [`Intersection::Empty`] where the lines, so turned, stay apart in their plane by more
/// than `tol`, the turn a height within `tol` gives the second and the surfaces' bounds.
/// `None` where they are not that pair, a line leans off square by more than a thousandth
/// of `tol` over its extent, the lines are near parallel, the crossing is outside either
/// generator by more than `tol`, the path stands from the walls by more than `tol`, or the
/// patches share no turn there (the general method answers those).
pub(super) fn square_pair(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((m, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if m != mb || !(tol > 0.0) {
        return None;
    }
    let (Definition::Sweep(sa), Definition::Sweep(sb)) = (x.definition(), y.definition()) else {
        return None;
    };
    let (o, k) = (m.origin(), m.axis().as_vec());
    let lambda = m.pitch() / TAU;
    if !(lambda.abs() > 0.0) {
        return None;
    }
    let flat = |v: Vec3| v - k * v.dot(k);
    let height = |q: Point3| (q - o).dot(k);
    // The generators' windows, and how far each leans off square over its window: a line
    // within `lean` of the plane square to the axis at its origin's height.
    let window = |e: &Extent2d, r: Extent1d| (e.min().y.max(r.min()), e.max().y.min(r.max()));
    let ((a0, a1), (b0, b1)) = (window(ae, sa.range()), window(be, sb.range()));
    if !(a0 < a1 && b0 < b1) {
        return None;
    }
    let lean_a = ad.dot(k).abs() * a0.abs().max(a1.abs());
    let lean_b = bd.dot(k).abs() * b0.abs().max(b1.abs());
    if !(lean_a <= 1e-3 * tol && lean_b <= 1e-3 * tol) {
        return None;
    }
    // The second turned by `delta` stands at the first's height.
    let delta = (height(ao) - height(bo)) / lambda;
    let (sd, cd) = scx_num::fmath::sin_cos(delta);
    let turned = |v: Vec3| v * cd + k.cross(v) * sd;
    let (pa, fa) = (flat(ao - o), flat(ad));
    let (pb, fb) = (turned(flat(bo - o)), turned(flat(bd)));
    let (la, lb) = (fa.length(), fb.length());
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    let reach =
        (pa.length() + la * a0.abs().max(a1.abs())).max(pb.length() + lb * b0.abs().max(b1.abs()));
    let rounding = 64.0 * f64::EPSILON * (reach + height(ao).abs() + height(bo).abs());
    // The path is the first's net row through the crossing: it turns the crossing exactly
    // and lifts it within the net's bound of the definition, where the second's definition
    // has the same height at the same place.
    let base = lean_a + lean_b + rounding + x.bound().max(y.bound());
    // Two places within `tol` are at heights within `tol`, where the second is turned by
    // at most `tol / lambda` from `delta`, which moves it by that times its reach.
    let apart = segments_apart(pa + fa * a0, pa + fa * a1, pb + fb * b0, pb + fb * b1);
    if apart - tol / lambda.abs() * reach > tol + base {
        return Some(Intersection::Empty);
    }
    let sine = fa.cross(fb).length() / (la * lb);
    if !(sine > MIN_SINE) {
        return None;
    }
    // Where they meet in the plane: `pa + s fa = pb + t fb`.
    let w = pb - pa;
    let n = fa.cross(fb);
    let nn = n.dot(n);
    let s = w.cross(fb).dot(n) / nn;
    let t = w.cross(fa).dot(n) / nn;
    let inside = |v: f64, v0: f64, v1: f64, l: f64| v >= v0 - tol / l && v <= v1 + tol / l;
    if !(inside(s, a0, a1, la) && inside(t, b0, b1, lb)) {
        return None;
    }
    if !(base <= tol) {
        return None;
    }
    // The turns both windows share: the first at `theta`, the second at `theta + delta`.
    let turn = m.turn();
    let ua = [ae.min().x.max(turn.min()), ae.max().x.min(turn.max())];
    let ub = [be.min().x.max(turn.min()), be.max().x.min(turn.max())];
    if !(ua[0] < ua[1] && ub[0] < ub[1]) {
        return None;
    }
    let (ta0, ta1) = (m.turn_at(ua[0]), m.turn_at(ua[1]));
    let (tb0, tb1) = (m.turn_at(ub[0]) - delta, m.turn_at(ub[1]) - delta);
    let (th0, th1) = (ta0.max(tb0), ta1.min(tb1));
    if !(th0 < th1) {
        return None;
    }
    let u0 = if th0 == ta0 { ua[0] } else { m.param_at(th0) };
    let u1 = if th1 == ta1 { ua[1] } else { m.param_at(th1) };
    if !(u0 < u1) {
        return None;
    }
    let path = m.path(ao + ad * s).ok()?;
    // The direction `n_first x n_second` at the middle against the path's own tangent (the
    // turn grows with `u`): the screw carries both walls along the path, so it holds along it.
    let mid = 0.5 * (u0 + u1);
    let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
    let tangent = k.cross(flat(at - o)) + k * lambda;
    let na = x
        .normal(
            Point2::new(mid, s.clamp(a0, a1)),
            [Approach::Above, side(s, a0, a1)],
        )?
        .as_vec();
    let mid_b = m.param_at(m.turn_at(mid) + delta);
    let nb = y
        .normal(
            Point2::new(mid_b, t.clamp(b0, b1)),
            [Approach::Above, side(t, b0, b1)],
        )?
        .as_vec();
    let along = na.cross(nb);
    let forward = tangent.dot(along);
    if !(forward.abs() > 0.0) {
        return None;
    }
    let (curve, span) = if forward > 0.0 {
        (path, Extent1d::new(u0, u1)?)
    } else {
        (path.reversed(), Extent1d::new(-u1, -u0)?)
    };
    let [on_x, on_y] = given(
        [m, m],
        &OnWall {
            wall: x,
            at: ao + ad * s,
            v: s,
            speed: ad.length(),
        },
        &OnWall {
            wall: y,
            at: bo + bd * t,
            v: t,
            speed: bd.length(),
        },
        forward > 0.0,
        span,
        tol,
        rounding,
    )?;
    Some(Intersection::Pieces {
        curves: vec![IntersectionCurve {
            pcurves: [Some(on_x), Some(on_y)],
            ..IntersectionCurve::new(Curve::Nurbs(curve.into()), span, Contact::Transversal)
        }],
        points: Vec::new(),
    })
}

/// A wall over `we` against a band over `be`, both sweeps by one screw (equal records, no
/// law), the band's generator a line along the axis (module docs): the rows of the wall's
/// crossings of the band's radius, each kept over the turns where its height falls in the
/// band. Each curve runs along `n_first x n_second`, the wall first when `wall_first`. `None`
/// where they are not that pair, the band's generator leans off its radius by more than a
/// thousandth of `tol` over its extent, a crossing grazes the radius, a curve stands from the
/// surfaces by more than `tol`, or nothing lies inside both extents (the general method
/// answers those); [`Intersection::Empty`] where the wall's profile stays clear of the
/// radius by more than `tol` and the surfaces' bounds.
fn wall_band(
    wall: &Procedural,
    we: &Extent2d,
    band: &Procedural,
    be: &Extent2d,
    tol: f64,
    wall_first: bool,
) -> Option<Intersection> {
    let Definition::Sweep(sw) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sw.motion() else {
        return None;
    };
    let Definition::Sweep(bs) = band.definition() else {
        return None;
    };
    let (mb, bo, bd) = screwed_line(band)?;
    if m.law().is_some() || m != mb || !(tol > 0.0) {
        return None;
    }
    let (o, k) = (m.origin(), m.axis().as_vec());
    let lambda = m.pitch() / TAU;
    let flat = |v: Vec3| v - k * v.dot(k);
    let height = |p: Point3| (p - o).dot(k);
    // The band: its generator's window, its rise per unit of `v`, its radius at the middle
    // and how far the generator leans off that radius over the window (the band stands
    // within `lean` of the cylinder band of that radius, at the same heights).
    let brange = bs.range();
    let (b0, b1) = (be.min().y.max(brange.min()), be.max().y.min(brange.max()));
    let rise = bd.dot(k);
    if !(b0 < b1 && rise.abs() > 0.0) {
        return None;
    }
    let lean = flat(bd).length() * (b1 - b0);
    let pb = flat(bo + bd * (0.5 * (b0 + b1)) - o);
    let rho = pb.length();
    if !(rho > 0.0 && lean <= 1e-3 * tol) {
        return None;
    }
    let (e, f) = (pb / rho, k.cross(pb / rho));
    let hb = height(bo);
    // The wall's profile crossings of the radius (as [`super::screw::screw_cylinder`]).
    let range = sw.range();
    let (lo, hi) = (we.min().y.max(range.min()), we.max().y.min(range.max()));
    let spans = straight_spans(&sw.generator(), range)?;
    let roots = crossings(&spans, o, k, rho, [lo, hi], tol)?;
    let reach = rho + (bo - o).length() + bd.length() * b0.abs().max(b1.abs());
    let rounding = 64.0 * f64::EPSILON * reach;
    // The row is the wall's net row through the crossing: it turns the crossing exactly and
    // lifts it within the net's bound of the definition, where the band's definition has the
    // same height at the same place.
    let surfaces = 2.0 * ARC_SLACK * rho + lean + rounding + wall.bound().max(band.bound());
    if roots.is_empty() {
        return super::screw::clear_of(&spans, o, k, rho, [lo, hi], tol + surfaces)
            .then_some(Intersection::Empty);
    }
    // The windows as the definition's angles, both on one turn: `turn_at` is monotone.
    let turn = m.turn();
    let ux = [we.min().x.max(turn.min()), we.max().x.min(turn.max())];
    let uy = [be.min().x.max(turn.min()), be.max().x.min(turn.max())];
    if !(ux[0] < ux[1] && uy[0] < uy[1]) {
        return None;
    }
    let (tx0, tx1) = (m.turn_at(ux[0]), m.turn_at(ux[1]));
    let (ty0, ty1) = (m.turn_at(uy[0]), m.turn_at(uy[1]));
    let slack = tol / rise.abs();
    let mut curves = Vec::new();
    for root in roots {
        let q = flat(root.at - o);
        let residual = (q.length() - rho).abs();
        let path = m.path(root.at).ok()?;
        let off_radius = on_cylinder(&path, o, k, q.length())?;
        let deviation = residual + off_radius + surfaces;
        if !(deviation <= tol) {
            return None;
        }
        // The wall's row through the crossing at the angle `theta` is where the band's row
        // is at `theta + shift`, `shift = phi + tau n` (`phi` the crossing's angle from the
        // band's), at the band's `v` whose height matches: `hq + lambda theta = hb + rise t +
        // lambda (theta + shift)`, one `t` for the whole row.
        let phi = scx_num::fmath::atan2(q.dot(f), q.dot(e));
        let hq = height(root.at);
        let first = ((ty0 - tx1 - phi) / TAU).ceil();
        let last = ((ty1 - tx0 - phi) / TAU).floor();
        if !(first.is_finite() && last.is_finite() && last - first <= MAX_TURNS) {
            return None;
        }
        let mut n = first;
        while n <= last {
            let shift = phi + TAU * n;
            n += 1.0;
            let t = (hq - hb - lambda * shift) / rise;
            if !(t >= b0 - slack && t <= b1 + slack) {
                continue;
            }
            // A row past the band's end (within `tol`) stands that far from it.
            let past = rise.abs() * (b0 - t).max(t - b1).max(0.0);
            if !(deviation + past <= tol) {
                return None;
            }
            let (th0, th1) = (tx0.max(ty0 - shift), tx1.min(ty1 - shift));
            if !(th0 < th1) {
                continue;
            }
            let u0 = if th0 == tx0 { ux[0] } else { m.param_at(th0) };
            let u1 = if th1 == tx1 { ux[1] } else { m.param_at(th1) };
            if !(u0 < u1) {
                continue;
            }
            // The direction `n_first x n_second` at the middle against the row's own tangent
            // (the turn grows with `u`): the screw carries both walls along the row, so it
            // holds along it.
            let mid = 0.5 * (u0 + u1);
            let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
            let tangent = k.cross(flat(at - o)) + k * lambda;
            let n_wall = wall
                .normal(Point2::new(mid, root.v), [Approach::Above, root.side])?
                .as_vec();
            let ub = m.param_at(m.turn_at(mid) + shift);
            let n_band = band
                .normal(
                    Point2::new(ub, t.clamp(b0, b1)),
                    [Approach::Above, side(t, b0, b1)],
                )?
                .as_vec();
            let along = if wall_first {
                n_wall.cross(n_band)
            } else {
                n_band.cross(n_wall)
            };
            let forward = tangent.dot(along);
            if !(forward.abs() > 0.0) {
                return None;
            }
            let (curve, span) = if forward > 0.0 {
                (path.clone(), Extent1d::new(u0, u1)?)
            } else {
                (path.reversed(), Extent1d::new(-u1, -u0)?)
            };
            let [on_wall, on_band] = given(
                [m, m],
                &OnWall {
                    wall,
                    at: root.at,
                    v: root.v,
                    speed: f64::NAN,
                },
                &OnWall {
                    wall: band,
                    at: bo + bd * t,
                    v: t,
                    speed: bd.length(),
                },
                forward > 0.0,
                span,
                tol,
                rounding,
            )?;
            let pcurves = if wall_first {
                [Some(on_wall), Some(on_band)]
            } else {
                [Some(on_band), Some(on_wall)]
            };
            curves.push(IntersectionCurve {
                pcurves,
                ..IntersectionCurve::new(Curve::Nurbs(curve.into()), span, Contact::Transversal)
            });
        }
    }
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// A screw wall against a screwed line along the axis, in either order ([`wall_band`]).
pub(super) fn axial_band(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    wall_band(x, ae, y, be, tol, true).or_else(|| wall_band(y, be, x, ae, tol, false))
}
