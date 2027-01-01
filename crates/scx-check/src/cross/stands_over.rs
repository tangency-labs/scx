// Written for solidcorex. Apache-2.0.
//! A net that stands over the rim of a wall it meets in one point (row `PF13292`; the `cross` module
//! doc, "A net over a wall's rim").
//!
//! A shell open at a rounded foot leaves such a pair at each corner of the opening: the patch
//! between two rounds runs down to a point, and the walls of the step below it end at that height.
//! The patch is tangent there to the plane of the walls' upper rims, its surface and the wall's both
//! run on past the point, and at a sharp corner they cross again so near it that the search ran to
//! its limit. Yet the wall has no point over that plane, and the patch none under it by more than its
//! fit leaves (its poles came to 1.8e-6 mm under it on a box of 60 mm).
//!
//! **The proof.** Let `V` be the shared vertex, `W` the wall, `N` the net and `n` a unit vector, any
//! one: a choice of method. Heights are `h(p) = n . (p - V)`.
//! - *The net.* `h >= -d` on `N`: its points lie in the hull of its poles, whose weights are positive
//!   ([`heights_of`]).
//! - *The rim.* `h <= e` on `W`'s rim: on each edge's curve by its enclosed heights
//!   ([`Curve::heights_over`](scx_curve::Curve::heights_over)), and on the pcurve's image, where the
//!   face ends, by the use's proved distance `g` from the curve ([`trim_bound_until`]) on top.
//! - *The climb.* One direction `t` of `W`'s parameters has `n . (S_u, S_v) t >= c > 0` over the face's
//!   whole uv box, and `|(S_u, S_v) t| <= s` there.
//! - A common point `p` has `h(p) >= -d`, and lies in `W`'s region of the plane of its parameters.
//!   The region is bounded and its boundary is the pcurves of the rim, none of them a seam, so the
//!   way from `p` along `t` leaves it at a point `q` of a pcurve, and the box holds all of the way.
//!   Its height only climbs, to `e` at most, so the way is at most `(e + d) / c` long in the
//!   parameters and `(e + d) s / c` in space. From `q` the edge is within `g`. So `p` is within
//!   `(e + d) s / c + g` of `W`'s boundary, which bounds its depth (the `cross` module doc, "Depth").
//!
//! **Which `n`.** Square to an edge of `W` at `V` and to `W`'s normal, away from `W`: in it the wall
//! ends at that edge. `W` may be any surface whose heights climb over the whole box, a plane, its
//! spline copy or a cylinder with its rim square to the axis.
//!
//! What is not proved is not told, and the pair is asked as before.

use scx_brep::{EdgeShape, Face, PaidRegion, Use, UseGeom, VertexId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Along, AlongForm};

use super::balls::stated;
use super::band::crease::halves::{HalvesEnd, heights_of};
use super::{Corner, Halt, WITHIN, seam};
use crate::gaps::trim_bound_until;

/// The uses read for a unit of work.
const READS: usize = 64;

/// The most patches of a wall's surface whose slopes are read at once: a choice of method. A wall of
/// more is not one that climbs one way over its whole box as a flat copy does.
const PATCHES: usize = 64;

/// Whether every common point of `faces`, which meet at `corners` and share no edge, is proved within
/// `allowed` of the boundary of one of them, as the module doc says.
///
/// perf: PF13292: such a pair with a net pays for a walk over the uses of both faces at each shared
/// vertex, and reads the net's poles and the wall's rim only where the net's own corners stand over it.
///
/// # Errors
///
/// [`Halt::Exhausted`] where `budget` ran out and [`Halt::Cancelled`] where `stop` was set.
pub(super) fn meets_at_a_rim(
    faces: [Face<'_>; 2],
    corners: &[Corner],
    (allowed, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let [a, b] = faces;
    for (net, wall) in [(a, b), (b, a)] {
        if net.surface().exact_net().is_none() {
            continue;
        }
        for &Corner { vertex, at, .. } in corners {
            for up in ways_up(wall, vertex, at, budget, stop)? {
                if stands_over(net, wall, (at, up), (allowed, zone), budget, stop)? {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Asks the stop and pays for the use `k` of a walk, a unit for every [`READS`] of them.
fn step(k: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    if k.is_multiple_of(READS) {
        stop.check().map_err(|_| Halt::Cancelled)?;
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
    }
    Ok(())
}

/// The unit vectors square to `wall`'s normal and to an edge of it at `vertex`, away from the wall.
fn ways_up(
    wall: Face<'_>,
    vertex: VertexId,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<UnitVec3>, Halt> {
    let mut out = Vec::new();
    let Some(uv) = wall.uv_box() else {
        return Ok(out);
    };
    let middle = wall.surface().point(uv.mid());
    for (k, u) in wall.uses().enumerate() {
        step(k, budget, stop)?;
        let e = u.edge();
        let ends = [e.start().id() == vertex, e.end().id() == vertex];
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: trim, .. }) =
            (e.shape(), u.geom())
        else {
            continue;
        };
        let (t, side) = match ends {
            [true, _] => (interval.min(), Approach::Above),
            [_, true] => (interval.max(), Approach::Below),
            _ => continue,
        };
        let (Some(along), Some(out_of)) = (
            curve.tangent_dir(t, side),
            wall.surface().normal(trim.point(t), [side; 2]),
        ) else {
            continue;
        };
        let Some(up) = out_of.as_vec().cross(along.as_vec()).normalized() else {
            continue;
        };
        let height = (middle - at).dot(up.as_vec());
        if height < 0.0 {
            out.push(up);
        } else if height > 0.0 {
            out.push(-up);
        }
    }
    Ok(out)
}

/// The proof of the module doc for `net` over `wall`, with heights along `up` from `at`.
fn stands_over(
    net: Face<'_>,
    wall: Face<'_>,
    (at, up): (Point3, UnitVec3),
    (allowed, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    // Turns down most pairs: a corner of the net under the rim, or one of the wall over it.
    for (face, sign) in [(net, 1.0), (wall, -1.0)] {
        for (k, u) in face.uses().enumerate() {
            step(k, budget, stop)?;
            let height = sign * (u.start().point() - at).dot(up.as_vec());
            if height.is_nan() || height < -allowed {
                return Ok(false);
            }
        }
    }
    let Some(uv) = wall.uv_box() else {
        return Ok(false);
    };
    let Some(slope) = climb(wall, up.as_vec(), uv, budget, stop)? else {
        return Ok(false);
    };
    let held = heights_of(net, up.as_vec(), budget, stop).map_err(|end| match end {
        HalvesEnd::Exhausted => Halt::Exhausted,
        HalvesEnd::Cancelled => Halt::Cancelled,
    })?;
    let [x, y, z] = [up.x, up.y, up.z].map(Ivl::from);
    let base = x * Ivl::from(at.x) + y * Ivl::from(at.y) + z * Ivl::from(at.z);
    let Some(under) = held.map(|h| -(h - base).lo) else {
        return Ok(false);
    };
    // The depth of a common point where the rim is at most `rim` high on its curves and its trims
    // within `gap` of them.
    let depth = |rim: f64, gap: f64| {
        let way = (Ivl::from(rim) + Ivl::from(gap) + Ivl::from(under)) * slope + Ivl::from(gap);
        way.hi.max(gap)
    };
    let room = allowed / (1.0 + 16.0 * f64::EPSILON);
    let over = |rim: f64, gap: f64| {
        let depth = depth(rim, gap);
        depth.is_nan() || depth > room
    };
    if over(0.0, 0.0) {
        return Ok(false);
    }
    let mut rim = 0.0_f64;
    let mut given = 0.0_f64;
    for u in wall.uses() {
        stop.check().map_err(|_| Halt::Cancelled)?;
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let e = u.edge();
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { .. }, false) =
            (e.shape(), u.geom(), seam(e, wall))
        else {
            return Ok(false);
        };
        let read = curve.heights_over(*interval, at, up, allowed * WITHIN, budget, stop);
        rim = match read {
            Ok(Some(reach)) => rim.max(reach.most.hi),
            Err(CurveError::Stopped) => return Err(Halt::Cancelled),
            Err(CurveError::Exhausted(_)) => return Err(Halt::Exhausted),
            Ok(None) | Err(_) => return Ok(false),
        };
        given = given.max(stated(u, zone));
        if over(rim, 0.0) {
            return Ok(false);
        }
    }
    let region = PaidRegion::read(wall.record().clone(), &mut |units| {
        stop.check().map_err(|_| Halt::Cancelled)?;
        budget.charge(units).map_err(|_| Halt::Exhausted)
    })?;
    if region.is_bounded() != Some(true) {
        return Ok(false);
    }
    if !over(rim, given) {
        return Ok(true);
    }
    // What is stated of the trims is too wide: their distances are measured.
    let mut gap = 0.0_f64;
    for u in wall.uses() {
        let Some(lift) = measured(u, zone, budget, stop)? else {
            return Ok(false);
        };
        gap = gap.max(lift);
        if over(rim, gap) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far `u`'s trim lies from its edge, as the gaps measure it.
fn measured(u: Use<'_>, zone: f64, budget: &mut Budget, stop: &Stop) -> Result<Option<f64>, Halt> {
    let records = [u.bound(), u.edge().accuracy()];
    let lift = trim_bound_until(u, records, zone, budget, stop);
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(0).map_err(|_| Halt::Exhausted)?;
    Ok(lift)
}

/// `s / c` of the module doc: the most a way over `face`'s box `uv` runs in space for each unit it
/// climbs along `up`, on the direction of the parameters that climbs steepest at the middle of the
/// slopes. `None` where no climb is proved. Pays for the patches read, along `up` and the three axes.
fn climb(
    face: Face<'_>,
    up: Vec3,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, Halt> {
    let surface = face.surface();
    stop.check().map_err(|_| Halt::Cancelled)?;
    let Some(patches) = surface.along_patches(uv, PATCHES) else {
        return Ok(None);
    };
    (budget.charge(4 * patches as u64)).map_err(|_| Halt::Exhausted)?;
    Ok(surface
        .along_form_uncut(uv)
        .and_then(|form| ratio(&form, up)))
}

/// [`climb`] from the slopes `form` holds.
fn ratio(form: &AlongForm<'_>, up: Vec3) -> Option<Ivl> {
    let rise = form.along(up)?;
    let slopes = [
        form.along(Vec3::new(1.0, 0.0, 0.0))?,
        form.along(Vec3::new(0.0, 1.0, 0.0))?,
        form.along(Vec3::new(0.0, 0.0, 1.0))?,
    ];
    let square = |f: fn(&Along) -> Ivl| {
        let mids = slopes.iter().map(|s| f(s).mid());
        mids.map(|x| x * x).sum::<f64>()
    };
    let (uu, vv) = (square(|s| s.du), square(|s| s.dv));
    if !(uu > 0.0 && vv > 0.0) {
        return None;
    }
    let [tu, tv] = [rise.du.mid() / uu, rise.dv.mid() / vv].map(Ivl::from);
    let on = |s: &Along| s.du * tu + s.dv * tv;
    let gain = on(&rise);
    if gain.lo.is_nan() || gain.lo <= 0.0 {
        return None;
    }
    let mut speed = Ivl::from(0.0);
    for s in &slopes {
        let x = on(s);
        let most = Ivl::from(x.lo.abs().max(x.hi.abs()));
        speed = speed + most * most;
    }
    let ratio = Ivl::from(speed.sqrt().hi) / Ivl::from(gain.lo);
    ratio.is_finite().then_some(ratio)
}

#[cfg(test)]
mod tests;
