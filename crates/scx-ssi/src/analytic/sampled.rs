// Written for solidcorex. Apache-2.0.
//! The sampled arm of the screw wall's coaxial cylinder section (`DecisionSite::ScrewCylinderSampled`,
//! row `PF4280`): [`screw_cylinder`], the closed form of [`super::screw`] on a profile of any
//! kind, its crossings of the radius found by samples and bisection where the certified form
//! reads only straight spans. A thread flank's offset is a screw sweep of a fitted cubic
//! profile, which the certified form leaves to the general intersector; the pin cuts its
//! own offset flank with the cylinder by the net's rows (`thread_cylinder_section`,
//! `procedural_sweep::cylinder_section::intersect`, its normal-offset arm), certified on its
//! linear profile. Here the rows are the same, the crossings sampled.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::convert::Infallible;

use scx_num::cert::{Licence, Unproved};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Generator, Procedural, Surface};

use super::Intersection;
use super::screw::{
    Asked, MAX_ROOTS, MIN_SINE, On, Root, clear_of, crossings, helices, quadratic_crossings,
    straight_spans,
};
use super::screw_ends::with_ends;
use super::screw_touch::Profile;

/// Samples per knot span of the profile inside the window.
const SAMPLES: usize = 16;

/// Bisection steps per crossing: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// The net of the wall `wall` over `we` cut by the cylinder `c` over `ce`, within `tol` mm,
/// each curve the net's row ([`On::Net`]) along `n_first x n_second` (the wall first when
/// `wall_first`), as [`super::screw::screw_cylinder`] answers, with a profile of straight
/// spans or a rational quadratic one read in closed form and any other by [`sampled_roots`]. `None` for the general way.
///
/// # Errors
///
/// None: the arm refuses nothing, it answers `None` instead.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(super) fn screw_cylinder(
    licence: &Licence<'_>,
    (wall, we, c, ce): (&Procedural, &Extent2d, &Surface, &Extent2d),
    (tol, wall_first): (f64, bool),
) -> Result<Unproved<Option<Intersection>>, Infallible> {
    let Surface::Cylinder(cyl) = c else {
        return Ok(licence.unproved(None));
    };
    let answer = helices(
        wall,
        we,
        (c, cyl),
        ce,
        (tol, wall_first, On::Net),
        |g, at| match straight_spans(g, at.range) {
            Some(spans) => {
                let roots = crossings(&spans, at.o, at.k, at.radius, at.window, tol)?;
                (!roots.is_empty() || clear_of(&spans, at.o, at.k, at.radius, at.window, at.clear))
                    .then_some(roots)
            }
            // A rational quadratic profile: the closed form in every mode (row PF5320).
            None if at.quadratic.is_some() => quadratic_crossings(at),
            None => sampled_roots(licence, g, at),
        },
    );
    Ok(licence.unproved(answer))
}

/// The crossings of the radius by a NURBS profile over the window, read off [`SAMPLES`]
/// samples per knot span (more beside an end that heads in for the radius) of the profile's
/// distance from the axis less the radius: each change
/// of sign bisected to a root. `None` (the general way) for a profile of another kind, a
/// grazing crossing ([`MIN_SINE`]), a sample within [`Asked::clear`] of the radius where the
/// distance turns (a touch the samples may not part), or more than [`MAX_ROOTS`] crossings. An
/// end of the window within that distance of the radius is read by [`with_ends`]; no root only
/// where every sample stands farther from it.
fn sampled_roots(_: &Licence<'_>, g: &Generator, at: &Asked) -> Option<Vec<Root>> {
    let Generator::Nurbs(n) = g else {
        return None;
    };
    let [lo, hi] = at.window;
    if !(lo < hi) {
        return None;
    }
    let radial = |v: Vec3| v - at.k * v.dot(at.k);
    let point = |v: f64| n.point(v, Approach::Above).ok().map(Point3::from_array);
    let gap = |v: f64| point(v).map(|p| radial(p - at.o).length() - at.radius);
    let profile = Profile { n, at };
    let breaks = profile.places();
    let mut samples: Vec<(f64, f64)> = Vec::new();
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        for i in usize::from(!samples.is_empty())..=SAMPLES {
            #[expect(clippy::cast_precision_loss, reason = "a sample count")]
            let v = if i == SAMPLES {
                b
            } else {
                a + (b - a) * (i as f64 / SAMPLES as f64)
            };
            let d = gap(v)?;
            if !d.is_finite() {
                return None;
            }
            samples.push((v, d));
        }
    }
    // An end past the clearance that heads in for the radius may cross it and come back before the
    // next sample: that stretch is read ever finer toward the end.
    // perf: 12 more points for such an end alone; one more for any other.
    let finer = |end: (f64, f64), next: f64| -> Option<Vec<(f64, f64)>> {
        let at_share = |share: f64| {
            let v = end.0 + (next - end.0) * share;
            gap(v).map(|d| (v, d))
        };
        let halves = (0..12).scan(1.0, |share, _| {
            *share *= 0.5;
            Some(*share)
        });
        let least = 1.0 / 4096.0;
        let drop = 1.0 - at_share(least)?.1 / end.1;
        if !(end.1.abs() > at.clear && drop > least) {
            return Some(Vec::new());
        }
        halves.map(at_share).collect()
    };
    if let (&[first, second, ..], &[.., before, last]) = (samples.as_slice(), samples.as_slice()) {
        let (from, to) = (finer(first, second.0)?, finer(last, before.0)?);
        samples.extend(from);
        samples.extend(to);
        samples.sort_by(|a, b| a.0.total_cmp(&b.0));
        samples.dedup_by(|a, b| a.0 == b.0);
        if samples.iter().any(|(_, d)| !d.is_finite()) {
            return None;
        }
    }
    // A turn of the distance near the radius: a touch, or two crossings between samples.
    for w in samples.windows(3) {
        let &[(_, d0), (_, d1), (_, d2)] = w else {
            continue;
        };
        if (d1 - d0) * (d2 - d1) <= 0.0 && d1.abs() <= at.clear {
            return None;
        }
    }
    let mut roots = Vec::new();
    for w in samples.windows(2) {
        let &[(mut a, da), (mut b, db)] = w else {
            continue;
        };
        if da == 0.0 || !(da * db < 0.0) {
            if da == 0.0 {
                // A sample on the radius: a crossing there (no turn at it, above).
                roots.push(a);
            }
            continue;
        }
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (a + b);
            if !(a < mid && mid < b) {
                break;
            }
            let dm = gap(mid)?;
            if (dm < 0.0) == (da < 0.0) {
                a = mid;
            } else {
                b = mid;
            }
        }
        // The crossing is between two neighbouring numbers: at either only where they are one place.
        if !profile.held(a, b) {
            return None;
        }
        roots.push(0.5 * (a + b));
    }
    if let Some(&(v, 0.0)) = samples.last() {
        roots.push(v);
    }
    roots.dedup();
    // One more than are taken, for a closed profile's at both its ends.
    if roots.len() > MAX_ROOTS + 1 {
        return None;
    }
    let mut out = Vec::with_capacity(roots.len());
    for v in roots {
        let p = point(v)?;
        // The crossing's sine against the radius, read off a short chord: short against the span on
        // either side too, however little of the parameter that has, but a few roundings long.
        let step = |span: f64| {
            let short = (1e-6 * (hi - lo)).min(span / 1024.0);
            short.max(4.0 * f64::EPSILON * v.abs())
        };
        let (i, j) = (
            breaks.partition_point(|&k| k < v),
            breaks.partition_point(|&k| k <= v),
        );
        let before = i.checked_sub(1).and_then(|i| breaks.get(i));
        let (before, after) = (
            before.copied().unwrap_or(lo),
            breaks.get(j).copied().unwrap_or(hi),
        );
        // At a break each side has its own span.
        let (back, on) = if i < j {
            (v - before, after - v)
        } else {
            (after - before, after - before)
        };
        let (b0, b1) = ((v - step(back)).max(before), (v + step(on)).min(after));
        let d = radial(point(b1)? - point(b0)?);
        let r = radial(p - at.o);
        let sine = r.dot(d) / (r.length() * d.length());
        if !(sine.abs() > MIN_SINE) {
            return None;
        }
        let root = Root {
            v,
            at: p,
            side: if v >= hi {
                Approach::Below
            } else {
                Approach::Above
            },
            touch: false,
            stray: 0.0,
        };
        out.push((root, sine));
    }
    let (out, _) = with_ends(&profile, &breaks, out)?;
    if out.is_empty() && samples.iter().any(|&(_, d)| !(d.abs() > at.clear)) {
        return None;
    }
    (out.len() <= MAX_ROOTS).then(|| out.into_iter().map(|(r, _)| r).collect())
}

/// The sampled arm of the decision site `CoincideBudget` (row PF4645): two NURBS nets whose
/// proof needs more than the pin's budget of exact work are not certified one surface
/// ([`scx_nurbs_surface::coincide::sampled::spent`]).
///
/// # Errors
///
/// None: the nets are then the general method's case.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(super) fn coincide(
    licence: &Licence<'_>,
) -> Result<Unproved<Option<Vec<super::Overlap>>>, Infallible> {
    Ok(scx_nurbs_surface::coincide::sampled::spent(licence).map(|_| None))
}
