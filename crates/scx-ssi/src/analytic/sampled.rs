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
    Asked, MIN_SINE, On, Root, clear_of, crossings, helices, quadratic_crossings, straight_spans,
};

/// Samples per knot span of the profile inside the window.
const SAMPLES: usize = 16;

/// Bisection steps per crossing: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// The most crossings taken, as the certified form's.
const MAX_ROOTS: usize = 8;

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
            None if at.quadratic.is_some() => quadratic_crossings(at, tol),
            None => sampled_roots(licence, g, at, tol),
        },
    );
    Ok(licence.unproved(answer))
}

/// The crossings of the radius by a NURBS profile over the window, read off [`SAMPLES`]
/// samples per knot span of the profile's distance from the axis less the radius: each change
/// of sign bisected to a root. `None` (the general way) for a profile of another kind, a
/// grazing crossing ([`MIN_SINE`]), a sample within [`Asked::clear`] of the radius where the
/// distance turns (a touch the samples may not part), or more than [`MAX_ROOTS`] crossings; no
/// root only where every sample stands farther than [`Asked::clear`] from the radius.
fn sampled_roots(_: &Licence<'_>, g: &Generator, at: &Asked, tol: f64) -> Option<Vec<Root>> {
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
    let mut breaks = vec![lo];
    breaks.extend(
        n.knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .filter(|&t| t > lo && t < hi),
    );
    breaks.push(hi);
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
        roots.push(0.5 * (a + b));
    }
    if let Some(&(v, 0.0)) = samples.last() {
        roots.push(v);
    }
    if roots.is_empty() {
        return samples
            .iter()
            .all(|&(_, d)| d.abs() > at.clear)
            .then_some(Vec::new());
    }
    if roots.len() > MAX_ROOTS {
        return None;
    }
    roots.dedup();
    let mut out = Vec::with_capacity(roots.len());
    for v in roots {
        let p = point(v)?;
        // The crossing's sine against the radius, read off a short chord.
        let h = 1e-6 * (hi - lo);
        let (b0, b1) = ((v - h).max(lo), (v + h).min(hi));
        let d = radial(point(b1)? - point(b0)?);
        let r = radial(p - at.o);
        let sine = r.dot(d) / (r.length() * d.length());
        if !(sine.abs() > MIN_SINE) {
            return None;
        }
        out.push(Root {
            v,
            at: p,
            side: if v >= hi - tol {
                Approach::Below
            } else {
                Approach::Above
            },
            touch: false,
            stray: 0.0,
        });
    }
    Some(out)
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
