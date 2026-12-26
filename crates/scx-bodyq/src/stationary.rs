// Written for solidcorex. Apache-2.0.
//! Exclude stationary feet in the retained interior of a trimmed face.
use scx_brep::{CellSides, Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;

use crate::{
    BodyqError,
    reach::{finite, finite_point},
};
#[cfg(test)]
mod tests;

// A stalled proof is inconclusive. Keep it bounded even with unlimited work.
const MAX_CELLS: usize = 8192;
const MAX_DEPTH: usize = 16;

/// Whether every local distance minimum in the interior of `face` is
/// strictly farther than `through` from `p`. A true answer leaves the trim
/// edges to be checked separately. A false answer is inconclusive.
///
/// This checks spheres and clamped nonperiodic C1 splines through degree
/// three. Apart from the axial sphere shortcut, each closed cell must
/// lie outside the trim, be too far away or exclude a zero of at least
/// one first partial of squared distance.
/// Subdivision stops after 16 levels or 8192 cells. Unsupported surfaces,
/// creases, missing bounds and unresolved cells return false.
///
/// # Errors
///
/// Nonfinite input, cancellation or exhaustion of the caller's budget.
pub fn excludes_interior_minimum(
    face: Face<'_>,
    p: Point3,
    through: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    stop.check()?;
    budget.charge(1)?;
    finite_point(p)?;
    let limit = finite(through.mm())?;
    let mut uses = 0;
    for _ in face.uses() {
        stop.check()?;
        budget.charge(1)?;
        uses += 1;
    }
    if limit < 0. || uses == 0 {
        return Ok(false);
    }
    // A finished trim may run beyond an open end within its recorded
    // accuracy. The natural knot spans do not cover that continuation.
    let cover = match face.surface() {
        Surface::Nurbs(_) => face.net_reach(),
        _ => face.uv_cover(),
    };
    let Some(cover) = cover else {
        return Ok(false);
    };
    let surface = face.surface();
    let mut visit = Search {
        surface,
        sides: face.cell_sides(),
        p: Vec3::from(p.to_array().map(Ivl::from)),
        limit,
        uses,
        left: MAX_CELLS,
        budget,
        stop,
    };
    match surface {
        Surface::Sphere(s) => {
            if cover.min().y < 0. || cover.max().y > 1. || cover.min().x < -1. || cover.max().x > 2.
            {
                return Ok(false);
            }
            Ok(missing_pole(s, p, cover) || visit.check(cover, 0)?)
        }
        Surface::Nurbs(n) => {
            if !core::ptr::eq(n.formula(), n.as_ref()) {
                return Ok(false);
            }
            // An internal knot of multiplicity degree can have a minimum
            // on the crease with neither one-sided partial zero.
            let mut axes = [Vec::new(), Vec::new()];
            for (axis, breaks) in [U, V].into_iter().zip(&mut axes) {
                let kv = n.knot_vector(axis);
                if n.period(axis).is_some()
                    || !kv.is_clamped()
                    || kv.degree() > 3
                    || kv.knots().len() > MAX_CELLS
                {
                    return Ok(false);
                }
                for (t, mult) in kv.breakpoints() {
                    visit.stop.check()?;
                    visit.budget.charge(1)?;
                    if t > kv.domain().min() && t < kv.domain().max() && mult >= kv.degree() {
                        return Ok(false);
                    }
                    breaks.push(t);
                }
                // Give the continuation its own cells. The polynomial
                // agrees through the end knot, with the same derivative.
                let (lo, hi) = match axis {
                    U => (cover.x_min(), cover.x_max()),
                    V => (cover.y_min(), cover.y_max()),
                };
                if lo < kv.domain().min() {
                    breaks.insert(0, lo);
                }
                if hi > kv.domain().max() {
                    breaks.push(hi);
                }
            }
            let [u, v] = axes;
            if u.len() < 2 || v.len() < 2 || (u.len() - 1) * (v.len() - 1) > MAX_CELLS {
                return Ok(false);
            }
            for (&x0, &x1) in u.iter().zip(u.iter().skip(1)) {
                for (&y0, &y1) in v.iter().zip(v.iter().skip(1)) {
                    let Some(cell) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                        return Ok(false);
                    };
                    if !visit.check(cell, 0)? {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        }
        _ => Ok(false),
    }
}

// Squared distance from the axis strictly decreases toward the nearer
// pole in latitude. Only use a signed coordinate frame and exact equality
// in the other two coordinates. No rounding of a near-axis query.
fn missing_pole(s: &scx_surface::Sphere, p: Point3, cover: Extent2d) -> bool {
    let Some(v) = s.frame().signed_axis_offsets(p) else {
        return false;
    };
    if v.x != Ivl::from(0.) || v.y != Ivl::from(0.) || v.z.mig() == 0. {
        return false;
    }
    if (v.z.lo > 0.) == (s.sense().sign() > 0.) {
        cover.max().y < 1.
    } else {
        cover.min().y > 0.
    }
}

struct Search<'a> {
    surface: &'a Surface,
    sides: CellSides<'a>,
    p: Vec3<Ivl>,
    limit: f64,
    uses: u64,
    left: usize,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Search<'_> {
    // Read the end polynomial itself. Clipping the box to the knots
    // here could discard a stationary point just beyond the last span.
    fn jet(&self, cell: Extent2d) -> Option<scx_surface::patch::Jet1> {
        if let Surface::Nurbs(n) = self.surface
            && !cell.is_contained_by(&n.domain(), 0.)
        {
            let uv = [
                Ivl::new(cell.x_min(), cell.x_max()),
                Ivl::new(cell.y_min(), cell.y_max()),
            ];
            let j = n
                .partials_over_continued::<1>(uv, 0, scx_nurbs_surface::About::Point([0.; 3]))
                .ok()?;
            return Some(scx_surface::patch::Jet1 {
                p: Vec3::from(j.get(0, 0)?),
                su: Vec3::from(j.get(1, 0)?),
                sv: Vec3::from(j.get(0, 1)?),
            });
        }
        self.surface.jet1_over(cell)
    }

    fn check(&mut self, cell: Extent2d, depth: usize) -> Result<bool, BodyqError> {
        self.stop.check()?;
        if self.left == 0 {
            return Ok(false);
        }
        self.budget.charge(1)?;
        self.left -= 1;
        // d |S - p|² / dt = 2 (S - p) . S_t. Both partials must
        // vanish at an interior minimum, even at a singular parameter.
        if let Some(j) = self.jet(cell) {
            let r = j.p - self.p;
            let distance = (r.x.square() + r.y.square() + r.z.square()).sqrt_ulp();
            if (distance.is_finite() && distance.lo > self.limit)
                || [r.dot(j.su), r.dot(j.sv)]
                    .iter()
                    .any(|a| a.is_finite() && a.mig() > 0.)
            {
                return Ok(true);
            }
        }
        self.budget.charge(self.uses)?;
        let past =
            matches!(self.surface, Surface::Nurbs(n) if !cell.is_contained_by(&n.domain(), 0.));
        if !past && self.sides.side_of(cell) == Some(UvSide::Outside) {
            return Ok(true);
        }
        if depth == MAX_DEPTH {
            return Ok(false);
        }
        let lo = cell.min();
        let mid = cell.mid();
        let hi = cell.max();
        if !(lo.x < mid.x && mid.x < hi.x && lo.y < mid.y && mid.y < hi.y) {
            return Ok(false);
        }
        for (x0, x1) in [(lo.x, mid.x), (mid.x, hi.x)] {
            for (y0, y1) in [(lo.y, mid.y), (mid.y, hi.y)] {
                let Some(child) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                    return Ok(false);
                };
                if !self.check(child, depth + 1)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
