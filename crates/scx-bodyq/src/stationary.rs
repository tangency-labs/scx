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
use scx_nurbs_surface::ParamAxis::{self, U, V};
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
/// This checks spheres and clamped nonperiodic continuous splines through
/// degree seven. Apart from the axial sphere shortcut, each closed cell
/// must lie outside the trim, be too far away or have a strict descent
/// direction for squared distance. At a crease the one-sided slopes
/// must allow descent even on the crease itself.
/// Subdivision stops after 16 levels or 8192 cells. Unsupported surfaces,
/// discontinuous knots, missing bounds and unresolved cells return false.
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
        creases: [Vec::new(), Vec::new()],
        piece_work: 1,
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
            // Copies from periodic charts may carry their parent's
            // formula. Rounded knot positions need not be exact
            // joins of the two polynomials read on that formula.
            if !core::ptr::eq(n.formula(), n.as_ref()) || !cover.is_contained_by(&n.domain(), 0.) {
                return Ok(false);
            }
            // Multiplicity p retains C0, sufficient for the one-sided
            // test below. At p + 1 even the values can differ.
            let mut axes = [Vec::new(), Vec::new()];
            let mut controls = 1_u64;
            for ((axis, breaks), creases) in
                [U, V].into_iter().zip(&mut axes).zip(&mut visit.creases)
            {
                let kv = n.knot_vector(axis);
                if n.period(axis).is_some()
                    || !kv.is_clamped()
                    // Stay within the degree-seven stack tables for
                    // interval partials (scx-nurbs-surface::enclose).
                    || kv.degree() > 7
                    || kv.knots().len() > MAX_CELLS
                {
                    return Ok(false);
                }
                controls *= (kv.degree() + 1) as u64;
                for (t, mult) in kv.breakpoints() {
                    visit.stop.check()?;
                    visit.budget.charge(1)?;
                    if t > kv.domain().min() && t < kv.domain().max() {
                        if mult > kv.degree() {
                            return Ok(false);
                        }
                        if mult == kv.degree() {
                            creases.push(t);
                        }
                    }
                    breaks.push(t);
                }
            }
            // Account for the pair products in the tight Bernstein
            // enclosure in units of a bicubic piece (16 controls).
            visit.piece_work = (controls * controls).div_ceil(16 * 16);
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
    creases: [Vec<f64>; 2],
    piece_work: u64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

// A cell lies in one smooth span. A positive slope gives descent
// toward the lower end, a negative one toward the upper end. Only a
// crease at that end can block descent. Read one representable step
// beyond it. No other knot can lie strictly inside this strip, even
// when the adjacent span is just one ulp wide.
fn neighbour(lo: f64, hi: f64, creases: &[f64], rising: bool) -> Option<(f64, f64)> {
    let t = if rising { lo } else { hi };
    if creases.get(creases.partition_point(|x| *x < t)) != Some(&t) {
        return None;
    }
    Some(if rising {
        (lo.next_down(), lo)
    } else {
        (hi, hi.next_up())
    })
}

impl Search<'_> {
    // A crease minimum needs left slope <= 0 and right slope >= 0.
    // Thus a strict sign on the cell excludes it if the neighbour in
    // the descent direction has the same sign. Along a transverse
    // crease both pieces restrict to the same curve by continuity,
    // so the tangential slope agrees. No diagonal strip is needed,
    // even at a crossing. Only the original cell goes to the trim test.
    fn descends(
        &mut self,
        cell: Extent2d,
        axis: ParamAxis,
        slope: Ivl,
    ) -> Result<bool, BodyqError> {
        if !slope.is_finite() || slope.mig() == 0. {
            return Ok(false);
        }
        let rising = slope.lo > 0.;
        let [u, v] = &self.creases;
        let span = match axis {
            U => neighbour(cell.x_min(), cell.x_max(), u, rising),
            V => neighbour(cell.y_min(), cell.y_max(), v, rising),
        };
        let Some((lo, hi)) = span else {
            return Ok(true);
        };
        let strip = match axis {
            U => Extent2d::from_bounds(lo, cell.y_min(), hi, cell.y_max()),
            V => Extent2d::from_bounds(cell.x_min(), lo, cell.x_max(), hi),
        };
        self.stop.check()?;
        self.budget.charge(self.piece_work)?;
        let Some(j) = strip.and_then(|s| self.surface.jet1_over(s)) else {
            return Ok(false);
        };
        let other = (j.p - self.p).dot(match axis {
            U => j.su,
            V => j.sv,
        });
        Ok(other.is_finite() && if rising { other.lo > 0. } else { other.hi < 0. })
    }

    fn check(&mut self, cell: Extent2d, depth: usize) -> Result<bool, BodyqError> {
        self.stop.check()?;
        if self.left == 0 {
            return Ok(false);
        }
        self.budget.charge(self.piece_work)?;
        self.left -= 1;
        // d |S - p|² / dt = 2 (S - p) . S_t on each smooth piece.
        if let Some(j) = self.surface.jet1_over(cell) {
            let r = j.p - self.p;
            let distance = (r.x.square() + r.y.square() + r.z.square()).sqrt_ulp();
            if (distance.is_finite() && distance.lo > self.limit)
                || self.descends(cell, U, r.dot(j.su))?
                || self.descends(cell, V, r.dot(j.sv))?
            {
                return Ok(true);
            }
        }
        self.budget.charge(self.uses)?;
        if self.sides.side_of(cell) == Some(UvSide::Outside) {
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
