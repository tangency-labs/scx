// Written for solidcorex. Apache-2.0.
//! Exclude stationary feet in the retained interior of a trimmed face.
use scx_brep::{CellSides, Face, FaceId, UvSide};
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
    BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported, SplineDistanceUnsupported as Reason,
    reach::{finite, finite_point},
};
mod distance;
pub use distance::{SplineDistanceTermination, TrimmedSplineDistance, trimmed_spline_distance};
#[cfg(test)]
mod tests;

// A stalled proof is inconclusive. Keep it bounded even with unlimited work.
const MAX_CELLS: usize = 8192;
const MAX_DEPTH: usize = 16;
const TORUS_CELLS: usize = 2048;
const TORUS_DEPTH: usize = 24;

/// Whether every local distance minimum in the interior of `face` is
/// strictly farther than `through` from `p`. A true answer leaves the trim
/// edges to be checked separately. A false answer is inconclusive.
///
/// This checks spheres, ring tori and clamped continuous splines
/// through degree seven. A periodic spline trim may reach into either
/// adjacent copy of a domain [0, period]. No descent across a periodic
/// spline seam is assumed. Apart from the axial sphere shortcut, each
/// closed cell must lie outside the trim, be too far away or have a
/// strict descent direction for squared distance. At a crease the
/// one-sided slopes must allow descent even on the crease itself.
/// Spheres and splines stop after 16 levels or 8192 cells. Ring tori
/// require the whole trim cover in `[-2, 3]` on both axes and stop after
/// 24 levels or 2048 cells. Unsupported surfaces, discontinuous knots,
/// missing bounds and unresolved cells return false.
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
    // The exclusion predicate treats an unsupported proof as inconclusive.
    match Search::begin(face, p, through, budget, stop)
        .and_then(|(mut visit, cover)| visit.excludes(p, cover))
    {
        Err(
            BodyqError::Unsupported(BodyqUnsupported::TrimmedSpline { .. })
            | BodyqError::Refused(BodyqRefusal::NegativeCap),
        ) => Ok(false),
        answer => answer,
    }
}

fn unsupported(face: FaceId, reason: Reason) -> BodyqError {
    BodyqError::Unsupported(BodyqUnsupported::TrimmedSpline { face, reason })
}

// The exclusion reads past the domain, on copies of a periodic
// direction and on the end polynomial past an open end. The distance
// bracket also needs certified trim tests and point evaluations there.
#[derive(Clone, Copy)]
enum Purpose {
    Exclusion,
    Distance,
}

// The knot grid stays on the original net along a periodic direction.
// Translate a cell only to test it against the trim. On [0, L] the
// stored period is exactly the width, so the original and its two
// neighbours cover (-L, 2L). Reject a rounded width or a farther copy.
#[derive(Clone, Copy)]
struct Copies {
    cover: Extent2d,
    // Zero along a direction that needs no copy. An open one never
    // does, as its continuation has cells of its own.
    periods: [f64; 2],
}

impl Copies {
    fn new(n: &scx_nurbs_surface::NurbsSurface<3>, cover: Extent2d) -> Option<Self> {
        let shift = |axis, lo, hi| {
            let span = n.knot_vector(axis).domain();
            let Some(p) = n.period(axis) else {
                return Some(0.);
            };
            if lo >= span.min() && hi <= span.max() {
                return Some(0.);
            }
            (span.min() == 0. && span.max() == p && lo > -p && hi < 2. * p).then_some(p)
        };
        let u = shift(U, cover.x_min(), cover.x_max())?;
        let v = shift(V, cover.y_min(), cover.y_max())?;
        Some(Self {
            cover,
            periods: [u, v],
        })
    }
}

struct Grid([Vec<f64>; 2]);

impl Grid {
    fn cells(&self) -> impl Iterator<Item = Option<Extent2d>> {
        let [u, v] = &self.0;
        u.iter().zip(u.iter().skip(1)).flat_map(move |(&x0, &x1)| {
            v.iter()
                .zip(v.iter().skip(1))
                .map(move |(&y0, &y1)| Extent2d::from_bounds(x0, y0, x1, y1))
        })
    }
}

impl<'a> Search<'a> {
    fn begin(
        face: Face<'a>,
        p: Point3,
        through: Length,
        budget: &'a mut Budget,
        stop: &'a Stop,
    ) -> Result<(Self, Extent2d), BodyqError> {
        stop.check()?;
        budget.charge(1)?;
        finite_point(p)?;
        let limit = finite(through.mm())?;
        if limit < 0. {
            return Err(BodyqError::Refused(BodyqRefusal::NegativeCap));
        }
        let mut uses = 0;
        for _ in face.uses() {
            stop.check()?;
            budget.charge(1)?;
            uses += 1;
        }
        if uses == 0 {
            return Err(unsupported(face.id(), Reason::NoTrim));
        }
        // A finished trim may run beyond an open end within its recorded
        // accuracy. The natural knot spans do not cover that continuation.
        let cover = match face.surface() {
            Surface::Nurbs(_) => face.net_reach(),
            _ => face.uv_cover(),
        };
        let cover = cover.ok_or_else(|| unsupported(face.id(), Reason::NoCover))?;
        let surface = face.surface();
        let visit = Self {
            face: face.id(),
            surface,
            sides: face.cell_sides(),
            p: Vec3::from(p.to_array().map(Ivl::from)),
            limit,
            uses,
            copies: None,
            left: MAX_CELLS,
            creases: [Vec::new(), Vec::new()],
            piece_work: 1,
            budget,
            stop,
        };

        Ok((visit, cover))
    }

    fn grid(&mut self, cover: Extent2d, purpose: Purpose) -> Result<Grid, BodyqError> {
        let reject = |reason| unsupported(self.face, reason);
        let Surface::Nurbs(n) = self.surface else {
            return Err(reject(Reason::NotSpline));
        };
        // Copies from periodic charts may carry their parent's
        // formula. Rounded knot positions need not be exact
        // joins of the two polynomials read on that formula.
        if !core::ptr::eq(n.formula(), n.as_ref()) {
            return Err(reject(Reason::CopiedChart));
        }
        if !cover.is_contained_by(&n.domain(), 0.) {
            if matches!(purpose, Purpose::Distance) {
                return Err(reject(Reason::OutsideDomain));
            }
            let copies = Copies::new(n, cover).ok_or_else(|| reject(Reason::OutsideDomain))?;
            self.copies = Some(copies).filter(|c| c.periods != [0.; 2]);
        }
        // Multiplicity p retains C0, sufficient for the one-sided
        // test below. At p + 1 even the values can differ.
        let mut axes = [Vec::new(), Vec::new()];
        let mut controls = 1_u64;
        for ((axis, breaks), creases) in [U, V].into_iter().zip(&mut axes).zip(&mut self.creases) {
            let kv = n.knot_vector(axis);
            // Stay within the degree-seven stack tables for
            // interval partials (scx-nurbs-surface::enclose).
            if n.period(axis).is_some() && matches!(purpose, Purpose::Distance) {
                return Err(reject(Reason::Periodic));
            }
            if !kv.is_clamped() {
                return Err(reject(Reason::Unclamped));
            }
            if kv.degree() > 7 {
                return Err(reject(Reason::Degree));
            }
            if kv.knots().len() > MAX_CELLS {
                return Err(reject(Reason::KnotLimit));
            }
            controls *= (kv.degree() + 1) as u64;
            for (t, mult) in kv.breakpoints() {
                self.stop.check()?;
                self.budget.charge(1)?;
                if t > kv.domain().min() && t < kv.domain().max() {
                    if mult > kv.degree() {
                        return Err(reject(Reason::Discontinuous));
                    }
                    if mult == kv.degree() {
                        creases.push(t);
                    }
                }
                breaks.push(t);
            }
            // A periodic direction is read on its own knots alone.
            if n.period(axis).is_some() {
                continue;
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
        // Account for the pair products in the tight Bernstein
        // enclosure in units of a bicubic piece (16 controls).
        self.piece_work = (controls * controls).div_ceil(16 * 16);
        let [u, v] = axes;
        if u.len() < 2 || v.len() < 2 {
            return Err(BodyqError::Defect(BodyqDefect::NoUvBox { face: self.face }));
        }
        if (u.len() - 1) * (v.len() - 1) > MAX_CELLS {
            return Err(reject(Reason::GridLimit));
        }

        Ok(Grid([u, v]))
    }

    fn excludes(&mut self, p: Point3, cover: Extent2d) -> Result<bool, BodyqError> {
        if let Surface::Torus(t) = self.surface {
            // A ring has no collapsed parallel. The interval jet encloses
            // both one-sided partials at every arc break, so a strict
            // slope gives descent there as well. Bound the cost of arc
            // splitting to two extra turns either side. Never clip a trim.
            if t.major().mm() <= t.minor().mm()
                || cover.x_min() < -2.
                || cover.x_max() > 3.
                || cover.y_min() < -2.
                || cover.y_max() > 3.
            {
                return Ok(false);
            }
            self.left = TORUS_CELLS;
            return self.check(cover, TORUS_DEPTH);
        }
        if let Surface::Sphere(s) = self.surface {
            if cover.min().y < 0. || cover.max().y > 1. || cover.min().x < -1. || cover.max().x > 2.
            {
                return Ok(false);
            }
            return Ok(missing_pole(s, p, cover) || self.check(cover, MAX_DEPTH)?);
        }
        for cell in self.grid(cover, Purpose::Exclusion)?.cells() {
            let Some(cell) = cell else {
                return Ok(false);
            };
            if !self.check(cell, MAX_DEPTH)? {
                return Ok(false);
            }
        }
        Ok(true)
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
    face: FaceId,
    surface: &'a Surface,
    sides: CellSides<'a>,
    p: Vec3<Ivl>,
    limit: f64,
    uses: u64,
    copies: Option<Copies>,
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
        // A periodic net may close only up to tolerance. Its two end
        // pieces need not even agree in value. A cell at either end
        // cannot use a derivative across the cut. Holding this axis
        // fixed still permits descent in the other direction.
        if let Surface::Nurbs(n) = self.surface
            && n.period(axis).is_some()
        {
            let span = n.knot_vector(axis).domain();
            let (lo, hi) = match axis {
                U => (cell.x_min(), cell.x_max()),
                V => (cell.y_min(), cell.y_max()),
            };
            if lo <= span.min() || hi >= span.max() {
                return Ok(false);
            }
        }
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
        let Some(j) = strip.and_then(|s| self.jet(s)) else {
            return Ok(false);
        };
        let other = (j.p - self.p).dot(match axis {
            U => j.su,
            V => j.sv,
        });
        Ok(other.is_finite() && if rising { other.lo > 0. } else { other.hi < 0. })
    }

    // perf: a trim crossing both cuts can require nine side tests
    // per cell. Charge the uses for every test, even at the seam.
    //
    // Past an open end the trim's enclosures may be clipped, so no
    // copy of such a cell is ever read as outside.
    fn outside(&mut self, cell: Extent2d) -> Result<bool, BodyqError> {
        if matches!(self.surface, Surface::Nurbs(n) if !cell.is_contained_by(&n.domain(), 0.)) {
            self.budget.charge(self.uses)?;
            return Ok(false);
        }
        let Some(Copies {
            cover,
            periods: [a, b],
        }) = self.copies
        else {
            self.budget.charge(self.uses)?;
            return Ok(self.sides.side_of(cell) == Some(UvSide::Outside));
        };
        // Every copy touching the trim cover must be excluded. Round
        // outwards even for a cell endpoint one ulp from the seam.
        let shifts = |p: f64| [0., -p, p].into_iter().take(if p == 0. { 1 } else { 3 });
        let u = Ivl::new(cell.x_min(), cell.x_max());
        let v = Ivl::new(cell.y_min(), cell.y_max());
        for du in shifts(a) {
            for dv in shifts(b) {
                let x = u + Ivl::from(du);
                let y = v + Ivl::from(dv);
                let Some(copy) = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi) else {
                    return Ok(false);
                };
                if let Some(part) = copy.intersect(cover) {
                    self.stop.check()?;
                    self.budget.charge(self.uses)?;
                    if self.sides.side_of(part) != Some(UvSide::Outside) {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }

    fn check(&mut self, cell: Extent2d, levels_left: usize) -> Result<bool, BodyqError> {
        self.stop.check()?;
        if self.left == 0 {
            return Ok(false);
        }
        self.budget.charge(self.piece_work)?;
        self.left -= 1;
        // d |S - p|² / dt = 2 (S - p) . S_t on each smooth piece.
        if let Some(j) = self.jet(cell) {
            let r = j.p - self.p;
            let distance = (r.x.square() + r.y.square() + r.z.square()).sqrt_ulp();
            if (distance.is_finite() && distance.lo > self.limit)
                || self.descends(cell, U, r.dot(j.su))?
                || self.descends(cell, V, r.dot(j.sv))?
            {
                return Ok(true);
            }
        }
        if self.outside(cell)? {
            return Ok(true);
        }
        if levels_left == 0 {
            return Ok(false);
        }
        let Some(children) = quarters(cell) else {
            return Ok(false);
        };
        for child in children {
            if !self.check(child, levels_left - 1)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

fn quarters(cell: Extent2d) -> Option<[Extent2d; 4]> {
    let lo = cell.min();
    let mid = cell.mid();
    let hi = cell.max();
    if !(lo.x < mid.x && mid.x < hi.x && lo.y < mid.y && mid.y < hi.y) {
        return None;
    }
    Some([
        Extent2d::from_bounds(lo.x, lo.y, mid.x, mid.y)?,
        Extent2d::from_bounds(lo.x, mid.y, mid.x, hi.y)?,
        Extent2d::from_bounds(mid.x, lo.y, hi.x, mid.y)?,
        Extent2d::from_bounds(mid.x, mid.y, hi.x, hi.y)?,
    ])
}
