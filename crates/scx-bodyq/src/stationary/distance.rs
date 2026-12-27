// Written for solidcorex. Apache-2.0.
//! Best-first point distance over the retained part of a spline.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::{Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl,
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_surface::Bracket;

use super::{Search, quarters};
use crate::{BodyqDefect, BodyqError, reach::positive};

/// Why the search returned its current bounds. All four outcomes enclose
/// the capped distance, even if the requested width was not reached.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplineDistanceTermination {
    /// The bounds coincide or their outward width meets the tolerance.
    Converged,
    /// Visiting four children would exceed the 8192-cell limit.
    CellLimit,
    /// The cell with the lowest bound reached depth 32.
    DepthLimit,
    /// A midpoint is no longer strictly between the ends of its interval.
    Stalled,
}

/// An enclosure of a capped distance on one trimmed spline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrimmedSplineDistance {
    /// Bounds in mm on the lesser of the true distance and the supplied cap.
    pub distance: Bracket,
    /// A UV proved inside the trim whose distance is at most the upper
    /// bound. Absent when the cap itself is still the upper bound.
    pub witness: Option<Point2>,
    /// Whether the requested width was reached or what stopped refinement.
    pub termination: SplineDistanceTermination,
}

/// Bracket the minimum distance from `p` to the closed UV trim of a
/// clamped nonperiodic spline, capped at `through`. The caller can use
/// a known upper bound from a rim search. With a smaller cap the answer
/// encloses `min(through, distance)` even if no point is that close.
///
/// The distance is to the image on the surface, including the pcurves.
/// The separate 3D edge curves and their accuracy records do not enter.
/// A midpoint or local projection can improve the upper bound only after
/// a trim check and outward point evaluation. No projection eliminates
/// a cell. Every unresolved cell contributes to the lower bound.
///
/// [`TrimmedSplineDistance::termination`] distinguishes convergence from
/// a stalled split, depth 32 or the 8192-cell limit. These limits can
/// leave a valid enclosure wider than `tolerance`.
///
/// # Errors
///
/// A negative cap is refused ([`NegativeCap`](crate::BodyqRefusal::NegativeCap)).
/// Unsupported faces report a [`SplineDistanceUnsupported`](crate::SplineDistanceUnsupported)
/// reason and the face ID. Nonfinite input, nonpositive tolerance, cancellation,
/// exhaustion of the caller's budget and surface evaluation errors also propagate.
pub fn trimmed_spline_distance(
    face: Face<'_>,
    p: Point3,
    through: Length,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<TrimmedSplineDistance, BodyqError> {
    use SplineDistanceTermination::{CellLimit, Converged, DepthLimit, Stalled};
    let tolerance = positive(tolerance)?;
    let (mut visit, cover) = Search::begin(face, p, through, budget, stop)?;
    let grid = visit.grid(cover, super::Purpose::Distance)?;
    let mut search = Frontier {
        open: BinaryHeap::new(),
        witness: None,
        p,
        cover,
    };
    for cell in grid.cells() {
        let cell = cell.ok_or(BodyqError::Defect(BodyqDefect::NoUvBox {
            face: visit.face,
        }))?;
        search.enter(&mut visit, cell, 0)?;
    }
    // Before each pop every surviving point lies in a queued cell or
    // has distance at least the incumbent. Only split if we can visit
    // all four children. Otherwise retain the parent's lower bound.
    let (lower, termination) = loop {
        visit.stop.check()?;
        let Some(first) = search.open.pop() else {
            break (visit.limit, Converged);
        };
        let lower = first.lower.min(visit.limit);
        if (Ivl::from(visit.limit) - Ivl::from(lower)).hi <= tolerance {
            break (lower, Converged);
        }
        if first.depth == 32 {
            break (lower, DepthLimit);
        }
        if visit.left < 4 {
            break (lower, CellLimit);
        }
        let Some(children) = quarters(first.cell) else {
            break (lower, Stalled);
        };
        for cell in children {
            search.enter(&mut visit, cell, first.depth + 1)?;
        }
    };
    let distance = Bracket::new(lower, visit.limit).ok_or(BodyqError::Defect(
        BodyqDefect::DistanceBracket { face: visit.face },
    ))?;
    Ok(TrimmedSplineDistance {
        distance,
        witness: search.witness,
        termination,
    })
}

struct Pending {
    lower: f64,
    seq: usize,
    depth: usize,
    cell: Extent2d,
}

impl PartialEq for Pending {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Pending {}
impl PartialOrd for Pending {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Pending {
    fn cmp(&self, other: &Self) -> Ordering {
        // Least lower bound first. Earlier visits have more cells left.
        other
            .lower
            .total_cmp(&self.lower)
            .then(self.seq.cmp(&other.seq))
    }
}

struct Frontier {
    open: BinaryHeap<Pending>,
    witness: Option<Point2>,
    p: Point3,
    cover: Extent2d,
}

fn squared(v: Vec3<Ivl>) -> Ivl {
    v.x.square() + v.y.square() + v.z.square()
}

impl Frontier {
    // An upper bound needs a retained point. The value of the squared
    // distance at a discarded midpoint still serves the mean-value form.
    fn sample(&mut self, visit: &mut Search<'_>, uv: Point2) -> Result<Option<Ivl>, BodyqError> {
        visit.stop.check()?;
        let Some(at) = Extent2d::from_point(uv) else {
            return Ok(None);
        };
        visit.budget.charge(visit.piece_work)?;
        let Some(j) = visit.surface.jet1_over(at) else {
            return Ok(None);
        };
        let d2 = squared(j.p - visit.p);
        let upper = d2.sqrt_ulp().hi;
        if upper < visit.limit {
            visit.budget.charge(visit.uses)?;
            if visit.sides.side_of_point(uv) == Some(UvSide::Inside) {
                visit.limit = upper;
                self.witness = Some(uv);
            }
        }
        Ok(Some(d2))
    }

    fn enter(
        &mut self,
        visit: &mut Search<'_>,
        cell: Extent2d,
        depth: usize,
    ) -> Result<(), BodyqError> {
        visit.stop.check()?;
        visit.left -= 1;
        visit.budget.charge(visit.uses)?;
        if visit.sides.side_of(cell) == Some(UvSide::Outside) {
            return Ok(());
        }
        visit.budget.charge(visit.piece_work)?;
        let jet = visit.surface.jet1_over(cell);
        let mut lower = jet
            .as_ref()
            .map_or(0., |j| squared(j.p - visit.p).sqrt_ulp().lo.max(0.));
        if lower >= visit.limit {
            return Ok(());
        }

        let m = cell.mid();
        let at_mid = self.sample(visit, m)?;
        if let (Some(j), Some(value)) = (jet, at_mid) {
            // F=|S-p|². On a single closed knot span, F(x) lies in
            // F(m) + grad F(cell).(x-m). The bound tightens quadratically
            // near a smooth stationary foot. Continuity suffices at the
            // endpoints, since the segment stays on this piece.
            let r = j.p - visit.p;
            let du = Ivl::new(cell.x_min(), cell.x_max()) - Ivl::from(m.x);
            let dv = Ivl::new(cell.y_min(), cell.y_max()) - Ivl::from(m.y);
            let mean = value + Ivl::from(2.) * (r.dot(j.su) * du + r.dot(j.sv) * dv);
            lower = lower.max(mean.sqrt_ulp().lo);
        }

        // Seed both the span and its first children. A rejected foot
        // never prevents a different branch from improving the bound.
        if depth <= 1
            && lower < visit.limit
            && let Some(uv) = visit
                .surface
                .point_near(self.p, m, visit.budget, visit.stop)
                .map_err(|e| BodyqError::of_surface(e, visit.face))?
            && cell.contains_point(uv, 0.)
            && uv != m
        {
            self.sample(visit, uv)?;
        }
        // Near a hole the most promising cells may all be on the
        // discarded side, even at arbitrarily fine scales. A rejected
        // midpoint closer than the incumbent is a reason to look one
        // cell across each side for a retained witness. These probes
        // can only improve the upper bound.
        if lower < visit.limit && at_mid.is_some_and(|d2| d2.sqrt_ulp().hi < visit.limit) {
            let du = cell.x_max() - cell.x_min();
            let dv = cell.y_max() - cell.y_min();
            for uv in [
                Point2::new(m.x - du, m.y),
                Point2::new(m.x + du, m.y),
                Point2::new(m.x, m.y - dv),
                Point2::new(m.x, m.y + dv),
            ] {
                if self.cover.contains_point(uv, 0.) {
                    self.sample(visit, uv)?;
                }
            }
        }
        if lower < visit.limit {
            self.open.push(Pending {
                lower,
                seq: visit.left,
                depth,
                cell,
            });
        }
        Ok(())
    }
}
