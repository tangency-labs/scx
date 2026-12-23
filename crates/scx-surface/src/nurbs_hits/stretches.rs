// Written for solidcorex. Apache-2.0.
//! The stretches of a curve that lie on a NURBS surface ([`Search::stretches`]): the pin's drop
//! of a coincident curve (`coincident_drop`, whose breaks are `boundary_start_points`).

use core::f64::consts::TAU;

use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::ParamAxis;

use super::{Halt, Search};
use crate::error::SurfaceError;
use crate::nurbs_invert;

/// The halvings that place where a stretch leaves the surface between two breaks.
const LEAVES: u32 = 30;

/// The rounding of a distance between two computed points, in their largest coordinate: a
/// curve at the tolerance all along is within it, not in and out of it by the last bits.
const NOISE: f64 = 32.0 * f64::EPSILON;

/// A point of the curve dropped on the surface.
#[derive(Clone, Copy)]
struct Station {
    t: f64,
    /// Whether the curve is within the tolerance of the clip there.
    on: bool,
    /// Its foot, not clamped.
    uv: Point2,
}

/// The knots inside `(lo, hi)` at which a curve of these knots need not be smooth.
fn corners(knots: &KnotVector, lo: f64, hi: f64) -> impl Iterator<Item = f64> {
    let degree = knots.degree();
    knots
        .breakpoints()
        .filter(move |&(t, copies)| copies >= degree && lo < t && t < hi)
        .map(|(t, _)| t)
}

/// `None` where a foot was not found, and the halt where the work ran out.
fn found<T>(foot: Result<T, SurfaceError>) -> Result<Option<T>, Halt> {
    match foot {
        Ok(x) => Ok(Some(x)),
        Err(SurfaceError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

impl Search<'_> {
    /// The stretches of the curve that lie within `tol` of the patch's clip.
    ///
    /// A curve that lies on the surface stops doing so where it passes a side of the clip, and
    /// is smooth there but for a corner of its own or a crease of the surface. So it is broken
    /// at these first ([`Self::breaks`]). Each piece is then walked from its own middle, whose
    /// foot is searched for over the whole clip: a short piece is seen however long the curve.
    ///
    /// The walk also finds a piece that parts from the surface between breaks, which the pin,
    /// reading only the middle, does not. It is sampled: a parting shorter than the step is
    /// not seen, which is what the record owes
    /// ([`Owed::CoincidentRange`](scx_num::cert::Owed::CoincidentRange)).
    pub(super) fn stretches(
        &self,
        proofs: Proofs,
        budget: &mut Budget,
    ) -> Result<Vec<Extent1d>, Halt> {
        let breaks = self.breaks(proofs, budget)?;
        let mut out: Vec<(f64, f64)> = Vec::new();
        for (a, b) in breaks.iter().zip(breaks.iter().skip(1)) {
            for (lo, hi) in self.on_piece(*a, *b, budget)? {
                match out.last_mut() {
                    Some(last) if last.1 >= lo => last.1 = hi,
                    _ => out.push((lo, hi)),
                }
            }
        }
        // a closed curve's stretches at both ends of its turn are one across the start
        if self.closed
            && let [first, .., last] = out.as_mut_slice()
            && first.0 <= self.ce.min()
            && last.1 >= self.ce.max()
        {
            *first = (last.0, first.1 + TAU);
            out.pop();
        }
        Ok(out
            .into_iter()
            .filter_map(|(lo, hi)| Extent1d::new(lo, hi))
            .collect())
    }

    /// The ends of the range and, between them in order, the curve's corners and where it
    /// meets the sides of the clip and the surface's creases. One within `tol` of the one
    /// before it along the curve is left out.
    fn breaks(&self, proofs: Proofs, budget: &mut Budget) -> Result<Vec<f64>, Halt> {
        let (start, end) = (self.ce.min(), self.ce.max());
        let mut at = Vec::new();
        if let Curve::Nurbs(n) = self.c {
            at.extend(corners(n.knot_vector(), start, end));
        }
        let [cu, cv] = self.clip;
        for (axis, across, along) in [(ParamAxis::U, cu, cv), (ParamAxis::V, cv, cu)] {
            let creases = corners(self.n.knot_vector(axis), across.lo, across.hi);
            for side in [across.lo, across.hi].into_iter().chain(creases) {
                self.meets_line(proofs, axis, side, along, &mut at, budget)?;
            }
        }
        at.retain(|&t| start < t && t < end);
        at.sort_by(f64::total_cmp);
        let mut out = vec![start];
        for t in at {
            if out.last().is_none_or(|&a| !self.is_dot(a, t)) && !self.is_dot(t, end) {
                out.push(t);
            }
        }
        out.push(end);
        Ok(out)
    }

    /// Adds where the curve meets the surface's line `axis = side` over `along`.
    fn meets_line(
        &self,
        proofs: Proofs,
        axis: ParamAxis,
        side: f64,
        along: Ivl,
        at: &mut Vec<f64>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let undecided = Halt::Undecided(self.ce.mid());
        let line = Curve::from(self.n.iso(axis, side).map_err(|_| undecided)?);
        let over = Extent1d::new(along.lo, along.hi).ok_or(undecided)?;
        let met = self
            .c
            .meetings_under(proofs, self.ce, &line, over, self.tol, budget, self.stop)
            .map_err(|e| match e {
                CurveError::Exhausted(x) => Halt::Exhausted(x),
                CurveError::Stopped => Halt::Stopped,
                _ => undecided,
            })?;
        // the meetings only split the walk (an overlap's ends as two splits): the walk's own
        // checks decide each stretch, and its answer is Sampled already (`CoincidentRange`),
        // so an overlap's owed proof (`met.owed`, row PF1082) adds no claim to pass on
        for m in met.meets {
            match m {
                Meeting::Point { t: [t, _], .. } => at.push(t),
                Meeting::Overlap { over: [o, _], .. } => at.extend([o.min(), o.max()]),
            }
        }
        Ok(())
    }

    /// Whether the curve from `a` to `b` is no longer than `tol`.
    fn is_dot(&self, a: f64, b: f64) -> bool {
        let p = self.c.point(a);
        [0.5 * (a + b), b]
            .into_iter()
            .all(|t| self.c.point(t).distance(p) <= self.tol)
    }

    /// The curve's point at `t` dropped on the surface by Newton from `guess`.
    fn station(&self, t: f64, guess: Point2, budget: &mut Budget) -> Result<Station, Halt> {
        let p = self.c.point(t);
        let foot = found(nurbs_invert::local_foot(
            self.n, p, guess, budget, self.stop,
        ))?;
        let Some((uv, _)) = foot.flatten() else {
            return Ok(Station {
                t,
                on: false,
                uv: guess,
            });
        };
        let noise = NOISE * p.x.abs().max(p.y.abs()).max(p.z.abs());
        let [cu, cv] = self.clip;
        // a foot across a seam is the point on the clip's side of it (PF1280)
        let near = self.across_seam(uv).unwrap_or(uv);
        let at = [near.x.clamp(cu.lo, cu.hi), near.y.clamp(cv.lo, cv.hi)];
        let on = self
            .n
            .point(at, [Approach::Above; 2])
            .is_ok_and(|q| (p - Point3::from(q)).length() <= self.tol + noise);
        Ok(Station { t, on, uv })
    }

    /// The stretches on the surface between two neighbouring breaks, in order: the runs of two
    /// stations or more, each end that is not a break placed by halving.
    fn on_piece(&self, a: f64, b: f64, budget: &mut Budget) -> Result<Vec<(f64, f64)>, Halt> {
        let [cu, cv] = self.clip;
        let mid = 0.5 * (a + b);
        let seed = match Extent2d::from_bounds(cu.lo, cv.lo, cu.hi, cv.hi) {
            // perf: certified to a tenth of `tol`, not to the rounding: the foot is a start for
            // the walk's Newton, whose own point is what is held to `tol`.
            Some(clip) => found(nurbs_invert::invert_gapped(
                self.n,
                self.c.point(mid),
                None,
                Some(&clip),
                0.1 * self.tol,
                budget,
                self.stop,
            ))?
            .map(|(foot, _)| foot),
            None => None,
        };
        let Some(seed) = seed else {
            return Ok(Vec::new());
        };
        let seed = seed.into_foot().at;
        let degree = match self.c {
            Curve::Line(_) => 1,
            Curve::Nurbs(n) => n.degree(),
            _ => 2,
        };
        // the steps from the middle to each end
        let half = (3 * (degree + 5)).div_ceil(2);
        let mut walk = |to: f64| -> Result<Vec<Station>, Halt> {
            let mut guess = seed;
            let mut side = Vec::with_capacity(half);
            for i in 1..=half {
                let t = if i == half {
                    to
                } else {
                    mid + (to - mid) * (i as f64 / half as f64)
                };
                let s = self.station(t, guess, budget)?;
                guess = s.uv;
                side.push(s);
            }
            Ok(side)
        };
        let mut stations = walk(a)?;
        let after = walk(b)?;
        stations.reverse();
        stations.push(self.station(mid, seed, budget)?);
        stations.extend(after);

        let mut out = Vec::new();
        let mut before = None;
        for run in stations.chunk_by(|x, y| x.on == y.on) {
            let next = run.last().map(|s| s.t);
            if let [first, .., last] = run
                && first.on
            {
                let lo = match before {
                    Some(off) => self.leaves(*first, off, budget)?,
                    None => first.t,
                };
                let off = stations.iter().find(|s| s.t > last.t);
                let hi = match off {
                    Some(off) => self.leaves(*last, off.t, budget)?,
                    None => last.t,
                };
                out.push((lo, hi));
            }
            before = next;
        }
        Ok(out)
    }

    /// The last parameter on the surface between a station on it and one at `off`.
    fn leaves(&self, mut on: Station, mut off: f64, budget: &mut Budget) -> Result<f64, Halt> {
        for _ in 0..LEAVES {
            let s = self.station(0.5 * (on.t + off), on.uv, budget)?;
            if s.on {
                on = s;
            } else {
                off = s.t;
            }
        }
        Ok(on.t)
    }
}
