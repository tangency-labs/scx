// Written for solidcorex. Apache-2.0.
//! The part of a run over which a line lies along the surface, where the surface bends away from it
//! at a knot line inside the extent (#1980): the straight side of a rounded wall, which goes over
//! smoothly into its corners.

use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{BEND_ROUNDINGS, Halt, Job, Search, Stretch, flat};
use crate::error::SurfaceError;
use crate::intersect::CurveSurfaceHit;
use crate::nurbs_invert::patch_on;

/// The part of a run that the line must lie along a straight piece of the surface for, without a gap,
/// for the piece to count.
///
/// A piece is straight where its control points are, to `e`, their rounding ([`BEND_ROUNDINGS`]). A
/// wall that bends evenly is that straight too over a short enough piece, of length `l`: it stands
/// off the line by `e` there, and by `tol` only over `l sqrt(tol / e)`, 84 times as long at the
/// coordinate 1e4 and a tolerance of 1e-6 and longer nearer the origin. So where a line touches such
/// a wall at a pair of knots that close together, the piece between them is no 16th of the run, and
/// neither is one in a corner beside a flat side.
const LEAST_PART: f64 = 1.0 / 16.0;

impl Search<'_> {
    /// The stretch `[from, to]` of `run` between the first and the last place the curve, a line, lies
    /// along a straight piece of the surface, the pieces that meet taken as one: `None` for another
    /// curve, or where there is none that is long enough a part of the run ([`LEAST_PART`]). `open` says which ends of the run,
    /// low and high, are at no end of the curve, no side and no crease.
    ///
    /// A run that ends neither at the curve's end nor at a side or a crease is a touch, for a line
    /// that touches a bent wall is within `tol` of it over such a run. A line that lies along a
    /// straight piece has one too, which goes on a little past the piece's sides: the surface
    /// leaves the line there, though its tangent plane does not turn at once. A line and a patch
    /// are each one polynomial (or quotient), so a line that lies on a patch does so from side to
    /// side: the pieces are the patches, and no place in between is looked for. So a run that stops at
    /// an open end while the line is still on the piece is not the stretch along it. A line leaning a
    /// little against a flat side has such runs: the search proves it to cross the side farther on and
    /// keeps only what lies about the crossing and at the side's ends.
    ///
    /// This only says how the run is to be read. That the line is within `tol` over the stretch is
    /// the run's own proof, and the ends are proved as any overlap's ([`Self::end_placed`]).
    // perf: only for a run told as a touch until here: a patch's points for each patch the run
    // passes, and the sides of one that is straight.
    pub(super) fn lies_along(
        &self,
        run: &[Stretch],
        open: [bool; 2],
        budget: &mut Budget,
    ) -> Result<Option<[f64; 2]>, Halt> {
        let Some(l) = self.c.as_line() else {
            return Ok(None);
        };
        let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
        let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
        let Some(over) = Extent1d::new(lo, hi) else {
            return Ok(None);
        };
        let mut pieces: Vec<Extent1d> = Vec::new();
        for job in &self.patches.jobs {
            let [cu, cv] = job.clip;
            let holds = |s: &&Stretch| {
                cu.lo <= s.uv.x && s.uv.x <= cu.hi && cv.lo <= s.uv.y && s.uv.y <= cv.hi
            };
            let Some(at) = run.iter().find(holds) else {
                continue;
            };
            self.tick(budget)?;
            let Some(patch) = self.patch_alone(job) else {
                continue;
            };
            let along = self.along_patch(&l, &over, &patch, at.uv, budget)?;
            pieces.extend(along.iter().filter_map(|t| t.intersect(over)));
        }
        // the reading of a flat patch's sides takes places this near as one
        let near = flat::NEAR_TOLS * self.tol / l.direction().length();
        pieces.sort_by(|a, b| a.min().total_cmp(&b.min()));
        let mut joined: Vec<[f64; 2]> = Vec::new();
        for t in pieces {
            match joined.last_mut() {
                Some([_, to]) if t.min() <= *to + near => *to = to.max(t.max()),
                _ => joined.push([t.min(), t.max()]),
            }
        }
        joined.retain(|[a, b]| b - a >= LEAST_PART * over.length());
        let (Some(&[from, _]), Some(&[_, to])) = (joined.first(), joined.last()) else {
            return Ok(None);
        };
        let [low, high] = open;
        let stops = (low && from - lo <= near) || (high && hi - to <= near);
        Ok((!stops).then_some([from, to]))
    }

    /// Where the line `l` over `over` lies along the `patch`: the stretches on it of a line in the
    /// plane of a flat one ([`flat::along_flat_patch`]), else the ruling through `uv` where that is
    /// straight and the line runs along it ([`flat::side_run`]).
    fn along_patch(
        &self,
        l: &Line,
        over: &Extent1d,
        patch: &NurbsSurface<3>,
        uv: Point2,
        budget: &mut Budget,
    ) -> Result<Vec<Extent1d>, Halt> {
        let net = patch.points().points();
        let far = (net.iter().flatten()).fold(0.0_f64, |m, x| m.max(x.abs()));
        let fine = BEND_ROUNDINGS * f64::EPSILON * far;
        let near = |p: &[f64; 3], from: Point3, across: &dyn Fn(Vec3) -> f64| {
            across(Point3::from(*p) - from) <= fine
        };
        let first = net.first().copied().map(Point3::from);
        if let (Some(first), Some(m)) = (first, flat::net_normal(patch))
            && net.iter().all(|p| near(p, first, &|d| d.dot(m).abs()))
        {
            let (c, clip) = (Curve::from(*l), patch.domain());
            let hits = flat::along_flat_patch(&c, over, patch, &clip, self.tol, budget, self.stop);
            let hits = match hits {
                Ok(hits) => hits.unwrap_or_default(),
                Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
                Err(_) => Vec::new(),
            };
            let stretches: Vec<Extent1d> = (hits.into_iter())
                .filter_map(|h| match h {
                    CurveSurfaceHit::Overlap { t } => Some(t),
                    CurveSurfaceHit::Point { .. } => None,
                })
                .collect();
            if !stretches.is_empty() {
                return Ok(stretches);
            }
        }
        let straight = |axis: ParamAxis, at: f64| {
            let ruling = patch.iso(axis, at).ok()?;
            let points = ruling.points();
            let from = points.first().copied().map(Point3::from)?;
            let way = (Point3::from(*points.last()?) - from).normalized()?;
            (points.iter())
                .all(|p| near(p, from, &|d| d.cross(*way).length()))
                .then(|| flat::side_run(l, &ruling, self.tol))
                .flatten()
        };
        Ok([(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)]
            .into_iter()
            .filter_map(|(axis, at)| straight(axis, at))
            .collect())
    }

    /// The patch of `job` over its clip as a surface of its own. `None` where the clip reaches past
    /// the patch's knots (a sliver merged into it), or a weight is none.
    fn patch_alone(&self, job: &Job) -> Option<NurbsSurface<3>> {
        let [Ivl { lo: u0, hi: u1 }, Ivl { lo: v0, hi: v1 }] = job.clip;
        let [su, sv] = job.span;
        let p = patch_on(self.n, su, sv, Point2::new(u0, v0), Point2::new(u1, v1))?;
        let (du, dv) = p.degrees;
        let knots = |degree: usize, lo: f64, hi: f64| {
            let ends = [lo, hi]
                .into_iter()
                .flat_map(|t| core::iter::repeat_n(t, degree + 1));
            KnotVector::new(degree, ends.collect()).ok()
        };
        let points = (p.net.iter()).map(|([x, y, z, w], _)| [x / w, y / w, z / w]);
        let weights = (self.n.weights().is_some())
            .then(|| Net::new(du + 1, dv + 1, p.net.iter().map(|(h, _)| h[3]).collect()));
        NurbsSurface::new(
            knots(du, u0, u1)?,
            knots(dv, v0, v1)?,
            Net::new(du + 1, dv + 1, points.collect()).ok()?,
            weights.transpose().ok()?,
        )
        .ok()
    }
}
