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
use scx_nurbs::bezier_net::Hb;
use scx_nurbs::whole_pieces::{OfSpan, WholePieces};
use scx_nurbs::{Approach, KnotVector};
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

/// The spans of a surface that a line lies on, one after the other ([`Search::carried_on`]).
struct Carried {
    /// Where the line lies on them.
    held: [f64; 2],
    /// The longest straight piece among them, the pieces that meet taken as one.
    straight: Option<[f64; 2]>,
}

/// The stretch over both `a` and `b`.
const fn joined([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [a.min(c), b.max(d)]
}

/// Whether the span `of` a ruling lies on the line `l`, and is straight: `None` where it doesn't lie on it.
///
/// It does where each of its own Bézier points is within `tol` of the line, its rounding added: the span lies in
/// their hull. It is straight where they are, to their rounding. Neither holds where the polynomial piece the
/// span is a part of is told not to be so, and the answer is the same wherever a knot or the seam parts the
/// piece. The piece only takes away: by its points alone nothing is proved of the span
/// ([`OfSpan::whole`]). `None` for a weight that is not positive.
fn lies_on(l: &Line, tol: f64, of: OfSpan<'_>) -> Option<bool> {
    let d = l.direction();
    let place = |([x, y, z, w], _): &Hb| Point3::new(x / w, y / w, z / w);
    // how far from its place a point may be by its bounds
    let doubt = |([x, y, z, w], [ex, ey, ez, ew]): &Hb| {
        let least = w - ew;
        if least.is_nan() || least <= 0.0 {
            return f64::INFINITY;
        }
        let [x, y, z] = [(x, ex), (y, ey), (z, ez)].map(|(q, e)| (e + (q / w).abs() * ew) / least);
        Vec3::new(x, y, z).length()
    };
    if !(of.whole.iter().chain(of.own)).all(|([_, _, _, w], _)| *w > 0.0) {
        return None;
    }
    let far = (of.own.iter().map(place)).fold(0.0_f64, |m, p| {
        m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
    });
    let fine = BEND_ROUNDINGS * f64::EPSILON * far;
    let off = |h: &Hb| (place(h) - l.origin()).cross(d).length() / d.length();
    if (of.whole.iter()).any(|h| off(h) - doubt(h) > tol)
        || !(of.own.iter()).all(|h| off(h) + doubt(h) + fine <= tol)
    {
        return None;
    }
    let straight = |points: &[Hb]| {
        let from = place(points.first()?);
        let way = (place(points.last()?) - from).normalized()?;
        let near = |h: &Hb| (place(h) - from).cross(*way).length() <= fine + doubt(h);
        Some(points.iter().all(near))
    };
    Some(straight(of.own) == Some(true) && straight(of.whole) == Some(true))
}

impl Search<'_> {
    /// The stretch `[from, to]` of `run` between the first and the last place the curve, a line, lies
    /// along a straight piece of the surface, the pieces that meet taken as one, and on over the spans
    /// beside them that keep within `tol` ([`Self::carried_on`]): `None` for another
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
    // perf: only for a run told as a touch until here: a unit for each patch of the search, the run's
    // stretches for each that its feet's box meets, a patch's points for each patch the run passes
    // (up to four times), and the sides of one that is straight.
    pub(super) fn lies_along(
        &self,
        run: &[Stretch],
        open: [bool; 2],
        budget: &mut Budget,
    ) -> Result<Option<[f64; 2]>, Halt> {
        let Some(l) = self.c.as_line() else {
            return Ok(None);
        };
        let walk = run.len() as u64;
        self.pay(walk, budget)?;
        let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
        let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
        let Some(over) = Extent1d::new(lo, hi) else {
            return Ok(None);
        };
        // the box of the run's feet: the run is walked again only for a patch that meets it
        let ends = |k: fn(&Stretch) -> f64| {
            (run.iter().map(k)).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
                [a.min(x), b.max(x)]
            })
        };
        let ([u0, u1], [v0, v1]) = (ends(|s| s.uv.x), ends(|s| s.uv.y));
        let mut pieces: Vec<(Extent1d, Point2)> = Vec::new();
        let mut passed: Vec<Point2> = Vec::new();
        for job in &self.patches.jobs {
            self.pay(1, budget)?;
            let [cu, cv] = job.clip;
            if u1 < cu.lo || cu.hi < u0 || v1 < cv.lo || cv.hi < v0 {
                continue;
            }
            self.pay(walk, budget)?;
            let holds = |s: &&Stretch| {
                cu.lo <= s.uv.x && s.uv.x <= cu.hi && cv.lo <= s.uv.y && s.uv.y <= cv.hi
            };
            let Some(at) = run.iter().find(holds) else {
                continue;
            };
            passed.push(at.uv);
            self.tick(budget)?;
            let Some(patch) = self.patch_alone(job) else {
                continue;
            };
            let along = self.along_patch(&l, &over, &patch, at.uv, budget)?;
            pieces.extend((along.iter()).filter_map(|t| Some((t.intersect(over)?, at.uv))));
        }
        // the reading of a flat patch's sides takes places this near as one
        let near = flat::NEAR_TOLS * self.tol / l.direction().length();
        pieces.sort_by(|(a, _), (b, _)| a.min().total_cmp(&b.min()));
        let mut whole: Vec<([f64; 2], Point2)> = Vec::new();
        for (t, uv) in pieces {
            match whole.last_mut() {
                Some(([_, to], _)) if t.min() <= *to + near => *to = to.max(t.max()),
                _ => whole.push(([t.min(), t.max()], uv)),
            }
        }
        let long = |[a, b]: [f64; 2]| b - a >= LEAST_PART * over.length();
        whole.retain(|&(t, _)| long(t));
        let [from, to] = if let (Some(&(first, low_uv)), Some(&(last, high_uv))) =
            (whole.first(), whole.last())
        {
            let low = self.carried_on(&l, Some(first), low_uv, near, budget)?;
            let high = self.carried_on(&l, Some(last), high_uv, near, budget)?;
            [
                low.map_or(first, |c| c.held)[0],
                high.map_or(last, |c| c.held)[1],
            ]
        } else {
            // The straight piece is out of the line's reach: the line ends on a span beside it, and
            // lies along that as a longer one would.
            let mut held: Option<[f64; 2]> = None;
            for uv in passed {
                self.tick(budget)?;
                let at = self.nearest_on(&l, uv).map(|(t, _)| t);
                // a foot on the spans already found finds them again
                if let (Some([a, b]), Some(t)) = (held, at)
                    && (a..=b).contains(&t)
                {
                    continue;
                }
                let on = self.carried_on(&l, None, uv, near, budget)?;
                if let Some(on) = on.filter(|c| c.straight.is_some_and(long)) {
                    held = Some(held.map_or(on.held, |h| joined(h, on.held)));
                }
            }
            let Some(held) = held else {
                return Ok(None);
            };
            held
        };
        let (from, to) = (from.max(lo), to.min(hi));
        if from >= to {
            return Ok(None);
        }
        let [low, high] = open;
        let stops = (low && from - lo <= near) || (high && hi - to <= near);
        Ok((!stops).then_some([from, to]))
    }

    /// Makes one of two `runs` of a line, one after the other, where the line lies along the surface
    /// from the one to the other: the spans from the first one's last foot on keep within `tol` of it
    /// ([`Self::carried_on`]) as far as the second, a straight piece no shorter than [`LEAST_PART`] of both
    /// among them. The search keeps the stretches that may hold a zero or a turn and those at the ends of the
    /// surface's knots, so a line that leaves a flat side slowly had one run on either side of a
    /// span it is as near to as to them.
    // perf: nothing for a line with one run; else a unit a stretch and one walk ([`Self::carried_on`]) a gap.
    pub(super) fn join_along(
        &self,
        runs: &mut Vec<Vec<Stretch>>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let (Some(l), true) = (self.c.as_line(), runs.len() > 1) else {
            return Ok(());
        };
        let near = flat::NEAR_TOLS * self.tol / l.direction().length();
        let mut out: Vec<Vec<Stretch>> = Vec::with_capacity(runs.len());
        for run in core::mem::take(runs) {
            self.pay(run.len() as u64, budget)?;
            let Some(last) = out.last_mut() else {
                out.push(run);
                continue;
            };
            self.pay(last.len() as u64, budget)?;
            let end = last.iter().max_by(|a, b| a.hi.total_cmp(&b.hi));
            let from = last.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
            let next = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
            let to = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
            let on = match end {
                Some(end) => self.carried_on(&l, None, end.uv, near, budget)?,
                None => None,
            };
            let one = on.zip(end).is_some_and(|(on, end)| {
                let long = |[a, b]: [f64; 2]| b - a >= LEAST_PART * (to - from);
                on.held[0] <= end.hi && next <= on.held[1] && on.straight.is_some_and(long)
            });
            if one {
                last.extend(run);
            } else {
                out.push(run);
            }
        }
        *runs = out;
        Ok(())
    }

    /// The straight `piece` of the line `l`, whose foot on it is `uv`, with the spans of the surface
    /// beside it that the line, carried on past its own ends, lies on within `tol` though they are not
    /// straight: whole spans of the ruling through the foot, one after the other for as long as
    /// each lies on the line by its own Bézier points and by those of its polynomial piece ([`lies_on`]), and
    /// through the seam of a closed surface. What is `near` counts as touching. Without a `piece` the spans
    /// about the foot alone, the one that holds it first. `None` where there are none.
    ///
    /// A plane along the sweep of such a wall shares these spans with it by the same rule (`scx-ssi`,
    /// `extruded/parallel.rs`). An edge of a plane face told to leave the wall sooner would get a
    /// corner in the middle of the strip the two faces share.
    // perf: for the ruling along each parameter two points, and where they are on the line the points of the
    // ruling, and a step for each span read, the first one refused included, at most every span once
    // each way.
    fn carried_on(
        &self,
        l: &Line,
        piece: Option<[f64; 2]>,
        uv: Point2,
        near: f64,
        budget: &mut Budget,
    ) -> Result<Option<Carried>, Halt> {
        let mut on = piece.map(|held| Carried {
            held,
            straight: None,
        });
        for along in [ParamAxis::U, ParamAxis::V] {
            let (at, closed) = match along {
                ParamAxis::U => (uv.x, self.seams[0].is_some()),
                ParamAxis::V => (uv.y, self.seams[1].is_some()),
            };
            let knots = self.n.knot_vector(along);
            let Ok(start) = knots.span(at, Approach::Above) else {
                continue;
            };
            // a ruling across the line, or off it, has nothing to go on over
            self.tick(budget)?;
            if !self.span_ends(along, start, uv).is_some_and(|ends| {
                (ends.into_iter()).all(|uv| {
                    self.nearest_on(l, uv)
                        .is_some_and(|(_, off)| off <= self.tol)
                })
            }) {
                continue;
            }
            self.pay(knots.point_count() as u64, budget)?;
            let (across, x) = match along {
                ParamAxis::U => (ParamAxis::V, uv.y),
                ParamAxis::V => (ParamAxis::U, uv.x),
            };
            let Ok(ruling) = self.n.iso(across, x) else {
                continue;
            };
            let pieces = WholePieces::new(&ruling);
            let (first, end) = (knots.degree(), knots.point_count());
            for up in [true, false] {
                let mut span = start;
                loop {
                    self.tick(budget)?;
                    if let Some([a, b]) = self.span_ends(along, span, uv) {
                        let Some((t, straight)) = self.held_span(l, along, &pieces, [a, b]) else {
                            break;
                        };
                        let t = [t.min(), t.max()];
                        match &mut on {
                            Some(on) => {
                                if t[1] < on.held[0] - near || on.held[1] + near < t[0] {
                                    break;
                                }
                                on.held = joined(on.held, t);
                            }
                            None => {
                                on = Some(Carried {
                                    held: t,
                                    straight: None,
                                });
                            }
                        }
                        if let Some(on) = on.as_mut().filter(|_| straight) {
                            on.straight = Some(match on.straight {
                                Some(s) if t[0] <= s[1] + near && s[0] - near <= t[1] => {
                                    joined(s, t)
                                }
                                Some(s) if s[1] - s[0] >= t[1] - t[0] => s,
                                _ => t,
                            });
                        }
                    }
                    span = if up {
                        if span + 1 < end {
                            span + 1
                        } else if closed {
                            first
                        } else {
                            break;
                        }
                    } else if span > first {
                        span - 1
                    } else if closed {
                        end - 1
                    } else {
                        break;
                    };
                    if span == start {
                        break;
                    }
                }
            }
        }
        Ok(on)
    }

    /// The feet, `uv` but for the parameter `along`, at the two knots of the `span`. `None` where the two
    /// knots are one.
    fn span_ends(&self, along: ParamAxis, span: usize, uv: Point2) -> Option<[Point2; 2]> {
        let knots = self.n.knot_vector(along).knots();
        let (a, b) = (*knots.get(span)?, *knots.get(span + 1)?);
        let at = |t: f64| match along {
            ParamAxis::U => Point2::new(t, uv.y),
            ParamAxis::V => Point2::new(uv.x, t),
        };
        (a < b).then(|| [at(a), at(b)])
    }

    /// The stretch of the line `l` between the places nearest the `ends` of a span of the ruling along
    /// `along`, where the span lies on the line, and whether it is straight ([`lies_on`]). `pieces` are the
    /// ruling's.
    fn held_span(
        &self,
        l: &Line,
        along: ParamAxis,
        pieces: &WholePieces,
        ends: [Point2; 2],
    ) -> Option<(Extent1d, bool)> {
        let span = ends.map(|uv| match along {
            ParamAxis::U => uv.x,
            ParamAxis::V => uv.y,
        });
        let straight = lies_on(l, self.tol, pieces.over(span)?)?;
        let [(a, _), (b, _)] = [self.nearest_on(l, ends[0])?, self.nearest_on(l, ends[1])?];
        Some((Extent1d::new(a.min(b), a.max(b))?, straight))
    }

    /// Where on the line `l` the place nearest the surface's point at `uv` is, and how far off it is.
    fn nearest_on(&self, l: &Line, uv: Point2) -> Option<(f64, f64)> {
        let p = (self.n.point([uv.x, uv.y], [Approach::Above; 2])).ok()?;
        let (d, to) = (l.direction(), Point3::from(p) - l.origin());
        Some((to.dot(d) / d.dot(d), to.cross(d).length() / d.length()))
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
        // the points, their box and their plane
        self.tick(budget)?;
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
            // what the reading below looks at before its first own charge, and the four sides
            self.tick(budget)?;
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
        // both rulings, a row of the points each
        self.tick(budget)?;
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

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::indexing_slicing,
        clippy::cast_precision_loss
    )]
    use super::*;
    use scx_nurbs::NurbsCurve;

    /// A curve of the degree `p` over the spans between the `ends`, a point a millimetre along x, with these
    /// `heights`.
    fn curve(p: usize, heights: &[f64], ends: &[f64]) -> NurbsCurve<3> {
        let spans = ends.len() - 1;
        assert_eq!(heights.len(), p * spans + 1);
        let mut knots = vec![ends[0]];
        for &t in ends {
            knots.extend(core::iter::repeat_n(t, p));
        }
        knots.push(ends[spans]);
        let points = (heights.iter().enumerate())
            .map(|(i, z)| [i as f64, 0.0, *z])
            .collect();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
    }

    /// The spans of the curve that lie on the line at the height `up`, along x or against it.
    fn on(c: &NurbsCurve<3>, ends: &[f64], up: f64, way: f64) -> Vec<Option<bool>> {
        let l = Line::new(Point3::new(0.0, 0.0, up), Vec3::new(way, 0.0, 0.0)).unwrap();
        let pieces = WholePieces::new(c);
        (ends.windows(2))
            .map(|w| lies_on(&l, 1e-5, pieces.over([w[0], w[1]]).unwrap()))
            .collect()
    }

    /// Two spans that are one polynomial only to the rounding of a large height, or of a high degree: the
    /// second bends off the line by many tolerances, `0.001 * 924 / 4096` and `C(31, 15) / 2^31` in its middle.
    /// The first lies on the line and the second doesn't, the curve run either way.
    #[test]
    fn a_span_that_bends_within_the_rounding_of_its_piece_does_not_lie_on_the_line() {
        for (p, up, bent, bend) in [(12, 1e6, 18, 1e-3), (31, 0.0, 46, 1.0)] {
            let mut heights = vec![up; 2 * p + 1];
            heights[bent] += bend;
            let ends = [0.0, 1.0, 2.0];
            for way in [1.0, -2.0] {
                assert_eq!(
                    on(&curve(p, &heights, &ends), &ends, up, way),
                    [Some(true), None],
                    "{p}"
                );
                let back: Vec<f64> = heights.iter().rev().copied().collect();
                assert_eq!(
                    on(&curve(p, &back, &ends), &ends, up, way),
                    [None, Some(true)],
                    "{p}"
                );
            }
        }
    }

    /// Two knots one step apart: the span between them starts a millimetre off the line, and the one after them
    /// lies on it.
    #[test]
    fn a_span_between_two_knots_a_step_apart_is_read_by_itself() {
        let ends = [0.0, 1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON, 2.0];
        let c = curve(1, &[1.0, 1.0, 0.0, 0.0], &ends);
        assert_eq!(on(&c, &ends, 0.0, 1.0), [None, None, Some(true)]);
        let ends = [0.0, 1.0 - 2.0 * f64::EPSILON, 1.0 - f64::EPSILON, 2.0];
        let c = curve(1, &[0.0, 0.0, 1.0, 1.0], &ends);
        assert_eq!(on(&c, &ends, 0.0, 1.0), [Some(true), None, None]);
    }
}
