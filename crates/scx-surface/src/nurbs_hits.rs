// Written for solidcorex. Apache-2.0.
//! Where a curve meets a NURBS surface: a line, circle, ellipse, parabola or hyperbola
//! (research 77 §6.3, row RY2) or a NURBS curve (research 80 `BO23g`, lifting 77 Q5).
//! Certified boxes in `(u, v, t)` over the surface's Bézier patches, through
//! [`scx_algo::global_solve`] as [`crate::nurbs_invert`] is. Nothing samples a grid; only
//! the pin's coincidence check samples the curve, to refuse ([`Search::coincident`]).
//!
//! - **Coincident.** Before any search, the pin's coincidence check
//!   ([`Search::coincident`]), for a curve that is not a line (the pin answers lines by its
//!   line intersector first, so a line on the surface keeps its overlap): a curve it reads as lying on the surface is one the pin drops
//!   to the surface as a range (`Surface::global_curve_intersect`) instead of searching.
//!   [`intersect`] leaves the call undecided there, as the pin stops searching there, not
//!   walked through the floor to [`ALONG_PIECES`] (80 `BO41` as built). [`intersect_ranged`]
//!   answers it by the stretches of the curve that lie on the surface
//!   ([`Search::stretches`]: the pin's `coincident_drop`, sampled, owing
//!   [`Owed::CoincidentRange`](scx_num::cert::Owed::CoincidentRange); 80 `BO23m`). Where it
//!   finds none (a curve touching the surface at the check's samples only, PF2675), the curve
//!   is searched as any other.
//! - **In a flat patch.** A line in the plane of a patch whose net is flat within `tol` is
//!   answered by the places it passes the patch's sides in that plane ([`flat::along_flat_patch`]),
//!   before any search: the boxes below would follow it down to the floor where it crosses a
//!   side and end undecided there (research 88 `N1a`).
//! - **Cull.** Each patch's certified hull ([`Surface::hulls`]) grown by `tol` is a box; the
//!   patches form a balanced tree of them, and a node the curve's slab (a line's `t` range
//!   through the box, a conic's interval box over its range, a NURBS curve's Bézier pieces'
//!   control-hull boxes) misses is dropped with its patches. A line's range on a surviving
//!   patch is its slab through the patch's box and through the slab of the hull along the
//!   patch's normal axis; a NURBS curve's ranges are its pieces whose boxes meet the patch's,
//!   each searched apart (the pin's curve-span against Bézier-patch leaf pairs,
//!   `CsiGlobalSolver`), so no box in `t` holds a knot of the curve inside it, and the curve
//!   over a box is enclosed with its control hull there ([`Curve::enclose_derivs_over`]).
//! - **Boxes.** A box `X = U x V x T` is enclosed by the patch's polynomial
//!   ([`NurbsSurface::partials_over_piece`], about the curve's point at the middle of `T`) and
//!   the curve's interval jet. It is dropped when a component of `F = S(u, v) - C(t)` is
//!   farther than `tol` from 0. Where `g = (S_u x S_v) . C'` excludes 0 over it the curve
//!   meets the surface transversally there, and Krawczyk's test on `F` over the box grown by
//!   an eighth (as `scx-ssi`'s general solve) drops it, proves one crossing in it (refined by
//!   Newton and a tight Krawczyk box), or leaves it open. One left open down to the floor
//!   holds the curve within `tol` of the patch over all of it, a contact at the tolerance (a
//!   line leaving a sharply turning wall's ridge along its tangent, where `g` vanishes only
//!   at the ridge): it is read by its feet as a grazing box is.
//! - **Grazing.** Where `g` holds 0 the box is dropped when `F` along the patch's normal at its
//!   middle is farther than `tol` from 0 ([`Search::clear_of`]: a curve beside a bent patch).
//!   Any other is tested for the foot of the curve point on the patch, before the box's size is
//!   checked against the floor: `G = ((S - C) . S_u,
//!   (S - C) . S_v) = 0` by Krawczyk over `Y` for every `t` in `T` at once, where `Y` is
//!   first a box about the Newton foot of the curve's middle point (hulled with the box's
//!   `U x V`) and then `U x V` grown by an eighth, and the proved box is re-proved over its own
//!   growth while that halves it. Past the patch's clip `Y` is enclosed on the surface's
//!   own pieces where it is C1 across ([`Search::surface`]), not on the patch's polynomial
//!   continued over the next patch; past a crease, as past the extent, the patch continues.
//!   A Krawczyk image that misses a `Y` holding `U x V`'s coincidence proves no foot of `T`
//!   in the box, which is dropped. Proved, every `t` in `T` has exactly one foot in `Y` (and
//!   every point where the curve meets the patch in the box is one), so the curve's signed
//!   distance `delta(t) = (C - S) . n` to that sheet is a smooth function of `t` with
//!   `delta' = C' . n`. `T` is then cut, each piece searching only the growth of its parent's
//!   proved foot box, until each piece is far (`|delta| > tol` by the mean-value form about
//!   its middle, met with `delta`'s direct enclosure), monotone (`delta'` excludes 0: at most
//!   one crossing, found by Newton on `F` and proved by Krawczyk where the ends' signs differ,
//!   and the stretch within `tol` bounded by the slope), or turning (`delta'` holds 0 and
//!   either `delta` is within `tol` over all of it or its curve length is down to the floor:
//!   a possible turning point). A foot that leaves the patch is followed to the floor; one
//!   that leaves the surface's extent marks an edge. A foot box wholly within the coincidence
//!   of a side of the extent, read in the uv ([`crate::no_width`]), is kept as on the side,
//!   not dropped as past it (row PF2008): an arc tangent to the surface along the extent's
//!   edge line is found whichever way its feet round across the side. A run with a possible
//!   turning point whose feet stay on the side line, and that reaches neither the curve's
//!   end, nor a crease, nor past the side (a stretch's feet past the side's coincidence, or
//!   the next piece of `t` dropped for feet past it) at either end, is a touch along the edge
//!   line where `delta`'s proved signs past its two ends agree: read as one, not as an
//!   overlap about it; where they differ it is a shallow crossing on the edge line and stays
//!   an overlap; where either is not proved the call is undecided (row PF2048). A run that
//!   does reach one of those at one end lies along the edge line to there, and its feet on
//!   the side end it at the edge at the other too. A curve lying along the patch's edge
//!   within `tol` stops being cut where `|delta|` plus its feet's reach past the patch is
//!   within `tol`, else at the floor; past [`ALONG_PIECES`] such pieces in one call it is
//!   undecided, not walked to the budget's end. A box whose `(U, V, T)` lies in one already
//!   proved is skipped.
//! - **Undecided.** A box whose image is down to `tol` and is neither dropped, proved nor
//!   grazing-proved ends the call with [`SurfaceError::Undecided`] at its `t`: the caller
//!   reads it as unclean (a ray tries its next direction), never as an empty answer.
//! - **At a pole.** On a side of the surface that is one point `P` the normal is zero, and no
//!   box there is proved by the steps above. A curve through `P` across the sheet is proved by
//!   the sheet's polar form instead ([`Search::at_pole`]); one that touches it there is
//!   undecided.
//!
//! **Reading.** As the analytic arms ([`crate::intersect`]): the stretches within `tol`
//! (turning and monotone pieces, and a tolerance-wide stretch about each proved crossing) that
//! touch in `t` form runs. A run reaching the curve's ends or the surface extent's edge at
//! both of its ends is an [`CurveSurfaceHit::Overlap`]; otherwise a run with a turning piece is
//! one [`Contact::Tangent`] at its nearest possible turning point (the crossings inside are
//! the same touch at the tolerance); otherwise its crossings are [`Contact::Crossing`], a run
//! that is only a curve end a crossing at that end. Crossings found twice (a knot line, the
//! seam of a closed surface, the next patch's grown box) are the same point within `tol` and
//! kept once.
//!
//! The work is charged to the [`Budget`]: one unit for each tree node, and for each box, each
//! piece of `T` and each foot or crossing refined as many units as a piece of the surface has
//! control points, since each such step encloses a piece afresh (a fillet edge lying along a
//! bicubic face once took 180 s at one unit a step); the [`Stop`] is polled at the same points. A search
//! that finishes gives the same bits whatever the budget's limit.

use core::cmp::Ordering;
use core::convert::Infallible;
use core::f64::consts::TAU;
use std::sync::OnceLock;

use scx_algo::error::{SolveError, SolveFailure};
use scx_algo::global_solve::{
    self, Accumulator, Branch, BranchSolver, ChildOrder, Next, Operation, SolveOptions, Split,
    Unfinished,
};
use scx_algo::krawczyk::{
    Invert, Linearised, Settle, contraction, k_operator, krawczyk_region, newton, newton_until,
};
use scx_algo::solution::SolutionObject;
use scx_algo::split_tree::{NodeId, SplitTree};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::EFF_ZERO;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, Boundary, NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::hull::Hulls;
use crate::intersect::{Contact, CurveSurfaceHit};
use crate::no_width;
use crate::nurbs_invert;
use crate::surface::{Surface, nurbs_normal};
use crate::trim_image::KNOT_RANGE_SLACK;

mod extruded;
mod flat;
mod rim;
mod stretches;

/// A box's image size, in tolerances, at which it is undecided if nothing proved it.
const FLOOR_TOLS: f64 = 1.0;

/// The image size, in floors, below which a grazing box whose two foot boxes fail tries a
/// third about its feet's path ([`Search::foot_path`], row `PT45c`). A cost bound only (the
/// proof is the same Krawczyk test at any size): on larger boxes splitting is cheaper, and
/// at 1e4 the third box adds 0.8% to the `nurbs_hits` tests against 79% on every box, while
/// still deciding the grazes there that end `Undecided` without it.
const FOOT_PATH_FLOORS: f64 = 1e4;

/// The most pieces, in one call, kept within `tol` while their feet leave their patch: a
/// curve lying along a patch's edge, which [`Search::feet`] cuts finely along its whole
/// length (an edge along a loft's end took 4.3M units, 13 s). Past it the call is
/// [`SurfaceError::Undecided`], read as unclean.
const ALONG_PIECES: u32 = 1 << 15;

/// The most bisections that place a crossing or a turning point by sign.
const BISECTIONS: u32 = 64;

/// The most re-proofs that tighten a foot's box.
const TIGHTEN_STEPS: u32 = 3;

/// The relative gap, in `t`, at which two stretches still touch (their ends are computed).
const TOUCH_REL: f64 = 64.0 * f64::EPSILON;

/// An interval 3-vector.
type V3 = [Ivl; 3];

/// Why a search stopped.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Halt {
    Exhausted(Exhausted),
    Stopped,
    Undecided(f64),
    Defect(&'static str),
}

impl From<Halt> for SurfaceError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
            Halt::Undecided(t) => Self::Undecided { t },
            Halt::Defect(reason) => Self::Defect { reason },
        }
    }
}

/// Whether `c` is a line, as the pin's `SmCurve::IsLine(10, EFF_ZERO)` decides before its
/// global curve intersect hands a line to the line intersector: a [`Curve::Line`]; a NURBS
/// curve that is one ([`Curve::as_line`]); or one whose ten samples step evenly
/// along the chord between its ends within [`EFF_ZERO`] and whose tangents lie within one
/// degree of that chord. Other curves are not lines.
fn is_line(c: &Curve) -> bool {
    const SAMPLES: usize = 10;
    let n = match c {
        Curve::Line(_) => return true,
        Curve::Nurbs(n) => n,
        _ => return false,
    };
    let domain = n.domain();
    let (start, end) = (c.point(domain.min()), c.point(domain.max()));
    let base = end - start;
    if base.length_squared() < EFF_ZERO * EFF_ZERO {
        return false;
    }
    if c.as_line().is_some() {
        return true;
    }
    let spans = (SAMPLES - 1) as f64;
    let step = base / spans;
    let mut p1 = start;
    for i in 1..SAMPLES {
        let (t, side) = if i == SAMPLES - 1 {
            (domain.max(), Approach::Below)
        } else {
            (domain.evaluate(i as f64 / spans), Approach::Above)
        };
        let j = c.jet::<1>(t, side);
        let p0 = p1;
        p1 = j.point;
        if (p1 - p0 - step).length_squared() > EFF_ZERO * EFF_ZERO {
            return false;
        }
        if !j.d[0].is_parallel_to(base, 1.0f64.to_radians()) {
            return false;
        }
    }
    true
}

/// Every place the analytic curve `c` over `ce` meets the NURBS surface `n` (`s`'s arm) in
/// `se`, as [`crate::intersect::intersect_curve`] gives them (module docs).
pub(crate) fn intersect(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let tol = res.zone().mm();
    intersect_fine(c, ce, s, n, se, tol, tol, budget, stop)
}

/// As [`intersect`] at the tolerance `tol`, with boxes and pieces cut down to `fine` (at most
/// `tol`) before a box is undecided: a band far wider than the resolution (a ray's aperture,
/// research 88 PT400) is searched as finely as the resolution, not only to the band's width.
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_fine(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    tol: f64,
    fine: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_core(c, ce, s, n, se, tol, fine, false, budget, stop).map(|(hits, _)| hits)
}

/// [`intersect`] where a curve the pin's coincidence check reads as lying on the surface is
/// answered by the stretches of it that do ([`Search::stretches`], Sampled), as the
/// pin's `coincident_drop` does, instead of left undecided. The flag is true where the
/// answer is such ranges (80 `BO23m`).
pub(crate) fn intersect_ranged(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    let tol = res.zone().mm();
    intersect_core(c, ce, s, n, se, tol, tol, true, budget, stop)
}

#[allow(clippy::too_many_arguments)]
fn intersect_core(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    tol: f64,
    fine: f64,
    ranged: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    let Some(clip) = se.intersect(n.domain()) else {
        return Ok((Vec::new(), false));
    };
    if along_linear_boundary(c, ce, n, &clip, tol) {
        return Ok((vec![CurveSurfaceHit::Overlap { t: *ce }], false));
    }
    if let Some(hits) = extruded::along_extrusion(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, false));
    }
    if let Some(hits) = extruded::on_profile(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, false));
    }
    if extruded::clear_of(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((Vec::new(), false));
    }
    if let Some(hits) = flat::along_flat_patch(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, false));
    }
    let along = rim::along_straight_side(c, ce, n, &clip, tol);
    if along.is_empty() {
        return searched(c, ce, s, n, clip, tol, fine, ranged, budget, stop);
    }
    // perf: the stretches along a straight side take no search; the rest of `ce` is searched
    // as before, in up to one more piece than it was.
    let mut hits: Vec<CurveSurfaceHit> = Vec::new();
    let mut from = ce.min();
    for piece in along.iter().map(|t| Some(*t)).chain([None]) {
        let to = piece.map_or_else(|| ce.max(), |t| t.min());
        if let Some(rest) = Extent1d::new(from, to).filter(|r| r.length() > 0.0) {
            hits.extend(searched(c, &rest, s, n, clip, tol, fine, ranged, budget, stop)?.0);
        }
        if let Some(t) = piece {
            from = t.max();
        }
    }
    // A hit of a piece that reaches a stretch is the same touch as the stretch.
    let within = |t: f64| along.iter().any(|a| a.min() <= t && t <= a.max());
    let mut runs = along.clone();
    hits.retain(|h| match h {
        CurveSurfaceHit::Point { t, .. } => !within(*t),
        CurveSurfaceHit::Overlap { t } => {
            if let Some(r) = runs
                .iter_mut()
                .find(|a| t.min() <= a.max() && a.min() <= t.max())
            {
                *r = Extent1d::new(r.min().min(t.min()), r.max().max(t.max())).unwrap_or(*r);
                false
            } else {
                true
            }
        }
    });
    hits.extend(runs.into_iter().map(|t| CurveSurfaceHit::Overlap { t }));
    hits.sort_by(|a, b| start(a).total_cmp(&start(b)));
    Ok((hits, false))
}

/// The curve parameter a hit starts at.
fn start(h: &CurveSurfaceHit) -> f64 {
    match h {
        CurveSurfaceHit::Point { t, .. } => *t,
        CurveSurfaceHit::Overlap { t } => t.min(),
    }
}

/// [`intersect_core`]'s search, after the steps that decide a line up front.
#[allow(clippy::too_many_arguments)]
fn searched(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    clip: Extent2d,
    tol: f64,
    fine: f64,
    ranged: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    let Some(hulls) = s.hulls() else {
        return Err(SurfaceError::Undecided { t: ce.mid() });
    };
    let Some(mut search) = Search::new(c, ce, n, &hulls, clip, tol, stop) else {
        return Ok((Vec::new(), false));
    };
    search.floor = FLOOR_TOLS * fine.min(tol);
    // The pin answers a line by its line intersector before any coincidence check, so a line
    // lying on the surface keeps its overlap answer from the search.
    if !is_line(c) && search.coincident(budget)? {
        if !ranged {
            return Err(SurfaceError::Undecided { t: ce.mid() });
        }
        let ranges = search.stretches(budget)?;
        if !ranges.is_empty() {
            let hits = ranges
                .into_iter()
                .map(|t| CurveSurfaceHit::Overlap { t })
                .collect();
            return Ok((hits, true));
        }
        // PF2675: the check samples a few points, and a curve touching the surface at some of
        // them (a circle tangent to a wall at two corners of its extent and at its own start)
        // reads as lying on it, where the stretches, walked over every piece, find none. Such
        // a curve lies on the surface nowhere (to the walk's step, as the stretches owe), so
        // it is searched as any other curve: the certified search decides its touches, or
        // leaves the call undecided. The pin answers it by its drop's ranges, none: no
        // meeting at all (`Surface::global_curve_intersect`), the touches lost.
        // perf: the stretches' walk, then the search, on such a curve (SD320: 5.6x the pin on a
        // fusion cap's join, the search's feet near the tangent corners).
    }
    search.run(budget).map_err(SurfaceError::from)?;
    let hits = search.answer(budget).map_err(SurfaceError::from)?;
    Ok((hits, false))
}

// ---------------------------------------------------------------- along a straight boundary

/// Whether the straight curve `c` ([`Curve::as_line`]) lies, over all of `ce`, within `tol` of
/// one span of a straight (degree-1) boundary of `n` inside `clip`: an
/// [`CurveSurfaceHit::Overlap`] over `ce`,
/// decided before any search (a box edge along a loft's polyline end, which [`Search`] cuts
/// to [`ALONG_PIECES`] and leaves undecided).
///
/// A boundary is a side of the domain whose knots are clamped there, so the surface along it
/// is its first or last row (or column) of the net; with degree 1 along it, each span is the
/// segment of two control points, whatever the weights. Certificate: the two ends `P0`, `P1`
/// of the line over `ce` (interval-evaluated) are within `tol` of the points `Q0`, `Q1` of
/// one segment at their clamped projections (interval-evaluated, the points from the
/// homogeneous net where rational). Then for every `l` in `[0, 1]` the point `(1 - l) Q0 +
/// l Q1` is on the segment and within `(1 - l)|P0 - Q0| + l |P1 - Q1| <= tol` of the line's
/// point at the same fraction, so all of `ce` lies within `tol` of the surface at the span's
/// parameters, which must lie in `clip`.
fn along_linear_boundary(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
) -> bool {
    if !(ce.min().is_finite() && ce.max().is_finite()) {
        return false;
    }
    let at = |t: f64| match c {
        Curve::Line(l) => Some(l.point_over(Ivl::from(t))),
        Curve::Nurbs(l) if c.as_line().is_some() && l.domain().contains_value(t, 0.0) => {
            Some(c.enclose_derivs_over::<1>(Ivl::from(t)).point)
        }
        _ => None,
    };
    let (Some(p0), Some(p1)) = (at(ce.min()), at(ce.max())) else {
        return false;
    };
    let ends = [p0, p1].map(|p| [p.x, p.y, p.z]);
    let net = n.points();
    let point = |i: usize, j: usize| -> Option<V3> {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let (wp, w) = (wp.get(i, j)?, Ivl::from(*w.get(i, j)?));
                Some(wp.map(|x| Ivl::from(x) / w))
            }
            _ => net.get(i, j).map(|p| p.map(Ivl::from)),
        }
    };
    let (rows, cols) = (net.nrows(), net.ncols());
    let sides = [
        (ParamAxis::U, false),
        (ParamAxis::U, true),
        (ParamAxis::V, false),
        (ParamAxis::V, true),
    ];
    sides.into_iter().any(|(across, at_max)| {
        let along = match across {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        if n.degree(along) != 1 || !clamped_at(n.knots(across), n.degree(across), at_max) {
            return false;
        }
        let (domain, reach, span_of) = match across {
            ParamAxis::U => (
                n.domain().x_interval(),
                clip.x_interval(),
                clip.y_interval(),
            ),
            ParamAxis::V => (
                n.domain().y_interval(),
                clip.y_interval(),
                clip.x_interval(),
            ),
        };
        let reaches = if at_max {
            reach.max() >= domain.max()
        } else {
            reach.min() <= domain.min()
        };
        if !reaches {
            return false;
        }
        let (count, line) = match across {
            ParamAxis::U => (cols, if at_max { rows - 1 } else { 0 }),
            ParamAxis::V => (rows, if at_max { cols - 1 } else { 0 }),
        };
        let at = |k: usize| match across {
            ParamAxis::U => point(line, k),
            ParamAxis::V => point(k, line),
        };
        let knots = n.knots(along);
        (0..count.saturating_sub(1)).any(|k| {
            let (Some(&k0), Some(&k1)) = (knots.get(k + 1), knots.get(k + 2)) else {
                return false;
            };
            if k0 >= k1 || k0 < span_of.min() || k1 > span_of.max() {
                return false;
            }
            let (Some(a), Some(b)) = (at(k), at(k + 1)) else {
                return false;
            };
            ends.iter().all(|&p| near_segment(p, a, b, tol))
        })
    })
}

/// Whether the knots' first (or, `at_max`, last) `degree + 1` are equal.
fn clamped_at(knots: &[f64], degree: usize, at_max: bool) -> bool {
    let end = if at_max { knots.last() } else { knots.first() };
    let Some(&end) = end else {
        return false;
    };
    let p1 = degree + 1;
    knots.len() >= p1
        && if at_max {
            knots.iter().rev().take(p1).all(|&k| k == end)
        } else {
            knots.iter().take(p1).all(|&k| k == end)
        }
}

/// Whether `p` is certainly within `tol` of the segment `a b`: of its point at the clamped
/// projection of `p`'s middle, each enclosed by intervals.
fn near_segment(p: V3, a: V3, b: V3, tol: f64) -> bool {
    let mid = |x: V3| x.map(Ivl::mid);
    let ([px, py, pz], [ax, ay, az], [bx, by, bz]) = (mid(p), mid(a), mid(b));
    let d = [bx - ax, by - ay, bz - az];
    let e = [px - ax, py - ay, pz - az];
    let dd = d.iter().map(|x| x * x).sum::<f64>();
    let s = if dd > 0.0 {
        (e.iter().zip(&d).map(|(x, y)| x * y).sum::<f64>() / dd).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let s = Ivl::from(s);
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    let q: V3 = [a0 + s * (b0 - a0), a1 + s * (b1 - a1), a2 + s * (b2 - a2)];
    let gap = sub(p, q);
    let d2 = dot(gap, gap);
    d2.is_finite() && d2.hi <= tol * tol * (1.0 - 4.0 * f64::EPSILON)
}

// ---------------------------------------------------------------- interval vectors

fn v3(v: Vec3<Ivl>) -> V3 {
    [v.x, v.y, v.z]
}

fn sub(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn dot(a: V3, b: V3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

fn cross(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

/// The largest magnitude of a component.
fn mag(a: V3) -> f64 {
    a.iter().fold(0.0_f64, |m, x| m.max(x.mag()))
}

fn finite<const N: usize>(a: &[Ivl; N]) -> bool {
    a.iter().all(|x| x.is_finite())
}

fn width(x: Ivl) -> f64 {
    x.hi - x.lo
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// Whether `x` lies in `y`.
fn within<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo >= b.lo && a.hi <= b.hi)
}

/// `k` met with `y`, or `None` where they do not meet: a box proved over a box wider than
/// `y` answers only for the part in `y` ([`Search::foot_at`]).
fn held_in(k: [Ivl; 2], y: [Ivl; 2]) -> Option<[Ivl; 2]> {
    let [ku, kv] = k;
    let [yu, yv] = y;
    Some([meet_opt(ku, yu)?, meet_opt(kv, yv)?])
}

/// Whether `x` and `y` meet.
fn meets<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi)
}

/// The overlap of two intervals that meet (`a` where they do not).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// `x` grown by an eighth of each side and a little more, so a root on a face is inside.
fn grow<const N: usize>(x: &[Ivl; N]) -> [Ivl; N] {
    x.map(|i| {
        let pad = 0.125 * width(i) + 1e-15 * (1.0 + i.lo.abs().max(i.hi.abs()));
        (Ivl::from(i.lo) - Ivl::from(pad)).hull(Ivl::from(i.hi) + Ivl::from(pad))
    })
}

fn mids<const N: usize>(columns: &[[Ivl; N]; N]) -> [[f64; N]; N] {
    columns.map(|c| c.map(Ivl::mid))
}

/// The Jacobian by rows from its columns.
fn rows<const N: usize>(columns: &[[Ivl; N]; N]) -> [[Ivl; N]; N] {
    core::array::from_fn(|r| {
        core::array::from_fn(|c| {
            columns
                .get(c)
                .and_then(|col| col.get(r))
                .copied()
                .unwrap_or_else(Ivl::whole)
        })
    })
}

/// What Krawczyk's operator says of a box.
enum Test<const N: usize> {
    /// No root in it.
    None,
    /// Exactly one root in the box, held by the operator's image (met with the box).
    Unique([Ivl; N]),
    /// Neither.
    Open,
}

/// Krawczyk's operator over `x` about `mid`, with the inverse `c` (rows) of the Jacobian
/// there, the system `f` at `mid` and its Jacobian `columns` over `x`.
fn k_test<const N: usize>(
    mid: &[f64; N],
    c: &[[f64; N]; N],
    f: &[Ivl; N],
    columns: &[[Ivl; N]; N],
    x: &[Ivl; N],
) -> Test<N> {
    let (cm, _) = contraction(c, &rows(columns));
    let k = k_operator(mid, c, f, &cm, x);
    if k.iter().zip(x).any(|(a, b)| a.hi < b.lo || a.lo > b.hi) {
        return Test::None;
    }
    if !k.iter().zip(x).all(|(a, b)| a.lo > b.lo && a.hi < b.hi) {
        return Test::Open;
    }
    let mut out = k;
    for (o, b) in out.iter_mut().zip(x) {
        *o = meet(*o, *b);
    }
    Test::Unique(out)
}

/// The end of `side` that the root box side `x` holds, its lower end first: a root proved in a
/// box that holds an end of the curve or a side of the extent is taken there.
fn on_end(x: Ivl, side: Ivl) -> Option<f64> {
    [side.lo, side.hi]
        .into_iter()
        .find(|&e| x.lo <= e && e <= x.hi)
}

/// Each side's width times `reach`: the cut that weighs a side's parameter width with its
/// image, kept on a surface with a pole ([`Search::search_range`]).
fn widths_times(x: &[Ivl; 3], reach: [f64; 3]) -> [f64; 3] {
    let [u, v, t] = *x;
    let [ru, rv, rt] = reach;
    [width(u) * ru, width(v) * rv, width(t) * rt]
}

/// The image a search box may have along a parameter for its feet to be proved
/// ([`Search::split_reach`]): `T / 8`, `T = least / bend` the image over which the partial
/// turns by its own length, `least` its least squared length and `bend` the most length of
/// its second partial. Zero where that is not a number.
fn feet_target(least: f64, bend: f64) -> f64 {
    let t = least / bend / 8.0;
    if t.is_nan() { 0.0 } else { t }
}

/// The largest length a 3-vector enclosure holds.
fn length(a: V3) -> f64 {
    a.iter().map(|c| c.mag() * c.mag()).sum::<f64>().sqrt()
}

/// The least squared length a 3-vector enclosure holds.
fn least_sq(a: V3) -> f64 {
    a.iter().map(|c| c.mig() * c.mig()).sum()
}

/// The two halves of `x` across the side whose image is widest: `reach`, each side's width
/// times the largest magnitude in its column, or the side's width where that is not a
/// positive number. `None` when that side cannot be split in `f64`.
fn halve<const N: usize>(x: &[Ivl; N], reach: &[f64; N]) -> Option<[[Ivl; N]; 2]> {
    let mut best: Option<(usize, f64)> = None;
    for (i, (side, &s)) in x.iter().zip(reach).enumerate() {
        let w = width(*side);
        let r = if s.is_finite() && s > 0.0 { s } else { w };
        if best.is_none_or(|(_, b)| r > b) {
            best = Some((i, r));
        }
    }
    let (best, _) = best?;
    let side = x.get(best)?;
    let [lo, hi] = halves(*side)?;
    let (mut a, mut b) = (*x, *x);
    *a.get_mut(best)? = lo;
    *b.get_mut(best)? = hi;
    Some([a, b])
}

/// An interval's two halves, `None` when it holds no double inside.
fn halves(x: Ivl) -> Option<[Ivl; 2]> {
    let m = 0.5 * (x.lo + x.hi);
    (m > x.lo && m < x.hi).then(|| [Ivl::new(x.lo, m), Ivl::new(m, x.hi)])
}

// ---------------------------------------------------------------- the curve's range

/// The curve's parameter range to search: `ce`, one turn of a closed conic from
/// `ce.min()`, a line's `t` through `bbox`, and an open conic's `t` past which it is
/// farther from `bbox`'s middle than its corners are. `None` where nothing is left.
fn range(c: &Curve, ce: &Extent1d, bbox: &Extent3d) -> Option<(Ivl, bool)> {
    let full = Ivl::new(ce.min(), ce.max());
    let mid = bbox.mid();
    let reach = 0.5 * bbox.size().length();
    let out = |a: f64, b: f64| {
        let r = meet_opt(full, Ivl::new(a, b))?;
        r.is_finite().then_some(r)
    };
    match c {
        Curve::Line(l) => {
            let [a, b] = slab(bbox, l.origin(), l.direction())?;
            out(a, b).map(|r| (r, false))
        }
        Curve::Circle(_) | Curve::Ellipse(_) if ce.length() >= TAU => {
            Some((Ivl::new(ce.min(), ce.min() + TAU), true))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => full.is_finite().then_some((full, false)),
        Curve::Parabola(p) => {
            // |P(s) - V| >= F s^2.
            let f = p.focal().mm();
            let d = (p.frame().origin() - mid).length() + reach;
            let s = (d / f).sqrt() * (1.0 + 1e-12) + 1e-12;
            out(-s, s).map(|r| (r, false))
        }
        Curve::Hyperbola(h) => {
            // |H(t) - C| >= a cosh t.
            let a = h.semi_x().mm();
            let d = (h.frame().origin() - mid).length() + reach;
            // acosh(x) <= ln(2x) for x >= 1: a range a little long is still a bound
            let s = fmath::ln(2.0 * (d / a).max(1.0)) * (1.0 + 1e-12) + 1e-12;
            out(-s, s).map(|r| (r, false))
        }
        Curve::Nurbs(n) => {
            let d = n.domain();
            out(d.min(), d.max()).map(|r| (r, false))
        }
        _ => None,
    }
}

fn meet_opt(a: Ivl, b: Ivl) -> Option<Ivl> {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    (lo <= hi).then(|| Ivl::new(lo, hi))
}

/// The `t` range over which `o + t d` lies in `b`, widened by a few ulps for the rounding.
fn slab(b: &Extent3d, o: Point3, d: Vec3) -> Option<[f64; 2]> {
    let (lo, hi) = (b.min(), b.max());
    let mut t = [f64::NEG_INFINITY, f64::INFINITY];
    for (o, d, lo, hi) in [
        (o.x, d.x, lo.x, hi.x),
        (o.y, d.y, lo.y, hi.y),
        (o.z, d.z, lo.z, hi.z),
    ] {
        clip_slab(&mut t, o, d, lo, hi)?;
    }
    Some(t)
}

/// `t` clipped to where `o + t d` is in `[lo, hi]`; `None` where it is nowhere.
fn clip_slab(t: &mut [f64; 2], o: f64, d: f64, lo: f64, hi: f64) -> Option<()> {
    let [t0, t1] = t;
    if d == 0.0 {
        return (lo <= o && o <= hi).then_some(());
    }
    let (a, b) = ((lo - o) / d, (hi - o) / d);
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    let pad =
        4.0 * f64::EPSILON * (a.abs().max(b.abs()) + (o.abs() + lo.abs().max(hi.abs())) / d.abs());
    *t0 = t0.max(a - pad);
    *t1 = t1.min(b + pad);
    (*t0 <= *t1).then_some(())
}

/// A NURBS curve's Bézier pieces met with `range`, each with its control hull's box
/// ([`Curve::enclose_over`]); empty for the other kinds.
fn nurbs_pieces(c: &Curve, range: Ivl) -> Vec<(Ivl, Option<Extent3d>)> {
    let Curve::Nurbs(n) = c else {
        return Vec::new();
    };
    let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut out = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let (lo, hi) = (a.max(range.lo), b.min(range.hi));
        if lo >= hi {
            continue;
        }
        let p = c.enclose_over(lo, hi);
        let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi);
        out.push((Ivl::new(lo, hi), bx));
    }
    if out.is_empty() && range.lo <= range.hi {
        // A range of one point: the piece it lies in.
        let p = c.point_over(range);
        let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi);
        out.push((range, bx));
    }
    out
}

// ---------------------------------------------------------------- the search

/// One patch to search: its hull's index, its rectangle clipped to the extent, and its
/// span indices.
#[derive(Debug, Clone, Copy)]
struct Job {
    hull: usize,
    /// Its place in [`Search::jobs`] (and [`Search::slack`]).
    index: usize,
    clip: [Ivl; 2],
    span: [usize; 2],
}

/// Merges each job whose clip, in one direction, is no wider than the rounding at the knot it
/// lies against into its neighbour across that knot (the job with the same clip in the other
/// direction that ends on that knot), so the search never sees the sliver; the neighbour's clip
/// grows to cover it. Its box stays its own patch's (the sliver's is the whole next patch's
/// hull): over the sliver the neighbour's patch moves only by rounding, well inside the `tol`
/// its box is grown by. Only a thin job looks for its neighbour, so the pass is linear in the
/// jobs where there is no sliver. u first, then v, so a corner sliver goes to its u neighbour and
/// then, with it, to the v neighbour.
///
/// Such a sliver is a patch the clip reaches only by rounding: a face's uv box made from its
/// trim curves passes a knot of the surface by the rounding of whatever made those curves
/// (booleans/1140: v to 0.25 + 1.2e-15, past the knot at 0.25 by 5.4 units in the last place
/// of 1). On it no box can be halved, and Krawczyk neither proves nor excludes a root near the
/// knot, so the search would halt `Undecided`. The cutoff is that rounding: a parameter made
/// by rounded arithmetic from values of the size of the knot `k` is off by some units in the
/// last place of `max(|k|, 1)`, bounded as a trim piece's range past the knots is,
/// [`KNOT_RANGE_SLACK`] (64 units) times `max(|k|, 1)`. Over that stretch the neighbour is its
/// own polynomial continued past the knot (as [`NurbsSurface::partials_over_piece`] encloses
/// it), off the surface by the parameter's rounding times the partials: the rounding of a
/// point on the knot line. The pin reads the face's domain by tolerance, with no pieces. A
/// sliver with no neighbour among the jobs (nothing else meets the clip) is kept.
///
/// That rounding is a point's, so it is measured in space as well (PF1575): a sliver is also
/// thin where its image across it, its width times the largest speed of the surface that way
/// (the first partial enclosed over the sliver, on its own piece and on the neighbour's piece
/// continued over it, [`image_thin`]), is within [`KNOT_RANGE_SLACK`] times the size of its
/// points. A parameter read back from a point by inversion is off by the point's rounding over
/// the speed, not by the knot's: the traced wall's cap (`traced_wall`, the round past its
/// strip) has v to 3 + 5.3e-14, past the knot at 3 by 120 units in the last place of 3 (over
/// the parameter cutoff, 4.3e-14), yet across it the wall moves 5.3e-14 mm among points of
/// size 10, 30 units in their last place. Both cutoffs are the same 64 units of rounding, of the
/// knot's size and of the points' size; neither reaches a tolerance.
///
/// perf: one first-partial enclosure of the piece for each patch the clip cuts short in the
/// direction merged (the patches along the face's uv box), and one of the neighbour's piece
/// for each such patch thin in space (PF1575).
fn merge_slivers(n: &NurbsSurface<3>, jobs: &mut Vec<Job>, boxes: &mut Vec<Extent3d>) {
    // a clip as [along the direction merged, across it], and back (the swap is its own inverse)
    let turn = |c: [Ivl; 2], v: bool| {
        let [x, y] = c;
        if v { [y, x] } else { [x, y] }
    };
    for v in [false, true] {
        let mut i = 0;
        while let Some(&s) = jobs.get(i) {
            let [along, across] = turn(s.clip, v);
            let (lo, hi) = (along.lo, along.hi);
            let thin = |k: f64| hi - lo <= KNOT_RANGE_SLACK * k.abs().max(1.0);
            // in space, only for a patch the clip cuts short that way (a whole span is no
            // rounding's sliver): on its own piece now, on the neighbour's below
            let knots = n
                .knot_vector(if v { ParamAxis::V } else { ParamAxis::U })
                .knots();
            let [su, sv] = s.span;
            let i_span = if v { sv } else { su };
            let cut = knots
                .get(i_span)
                .zip(knots.get(i_span + 1))
                .is_some_and(|(&a, &b)| hi - lo < b - a);
            let spaced = cut && image_thin(n, s.span, s.clip, v);
            // most jobs are no sliver: only a thin one looks for its neighbour
            let next = (thin(lo) || thin(hi) || spaced)
                .then(|| {
                    jobs.iter().enumerate().position(|(m, j)| {
                        let [ja, jc] = turn(j.clip, v);
                        let at = |k: f64| thin(k) || (spaced && image_thin(n, j.span, s.clip, v));
                        m != i
                            && jc.lo == across.lo
                            && jc.hi == across.hi
                            && ((ja.hi == lo && at(lo)) || (ja.lo == hi && at(hi)))
                    })
                })
                .flatten();
            let Some(m) = next else {
                i += 1;
                continue;
            };
            if let Some(j) = jobs.get_mut(m) {
                let [ja, jc] = turn(j.clip, v);
                j.clip = turn([ja.hull(along), jc], v);
            }
            jobs.remove(i);
            boxes.remove(i);
        }
    }
}

/// Whether `clip` is thin in space across direction `v` (u where false) on the piece of `n`
/// on `span` (continued past its knots where `clip` reaches out): the clip's width that way
/// times the largest speed of the piece that way over `clip` (its first partial, enclosed) is
/// within [`KNOT_RANGE_SLACK`] times the size of its points there (at least 1). False where the
/// enclosure is not had or not finite.
fn image_thin(n: &NurbsSurface<3>, span: [usize; 2], clip: [Ivl; 2], v: bool) -> bool {
    let Ok(jet) = n.partials_over_piece::<1>(span, clip, About::Middle) else {
        return false;
    };
    let Some(d) = (if v { jet.get(0, 1) } else { jet.get(1, 0) }) else {
        return false;
    };
    let sup = |x: Ivl| x.lo.abs().max(x.hi.abs());
    let speed = (d.iter().map(|&x| sup(x) * sup(x)).sum::<f64>()).sqrt();
    let size = jet.point().iter().map(|&x| sup(x)).fold(1.0, f64::max);
    let width = if v { clip[1] } else { clip[0] };
    let across = (width.hi - width.lo) * speed;
    across.is_finite() && across <= KNOT_RANGE_SLACK * size
}

/// The item of a tree node: the first patch below it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Item {
    job: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct NoObject;

impl SolutionObject for NoObject {
    fn parameter_count(&self) -> Option<usize> {
        Some(3)
    }
    fn parameter_interval(&self, _axis: usize) -> Option<Extent1d> {
        None
    }
    fn tolerance(&self) -> f64 {
        0.0
    }
}

/// What a search box's feet are ([`Search::feet_in`]).
#[derive(Debug, Clone, Copy)]
enum Found {
    /// Proved over the first box, in the second.
    Feet([Ivl; 2], [Ivl; 2]),
    /// None in the box.
    Empty,
}

/// A crossing found: its `t` and `uv`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Root {
    t: f64,
    uv: Point2,
}

/// A foot piece the patch search found, left for [`Search::feet`] until every patch is
/// searched (BO-tilt, 81 §34): `roots` and `stretches` are how many of each the search had
/// when it found the piece, so its findings go back in that order.
#[derive(Debug, Clone, Copy)]
struct Pending {
    job: Job,
    y: [Ivl; 2],
    t: Ivl,
    roots: usize,
    stretches: usize,
}

/// The most halvings [`Search::leaves_from_end`] cuts a stretch by.
const LEAVE_HALVINGS: u32 = 8;

/// A stretch of `t` over which the curve is within `tol` of the surface (or may be).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    lo: f64,
    hi: f64,
    /// `delta'` may vanish on it: a possible turning point.
    turning: bool,
    /// The least `|delta|` at its middle, for the tangent's place.
    near: f64,
    /// A `t` and a `uv` near the foot there.
    at: f64,
    uv: Point2,
    /// Where its feet reach against the surface's extent.
    feet: Feet,
    /// Its feet reach a crease of the surface inside the extent: a knot line where the
    /// surface is only C0 by its knots ([`Search::at_crease`]).
    crease: bool,
    /// For a stretch whose feet are not proved inside the extent: its job's place in
    /// [`Search::jobs`] and a box holding the one foot of every `t` in it, for
    /// [`Search::leaves_from_end`].
    foot: Option<(usize, [Ivl; 2])>,
}

/// Where a stretch's feet reach against the surface's extent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Feet {
    /// Within the extent.
    Inside,
    /// Past the extent only within the coincidence of a side, read in the uv
    /// ([`Search::on_clip`]): they lie on the side line, so the curve has not left the extent
    /// there. A run of such stretches that reaches nothing else at either end is a touch
    /// along the edge line, not an overlap (row PF2048, [`Search::answer`]).
    OnSide,
    /// Past the extent.
    Past,
}

impl Stretch {
    /// Its feet reach past the surface's extent (on a side line or beyond).
    fn edge(&self) -> bool {
        self.feet != Feet::Inside
    }
}

/// The surface and patch enclosed over a box, for Krawczyk on `F = S - C`.
struct Enclosed {
    f: V3,
    columns: [V3; 3],
    /// `(S_u x S_v) . C'`.
    g: Ivl,
    /// `|S_u x S_v|`.
    normal: Ivl,
    /// The side's width times the largest magnitude of its column.
    reach: [f64; 3],
}

struct Search<'a> {
    c: &'a Curve,
    ce: Extent1d,
    n: &'a NurbsSurface<3>,
    hulls: &'a Hulls,
    clip: [Ivl; 2],
    tol: f64,
    /// The image size a box, and the curve length a piece, is cut to before it is undecided
    /// or a possible turning point: [`FLOOR_TOLS`] tolerances, or finer ([`intersect_fine`]).
    floor: f64,
    stop: &'a Stop,
    /// The units one step charges: the control points of one piece of the surface.
    step_cost: u64,
    range: Ivl,
    closed: bool,
    jobs: Vec<Job>,
    tree: SplitTree<Item>,
    /// A conic's interval box over the range, a NURBS curve's union of its pieces' (a
    /// line's slab is exact).
    curve_box: Option<Extent3d>,
    /// A NURBS curve's Bézier pieces in the range: each one's `t` and its control hull's
    /// box (`None` where the hull is not finite: it may meet anything). Empty for the
    /// other kinds.
    pieces: Vec<(Ivl, Option<Extent3d>)>,
    /// The sides of the surface that are exactly one point, each with its fixed parameter and
    /// the point.
    poles: Vec<(ParamAxis, f64, Point3)>,
    /// For `u` then `v`, the domain's width where the surface closes on itself across that
    /// direction ([`seam_periods`]): a foot at one end of the domain is the same point at the
    /// other.
    seams: [Option<f64>; 2],
    roots: Vec<Root>,
    stretches: Vec<Stretch>,
    pending: Vec<Pending>,
    /// The pieces of `t` dropped because their feet lie wholly past a side of the extent,
    /// beyond its coincidence ([`Search::feet`]): a run whose end touches one leaves the
    /// extent there (row PF2048).
    exits: Vec<Ivl>,
    /// The pieces of `t` over which the sign of `delta` is proved, `|delta| > tol` (a far
    /// piece in [`Search::feet`], or the part of a monotone piece past its stretch), with
    /// whether it is positive: a run on a side line tells a touch from a crossing by the
    /// signs past its two ends (row PF2048, [`Search::sign_past`]).
    signs: Vec<(Ivl, bool)>,
    /// The pieces of `t` whose feet lie past a side of the extent, dropped where `|delta|`
    /// plus the feet's reach past the side is past `tol` but the curve's distance from the
    /// face is not proved past `tol` ([`Search::far_past`]): a none there is not proved. One
    /// that no run reaches makes the answer undecided ([`Search::answer`]); one a run reaches
    /// is where the run's end lies (row PF2739).
    unsure: Vec<Ivl>,
    /// The pieces kept so far whose feet left their patch ([`ALONG_PIECES`]).
    along: u32,
    /// The coincidence in the uv over each job's clip, `[u, v]` ([`Search::band`]): a foot
    /// within it of a side of the extent is on that side ([`Search::on_clip`]). Taken when
    /// first asked.
    slack: Vec<OnceLock<[f64; 2]>>,
}

impl<'a> Search<'a> {
    fn new(
        c: &'a Curve,
        ce: &Extent1d,
        n: &'a NurbsSurface<3>,
        hulls: &'a Hulls,
        clip: Extent2d,
        tol: f64,
        stop: &'a Stop,
    ) -> Option<Self> {
        let clip_ivl = [
            Ivl::new(clip.x_min(), clip.x_max()),
            Ivl::new(clip.y_min(), clip.y_max()),
        ];
        let mut jobs = Vec::new();
        let mut boxes = Vec::new();
        let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
        for k in 0.. {
            let Some(hull) = hulls.get(k) else { break };
            let uv = hull.uv();
            let Some(part) = uv.intersect(clip) else {
                continue;
            };
            let m = uv.mid();
            let (Ok(su), Ok(sv)) = (ku.span(m.x, Approach::Above), kv.span(m.y, Approach::Above))
            else {
                continue;
            };
            let Some(b) = hull.bbox().and_then(|b| b.expanded(tol)) else {
                continue;
            };
            jobs.push(Job {
                hull: k,
                index: 0,
                clip: [
                    Ivl::new(part.x_min(), part.x_max()),
                    Ivl::new(part.y_min(), part.y_max()),
                ],
                span: [su, sv],
            });
            boxes.push(b);
        }
        merge_slivers(n, &mut jobs, &mut boxes);
        for (i, j) in jobs.iter_mut().enumerate() {
            j.index = i;
        }
        let slack = jobs.iter().map(|_| OnceLock::new()).collect();
        let all = boxes.iter().copied().reduce(Extent3d::union)?;
        let (range, closed) = range(c, ce, &all)?;
        let pieces = nurbs_pieces(c, range);
        let curve_box = match c {
            Curve::Line(_) => None,
            Curve::Nurbs(_) => pieces
                .iter()
                .map(|(_, b)| *b)
                .try_fold(None, |acc: Option<Extent3d>, b| {
                    b.map(|b| Some(acc.map_or(b, |a| a.union(b))))
                })
                .flatten(),
            _ => {
                let p = c.point_over(range);
                Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
            }
        };
        let tree = tree(&boxes)?;
        Some(Self {
            c,
            ce: *ce,
            n,
            hulls,
            clip: clip_ivl,
            tol,
            slack,
            floor: FLOOR_TOLS * tol,
            stop,
            step_cost: [ParamAxis::U, ParamAxis::V]
                .map(|a| n.degree(a) as u64 + 1)
                .iter()
                .product(),
            range,
            closed,
            jobs,
            tree,
            curve_box,
            pieces,
            poles: poles(n),
            seams: seam_periods(n),
            roots: Vec::new(),
            stretches: Vec::new(),
            pending: Vec::new(),
            exits: Vec::new(),
            signs: Vec::new(),
            unsure: Vec::new(),
            along: 0,
        })
    }

    /// Charges one step: the units of [`Self::step_cost`].
    fn tick(&self, budget: &mut Budget) -> Result<(), Halt> {
        budget.charge(self.step_cost).map_err(Halt::Exhausted)?;
        self.stop.check().map_err(|_| Halt::Stopped)
    }

    fn run(&mut self, budget: &mut Budget) -> Result<(), Halt> {
        let tree = core::mem::take(&mut self.tree);
        let options = SolveOptions::new(Operation::Intersect, 0.0);
        let stop = self.stop;
        let out = global_solve::solve(
            [&tree],
            Accumulator::<NoObject>::new(options),
            self,
            budget,
            stop,
        );
        self.tree = tree;
        match out {
            Ok(_) => self.all_feet(budget),
            Err(Unfinished { error, .. }) => Err(match error {
                SolveError::Eval(h) => h,
                SolveError::Failed {
                    failure: SolveFailure::BranchesExhausted { limit },
                    ..
                } => Halt::Exhausted(Exhausted { limit }),
                SolveError::Failed {
                    failure: SolveFailure::Cancelled,
                    ..
                } => Halt::Stopped,
                _ => Halt::Defect("the patch search failed"),
            }),
        }
    }

    /// Runs [`Self::feet`] on every piece the patch search left, once every patch is searched,
    /// so a box no proof decides halts the call before any piece is cut down (a curve lying
    /// along the surface within `tol` cuts to the floor along its whole length). The roots
    /// and stretches go back in the order an inline call would have left them.
    fn all_feet(&mut self, budget: &mut Budget) -> Result<(), Halt> {
        let pending = core::mem::take(&mut self.pending);
        if pending.is_empty() {
            return Ok(());
        }
        let roots = core::mem::take(&mut self.roots);
        let stretches = core::mem::take(&mut self.stretches);
        let (mut all_roots, mut all_stretches) = (Vec::new(), Vec::new());
        let (mut r, mut s) = (0, 0);
        for p in pending {
            all_roots.extend_from_slice(roots.get(r..p.roots).unwrap_or_default());
            all_stretches.extend_from_slice(stretches.get(s..p.stretches).unwrap_or_default());
            (r, s) = (p.roots, p.stretches);
            self.feet(&p.job, p.y, p.t, budget)?;
            all_roots.append(&mut self.roots);
            all_stretches.append(&mut self.stretches);
        }
        all_roots.extend_from_slice(roots.get(r..).unwrap_or_default());
        all_stretches.extend_from_slice(stretches.get(s..).unwrap_or_default());
        self.roots = all_roots;
        self.stretches = all_stretches;
        Ok(())
    }

    /// Whether the curve may come within `tol` of `b` (grown by `tol` already).
    fn may_meet(&self, b: &Extent3d) -> bool {
        match (self.c, &self.curve_box) {
            (Curve::Line(l), _) => slab(b, l.origin(), l.direction())
                .and_then(|[a, z]| meet_opt(self.range, Ivl::new(a, z)))
                .is_some(),
            (Curve::Nurbs(_), cb) => {
                cb.is_none_or(|cb| cb.intersect(*b).is_some())
                    && self
                        .pieces
                        .iter()
                        .any(|(_, pb)| pb.is_none_or(|pb| pb.intersect(*b).is_some()))
            }
            (_, Some(cb)) => cb.intersect(*b).is_some(),
            _ => true,
        }
    }

    /// The `t` ranges to search on a patch: a line's slab through the patch's box and its
    /// hull's slab along its axis, a conic's whole range, a NURBS curve's pieces whose
    /// boxes meet the patch's (each piece apart, so no box in `t` holds a knot inside it).
    fn job_ranges(&self, job: &Job) -> Vec<Ivl> {
        if let Curve::Nurbs(_) = self.c {
            let Some(b) = self
                .hulls
                .get(job.hull)
                .and_then(super::hull::Hull::bbox)
                .and_then(|b| b.expanded(self.tol))
            else {
                return Vec::new();
            };
            return self
                .pieces
                .iter()
                .filter(|(_, pb)| pb.is_none_or(|pb| pb.intersect(b).is_some()))
                .map(|(t, _)| *t)
                .collect();
        }
        self.job_range(job).into_iter().collect()
    }

    /// [`Search::job_ranges`] for a line or a conic: at most one range.
    fn job_range(&self, job: &Job) -> Option<Ivl> {
        let hull = self.hulls.get(job.hull)?;
        let Curve::Line(l) = self.c else {
            return Some(self.range);
        };
        let b = hull.bbox()?.expanded(self.tol)?;
        let [a, z] = slab(&b, l.origin(), l.direction())?;
        let mut t = [a, z];
        if let Some(axis) = hull.axis() {
            let r = hull.range_along(axis);
            let (o, d) = (l.origin().to_vec().dot(axis), l.direction().dot(axis));
            let pad = self.tol + 4.0 * f64::EPSILON * (r.lo.abs().max(r.hi.abs()) + o.abs());
            clip_slab(&mut t, o, d, r.lo - pad, r.hi + pad)?;
        }
        let [a, z] = t;
        meet_opt(self.range, Ivl::new(a, z))
    }

    fn origin(&self, t: f64) -> [f64; 3] {
        let p = self.c.point(t);
        if p.x.is_finite() && p.y.is_finite() && p.z.is_finite() {
            [p.x, p.y, p.z]
        } else {
            [0.0; 3]
        }
    }

    /// `S - o` and its partials to order `N` over `uv`: on the patch's piece inside its clip,
    /// and past a side of the clip on the surface's own pieces there (the hull of each over
    /// its part), so a foot box reaching into the next patch is proved on that patch, not on
    /// this one's polynomial continued past their knot; past a crease the piece before it
    /// continues ([`Self::parts`]).
    fn surface<const N: usize>(
        &self,
        job: &Job,
        uv: [Ivl; 2],
        o: [f64; 3],
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let [u, v] = uv;
        let [cu, cv] = job.clip;
        let [su, sv] = job.span;
        if within(&[u, v], &[cu, cv]) {
            return self
                .n
                .partials_over_piece::<N>(job.span, uv, About::Point(o))
                .ok();
        }
        let pu = self.parts(ParamAxis::U, u, cu, su)?;
        let pv = self.parts(ParamAxis::V, v, cv, sv)?;
        let mut out: Option<SurfaceJet<[Ivl; 3], N>> = None;
        for &(iu, xu) in &pu {
            for &(iv, xv) in &pv {
                let j = self
                    .n
                    .partials_over_piece::<N>([iu, iv], [xu, xv], About::Point(o))
                    .ok()?;
                out = Some(match out {
                    None => j,
                    Some(h) => SurfaceJet::from_fn(|i, k| match (h.get(i, k), j.get(i, k)) {
                        (Some(a), Some(b)) => {
                            let [a0, a1, a2] = a;
                            let [b0, b1, b2] = b;
                            [a0.hull(b0), a1.hull(b1), a2.hull(b2)]
                        }
                        _ => h.point(),
                    }),
                });
            }
        }
        out
    }

    /// `x` cut into the pieces of the surface along `axis`, each with its span, in order: the
    /// part inside `clip` on the patch's span `own`, the parts past it on the spans they lie
    /// in, walking out from the clip while the surface is C1 across each knot passed
    /// (multiplicity below `p`). Past a crease the piece before it continues to `x`'s end, as
    /// the search reads a crease as it reads the extent's side ([`Self::at_crease`]); past
    /// the domain the end span continues. `None` where a span is not found.
    fn parts(&self, axis: ParamAxis, x: Ivl, clip: Ivl, own: usize) -> Option<Vec<(usize, Ivl)>> {
        let kv = self.n.knot_vector(axis);
        let knots = kv.knots();
        let p = self.n.degree(axis);
        let smooth = |k: f64| knots.iter().filter(|&&q| q == k).count() < p;
        // `[lo, hi]` walking out from the clip (`up`: from `lo`), its parts in that order
        let side = |lo: f64, hi: f64, up: bool| -> Option<Vec<(usize, Ivl)>> {
            let a = kv.span(lo, Approach::Above).ok()?;
            let b = kv.span(hi, Approach::Below).ok()?.max(a);
            let mut spans: Vec<usize> = (a..=b)
                .filter(|&i| matches!((knots.get(i), knots.get(i + 1)), (Some(k0), Some(k1)) if k0 < k1))
                .collect();
            if !up {
                spans.reverse();
            }
            let mut out: Vec<(usize, Ivl)> = Vec::new();
            let mut cur = own;
            for i in spans {
                let (k0, k1) = (*knots.get(i)?, *knots.get(i + 1)?);
                let part = Ivl::new(if i == a { lo } else { k0 }, if i == b { hi } else { k1 });
                if i != cur {
                    if !smooth(if up { k0 } else { k1 }) {
                        let rest = if up {
                            Ivl::new(part.lo, hi)
                        } else {
                            Ivl::new(lo, part.hi)
                        };
                        out.push((cur, rest));
                        break;
                    }
                    cur = i;
                }
                out.push((i, part));
            }
            Some(out)
        };
        let mut out: Vec<(usize, Ivl)> = Vec::new();
        if x.lo < clip.lo {
            let mut below = side(x.lo, x.hi.min(clip.lo), false)?;
            below.reverse();
            out.extend(below);
        }
        let (lo, hi) = (x.lo.max(clip.lo), x.hi.min(clip.hi));
        if lo <= hi {
            out.push((own, Ivl::new(lo, hi)));
        }
        if x.hi > clip.hi {
            out.extend(side(x.lo.max(clip.hi), x.hi, true)?);
        }
        let mut joined: Vec<(usize, Ivl)> = Vec::new();
        for (i, part) in out {
            match joined.last_mut() {
                Some(last) if last.0 == i => last.1 = last.1.hull(part),
                _ => joined.push((i, part)),
            }
        }
        Some(joined)
    }

    /// `C - o` and `C'` over `t` (a NURBS curve's met with its control hulls over `t`,
    /// [`Curve::enclose_derivs_over`]; the other kinds' as [`Curve::jet_over`] gives them).
    fn curve(&self, t: Ivl, o: [f64; 3]) -> (V3, V3) {
        let j = self.c.enclose_derivs_over::<1>(t);
        let [o0, o1, o2] = o;
        let p = j.point;
        let c = [
            p.x - Ivl::from(o0),
            p.y - Ivl::from(o1),
            p.z - Ivl::from(o2),
        ];
        let [d] = j.d;
        (c, v3(d))
    }

    // ------------------------------------------------------------ F = S - C

    fn system(&self, job: &Job, x: &[Ivl; 3]) -> Option<Enclosed> {
        let [u, v, t] = *x;
        let o = self.origin(t.mid());
        let j = self.surface::<1>(job, [u, v], o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (c, dc) = self.curve(t, o);
        let f = sub(s, c);
        let nn = cross(su, sv);
        let g = dot(nn, dc);
        let normal = dot(nn, nn).sqrt();
        let minus = dc.map(|x| Ivl::from(0.0) - x);
        let reach = [width(u) * mag(su), width(v) * mag(sv), width(t) * mag(dc)];
        (finite(&f) && finite(&su) && finite(&sv) && finite(&dc)).then_some(Enclosed {
            f,
            columns: [su, sv, minus],
            g,
            normal,
            reach,
        })
    }

    /// Whether the curve is proved farther than `tol` from the patch over `x`, `e` the system
    /// there: `F . m` by its mean-value form, `m` the patch's normal at the middle, is past
    /// `tol |m|`. The patch moves across `m` only to second order, so a curve that runs beside
    /// a bent patch is clear in boxes far wider than `F` shows along the axes.
    /// The middle is evaluated only where `F`'s enclosure, already in `e`, says it can be.
    fn clear_of(&self, job: &Job, x: &[Ivl; 3], e: &Enclosed) -> bool {
        let mid = x.map(Ivl::mid);
        let [su, sv, _] = e.columns;
        let m = cross(su.map(|c| c.mid().into()), sv.map(|c| c.mid().into()))
            .map(|c| Ivl::from(c.mid()));
        let moves = e
            .columns
            .iter()
            .zip(x.iter().zip(mid))
            .fold(Ivl::from(0.0), |sum, (&c, (&x, mid))| {
                sum + dot(c, m) * (x - Ivl::from(mid))
            });
        let far = (Ivl::from(self.tol) * dot(m, m).sqrt()).hi;
        // The enclosure's middle is `F` at the box's only to second order, hence the half.
        if dot(e.f.map(|f| f.mid().into()), m).mag() <= 0.5 * moves.mag() + far {
            return false;
        }
        self.system(job, &mid.map(Ivl::from))
            .is_some_and(|at| (dot(at.f, m) + moves).mig() > far)
    }

    /// Krawczyk's test on `F` over `x`, refined to a tight box where it proves a root.
    fn test_f(&self, job: &Job, x: &[Ivl; 3]) -> Test<3> {
        let m = x.map(Ivl::mid);
        let (Some(at), Some(over)) = (self.system(job, &m.map(Ivl::from)), self.system(job, x))
        else {
            return Test::Open;
        };
        let Some(c) = mids(&at.columns).inverse_of_columns() else {
            return Test::Open;
        };
        match k_test(&m, &c, &at.f, &over.columns, x) {
            Test::Unique(coarse) => Test::Unique(self.tighten(job, m, x).unwrap_or(coarse)),
            other => other,
        }
    }

    /// Newton's root of `F` from `start` and a tight Krawczyk box about it, where that box
    /// lies in `x`. Newton runs until `F` no longer falls ([`Settle::Residual`]): from a
    /// box's middle its second step is often the longer, as on a ray through the seam of
    /// two bands of a lofted tube (booleans case 1140, top view), and stopping where the
    /// step first grows left `F` at `1e-3` and the box about it wide (row PF2709).
    fn tighten(&self, job: &Job, start: [f64; 3], x: &[Ivl; 3]) -> Option<[Ivl; 3]> {
        let point = |p: [f64; 3]| -> Result<Linearised<3>, Infallible> {
            Ok(self
                .system(job, &p.map(Ivl::from))
                .map(|e| (e.f.map(Ivl::mid), mids(&e.columns))))
        };
        let r = newton_until(start, Settle::Residual, point)
            .ok()
            .flatten()?;
        let cr = self
            .system(job, &r.map(Ivl::from))
            .and_then(|e| mids(&e.columns).inverse_of_columns())?;
        let value =
            |y: [Ivl; 3]| -> Result<_, Infallible> { Ok(self.system(job, &y).map(|e| e.f)) };
        let jacobian =
            |y: [Ivl; 3]| -> Result<_, Infallible> { Ok(self.system(job, &y).map(|e| e.columns)) };
        let t = krawczyk_region(r, cr, value, jacobian).ok().flatten()?;
        within(&t.root, x).then_some(t.root)
    }

    // ------------------------------------------------------------ the foot

    /// `G = ((S - C) . S_u, (S - C) . S_v)` over `y` for `t` in `ts`, and its columns.
    fn foot_system(
        &self,
        job: &Job,
        y: [Ivl; 2],
        ts: Ivl,
        o: [f64; 3],
    ) -> Option<([Ivl; 2], [[Ivl; 2]; 2])> {
        let j = self.surface::<2>(job, y, o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let (c, _) = self.curve(ts, o);
        let r = sub(s, c);
        let g = [dot(r, su), dot(r, sv)];
        let uv = dot(su, sv) + dot(r, suv);
        let cols = [
            [dot(su, su) + dot(r, suu), uv],
            [uv, dot(sv, sv) + dot(r, svv)],
        ];
        (finite(&g) && cols.iter().all(finite)).then_some((g, cols))
    }

    /// `G` at the point `m` for every `t` in `ts`, and its columns at `ts`'s middle `tm`
    /// (row `PT45d`): `G`'s direct enclosure met with its mean-value form in `t`,
    /// `G(m, tm) - (C'(ts) . S_u, C'(ts) . S_v) (ts - tm)`. The direct form holds `C` over
    /// `ts` in a box along the axes, so a curve moving along `S_v` widens the `S_u` row as
    /// much as the `S_v` row; a grazing curve's foot proof then fails on that width alone
    /// (fillets case 14755: the `S_u` row 6.6e-6 wide where the feet move 5e-7).
    fn foot_middle(
        &self,
        job: &Job,
        m: [f64; 2],
        ts: Ivl,
        o: [f64; 3],
    ) -> Option<([Ivl; 2], [[Ivl; 2]; 2])> {
        let j = self.surface::<2>(job, m.map(Ivl::from), o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let tm = ts.mid();
        let (c, dc) = self.curve(ts, o);
        let (cm, _) = self.curve(Ivl::from(tm), o);
        let (r, rm) = (sub(s, c), sub(s, cm));
        let dt = ts - Ivl::from(tm);
        let g = [
            meet(dot(r, su), dot(rm, su) - dot(dc, su) * dt),
            meet(dot(r, sv), dot(rm, sv) - dot(dc, sv) * dt),
        ];
        let uv = dot(su, sv) + dot(rm, suv);
        let cols = [
            [dot(su, su) + dot(rm, suu), uv],
            [uv, dot(sv, sv) + dot(rm, svv)],
        ];
        (finite(&g) && cols.iter().all(finite)).then_some((g, cols))
    }

    /// The box holding the one foot in `y` of every `t` in `ts`, proved by Krawczyk (module
    /// docs); `None` where the test does not prove it.
    fn foot_over(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let [ku, kv] = self.foot_image(job, y, ts)?;
        let [yu, yv] = y;
        let inside = |k: Ivl, y: Ivl| k.lo > y.lo && k.hi < y.hi;
        (inside(ku, yu) && inside(kv, yv)).then(|| [meet(ku, yu), meet(kv, yv)])
    }

    /// Krawczyk's image of `y` for the feet of `ts`.
    fn foot_image(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let o = self.origin(ts.mid());
        let m = y.map(Ivl::mid);
        let (gm, cm) = self.foot_middle(job, m, ts, o)?;
        let c = mids(&cm).inverse_of_columns()?;
        let (_, cols) = self.foot_system(job, y, ts, o)?;
        let (cx, _) = contraction(&c, &rows(&cols));
        Some(k_operator(&m, &c, &gm, &cx, &y))
    }

    /// What the feet of `ts` in `y` (a box holding the search box's `U x V`, `uv`) are:
    /// proved in a box ([`Self::foot_tight`]), or none where Krawczyk's image of `y` hulled
    /// with `uv`'s coincidence past the extent's sides ([`Self::on_clip`]) misses that box
    /// (the image holds every foot in it): no foot of `ts` lies in the box, nor on a side
    /// there. The hull is the box the proof needs, stated up front, not a second try: `y`
    /// alone, grown from a search box at the floor, can be narrower than the band past a side
    /// across a slow direction (`tol / |S_v|`, row PF2739), and could then prove nothing.
    /// `None` where neither is proved.
    fn feet_in(&self, job: &Job, y: [Ivl; 2], ts: Ivl, uv: [Ivl; 2]) -> Option<Found> {
        if let Some(k) = self.foot_tight(job, y, ts) {
            return Some(Found::Feet(y, k));
        }
        let [yu, yv] = y;
        let [bu, bv] = self.on_clip(job, uv);
        let y = [yu.hull(bu), yv.hull(bv)];
        let k = self.foot_image(job, y, ts)?;
        (finite(&k) && !meets(&k, &y)).then_some(Found::Empty)
    }

    /// [`Search::foot_over`], then tightened: the one foot in `y` lies in `k`, so a proof
    /// over `k` grown says where in it (the operator over a wide `y` keeps that width).
    fn foot_tight(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let mut k = self.foot_over(job, y, ts)?;
        for _ in 0..TIGHTEN_STEPS {
            let Some(next) = self.foot_over(job, grow(&k), ts) else {
                break;
            };
            let [a, b] = k;
            let [c, d] = next;
            let shrunk = width(c) < 0.5 * width(a) || width(d) < 0.5 * width(b);
            k = [meet(c, a), meet(d, b)];
            if !shrunk {
                break;
            }
        }
        Some(k)
    }

    /// The box holding the foot in `y` of every `t` in `ts`, where that foot is already
    /// proved to be the only one in `y` for a `t` range holding `ts` ([`Self::feet`]'s
    /// pieces): the box [`Self::foot_tight`] proves in Krawczyk's image of `y` met with `y`;
    /// `None` where it proves none, and the piece is cut as before. The image holds every
    /// root in `y` whether or not it lies inside `y`, so with the foot's uniqueness proved
    /// over the wider range the meet holds the foot where [`Self::foot_over`] leaves the test
    /// open. Without it a foot near `y`'s side leaves the image a hair past that side at
    /// every `t`, and cutting `t` cannot close the proof (PF1936: the image `1.3e-5` past `y`
    /// down to `t` at its rounding). Refinement, not a retry (rf2 ruling, 12-05): 1. the same
    /// certified Krawczyk test, with no looser terms; 2. one image, then one
    /// [`Self::foot_tight`]; 3. the box never leaves `y`.
    fn foot_known(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let image = self.foot_image(job, y, ts)?;
        if !meets(&image, &y) {
            return None;
        }
        let [iu, iv] = image;
        let [yu, yv] = y;
        let k = [meet(iu, yu), meet(iv, yv)];
        self.foot_tight(job, k, ts)
    }

    /// A tight box about the foot in `y` of the point at `t`, from `hint`.
    ///
    /// Three boxes, in a fixed order, each holding the foot the caller proved in `y`: the box
    /// about Newton's foot met with `y` (a `y` narrower than that box across a side the feet
    /// lie on, as a curve level with a wall's top edge has, keeps the box; row PF2009), then
    /// `y` itself tightened
    /// ([`Self::foot_tight`]), then the hull of the two. Where the curve's feet run along a
    /// parameter line, `y` is as narrow there as its rounding and no proof closes inside it,
    /// which the hull is for. Refinement, not a retry (rf2 ruling, 12-05):
    /// 1. every box gets the same certified Krawczyk test ([`Self::foot_over`]), with no
    ///    looser terms;
    /// 2. the boxes are stated up front and bounded: three, the tightening at most
    ///    `TIGHTEN_STEPS`;
    /// 3. the answer never leaves `y`: the hull's proved box is met with `y`, and one that
    ///    misses it is refused ([`held_in`]).
    fn foot_at(&self, job: &Job, y: [Ivl; 2], t: f64, hint: [f64; 2]) -> Option<[Ivl; 2]> {
        let ts = Ivl::from(t);
        let about = self.newton_foot(job, t, hint).map(|r| {
            r.map(|x| {
                let pad = 1e-9 * (1.0 + x.abs());
                Ivl::new(x - pad, x + pad)
            })
        });
        about
            .and_then(|b| held_in(b, y))
            .and_then(|b| self.foot_over(job, b, ts))
            .or_else(|| self.foot_tight(job, y, ts))
            .or_else(|| {
                let ([bu, bv], [yu, yv]) = (about?, y);
                let k = self.foot_over(job, [bu.hull(yu), bv.hull(yv)], ts)?;
                held_in(k, y)
            })
    }

    /// A tighter box than `k` holding the one foot in `k` of every `t` in `ts`, for a piece
    /// whose foot box reaches past the patch's clip (row PF2009): the hull of the proved feet
    /// of `ts`'s ends and middle ([`Self::foot_at`]), grown each way by half its own width and
    /// met with `k`, proved by [`Self::foot_tight`]. `None` where any step proves nothing.
    ///
    /// A box proved over a wide `y` keeps most of that width when the operator contracts
    /// slowly there (a curve along the patch's top edge whose foot box spans half the patch
    /// across it: the image shrinks by about a tenth a step and the tightening stops), so
    /// `delta` over the piece is as wide as the patch, the piece is never far nor near, and
    /// a stretch within `tol` along the edge is cut to the floor until [`ALONG_PIECES`]. The
    /// box only narrows where the foot lies: the same certified Krawczyk test, with no looser
    /// terms, over a box inside `k`, which holds the piece's one foot (rf2 ruling, 12-05:
    /// refinement, not a retry; one box, stated up front).
    fn foot_along(&self, job: &Job, k: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let hint = k.map(Ivl::mid);
        let [a, b, c] = [ts.lo, ts.mid(), ts.hi].map(|t| self.foot_at(job, k, t, hint));
        let feet = [a?, b?, c?];
        let side = |i: usize| -> Option<Ivl> {
            let (lo, hi) = feet
                .iter()
                .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                    f.get(i).map(|x| (lo.min(x.lo), hi.max(x.hi)))
                })?;
            let pad = 0.5 * (hi - lo);
            Some(Ivl::new(lo - pad, hi + pad))
        };
        let box_ = held_in([side(0)?, side(1)?], k)?;
        self.foot_tight(job, box_, ts)
    }

    /// Newton's foot of the curve's point at `t` on the patch's polynomial, from `hint`.
    fn newton_foot(&self, job: &Job, t: f64, hint: [f64; 2]) -> Option<[f64; 2]> {
        let o = self.origin(t);
        let ts = Ivl::from(t);
        let at = |uv: [f64; 2]| -> Result<Linearised<2>, Infallible> {
            Ok(self
                .foot_system(job, uv.map(Ivl::from), ts, o)
                .map(|(g, c)| (g.map(Ivl::mid), mids(&c))))
        };
        newton(hint, at).ok().flatten()
    }

    /// The box `Y` to prove the feet of `t` in for a box `U x V x T`: `U x V` grown by an
    /// eighth, then that box's hull with a box about Newton's foot of the curve's point at
    /// `T`'s middle as wide as `U x V` each way (the feet move with `t`, so a box about the
    /// middle's foot holds them where `U x V` itself is off-centre). Each holds `U x V`, so a
    /// proof over it accounts for every root in the box; [`Self::foot_path`] is tried after.
    fn foot_boxes(&self, job: &Job, x: &[Ivl; 3]) -> [Option<[Ivl; 2]>; 2] {
        let [u, v, t] = *x;
        let plain = grow(&[u, v]);
        let centred = self
            .newton_foot(job, t.mid(), [u.mid(), v.mid()])
            .map(|[fu, fv]| {
                let side = |f: f64, i: Ivl, g: Ivl| {
                    let w = width(i);
                    Ivl::new(f - w, f + w).hull(g)
                };
                let [pu, pv] = plain;
                [side(fu, u, pu), side(fv, v, pv)]
            })
            .filter(finite);
        [centred, Some(plain)]
    }

    /// The box `Y` about the path of the feet of `t` over `T`, for a box `U x V x T` whose
    /// [`Self::foot_boxes`] both fail and whose image is within [`FOOT_PATH_FLOORS`] floors
    /// (row `PT45c`): the hull of Newton's feet of `T`'s ends
    /// and middle, grown each way by half its own width and by `U x V`'s, then hulled with
    /// `U x V` grown by an eighth. A curve grazing the surface can move its foot farther over
    /// `T` than `U x V` is wide once the box's image is down to the floor (the arc of fillets
    /// case 14755 at a rail's end moves its feet about twice the box's width in `v`). It
    /// holds `U x V`, so a proof over it accounts for every root in the box.
    fn foot_path(&self, job: &Job, x: &[Ivl; 3]) -> Option<[Ivl; 2]> {
        let [u, v, t] = *x;
        let hint = [u.mid(), v.mid()];
        let [a, b, c] = [t.lo, t.mid(), t.hi].map(|at| self.newton_foot(job, at, hint));
        let (a, b, c) = (a?, b?, c?);
        let [pu, pv] = grow(&[u, v]);
        let side = |[fa, fb, fc]: [f64; 3], i: Ivl, g: Ivl| {
            let lo = fa.min(fb).min(fc);
            let hi = fa.max(fb).max(fc);
            let pad = 0.5 * (hi - lo) + width(i);
            Ivl::new(lo - pad, hi + pad).hull(g)
        };
        let [[au, av], [bu, bv], [cu, cv]] = [a, b, c];
        Some([side([au, bu, cu], u, pu), side([av, bv, cv], v, pv)]).filter(finite)
    }

    /// The unit normal's components over `k`, about `o`, with `S - o`.
    fn normal_over(&self, job: &Job, k: [Ivl; 2], o: [f64; 3]) -> Option<(V3, V3)> {
        let j = self.surface::<1>(job, k, o)?;
        let nn = cross(j.get(1, 0)?, j.get(0, 1)?);
        let len = dot(nn, nn).sqrt();
        excludes_zero(len).then(|| (j.point(), nn.map(|x| x / len)))
    }

    /// `delta = (C - S) . n` at `t` with its foot in `k`.
    fn delta_at(&self, job: &Job, k: [Ivl; 2], t: f64) -> Option<Ivl> {
        let o = self.origin(t);
        let (s, n) = self.normal_over(job, k, o)?;
        let (c, _) = self.curve(Ivl::from(t), o);
        Some(dot(sub(c, s), n))
    }

    /// `delta = (C - S) . n` over `ts` with the feet in `k`, directly.
    fn delta_over(&self, job: &Job, k: [Ivl; 2], ts: Ivl) -> Option<Ivl> {
        let o = self.origin(ts.mid());
        let (s, n) = self.normal_over(job, k, o)?;
        let (c, _) = self.curve(ts, o);
        Some(dot(sub(c, s), n))
    }

    /// `delta' = C' . n` over `ts` with the feet in `k`.
    fn slope_over(&self, job: &Job, k: [Ivl; 2], ts: Ivl) -> Option<Ivl> {
        let o = self.origin(ts.mid());
        let (_, n) = self.normal_over(job, k, o)?;
        let (_, dc) = self.curve(ts, o);
        Some(dot(dc, n))
    }

    // ------------------------------------------------------------ one patch

    fn search(&mut self, job: &Job, budget: &mut Budget) -> Result<(), Halt> {
        for t0 in self.job_ranges(job) {
            self.search_range(job, t0, budget)?;
        }
        Ok(())
    }

    /// The box search of a patch over one range `t0` of the curve.
    fn search_range(&mut self, job: &Job, t0: Ivl, budget: &mut Budget) -> Result<(), Halt> {
        let [cu, cv] = job.clip;
        let start = [cu, cv, t0];
        let floor = self.floor;
        // `|S_uu|` and `|S_vv|` over the patch, for the cut (`Self::split_reach`): once a range.
        let bend = self.bend(job, [cu, cv], t0);
        let mut proved: Vec<[Ivl; 3]> = Vec::new();
        let mut stack = vec![start];
        while let Some(x) = stack.pop() {
            self.tick(budget)?;
            if proved.iter().any(|r| within(&x, r)) {
                continue;
            }
            let [u, v, t] = x;
            let Some(e) = self.system(job, &x) else {
                // too wide for the piece's form: smaller boxes may succeed
                let reach = [width(u), width(v), width(t)];
                let halves = halve(&x, &reach).ok_or_else(|| Halt::Undecided(t.mid()))?;
                let [lo, hi] = halves;
                stack.push(hi);
                stack.push(lo);
                continue;
            };
            if e.f.iter().any(|f| f.lo > self.tol || f.hi < -self.tol) {
                continue;
            }
            // Down to the floor the curve lies within the tolerance of the patch over the
            // whole box: a contact at the tolerance, read by its feet whatever `g` reads. Each
            // side's image is weighed against the image its feet are proved at (PF2708,
            // `Self::split_reach`); a surface with a pole weighs the images themselves.
            let weighed = if self.poles.is_empty() {
                self.split_reach(&e, bend)
            } else {
                e.reach
            };
            let at_floor = weighed.iter().fold(0.0_f64, |m, &r| m.max(r)) <= floor;
            let crossing = excludes_zero(e.g);
            if crossing {
                let grown = grow(&x);
                match self.test_f(job, &grown) {
                    Test::None => continue,
                    Test::Unique(root) => {
                        self.take_root(job, &start, &root, &grown);
                        proved.push(grown);
                        if within(&x, &grown) {
                            continue;
                        }
                    }
                    Test::Open => {}
                }
            }
            if !crossing || at_floor {
                if self.clear_of(job, &x, &e) || self.at_pole(job, &x) {
                    continue;
                }
                // The feet of `T` proved over up to three boxes, in a fixed order: the two of
                // `foot_boxes`, then on small boxes the one about the feet's path. Refinement,
                // not a retry (rf2 ruling, 12-05): 1. each box gets the same certified
                // Krawczyk test (`foot_tight`), with no looser terms; 2. the boxes are stated
                // up front and bounded (two, the path box only below `FOOT_PATH_FLOORS`
                // floors); 3. the answer never leaves the patch's clip: feet are kept only
                // where `k` meets `U x V` here, and the pending analysis drops a foot box
                // that misses `job.clip` (`Search::feet`).
                let found = self
                    .foot_boxes(job, &x)
                    .into_iter()
                    .flatten()
                    .find_map(|y| self.feet_in(job, y, t, [u, v]))
                    .or_else(|| {
                        // only on small boxes: a wider box splits for less
                        if e.reach.iter().fold(0.0_f64, |m, &r| m.max(r)) > FOOT_PATH_FLOORS * floor
                        {
                            return None;
                        }
                        let y = self.foot_path(job, &x)?;
                        self.foot_tight(job, y, t).map(|k| Found::Feet(y, k))
                    });
                if let Some(Found::Empty) = found {
                    continue;
                }
                if let Some(Found::Feet(y, k)) = found {
                    // The feet of `T` lie in `k`: none in `U x V` where `k` misses it, so the
                    // box holds nothing, but the feet in `k` are another box's to analyse
                    // (row `PT45d`: marking `y` proved there skipped that box, and a curve
                    // grazing the surface within `tol` lost its touch). Feet within the
                    // coincidence past a side of the extent are on it (`on_clip`, PF2008).
                    if meets(&k, &[u, v]) || meets(&k, &self.on_clip(job, [u, v])) {
                        self.pending.push(Pending {
                            job: *job,
                            y,
                            t,
                            roots: self.roots.len(),
                            stretches: self.stretches.len(),
                        });
                        // Every root with `(u, v)` in `y` and `t` in `T` is a foot it
                        // analysed.
                        let [yu, yv] = y;
                        proved.push([yu, yv, t]);
                    }
                    continue;
                }
            }
            if at_floor {
                return Err(Halt::Undecided(t.mid()));
            }
            // Cut across the widest image, each side's measured against the image its feet
            // can be proved at (PF2708, `Self::split_reach`). On a surface with a pole the
            // image across the pole's turn shrinks to nothing while Krawczyk's test and the
            // polar proof need the box narrow there: such a surface keeps the width-weighted
            // image, chosen from the surface before the search, not on a failure.
            let reach = if self.poles.is_empty() {
                weighed
            } else {
                widths_times(&x, e.reach)
            };
            let [lo, hi] = halve(&x, &reach).ok_or_else(|| Halt::Undecided(t.mid()))?;
            stack.push(hi);
            stack.push(lo);
        }
        Ok(())
    }

    /// `|S_uu|` and `|S_vv|` over `y` (each the largest length its enclosure holds); `None`
    /// where the second partials are not enclosed there.
    fn bend(&self, job: &Job, y: [Ivl; 2], t: Ivl) -> Option<[f64; 2]> {
        let j = self.surface::<2>(job, y, self.origin(t.mid()))?;
        let k = [length(j.get(2, 0)?), length(j.get(0, 2)?)];
        k.iter().all(|k| k.is_finite()).then_some(k)
    }

    /// The image of each side of a box that the cut weighs (PF2708): its image, `e.reach`,
    /// scaled by `floor / target` for a side of the patch whose `target` ([`feet_target`]) is
    /// below the floor, so the cut takes each side down to the image its feet are proved at,
    /// and a box is at the floor only once every side is.
    ///
    /// A box that is neither dropped nor crossed is read by its feet, Krawczyk's test on
    /// `G = ((S - C) . S_u, (S - C) . S_v)` over a foot box `Y`. `G`'s diagonal entry for `v`
    /// is `|S_v|^2 + (S - C) . S_vv`. Over `Y` its first term moves from `|S_v|^2` by up to
    /// `2 |S_v| |S_vv| w` (`w` `Y`'s width that way), a share `2 i / T` of itself, with
    /// `i = w |S_v|` `Y`'s image and `T = |S_v|^2 / |S_vv|` the image over which `S_v` turns
    /// by its own length; likewise for `u`. That share is the part of the entry's spread the
    /// cut controls (the second term's is the curve's distance from the patch, which no cut
    /// changes). The foot boxes span the search box each way about the foot
    /// ([`Self::foot_boxes`]), twice its image, and the share must be at most a half (the
    /// operator over `Y` must also hold the step from `Y`'s middle and the second term to
    /// fall inside `Y`): the search box's image at most `T / 8`. Near a side where `S_v` is
    /// short and turning, as a screwed disc's wall at the ridge (the 23570 case's bottom wall:
    /// `|S_v|` 0.041 turning at up to `|S_vv|` 35 over the patch, `T` 4.9e-5 against a floor
    /// of 1.33e-5), cutting by image alone stopped every side at the floor with `v`'s foot box
    /// too wide to prove. `T` is read from the box's least `|S_u|`, `|S_v|` and the patch's
    /// bound on the second partials, taken once a range (`bend`; none, and the cut is by
    /// image). This is the cause the width-weighted cut met by chance: it weighs `v`'s
    /// parameter width, wide where `S_v` is short.
    fn split_reach(&self, e: &Enclosed, bend: Option<[f64; 2]>) -> [f64; 3] {
        let Some([ku, kv]) = bend else {
            return e.reach;
        };
        let [su, sv, _] = e.columns;
        let mut reach = e.reach;
        for (r, g) in reach
            .iter_mut()
            .zip([feet_target(least_sq(su), ku), feet_target(least_sq(sv), kv)])
        {
            if g > 0.0 && g < self.floor {
                *r *= self.floor / g;
            }
        }
        reach
    }

    /// Whether the curve meets the patch over `x` at a pole of the surface and nowhere else
    /// there, to `tol`; the crossing is then kept.
    ///
    /// Let the side `v = v0` be the point `P`, `h = v - v0` and `x` reach `v0`. By the mean
    /// value on each axis, `S_u = h A` and `S - P = h B`, with `A` in the enclosure of `S_uv`
    /// over the box and `B` in that of `S_v`. So the normal is `h (A x S_v)`, and where
    /// `(S_uv x S_v) . C'` excludes 0 over the enclosures the curve crosses the sheet on one
    /// side of its polar normal, and no `B` is parallel to a `C'`. With `s` the curve's nearest
    /// parameter to `P` and `d` the most the side is from `C(s)` (its own rounding from one
    /// point included), a meeting has `h B = (C(s) - S(u, v0)) + (t - s) C'`, so
    /// `h <= d |C'| / |B x C'|` and it lies within `d |B| |C'| / |B x C'|` of `P`: that is held
    /// to `tol`. The sides in `u` are the same with the axes exchanged.
    fn at_pole(&mut self, job: &Job, x: &[Ivl; 3]) -> bool {
        let [u, v, t] = *x;
        let Some(&(axis, side, pole)) = self.poles.iter().find(|(axis, side, _)| {
            let i = match axis {
                ParamAxis::U => u,
                ParamAxis::V => v,
            };
            i.lo <= *side && *side <= i.hi
        }) else {
            return false;
        };
        let w = width(t);
        let ts = Ivl::new(t.lo - w, t.hi + w);
        let mut s = t.mid();
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let j = self.c.jet::<1>(s, Approach::Above);
            let [dc] = j.d;
            let step = (j.point - pole).dot(dc) / dc.dot(dc);
            let next = s - step;
            if !(ts.lo..=ts.hi).contains(&next) {
                return false;
            }
            let done = next == s;
            s = next;
            if done {
                break;
            }
        }
        let o = [pole.x, pole.y, pole.z];
        let Some(j) = self.surface::<2>(job, [u, v], o) else {
            return false;
        };
        let away = match axis {
            ParamAxis::U => j.get(1, 0),
            ParamAxis::V => j.get(0, 1),
        };
        let (Some(away), Some(twist)) = (away, j.get(1, 1)) else {
            return false;
        };
        let (_, dc) = self.curve(ts, o);
        let across = dot(cross(twist, away), dc);
        if !(finite(&twist) && finite(&away) && finite(&dc)) {
            return false;
        }
        let crosses = excludes_zero(across);
        let end = match axis {
            ParamAxis::U => [Ivl::from(side), v],
            ParamAxis::V => [u, Ivl::from(side)],
        };
        let Some(at) = self.surface::<1>(job, end, self.origin(s)) else {
            return false;
        };
        let at = at.point();
        let apart = cross(away, dc);
        let sine = dot(apart, apart).sqrt().mig();
        if sine <= 0.0 {
            // `C'` may be parallel to a `B`: the curve arrives along a meridian's line.
            return self.along_meridian_at_pole((axis, side, pole), x, ts, s, away, dc);
        }
        let spread = Ivl::from(mag(at)) * Ivl::from(mag(away)) * Ivl::from(mag(dc));
        if (spread / Ivl::from(sine)).hi > self.tol {
            return false;
        }
        let reach = if crosses {
            // The curve leaves the sheet's points at least as fast as `|across| / |A x S_v|`.
            let polar = cross(twist, away);
            let slope = across.mig() / dot(polar, polar).sqrt().hi;
            if slope > 0.0 {
                self.tol / slope
            } else {
                f64::INFINITY
            }
        } else {
            // The polar normal turns across `C'` over the box (a line out of a spindle's
            // apex, square to its axis), so crossing and touching are not told apart. A
            // point of the curve within `tol` of the sheet here still has `C(s) - P + (t - s)
            // C' = h B + e`, `|e| <= tol`, so, crossed with `B`, `|t - s| |B x C'| <= (d +
            // tol) |B|`: the curve is near the sheet only about `s`. Where that stretch holds
            // an end of the curve the meeting is at that end, which is read as a crossing
            // there whichever it is; elsewhere it stays undecided. The pin answers such a
            // line on the surface's NURB (`Surface::base_global_line_intersect_from`, `p8`).
            let d = dot(at, at).sqrt();
            let b = dot(away, away).sqrt();
            ((d + Ivl::from(self.tol)) * b / Ivl::from(sine)).hi
        };
        let r = self.range;
        let (lo, hi) = ((s - reach).max(ts.lo), (s + reach).min(ts.hi));
        if hi < r.lo || lo > r.hi {
            return true;
        }
        if !crosses && r.lo < lo && hi < r.hi {
            return false;
        }
        let s = s.clamp(r.lo, r.hi);
        let uv = match axis {
            ParamAxis::U => Point2::new(side, v.mid()),
            ParamAxis::V => Point2::new(u.mid(), side),
        };
        self.roots.push(Root { t: s, uv });
        self.stretches.push(Stretch {
            lo: lo.max(r.lo),
            hi: hi.min(r.hi),
            turning: false,
            near: 0.0,
            at: s,
            uv,
            feet: Feet::Inside,
            crease: false,
            foot: None,
        });
        true
    }

    /// [`Self::at_pole`] where `B x C'` does not exclude zero over the box: the curve may
    /// arrive at the pole `P` along the line of one of the sheet's meridians (23057: the
    /// profile circle of one revolve running on, past the other's pole, as its generator).
    /// The polar bound then has no sine, so the sides of the meeting are read instead: with
    /// `h = v - v0` of one sign on the patch (the pole a side of the domain) and the box's
    /// `t` on one side of `r`, the end of the box nearest the curve's nearest parameter `s`
    /// to `P`, a meeting has `h B - (t - r) C' = (C(r) - P) - e` with `|e| <= tol`. Where
    /// `h (t - r) (B . C')` is never positive over the enclosures, the cross term of its
    /// square is never negative, so `|t - r| |C'| <= d + tol` with `d = |C(r) - P|`, and the
    /// sheet's point is within `d + tol` of `P`: the curve is near the sheet only about `r`,
    /// held to `d <= tol`. Where that stretch holds an end of the curve the meeting is that
    /// end, read as a crossing there (as [`Self::at_pole`] reads a touch it cannot tell from a
    /// crossing); a stretch clear of the curve's range proves the box empty; elsewhere it stays
    /// undecided. A second exact bound picked by which enclosure excludes zero, not a retry.
    #[allow(clippy::too_many_arguments)]
    fn along_meridian_at_pole(
        &mut self,
        (axis, side, pole): (ParamAxis, f64, Point3),
        x: &[Ivl; 3],
        ts: Ivl,
        s: f64,
        away: V3,
        dc: V3,
    ) -> bool {
        let [_, _, t] = *x;
        // the end of the box nearest `s`, so that `t - r` keeps one sign over the box
        let r = if s >= t.hi || (s > t.lo && t.hi - s <= s - t.lo) {
            t.hi
        } else {
            t.lo
        };
        let lead = if r == t.hi { -1.0 } else { 1.0 };
        let d = self.n.domain();
        let from_min = match axis {
            ParamAxis::U => side == d.x_min(),
            ParamAxis::V => side == d.y_min(),
        };
        let sign = if from_min { lead } else { -lead };
        let along = dot(away, dc);
        // `h (t - r) (B . C') <= 0` everywhere
        let apart = if sign > 0.0 {
            along.hi <= 0.0
        } else {
            along.lo >= 0.0
        };
        if !apart {
            return false;
        }
        let o = [pole.x, pole.y, pole.z];
        let (from, _) = self.curve(Ivl::from(r), o);
        let gap = mag(from);
        let speed = dot(dc, dc).sqrt().mig();
        if !(gap <= self.tol && speed > 0.0) {
            return false;
        }
        let reach = ((Ivl::from(gap) + Ivl::from(self.tol)) / Ivl::from(speed)).hi;
        let range = self.range;
        let (lo, hi) = ((r - reach).max(ts.lo), (r + reach).min(ts.hi));
        if hi < range.lo || lo > range.hi {
            return true;
        }
        if range.lo < lo && hi < range.hi {
            return false;
        }
        // the curve's end the stretch holds
        let at = if lo <= range.lo { range.lo } else { range.hi };
        let [u, v, _] = *x;
        let uv = match axis {
            ParamAxis::U => Point2::new(side, v.mid()),
            ParamAxis::V => Point2::new(u.mid(), side),
        };
        self.roots.push(Root { t: at, uv });
        self.stretches.push(Stretch {
            lo: lo.max(range.lo),
            hi: hi.min(range.hi),
            turning: false,
            near: 0.0,
            at,
            uv,
            feet: Feet::Inside,
            crease: false,
            foot: None,
        });
        true
    }

    /// Keeps a root Krawczyk proved in `region` where it lies on the patch's clip (a root
    /// just past a curve end, within the stretch it is near over, is taken at that end). A
    /// root within the coincidence past a side of the extent, read in the uv, is on that
    /// side and taken there, as a foot is (`on_clip`, PF2008): a crossing on the face's
    /// boundary edge proved tight enough to fall a rounding past it is still that crossing
    /// (row PF2414, two counter-wound coils' boundary edges crossing on each other's faces).
    /// A root whose box meets the clip is taken at the box's middle moved onto the clip,
    /// still in the box: a box straddling a side has its middle past the side as often as
    /// not, and a ray through the seam of two faces could lose its crossing on both (SD38).
    fn take_root(&mut self, job: &Job, start: &[Ivl; 3], root: &[Ivl; 3], region: &[Ivl; 3]) {
        let [ru, rv, rt] = *root;
        let [su, sv, _] = *start;
        let uv = if meets(&[ru, rv], &[su, sv]) || meets(&[ru, rv], &self.on_clip(job, [su, sv])) {
            let [cu, cv] = self.clip;
            Point2::new(
                on_end(ru, cu).unwrap_or_else(|| ru.mid().clamp(su.lo, su.hi)),
                on_end(rv, cv).unwrap_or_else(|| rv.mid().clamp(sv.lo, sv.hi)),
            )
        } else {
            return;
        };
        let ce = Ivl::new(self.ce.min(), self.ce.max());
        let t = on_end(rt, ce).unwrap_or_else(|| rt.mid());
        // The stretch within `tol`: `|delta'| >= mig(g) / mag(|N|)` over the region.
        let w = self.system(job, region).map_or(0.0, |e| {
            let slope = e.g.mig() / e.normal.mag();
            if slope > 0.0 {
                self.tol / slope
            } else {
                f64::INFINITY
            }
        });
        let [_, _, gt] = *region;
        let (lo, hi) = ((t - w).max(gt.lo), (t + w).min(gt.hi));
        let r = self.range;
        if hi < r.lo || lo > r.hi {
            return;
        }
        let t = t.clamp(r.lo, r.hi);
        let crease = self.at_crease([ru, rv]);
        self.roots.push(Root { t, uv });
        self.stretches.push(Stretch {
            lo: lo.max(r.lo),
            hi: hi.min(r.hi),
            turning: false,
            near: 0.0,
            at: t,
            uv,
            feet: Feet::Inside,
            crease,
            foot: None,
        });
    }

    /// Cuts `t0` until each piece is far, monotone or turning, with the feet in `y` (proved
    /// unique there for every `t` in `t0`).
    fn feet(&mut self, job: &Job, y: [Ivl; 2], t0: Ivl, budget: &mut Budget) -> Result<(), Halt> {
        let floor = self.floor;
        let mut stack = vec![(t0, y)];
        while let Some((t, y)) = stack.pop() {
            self.tick(budget)?;
            let Some(k) = self
                .foot_tight(job, y, t)
                .or_else(|| self.foot_known(job, y, t))
            else {
                // proved over `t0`, so over `t`: the operator's own looseness
                let [lo, hi] = halves(t).ok_or_else(|| Halt::Undecided(t.mid()))?;
                stack.push((hi, y));
                stack.push((lo, y));
                continue;
            };
            // perf: three feet and one more proof per piece whose foot box leaves the clip
            // (the nurbs_hits tests +2.9% instructions, up to 1.9x on a 23M-unit line along
            // a straight side; row PF2009, SD197). Where the narrower box proves nothing, the piece
            // keeps the box already proved: no other route is taken.
            let k = if within(&k, &job.clip) {
                k
            } else {
                self.foot_along(job, k, t).unwrap_or(k)
            };
            // the one foot over `t` lies in `k`: a sub-piece searches only
            // the box around it, not the whole of `y`
            let [gu, gv] = grow(&k);
            let [yu, yv] = y;
            let sub = [meet(yu, gu), meet(yv, gv)];
            // A foot box past the clip is kept only where it lies wholly within the
            // coincidence of an extent side (on the side, PF2008); one that only reaches
            // into that band may lie past it and is dropped, as before.
            if !meets(&k, &job.clip) && !within(&k, &self.on_clip(job, job.clip)) {
                if self.past_side(&k, &self.on_clip(job, self.clip)) {
                    self.exits.push(t);
                }
                continue;
            }
            let tm = t.mid();
            let hint = k.map(Ivl::mid);
            let (Some(km), Some(slope)) =
                (self.foot_at(job, y, tm, hint), self.slope_over(job, k, t))
            else {
                return Err(Halt::Undecided(tm));
            };
            let dm = self.delta_at(job, km, tm).ok_or(Halt::Undecided(tm))?;
            let delta = dm + slope * (t - Ivl::from(tm));
            let delta = self.delta_over(job, k, t).map_or(delta, |d| meet(delta, d));
            if delta.lo > self.tol || delta.hi < -self.tol {
                self.signs.push((t, delta.lo > self.tol));
                continue;
            }
            // How far the feet of a box past the extent but within a side's band may lie from
            // the side in space, read once (PF2739, below). perf: one more enclosure of the
            // first partials per such box (the nurbs_hits tests +0.28% instructions, with
            // PF2739's band per direction).
            let band = within(&k, &self.on_clip(job, self.clip));
            let reach = (band && !within(&k, &self.clip) && self.past_side(&k, &self.clip))
                .then(|| self.reach_past(job, self.clip, k, tm))
                .flatten();
            // A box wholly past the extent where, at every `t`, `|delta|` plus the length of a
            // foot's path back to the side is past `tol` (its least `|delta|` plus least reach
            // are): the test below, which reads both from above, holds for no piece of it, so
            // it leaves past the side, as a box past the band does (above), without being cut
            // to the floor to find that out. It is proved farther than `tol` from the face only
            // where the distance, at least `hypot(|delta|, reach)` from their least values, is
            // ([`Self::far_past`]); else it is unsure, not none (row PF2739).
            if let Some(r) =
                reach.filter(|r| !meets(&k, &self.clip) && delta.mig() + r.lo > self.tol)
            {
                if !self.far_past(delta, r) {
                    self.unsure.push(t);
                }
                self.exits.push(t);
                continue;
            }
            let (_, dc) = self.curve(t, self.origin(tm));
            let at_floor = width(t) * mag(dc) <= floor;
            if !within(&k, &job.clip) && !at_floor && !self.near_inside(job, job.clip, k, delta, tm)
            {
                let [lo, hi] = halves(t).ok_or(Halt::Undecided(tm))?;
                stack.push((hi, sub));
                stack.push((lo, sub));
                continue;
            }
            // On the side (PF2008) only where the curve lies within `tol` of the side itself in
            // space: `|delta|` plus how far the feet reach past the side, `out`
            // ([`Self::reach_past`] against the extent, as [`Self::near_inside`] reads it). A
            // foot box within the side's band in the uv alone may still be `tol` off the sheet
            // and `tol` past the side, about 1.27 `tol` from the face (cb-review-1, PF2739). A
            // monotone piece keeps its stretch where `|delta| <= tol - out`; a turning one (at
            // the floor, kept as `delta` may be within `tol`, below) where its least `|delta|`
            // may be within `tol - out`. A piece not at the floor got here by `near_inside` over
            // its whole `delta`, which holds against the extent too. A box not proved on the
            // side that meets the extent reaches past it; one wholly past the extent leaves it,
            // as a box past the band does (above). Past only a seam side, the surface goes on
            // across the seam: on the side, as before.
            let mut tols = (self.tol, self.tol);
            let feet = if within(&k, &self.clip) {
                Feet::Inside
            } else if band && !self.past_side(&k, &self.clip) {
                Feet::OnSide
            } else if let Some(out) = reach.map(|r| r.hi).filter(|&out| {
                out < self.tol && (excludes_zero(slope) || delta.mig() + out <= self.tol)
            }) {
                // a monotone piece's `|delta|` past `tol - out` but within `far` is unsure
                let least = reach.map_or(0.0, |r| r.lo);
                tols = (self.tol - out, self.far_delta(least).max(self.tol - out));
                Feet::OnSide
            } else if meets(&k, &self.clip) {
                Feet::Past
            } else {
                // dropped past the side: proved far only by `far_past` (row PF2739)
                if !reach.is_some_and(|r| self.far_past(delta, r)) {
                    self.unsure.push(t);
                }
                self.exits.push(t);
                continue;
            };
            let crease = self.at_crease(k);
            let uv = Point2::new(km[0].mid(), km[1].mid());
            if excludes_zero(slope) {
                self.monotone(job, y, t, k, slope, (feet, crease, tols), budget)?;
                continue;
            }
            let near_all = delta.lo >= -self.tol && delta.hi <= self.tol;
            if near_all || at_floor {
                if !within(&k, &job.clip) {
                    self.along += 1;
                    if self.along > ALONG_PIECES {
                        return Err(Halt::Undecided(tm));
                    }
                }
                self.stretches.push(Stretch {
                    lo: t.lo,
                    hi: t.hi,
                    turning: true,
                    near: dm.mig(),
                    at: tm,
                    uv,
                    feet,
                    crease,
                    foot: (feet != Feet::Inside).then_some((job.index, k)),
                });
                continue;
            }
            let [lo, hi] = halves(t).ok_or(Halt::Undecided(tm))?;
            stack.push((hi, sub));
            stack.push((lo, sub));
        }
        Ok(())
    }

    /// Whether the curve lies on the patch as the pin reads it before any search
    /// (`Surface::simple_coincidence_checker`, partial coincidence allowed, as
    /// `Surface::global_curve_intersect` calls it): the middle of the range dropped to the
    /// surface by the global foot, then `degree + 5` pairs of points stepping out from it to
    /// both ends, each dropped by Newton from the last foot on its side. A point is coincident
    /// when its foot is within `tol` and the curve's tangent is within about one degree of
    /// the surface there (`|t . n| < 0.017`); a fourth hit ends the sampling. The curve is
    /// coincident when its hits span more than one parameter and are not only the range's
    /// ends. Asked once per call, before the search, as the pin asks it; the feet are charged
    /// to `budget`.
    fn coincident(&self, budget: &mut Budget) -> Result<bool, Halt> {
        let ce = self.ce;
        let degree = match self.c {
            Curve::Line(_) => 1,
            Curve::Nurbs(n) => n.degree(),
            _ => 2,
        };
        let halt = |e: SurfaceError| match e {
            SurfaceError::Exhausted(x) => Err(Halt::Exhausted(x)),
            SurfaceError::Stopped => Err(Halt::Stopped),
            _ => Ok(None),
        };
        let mid = ce.mid();
        let [cu, cv] = self.clip;
        let Some(domain) = Extent2d::from_bounds(cu.lo, cv.lo, cu.hi, cv.hi) else {
            return Ok(false);
        };
        let first = match nurbs_invert::invert(
            self.n,
            self.c.point(mid),
            None,
            Some(&domain),
            budget,
            self.stop,
        ) {
            Ok(inv) => {
                let f = inv.into_foot();
                Some((f.at, f.distance))
            }
            Err(e) => halt(e)?,
        };
        let Some((mid_uv, mid_d)) = first else {
            return Ok(false);
        };
        let hit = |t: f64, uv: Point2, d: f64| -> bool {
            // a foot found across a seam is the point on the clip's side of it (PF1280)
            let (uv, d) = match self.across_seam(uv) {
                Some(w) if !domain.contains_point(uv, 0.0) => {
                    let q = self.n.point(w.to_array(), [Approach::Above; 2]);
                    let p = self.c.point(t);
                    match q {
                        Ok(q) => (w, (p - Point3::from(q)).length()),
                        Err(_) => (uv, d),
                    }
                }
                _ => (uv, d),
            };
            let inside = domain.contains_point(uv, 0.0);
            let n = nurbs_normal(self.n, uv, [Approach::Above; 2]);
            let dir = self.c.tangent_dir(t, Approach::Above);
            inside
                && d <= self.tol
                && matches!((n, dir), (Some(n), Some(dir)) if dir.dot(*n).abs() < 0.017)
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut hits = 0u32;
        let mut ends_only = true;
        if hit(mid, mid_uv, mid_d) {
            (lo, hi) = (mid, mid);
            hits += 1;
            ends_only = false;
        }
        let mut guess = [mid_uv, mid_uv];
        let count = degree + 5;
        'sample: for i in 0..count {
            let frac = ((i + 1) as f64 / count as f64) / 2.0;
            let fracs = if i == count - 1 {
                [0.0, 1.0]
            } else {
                [0.5 - frac, 0.5 + frac]
            };
            for (g, frac) in guess.iter_mut().zip(fracs) {
                let t = ce.min() + (ce.max() - ce.min()) * frac;
                let foot = match nurbs_invert::local_foot(
                    self.n,
                    self.c.point(t),
                    *g,
                    budget,
                    self.stop,
                ) {
                    Ok(f) => f,
                    Err(e) => halt(e)?,
                };
                let Some((uv, d)) = foot else { continue };
                if !hit(t, uv, d) {
                    continue;
                }
                if t != ce.min() && t != ce.max() {
                    ends_only = false;
                }
                lo = lo.min(t);
                hi = hi.max(t);
                *g = uv;
                hits += 1;
                if hits > 3 {
                    break 'sample;
                }
            }
        }
        Ok(hi > lo && !ends_only)
    }

    /// Whether the feet `k` of a piece reach a crease of the surface inside the extent: an
    /// interior knot line whose multiplicity is at least the degree there, where the surface
    /// is only C0 (a ruled sheet's polyline vertex). A curve lying on a patch up to such a
    /// line leaves the surface there as it would at the extent's edge: the run ends because
    /// the surface turns away, not because the curve does, so it is an overlap up to the
    /// crease (PF1075: a block edge along a ruled sheet's first stretch, read as a touch in
    /// its middle). A crossing at a crease alone stays a crossing ([`Self::only_a_crossing`]),
    /// as one at the extent's edge does.
    fn at_crease(&self, k: [Ivl; 2]) -> bool {
        [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip(k.iter().zip(self.clip.iter()))
            .any(|(axis, (k, whole))| {
                let knots = self.n.knots(axis);
                let p = self.n.degree(axis).max(1);
                knots.iter().enumerate().any(|(i, &x)| {
                    // the first of a run of equal knots, inside the extent and in the feet
                    knots.get(i.wrapping_sub(1)) != Some(&x)
                        && x > whole.lo
                        && x < whole.hi
                        && k.lo <= x
                        && x <= k.hi
                        && knots.iter().skip(i).take_while(|&&q| q == x).count() >= p
                })
            })
    }

    /// `c` with each side that lies on a side of the clip moved out by the coincidence in the
    /// uv there (a part of no width, [`Self::band`], as `scx-ssi` takes a piece's extent): a
    /// foot box wholly that far past the extent's side is on the side, not past it. So a curve
    /// that touches the surface along the extent's edge line is not lost where its feet round
    /// past the side (row PF2008: an arc at order 2 to a wall along its bottom edge, its feet
    /// at `v = -1e-17`). The sides inside the clip, between patches, stay as they are.
    fn on_clip(&self, job: &Job, c: [Ivl; 2]) -> [Ivl; 2] {
        let band = || self.band(job);
        let [ru, rv] = self
            .slack
            .get(job.index)
            .map_or_else(band, |cell| *cell.get_or_init(band));
        let grow = |x: Ivl, side: Ivl, r: f64| {
            let lo = if x.lo <= side.lo { x.lo - r } else { x.lo };
            let hi = if x.hi >= side.hi { x.hi + r } else { x.hi };
            Ivl::new(lo, hi)
        };
        let [cu, cv] = c;
        let [su, sv] = self.clip;
        [grow(cu, su, ru), grow(cv, sv, rv)]
    }

    /// The coincidence `tol` read in the uv past the sides of `job`'s clip, per direction:
    /// `tol / |S_u|` past a u side and `tol / |S_v|` past a v side, so a foot that far past a
    /// side, the other parameter fixed, is within `tol` of the side's point in space. Each
    /// speed is bounded over the band itself, not only the clip: first over the clip
    /// ([`no_width::slack_uv`]), then over the clip grown by that slack on every side, on the
    /// surface's pieces there as the search reads a foot past its clip ([`Self::surface`]),
    /// and each direction keeps the smaller slack, which lies in the grown box where its
    /// speed bound holds. One slack for both directions, the larger speed's, held a slow
    /// direction to a fraction of `tol`, so a curve hugging the side of a patch whose speeds
    /// differ a lot, within `tol` in space, had its feet dropped as past it (row PF2739).
    /// `[0, 0]` where a bound is not had.
    ///
    /// perf: two enclosures of the patch's first partials per job, taken only where a foot's
    /// box passes a side of its job's clip (one before PF2739).
    fn band(&self, job: &Job) -> [f64; 2] {
        let [ju, jv] = job.clip;
        let Some(e) = Extent2d::from_bounds(ju.lo, jv.lo, ju.hi, jv.hi) else {
            return [0.0; 2];
        };
        let [r0u, r0v] = no_width::slack_uv(self.n, &e, self.tol);
        let wide = |x: Ivl, r: f64| Ivl::new(x.lo - r, x.hi + r);
        let grown = [wide(ju, r0u), wide(jv, r0v)];
        let Some(j) = self.surface::<1>(job, grown, [0.0; 3]) else {
            return [0.0; 2];
        };
        let norm = |d: Option<V3>| d.map(|[x, y, z]| Vec3::new(x, y, z).norm().hi);
        let (Some(su), Some(sv)) = (norm(j.get(1, 0)), norm(j.get(0, 1))) else {
            return [0.0; 2];
        };
        let r = |r0: f64, s: f64| {
            if s.is_finite() {
                r0.min(no_width::slack_of(s, self.tol))
            } else {
                0.0
            }
        };
        [r(r0u, su), r(r0v, sv)]
    }

    /// Whether the curve over a piece whose feet lie in `k`, with `delta` enclosed, is within
    /// `tol` of the patch inside `clip` (`job.clip`, or the extent) itself: `|delta|` plus
    /// [`Self::reach_past`] is within `tol`. A curve along the patch's edge whose feet stay
    /// tight across it then stops being cut there, not at the floor.
    fn near_inside(&self, job: &Job, clip: [Ivl; 2], k: [Ivl; 2], delta: Ivl, tm: f64) -> bool {
        self.reach_past(job, clip, k, tm)
            .is_some_and(|out| delta.mag() + out.hi <= self.tol)
    }

    /// How far, in space, a foot in `k` lies from its nearest point of `clip`, enclosed: at
    /// most, in each direction the overshoot past `clip` times the largest length of the
    /// partial over `k` hulled with its nearest point of `clip` (the path from a foot back to
    /// the clip); at least, the gap from `clip` to the nearest foot times the least length
    /// there. (Before PF2739's rework the bound took the partial's largest component, short of
    /// its length by up to `sqrt 3`.) `None` where the partials are not had
    /// or not finite.
    fn reach_past(&self, job: &Job, clip: [Ivl; 2], k: [Ivl; 2], tm: f64) -> Option<Ivl> {
        let back =
            |x: Ivl, c: Ivl| x.hull(Ivl::new(x.lo.clamp(c.lo, c.hi), x.hi.clamp(c.lo, c.hi)));
        let [ku, kv] = k;
        let [cu, cv] = clip;
        let j = self.surface::<1>(job, [back(ku, cu), back(kv, cv)], self.origin(tm))?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let past = |x: Ivl, c: Ivl| (c.lo - x.lo).max(0.0) + (x.hi - c.hi).max(0.0);
        let gap = |x: Ivl, c: Ivl| {
            let g = (Ivl::from(c.lo) - Ivl::from(x.hi)).lo.max(0.0);
            Ivl::from(g.max((Ivl::from(x.lo) - Ivl::from(c.hi)).lo))
        };
        // the length of each partial, enclosed (not its largest component)
        let speed = |[x, y, z]: V3| Vec3::new(x, y, z).norm();
        let (lu, lv) = (speed(su), speed(sv));
        let out = past(ku, cu) * lu.hi + past(kv, cv) * lv.hi;
        // At least: the gap past a u side times the height of the partials' parallelogram
        // over S_v, `|S_u x S_v| / |S_v|` (the least distance from a foot to the side's line
        // to first order; the length of S_u alone over-reads it where the partials are not
        // square), and past a corner the larger of the two directions' (row PF2739).
        let [nx, ny, nz] = cross(su, sv);
        let area = Vec3::new(nx, ny, nz).norm();
        let height = |g: Ivl, other: Ivl| {
            let h = (g * area / other).lo;
            if h.is_nan() { 0.0 } else { h.max(0.0) }
        };
        let least = height(gap(ku, cu), lv).max(height(gap(kv, cv), lu));
        (out.is_finite() && least.is_finite()).then(|| Ivl::new(least.min(out), out))
    }

    /// Whether a piece whose feet lie past a side, with `delta` and the feet's `reach` past
    /// the side enclosed, is proved farther than `tol` from the face: the distance is at
    /// least `hypot(|delta|, reach)` from their least values (the curve lies `|delta|` along
    /// the normal from a foot that lies `reach` from the side), past `tol`. The sum
    /// `|delta| + reach`, which reads a piece within `tol`, is larger by up to `sqrt 2`; a
    /// piece between the two is neither (row PF2739).
    fn far_past(&self, delta: Ivl, reach: Ivl) -> bool {
        let sq = |x: f64| Ivl::from(x) * Ivl::from(x);
        (sq(delta.mig()) + sq(reach.lo)).lo > sq(self.tol).hi
    }

    /// The `|delta|` past which a piece whose feet reach at least `least` past a side is
    /// proved farther than `tol` from the face ([`Self::far_past`]): `sqrt(tol^2 - least^2)`,
    /// rounded up; `tol` where `least` is 0.
    fn far_delta(&self, least: f64) -> f64 {
        let sq = |x: f64| Ivl::from(x) * Ivl::from(x);
        let d = (sq(self.tol) - sq(least)).hi;
        if d <= 0.0 {
            0.0
        } else {
            Ivl::from(d).sqrt().hi.min(self.tol)
        }
    }

    /// A piece of `t` over which `delta` is monotone (`slope` excludes 0): its crossing
    /// where the ends' signs may differ, and its stretch where `|delta|` is within `tol`
    /// (`self.tol`, or less for feet past a side of the extent, [`Self::feet`]). Past a side,
    /// the part where `|delta|` may be within `far` (from [`Self::far_delta`]) is unsure
    /// ([`Search::unsure`]): it holds the stretch, so a run reaches it.
    #[expect(clippy::too_many_arguments, reason = "the piece and its proof, taken")]
    fn monotone(
        &mut self,
        job: &Job,
        y: [Ivl; 2],
        t: Ivl,
        k: [Ivl; 2],
        slope: Ivl,
        (feet, crease, (tol, far)): (Feet, bool, (f64, f64)),
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let hint = k.map(Ivl::mid);
        let end = |s: &Self, at: f64| {
            s.foot_at(job, y, at, hint)
                .and_then(|kk| s.delta_at(job, kk, at))
                .ok_or(Halt::Undecided(at))
        };
        let (dlo, dhi) = (end(self, t.lo)?, end(self, t.hi)?);
        // Monotone, so `delta` lies between its ends' values over the piece.
        let span = dlo.hull(dhi);
        let (m, big) = (slope.mig(), slope.mag());
        let pad = TOUCH_REL * (t.lo.abs().max(t.hi.abs()) + 1.0);
        // `delta` from its low end: between `dlo + m s` and `dlo + M s` rising (falling
        // mirrored), `s = t - t.lo`; within `tol` only between these.
        let within = |tol: f64| {
            if span.lo > tol || span.hi < -tol {
                return None;
            }
            let (a, b) = if slope.lo > 0.0 {
                (t.lo + (-tol - dlo.hi) / big, t.lo + (tol - dlo.lo) / m)
            } else {
                (t.lo + (dlo.lo - tol) / big, t.lo + (dlo.hi + tol) / m)
            };
            let (a, b) = ((a - pad).max(t.lo), (b + pad).min(t.hi));
            (a <= b).then_some((a, b))
        };
        // Where `|delta|` may be within `far` it is unsure, the stretch within `tol` aside;
        // the two meet, as `|delta|` is monotone, so a stretch reaches the part next to it.
        if let Some((a, b)) = (far > tol).then(|| within(far)).flatten() {
            self.unsure.push(Ivl::new(a, b));
        }
        let Some((a, b)) = within(tol) else {
            if span.lo > tol || span.hi < -tol {
                self.signs.push((t, span.lo > tol));
            }
            return Ok(());
        };
        // Past the stretch `delta` is beyond `tol`: below it on the side it rises from.
        let rising = slope.lo > 0.0;
        if a > t.lo {
            self.signs.push((Ivl::new(t.lo, a), !rising));
        }
        if b < t.hi {
            self.signs.push((Ivl::new(b, t.hi), rising));
        }
        let positive = dlo.lo > 0.0 && dhi.lo > 0.0;
        let negative = dlo.hi < 0.0 && dhi.hi < 0.0;
        if !(positive || negative) {
            self.crossing(job, y, t, hint, (dlo, dhi), budget)?;
        }
        self.stretches.push(Stretch {
            lo: a,
            hi: b,
            turning: false,
            near: dlo.mig().min(dhi.mig()),
            at: 0.5 * (a + b),
            uv: Point2::new(hint[0], hint[1]),
            feet,
            crease,
            foot: (feet != Feet::Inside).then_some((job.index, k)),
        });
        Ok(())
    }

    /// The crossing in a monotone piece whose ends' signs may differ: Newton on `F` and
    /// Krawczyk where they prove it, else by the sign of `delta` (monotone, so one root).
    fn crossing(
        &mut self,
        job: &Job,
        y: [Ivl; 2],
        t: Ivl,
        hint: [f64; 2],
        (dlo, dhi): (Ivl, Ivl),
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        self.tick(budget)?;
        let [hu, hv] = hint;
        let x = [y[0], y[1], t];
        if let Some(r) = self.tighten(job, [hu, hv, t.mid()], &grow(&x)) {
            let [ru, rv, rt] = r;
            if meets(&[ru, rv], &job.clip) && rt.lo <= t.hi && rt.hi >= t.lo {
                self.roots.push(Root {
                    t: rt.mid().clamp(self.range.lo, self.range.hi),
                    uv: Point2::new(ru.mid(), rv.mid()),
                });
            }
            return Ok(());
        }
        // A sign change proved (or a root at an end): bisect on the sign.
        let rising = dhi.mid() > dlo.mid();
        let (mut lo, mut hi) = (t.lo, t.hi);
        let mut uv = hint;
        for _ in 0..BISECTIONS {
            let m = 0.5 * (lo + hi);
            if !(m > lo && m < hi) {
                break;
            }
            self.tick(budget)?;
            let Some(km) = self.foot_at(job, y, m, uv) else {
                return Err(Halt::Undecided(m));
            };
            uv = km.map(Ivl::mid);
            let Some(d) = self.delta_at(job, km, m) else {
                return Err(Halt::Undecided(m));
            };
            if !excludes_zero(d) {
                lo = m;
                hi = m;
                break;
            }
            if (d.lo > 0.0) == rising {
                hi = m;
            } else {
                lo = m;
            }
        }
        let tc = 0.5 * (lo + hi);
        let [u, v] = uv;
        if meets(&[Ivl::from(u), Ivl::from(v)], &job.clip) {
            self.roots.push(Root {
                t: tc,
                uv: Point2::new(u, v),
            });
        }
        Ok(())
    }

    // ------------------------------------------------------------ the reading

    /// The hits from the roots and stretches (module docs).
    fn answer(&mut self, budget: &mut Budget) -> Result<Vec<CurveSurfaceHit>, Halt> {
        let mut stretches = core::mem::take(&mut self.stretches);
        stretches.sort_by(|a, b| a.lo.total_cmp(&b.lo).then(a.hi.total_cmp(&b.hi)));
        // Sorted by `lo`, a stretch joins the last run where it starts within `touch` of the
        // run's highest `hi` (the same test as against each of its stretches, kept as one
        // number so the grouping is linear in the stretches: PR1a).
        let mut runs: Vec<Vec<Stretch>> = Vec::new();
        let mut top = f64::NEG_INFINITY;
        for s in stretches {
            let touch = TOUCH_REL * (s.lo.abs() + 1.0);
            match runs.last_mut() {
                Some(run) if s.lo <= top + touch => {
                    top = top.max(s.hi);
                    run.push(s);
                }
                _ => {
                    top = s.hi;
                    runs.push(vec![s]);
                }
            }
        }
        let (lo_end, hi_end) = if self.closed {
            (self.range.lo, self.range.hi)
        } else {
            (self.ce.min(), self.ce.max())
        };
        let reaches = |run: &[Stretch], lo: bool| {
            let touch = TOUCH_REL * (lo_end.abs().max(hi_end.abs()) + 1.0);
            if lo {
                run.iter().any(|s| s.lo <= lo_end + touch)
            } else {
                run.iter().any(|s| s.hi >= hi_end - touch)
            }
        };
        // A closed curve's runs at both ends of the turn are one run across its start.
        let mut wrapped = false;
        if self.closed && runs.len() > 1 {
            let first = runs.first().is_some_and(|r| reaches(r, true));
            let last = runs.last().is_some_and(|r| reaches(r, false));
            if first
                && last
                && let (Some(tail), false) = (runs.pop(), runs.is_empty())
                && let Some(head) = runs.first_mut()
            {
                let shifted = head.iter().map(|s| Stretch {
                    lo: s.lo + TAU,
                    hi: s.hi + TAU,
                    at: s.at + TAU,
                    ..*s
                });
                let mut merged = tail;
                merged.extend(shifted);
                *head = merged;
                wrapped = true;
            }
        }
        self.unsure_reached(&runs)?;
        let mut roots = core::mem::take(&mut self.roots);
        let mut absorbed = vec![false; roots.len()];
        let mut hits = Vec::new();
        for (i, run) in runs.iter().enumerate() {
            let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
            let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
            let wraps = wrapped && i == 0;
            // How the run ends on one side: at the curve's end or the extent's edge, at a
            // crease (the surface turning away: the overlap ends at the crossing found there,
            // else at the crease's stretch), or neither.
            // `on_side`: whether a stretch whose feet lie on a side line within its
            // coincidence ends the run at the edge, as every edge stretch does; else only
            // feet past the side's coincidence or an exit do (PF2048, below).
            let side = |at_lo: bool, on_side: bool| -> Option<Option<f64>> {
                let bound = if at_lo { lo } else { hi };
                let end = !self.closed && reaches(run, at_lo);
                let last = || {
                    run.iter()
                        .filter(move |s| if at_lo { s.lo <= bound } else { s.hi >= bound })
                };
                let edge = if on_side {
                    last().any(Stretch::edge)
                } else {
                    last().any(|s| s.feet == Feet::Past) || self.exits_at(bound, at_lo)
                };
                if end || edge {
                    return Some(None);
                }
                if !last().any(|s| s.crease) {
                    return None;
                }
                let at_crease = roots
                    .iter()
                    .filter(|r| (lo..=hi).contains(&r.t))
                    .filter(|r| self.at_crease([Ivl::from(r.uv.x), Ivl::from(r.uv.y)]))
                    .map(|r| r.t);
                let from_stretch = run
                    .iter()
                    .filter(|s| s.crease && s.turning)
                    .map(|s| if at_lo { s.lo } else { s.hi });
                let pick = |a: f64, b: f64| if at_lo { a.min(b) } else { a.max(b) };
                Some(at_crease.reduce(pick).or_else(|| from_stretch.reduce(pick)))
            };
            let whole = self.closed && !wraps && reaches(run, true) && reaches(run, false);
            let inside = |t: f64| {
                let t2 = t + TAU;
                (lo..=hi).contains(&t) || (wraps && (lo..=hi).contains(&t2))
            };
            // A run with a possible turning point whose end stretches have feet on a side line
            // of the extent within its coincidence, and that reaches neither the curve's end,
            // nor past the side, nor a crease at either end, may be a touch along the edge
            // line (row PF2048: an arc tangent to a wall along its bottom edge line) or a
            // shallow crossing on it (a rail crossing a wall's top edge line at a small
            // angle). The proved signs of `delta` past its two ends tell them apart
            // ([`Search::sign_past`]): one sign is a touch, read as one Tangent; opposite signs
            // are a crossing, read as before (an overlap about it); a sign not proved at
            // either end leaves the call undecided. No width or count decides it. One that
            // leaves the extent or ends at a crease at one end runs along the edge line to
            // there, and its feet on the side line end it at the edge at the other end too,
            // as before (PF1793: a round's profile edge lying along a face's side from its
            // corner).
            let (s_lo, s_hi) = (side(true, true), side(false, true));
            let (s_lo, s_hi) = match (side(true, false), side(false, false)) {
                (None, None)
                    if s_lo.is_some() && s_hi.is_some() && run.iter().any(|s| s.turning) =>
                {
                    match (self.sign_past(lo, true), self.sign_past(hi, false)) {
                        (Some(a), Some(b)) if a == b => (None, None),
                        (Some(_), Some(_)) => (s_lo, s_hi),
                        _ => return Err(Halt::Undecided(0.5 * (lo + hi))),
                    }
                }
                _ => (s_lo, s_hi),
            };
            // PF2712: a run from the curve's end whose feet are proved past the extent wherever
            // the curve is beyond the end's coincidence leaves the surface there: no overlap,
            // the end's own contact (a G1 profile's edge leaving its vertex over a wall's corner,
            // close to the wall continued past its side).
            let from_end = [true, false]
                .into_iter()
                .find(|&at_lo| !self.closed && reaches(run, at_lo) && !reaches(run, !at_lo));
            // The curve does not cross the surface there: it meets it at its end and leaves
            // within the coincidence of the surface continued, so the hit is a Tangent, as a
            // line leaving a patch from its side is read.
            if let Some(at_lo) = from_end
                && s_lo.is_some()
                && s_hi.is_some()
                && !whole
                && !self.only_a_crossing(run, &roots, inside)
                && self.leaves_from_end(run, if at_lo { lo_end } else { hi_end }, budget)?
                && let Some(hit) = {
                    let t = if at_lo { lo_end } else { hi_end };
                    self.end_foot(run, t)
                        .and_then(|uv| self.point_hit(t, uv, Contact::Tangent))
                }
            {
                for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                    *a |= inside(r.t);
                }
                hits.push(hit);
                continue;
            }
            if whole
                || (s_lo.is_some() && s_hi.is_some() && !self.only_a_crossing(run, &roots, inside))
            {
                for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                    *a |= inside(r.t);
                }
                let (a, b) = if whole {
                    (lo_end, hi_end)
                } else {
                    let (lo, hi) = (s_lo.flatten().unwrap_or(lo), s_hi.flatten().unwrap_or(hi));
                    (lo.max(lo_end), if wraps { hi } else { hi.min(hi_end) })
                };
                if let Some(t) = Extent1d::new(a, b) {
                    hits.push(CurveSurfaceHit::Overlap { t });
                }
                continue;
            }
            let turning = run
                .iter()
                .filter(|s| s.turning)
                .min_by(|a, b| a.near.total_cmp(&b.near).then(a.at.total_cmp(&b.at)));
            if let Some(best) = turning {
                for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                    *a |= inside(r.t);
                }
                if let Some(h) = self.tangent(best, budget)? {
                    hits.push(h);
                }
                continue;
            }
            let any = roots.iter().any(|r| inside(r.t));
            if !any {
                let open_end = !self.closed && (reaches(run, true) || reaches(run, false));
                let edge = run.iter().any(Stretch::edge);
                if open_end && !edge {
                    let t = if reaches(run, true) { lo_end } else { hi_end };
                    if let Some(r) = run.first() {
                        roots.push(Root { t, uv: r.uv });
                        absorbed.push(false);
                    }
                } else if !edge {
                    return Err(Halt::Undecided(0.5 * (lo + hi)));
                }
            }
        }
        for (r, a) in roots.iter().zip(&absorbed) {
            if !a && let Some(h) = self.point_hit(r.t, r.uv, Contact::Crossing) {
                hits.push(h);
            }
        }
        hits.sort_by(order);
        dedup(&mut hits, self.tol);
        Ok(hits)
    }

    /// Whether a run from the curve's end at `end` leaves the surface: every piece of it is
    /// proved either within the end's coincidence (the curve's enclosure over it lies within
    /// `tol` of the end's enclosure, [`Self::within_tol`]) or to have its one foot wholly past a side of the extent
    /// with its coincidence ([`Self::past_wholly`], the box [`Self::foot_tight`] proves in
    /// the stretch's own foot box; that box itself always meets the extent with its
    /// coincidence, as every kept stretch's does). A piece neither proves is halved, to
    /// [`LEAVE_HALVINGS`]; a stretch with no foot box (its feet proved inside) or a piece
    /// still open after that proves nothing, and the run stays as it was read. Certified
    /// throughout: enclosures and Krawczyk boxes, no sample (PF2712).
    // perf: only for a run reaching the curve's end with feet past the extent at its
    // other end: one curve enclosure and at most one foot proof per piece, up to
    // `2^LEAVE_HALVINGS` pieces a stretch.
    fn leaves_from_end(
        &self,
        run: &[Stretch],
        end: f64,
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let p = self.c.point_over(Ivl::from(end));
        let p = [p.x, p.y, p.z];
        for s in run {
            let Some((j, y)) = s.foot else {
                return Ok(false);
            };
            let Some(job) = self.jobs.get(j) else {
                return Ok(false);
            };
            let band = self.on_clip(job, self.clip);
            let mut stack = vec![(Ivl::new(s.lo, s.hi), 0_u32)];
            while let Some((t, depth)) = stack.pop() {
                self.tick(budget)?;
                let b = self.c.enclose_over(t.lo, t.hi);
                if self.within_tol([b.x, b.y, b.z], p) {
                    continue;
                }
                if self
                    .foot_tight(job, y, t)
                    .is_some_and(|k| self.past_wholly(&k, &band))
                {
                    continue;
                }
                match halves(t) {
                    Some([a, b]) if depth < LEAVE_HALVINGS => {
                        stack.push((a, depth + 1));
                        stack.push((b, depth + 1));
                    }
                    _ => return Ok(false),
                }
            }
        }
        Ok(true)
    }

    /// The uv of the curve's end `t`'s foot on the extent, for a run [`Self::leaves_from_end`]
    /// proved: the middle of the end's own foot box ([`Self::foot_at`] in the foot box of the
    /// run's stretch holding `t`), else of that stretch's foot box, moved onto the extent,
    /// taken only where the surface's enclosure there lies within `tol` of the curve's at
    /// `t` ([`Self::within_tol`]). `None` where neither is: the run stays an overlap.
    fn end_foot(&self, run: &[Stretch], t: f64) -> Option<Point2> {
        let touch = TOUCH_REL * (t.abs() + 1.0);
        let s = run
            .iter()
            .find(|s| s.lo - touch <= t && t <= s.hi + touch)?;
        let (j, y) = s.foot?;
        let job = self.jobs.get(j)?;
        let own = self.foot_at(job, y, t, y.map(Ivl::mid));
        let c = self.c.point_over(Ivl::from(t));
        let [cu, cv] = self.clip;
        own.into_iter().chain([y]).find_map(|[ku, kv]| {
            let uv = [ku.mid().clamp(cu.lo, cu.hi), kv.mid().clamp(cv.lo, cv.hi)];
            let q = self.n.point_over(uv.map(Ivl::from), [Approach::Above; 2]);
            self.within_tol(q, [c.x, c.y, c.z])
                .then(|| Point2::new(uv[0], uv[1]))
        })
    }

    /// Whether every point of the box `a` lies within `tol` of every point of the box `b`:
    /// the square of their difference's enclosure at most `tol` squared, rounded outward.
    fn within_tol(&self, a: [Ivl; 3], b: [Ivl; 3]) -> bool {
        let [ax, ay, az] = a;
        let [bx, by, bz] = b;
        let (x, y, z) = (ax - bx, ay - by, az - bz);
        let tol = Ivl::from(self.tol);
        (x * x + y * y + z * z).hi <= (tol * tol).lo
    }

    /// Whether the feet `k` lie wholly past a side of `grown` (the extent with its sides'
    /// coincidence) that is no seam, as [`Self::past_side`] reads a side.
    fn past_wholly(&self, k: &[Ivl; 2], grown: &[Ivl; 2]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        (0..2).any(|a| {
            let (Some(x), Some(g), Some(c), Some(e)) =
                (k.get(a), grown.get(a), self.clip.get(a), ends.get(a))
            else {
                return false;
            };
            let seam = self.seams.get(a).copied().flatten().is_some();
            (x.hi < g.lo && !(seam && c.lo <= e.min()))
                || (x.lo > g.hi && !(seam && c.hi >= e.max()))
        })
    }

    /// Whether the feet `k` reach past a side of `grown` (the extent with its sides'
    /// coincidence) that is no seam: past a side where the surface closes on itself
    /// ([`Self::seams`], the clip's side on the domain's end) the feet are on the surface
    /// across the seam, and the curve has not left it.
    fn past_side(&self, k: &[Ivl; 2], grown: &[Ivl; 2]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        (0..2).any(|a| {
            let (Some(x), Some(g), Some(c), Some(e)) =
                (k.get(a), grown.get(a), self.clip.get(a), ends.get(a))
            else {
                return false;
            };
            let seam = self.seams.get(a).copied().flatten().is_some();
            (x.lo < g.lo && !(seam && c.lo <= e.min()))
                || (x.hi > g.hi && !(seam && c.hi >= e.max()))
        })
    }

    /// Every unsure piece ([`Search::unsure`]: dropped past a side, not proved farther than
    /// `tol` from the face) is reached by a run, itself or through unsure pieces touching it:
    /// there it is where the run ends, between where `|delta|` plus the reach past the side
    /// reads it within `tol` and where the distance is proved past `tol`. One no run reaches
    /// may be within `tol` of the face where the answer would read none: undecided (row
    /// PF2739). A closed curve's pieces are also tried a turn either way.
    fn unsure_reached(&self, runs: &[Vec<Stretch>]) -> Result<(), Halt> {
        if self.unsure.is_empty() {
            return Ok(());
        }
        let touch = |x: f64| TOUCH_REL * (x.abs() + 1.0);
        let spans: Vec<Ivl> = runs
            .iter()
            .map(|run| {
                let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
                let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
                Ivl::new(lo - touch(lo), hi + touch(hi))
            })
            .collect();
        let turns: &[f64] = if self.closed {
            &[0.0, TAU, -TAU]
        } else {
            &[0.0]
        };
        let reached = |g: Ivl| {
            turns
                .iter()
                .any(|&d| spans.iter().any(|s| g.lo + d <= s.hi && g.hi + d >= s.lo))
        };
        let mut unsure = self.unsure.clone();
        unsure.sort_by(|a, b| a.lo.total_cmp(&b.lo));
        let mut groups: Vec<Ivl> = Vec::new();
        for u in unsure {
            match groups.last_mut() {
                Some(g) if u.lo <= g.hi + touch(g.hi) => *g = g.hull(u),
                _ => groups.push(u),
            }
        }
        match groups.into_iter().find(|&g| !reached(g)) {
            Some(g) => Err(Halt::Undecided(g.mid())),
            None => Ok(()),
        }
    }

    /// Whether a run whose low (`at_lo`) or high end is `bound` goes on past a side of the
    /// extent there: a piece of `t` whose feet lie wholly past the side ([`Search::exits`])
    /// starts (or ends) where the run ends. A run whose feet lie on the side line within its
    /// coincidence and that ends because the curve turns away from the surface touches none:
    /// an arc tangent to a wall along its bottom edge line is one touch, not an overlap about
    /// it (row PF2048). A closed curve's run read across its start is also tried a turn back.
    fn exits_at(&self, bound: f64, at_lo: bool) -> bool {
        let touch = TOUCH_REL * (bound.abs() + 1.0);
        let meets_end = |b: f64| {
            self.exits.iter().any(|e| {
                let end = if at_lo { e.hi } else { e.lo };
                (end - b).abs() <= touch || (e.lo <= b && b <= e.hi)
            })
        };
        meets_end(bound) || (self.closed && meets_end(bound - TAU))
    }

    /// The proved sign of `delta` (whether it is positive) just past a run's low (`at_lo`) or
    /// high end `bound`: the pieces of [`Search::signs`] that end (or start) where the run
    /// ends, or hold its end. `None` where there is none or they disagree. A closed curve's
    /// run read across its start is also tried a turn back. A run whose feet lie on a side
    /// line has `delta` of one sign past both ends where the curve touches the surface along
    /// the edge line, and of opposite signs where it crosses it there at a small angle
    /// (row PF2048).
    fn sign_past(&self, bound: f64, at_lo: bool) -> Option<bool> {
        let touch = TOUCH_REL * (bound.abs() + 1.0);
        let mut found = None;
        for b in [bound, bound - TAU] {
            if b != bound && !self.closed {
                continue;
            }
            for &(e, positive) in &self.signs {
                let end = if at_lo { e.hi } else { e.lo };
                if (end - b).abs() <= touch || (e.lo <= b && b <= e.hi) {
                    if found.is_some_and(|f| f != positive) {
                        return None;
                    }
                    found = Some(positive);
                }
            }
        }
        found
    }

    /// Whether a run that reaches the curve's ends or the extent's edge on both sides is no
    /// overlap but the stretch within `tol` about one crossing: it has no turning piece (every
    /// piece is monotone in `delta`), and Krawczyk proved one root inside it, unique in its
    /// region ([`Search::take_root`]; one found again on a neighbouring patch is the same
    /// point within `tol`). A curve that starts on a face's edge and crosses the surface there
    /// has such a run: the stretch about the crossing reaches the curve's end on one side
    /// and the edge on the other. It is read as the crossing, as the pin's intersector,
    /// which works by tolerance, gives one point there. A run that lies along the surface has
    /// a turning piece and stays an overlap.
    fn only_a_crossing(
        &self,
        run: &[Stretch],
        roots: &[Root],
        inside: impl Fn(f64) -> bool,
    ) -> bool {
        if run.iter().any(|s| s.turning) {
            return false;
        }
        let mut found = roots
            .iter()
            .filter(|r| inside(r.t))
            .map(|r| self.c.point(r.t));
        let Some(first) = found.next() else {
            return false;
        };
        found.all(|p| p.distance(first) <= self.tol)
    }

    /// The tangent of a run at its nearest possible turning point: `delta'` bisected by sign
    /// over the stretch where its ends' signs differ, else the stretch's middle.
    fn tangent(
        &self,
        best: &Stretch,
        budget: &mut Budget,
    ) -> Result<Option<CurveSurfaceHit>, Halt> {
        let wrap = |t: f64| if t > self.range.hi { t - TAU } else { t };
        let (lo, hi) = (wrap(best.lo), wrap(best.hi).max(wrap(best.lo)));
        let slope = |t: f64, uv: [f64; 2]| -> Option<(f64, [f64; 2])> {
            let foot = self.float_foot(t, uv)?;
            let (n, _) = self.float_normal(foot)?;
            let d = self.c.jet::<1>(t, Approach::Above);
            let [dc] = d.d;
            Some((n.dot(dc), foot))
        };
        let start = [best.uv.x, best.uv.y];
        let mut t = wrap(best.at);
        let mut uv = start;
        if let (Some((sa, ua)), Some((sb, _))) = (slope(lo, start), slope(hi, start))
            && sa != 0.0
            && sb != 0.0
            && (sa > 0.0) != (sb > 0.0)
        {
            let (mut a, mut b) = (lo, hi);
            uv = ua;
            for _ in 0..BISECTIONS {
                let m = 0.5 * (a + b);
                if !(m > a && m < b) {
                    break;
                }
                self.tick(budget)?;
                let Some((sm, um)) = slope(m, uv) else { break };
                uv = um;
                if (sm > 0.0) == (sa > 0.0) {
                    a = m;
                } else {
                    b = m;
                }
            }
            t = 0.5 * (a + b);
        }
        let foot = self.float_foot(t, uv).unwrap_or(uv);
        Ok(self.point_hit(t, Point2::new(foot[0], foot[1]), Contact::Tangent))
    }

    /// The surface's normal (unnormalised, then unit) at `uv`, in floating point.
    fn float_normal(&self, uv: [f64; 2]) -> Option<(Vec3, Vec3)> {
        let j = self.n.jet::<1>(uv, [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        let nn = p(1, 0)?.cross(p(0, 1)?);
        let len = nn.length();
        (len > 0.0 && len.is_finite()).then(|| (nn * (1.0 / len), nn))
    }

    /// The foot of the curve's point at `t` from `uv`, by Newton in floating point on the
    /// surface itself, clamped to the extent.
    fn float_foot(&self, t: f64, uv: [f64; 2]) -> Option<[f64; 2]> {
        let q = self.c.point(t);
        let [cu, cv] = self.clip;
        let mut uv = uv;
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let j = self.n.jet::<2>(uv, [Approach::Above; 2]).ok()?;
            let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
            let (s, su, sv) = (p(0, 0)?, p(1, 0)?, p(0, 1)?);
            let (suu, suv, svv) = (p(2, 0)?, p(1, 1)?, p(0, 2)?);
            let r = s - q.to_vec();
            let (g0, g1) = (r.dot(su), r.dot(sv));
            let (a, b, c) = (
                su.dot(su) + r.dot(suu),
                su.dot(sv) + r.dot(suv),
                sv.dot(sv) + r.dot(svv),
            );
            let det = a * c - b * b;
            if !(det.is_finite() && det != 0.0) {
                break;
            }
            let (du, dv) = ((c * g0 - b * g1) / det, (a * g1 - b * g0) / det);
            let next = [
                (uv[0] - du).clamp(cu.lo, cu.hi),
                (uv[1] - dv).clamp(cv.lo, cv.hi),
            ];
            let step = (next[0] - uv[0]).abs().max((next[1] - uv[1]).abs());
            uv = next;
            if step.partial_cmp(&(4.0 * f64::EPSILON * (1.0 + uv[0].abs().max(uv[1].abs()))))
                != Some(Ordering::Greater)
            {
                break;
            }
        }
        (uv[0].is_finite() && uv[1].is_finite()).then_some(uv)
    }

    /// The hit at `t` with its foot `uv`, `None` where the foot is outside the extent past
    /// rounding (else clamped into it); a closed curve's `t` back in its turn.
    fn point_hit(&self, t: f64, uv: Point2, contact: Contact) -> Option<CurveSurfaceHit> {
        let [cu, cv] = self.clip;
        let slack = |i: Ivl| 1e-9 * (1.0 + i.lo.abs().max(i.hi.abs()));
        let (su, sv) = (slack(cu), slack(cv));
        if uv.x < cu.lo - su || uv.x > cu.hi + su || uv.y < cv.lo - sv || uv.y > cv.hi + sv {
            return None;
        }
        let uv = Point2::new(uv.x.clamp(cu.lo, cu.hi), uv.y.clamp(cv.lo, cv.hi));
        let t = if self.closed && t >= self.range.hi {
            t - TAU
        } else {
            t
        };
        let t = t.clamp(self.ce.min(), self.ce.max());
        Some(CurveSurfaceHit::Point {
            t,
            uv,
            point: self.c.point(t),
            contact,
        })
    }
}

/// For `u` then `v`, the domain's width where the net closes on itself across that direction:
/// its knots clamped at both ends and its first and last rows (columns for `v`) of control
/// points and weights the same numbers, so the surface along the domain's first side is the
/// one along its last, point for point at the same other parameter. `None` otherwise.
fn seam_periods(n: &NurbsSurface<3>) -> [Option<f64>; 2] {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let same = |a: (usize, usize), b: (usize, usize)| {
        net.get(a.0, a.1) == net.get(b.0, b.1)
            && n.weights().map(|w| w.get(a.0, a.1)) == n.weights().map(|w| w.get(b.0, b.1))
    };
    let d = n.domain();
    [
        (ParamAxis::U, d.x_interval()),
        (ParamAxis::V, d.y_interval()),
    ]
    .map(|(axis, span)| {
        let knots = n.knots(axis);
        let degree = n.degree(axis);
        let clamped = clamped_at(knots, degree, false) && clamped_at(knots, degree, true);
        let closed = rows > 1
            && cols > 1
            && match axis {
                ParamAxis::U => (0..cols).all(|j| same((0, j), (rows - 1, j))),
                ParamAxis::V => (0..rows).all(|i| same((i, 0), (i, cols - 1))),
            };
        (clamped && closed).then(|| span.max() - span.min())
    })
}

impl Search<'_> {
    /// `uv` moved by a period across a seam ([`Self::seams`]) where it lies past one side of
    /// the clip in a closed direction and the move brings it nearer the clip, then clamped
    /// into the clip in that direction: the same point of the surface but for the gap the
    /// clamp makes, which the caller measures. `None` where no direction moves.
    fn across_seam(&self, uv: Point2) -> Option<Point2> {
        let mut out = [uv.x, uv.y];
        let mut moved = false;
        for ((x, clip), period) in out.iter_mut().zip(self.clip).zip(self.seams) {
            let Some(period) = period else { continue };
            if clip.lo <= *x && *x <= clip.hi {
                continue;
            }
            let gap = |y: f64| (clip.lo - y).max(y - clip.hi);
            let best = [*x - period, *x + period]
                .into_iter()
                .filter(|&y| gap(y) < gap(*x))
                .min_by(|a, b| gap(*a).total_cmp(&gap(*b)));
            if let Some(y) = best {
                *x = y.clamp(clip.lo, clip.hi);
                moved = true;
            }
        }
        moved.then(|| Point2::new(out[0], out[1]))
    }
}

/// The sides of `n` that are exactly one point: the axis each is fixed on, its parameter and
/// the point.
fn poles(n: &NurbsSurface<3>) -> Vec<(ParamAxis, f64, Point3)> {
    let d = n.domain();
    Boundary::ALL
        .into_iter()
        .filter(|&side| n.boundary_collapsed(side, 0.0).unwrap_or(false))
        .filter_map(|side| {
            let (axis, at, corner) = match side {
                Boundary::UMin => (ParamAxis::U, d.x_min(), [d.x_min(), d.y_min()]),
                Boundary::UMax => (ParamAxis::U, d.x_max(), [d.x_max(), d.y_min()]),
                Boundary::VMin => (ParamAxis::V, d.y_min(), [d.x_min(), d.y_min()]),
                Boundary::VMax => (ParamAxis::V, d.y_max(), [d.x_min(), d.y_max()]),
            };
            let [x, y, z] = n.point(corner, [Approach::Above; 2]).ok()?;
            Some((axis, at, Point3::new(x, y, z)))
        })
        .collect()
}

/// The hits' order: `t`, then `u`, then `v` (an overlap before a point at its start).
fn order(a: &CurveSurfaceHit, b: &CurveSurfaceHit) -> Ordering {
    let key = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, uv, .. } => (*t, 1, uv.x, uv.y),
        CurveSurfaceHit::Overlap { t } => (t.min(), 0, f64::NEG_INFINITY, f64::NEG_INFINITY),
    };
    let (ka, kb) = (key(a), key(b));
    ka.0.total_cmp(&kb.0)
        .then(ka.1.cmp(&kb.1))
        .then(ka.2.total_cmp(&kb.2))
        .then(ka.3.total_cmp(&kb.3))
}

/// Drops a point within `tol` of an earlier point (a knot line's, the seam's, the next
/// patch's grown box's copy of it), keeping the first in order; a tangent wins over a
/// crossing at the same place.
fn dedup(hits: &mut Vec<CurveSurfaceHit>, tol: f64) {
    let mut out: Vec<CurveSurfaceHit> = Vec::with_capacity(hits.len());
    for h in hits.drain(..) {
        if let CurveSurfaceHit::Point { point, contact, .. } = h {
            let near = out.iter_mut().find(|o| {
                matches!(o, CurveSurfaceHit::Point { point: p, .. } if (*p - point).length() <= tol)
            });
            if let Some(CurveSurfaceHit::Point { contact: c, .. }) = near {
                if contact == Contact::Tangent {
                    *c = Contact::Tangent;
                }
                continue;
            }
        }
        out.push(h);
    }
    *hits = out;
}

/// A balanced tree over the patches' boxes, in their order.
fn tree(boxes: &[Extent3d]) -> Option<SplitTree<Item>> {
    fn build(
        t: &mut SplitTree<Item>,
        boxes: &[Extent3d],
        lo: usize,
        hi: usize,
    ) -> Option<(NodeId, Extent3d)> {
        if hi - lo == 1 {
            let b = *boxes.get(lo)?;
            return Some((t.leaf(b, Item { job: lo })?, b));
        }
        let mid = lo + (hi - lo) / 2;
        let (a, ba) = build(t, boxes, lo, mid)?;
        let (b, bb) = build(t, boxes, mid, hi)?;
        let bbox = ba.union(bb);
        Some((t.split(bbox, Item { job: lo }, [a, b])?, bbox))
    }
    if boxes.is_empty() {
        return None;
    }
    let mut t = SplitTree::with_capacity(2 * boxes.len());
    build(&mut t, boxes, 0, boxes.len())?;
    Some(t)
}

impl BranchSolver<Item, NoObject, 1> for Search<'_> {
    type Error = Halt;

    fn local_solve(
        &mut self,
        branch: &Branch<'_, Item, 1>,
        _found: &mut Accumulator<NoObject>,
        budget: &mut Budget,
    ) -> Result<Next, SolveError<Halt>> {
        let [node] = branch.nodes();
        let job = *self
            .jobs
            .get(node.item().job)
            .ok_or(SolveError::Eval(Halt::Defect("a patch is missing")))?;
        self.search(&job, budget).map_err(SolveError::Eval)?;
        Ok(Next::Done)
    }

    fn may_contain(
        &mut self,
        branch: &Branch<'_, Item, 1>,
        _found: &Accumulator<NoObject>,
    ) -> Result<bool, SolveError<Halt>> {
        let [node] = branch.nodes();
        Ok(self.may_meet(node.bbox()))
    }

    fn split_choice(
        &self,
        _branch: &Branch<'_, Item, 1>,
        _found: &Accumulator<NoObject>,
    ) -> Result<Split, SolveError<Halt>> {
        Ok(Split {
            tree: 0,
            order: ChildOrder::Given,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A foot box proved over a box wider than `y` answers only inside `y` (rf2 ruling
    /// condition 3, [`Search::foot_at`]'s hull box): met with `y` where it overlaps, refused
    /// where it lies outside.
    #[test]
    fn a_foot_proved_over_a_wider_box_never_answers_outside_y() {
        let y = [Ivl::new(0.0, 1.0), Ivl::new(2.0, 3.0)];
        let inside = [Ivl::new(0.25, 0.5), Ivl::new(2.5, 2.75)];
        assert_eq!(held_in(inside, y), Some(inside));
        let across = [Ivl::new(0.75, 1.5), Ivl::new(1.5, 2.25)];
        assert_eq!(
            held_in(across, y),
            Some([Ivl::new(0.75, 1.0), Ivl::new(2.0, 2.25)])
        );
        let outside = [Ivl::new(1.25, 1.5), Ivl::new(2.5, 2.75)];
        assert_eq!(held_in(outside, y), None);
        let below = [Ivl::new(0.25, 0.5), Ivl::new(1.0, 1.5)];
        assert_eq!(held_in(below, y), None);
    }

    /// A quarter of the wall of a cylinder of radius 50 about `z`, 200 tall: `u` up it, `v`
    /// round it from `+x` to `+y`.
    fn quarter_wall() -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let (r, h) = (50.0, 200.0);
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for z in [0.0, h] {
            points.extend([[r, 0.0, z], [r, r, z], [0.0, r, z]]);
        }
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(2, 3, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(2, 3, points).unwrap(), Some(weights)).unwrap()
    }

    /// A root is tightened to the rounding from a start where Newton's second step is longer
    /// than its first (PF2709). From `(0.05, 0.08, 110)` on the quarter wall #15009's rule
    /// stops after one step at `t = 116.8` with `|F| = 0.34`; a ray through the seam of two
    /// bands of booleans case 1140 (top view) stopped so with `|F| = 1e-3`, and its root box
    /// came out microns long in `t`, up to 0.18 mm with a split by image (PF2708).
    #[test]
    fn a_root_is_tightened_from_a_start_whose_second_newton_step_is_longer() {
        use scx_curve::Line;
        let (r, n) = (50.0, quarter_wall());
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        // the root is `(0.25, 0, 100)`
        let c = Curve::Line(
            Line::new(Point3::new(r - 2.0, 0.0, -50.0), Vec3::new(0.02, 0.0, 1.0)).unwrap(),
        );
        let ce = Extent1d::new(0.0, 200.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
        let job = *search.jobs.first().unwrap();
        let point = |p: [f64; 3]| -> Result<Linearised<3>, Infallible> {
            Ok(search
                .system(&job, &p.map(Ivl::from))
                .map(|e| (e.f.map(Ivl::mid), mids(&e.columns))))
        };
        let start = [0.05, 0.08, 110.0];
        let short = newton(start, point).unwrap().unwrap();
        assert!((short[2] - 100.0).abs() > 10.0, "{short:?}");
        let x = [
            Ivl::new(0.0, 0.5),
            Ivl::new(-0.1, 0.2),
            Ivl::new(50.0, 150.0),
        ];
        let [u, v, t] = search.tighten(&job, start, &x).unwrap();
        assert!(t.lo <= 100.0 && 100.0 <= t.hi, "{t:?}");
        assert!(t.hi - t.lo < 1e-9, "{t:?}");
        assert!(u.lo <= 0.25 && 0.25 <= u.hi && u.hi - u.lo < 1e-11, "{u:?}");
        assert!(v.hi - v.lo < 1e-11, "{v:?}");
    }

    /// A root Krawczyk proved in a box that straddles a side of the clip is taken on the
    /// clip, wherever the box's middle falls: a ray up a lofted tube crossing the seam
    /// between two bands (booleans case 1140, top view) got a root box a few `1e-5` wide
    /// about the seam from each band, its middle a rounding past each band's side, and both
    /// bands dropped it, so a hidden seam was drawn visible.
    #[test]
    fn a_root_straddling_a_side_of_the_clip_is_taken_on_it() {
        use scx_curve::Line;
        let (r, n) = (50.0, quarter_wall());
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        // up through the side `v = 0` at height 50, leaning out across the wall: the root
        // is `(0.25, 0, 100)`
        let c = Curve::Line(
            Line::new(Point3::new(r - 2.0, 0.0, -50.0), Vec3::new(0.02, 0.0, 1.0)).unwrap(),
        );
        let ce = Extent1d::new(0.0, 200.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let mut search = Search::new(&c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
        let job = *search.jobs.first().unwrap();
        let [ju, jv] = job.clip;
        let start = [ju, jv, Ivl::new(0.0, 200.0)];
        // its middle at `v = -1e-6`, past the side
        let root = [
            Ivl::new(0.25 - 1e-5, 0.25 + 1e-5),
            Ivl::new(-3e-5, 2.8e-5),
            Ivl::new(99.9, 100.1),
        ];
        search.take_root(&job, &start, &root, &grow(&root));
        let hits = search.answer(&mut Budget::new(1_000)).unwrap();
        let [CurveSurfaceHit::Point { t, uv, .. }] = hits.as_slice() else {
            panic!("{hits:?}");
        };
        assert!((t - 100.0).abs() < 1e-9, "{t}");
        assert_eq!(uv.y, 0.0);
    }

    /// The box is cut across the side whose image is widest, whatever the sides' widths: a
    /// ray millimetres long in `t` beside a band whose parameter sides are fractions of one
    /// is cut across the band where the band is wider in space (booleans case 1140, top
    /// view; PF2708). Sides of no positive image are weighed by their widths.
    #[test]
    fn a_box_is_cut_across_its_widest_image() {
        let x = [
            Ivl::new(0.0, 0.5),
            Ivl::new(0.0, 0.25),
            Ivl::new(0.0, 100.0),
        ];
        // `u`'s image 300 mm, `t`'s 100: `u` is cut, though `t` is 200 times as wide
        let [lo, hi] = halve(&x, &[300.0, 10.0, 100.0]).unwrap();
        assert_eq!((lo[0], hi[0]), (Ivl::new(0.0, 0.25), Ivl::new(0.25, 0.5)));
        assert_eq!((lo[2], hi[2]), (x[2], x[2]));
        // no image anywhere: the widest side
        let [lo, _] = halve(&x, &[0.0, f64::NAN, 0.0]).unwrap();
        assert_eq!(lo[2], Ivl::new(0.0, 50.0));
    }

    /// A box's side is cut to the image its feet are proved at: the screwed disc's wall at the
    /// ridge in the 23570 case (bottom wall), `|S_v|` 0.041 turning at up to `|S_vv|` 34.5,
    /// turns its `v` tangent by its own length over an image of 4.9e-5, so its feet are proved
    /// below 6.1e-6, under a floor of 1.33e-5 (PF2708); a plane's never turns.
    #[test]
    fn a_turning_side_is_cut_below_the_floor() {
        let g = feet_target(0.041 * 0.041, 34.5);
        assert!(g > 6.0e-6 && g < 6.1e-6, "{g}");
        assert_eq!(feet_target(1.0, 0.0), f64::INFINITY);
        assert_eq!(feet_target(0.0, 0.0), 0.0);
    }

    /// A root proved in a box that holds an end of the curve or a side of the clip is taken
    /// there, the lower end first, and elsewhere where its middle falls: the rod run into a
    /// round thread met the screw wall at the rod seam's start, `t = 0`, in a root box
    /// `[-1.45e-12, 1.47e-12]` whose middle fell either side of it by rounding (PF2708).
    #[test]
    fn a_root_holding_an_end_is_taken_on_it() {
        let side = Ivl::new(0.0, 1.0);
        assert_eq!(on_end(Ivl::new(-1.45e-12, 1.47e-12), side), Some(0.0));
        assert_eq!(on_end(Ivl::new(1.0 - 1e-12, 1.0 + 1e-12), side), Some(1.0));
        assert_eq!(on_end(Ivl::new(-0.5, 1.5), side), Some(0.0));
        assert_eq!(on_end(Ivl::new(0.25, 0.5), side), None);
    }

    /// A net is closed across a direction only where its knots are clamped at both ends and
    /// its first and last rows (columns) are the same numbers, weights too (PF1280): a
    /// triangle tube of degree 1 closes across `u`, not across `v`; moving one point of its
    /// last row, or one weight, opens it, and so does an unclamped knot vector under the same
    /// rows.
    #[test]
    fn a_seam_needs_the_same_first_and_last_rows() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [1.0, 0.0]];
        let clamped = vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
        let tube = |nudge: f64, weight: f64, ku: Vec<f64>| {
            let mut points = Vec::new();
            for (i, [x, y]) in ring.iter().enumerate() {
                for z in [0.0, 1.0] {
                    let x = if i == 3 && z > 0.0 { x + nudge } else { *x };
                    points.push([x, *y, z]);
                }
            }
            let mut weights = vec![1.0; 8];
            weights[7] = weight;
            NurbsSurface::new(
                KnotVector::new(1, ku).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, points).unwrap(),
                Some(Net::new(4, 2, weights).unwrap()),
            )
            .unwrap()
        };
        assert_eq!(
            seam_periods(&tube(0.0, 1.0, clamped.clone())),
            [Some(3.0), None]
        );
        // the knots clamped, the rows not the same
        assert_eq!(
            seam_periods(&tube(1e-12, 1.0, clamped.clone())),
            [None, None]
        );
        assert_eq!(seam_periods(&tube(0.0, 2.0, clamped)), [None, None]);
        // the rows the same, the knots not clamped (a uniform, periodic-style vector)
        let uniform = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(seam_periods(&tube(0.0, 1.0, uniform)), [None, None]);
    }
}
