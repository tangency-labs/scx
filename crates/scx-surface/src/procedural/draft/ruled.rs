// Written for solidcorex. Apache-2.0.
//! The ruled net of a drafted wall whose generator is a polynomial B-spline in a plane square
//! to its direction (row `PF2469`): the pin's taper wall, ruled between the generator's
//! offsets (`primitive_creation/p2/taper.rs` `taper`, which offsets the profile at
//! `approx_tol = 0.001 * tolerance` and rules each wall between the generator and its offset,
//! `p3/ruled.rs` `ruled_wall_from_offset`).
//!
//! **Why it is exact in `v`.** For such a generator the wall's section at height `v` is the
//! generator's planar offset by `t v` to its left, raised by `v` (module docs of
//! [`super`]); at one `u` the definition is affine in `v`. So is a net linear in `v` between
//! two rows at the heights `h0`, `h1` on one knot vector: at every `(u, v)` the net and the
//! definition are the same convex combination of their rows at `u`, and the net is within the
//! larger of the two rows' distances from the exact sections at the same `u`. Nothing in `v`
//! is fitted.
//!
//! **Its rows.** Each row is worked in the plane's own coordinates
//! ([`scx_curve::plane_axes`], as [`OffsetMethod::Hermite`](scx_curve::OffsetMethod) works):
//! at a height where the offset is zero, the generator itself; elsewhere its offset by
//! `-t h` (left), fitted by the Hermite pieces alone ([`offset_hermite::fit_dense`]: no
//! refit, so the refit's second budget, the pin's retry `RD80`, is never taken and nothing is
//! owed). The two rows are written on one knot vector, the union of theirs at the higher
//! degree ([`NurbsCurve::embed`], exact operators). A row so rewritten is proved again
//! against its exact section ([`offset_hermite::proved`], or, for the generator, against its
//! own pieces raised to the degree), so the rewrite's rounding is in its bound.
//!
//! **The bound** is the larger row bound, plus how far the generator's control points stand
//! off the plane through its first one (the exact section keeps each point's height; a row is
//! set at one), plus [`REF_OPS`] roundings of the reach for the reference rows and the lift
//! back, as the walled net counts its own (`blend/net/walled.rs`).
//!
//! **Routing** ([`generator`]) is decided from the definition alone, before anything is
//! fitted: a polynomial NURBS generator of degree at most the fit's, its control points within
//! rounding of one plane square to the direction. Every other wall is fitted in two
//! directions ([`super::fit_over`]). A wall whose fold check is clear is fitted up to its fold
//! ([`Regular::Known`], row `PF7924`), but for the last stretch, where its row is not proved to turn
//! as gently, and run as fast, as the body check asks of an edge ([`ProceduralError::TightRow`]). A row with no proved fit
//! (too many spans, a fit not proved, an offset within [`offset_hermite::MIN_SPEED_RATIO`] of a fold where the fold check is
//! undecided) is refused by name, [`ProceduralError::DraftRow`]; nothing falls back to the
//! two-direction fit.

use std::sync::Arc;

use scx_curve::offset_hermite::{self, Piece, Regular};
use scx_curve::{
    BOUNDED_SCALE_PARTS, Curve, CurveError, OffsetError, bounded_radius_tol, plane_axes,
};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs::bezier::elevate;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::super::base::mapped_net;
use super::super::{ProceduralError, Shape};
use super::{DraftWall, Fold, pay};
use crate::SurfaceError;
use crate::approximate::Ended;

/// The roundings of the reach in one reference point and the lift back (module docs): the
/// generator's Bezier pieces (knot insertion, about `3 p` for degree `p` up to 5, so 15), a
/// piece's restriction to a span (two de Casteljau splits, `2 p`, so 10), its elevation (3),
/// the frame's two dot products (4), and the lift `o + x ex + y ey + h k` (6): the walled net's
/// count (`REF_OPS` there) with the lift in place of the weight's division.
const REF_OPS: usize = 38;

/// The generator of a wall that is ruled (module docs, "Routing"): `Some` for a polynomial
/// NURBS generator of degree at most [`offset_hermite::FIT_DEGREE`] whose control points lie
/// within their rounding of the plane square to `up` through the first one.
pub(super) fn generator(wall: &DraftWall) -> Option<&Arc<NurbsCurve<3>>> {
    let Shape::Nurbs(g) = &wall.profile.shape else {
        return None;
    };
    if !polynomial(g) {
        return None;
    }
    let k = wall.up.as_vec();
    let pts = g.points();
    let &[x0, y0, z0] = pts.first()?;
    let o = Vec3::new(x0, y0, z0);
    let reach = pts.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    let off = pts
        .iter()
        .map(|&[x, y, z]| (Vec3::new(x, y, z) - o).dot(k).abs())
        .fold(0.0_f64, f64::max);
    (off <= point_rounding(g.degree(), reach)).then_some(g)
}

/// A polynomial B-spline of degree at most [`offset_hermite::FIT_DEGREE`]: the generators
/// whose walls are ruled, where they lie in a plane square to the direction ([`generator`]).
pub(super) fn polynomial(g: &NurbsCurve<3>) -> bool {
    g.weights().is_none() && g.degree() <= offset_hermite::FIT_DEGREE
}

/// The ruled net of `wall` over the box `over` of its parameters (inside its range and
/// heights), its rows fitted within `within` (module docs): the net, its certified bound and
/// [`Ended::Within`]. Within `budget` ([`pay`]): one for each piece a row's fit tries and each span
/// or half a turn proof reads, and one for each number of a curve or a net before it is walked.
/// A knot inserted into a row takes the row's degree and one ([`NurbsCurve::embed_paid`]).
/// `stop` is asked at each of these and before each span of a row is proved.
///
/// # Errors
///
/// [`ProceduralError::Fit`] of kind `Exhausted` or `Cancelled` where these end it;
/// [`ProceduralError::DraftRow`] for a row with no proved fit within `within` (or `within`
/// not above the rows' rounding); [`ProceduralError::TightRow`] for a row close to its fold and
/// not proved to turn gently enough ([`holds_shape`]); [`ProceduralError::Net`] and [`ProceduralError::NotFinite`]
/// for a net that cannot be built or placed.
pub(super) fn fit(
    wall: &DraftWall,
    g: &NurbsCurve<3>,
    over: Extent2d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    let row_err = |e: CurveError| ProceduralError::DraftRow(e);
    let refused = |r| row_err(OffsetError::Hermite(r).into());
    let mut pay = |n: usize| pay(budget, stop, n);
    let size = g.knots().len() + g.points().len();
    // the generator cut to the box, and laid in the plane
    pay(2 * size)?;
    let (u, v) = (over.x_interval(), over.y_interval());
    let form = Curve::Nurbs(Arc::new(g.clone()))
        .nurbs_form(u)
        .map_err(row_err)?;
    let curve = form.curve.as_ref();
    let k = wall.up.as_vec();
    let [ex, ey] = plane_axes(wall.up).ok_or(ProceduralError::ZeroDirection)?;
    let &[x0, y0, z0] = curve
        .points()
        .first()
        .ok_or_else(|| refused(offset_hermite::Refusal::Profile))?;
    let o = Vec3::new(x0, y0, z0);
    let (h0, h1) = (v.min(), v.max());
    let mut off = 0.0_f64;
    let flat: Vec<[f64; 2]> = curve
        .points()
        .iter()
        .map(|&[x, y, z]| {
            let r = Vec3::new(x, y, z) - o;
            off = off.max(r.dot(k).abs());
            [r.dot(ex), r.dot(ey)]
        })
        .collect();
    let distances = [-wall.slope * h0, -wall.slope * h1];
    let reach = flat.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()))
        + distances.iter().fold(0.0_f64, |m, d| m.max(d.abs()))
        + o.x.abs().max(o.y.abs()).max(o.z.abs())
        + h0.abs().max(h1.abs());
    let rounding = off + gamma(REF_OPS) * reach;
    let aim = within - rounding;
    if !(within.is_finite() && aim > 0.0) {
        return Err(row_err(OffsetError::Accuracy { within, rounding }.into()));
    }
    let plane =
        NurbsCurve::new(curve.knot_vector().clone(), flat, None).map_err(|e| row_err(e.into()))?;
    let pieces = offset_hermite::pieces_paid(&plane, &mut pay)?
        .ok_or_else(|| refused(offset_hermite::Refusal::Profile))?;
    // the wall's own fold check has every section's offset regular, however near its fold
    let known = match wall.fold {
        Fold::Clear => Regular::Known,
        Fold::Undecided { .. } => Regular::Prove,
    };
    // each row and its proved bound (the generator itself: 0)
    let mut rows: Vec<(NurbsCurve<2>, f64)> = Vec::with_capacity(2);
    for &d in &distances {
        if d == 0.0 {
            rows.push((plane.clone(), 0.0));
            continue;
        }
        let fit = offset_hermite::fit_dense(&pieces, d, aim, known, &mut pay)?.map_err(refused)?;
        rows.push((fit.curve, fit.bound));
    }
    let written = rows.iter().map(|(r, _)| r.knots().len()).sum();
    pay(written)?;
    let knots = union(rows.iter().map(|(r, _)| r)).map_err(|e| row_err(e.into()))?;
    // A wall that closes over its whole range has each row's end points closed
    // ([`closed_row`]), proved again as built.
    let closing = wall.closes && u == wall.profile.range;
    let mut bound = 0.0_f64;
    let mut laid = Vec::with_capacity(2);
    for ((row, b), &d) in rows.into_iter().zip(&distances) {
        if *row.knot_vector() == knots && !closing {
            bound = bound.max(b);
            laid.push(row);
            continue;
        }
        let mut on = row
            .embed_paid(&knots, &mut pay)?
            .map_err(|e| row_err(e.into()))?;
        if closing {
            on = closed_row(&on).ok_or_else(|| refused(offset_hermite::Refusal::Profile))?;
        }
        let b = if d == 0.0 {
            generator_gap(&pieces, &on, &mut pay)?
        } else {
            offset_hermite::proved_paid(&pieces, &on, d, aim, known, &mut pay)?
        }
        .ok_or_else(|| refused(offset_hermite::Refusal::NotProved))?;
        bound = bound.max(b);
        laid.push(on);
    }
    let bound = bound + rounding;
    if bound.is_nan() || bound > within {
        return Err(refused(offset_hermite::Refusal::NotProved));
    }
    // the turn proofs of its rows share one balance of their own, and each read is paid as well
    let mut left = offset_hermite::MAX_TURN_WORK;
    for ((row, &d), h) in laid.iter().zip(&distances).zip([h0, h1]) {
        if known != Regular::Known || d == 0.0 {
            continue;
        }
        let mut ended = None;
        let mut more = || {
            let read = offset_hermite::take_one(&mut left);
            read && pay(1).map_err(|e| ended = Some(e)).is_ok()
        };
        let near = offset_hermite::near_fold(&plane, d, &mut more);
        if let Some(e) = ended {
            // what ended the proof tells nothing of the row
            return Err(e);
        }
        if !near {
            continue;
        }
        pay(row.points().len())?;
        let mut more = || {
            let read = offset_hermite::take_one(&mut left);
            read && pay(1).map_err(|e| ended = Some(e)).is_ok()
        };
        let held = holds_shape(row, h, &mut more);
        ended.map_or(held, Err)?;
    }
    let [lo, hi] = laid.as_slice() else {
        return Err(refused(offset_hermite::Refusal::Profile));
    };
    let lift = |&[x, y]: &[f64; 2], h: f64| {
        let q = o + ex * x + ey * y + k * h;
        [q.x, q.y, q.z]
    };
    pay(2 * lo.points().len())?;
    let mut pts = Vec::with_capacity(2 * lo.points().len());
    for (p, q) in lo.points().iter().zip(hi.points()) {
        pts.push(lift(p, h0));
        pts.push(lift(q, h1));
    }
    let rows_n = lo.points().len();
    let vk = KnotVector::new(1, vec![h0, h0, h1, h1]).map_err(|e| row_err(e.into()))?;
    let net = Net::new(rows_n, 2, pts).map_err(ProceduralError::Net)?;
    let surface = NurbsSurface::new(knots, vk, net, None).map_err(ProceduralError::Net)?;
    if wall.place == Affine::IDENTITY {
        return Ok((surface, bound, Ended::Within));
    }
    pay(2 * rows_n)?;
    let (placed, grown) = mapped_net(&surface, bound, &wall.place).map_err(|e| match e {
        SurfaceError::Procedural(e) => e,
        SurfaceError::Nurbs(e) => ProceduralError::Net(e),
        _ => ProceduralError::NotFinite,
    })?;
    Ok((placed, grown, Ended::Within))
}

/// The directions [`across`] measures a row's points along, over the half turn.
const WIDTHS: u32 = 16;

/// At least the diameter of `points`, and at most `1 / cos(pi / 32) = 1.0049` of it: the widest they
/// are along [`WIDTHS`] directions, over the cosine of half the angle between two of them, which is
/// the most the diameter's own direction is off the nearest. The rounding of a width is counted
/// far over.
pub(super) fn across(points: &[[f64; 2]]) -> f64 {
    let Some(&[x0, y0]) = points.first() else {
        return 0.0;
    };
    let step = core::f64::consts::PI / f64::from(WIDTHS);
    let widest = (0..WIDTHS)
        .map(|i| {
            let (sin, cos) = scx_num::fmath::sin_cos(step * f64::from(i));
            let (lo, hi) = points
                .iter()
                .map(|&[x, y]| (x - x0) * cos + (y - y0) * sin)
                .fold((0.0_f64, 0.0_f64), |(lo, hi), w| (lo.min(w), hi.max(w)));
            hi - lo
        })
        .fold(0.0, f64::max);
    widest / scx_num::fmath::cos(0.5 * step) * (1.0 + offset_hermite::ROUNDING)
}

/// [`ProceduralError::TightRow`] unless `row`, the wall's at the height `h`, is proved to turn no
/// tighter and run no slower than the body check asks of an edge along it, or of that edge's
/// trim on a plane, wherever a rigid placement lays them. Tests 11 to 14 read a curve against the
/// diagonal of its box in the coordinates it is stored in. A planar set of diameter `D` is at
/// most `D |q|` wide along an axis, `q` the axis laid in its plane, and over three axes square to
/// each other the `|q|^2` add up to 2: the diagonal is at most `sqrt(2) D`.
///
/// The proof is of `row` as stored in its plane. That a placement keeps it holds in exact
/// arithmetic: the lifted and placed net is rounded after it, which its bound of distance counts
/// and no bound of its derivatives does.
///
/// Asked only of a row close to its fold ([`offset_hermite::near_fold`]), where the row's bound,
/// one of distance, says nothing of how it turns. `more` is asked before each read, as by
/// [`offset_hermite::turns_no_tighter`]: a row it ends the proof of is refused.
pub(super) fn holds_shape(
    row: &NurbsCurve<2>,
    h: f64,
    more: offset_hermite::More<'_>,
) -> Result<(), ProceduralError> {
    let size = 2f64.sqrt() * across(row.points());
    let len = row.domain().length();
    let least = bounded_radius_tol(size, len);
    let slowest = size / len / BOUNDED_SCALE_PARTS;
    if offset_hermite::turns_no_tighter(row, least, slowest, more) {
        Ok(())
    } else {
        Err(ProceduralError::TightRow { height: h, least })
    }
}

/// `row` closed across its two ends: its first and last control points moved to their mean,
/// so the net's two end rows meet (the pin's `drafted_extrusion`, which closes its offsets'
/// end points to their middle). The end derivatives are left as fitted: a seam that is only
/// tangent-continuous ([`DraftWall::closes`] accepts any positive factor between the end
/// legs) has end derivatives of different lengths, and matching them would move the row off
/// its exact section by far more than the fit's bound. `None` for a row of fewer than two
/// points.
fn closed_row(row: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    let mut points = row.points().to_vec();
    if points.len() < 2 {
        return None;
    }
    let (&[x0, y0], &[x1, y1]) = (points.first()?, points.last()?);
    let mid = [0.5 * (x0 + x1), 0.5 * (y0 + y1)];
    *points.first_mut()? = mid;
    *points.last_mut()? = mid;
    NurbsCurve::new(row.knot_vector().clone(), points, None).ok()
}

/// The knot vector holding each row's (all clamped, on one domain): the highest degree, each
/// breakpoint at the largest multiplicity a row needs there once raised to it (an end's
/// `degree + 1`).
fn union<'a>(
    rows: impl Iterator<Item = &'a NurbsCurve<2>> + Clone,
) -> Result<KnotVector, scx_nurbs::NurbsError> {
    let p = rows.clone().map(NurbsCurve::degree).max().unwrap_or(1);
    let mut mult: Vec<(f64, usize)> = Vec::new();
    for r in rows {
        let rise = p - r.degree();
        for (t, m) in r.knot_vector().breakpoints() {
            let m = if m > r.degree() { p + 1 } else { m + rise };
            mult.push((t, m));
        }
    }
    // a breakpoint of more than one row stands beside itself then
    mult.sort_by(|a, b| a.0.total_cmp(&b.0));
    mult.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 = kept.1.max(next.1);
        }
        same
    });
    let knots = mult
        .iter()
        .flat_map(|&(t, m)| core::iter::repeat_n(t, m))
        .collect();
    KnotVector::new(p, knots)
}

/// The proved gap of the generator written on more knots (`on`) from the generator's own
/// pieces: span by span, each piece cut to the span and raised to `on`'s degree, the largest
/// control point gap (both polynomial on the span, so their control points bound it). `None`
/// where the spans are not the pieces' cut. `pay` as [`offset_hermite::proved_paid`]'s.
fn generator_gap<E>(
    pieces: &[Piece],
    on: &NurbsCurve<2>,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<f64>, E> {
    let Some(stored) = offset_hermite::pieces_paid(on, pay)? else {
        return Ok(None);
    };
    let breaks: Vec<f64> = on.knot_vector().breakpoints().map(|(u, _)| u).collect();
    let cut = offset_hermite::split_at(pieces, &breaks);
    let Some(cut) = cut.filter(|c| c.len() == stored.len()) else {
        return Ok(None);
    };
    let apart = |s: &Piece, c: &Piece| -> Option<f64> {
        let up = s.cps.len().checked_sub(c.cps.len())?;
        let exact = if up == 0 {
            c.cps.clone()
        } else {
            elevate(&c.cps, up).ok()?
        };
        let gaps = s.cps.iter().zip(&exact);
        Some(gaps.fold(0.0_f64, |gap, (a, b)| {
            gap.max(scx_num::fmath::hypot(a[0] - b[0], a[1] - b[1]))
        }))
    };
    let mut gap = 0.0_f64;
    for (s, c) in stored.iter().zip(&cut) {
        pay(0)?;
        let Some(g) = apart(s, c) else {
            return Ok(None);
        };
        gap = gap.max(g);
    }
    Ok(gap.is_finite().then_some(gap))
}
