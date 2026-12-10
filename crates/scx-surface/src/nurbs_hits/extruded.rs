// Written for solidcorex. Apache-2.0.
//! A line parallel to the sweep direction of an extruded NURBS patch, answered in the
//! patch's cross-section (`PF1282`); a curve on the patch's profile (`PF1999`), and one
//! proved clear of it there (SD36).

use scx_curve::proximity::shared_basis_gap;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::intersect::CurveSurfaceHit;

/// Where the straight curve `c` over `ce`, parallel to the sweep direction of `n`
/// ([`NurbsSurface::extrusion_axis`]), lies on `n` over `clip`: one
/// [`CurveSurfaceHit::Overlap`] over the stretch beside the patch's ruling the line runs on,
/// or no hit where the line passes the patch by more than `tol`. `None` where the line is
/// not such a line or the distance does not decide (left to [`Search`](super::Search)).
///
/// The patch over `clip` is `S(s, w) = C(w) + s D`, `s` in `[0, 1]` linear in the sweep
/// parameter: `C` its first row (the net is degree 1 with two rows across the sweep, each pair
/// of one weight, one translation `D` for every pair). A line `L` whose two ends differ by a
/// vector within `drift` of a multiple of `D` (across it) is, at every point, within `drift`
/// in the plane across `D` of its start's projection `p`. The distance from a point to the
/// infinite cylinder `C(w) + s D` (any `s`) is the distance, in that plane, from its projection
/// to the projected profile `C'` (an affine map of `C`'s points, weights kept: exact for a
/// rational net). A net whose pairs' translations differ by rounding is within their spread
/// of such a cylinder ([`sweep`]), and `drift` holds that spread too. So:
///
/// - with `p` farther than `tol + drift` from `C'` (the certified foot,
///   [`Curve::invert_within`]), no point of the line is within `tol` of the patch: no hit;
/// - with `p` within `tol - drift` of `C'` at `w*`, every point of the line whose height along
///   `D` lies within the ruling `C(w*) + s D`, `s` in `[0, 1]`, is within `tol` of the patch: an
///   overlap over that stretch, read back onto `ce` by the line's height ([`at_height`]); none
///   where the stretch misses `ce`.
///
/// The ruling's heights are those of the profile at `w*` and `D` past it. Every point of the
/// profile is required at one height (its control points, which hold it in their hull, within
/// `tol` of one plane across `D`), so no other ruling reaches farther along the line than
/// `tol` past that stretch: the stretch's ends are good to the tolerance, as any overlap's
/// ends are.
///
/// An exact read up front, not a retry: the steps below the search take a line lying on a
/// patch's straight side only over all of `ce` ([`super::along_linear_boundary`]), and the
/// search grazes to the floor where such a line leaves the patch at its corner.
pub(super) fn along_extrusion(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, SurfaceError> {
    if c.as_line().is_none() || !(ce.min().is_finite() && ce.max().is_finite()) {
        return Ok(None);
    }
    let Some((axis, stray)) = sweep(n, tol) else {
        return Ok(None);
    };
    // Parallel to the sweep first: two evaluations decide most lines.
    let (p0, p1) = (c.point(ce.min()), c.point(ce.max()));
    let height = |q: Point3| q.to_vec().dot(axis);
    let across = |v: Vec3| v - axis * v.dot(axis);
    let drift = across(p1 - p0).length() + stray;
    if !(drift.is_finite() && drift < tol) {
        return Ok(None);
    }
    // The sweep runs along the parameter with two rows of points (`ruling_pairs`).
    let sweep = if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let Ok(patch) = n.restrict(clip) else {
        return Ok(None);
    };
    let ends = patch.domain();
    let (s0, s1) = match sweep {
        ParamAxis::U => (ends.x_min(), ends.x_max()),
        ParamAxis::V => (ends.y_min(), ends.y_max()),
    };
    let (Ok(base), Ok(top)) = (patch.iso(sweep, s0), patch.iso(sweep, s1)) else {
        return Ok(None);
    };
    // One height for the whole profile, within `tol`.
    let heights = base
        .points()
        .iter()
        .map(|&[x, y, z]| height(Point3::new(x, y, z)));
    let (lo, hi) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
        (lo.min(h), hi.max(h))
    });
    if hi - lo > tol || (hi - lo).is_nan() {
        return Ok(None);
    }
    // The profile projected along the axis onto the plane through `p0` across it.
    let flat: Vec<[f64; 3]> = base
        .points()
        .iter()
        .map(|&[x, y, z]| {
            let q = p0 + across(Point3::new(x, y, z) - p0);
            [q.x, q.y, q.z]
        })
        .collect();
    let Ok(profile) = NurbsCurve::new(
        base.knot_vector().clone(),
        flat,
        base.weights().map(<[f64]>::to_vec),
    ) else {
        return Ok(None);
    };
    let profile = Curve::Nurbs(profile.into());
    let foot = match profile.invert_within(p0, None, budget, stop) {
        Ok(inv) => inv.into_foot(),
        Err(CurveError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(SurfaceError::Stopped),
        // A weight the search does not take: left to the search below.
        Err(_) => return Ok(None),
    };
    if foot.distance > tol + drift {
        return Ok(Some(Vec::new()));
    }
    if foot.distance > tol - drift {
        return Ok(None);
    }
    let (a, b) = (
        height(Curve::Nurbs(base.into()).point(foot.at)),
        height(Curve::Nurbs(top.into()).point(foot.at)),
    );
    let (h0, h1) = (a.min(b), a.max(b));
    let along = |t: f64| height(c.point(t));
    let (lo_t, hi_t) = (at_height(ce, h0, along), at_height(ce, h1, along));
    let Some(over) = Extent1d::new(lo_t.min(hi_t), lo_t.max(hi_t)).and_then(|x| x.intersect(*ce))
    else {
        return Ok(Some(Vec::new()));
    };
    Ok(Some(vec![CurveSurfaceHit::Overlap { t: over }]))
}

/// Where the NURBS curve `c` over `ce`, lying at one height along the sweep of the extruded
/// patch `n` over `clip` and across it on the patch's profile (an extruded wall's own top or
/// bottom edge, or a continued copy of one), meets the patch: one [`CurveSurfaceHit::Overlap`]
/// over all of `ce`. `None` where `c` is not such a curve or the reading does not decide
/// (left to the search, which, the curve lying on the patch, leaves it undecided at the
/// pin's coincidence check; row PF1999).
///
/// The certificate. Project `c` over `ce` and the patch's first row `C` along the sweep onto
/// one plane across it (affine maps of their points, weights kept). The projected curve's
/// ends have feet `wa`, `wb` on the projected profile ([`Curve::invert_within`]); `w(t)` is
/// the affine map of `ce` onto `[wa, wb]`. `ce` is cut at the curve's knots and at `w`'s
/// preimages of the profile's knots, so over each cut `[t0, t1]` the curve and the profile
/// over `[w(t0), w(t1)]` (its knot exactly where the cut came from one) are each one Bézier
/// piece. Of one degree and with proportional weights, two Bézier pieces differ at each
/// parameter by a weighted mean of their control points' differences, so the projected curve
/// lies within the largest such difference, `d`, of the projected profile. The patch is
/// within its pairs' spread `e` of the exact cylinder over `C` ([`sweep`]), and every point of
/// `c` is at a height within `h` of one every ruling of the patch spans (`h` how far the
/// curve's control points' heights pass the first row's highest or the last row's lowest: a
/// top edge is at the top by rounding), so every point of `c` is within `d + e + h` of the
/// patch: an overlap where that is within `tol`.
///
/// A closed curve (its first and last control points one point) has no such map from its
/// ends' feet; it is read on the profile's own basis ([`shared_basis_gap`]): where the
/// projected curve's basis is the projected profile's, shifted or reversed, `d` is the
/// largest distance of their paired control points, and the rest is as above.
#[allow(clippy::too_many_arguments)]
pub(super) fn on_profile(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, SurfaceError> {
    let Curve::Nurbs(k) = c else {
        return Ok(None);
    };
    if c.as_line().is_some() || !(ce.min().is_finite() && ce.max().is_finite()) {
        return Ok(None);
    }
    let Some((axis, stray)) = sweep(n, tol) else {
        return Ok(None);
    };
    let sweep_axis = if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let Ok(patch) = n.restrict(clip) else {
        return Ok(None);
    };
    let ends = patch.domain();
    let (s0, s1) = match sweep_axis {
        ParamAxis::U => (ends.x_min(), ends.x_max()),
        ParamAxis::V => (ends.y_min(), ends.y_max()),
    };
    let (Ok(base), Ok(top), Ok(piece)) = (
        patch.iso(sweep_axis, s0),
        patch.iso(sweep_axis, s1),
        k.trimmed(*ce),
    ) else {
        return Ok(None);
    };
    let height = |p: &[f64; 3]| Vec3::new(p[0], p[1], p[2]).dot(axis);
    let spread = |ps: &[[f64; 3]]| {
        ps.iter()
            .map(height)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
                (lo.min(h), hi.max(h))
            })
    };
    // how far the curve's heights pass those every ruling spans: 0 where every ruling reaches
    // every point's height
    let ((c_lo, c_hi), (b_lo, b_hi), (t_lo, t_hi)) = (
        spread(piece.points()),
        spread(base.points()),
        spread(top.points()),
    );
    let past = if b_hi <= t_lo {
        (b_hi - c_lo).max(c_hi - t_lo).max(0.0)
    } else if t_hi <= b_lo {
        (t_hi - c_lo).max(c_hi - b_lo).max(0.0)
    } else {
        return Ok(None);
    };
    if past.is_nan() || past >= tol {
        return Ok(None);
    }
    let flat = |p: &[f64; 3]| {
        let v = Vec3::new(p[0], p[1], p[2]);
        let q = v - axis * v.dot(axis);
        [q.x, q.y, q.z]
    };
    let project = |m: &NurbsCurve<3>| {
        NurbsCurve::new(
            m.knot_vector().clone(),
            m.points().iter().map(flat).collect(),
            m.weights().map(<[f64]>::to_vec),
        )
        .ok()
    };
    let (Some(curve), Some(profile)) = (project(&piece), project(&base)) else {
        return Ok(None);
    };
    let degree = curve.degree();
    if profile.degree() != degree {
        return Ok(None);
    }
    // A closed curve's two ends are one point, whose feet fix no map onto the profile: it is
    // read on the profile's own basis instead, where its basis is the profile's shifted or
    // reversed (a closed wall's rim, or its copy on the next wall, written either way round;
    // SD36). The two then differ by the NURBS of their paired control points' differences,
    // so `d` is the largest of those ([`shared_basis_gap`]), and nothing is searched.
    if curve.points().first() == curve.points().last() {
        budget
            .charge(curve.points().len() as u64)
            .map_err(SurfaceError::Exhausted)?;
        let on = shared_basis_gap(&curve, &profile).is_some_and(|d| d + stray + past <= tol);
        return Ok(on.then(|| vec![CurveSurfaceHit::Overlap { t: *ce }]));
    }
    // perf: two feet of the curve's ends on the profile, for a NURBS curve of the profile's
    // degree in the patch's band of heights only
    let profile_curve = Curve::Nurbs(profile.clone().into());
    let mut feet = [0.0; 2];
    for (foot, (t, side)) in feet
        .iter_mut()
        .zip([(ce.min(), Approach::Above), (ce.max(), Approach::Below)])
    {
        let Ok(p) = curve.point(t, side) else {
            return Ok(None);
        };
        let f = match profile_curve.invert_within(Point3::new(p[0], p[1], p[2]), None, budget, stop)
        {
            Ok(inv) => inv.into_foot(),
            Err(CurveError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(SurfaceError::Stopped),
            Err(_) => return Ok(None),
        };
        if f.distance > tol {
            return Ok(None);
        }
        *foot = f.at;
    }
    let [wa, wb] = feet;
    if wa == wb {
        return Ok(None);
    }
    let w_of = |t: f64| wa + (wb - wa) * (t - ce.min()) / (ce.max() - ce.min());
    let t_of = |w: f64| ce.min() + (ce.max() - ce.min()) * (w - wa) / (wb - wa);
    // the cuts, each with its profile parameter: the ends', the curve's knots', the
    // profile's knots exactly
    let mut cuts: Vec<(f64, f64)> = vec![(ce.min(), wa), (ce.max(), wb)];
    let inside = |t: f64| ce.min() < t && t < ce.max();
    cuts.extend(
        curve
            .knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .filter(|&t| inside(t))
            .map(|t| (t, w_of(t))),
    );
    let (w_lo, w_hi) = (wa.min(wb), wa.max(wb));
    cuts.extend(
        profile
            .knot_vector()
            .breakpoints()
            .map(|(w, _)| w)
            .filter(|&w| w_lo < w && w < w_hi)
            .map(|w| (t_of(w), w)),
    );
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    cuts.dedup_by(|b, a| b.0 == a.0);
    let mut d = 0.0f64;
    for (&(t0, w0), &(t1, w1)) in cuts.iter().zip(cuts.iter().skip(1)) {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        let (Some(tr), Some(wr)) = (Extent1d::new(t0, t1), Extent1d::new(w0.min(w1), w0.max(w1)))
        else {
            return Ok(None);
        };
        let (Ok(a), Ok(b)) = (curve.trimmed(tr), profile.trimmed(wr)) else {
            return Ok(None);
        };
        if a.points().len() != degree + 1 || b.points().len() != degree + 1 {
            return Ok(None);
        }
        let flip = w1 < w0;
        let at = |i: usize| if flip { degree - i } else { i };
        let weight = |m: &NurbsCurve<3>, i: usize| m.weights().and_then(|w| w.get(i)).copied();
        for i in 0..=degree {
            let (Some(p), Some(q)) = (a.points().get(i), b.points().get(at(i))) else {
                return Ok(None);
            };
            // proportional weights: one basis for both pieces
            match (weight(&a, i), weight(&b, at(i))) {
                (None, None) => {}
                (wa_i, wb_i) => {
                    let (x, y) = (wa_i.unwrap_or(1.0), wb_i.unwrap_or(1.0));
                    let (x0, y0) = (
                        weight(&a, 0).unwrap_or(1.0),
                        weight(&b, at(0)).unwrap_or(1.0),
                    );
                    if (x * y0 - y * x0).abs() > 64.0 * f64::EPSILON * (x * y0).abs() {
                        return Ok(None);
                    }
                }
            }
            d = d.max(Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2])));
        }
        budget
            .charge(degree as u64 + 1)
            .map_err(SurfaceError::Exhausted)?;
    }
    Ok((d + stray + past <= tol).then(|| vec![CurveSurfaceHit::Overlap { t: *ce }]))
}

/// Whether the NURBS curve `c` over `ce` passes the extruded patch `n` over `clip` everywhere
/// by more than `tol`: then it meets it nowhere, and nothing is searched (SD36: a closed rim
/// proved clear of a concentric wall beside it, which the search's boxes, each elliptic
/// quarter's overlapping the other wall's, take thousands of pieces to part).
///
/// The certificate. The patch over `clip` lies within its pairs' spread `e` of the cylinder
/// `C(w) + s D`, `C` its first row over `clip`, any `s` ([`sweep`]). The distance from a point
/// to that cylinder is at least the distance, in a plane across `D`, from the point's
/// projection to the projected profile, and projection along `D` is an affine map of control
/// points, weights kept (exact for a rational net). So where the projected curve and the
/// projected profile are proved `tol + e + r` apart ([`Curve::proved_apart`], certified
/// hulls), `r` the rounding of the projections (a few units in the last place of the largest
/// coordinate and of the patch's reach along the rounded unit axis), every point of `c` is
/// farther than `tol` from the patch: no hit. `false` decides nothing.
///
/// An exact read up front, not a retry: tried only after the readings of a curve lying on
/// the patch ([`along_extrusion`], [`on_profile`]) have not answered.
pub(super) fn clear_of(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let Curve::Nurbs(k) = c else {
        return Ok(false);
    };
    if !(ce.min().is_finite() && ce.max().is_finite()) {
        return Ok(false);
    }
    let Some((axis, stray)) = sweep(n, tol) else {
        return Ok(false);
    };
    let sweep_axis = if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let Ok(patch) = n.restrict(clip) else {
        return Ok(false);
    };
    let ends = patch.domain();
    let s0 = match sweep_axis {
        ParamAxis::U => ends.x_min(),
        ParamAxis::V => ends.y_min(),
    };
    let (Ok(base), Ok(piece)) = (patch.iso(sweep_axis, s0), k.trimmed(*ce)) else {
        return Ok(false);
    };
    // the largest coordinate of the curve's and the patch's points: the projections' rounding
    // is a few units in its last place, and the patch reaches no farther along the axis than
    // twice it from the base, whose projection a rounded axis tilts by as much again
    let size = piece
        .points()
        .iter()
        .chain(patch.points().points())
        .map(|&[x, y, z]| x.abs().max(y.abs()).max(z.abs()))
        .fold(0.0_f64, f64::max);
    let flat = |p: &[f64; 3]| {
        let v = Vec3::new(p[0], p[1], p[2]);
        let q = v - axis * v.dot(axis);
        [q.x, q.y, q.z]
    };
    let project = |m: &NurbsCurve<3>| {
        NurbsCurve::new(
            m.knot_vector().clone(),
            m.points().iter().map(flat).collect(),
            m.weights().map(<[f64]>::to_vec),
        )
        .ok()
    };
    let (Some(curve), Some(profile)) = (project(&piece), project(&base)) else {
        return Ok(false);
    };
    budget
        .charge((curve.points().len() + profile.points().len()) as u64)
        .map_err(SurfaceError::Exhausted)?;
    let rounding = gamma(16) * 4.0 * size;
    let gap = (tol + stray + rounding) * (1.0 + gamma(4));
    if !gap.is_finite() {
        return Ok(false);
    }
    let (cd, pd) = (curve.domain(), profile.domain());
    // perf: where the projections do not part (a curve that crosses or nears the patch) the
    // proof runs to its depth or pair cap and fails before the search: +6.3M instructions a
    // call (+3.9%) on a circle crossing an elliptic wall (88 union-edge-cost-3, SD36)
    Curve::Nurbs(curve.into())
        .proved_apart(
            cd,
            &Curve::Nurbs(profile.into()),
            pd,
            Length::from_mm(gap.next_up()),
            stop,
        )
        .map_err(|_| SurfaceError::Stopped)
}

/// The sweep of `n` and how far its surface may stray from the exact extrusion: the unit
/// direction [`NurbsSurface::extrusion_axis`] reads, 0; else, on a net of the same shape
/// whose pairs' Cartesian translations differ by rounding (a Boolean's or a continuation's
/// net, [`NurbsSurface::extended_ruled_bounded`]), the first pair's translation `D` and the
/// largest distance `e` of another pair's from it, below `tol`. The patch is then
/// `S(w, s) = C(w) + s (D + E(w))` with `|E(w)| <= e` (each pair one weight, so `E` is a
/// weighted mean of the pairs' differences), within `e` of the exact extrusion `C(w) + s D`:
/// [`along_extrusion`] widens its drift by `e` (row PF1999).
fn sweep(n: &NurbsSurface<3>, tol: f64) -> Option<(Vec3, f64)> {
    if let Some(axis) = n.extrusion_axis() {
        return Some((axis, 0.0));
    }
    let points = n.points();
    let weights = n.weights();
    let at = |(i, j): (usize, usize)| -> Option<(Vec3, f64)> {
        let w = weights.map_or(Some(1.0), |w| w.get(i, j).copied())?;
        let [x, y, z] = *points.get(i, j)?;
        Some((Vec3::new(x, y, z), w))
    };
    let mut first: Option<Vec3> = None;
    let mut stray = 0.0f64;
    for [p, q] in n.ruling_pairs()? {
        let ((a, wa), (b, wb)) = (at(p)?, at(q)?);
        if wa != wb || !wa.is_finite() || wa <= 0.0 {
            return None;
        }
        let d = b - a;
        match first {
            Some(f) => stray = stray.max((d - f).length()),
            None => first = Some(d),
        }
    }
    let d = first?;
    let len = d.length();
    // perf: a pair's difference each, read only where the exact reading fails
    (stray < tol && len.is_finite() && len > tol).then(|| (d * (1.0 / len), stray))
}

/// The parameter in `ce` where `height`, monotone over `ce` (a straight curve's height along
/// its own direction), reaches `h`, clamped to `ce`'s ends: by bisection to the last bit.
fn at_height(ce: &Extent1d, h: f64, height: impl Fn(f64) -> f64) -> f64 {
    let rising = height(ce.max()) >= height(ce.min());
    let below = |t: f64| if rising { height(t) < h } else { height(t) > h };
    if !below(ce.min()) {
        return ce.min();
    }
    if below(ce.max()) {
        return ce.max();
    }
    let (mut a, mut b) = (ce.min(), ce.max());
    for _ in 0..f64::MANTISSA_DIGITS {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        if below(m) {
            a = m;
        } else {
            b = m;
        }
    }
    b
}
