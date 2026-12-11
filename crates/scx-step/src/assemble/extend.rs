// Written for solidcorex. Apache-2.0.
//! A spline patch continued a little past its knot range to a face's edges that run past it
//! (the pin's `assembly/extend.rs`, `extended` and its limits).
//!
//! A producer that holds a face on a patch bigger than the one it writes may leave the face's
//! edges a little past the written patch's end, where the patch has no points: they are off
//! the face, and with no fit of an off-surface edge they wait. The patch is continued instead,
//! each end it needs by its own end piece's polynomial ([`scx_surface::extend`]: the same
//! surface on the old range, the same parameters), and kept where every edge of the face that
//! was off it is then on it within the allowance (the source's stated uncertainty), as the gap
//! pass proves. An edge on it past the zone keeps its continued gap as its accuracy, as the
//! pin's edge tolerance absorbs it (row PF1836: an edge 2e-3 mm off a patch continued to it,
//! in a file stating 0.01 mm).
//!
//! The pin's limits are kept: an end is continued by at most [`MAX_EXTENSION`] of its end span
//! as given, none of a direction the patch closes in (a trim past that end wraps round), and
//! none where a continued weight would not be positive. Where the whole continuation brings an
//! edge nearer but not within the allowance, the continued patch is still kept if every edge's
//! gap on it is within the body's rule for a raised gap (its size over Test 82's ratio, as
//! [`BuildError::GapPastBody`]) and the continuation crosses no side collapsed to a point,
//! each gap past the zone the edge's raise (row PF2871). An edge
//! that runs past an end farther than that is refused, as the pin's record refuses its pcurve
//! past the knot range ([`BuildError::PastPatch`]). Unlike the pin, which continues each
//! end to the box of the face's pcurves, an end is continued by that whole allowance, and only
//! the ends some off edge needs are kept: each is dropped in turn where the edges stay on
//! without it. The face is bounded by its loops, so the farther end changes no face.

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, extend, internal_pole_of};

use scx_num::consts::MAX_ACCURACY_RATIO;

use super::{Assembler, Reach, Result};
use crate::GapKind;
use crate::import::BuildError;
use scx_brep::OnSurface;

/// The farthest an end is continued, as a share of its end span as given (the pin's
/// `MAX_EXTENSION`).
pub(super) const MAX_EXTENSION: f64 = 0.05;

/// An edge of a face that the gap pass found off it: its entity, id, curve, interval and gap
/// (mm).
pub(super) type Off = (u64, EdgeId, Curve, Extent1d, f64);

/// The lengths of the first and last spans of `axis`'s knots: the distance from the domain's
/// start to the next knot, and from the knot before the end to the end.
fn end_spans(n: &NurbsSurface<3>, axis: ParamAxis) -> Option<(f64, f64)> {
    let breaks: Vec<f64> = n.knot_vector(axis).breakpoints().map(|(t, _)| t).collect();
    let d = n.domain();
    let e = match axis {
        ParamAxis::U => d.x_interval(),
        ParamAxis::V => d.y_interval(),
    };
    let after = breaks.iter().copied().find(|&t| t > e.min())?;
    let before = breaks.iter().copied().rev().find(|&t| t < e.max())?;
    Some((after - e.min(), e.max() - before))
}

impl Assembler<'_> {
    /// The surface of face `fi` continued past the ends of its knot range that `off`, its
    /// edges found off it, need, where each of them is then on it within the allowance (or,
    /// where the whole continuation leaves one past it, within the body's rule for a raised
    /// gap, row PF2871), with each one's gap on it past the zone (in `off`'s order, `None`
    /// within the zone); `None` to leave the face as it is (module notes).
    ///
    /// # Errors
    ///
    /// [`BuildError::PastPatch`] (held by the caller until the records finish) for an edge
    /// the whole continuation brings nearer (its gap falls by more than the zone, past both
    /// gaps' brackets) without putting it within the allowance, where an edge's gap on the
    /// continuation is then past the body's rule or worse than on the patch as given: it
    /// runs past the patch's end farther than the pin continues a patch, and the pin's
    /// record refuses its pcurve there ("parameter interval outside the natural domain").
    pub(super) fn continued_patch(
        &self,
        fi: usize,
        off: &[Off],
        reach: Reach,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Surface, Vec<Option<f64>>)>> {
        let Some(Surface::Nurbs(n)) = self.faces.get(fi).map(|f| &f.surface) else {
            return Ok(None);
        };
        let d = n.domain();
        // The four ends, each as (axis, high end, how far past it may be continued).
        let mut ends: Vec<(ParamAxis, bool, f64)> = Vec::new();
        for axis in [ParamAxis::U, ParamAxis::V] {
            if n.period(axis).is_some() {
                continue;
            }
            let Some((low, high)) = end_spans(n, axis) else {
                continue;
            };
            ends.push((axis, false, MAX_EXTENSION * low));
            ends.push((axis, true, MAX_EXTENSION * high));
        }
        let boxed = |kept: &[bool]| {
            let (mut u, mut v) = (d.x_interval(), d.y_interval());
            for (&(axis, high, by), _) in ends.iter().zip(kept).filter(|(_, k)| **k) {
                let e = if axis == ParamAxis::U { &mut u } else { &mut v };
                *e = if high {
                    Extent1d::new(e.min(), e.max() + by)
                } else {
                    Extent1d::new(e.min() - by, e.max())
                }
                .unwrap_or(*e);
            }
            Extent2d::from_intervals(u, v)
        };
        let surface = Surface::Nurbs(n.clone());
        let allowance = self.allowance();
        // An edge's gap on a trial surface no worse than `was`, its gap on the kept one: not
        // grown past its bracket (half the zone, or half the reach under `ProvedTo::Source`).
        let no_worse = |g: Option<f64>, was: Option<f64>| match (g, was) {
            (None, _) => true,
            (Some(a), Some(b)) => a <= b + reach.bracket(),
            (Some(_), None) => false,
        };
        // Each edge's gap on `s` past the zone, or `None` where one is not `within` (the
        // allowance, or the body's rule below), or (given `kept`, the gaps on the kept
        // surface) where one is worse than there: the trial is then refused whatever the
        // later edges' gaps, so they are not searched (row SD157).
        let on = |s: &Surface,
                  kept: Option<&[Option<f64>]>,
                  within: &dyn Fn(f64) -> bool,
                  budget: &mut Budget|
         -> Result<Option<Vec<Option<f64>>>> {
            let mut gaps = Vec::with_capacity(off.len());
            for (k, (entity, id, curve, interval, _)) in off.iter().enumerate() {
                let g = Self::gap(reach, *entity, GapKind::EdgeToFace, |aims| {
                    OnSurface::prove_then(*id, curve, interval, s, aims, budget, stop)
                        .map(|(a, b, _)| (a, b))
                })?;
                if g.is_some_and(|g| !within(g)) {
                    return Ok(None);
                }
                if kept.is_some_and(|kept| !no_worse(g, kept.get(k).copied().flatten())) {
                    return Ok(None);
                }
                gaps.push(g);
            }
            Ok(Some(gaps))
        };
        let mut kept = vec![true; ends.len()];
        let Ok(all) = extend(&surface, boxed(&kept)) else {
            return Ok(None);
        };
        if ends.is_empty() {
            return Ok(None);
        }
        let in_allowance = |g: f64| g <= allowance;
        // The body's rule for a raised gap (`BuildError::GapPastBody`, rows PF1659, PF2029):
        // at most the body's size over Test 82's ratio.
        let size = self.size();
        let in_body = |g: f64| size.is_some_and(|s| g * MAX_ACCURACY_RATIO <= s);
        let mut within: &dyn Fn(f64) -> bool = &in_allowance;
        let mut gaps = if let Some(gaps) = on(&all.surface, None, within, budget)? {
            gaps
        } else {
            // Row PF2871 (ruling 12-11): the whole continuation brings an edge nearer but
            // not within the allowance. Where every edge's gap on it is within the body's
            // rule and none is worse than on the patch as given, the continued patch is
            // kept and each gap past the zone is the edge's raise, as a gap on the patch as
            // given is. Past the rule, or where the whole continuation crosses a side
            // collapsed to a point (that side would be an inner pole line, the check's test
            // 2), the edge runs past the patch farther than the pin continues one, and is
            // refused. Each edge is asked in turn, and the face is refused at the first
            // nearer edge once either is known, as before this row it was refused there.
            let refused = |edge: u64| BuildError::PastPatch {
                face: self.faces.get(fi).map_or(0, |f| f.entity),
                edge,
            };
            let mut found = Vec::with_capacity(off.len());
            let (mut first, mut fits) = (None, true);
            for (entity, id, curve, interval, was) in off {
                let g = Self::gap(reach, *entity, GapKind::EdgeToFace, |aims| {
                    OnSurface::prove_then(*id, curve, interval, &all.surface, aims, budget, stop)
                        .map(|(a, b, _)| (a, b))
                })?;
                fits &= g.is_none_or(in_body) && no_worse(g, Some(*was));
                if first.is_none() && g.is_some_and(|g| g < was - 2.0 * reach.bracket()) {
                    first = Some(*entity);
                    if let Surface::Nurbs(c) = &all.surface
                        && internal_pole_of(c).is_some()
                    {
                        return Err(refused(*entity));
                    }
                }
                if let (Some(e), false) = (first, fits) {
                    return Err(refused(e));
                }
                found.push(g);
            }
            if first.is_none() {
                return Ok(None);
            }
            within = &in_body;
            found
        };
        // The patch as given ends the chain of dropped ends, and each edge's gap on it is
        // known (the gap pass's, in `off`): no search. Where no edge's gap there grows past
        // its bracket over its gap on the whole continuation, the continuation puts no edge
        // nearer and the face is left as given, as the pin leaves a patch whose pcurves stay
        // in its knot range.
        let as_given = |gaps: &[Option<f64>]| {
            off.iter()
                .zip(gaps)
                .all(|(o, &was)| no_worse(Some(o.4), was))
        };
        if as_given(&gaps) {
            return Ok(None);
        }
        let mut best = all.surface;
        for k in 0..kept.len() {
            if let Some(slot) = kept.get_mut(k) {
                *slot = false;
            }
            if !kept.iter().any(|&x| x) {
                // The last end kept: dropping it is the patch as given.
                if as_given(&gaps) {
                    return Ok(None);
                }
                if let Some(slot) = kept.get_mut(k) {
                    *slot = true;
                }
                continue;
            }
            let fewer = extend(&surface, boxed(&kept)).ok().map(|x| x.surface);
            let fewer = match fewer {
                Some(s) => on(&s, Some(&gaps), within, budget)?.map(|g| (s, g)),
                None => None,
            };
            // Kept without the end where no edge's gap grows past its bracket (`on` refuses
            // the trial otherwise).
            match fewer {
                Some((s, g)) => {
                    best = s;
                    gaps = g;
                }
                _ => {
                    if let Some(slot) = kept.get_mut(k) {
                        *slot = true;
                    }
                }
            }
        }
        // Row PF2871 (review 12-11): a patch kept continued, its edges within the allowance
        // on it or raised, is no patch whose own flaw the face takes on: continued across a
        // side collapsed to a point, that side is an inner pole line (the check's test 2),
        // and the face is refused at its first edge brought nearer, as past the continuation.
        // The patch as kept is asked, so an end the edges do not need, dropped above, never
        // refuses the face.
        if let Surface::Nurbs(c) = &best
            && internal_pole_of(c).is_some()
        {
            let edge = off
                .iter()
                .zip(&gaps)
                .find(|(o, g)| g.is_none_or(|g| g < o.4 - 2.0 * reach.bracket()))
                .or_else(|| off.first().zip(gaps.first()))
                .map_or(0, |(o, _)| o.0);
            return Err(BuildError::PastPatch {
                face: self.faces.get(fi).map_or(0, |f| f.entity),
                edge,
            });
        }
        Ok(Some((best, gaps)))
    }
}
