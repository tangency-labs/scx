// Written for solidcorex. Apache-2.0.
//! A face's surface along a pcurve with no step at a cut (row `PF9421`), for the bounds that carry
//! a distance along an image by its tangent ([`super::gap_by`], [`super::images_apart`] and the
//! tangent the linked bands follow).
//!
//! A net with a period closes at its cut only to within the scale its period was shown at
//! ([`NurbsSurface::cut_gap`]), and a point at the cut or past it is read on the net's other end. An
//! image that meets the cut steps there by up to that gap. No partial counts the step, so a mean
//! value bound over the cut leaves it out: at 1e6 mm from the origin a net's ends may stand 5e-6
//! apart, and an image that crossed them in its last hundredth of a micron read 1e-8 off its edge.
//!
//! So the image is followed on the net's copies laid end to end as one net
//! ([`NurbsSurface::repeated`]), which has no step, and every point of it is within a stated gap of
//! the face's own, which the bound takes besides. That holds however often the pcurve goes over the
//! cut, or runs along it. A pcurve that meets no cut is read on the surface itself.

use std::borrow::Cow;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::interval::Ivl;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::Surface;

/// The surface an image is followed on, and how far the face's own point may be from its point at
/// the same parameters, in mm.
pub(super) struct Unrolled<'a> {
    pub(super) surface: Cow<'a, Surface>,
    pub(super) step: f64,
}

/// `s` along `p` over `[t0, t1]`; `None` where a cut `p` may meet has no bound: a net's
/// ([`NurbsSurface::repeated`]), or a definition's own, which states none.
pub(super) fn unrolled<'a>(
    s: &'a Surface,
    p: &Curve2,
    (t0, t1): (f64, f64),
) -> Option<Unrolled<'a>> {
    let own = Unrolled {
        surface: Cow::Borrowed(s),
        step: 0.0,
    };
    let net = match s {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(d) => d.exact_shared_net(),
        // An analytic kind's turn is its own formula on either side.
        _ => return Some(own),
    };
    let d = net.map_or_else(
        || s.domain(),
        |n| UvDomain::new(n.param_domain(ParamAxis::U), n.param_domain(ParamAxis::V)),
    );
    if ![d.u, d.v]
        .iter()
        .any(|d| matches!(d, ParamDomain::Periodic { .. }))
    {
        return Some(own);
    }
    let at = p.enclose_over(t0, t1);
    let mut laid: Option<NurbsSurface<3>> = None;
    let mut step = 0.0;
    for (axis, d, x) in [(ParamAxis::U, d.u, at.x), (ParamAxis::V, d.v, at.y)] {
        let ParamDomain::Periodic { period, base, .. } = d else {
            continue;
        };
        let (from, to) = met(base, period, x)?;
        if from == to {
            continue;
        }
        let Some(net) = net else {
            // A revolution turns by its angle, which has no step.
            if axis == ParamAxis::U
                && let Surface::Procedural(d) = s
                && matches!(d.definition(), Definition::Revolution(_))
            {
                continue;
            }
            return None;
        };
        // perf: the net's rows once for each copy the pcurve may meet, only where it may meet a cut.
        let r = laid.as_ref().unwrap_or(net).repeated(axis, from..=to)?;
        if r.gap != 0.0 {
            step = (Ivl::from(step) + Ivl::from(r.gap)).hi;
        }
        laid = Some(r.surface);
    }
    Some(match laid {
        Some(n) => Unrolled {
            surface: Cow::Owned(Surface::Nurbs(Arc::new(n))),
            step,
        },
        None => own,
    })
}

/// The first and last of the copies `[base + k period, base + (k + 1) period)` that hold a point of
/// `x`, or one more at an end that rounding cannot tell from a cut; `None` for a range that is not
/// finite or too far off to count them. A parameter of the domain itself (copy 0) is read where it
/// is; any other is taken home first, which rounds.
fn met(base: f64, period: f64, x: Ivl) -> Option<(i32, i32)> {
    let copy = |t: f64| {
        let k = ((t - base) / period).floor();
        (k.abs() < f64::from(1 << 20)).then_some(k as i32)
    };
    let cut = |k: i32| Ivl::from(base) + Ivl::from(f64::from(k)) * Ivl::from(period);
    let count = |x: Ivl| {
        let (mut from, mut to) = (copy(x.lo)?, copy(x.hi)?);
        while x.lo < if from == 0 { base } else { cut(from).hi } {
            from -= 1;
        }
        while cut(to + 1).lo <= x.hi {
            to += 1;
        }
        Some((from, to))
    };
    let near = count(x)?;
    if near == (0, 0) {
        return Some(near);
    }
    let by = 4.0 * f64::EPSILON * (x.mag() + base.abs() + period);
    count(Ivl::new(x.lo - by, x.hi + by))
}
