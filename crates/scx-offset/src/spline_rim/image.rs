// Written for solidcorex. Apache-2.0.
//! The image on a spline face's net of a rim whose pcurve is not an iso line (row `PF718`,
//! the pin's offset edge use under `build_side_wall_of_edgeuse_with` and
//! `replace_implicit_offsets`): `t -> N(p(t))`, the net `N` at the source's pcurve `p` on the
//! edge's own parameter. Net and source share uv, so the offset face's pcurve is the source's,
//! unchanged, and the image is the far side of the ruled wall (the pin's
//! `create_edge_edge_blend` between the edge use and its offset).
//!
//! The route is decided once, from the degrees, before anything is built:
//!
//! - **Exact** where `p` is a line and `N` polynomial, its two degrees together within
//!   [`MAX_DEGREE`] and the line across no more knots than [`MAX_CUTS`] allows: the net
//!   restricted to the line in closed form ([`parameter_line::extract`]), of degree
//!   `p_u + p_v`, mapped onto the edge's parameter. It lies on the net, so its use records
//!   no gap.
//! - **Fitted** otherwise (a NURBS pcurve: `N(p(t))` has degree `(p_u + p_v) q`, 18 for a
//!   bicubic net under a cubic pcurve, or a rational net): the cubic of the fewest spans
//!   [`fit_within_by`]'s search finds whose every span's gap `|N(p(t)) - C(t)|` is proved
//!   within the net's own aim by [`pcurve_edge_gap`] (its closed form on a NURBS surface,
//!   `scx_surface::gap::compose`). The use records that bound, `Certified`. A search that ends
//!   past the aim is refused, never recorded.
//!
//! [`MAX_CUTS`]: scx_nurbs_surface::parameter_line::MAX_CUTS

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::fit::{
    Certified, CurveFn, Ended, FitAim, FitError, SpanCertificate, fit_within, fit_within_by,
};
use scx_nurbs::{Approach, KnotVector, MAX_DEGREE, NurbsCurve};
use scx_nurbs_surface::parameter_line::{self, MAX_CUTS};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Aim, GapError, Short, Surface, pcurve_edge_gap};

use crate::error::OffsetError;

/// The fit's degree: the pin's `ApproximateCurve` makes cubic rails, as the offset sheets'
/// fitted rails are (`crate::sheets`).
const DEGREE: usize = 3;

/// The points inside each span at which a round is first looked at: a round with one seen
/// past the aim is not the last, and is not certified.
const SEEN: u32 = 16;

/// The image's curve on the edge's parameter, and its use's recorded gap where it is fitted.
pub(crate) struct Fitted {
    pub(crate) curve: Curve,
    pub(crate) bound: Option<Arc<Recorded>>,
}

/// Why a rim has no image on the net.
#[derive(Debug)]
pub(crate) enum Why {
    /// The exact restriction failed.
    Line,
    /// The fitter or its certificate refused.
    Fit,
    /// The fit's search ended with its bound past the aim.
    Unproven,
    /// A step ran out of budget or was stopped: nothing is known of the image.
    Spent(OffsetError),
}

impl Why {
    /// A step's error of `kind`: [`Self::Spent`], or `refused` for any other.
    fn of(kind: ErrorKind, refused: Self) -> Self {
        OffsetError::of_spent(kind).map_or(refused, Self::Spent)
    }
}

impl From<FitError> for Why {
    fn from(e: FitError) -> Self {
        Self::of(e.kind(), Self::Fit)
    }
}

/// The image on `net` of the rim whose pcurve is `pcurve` over `over` (module docs).
pub(crate) fn image(
    net: &Arc<NurbsSurface<3>>,
    pcurve: &Curve2,
    over: Extent1d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted, Why> {
    let on = Surface::Nurbs(Arc::clone(net));
    image_on((net, &on), pcurve, over, aim, budget, stop)
}

/// [`image`] on `surface`, whose exact form in the same uv `net` is: the fit reads the net, and its
/// gap is proved on `surface` itself.
pub(super) fn image_on(
    (net, surface): (&Arc<NurbsSurface<3>>, &Surface),
    pcurve: &Curve2,
    over: Extent1d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted, Why> {
    if let Curve2::Line(_) = pcurve
        && exact(net, pcurve, over)
    {
        let (a, b) = (pcurve.point(over.min()), pcurve.point(over.max()));
        let unit = parameter_line::extract(net, [a.x, a.y], [b.x, b.y], budget)
            .map_err(|e| Why::of(e.kind(), Why::Line))?;
        return Ok(Fitted {
            curve: Curve::Nurbs(Arc::new(onto(&unit, over).ok_or(Why::Line)?)),
            bound: None,
        });
    }
    let source = OnNet {
        net,
        pcurve,
        over,
        breaks: match pcurve {
            Curve2::Nurbs(n) => n
                .knots()
                .iter()
                .copied()
                .filter(|&k| over.min() < k && k < over.max())
                .collect(),
            _ => Vec::new(),
        },
    };
    let want = FitAim {
        within: aim,
        degree: DEGREE,
        start: None,
        end: None,
    };
    let mut gap = Gap {
        surface,
        pcurve,
        width: aim / 8.0,
    };
    let fitted = fit_within_by(&source, &want, &mut gap, budget, stop)?;
    // A NaN bound is not within the aim either.
    if fitted.ended != Ended::Within
        || fitted.bound.partial_cmp(&aim) == Some(core::cmp::Ordering::Greater)
        || fitted.bound.is_nan()
    {
        return Err(Why::Unproven);
    }
    let bound = Length::from_mm(fitted.bound);
    let acc = Accuracy::new(bound).ok_or(Why::Unproven)?;
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Ok(Fitted {
        curve: Curve::Nurbs(Arc::new(fitted.curve)),
        bound: Some(Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })),
    })
}

/// `curve` over `over` as a spline on the same parameter, within `within` of it at every
/// parameter, and that distance's record; `None` where the fit is not proved so.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], the fitter's.
pub(super) fn own(
    curve: &Curve,
    over: Extent1d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, Arc<Recorded>)>, OffsetError> {
    let want = FitAim {
        within,
        degree: DEGREE,
        start: None,
        end: None,
    };
    let fitted = match fit_within(&OnCurve { curve, over }, &want, budget, stop) {
        Ok(f) if f.ended == Ended::Within => f,
        Err(FitError::Stopped(_)) => return Err(OffsetError::Stopped),
        Err(FitError::Exhausted(_)) => return Err(OffsetError::Exhausted),
        _ => return Ok(None),
    };
    let bound = Length::from_mm(fitted.bound);
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    let record = Accuracy::new(bound).map(|acc| Recorded {
        acc,
        basis: Basis::Certified(cert),
    });
    Ok(record.map(|r| (fitted.curve, Arc::new(r))))
}

/// The curve over its interval, [`own`]'s source.
struct OnCurve<'a> {
    curve: &'a Curve,
    over: Extent1d,
}

impl CurveFn<3> for OnCurve<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let p = self.curve.point_over(t);
        [p.x, p.y, p.z]
    }
}

/// The record of an image `curve` fitted within `aim` to one pcurve ([`image`]'s `held`) made to
/// hold for `pcurve` too, another use's of the same edge on `surface`: the larger of `held`'s
/// bound (none where the image is exact) and the proved gap between the surface at `pcurve` and
/// the curve over `over`. `None` where that gap is not proved within `aim`: the two uses do not
/// run together.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], the proof's.
pub(crate) fn also_holds(
    held: Option<&Arc<Recorded>>,
    (surface, pcurve, curve): (&Surface, &Curve2, &Curve),
    over: Extent1d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<Recorded>>, OffsetError> {
    let ask = Aim::Decide {
        allowance: aim,
        width: aim / 8.0,
    };
    let gap = match pcurve_edge_gap(surface, pcurve, curve, &over, ask, budget, stop) {
        Ok(gap) => gap.upper(),
        Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
    };
    if gap.is_nan() || gap > aim {
        return Ok(None);
    }
    if let Some(held) = held.filter(|h| gap <= h.acc.length().mm()) {
        return Ok(Some(Arc::clone(held)));
    }
    let bound = Length::from_mm(gap);
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Ok(Accuracy::new(bound).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })
    }))
}

/// Whether the line `pcurve` over `over` takes the exact route: `net` polynomial, its degrees
/// together within [`MAX_DEGREE`], and the line across few enough knots for
/// [`parameter_line::extract`] (the knots strictly inside its range each way, every one a
/// cut at most).
fn exact(net: &NurbsSurface<3>, pcurve: &Curve2, over: Extent1d) -> bool {
    if net.weights().is_some() {
        return false;
    }
    let degree = |axis| net.knot_vector(axis).degree();
    if degree(ParamAxis::U) + degree(ParamAxis::V) > MAX_DEGREE {
        return false;
    }
    let (a, b) = (pcurve.point(over.min()), pcurve.point(over.max()));
    let inside = |axis, x: f64, y: f64| {
        let (lo, hi) = (x.min(y), x.max(y));
        let mut knots: Vec<f64> = net
            .knots(axis)
            .iter()
            .copied()
            .filter(|&k| lo < k && k < hi)
            .collect();
        knots.dedup();
        knots.len()
    };
    inside(ParamAxis::U, a.x, b.x) + inside(ParamAxis::V, a.y, b.y) + 2 <= MAX_CUTS
}

/// `unit`, a curve on `[0, 1]`, on `over` instead: its knots mapped affinely, the ends exactly
/// `over`'s.
fn onto(unit: &NurbsCurve<3>, over: Extent1d) -> Option<NurbsCurve<3>> {
    let (lo, hi) = (over.min(), over.max());
    let knots = unit
        .knots()
        .iter()
        .map(|&k| {
            if k <= 0.0 {
                lo
            } else if k >= 1.0 {
                hi
            } else {
                lo + (hi - lo) * k
            }
        })
        .collect();
    NurbsCurve::new(
        KnotVector::new(unit.degree(), knots).ok()?,
        unit.points().to_vec(),
        unit.weights().map(<[f64]>::to_vec),
    )
    .ok()
}

/// `t -> N(p(t))` over the edge's interval, the fit's source.
struct OnNet<'a> {
    net: &'a NurbsSurface<3>,
    pcurve: &'a Curve2,
    over: Extent1d,
    breaks: Vec<f64>,
}

impl CurveFn<3> for OnNet<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let p = self.pcurve.point_over(t);
        self.net.point_over([p.x, p.y], [Approach::Above; 2])
    }
}

/// The certificate: every span's gap between the net at the pcurve and the fit, by
/// [`pcurve_edge_gap`].
struct Gap<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    /// The width at which a bracket that straddles the aim ends.
    width: f64,
}

impl Gap<'_> {
    /// The largest distance seen at [`SEEN`] points inside `span` between the net at the
    /// pcurve and `fit`, less its rounding: a distance the span is known to reach.
    fn seen(
        &self,
        fit: &Curve,
        span: &Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Why> {
        stop.check().map_err(FitError::from)?;
        budget.charge(u64::from(SEEN)).map_err(FitError::from)?;
        let mut most = 0.0_f64;
        for i in 1..=SEEN {
            let s = (f64::from(i) - 0.5) / f64::from(SEEN);
            let t = span.min() * (1.0 - s) + span.max() * s;
            let (p, q) = (self.surface.point(self.pcurve.point(t)), fit.point(t));
            let d = (p - q).length();
            if d.is_finite() {
                most = most.max(d - rounding(p, q));
            }
        }
        Ok(most)
    }
}

/// A bound on the rounding of the distance between two evaluated points.
fn rounding(p: Point3, q: Point3) -> f64 {
    64.0 * f64::EPSILON
        * (p - Point3::ORIGIN)
            .length()
            .max((q - Point3::ORIGIN).length())
            .max(1.0)
}

impl SpanCertificate<3> for Gap<'_> {
    type Error = Why;

    fn certify(
        &mut self,
        fit: &NurbsCurve<3>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, Why> {
        let curve = Curve::Nurbs(Arc::new(fit.clone()));
        let unproven = |lower| Certified {
            bound: f64::INFINITY,
            lower,
            method: Method::Interval,
            floor: false,
        };
        // A round with a span seen past the aim is not the last: the search halves the span
        // seen furthest past, so its bounds are left infinite (the trait allows it).
        let mut seen = Vec::with_capacity(spans.len());
        for span in spans {
            seen.push(self.seen(&curve, span, budget, stop)?);
        }
        if seen.iter().any(|&d| d > within) {
            return Ok(seen.into_iter().map(unproven).collect());
        }
        let aim = Aim::Decide {
            allowance: within,
            width: self.width,
        };
        let mut out: Vec<Certified> = seen.iter().copied().map(unproven).collect();
        for (span, slot) in spans.iter().zip(out.iter_mut()) {
            *slot =
                match pcurve_edge_gap(self.surface, self.pcurve, &curve, span, aim, budget, stop) {
                    Ok(b) => Certified {
                        bound: b.upper(),
                        lower: b.lower(),
                        method: Method::Interval,
                        floor: false,
                    },
                    Err(GapError::Undecided {
                        reached,
                        why: Short::Precision,
                    }) => Certified {
                        bound: reached.upper(),
                        lower: reached.lower(),
                        method: Method::Interval,
                        floor: true,
                    },
                    Err(e) => return Err(Why::of(e.kind(), Why::Fit)),
                };
            // One span not proved within the aim makes the round not the last.
            if slot.bound > within {
                break;
            }
        }
        Ok(out)
    }
}
