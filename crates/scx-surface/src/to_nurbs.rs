// Written for solidcorex. Apache-2.0.
//! The exact rational image of an analytic kind over a bounded extent (research 63 §4.2,
//! §4.8; D4, D13).
//!
//! Every kind is a tensor product of its two directions: a length is degree 1 (the parameter
//! itself), an angle the rational quadratic arcs of [`Arcs::bezier`]. The control point at
//! `(i, j)` is the kind's own formula `O + f D + g Z` at the directions' control values,
//! which is exact because the formula is affine in each direction's homogeneous point, and
//! the weight is the product of the directions' weights. So the image keeps the kind's uv:
//! at the same `uv` both give the same point, within the rounding of the control data.
//!
//! The image is exact in the reals and, in doubles, off by the rounding of its control
//! data: a quarter arc in the pin's parameter has middle weight `cos(pi/4)` relative to its
//! ends, which no double holds (63 §4.8).

use std::borrow::Cow;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::error::SurfaceError;
use scx_curve::arcs::Arcs;

/// What one direction's extent may be.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Reach {
    /// Any finite extent.
    Any,
    /// At least this value (the cone's apex, opening up).
    AtLeast(f64),
    /// At most this value (the cone's apex, opening down).
    AtMost(f64),
    /// The arcs: at most one period of a turn, or inside the half turn's `[0, 1]`.
    Arcs(Arcs),
    /// The arcs of a parameter that is a length, along points whose coordinates are as large
    /// as the second value: the ends may also run past by the rounding of those coordinates.
    ArcsNear(Arcs, f64),
}

/// One direction of the image: its degree, knots and control values `(c, s, w)`. A length
/// has `(t, 0, 1)`; an angle the unit circle's control point and weight.
pub(crate) struct Dir {
    degree: usize,
    knots: Vec<f64>,
    ctrl: Vec<(f64, f64, f64)>,
}

impl Dir {
    /// The direction `axis` over `ext`, refused where it leaves `reach`.
    pub(crate) fn new(axis: ParamAxis, ext: Extent1d, reach: Reach) -> Result<Self, SurfaceError> {
        let (lo, hi) = (ext.min(), ext.max());
        if lo == hi {
            return Err(SurfaceError::EmptyExtent { axis, at: lo });
        }
        let outside = || SurfaceError::OutsideDomain {
            axis,
            min: lo,
            max: hi,
        };
        match reach {
            Reach::AtLeast(a) if lo < a => return Err(outside()),
            Reach::AtMost(a) if hi > a => return Err(outside()),
            Reach::Any | Reach::AtLeast(_) | Reach::AtMost(_) => {}
            Reach::Arcs(arcs) | Reach::ArcsNear(arcs, _) => {
                let near = if let Reach::ArcsNear(_, scale) = reach {
                    scale
                } else {
                    0.0
                };
                if !arcs.fits_near(lo, hi, near) {
                    return Err(outside());
                }
                let (knots, ctrl) = arcs.bezier_near(lo, hi, near);
                return Ok(Self {
                    degree: 2,
                    knots,
                    ctrl,
                });
            }
        }
        Ok(Self {
            degree: 1,
            knots: vec![lo, lo, hi, hi],
            ctrl: vec![(lo, 0.0, 1.0), (hi, 0.0, 1.0)],
        })
    }
}

/// The surface over `u` (rows) and `v` (columns), with control point `point(cu, cv)` at the
/// directions' control values and weight `wu wv`; polynomial when `rational` is false (both
/// directions lengths, every weight 1).
pub(crate) fn build(
    u: Dir,
    v: Dir,
    rational: bool,
    point: impl Fn((f64, f64), (f64, f64)) -> Point3,
) -> Result<NurbsSurface<3>, SurfaceError> {
    let conv = SurfaceError::Nurbs;
    let (rows, cols) = (u.ctrl.len(), v.ctrl.len());
    let mut points = Vec::with_capacity(rows * cols);
    let mut weights = Vec::with_capacity(if rational { rows * cols } else { 0 });
    for &(cu, su, wu) in &u.ctrl {
        for &(cv, sv, wv) in &v.ctrl {
            points.push(point((cu, su), (cv, sv)).to_array());
            if rational {
                weights.push(wu * wv);
            }
        }
    }
    let knots = |axis, d: Dir| {
        KnotVector::new(d.degree, d.knots)
            .map_err(|cause| conv(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let ku = knots(ParamAxis::U, u)?;
    let kv = knots(ParamAxis::V, v)?;
    let net = Net::new(rows, cols, points).map_err(conv)?;
    let weights = if rational {
        Some(Net::new(rows, cols, weights).map_err(conv)?)
    } else {
        None
    };
    NurbsSurface::new(ku, kv, net, weights).map_err(conv)
}

/// The restriction of a NURBS surface to `over`, which must lie in its domain: split at
/// each end of `over` strictly inside the domain (`NurbsSurface::split`), the surface
/// itself where `over` is its domain.
pub(crate) fn restrict(
    n: &NurbsSurface<3>,
    over: &Extent2d,
) -> Result<NurbsSurface<3>, SurfaceError> {
    if let Some(piece) = across(n, over) {
        return Ok(piece);
    }
    if let Some(piece) = turned(n, over)? {
        return Ok(piece);
    }
    let have = n.domain();
    let axes = [
        (ParamAxis::U, over.x_interval(), have.x_interval()),
        (ParamAxis::V, over.y_interval(), have.y_interval()),
    ];
    let mut s = Cow::Borrowed(n);
    // The spans `over` meets each way first, so the splits edit only their lines, each
    // across only the spans `over` meets the other way (bit for bit the lines a split of the
    // whole surface gives them: a line's split reads only that line and the knots).
    for (axis, want, have) in axes {
        let (lo, hi) = (want.min(), want.max());
        if lo == hi {
            return Err(SurfaceError::EmptyExtent { axis, at: lo });
        }
        if lo < have.min() || hi > have.max() {
            return Err(SurfaceError::OutsideDomain {
                axis,
                min: lo,
                max: hi,
            });
        }
        if (lo > have.min() || hi < have.max())
            && let Some(piece) = s.spans(axis, lo, hi).map_err(SurfaceError::Nurbs)?
        {
            s = Cow::Owned(piece);
        }
    }
    for (axis, want, have) in axes {
        let (lo, hi) = (want.min(), want.max());
        if lo > have.min() {
            s = Cow::Owned(s.split(axis, lo).map_err(SurfaceError::Nurbs)?.1);
        }
        if hi < have.max() {
            s = Cow::Owned(s.split(axis, hi).map_err(SurfaceError::Nurbs)?.0);
        }
    }
    Ok(s.into_owned())
}

/// The restriction of a net with a period to `over` where `over` reaches across one copy's
/// end in a periodic direction (row PF1267): a face whose pcurves run on across the seam has
/// its box about it. The two restrictions each side of that end (each within one copy:
/// [`turned`] or the plain one) are joined along the direction (`NurbsSurface::joined`, no
/// knot removed), the end a knot of multiplicity the degree, the two boundary lines there
/// averaged into one. Taken only where that average moves each piece by no more than the
/// pin's G0 closure gap, `EFF_ZERO (1 + |P|max)` (`closure::join`: the gap within which a
/// net's two ends are one line, so that it is periodic at all): the piece is then the net at
/// every uv within that gap, certified by the join's bound. `None` where `over` reaches across
/// no copy's end, or across more than one, or in both directions, or where the lines lie
/// further apart (the other restrictions then answer or refuse as before).
fn across(n: &NurbsSurface<3>, over: &Extent2d) -> Option<NurbsSurface<3>> {
    let have = n.domain();
    let ends = |axis: ParamAxis, want: Extent1d, have: Extent1d| -> Option<f64> {
        let p = n.period(axis).filter(|p| *p > 0.0)?;
        let a = have.min();
        // The copy ends `a + k p` strictly inside the window: one only.
        let k = ((want.min() - a) / p).floor() + 1.0;
        let e = a + k * p;
        (want.min() < e && e < want.max() && want.max() <= e + p && want.min() >= e - p)
            .then_some(e)
    };
    let (wu, wv) = (over.x_interval(), over.y_interval());
    let cut = match (
        ends(ParamAxis::U, wu, have.x_interval()),
        ends(ParamAxis::V, wv, have.y_interval()),
    ) {
        (Some(e), None) => (ParamAxis::U, e),
        (None, Some(e)) => (ParamAxis::V, e),
        _ => return None,
    };
    let (axis, e) = cut;
    let side = |lo: f64, hi: f64| -> Option<Extent2d> {
        let i = Extent1d::new(lo, hi)?;
        Some(match axis {
            ParamAxis::U => Extent2d::from_intervals(i, wv),
            ParamAxis::V => Extent2d::from_intervals(wu, i),
        })
    };
    let want = if axis == ParamAxis::U { wu } else { wv };
    let (Some(lo), Some(hi)) = (side(want.min(), e), side(e, want.max())) else {
        return None;
    };
    let (Ok(first), Ok(second)) = (restrict(n, &lo), restrict(n, &hi)) else {
        return None;
    };
    // The pin's G0 closure (`closure::join`, `EFF_ZERO (1 + |P|max)`): the gap within which
    // the net's two ends are one line, so that it carries a period at all.
    let reach = n
        .points()
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let closure = EFF_ZERO * (1.0 + reach);
    match first.joined(&second, axis, 0.0) {
        Ok(j) if j.bound <= closure => Some(j.surface),
        _ => None,
    }
}

/// The restriction of a net with a period to `over` where `over` lies past the domain in a
/// periodic direction, within one copy of it (row PF935): a face whose pcurves run on across
/// the seam has its box there, and its Bézier pieces are cut at the copies' knot lines
/// ([`NurbsSurface::knot_lines`]: `own + m p`). The piece is the restriction over `over`
/// moved back by the `m` whole periods, on knots moved forward again by the same rule, its
/// ends `over`'s own: the same net, the same point at every uv to the rounding of the shift.
/// `None` where `over` is in the domain, or a direction past it has no period or reaches
/// across a copy's end (the plain restriction then refuses it as outside the domain).
fn turned(n: &NurbsSurface<3>, over: &Extent2d) -> Result<Option<NurbsSurface<3>>, SurfaceError> {
    let have = n.domain();
    // Each direction's shift back into the domain (whole periods) and its window there; a
    // direction within the domain has none.
    let back = |axis: ParamAxis,
                want: Extent1d,
                have: Extent1d|
     -> Result<Option<(f64, Extent1d)>, SurfaceError> {
        let (a, b) = (have.min(), have.max());
        if a <= want.min() && want.max() <= b {
            return Ok(None);
        }
        let Some(p) = n.period(axis).filter(|p| *p > 0.0) else {
            return Err(SurfaceError::OutsideDomain {
                axis,
                min: want.min(),
                max: want.max(),
            });
        };
        let m = ((want.min() - a) / p).floor();
        // A copy's knot line is `own + m p`: such an end goes back to `own` itself.
        let own = |x: f64| {
            n.knot_vector(axis)
                .breakpoints()
                .map(|(own, _)| own)
                .find(|&own| own + m * p == x)
                .unwrap_or(x - m * p)
        };
        // An end the shift rounds a few ulps past the domain is the domain's end.
        let slack = 4.0 * f64::EPSILON * (a.abs() + b.abs() + p);
        let lo = match own(want.min()) {
            lo if lo < a && a - lo <= slack => a,
            lo => lo,
        };
        let hi = match own(want.max()) {
            hi if hi > b && hi - b <= slack => b,
            hi => hi,
        };
        let refused = SurfaceError::OutsideDomain {
            axis,
            min: want.min(),
            max: want.max(),
        };
        if lo < a || hi > b {
            return Err(refused);
        }
        Ok(Some((m * p, Extent1d::new(lo, hi).ok_or(refused)?)))
    };
    let (wu, wv) = (over.x_interval(), over.y_interval());
    let (hu, hv) = (have.x_interval(), have.y_interval());
    // A direction past the domain with no period, or past a copy's end: the plain
    // restriction refuses it.
    let (Ok(su), Ok(sv)) = (back(ParamAxis::U, wu, hu), back(ParamAxis::V, wv, hv)) else {
        return Ok(None);
    };
    if su.is_none() && sv.is_none() {
        return Ok(None);
    }
    let (bu, iu) = su.unwrap_or((0.0, wu));
    let (bv, iv) = sv.unwrap_or((0.0, wv));
    let piece = restrict(n, &Extent2d::from_intervals(iu, iv))?;
    let moved = |axis: ParamAxis, by: f64, want: Extent1d, got: Extent1d| {
        let kv = piece.knot_vector(axis);
        let knots = kv
            .knots()
            .iter()
            .map(|&x| {
                if x == got.min() {
                    want.min()
                } else if x == got.max() {
                    want.max()
                } else {
                    x + by
                }
            })
            .collect();
        KnotVector::new(kv.degree(), knots)
            .map_err(|cause| SurfaceError::Nurbs(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let u = moved(ParamAxis::U, bu, wu, iu)?;
    let v = moved(ParamAxis::V, bv, wv, iv)?;
    let weights = piece.weights().cloned();
    NurbsSurface::new(u, v, piece.points().clone(), weights)
        .map(Some)
        .map_err(SurfaceError::Nurbs)
}
