// Written for solidcorex. Apache-2.0.
//! The flat spring proved on a face that is no plane (row `PF6266`, option D, t2 1222hN).
//!
//! The edge a set-back corner leaves between two rails is prescribed by the rails alone: the
//! quadratic `B(t) = (1-t)² P + 2t(1-t) X + t² Q` of their feet `P`, `Q` and of the point `X`
//! where their tangents meet ([`super::spring`]). On a net it is taken only where the net
//! holds it: [`flat_on`] proves, over the whole edge,
//!
//! - **position**: one pcurve `p` (continuous: a fit that would jump a seam is refused) with
//!   `|S(p(t)) - B(t)| <= tol` at every `t`, certified span by span
//!   ([`scx_surface::spline_pcurve`] under [`Proofs::Prove`](scx_num::cert::Proofs::Prove));
//! - **normal**: the angle between `S_u x S_v` at `p(t)` and the normal of the quadratic's plane
//!   stays so small that over the edge's own size the tangent plane leaves the quadratic's
//!   by less than `tol`, on one side of the net throughout (no fold);
//! - **run**: the lifted curve moves forward everywhere, along the bisector of its two
//!   handles, so the pcurve is regular and does not turn back.
//!
//! The last two are bounded from Bernstein coefficients, as an n-sided patch's joins are
//! (`scx_make`'s): on one piece of the pcurve and one knot cell of the net, the net's
//! homogeneous coordinates and their partials are polynomials of `t`, composed with their
//! rounding counted ([`Bounded`]). A piece whose hull meets several cells is held to the bound
//! by every one of them, so both sides of a knot are. A piece not proved is halved.
//!
//! Nothing here reads the net as a plane, and nothing is said of it away from the edge.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, Poly3, binomial};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{BernsteinForm, NurbsSurface, ParamAxis};
use scx_surface::{PcurveAim, PcurveFitError, Surface, spline_pcurve};

/// How many times a piece of the edge is halved before its bound is given up (the n-sided
/// patch's joins' own depth).
const MAX_DEPTH: u32 = 10;

/// A relative rounding above every one counted by hand here: the map into a cell, a unit
/// normal, and one level of knot insertion ([`cut_error`]).
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The bound of a span's coefficients' distance from the exact ones, cut out of controls no
/// larger than `largest` by knot insertion in directions of the degrees `degrees`.
///
/// Each new control is `(1 - a) P + a Q` of two earlier ones with `a` in `[0, 1]`: it passes on
/// no more than their own error, and adds its own roundings (the factor's three, its
/// complement's, two products' and a sum's, on terms no larger than `largest`), under
/// [`ROUNDING`] of `largest`. A span takes at most the degree of such levels at each of its two
/// ends. The error is of the size of the controls cut, not of the coefficients left, which
/// may be small by cancelling; one level more is for a rational net's products with its weights.
pub(crate) fn cut_error(largest: f64, degrees: impl IntoIterator<Item = usize>) -> f64 {
    let levels = degrees.into_iter().fold(1, |n, d| n + 2 * d);
    #[allow(clippy::cast_precision_loss)] // a few degrees
    let levels = levels as f64;
    ROUNDING * levels * largest
}

/// A flat edge proved on a face ([`flat_on`]).
#[derive(Debug, Clone)]
pub(crate) struct FlatOn {
    /// The edge's pcurve on the face, the one the rest is proved of.
    pub pcurve: Arc<NurbsCurve<2>>,
    /// The largest distance of its image from the edge at the same parameter, proved.
    pub off: f64,
    /// The largest angle between the face's normal and [`Self::normal`], proved, radians.
    #[cfg_attr(not(test), allow(dead_code))] // read by the tests
    pub turn: f64,
    /// The unit normal of the edge's plane on the side of the face's own `S_u x S_v`.
    pub normal: Vec3,
}

/// Why [`flat_on`] proves nothing.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FlatMiss {
    /// The handles do not span a plane, or do not both run forward.
    Handles,
    /// The face is no net.
    NoNet,
    /// No one pcurve holds the edge within the tolerance.
    OffFace,
    /// The face's normal leaves the edge's plane's along it.
    Turns,
    /// The bound was not reached: neither held nor refuted.
    Unproved,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped.
    Stopped,
}

/// The flat edge of controls `p`, `x`, `q` proved on `surface` (module docs) to `res`.
///
/// # Errors
///
/// [`FlatMiss`], naming what does not hold.
pub(crate) fn flat_on(
    surface: &Surface,
    [p, x, q]: [Point3; 3],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FlatOn, FlatMiss> {
    if !matches!(surface, Surface::Nurbs(_)) {
        return Err(FlatMiss::NoNet);
    }
    let tol = res.approx().mm();
    let unit = |v: Vec3| v.normalized().map(scx_num::math::UnitVec3::as_vec);
    let (h0, h1) = (x - p, q - x);
    let (Some(d0), Some(d1)) = (unit(h0), unit(h1)) else {
        return Err(FlatMiss::Handles);
    };
    // the turn from one handle to the other, short of a half turn: the plane they span is
    // known to `tol` over the edge's size, and the bisector runs forward along both
    let size = h0.length() + h1.length();
    let reach = [p, x, q]
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.to_vec().length()));
    let cross = d0.cross(d1);
    let stray = ROUNDING * reach * (1.0 / h0.length() + 1.0 / h1.length()) + ROUNDING;
    if !(cross.length() * tol > stray * size) {
        return Err(FlatMiss::Handles);
    }
    let (Some(normal), Some(ahead)) = (unit(cross), unit(d0 + d1)) else {
        return Err(FlatMiss::Handles);
    };
    if !(ahead.dot(d0) > stray && ahead.dot(d1) > stray) {
        return Err(FlatMiss::Handles);
    }
    let knots =
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).map_err(|_| FlatMiss::Handles)?;
    let points = [p, x, q].map(Point3::to_array).to_vec();
    let edge = NurbsCurve::new(knots, points, None).map_err(|_| FlatMiss::Handles)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(FlatMiss::Handles)?;
    let edge = Curve::Nurbs(Arc::new(edge));
    flat_along(
        surface,
        (&edge, over),
        (normal, ahead, size),
        res,
        budget,
        stop,
    )
}

/// The plane `curve` over `over` proved on the net `surface` as [`flat_on`] proves its
/// quadratic: `normal` its plane's unit normal, either way, `ahead` a unit direction it runs
/// forward along everywhere, and `size` the length over which the net's tangent plane may
/// leave the curve's by at most the tolerance. A swept turn's arc on a floor stored as a net is
/// held so ([`crate::corner`], row `PF7014`): the ball about it touches the net all along.
///
/// # Errors
///
/// [`FlatMiss`], naming what does not hold.
pub(crate) fn flat_along(
    surface: &Surface,
    (curve, over): (&Curve, Extent1d),
    (normal, ahead, size): (Vec3, Vec3, f64),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FlatOn, FlatMiss> {
    let tol = res.approx().mm();
    if !matches!(surface, Surface::Nurbs(_)) {
        return Err(FlatMiss::NoNet);
    }
    let fit = spline_pcurve(
        curve,
        surface,
        over,
        PcurveAim::within(tol),
        res,
        budget,
        stop,
    )
    .map_err(|e| match e {
        PcurveFitError::Exhausted(x) => FlatMiss::Exhausted(x),
        PcurveFitError::Stopped => FlatMiss::Stopped,
        PcurveFitError::AtAim { .. } => FlatMiss::Unproved,
        _ => FlatMiss::OffFace,
    })?;
    let (turn, normal) = held_normal(
        surface,
        &fit.pcurve,
        (normal, ahead, tol / size),
        budget,
        stop,
    )?;
    Ok(FlatOn {
        pcurve: fit.pcurve,
        off: fit.bound,
        turn,
        normal,
    })
}

/// The largest angle between the net `surface`'s normal along the pcurve `pcurve` and the unit
/// `normal`, proved at most `most`, and `normal` on the side of the net's own `S_u x S_v`; the
/// lifted curve proved to run forward along `ahead` (module docs). The pcurve is polynomial.
///
/// # Errors
///
/// [`FlatMiss`], naming what does not hold.
pub(crate) fn held_normal(
    surface: &Surface,
    pcurve: &NurbsCurve<2>,
    (mut normal, ahead, most): (Vec3, Vec3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Vec3), FlatMiss> {
    let net: &NurbsSurface<3> = match surface {
        Surface::Nurbs(n) => n,
        _ => return Err(FlatMiss::NoNet),
    };
    if pcurve.weights().is_some() {
        return Err(FlatMiss::Unproved);
    }
    let spans = bezier_spans(pcurve).ok_or(FlatMiss::Unproved)?;
    let degree = pcurve.degree();
    let largest = |k: usize| {
        let all = pcurve.points().iter();
        all.filter_map(|c| c.get(k))
            .fold(0.0_f64, |m, x| m.max(x.abs()))
    };
    let cut = [0, 1].map(|k| cut_error(largest(k), [degree]));
    let cells = Cells::new(net);
    let mut pieces = Vec::with_capacity(spans.len());
    for span in spans.iter().rev() {
        let axis = |k: usize| -> Option<Bounded> {
            // the pcurve is polynomial (its weights are 1)
            let c = span
                .iter()
                .map(|(h, _)| h.get(k).copied())
                .collect::<Option<Vec<f64>>>()?;
            let f = Bernstein2::new(0, c.len().checked_sub(1)?, c).ok()?;
            let err = *cut.get(k)?;
            Some(Bounded { f, err })
        };
        let (Some(u), Some(v)) = (axis(0), axis(1)) else {
            return Err(FlatMiss::Unproved);
        };
        pieces.push(([u, v], 0u32));
    }
    // the side of the net the plane's normal is taken on, from the edge's start; the bound
    // below holds that side throughout
    if let Some(([u, v], _)) = pieces.last()
        && seen_turn(surface, [u.f.eval(0.0, 0.0), v.f.eval(0.0, 0.0)], normal)
            .is_some_and(|a| a > core::f64::consts::FRAC_PI_2)
    {
        normal = -normal;
    }
    let mut turn = 0.0_f64;
    while let Some((uv, depth)) = pieces.pop() {
        let mut held = Some(0.0_f64);
        // every cell the piece meets, each one paid for before it is made
        for cell in cells.meeting(&uv) {
            budget.charge(1).map_err(FlatMiss::Exhausted)?;
            if stop.is_set() {
                return Err(FlatMiss::Stopped);
            }
            let bound = Along::new(net, &cells, &cell, &uv)
                .ok_or(FlatMiss::Unproved)?
                .turn(normal, ahead)
                .filter(|a| *a <= most);
            held = held.zip(bound).map(|(a, b)| a.max(b));
            // one cell not held halves the piece whatever the others say
            if held.is_none() {
                break;
            }
        }
        if let Some(a) = held {
            turn = turn.max(a);
            continue;
        }
        // refuted at the piece's middle, by more than its coefficients' rounding could give
        let [u, v] = &uv;
        let (u, v) = (u.f.eval(0.0, 0.5), v.f.eval(0.0, 0.5));
        if let Some(seen) = seen_turn(surface, [u, v], normal)
            && seen > most * (1.0 + 1e-6) + 1e-12
        {
            return Err(FlatMiss::Turns);
        }
        if depth == MAX_DEPTH {
            return Err(FlatMiss::Unproved);
        }
        for half in [Half::Upper, Half::Lower] {
            pieces.push((
                uv.each_ref().map(|x| x.quarter(Half::Lower, half)),
                depth + 1,
            ));
        }
    }
    Ok((turn, normal))
}

/// The angle between the net `surface`'s normal at `uv` and `normal`, measured; `None` where it
/// has none.
fn seen_turn(surface: &Surface, [u, v]: [f64; 2], normal: Vec3) -> Option<f64> {
    let n = normal_inside(surface, Point2::new(u, v))?;
    Some(scx_num::fmath::atan2(
        n.cross(normal).length(),
        n.dot(normal),
    ))
}

/// `surface`'s unit normal at `uv`, taken onto its domain and read from inside it: at the far
/// end of a bounded domain a net has no span beyond to read. `None` where it has none.
pub(crate) fn normal_inside(surface: &Surface, uv: Point2) -> Option<Vec3> {
    let within = |d: ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) if x >= e.max() => (e.max(), Approach::Below),
        ParamDomain::Bounded(e) => (x.max(e.min()), Approach::Above),
        _ => (x, Approach::Above),
    };
    let d = surface.domain();
    let ((u, su), (v, sv)) = (within(d.u, uv.x), within(d.v, uv.y));
    surface.normal(Point2::new(u, v), [su, sv]).map(Vec3::from)
}

/// A net's knot cells.
struct Cells {
    u: Vec<f64>,
    v: Vec<f64>,
    /// The bound of a cell's homogeneous coordinates' and weights' distance from the exact
    /// ones ([`cut_error`]).
    errs: [f64; 4],
}

impl Cells {
    fn new(net: &NurbsSurface<3>) -> Self {
        let d = net.domain();
        let cuts = |axis, lo: f64, hi: f64| {
            let mut c: Vec<f64> = vec![lo, hi];
            c.extend(net.knots(axis).iter().copied());
            c.retain(|&x| lo <= x && x <= hi);
            c.sort_by(f64::total_cmp);
            c.dedup();
            c
        };
        let degrees = [ParamAxis::U, ParamAxis::V].map(|a| net.degree(a));
        let largest = |k: usize| {
            let weights = net.weights().map(scx_nurbs_surface::Net::points);
            let points = net.points().points().iter().enumerate();
            points.fold(0.0_f64, |m, (i, c)| {
                let w = weights.map_or(1.0, |w| w.get(i).copied().unwrap_or(f64::NAN));
                // the fourth is the weight itself; a NaN would be a net of unequal counts
                let x = (c.get(k).copied().unwrap_or(1.0) * w).abs();
                if x.is_nan() { f64::INFINITY } else { m.max(x) }
            })
        };
        Self {
            u: cuts(ParamAxis::U, d.x_min(), d.x_max()),
            v: cuts(ParamAxis::V, d.y_min(), d.y_max()),
            errs: [0, 1, 2, 3].map(|k| cut_error(largest(k), degrees)),
        }
    }

    /// The cells the hull of `uv` meets, one a knot line apart on either side taken in too;
    /// an end cell continued past the domain. Made one at a time, as they are asked for: the
    /// knots meet in a run on each axis, found without the cells between them.
    fn meeting(&self, uv: &[Bounded; 2]) -> impl Iterator<Item = Extent2d> + '_ {
        // the run of spans `x` meets
        let of = |cuts: &[f64], x: &Bounded| -> core::ops::Range<usize> {
            let (lo, hi) = (x.f.min_coefficient() - x.err, x.f.max_coefficient() + x.err);
            let spans = cuts.len().saturating_sub(1);
            // the span `[c_k, c_(k+1)]` is met where `c_k <= hi` and `lo <= c_(k+1)`
            let first = cuts.partition_point(|c| *c < lo).saturating_sub(1);
            let last = cuts.partition_point(|c| *c <= hi);
            first.min(spans.saturating_sub(1))..last.max(1).min(spans)
        };
        let [u, v] = uv;
        let (us, vs) = (of(&self.u, u), of(&self.v, v));
        let span = |cuts: &[f64], k: usize| Some((*cuts.get(k)?, *cuts.get(k + 1)?));
        us.flat_map(move |i| vs.clone().map(move |j| (i, j)))
            .filter_map(move |(i, j)| {
                let ((a, b), (c, d)) = (span(&self.u, i)?, span(&self.v, j)?);
                Extent2d::from_bounds(a, c, b, d)
            })
    }
}

/// One cell's normal and run along one piece of the pcurve, up to positive factors.
struct Along {
    /// `S_u x S_v`.
    normal: Bounded3,
    /// The lifted curve's derivative.
    run: Bounded3,
}

impl Along {
    fn new(
        net: &NurbsSurface<3>,
        cells: &Cells,
        cell: &Extent2d,
        uv: &[Bounded; 2],
    ) -> Option<Self> {
        let form = net.bernstein_over(cell).ok()?;
        // the pcurve in the cell's own [0, 1]
        let local = |x: &Bounded, lo: f64, hi: f64| -> Option<Bounded> {
            let shift = Bounded::exact(Bernstein2::constant(lo));
            let mut y = x.add_scaled(&shift, -1.0).ok()?.scale(1.0 / (hi - lo));
            y.err += ROUNDING * y.f.max_abs_coefficient();
            Some(y)
        };
        let [u, v] = uv;
        let s = local(u, cell.x_min(), cell.x_max())?;
        let r = local(v, cell.y_min(), cell.y_max())?;
        let maps = Maps::new(&form, &s, &r)?;
        let [cx, cy, cz] = form.coordinates() else {
            return None;
        };
        let [ex, ey, ez, ew] = cells.errs;
        let cut = |f: &Bernstein2, err: f64| Bounded { f: f.clone(), err };
        let c = [cut(cx, ex), cut(cy, ey), cut(cz, ez)];
        let point = maps.each(&c, Bounded::clone)?;
        let mut du = maps.each(&c, Bounded::deriv_u)?;
        let mut dv = maps.each(&c, Bounded::deriv_v)?;
        if let Some(w) = form.weight() {
            // `A_u w - A w_u`, `w²` times the partial
            let w = cut(w, ew);
            let (wt, wu, wv) = (
                maps.compose(&w)?,
                maps.compose(&w.deriv_u())?,
                maps.compose(&w.deriv_v())?,
            );
            if !(wt.f.min_coefficient() > wt.err) {
                return None;
            }
            let part = |a: &Bounded3, wa: &Bounded| -> Option<Bounded3> {
                times(a, &wt)?.sub(&times(&point, wa)?).ok()
            };
            du = part(&du, &wu)?;
            dv = part(&dv, &wv)?;
        }
        let run = times(&du, &s.deriv_v())?
            .add(&times(&dv, &r.deriv_v())?)
            .ok()?;
        Some(Self {
            normal: du.cross_wide(&dv).ok()?,
            run,
        })
    }

    /// The bound of the angle between the normal and the unit `normal`, where they are proved
    /// under a right angle apart and the run forward along `ahead`.
    fn turn(&self, normal: Vec3, ahead: Vec3) -> Option<f64> {
        let fixed = |v: Vec3| {
            Poly3::new(v.x, v.y, v.z).map(|x: &f64| Bounded::exact(Bernstein2::constant(*x)))
        };
        let least = |b: &Bounded| b.f.min_coefficient() - b.err;
        if !(least(&self.run.dot_wide(&fixed(ahead)).ok()?) > 0.0) {
            return None;
        }
        let m = fixed(normal);
        let along = self.normal.dot_wide(&m).ok()?;
        let off = self.normal.cross_wide(&m).ok()?;
        let low = least(&along);
        if !(low > 0.0) {
            return None;
        }
        // |N x m| / (N . m), a ratio of positive-denominator Bernstein forms: at most the
        // largest coefficient over the least one
        let big = |b: &Bounded| b.f.max_abs_coefficient() + b.err;
        let (x, y, z) = (big(&off.x), big(&off.y), big(&off.z));
        let tan = Vec3::new(x, y, z).length() / low;
        // the angle is under its tangent; `normal` itself is unit to rounding
        tan.is_finite().then_some(tan * (1.0 + ROUNDING) + ROUNDING)
    }
}

/// `a` each times `s`, its degrees not capped.
fn times(a: &Bounded3, s: &Bounded) -> Option<Bounded3> {
    Some(Poly3::new(
        a.x.mul_wide(s).ok()?,
        a.y.mul_wide(s).ok()?,
        a.z.mul_wide(s).ok()?,
    ))
}

/// The powers of a pcurve piece's coordinates in a cell, for composing the cell's forms with
/// it (Farin, *Curves and Surfaces for CAGD*, §5): `B_i^n(s) = C(n, i) s^i (1 - s)^(n - i)`.
struct Maps {
    s: [Vec<Bounded>; 2],
    r: [Vec<Bounded>; 2],
}

impl Maps {
    fn new(form: &BernsteinForm<3>, s: &Bounded, r: &Bounded) -> Option<Self> {
        let (p, q) = form.degrees();
        let powers = |x: &Bounded, n: usize| -> Option<[Vec<Bounded>; 2]> {
            let one = Bounded::exact(Bernstein2::constant(1.0));
            let other = one.add_scaled(x, -1.0).ok()?;
            let run = |y: &Bounded| -> Option<Vec<Bounded>> {
                let mut all = vec![one.clone()];
                for _ in 0..n {
                    all.push(all.last()?.mul_wide(y).ok()?);
                }
                Some(all)
            };
            Some([run(x)?, run(&other)?])
        };
        Some(Self {
            s: powers(s, p)?,
            r: powers(r, q)?,
        })
    }

    /// `f` along the piece.
    fn compose(&self, f: &Bounded) -> Option<Bounded> {
        let (p, q) = f.f.degrees();
        let basis = |[x, y]: &[Vec<Bounded>; 2], n: usize, i: usize| -> Option<Bounded> {
            let b = x.get(i)?.mul_wide(y.get(n.checked_sub(i)?)?).ok()?;
            Some(b.scale(binomial(n, i)))
        };
        let across = (0..=q)
            .map(|j| basis(&self.r, q, j))
            .collect::<Option<Vec<_>>>()?;
        let mut sum: Option<Bounded> = None;
        for i in 0..=p {
            let mut row: Option<Bounded> = None;
            for (j, b) in across.iter().enumerate() {
                let c = *f.f.coefficients().get(i * (q + 1) + j)?;
                // the coefficient's own error, on the basis' coefficients
                let mut term = b.scale(c);
                term.err += f.err * (b.f.max_abs_coefficient() + b.err);
                row = Some(match row {
                    None => term,
                    Some(r) => r.add(&term).ok()?,
                });
            }
            let term = basis(&self.s, p, i)?.mul_wide(&row?).ok()?;
            sum = Some(match sum {
                None => term,
                Some(s) => s.add(&term).ok()?,
            });
        }
        sum
    }

    /// Three forms, each first put through `of`, along the piece.
    fn each(&self, c: &[Bounded; 3], of: impl Fn(&Bounded) -> Bounded) -> Option<Bounded3> {
        let [x, y, z] = c.each_ref().map(|c| self.compose(&of(c)));
        Some(Poly3::new(x?, y?, z?))
    }
}

#[cfg(test)]
mod tests;
