// Written for solidcorex. Apache-2.0.
//! What the kinds built on a base surface share ([`InVolume`](super::InVolume) and
//! [`Offset`](super::Offset)): the base read in any [`Trig`] scalar cut at its breaks, the
//! breaks a fit cuts at, a placement in any ring, a domain run the other way, a net mapped by
//! an affine map with its bound grown, and the bound on how deeply offsets nest.
//!
//! # Nesting
//!
//! An offset reads its base in a dual over the caller's scalar ([`D1`](super::dual::D1)),
//! so an offset whose base holds an offset reads that one in a dual of a dual. The types
//! grow with the depth, so the depth is bounded in the type: every read of a procedural
//! surface carries a [`Depth`], the offsets its base may still hold, and an offset read at
//! depth `S<N>` reads its base at `N`. [`Top`] allows [`MAX_NESTING`] offsets in a chain of
//! bases (through in-volume surfaces too); a base nested deeper is refused when the surface
//! is made ([`ProceduralError::Nested`](super::ProceduralError::Nested)), so no read ever
//! reaches [`Z`]'s undefined value.

use core::marker::PhantomData;

use scx_curve::arcs::Arcs;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::{Affine, Vec3};
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Definition, Offset, Procedural, ProceduralError};
use crate::error::SurfaceError;
use crate::{Surface, cone, sphere, torus};

/// The offsets a chain of bases may hold, the surface's own included.
pub(crate) const MAX_NESTING: usize = 3;

/// The offsets a read may still pass through (module docs).
pub(crate) trait Depth {
    /// One fewer.
    type Prev: Depth;
    /// The offset `o` at `(u, v)`, its base read one level down; undefined at [`Z`].
    fn offset<T: Trig>(o: &Offset, u: T, v: T) -> Point3<T>;
}

/// No offset left.
pub(crate) struct Z;

/// One more than `N`.
pub(crate) struct S<N>(PhantomData<N>);

/// [`MAX_NESTING`] offsets.
pub(crate) type Top = S<S<S<Z>>>;

impl Depth for Z {
    type Prev = Self;
    fn offset<T: Trig>(_: &Offset, _: T, _: T) -> Point3<T> {
        Point3::new(T::undefined(), T::undefined(), T::undefined())
    }
}

impl<N: Depth> Depth for S<N> {
    type Prev = N;
    fn offset<T: Trig>(o: &Offset, u: T, v: T) -> Point3<T> {
        o.eval_at::<T, N>(u, v)
    }
}

/// The offsets in `s`'s chain of bases, its own included.
pub(crate) fn nesting(s: &Surface) -> usize {
    match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => 1 + nesting(o.base()),
            Definition::InVolume(v) => nesting(v.base()),
            _ => 0,
        },
        _ => 0,
    }
}

/// [`ProceduralError::Nested`] where a surface over `base` adding `own` offsets would pass
/// [`MAX_NESTING`].
pub(crate) fn check_nesting(base: &Surface, own: usize) -> Result<(), ProceduralError> {
    let depth = nesting(base) + own;
    if depth > MAX_NESTING {
        return Err(ProceduralError::Nested { depth });
    }
    Ok(())
}

/// `a(p)` in any ring, in [`Affine::apply`]'s order.
pub(crate) fn placed<T: Ring>(a: &Affine, p: Point3<T>) -> Point3<T> {
    let ([x, y, z], t) = ([a.x_axis(), a.y_axis(), a.z_axis()], a.translation_part());
    let l = T::lift;
    Point3::new(
        l(t.x) + p.x * l(x.x) + p.y * l(y.x) + p.z * l(z.x),
        l(t.y) + p.x * l(x.y) + p.y * l(y.y) + p.z * l(z.y),
        l(t.z) + p.x * l(x.z) + p.y * l(y.z) + p.z * l(z.z),
    )
}

/// `(t', side')` for a direction read against the base's where `flip`: `-t`, the side turned.
pub(crate) fn flipped<T: Ranged>(t: T, side: Approach, flip: bool) -> (T, Approach) {
    if !flip {
        return (t, side);
    }
    let side = match side {
        Approach::Above => Approach::Below,
        Approach::Below => Approach::Above,
    };
    (-t, side)
}

/// The arcs an analytic or procedural base's formulas change at, in `axis`; `None` for a
/// plane's direction and a NURBS base (whose `point_over` cuts at its knots).
pub(crate) fn arcs(base: &Surface, axis: ParamAxis) -> Option<Arcs> {
    let u = axis == ParamAxis::U;
    match base {
        Surface::Cylinder(c) => u.then(|| c.arcs()),
        Surface::Cone(_) => u.then_some(cone::U),
        Surface::Sphere(_) => Some(if u { sphere::U } else { sphere::V }),
        Surface::Torus(_) => Some(torus::TURN),
        Surface::Procedural(p) => {
            let (cu, cv) = p.cuts(1);
            if u { cu.0 } else { cv.0 }
        }
        Surface::Plane(_) | Surface::Nurbs(_) => None,
    }
}

/// `base(u, v)` in any [`Trig`] scalar, each direction cut at the base's breaks
/// ([`arcs`]), each piece read with the formulas of the arc holding its middle, the pieces
/// joined; a point at a break reads the piece `side` picks. A procedural base is read at
/// depth `N`.
pub(crate) fn base_eval<T: Trig, N: Depth>(
    base: &Surface,
    u: T,
    v: T,
    side: [Approach; 2],
) -> Point3<T> {
    let undefined = Point3::new(T::undefined(), T::undefined(), T::undefined());
    if let Surface::Nurbs(n) = base {
        let [x, y, z] = n.point_over([u, v], side);
        return Point3::new(x, y, z);
    }
    let (Some(us), Some(vs)) = (
        pieces(u, arcs(base, ParamAxis::U), side[0]),
        pieces(v, arcs(base, ParamAxis::V), side[1]),
    ) else {
        return undefined;
    };
    let mut all: Option<Point3<T>> = None;
    for &(pu, nu) in &us {
        for &(pv, nv) in &vs {
            let near = Point2::new(nu, nv);
            let p = match base {
                Surface::Plane(s) => s.eval(pu, pv, near),
                Surface::Cylinder(s) => s.eval(pu, pv, near),
                Surface::Cone(s) => s.eval(pu, pv, near),
                Surface::Sphere(s) => s.eval(pu, pv, near),
                Surface::Torus(s) => s.eval(pu, pv, near),
                Surface::Procedural(s) => s.eval_at::<T, N>(pu, pv, near),
                Surface::Nurbs(_) => return undefined,
            };
            all = Some(match all {
                None => p,
                Some(a) => Point3::new(a.x.join(p.x), a.y.join(p.y), a.z.join(p.z)),
            });
        }
    }
    all.unwrap_or(undefined)
}

/// `t` cut at the breaks of `arcs` inside it, each piece with the parameter its formulas are
/// picked by (its middle; for a point, the point itself, or just below it where `side` is
/// [`Approach::Below`]). `None` where `t` is not a finite, ordered range.
fn pieces<T: Ranged>(t: T, arcs: Option<Arcs>, side: Approach) -> Option<Vec<(T, f64)>> {
    let (lo, hi) = t.ends();
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    if lo == hi {
        let near = if side == Approach::Below {
            lo.next_down()
        } else {
            lo
        };
        return Some(vec![(t, near)]);
    }
    let mut cuts = vec![lo];
    if let Some(a) = arcs {
        cuts.extend(a.breaks(lo, hi)?);
    }
    cuts.push(hi);
    Some(
        cuts.windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some((t.clip(a, b), a + (b - a) / 2.0)),
                _ => None,
            })
            .collect(),
    )
}

/// The parameters of `axis` inside `over` where the base may fail to be twice
/// differentiable: its arcs' breaks, a NURBS base's knots, a procedural base's net knots
/// (each on the copy of a closed net the box lies on). `None` where a net's lines there cannot be
/// told ([`NurbsSurface::knot_lines`]).
pub(crate) fn breaks(base: &Surface, axis: ParamAxis, over: Extent1d) -> Option<Vec<f64>> {
    let (lo, hi) = (over.min(), over.max());
    // On whichever copy of a closed net the box lies, with the places one copy meets the
    // next (PF826).
    let knots = |n: &NurbsSurface<3>| -> Option<Vec<f64>> {
        Some(n.knot_lines(axis, lo, hi)?.map(|k| k.at).collect())
    };
    let mut out = match base {
        Surface::Nurbs(n) => knots(n)?,
        Surface::Procedural(p) => {
            let mut k = knots(p.net())?;
            k.extend(inner_breaks(p, axis, over)?);
            k
        }
        _ => Vec::new(),
    };
    if let Some(b) = arcs(base, axis).and_then(|a| a.breaks(lo, hi)) {
        out.extend(b);
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Some(out)
}

/// A fitted kind's definition breaks where its base's does, not only at its net's knots: the
/// base's breaks over the box, mapped through the kind's flip.
fn inner_breaks(p: &Procedural, axis: ParamAxis, over: Extent1d) -> Option<Vec<f64>> {
    let (base, flip) = match p.definition() {
        Definition::InVolume(iv) => (iv.base(), iv.flip()),
        Definition::Offset(o) => (o.base(), o.flip()),
        _ => return Some(Vec::new()),
    };
    let [fu, fv] = flip;
    let flipped = if axis == ParamAxis::V { fv } else { fu };
    through_flip(over, flipped, |o| breaks(base, axis, o))
}

/// What `of` finds over `over` in a base's own parameter, read in a kind's parameter that runs
/// against the base's where `flip` (`t` is the base's `-t`): `of` asked over the negated box,
/// its parameters negated, in increasing order.
pub(crate) fn through_flip(
    over: Extent1d,
    flip: bool,
    of: impl FnOnce(Extent1d) -> Option<Vec<f64>>,
) -> Option<Vec<f64>> {
    if !flip {
        return of(over);
    }
    let mut out: Vec<f64> = of(over.negated())?.into_iter().map(|t| -t).collect();
    out.sort_by(f64::total_cmp);
    Some(out)
}

/// `d` run the other way: `t` in it exactly when `-t` is in the result.
pub(crate) fn negated(d: ParamDomain) -> ParamDomain {
    match d {
        ParamDomain::Periodic { period, base, .. } => {
            ParamDomain::periodic(period, -(base + period)).unwrap_or(d)
        }
        ParamDomain::Bounded(e) => {
            Extent1d::new(-e.max(), -e.min()).map_or(d, ParamDomain::Bounded)
        }
        ParamDomain::AtLeast { from, .. } => ParamDomain::at_most(-from).unwrap_or(d),
        ParamDomain::AtMost { to, .. } => ParamDomain::at_least(-to).unwrap_or(d),
        ParamDomain::Unbounded => ParamDomain::Unbounded,
    }
}

/// `net` under `a` and the bound `bound` of its gap from a definition grown to
/// `|A| bound + delta`, for `|A|` the Frobenius norm of the linear part and `delta` the
/// largest gap between a mapped control point and its exact image (outward intervals).
///
/// # Errors
///
/// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
/// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where the
/// grown bound is not finite.
pub(crate) fn mapped_net(
    net: &NurbsSurface<3>,
    bound: f64,
    a: &Affine,
) -> Result<(NurbsSurface<3>, f64), SurfaceError> {
    mapped_net_by(net, bound, a, false)
}

/// [`mapped_net`] for a stated estimate that no reader proves again (a deferred net's, row
/// PF4513): `|A|` the smaller of the Frobenius norm and a bound on the spectral norm, the
/// root of `A^T A`'s largest absolute row sum (Gershgorin, outward intervals), one to the
/// rounding for a rigid motion where the Frobenius norm is the root of three.
///
/// # Errors
///
/// As [`mapped_net`].
pub(crate) fn mapped_estimate(
    net: &NurbsSurface<3>,
    estimate: f64,
    a: &Affine,
) -> Result<(NurbsSurface<3>, f64), SurfaceError> {
    mapped_net_by(net, estimate, a, true)
}

/// [`mapped_net`], with the spectral bound taken where `spectral` ([`mapped_estimate`]).
fn mapped_net_by(
    net: &NurbsSurface<3>,
    bound: f64,
    a: &Affine,
    spectral: bool,
) -> Result<(NurbsSurface<3>, f64), SurfaceError> {
    if !a.is_finite() {
        return Err(SurfaceError::MapNotFinite);
    }
    let out = net.transformed(a).map_err(SurfaceError::Nurbs)?;
    let lin = [a.x_axis(), a.y_axis(), a.z_axis()];
    let t = a.translation_part();
    let mut norm = lin
        .iter()
        .flat_map(|c| [c.x, c.y, c.z])
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x).sqr())
        .sqrt();
    if spectral {
        let column = |c: Vec3| [Ivl::from(c.x), Ivl::from(c.y), Ivl::from(c.z)];
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let cols = lin.map(column);
        let rows = cols
            .iter()
            .map(|&a| {
                cols.iter()
                    .fold(Ivl::from(0.0), |s, &b| s + Ivl::new(0.0, dot(a, b).mag()))
                    .hi
            })
            .fold(0.0_f64, f64::max);
        let bound = Ivl::new(0.0, rows).sqrt().hi;
        if bound < norm.hi {
            norm = Ivl::from(bound);
        }
    }
    let mut delta2 = Ivl::from(0.0);
    let homogeneous = out.weights().zip(out.weighted_points());
    let old = net.points().points();
    for (k, (&[px, py, pz], &q)) in old.iter().zip(out.points().points()).enumerate() {
        let (px, py, pz) = (Ivl::from(px), Ivl::from(py), Ivl::from(pz));
        let image = |t: f64, x: f64, y: f64, z: f64| {
            Ivl::from(t) + px * Ivl::from(x) + py * Ivl::from(y) + pz * Ivl::from(z)
        };
        let [x, y, z] = lin;
        let exact = [
            image(t.x, x.x, y.x, z.x),
            image(t.y, x.y, y.y, z.y),
            image(t.z, x.z, y.z, z.z),
        ];
        // A rational net's effective point is its homogeneous point over its weight.
        let eff = match homogeneous {
            Some((w, wp)) => {
                let wk = Ivl::from(w.points().get(k).copied().unwrap_or(f64::NAN));
                let h = wp.points().get(k).copied().unwrap_or([f64::NAN; 3]);
                h.map(|c| Ivl::from(c) / wk)
            }
            None => q.map(Ivl::from),
        };
        let e2 = eff
            .iter()
            .zip(exact)
            .fold(Ivl::from(0.0), |s, (&e, x)| s + (e - x).sqr());
        delta2 = Ivl::new(delta2.lo.max(e2.lo), delta2.hi.max(e2.hi));
    }
    let grown = (norm * Ivl::from(bound) + Ivl::from(delta2.hi).sqrt()).hi;
    if !grown.is_finite() {
        return Err(SurfaceError::Procedural(ProceduralError::NotFinite));
    }
    Ok((out, grown))
}
