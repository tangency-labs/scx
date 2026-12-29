// Written for solidcorex. Apache-2.0.
//! How far an offset's surface lies from the offset of the analytic surface its base stands
//! for ([`offset_excess`], row `PF6442`).
//!
//! A NURBS base within `delta` of an analytic surface `S` ([`super::on_analytic`]) does not by
//! itself put its offset by `d` within `delta` of `S`'s offset `S_d`: the offset moves along
//! the base's normal `n`, not `S`'s normal `m`, and a base within `delta` may lean from `S` by
//! any angle over a short enough stretch. With `theta` the angle between them, `f` the foot
//! on `S` of a base point and `h` the signed distance from `S_d`, the offset's point is the
//! point of height `delta` over `S_d` moved by `t = d (n - m)`, `|t| <= |d| theta`. `h`'s
//! gradient there is `m`, and `m . t = d (cos theta - 1)`; its second derivative along the
//! move is at most one over the distance from the focal set (an axis, a centre, a core
//! circle), which is at least `rho - |t|`, `rho` the least focal distance of `S_d` over the
//! piece less `delta`. So, where `|t| <= rho / 2`,
//!
//! ```text
//! |h| <= delta + |d| theta^2 / 2 + (d theta)^2 / rho
//! ```
//!
//! `theta` is bounded piece by piece from the certificate's own implicit form `G = N / D`: the
//! part of `grad G` in the base's tangent plane is at most `(|G_u| |S_v| + |G_v| |S_u|) / |S_u x
//! S_v|`, and the numerator `N` and its derivatives are as small as the base is near `S`, so the
//! bound is as tight as the base (rounding, for a quadric written exactly). `|S_u| / |S_u x S_v|`
//! and `|S_v| / |S_u x S_v|` are each bounded as one quotient, coefficient by coefficient
//! ([`max_ratio`]), so what grows alike in both over a piece (both tangents' lengths, the
//! distance from a pole, the weights) cancels rather than being read once at its largest and
//! once at its least. `grad G` is along
//! `m` for a plane, a sphere and a cylinder; for a cone and a torus it leans from it by a
//! multiple of `delta`, which is added. A piece not settled is halved, a fixed amount.
//!
//! # A pole
//!
//! Along a side drawn to one point (a sphere's pole, [`Boundary`](scx_nurbs_surface::Boundary) collapsed), the tangent along
//! the side, `G`'s slope along it and `S_u x S_v` all vanish, and the quotient above is `0 / 0`.
//! Each is a form that is zero on the side, so over a piece on it, with `t` the distance from the
//! side in the piece's own parameter, it is `t` times a form of one degree less ([`off_side`]).
//! `t` cancels, and the bound is the same one with those forms ([`Pole`]). The forms are zero on the side only
//! where it is one point as numbers, which the caller has proved
//! ([`NurbsSurface::one_point_exactly`]); a row spread by as little as a rounding leaves a remainder
//! that divided by `t` has no bound. A piece on two such sides is halved until it is on one.
//!
//! A cone's apex stays unproved: the cone has no normal there.

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::NurbsSurface;

use super::kind::{Forms, Local, Placed, radial_floor, residual};
use super::{EPS, defect, forms, local_net, max_ratio, sq};
use crate::error::SurfaceError;
use crate::nurbs_invert::{Hb, halved, patches, up};

/// The most pieces read in all: the excess of a net that needs more is not proved.
const MAX_PIECES: usize = 1 << 12;

/// A bound of `|d| theta^2 / 2 + (d theta)^2 / rho` (module docs) over the whole of `n`, a base
/// proved within `delta` of `placed`, offset by `d`, where it is at most `room`; `None` where
/// that is not proved. `outward` is whether the offset goes the way of the kind's outward
/// normal (away from its axis, centre or core). `n` stands for a surface whose homogeneous
/// coordinates are within `error` of its own, and the bound is of that surface; `poles` are the
/// sides of `n` that surface is proved to draw to one point exactly (`u`'s first and last, then
/// `v`'s).
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set, [`SurfaceError::Defect`] where a Bernstein form cannot be built.
pub(crate) fn offset_excess(
    net: (&NurbsSurface<3>, f64, [bool; 4]),
    placed: &Placed,
    delta: f64,
    (d, outward): (f64, bool),
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let d = d.abs();
    let excess = |Tilt { theta, rho }| {
        let t = up(d * theta);
        if !(t <= rho / 2.0) {
            return None;
        }
        let excess = up(up(t * theta / 2.0) + up(t * t / rho));
        excess.is_finite().then_some(excess)
    };
    worst(net, placed, delta, (d, outward), excess, room, budget, stop)
}

/// A bound of the angle `theta` (module docs) between the normals of `n`, a net proved within
/// `delta` of `placed`, and those of `placed`, over the whole of `n`, where it is at most `room`;
/// `None` where that is not proved. `n`, `error` and `poles` as [`offset_excess`]'s.
///
/// # Errors
///
/// As [`offset_excess`].
pub(crate) fn most_tilt(
    net: (&NurbsSurface<3>, f64, [bool; 4]),
    placed: &Placed,
    delta: f64,
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let theta = |t: Tilt| Some(t.theta);
    worst(net, placed, delta, (0.0, true), theta, room, budget, stop)
}

/// The largest `of` a piece's tilt over the whole of `n`, each piece halved until it is at most
/// `room`; `None` where one does not settle ([`offset_excess`]).
#[allow(clippy::too_many_arguments)] // the net, the kind, and what is asked of a piece
fn worst(
    (n, error, poles): (&NurbsSurface<3>, f64, [bool; 4]),
    placed: &Placed,
    delta: f64,
    offset: (f64, bool),
    of: impl Fn(Tilt) -> Option<f64>,
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let mut worst = 0.0_f64;
    let mut pieces = 0_usize;
    let poles = Poles(poles);
    let (lo, hi) = (n.domain().min(), n.domain().max());
    let ends = [lo.x, hi.x, lo.y, hi.y];
    for patch in patches(n) {
        let on = poles.on(ends, [patch.lo.x, patch.hi.x, patch.lo.y, patch.hi.y]);
        let carried: Vec<Hb> = patch
            .net
            .iter()
            .map(|(h, e)| (*h, e.map(|e| up(e + error))))
            .collect();
        let net = local_net(&carried, placed.origin, placed.axes);
        let mut stack = vec![(net, on, true)];
        while let Some((net, on, along_u)) = stack.pop() {
            if pieces >= MAX_PIECES {
                return Ok(None);
            }
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            pieces += 1;
            let e = match on.one() {
                Some(pole) => piece(&placed.local, &net, (patch.degrees, pole), delta, offset)?,
                None => None,
            };
            if let Some(e) = e.and_then(&of)
                && e <= room
            {
                worst = worst.max(e);
                continue;
            }
            let (a, b) = halved(&net, patch.degrees, along_u);
            let (on_a, on_b) = on.halved(along_u);
            stack.push((b, on_b, !along_u));
            stack.push((a, on_a, !along_u));
        }
    }
    Ok(Some(worst))
}

/// The one side of a piece drawn to a point (module docs), where it has one.
#[derive(Clone, Copy)]
enum Pole {
    None,
    /// A side at an end of `u`: its last (`true`) or its first.
    U(bool),
    /// A side at an end of `v`.
    V(bool),
}

/// Which sides of a piece are drawn to a point: `u`'s first and last, then `v`'s.
#[derive(Clone, Copy)]
struct Poles([bool; 4]);

impl Poles {
    /// Those of a patch with the ends `at` of a surface with these and the ends `ends`.
    #[allow(clippy::float_cmp)] // a patch's end is the knot itself
    fn on(self, ends: [f64; 4], at: [f64; 4]) -> Self {
        let [a, b, c, d] = self.0;
        let [ea, eb, ec, ed] = ends;
        let [pa, pb, pc, pd] = at;
        Self([a && ea == pa, b && eb == pb, c && ec == pc, d && ed == pd])
    }

    /// Those of the two halves in `u` or in `v`.
    const fn halved(self, along_u: bool) -> (Self, Self) {
        let [a, b, c, d] = self.0;
        if along_u {
            (Self([a, false, c, d]), Self([false, b, c, d]))
        } else {
            (Self([a, b, c, false]), Self([a, b, false, d]))
        }
    }

    /// The one pole side, or none; `None` with more than one.
    const fn one(self) -> Option<Pole> {
        match self.0 {
            [false, false, false, false] => Some(Pole::None),
            [true, false, false, false] => Some(Pole::U(false)),
            [false, true, false, false] => Some(Pole::U(true)),
            [false, false, true, false] => Some(Pole::V(false)),
            [false, false, false, true] => Some(Pole::V(true)),
            _ => None,
        }
    }
}

/// The largest `|f|` over the piece.
fn sup(f: &Bounded) -> f64 {
    up(f.f.max_abs_coefficient() + f.err)
}

/// The least `f` over the piece, 0 where none above it is proved.
fn inf(f: &Bounded) -> f64 {
    let m = (f.f.min_coefficient() - f.err) * (1.0 - 2.0 * EPS);
    if f.is_finite() && m > 0.0 { m } else { 0.0 }
}

/// `a * b - c * e`.
fn cross_term(a: &Bounded, b: &Bounded, c: &Bounded, e: &Bounded) -> Result<Bounded, SurfaceError> {
    Ok(defect(defect(a.mul(b))?.sub(&defect(c.mul(e))?))?)
}

/// `f / t`, `f` zero on the pole's side and `t` the distance from it (module docs); `f` itself
/// with no pole. `f` is zero there exactly ([`offset_excess`]'s `poles`), so its side's own
/// coefficients, zero but for their rounding, are taken as zero.
/// `None` where `f` is constant across the side.
fn off_side(f: &Bounded, pole: Pole) -> Result<Option<Bounded>, SurfaceError> {
    let over_last = |f: &Bounded| {
        let (du, dv) = f.f.degrees();
        let mut c = f.f.coefficients().to_vec();
        for last in c.iter_mut().skip(dv).step_by(dv + 1) {
            *last = 0.0;
        }
        let zeroed = Bounded {
            f: defect(Bernstein2::new(du, dv, c))?,
            err: f.err,
        };
        Ok::<_, SurfaceError>(zeroed.div_v1())
    };
    Ok(match pole {
        Pole::None => Some(f.clone()),
        Pole::V(true) => over_last(f)?,
        Pole::V(false) => over_last(&f.flip_v())?.map(|q| q.flip_v()),
        Pole::U(true) => over_last(&f.transpose_uv())?.map(|q| q.transpose_uv()),
        Pole::U(false) => over_last(&f.transpose_uv().flip_v())?.map(|q| q.flip_v().transpose_uv()),
    })
}

/// `f` written in the degrees `(du, dv)`, at least its own.
fn raised(f: &Bounded, (du, dv): (usize, usize)) -> Result<Bounded, SurfaceError> {
    let (a, b) = f.f.degrees();
    if (a, b) == (du, dv) {
        return Ok(f.clone());
    }
    let ones = vec![1.0; (du - a + 1) * (dv - b + 1)];
    let ones = defect(Bernstein2::new(du - a, dv - b, ones))?;
    Ok(defect(f.mul(&Bounded::exact(ones)))?)
}

/// An upper bound of `|s| / area` over the piece, or `None` where `area` is not proved positive.
fn per_area(s: &[Bounded; 3], area: &Bounded) -> Result<Option<f64>, SurfaceError> {
    let (au, av) = area.f.degrees();
    let mut q = 0.0_f64;
    for c in s {
        let (cu, cv) = c.f.degrees();
        let at = (au.max(cu), av.max(cv));
        let Some(m) = max_ratio(&raised(c, at)?, &raised(area, at)?) else {
            return Ok(None);
        };
        q = up(q + up(m * m));
    }
    Ok(Some(up(q.sqrt())))
}

/// What a piece says of its normals.
struct Tilt {
    /// An upper bound of their angle to the kind's.
    theta: f64,
    /// [`Lean::rho`].
    rho: f64,
}

/// The [`Tilt`] of one piece, or `None` where it has none.
fn piece(
    local: &Local,
    net: &[Hb],
    (degrees, pole): ((usize, usize), Pole),
    delta: f64,
    (d, outward): (f64, bool),
) -> Result<Option<Tilt>, SurfaceError> {
    let [x, y, z, w] = forms(net, degrees)?;
    let f = Forms { x, y, z, w };
    let Some(Lean { grad, skew, rho }) = lean(local, net, delta, (d, outward)) else {
        return Ok(None);
    };
    if !(inf(&f.w) > 0.0) {
        return Ok(None);
    }
    // |G_u| and |G_v|: (N_u D - N D_u) / D^2
    let (num, den) = residual(local, &f)?;
    let d0 = inf(&den);
    if !(d0 > 0.0) {
        return Ok(None);
    }
    // `N_k D - N D_k` is formed before it is bounded, so what the weights' own slope adds to
    // the two products cancels; that of the parameter along a pole's side is by the distance
    // from the side
    let slope = |nk: &Bounded, dk: &Bounded, runs: bool| {
        let k = cross_term(nk, &den, &num, dk)?;
        let k = if runs { off_side(&k, pole)? } else { Some(k) };
        Ok::<_, SurfaceError>(k.map(|k| up(sup(&k) * (1.0 + 16.0 * EPS) / (d0 * d0))))
    };
    // along a side at an end of `v` it is `u` that runs
    let (u_runs, v_runs) = (matches!(pole, Pole::V(_)), matches!(pole, Pole::U(_)));
    let (Some(gu), Some(gv)) = (
        slope(&num.deriv_u(), &den.deriv_u(), u_runs)?,
        slope(&num.deriv_v(), &den.deriv_v(), v_runs)?,
    ) else {
        return Ok(None);
    };
    // S_u and S_v by w^2
    let of = |wk: &Bounded, d: fn(&Bounded) -> Bounded| -> Result<[Bounded; 3], SurfaceError> {
        Ok([
            cross_term(&d(&f.x), &f.w, &f.x, wk)?,
            cross_term(&d(&f.y), &f.w, &f.y, wk)?,
            cross_term(&d(&f.z), &f.w, &f.z, wk)?,
        ])
    };
    let su = of(&f.w.deriv_u(), Bounded::deriv_u)?;
    let sv = of(&f.w.deriv_v(), Bounded::deriv_v)?;
    // S_u x S_v by w^4, along its own direction at the piece's middle
    let [ux, uy, uz] = &su;
    let [vx, vy, vz] = &sv;
    let c = [
        cross_term(uy, vz, uz, vy)?,
        cross_term(uz, vx, ux, vz)?,
        cross_term(ux, vy, uy, vx)?,
    ];
    let [cx, cy, cz] = &c;
    let mid = Vec3::new(
        cx.f.eval(0.5, 0.5),
        cy.f.eval(0.5, 0.5),
        cz.f.eval(0.5, 0.5),
    );
    let len = mid.length();
    if !(len.is_finite() && len > 0.0) {
        return Ok(None);
    }
    let e = mid / len;
    let along = defect(defect(cx.scale(e.x).add_scaled(cy, e.y))?.add_scaled(cz, e.z))?;
    // |S_u| and |S_v| by the area, each with the forms' weights made one: `w^4 S_u` over
    // `w^4 |S_u x S_v|`. The tangent along a pole's side and the area are both by the distance
    // from it, which cancels; the slope along the side, by it too, goes with the other tangent
    let Some(area) = off_side(&along, pole)? else {
        return Ok(None);
    };
    let w2 = sq(&f.w)?;
    let by_area = |s: &[Bounded; 3], runs: bool| {
        let mut by = Vec::with_capacity(3);
        for c in s {
            let c = defect(c.mul(&w2))?;
            let Some(c) = (if runs { off_side(&c, pole)? } else { Some(c) }) else {
                return Ok(None);
            };
            by.push(c);
        }
        let Ok(by) = <[Bounded; 3]>::try_from(by) else {
            return Ok(None);
        };
        per_area(&by, &area)
    };
    let (Some(lu), Some(lv)) = (by_area(&su, u_runs)?, by_area(&sv, v_runs)?) else {
        return Ok(None);
    };
    let sine = up((gu * lv + gv * lu) / grad * (1.0 + 16.0 * EPS));
    // `asin s <= s + s^3 / 3` up to a half: `(asin s / s - 1) / s^2` grows with `s` and is
    // `4 (pi / 3 - 1) < 0.19` there
    if !(sine <= 0.5) {
        return Ok(None);
    }
    let theta = up(sine * (1.0 + sine * sine / 3.0) * (1.0 + 4.0 * EPS) + skew);
    Ok(theta.is_finite().then_some(Tilt { theta, rho }))
}

/// What a kind's implicit form says of its normal over a piece within `delta` of it.
struct Lean {
    /// A positive lower bound of `|grad G|`.
    grad: f64,
    /// An upper bound of the angle between `grad G` and the kind's normal at the foot.
    skew: f64,
    /// A positive lower bound of the offset surface's focal distance, less `delta`.
    rho: f64,
}

/// The [`Lean`] of [`residual`]'s form (module docs), or `None` where the piece reaches the
/// kind's singular set.
fn lean(local: &Local, net: &[Hb], delta: f64, (d, outward): (f64, bool)) -> Option<Lean> {
    let less = 1.0 - 16.0 * EPS;
    let moved = |rho: f64| if outward { rho + d } else { rho - d };
    let l = match *local {
        Local::Plane => Lean {
            grad: 1.0,
            skew: 0.0,
            rho: f64::INFINITY,
        },
        // `G = |p|^2 - r^2`, `|p|` the distance from the centre or the axis
        Local::Sphere { r } | Local::Cylinder { r } => Lean {
            grad: 2.0 * (r - delta) * less,
            skew: 0.0,
            rho: (moved(r) - delta) * less,
        },
        // `G = rho^2 - s^2`, `s = r + k z`: `grad G = 2 (rho, -k s)`, against `(1, -k)`; a
        // point within `delta` has `|rho - s| <= delta sqrt(1 + k^2)`
        Local::Cone { k, .. } => {
            let c = (1.0 + k * k).sqrt();
            let slack = up(delta * c * (1.0 + 4.0 * EPS));
            let least = (radial_floor(net) - 2.0 * slack) * less;
            if !(least > 0.0) {
                return None;
            }
            Lean {
                grad: 2.0 * least * c * less,
                skew: up(2.0 * slack / least),
                // along the normal, the axis is `rho sqrt(1 + k^2)` away
                rho: (moved(least * c) - delta) * less,
            }
        }
        // `G = (a^2 - r^2)(b^2 - r^2)`, `a` and `b` the distances from the near and the far
        // side of the core in the meridian plane: `grad G = 2 a (b^2 - r^2) m + 2 b (a^2 - r^2)
        // m'`, `m` and `m'` unit
        Local::Torus { big, small } => {
            let b = (2.0 * big - small - delta, 2.0 * big + small + delta);
            let lead = 2.0 * (small - delta) * (b.0 * b.0 - small * small) * less;
            let other = up(2.0 * b.1 * delta * (2.0 * small + delta) * (1.0 + 16.0 * EPS));
            let grad = (lead - other) * less;
            if !(small > delta && b.0 > small && grad > 0.0) {
                return None;
            }
            Lean {
                grad,
                skew: up(2.0 * other / grad),
                rho: (moved(small).min(big - moved(small)) - delta) * less,
            }
        }
    };
    (l.grad > 0.0 && l.rho > 0.0).then_some(l)
}
