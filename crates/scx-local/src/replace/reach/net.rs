// Written for solidcorex. Apache-2.0.
//! The kept NURBS face beside a local replacement as a net, and where an edge's normal
//! sections meet it (offset-loops reach slices R5 and R6, research 88; the pin's
//! `offset_executive::reach::net`).
//!
//! **The net as continued.** The pin's net is its surface over its knots and, past each side,
//! the Ruled extension its offset executive builds (tangent lines from the side, in two weight
//! forms, both enclosed). scx continues a kept NURBS face Ruled too (`Work::widen`,
//! [`scx_surface::extend_ruled_by_margin`], row PF2416), but the meetings that size the
//! margin are still read here on the natural continuation: past a side, the surface's end
//! span's own polynomial carried on, and a periodic direction is not continued but runs on
//! round its seam. The two agree to first order at the side, and the margin only sizes the
//! continuation (a short one costs a refusal, never a wrong body); modelling the Ruled
//! extension here (the pin's `Lines`, `kappa`, `Form`, `Part::Past`) is row PF2429. So the
//! net here is the surface's polynomial pieces, continued past the domain
//! ([`scx_nurbs_surface::NurbsSurface::partials_over_continued`]) and wrapped by whole periods
//! round a seam ([`Net::parts`], the pin's closed arm of `Net::parts`). The pin's `Lines`,
//! `kappa`, `kappa2`, `Form` and `Part::Past` model the Ruled extension and are replaced by
//! that continuation; its `continues`/`jet_as_built` (a revolution's turn continued only
//! within the tolerance) have no case: every point a box holds is on the continued surface.
//! A meeting past the margin the face is then continued by is still on that surface; the
//! margin is sized from these meetings, so it reaches them.
//!
//! **Meetings.** A meeting is proved by Krawczyk's operator ([`scx_algo::krawczyk`]): a
//! box about Newton's root whose image lies strictly inside it holds a root, whatever the
//! edge parameter in the enclosures. Along a piece of edge the root's first-order motion is
//! taken out (a linear predictor), so the residual box shrinks with the square of the piece
//! (the pin's `line_meets_piece` and `section_quadric_meets`):
//!
//! - [`line_meets_piece`]: a plane's trace in the normal section, `x0(t) + tau u(t)`, meets
//!   the net at `(u, v, tau)`;
//! - [`section_quadric_meets`]: the normal section and a quadric meet the net at `(u, v)`.
//!
//! Newton's start is carried from piece to piece ([`Guess`]); where none is carried, or the
//! carried one leads nowhere, the foot of the section's point on the net from the edge's own
//! parameters there ([`Net::foot`]). The start only steers Newton: what is proved is
//! decided by the box alone.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, krawczyk, newton};
use scx_num::interval::Ivl;
use scx_num::jet::norm;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_ssi::general::axial::{Axial, on_nappe, value_and_gradient};
use scx_surface::Surface;

use super::bound::{Tangent, plane_distance};

/// A point or vector enclosed.
pub(super) type I3 = Vec3<Ivl>;

/// The value of a callback that cannot fail.
fn sure<T>(r: Result<T, Infallible>) -> T {
    match r {
        Ok(t) => t,
        Err(e) => match e {},
    }
}

/// A point enclosure of `v`.
pub(super) fn point(v: Vec3) -> I3 {
    v.map(Ivl::from)
}

/// The middle of each component.
pub(super) fn middle(a: I3) -> Vec3 {
    a.map(Ivl::mid)
}

fn array(a: I3) -> [Ivl; 3] {
    [a.x, a.y, a.z]
}

/// An upper bound on the length of every vector in `a`.
pub(super) fn length_bound(a: I3) -> f64 {
    norm([a.x.mag(), a.y.mag(), a.z.mag()].map(Ivl::from)).hi
}

/// Each component of `a` met with `b`'s, `b`'s where they do not overlap or `a`'s is not a
/// number (the pin's `intersect3`).
fn meet3(a: I3, b: I3) -> I3 {
    let one = |a: Ivl, b: Ivl| {
        if a.lo.is_nan() || a.hi.is_nan() {
            return b;
        }
        if b.lo.is_nan() || b.hi.is_nan() {
            return a;
        }
        let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { b }
    };
    Vec3::new(one(a.x, b.x), one(a.y, b.y), one(a.z, b.z))
}

/// A net's point and first partials over a box of its parameters, enclosed.
#[derive(Debug, Clone, Copy)]
pub(super) struct Jet {
    pub(super) p: I3,
    pub(super) su: I3,
    pub(super) sv: I3,
}

impl Jet {
    fn hull(self, o: Self) -> Self {
        let h = |a: I3, b: I3| Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z));
        Self {
            p: h(self.p, o.p),
            su: h(self.su, o.su),
            sv: h(self.sv, o.sv),
        }
    }
}

/// A kept NURBS surface as continued (module docs).
#[derive(Debug, Clone, Copy)]
pub(super) struct Net<'s> {
    n: &'s NurbsSurface<3>,
    /// The parameter range of each periodic direction (u, v); `None` where it is open.
    period: [Option<(f64, f64)>; 2],
}

/// Newton's starts, carried from one piece of an edge to the next: the last root of a line
/// meeting, the last root of a quadric meeting, and the parameters of the last foot (first
/// those of the edge's start on the net).
#[derive(Debug, Clone)]
pub(super) struct Guess {
    pub(super) line: Option<[f64; 3]>,
    pub(super) section: Option<[f64; 2]>,
    pub(super) foot: [f64; 2],
}

impl Guess {
    /// Starts from the parameters `foot` on the net.
    pub(super) fn from(foot: [f64; 2]) -> Self {
        Self {
            line: None,
            section: None,
            foot,
        }
    }
}

impl<'s> Net<'s> {
    /// `s` as a net: a NURBS surface; `None` for any other kind (scx continues no other, so
    /// the pin's nets of an extrusion, a revolution or an offset have no case here).
    pub(super) fn of(s: &'s Surface) -> Option<Self> {
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let d = n.domain();
        let range = |axis: ParamAxis, e: scx_num::extent1d::Extent1d| {
            n.period(axis).map(|_| (e.min(), e.max()))
        };
        Some(Self {
            n,
            period: [
                range(ParamAxis::U, d.x_interval()),
                range(ParamAxis::V, d.y_interval()),
            ],
        })
    }

    /// Whether the net closes in a direction.
    pub(super) fn is_closed(&self) -> bool {
        self.period.iter().any(Option::is_some)
    }

    /// The parts of `t` in direction `axis` (0 for u): `t` itself in an open direction (on
    /// the pieces continued past the domain); in a closed one, at most one period, moved by
    /// whole turns to start on the range and each part past an end taken round the seam by
    /// one period (the pin's closed arm of `Net::parts`, its moves rounded outward). `None`
    /// for a range not finite and in order, or wider than the period.
    fn parts(&self, axis: usize, t: Ivl) -> Option<Vec<Ivl>> {
        let (a, b) = (t.lo, t.hi);
        if !(a <= b && a.is_finite() && b.is_finite()) {
            return None;
        }
        let Some((r0, r1)) = *self.period.get(axis)? else {
            return Some(vec![t]);
        };
        let period = r1 - r0;
        if period.is_nan() || period <= 0.0 || b - a > period {
            return None;
        }
        let wrap = Ivl::from(r1) - Ivl::from(r0);
        let (a, b) = if r0 <= a && a < r1 {
            (a, b)
        } else {
            let turns = Ivl::from(((a - r0) / period).floor());
            let moved = Ivl::new(a, b) - turns * wrap;
            (moved.lo, moved.hi)
        };
        if !(a <= b && a.is_finite() && b.is_finite()) {
            return None;
        }
        let mut out = Vec::with_capacity(2);
        if a < r0 {
            let hi = if b < r0 {
                (Ivl::from(b) + wrap).hi.min(r1)
            } else {
                r1
            };
            out.push(Ivl::new((Ivl::from(a) + wrap).lo.min(hi), hi));
        }
        let (c0, c1) = (a.max(r0), b.min(r1));
        if c0 <= c1 {
            out.push(Ivl::new(c0, c1));
        }
        if b > r1 {
            let lo = if a > r1 {
                (Ivl::from(a) - wrap).lo.max(r0)
            } else {
                r0
            };
            out.push(Ivl::new(lo, (Ivl::from(b) - wrap).hi.max(lo)));
        }
        out.iter()
            .all(|p| p.lo >= r0 && p.hi <= r1 && p.lo <= p.hi)
            .then_some(out)
    }

    /// The point and first partials over the box `u x v`, enclosed: the hull of each part's
    /// ([`Net::parts`]), each on its pieces as continued, about the surface's point at the
    /// part's middle (narrow far from the origin, the pin's `jet_near`). `None` where a
    /// part's weights are not proved positive or a range is not usable.
    pub(super) fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let (us, vs) = (self.parts(0, u)?, self.parts(1, v)?);
        let mut out: Option<Jet> = None;
        for &pu in &us {
            for &pv in &vs {
                let j = self
                    .n
                    .partials_over_continued::<1>([pu, pv], 0, About::Middle)
                    .ok()?;
                let jet = Jet {
                    p: Vec3::from(j.point()),
                    su: Vec3::from(j.get(1, 0)?),
                    sv: Vec3::from(j.get(0, 1)?),
                };
                out = Some(out.map_or(jet, |h| h.hull(jet)));
            }
        }
        out
    }

    /// The point and first partials at `(u, v)` as numbers (Newton's steps only): the
    /// surface's own jet, which continues the end pieces past an open end and takes a
    /// closed direction home by whole periods, as [`Net::jet`] does.
    fn at(&self, u: f64, v: f64) -> Option<(Vec3, Vec3, Vec3)> {
        let j = self.n.jet::<1>([u, v], [Approach::Above; 2]).ok()?;
        let (p, su, sv) = (
            Vec3::from(j.point()),
            Vec3::from(j.get(1, 0)?),
            Vec3::from(j.get(0, 1)?),
        );
        let finite = |a: Vec3| a.x.is_finite() && a.y.is_finite() && a.z.is_finite();
        (finite(p) && finite(su) && finite(sv)).then_some((p, su, sv))
    }

    /// The foot of `x` on the net by Gauss-Newton steps from `start` (the pin's
    /// `Net::foot`'s descent; Newton's start only, so not proved). `None` where a step is
    /// not defined at the start.
    pub(super) fn foot(&self, x: Vec3, start: [f64; 2]) -> Option<[f64; 2]> {
        let [mut u, mut v] = start;
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let (g, gu, gv) = self.at(u, v)?;
            let r = g - x;
            let (a, b, c) = (gu.dot(gu), gu.dot(gv), gv.dot(gv));
            let det = a * c - b * b;
            if !(det.is_finite() && det > 0.0) {
                break;
            }
            let (e, f) = (r.dot(gu), r.dot(gv));
            let (nu, nv) = (u - (c * e - b * f) / det, v - (a * f - b * e) / det);
            if !(nu.is_finite() && nv.is_finite()) {
                break;
            }
            #[allow(clippy::float_cmp)] // a step that changes nothing
            let still = nu == u && nv == v;
            (u, v) = (nu, nv);
            if still {
                break;
            }
        }
        Some([u, v])
    }
}

/// A line `x0(t) + tau u(t)` over a piece `[t0, t1]` of an edge about its middle `tm`
/// (the pin's `LinePiece`): the point enclosures at `tm`, the centred enclosures and the
/// rates over the piece, the middle's values and rates as numbers (for Newton and the
/// predictor), and `dt = [t0 - tm, t1 - tm]`, which holds 0.
#[derive(Debug, Clone, Copy)]
pub(super) struct LinePiece {
    pub(super) x0_mid: I3,
    pub(super) u_mid: I3,
    pub(super) x0_over: I3,
    pub(super) dx0_over: I3,
    pub(super) u_over: I3,
    pub(super) du_over: I3,
    pub(super) mid_x0: Vec3,
    pub(super) mid_u: Vec3,
    pub(super) mid_dx0: Vec3,
    pub(super) mid_du: Vec3,
    pub(super) dt: Ivl,
}

/// The Newton root of `S(a, b) - mx0 - tau mu = 0` and the inverse of its Jacobian there
/// (the pin's `solve_line_root`): from the carried root, else (or where that leads nowhere)
/// from the foot of `mx0` on the net. On a closed net a carried root from the far side of
/// the loop may converge on a far crossing: where `|tau|` jumps past twice the carried one
/// and the pin's `1e-3`, Newton also runs from the foot and the nearer crossing is kept.
fn solve_line_root(
    net: &Net<'_>,
    mx0: Vec3,
    mu: Vec3,
    guess: &mut Guess,
) -> Option<([f64; 3], [[f64; 3]; 3])> {
    let at = |y: [f64; 3]| -> Result<scx_algo::krawczyk::Linearised<3>, Infallible> {
        let [a, b, tau] = y;
        Ok(net.at(a, b).map(|(p, su, sv)| {
            let f = p - mx0 - mu * tau;
            (
                [f.x, f.y, f.z],
                [
                    [su.x, su.y, su.z],
                    [sv.x, sv.y, sv.z],
                    [-mu.x, -mu.y, -mu.z],
                ],
            )
        }))
    };
    let from_foot = |foot: &mut [f64; 2]| -> Option<[f64; 3]> {
        let [u, v] = net.foot(mx0, *foot)?;
        let (p, _, _) = net.at(u, v)?;
        *foot = [u, v];
        Some([u, v, (p - mx0).dot(mu)])
    };
    let carried = guess.line;
    let start = match carried {
        Some(g) => g,
        None => from_foot(&mut guess.foot)?,
    };
    let mut root = sure(newton(start, at));
    if root.is_none() && carried.is_some() {
        root = from_foot(&mut guess.foot).and_then(|g| sure(newton(g, at)));
    }
    if net.is_closed()
        && let (Some([_, _, tau_g]), Some([_, _, tau_r])) = (carried, root)
        // the pin's jump test (`solve_line_root`)
        && tau_r.abs() > tau_g.abs() * 2.0 + 1e-3
        && let Some(near) = from_foot(&mut guess.foot).and_then(|g| sure(newton(g, at)))
        && near[2].abs() < tau_r.abs()
    {
        root = Some(near);
    }
    let root = root?;
    guess.line = Some(root);
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    Some((root, c))
}

fn scale(a: I3, s: Ivl) -> I3 {
    a * s
}

/// Where the line of `piece` meets the net for every parameter of the piece (the pin's
/// `line_meets_piece`): the enclosure of `tau` there, and at the middle where proved (that
/// one only steers the halving). The unknown is `y(d) = root + d slope + z(d)` for `d` in
/// `dt`, `slope` the root's first-order rate (`C (x0' + tau u')` at the middle): `F` at
/// `z = 0` is enclosed by its mean-value form in `d`, met with the plain enclosure, and
/// Krawczyk's test proves `z` in one small box. Any finite slope is sound; a slope whose
/// enclosure fails is zero. `None` where nothing is proved.
pub(super) fn line_meets_piece(
    net: &Net<'_>,
    piece: &LinePiece,
    guess: &mut Guess,
) -> Option<(Ivl, Option<Ivl>)> {
    let (mx0, mu) = (piece.mid_x0, piece.mid_u);
    let (root, c) = solve_line_root(net, mx0, mu, guess)?;
    let [a_m, b_m, tau_m] = root;
    let j_mid = net.jet(Ivl::from(a_m), Ivl::from(b_m))?;
    let g0 = j_mid.p - piece.x0_mid - scale(piece.u_mid, Ivl::from(tau_m));
    let dt = piece.dt;
    let dt_has_zero = dt.lo <= 0.0 && dt.hi >= 0.0;
    let rhs = piece.mid_dx0 + piece.mid_du * tau_m;
    let cand = c.map(|[c0, c1, c2]| c0 * rhs.x + c1 * rhs.y + c2 * rhs.z);
    let fixed = ([0.0; 3], Ivl::from(a_m), Ivl::from(b_m), j_mid);
    let (slope, a_lin, b_lin, j_lin) = if dt_has_zero && cand.iter().all(|x| x.is_finite()) {
        let a_l = Ivl::from(a_m) + dt * Ivl::from(cand[0]);
        let b_l = Ivl::from(b_m) + dt * Ivl::from(cand[1]);
        match net.jet(a_l, b_l) {
            Some(jet) => (cand, a_l, b_l, jet),
            None => fixed,
        }
    } else {
        fixed
    };
    let [a_p, b_p, tau_p] = slope;
    let tau_lin = Ivl::from(tau_m) + dt * Ivl::from(tau_p);
    let plain = j_lin.p - piece.x0_over - scale(piece.u_over, tau_lin);
    let f0 = if dt_has_zero {
        let dphi = scale(j_lin.su, Ivl::from(a_p)) + scale(j_lin.sv, Ivl::from(b_p))
            - piece.dx0_over
            - scale(piece.u_over, Ivl::from(tau_p))
            - scale(piece.du_over, tau_lin);
        meet3(g0 + scale(dphi, dt), plain)
    } else {
        plain
    };
    let minus_u = scale(piece.u_over, Ivl::from(-1.0));
    let value = |_: [Ivl; 3]| -> Result<Option<[Ivl; 3]>, Infallible> { Ok(Some(array(f0))) };
    let jacobian = |z: [Ivl; 3]| -> Result<Option<[[Ivl; 3]; 3]>, Infallible> {
        let [za, zb, _] = z;
        Ok(net
            .jet(a_lin + za, b_lin + zb)
            .map(|jet| [array(jet.su), array(jet.sv), array(minus_u)]))
    };
    let [_, _, ztau] = sure(krawczyk([0.0; 3], c, value, jacobian))?;
    let tau_piece = tau_lin + ztau;
    let minus_u_mid = scale(piece.u_mid, Ivl::from(-1.0));
    let mid_value = |_: [Ivl; 3]| -> Result<Option<[Ivl; 3]>, Infallible> { Ok(Some(array(g0))) };
    let mid_jacobian = |y: [Ivl; 3]| -> Result<Option<[[Ivl; 3]; 3]>, Infallible> {
        let [a, b, _] = y;
        Ok(net
            .jet(a, b)
            .map(|jet| [array(jet.su), array(jet.sv), array(minus_u_mid)]))
    };
    let tau_mid = sure(krawczyk(root, c, mid_value, mid_jacobian)).map(|[_, _, t]| t);
    Some((tau_piece, tau_mid))
}

/// A piece of an edge, enclosed over its parameters (the pin's `Moving`): the point `p` and
/// its rate, the tangent `t` (the normal section's normal) and its rate.
#[derive(Debug, Clone, Copy)]
pub(super) struct Moving {
    pub(super) p: I3,
    pub(super) p_rate: I3,
    pub(super) t: I3,
    pub(super) t_rate: I3,
}

/// Where the quadric `q` and the net meet in the normal sections of a piece of an edge
/// (the pin's `section_quadric_meets`): certified upper and lower bounds on the distance
/// from the edge point of a meeting proved in every section, or `None`.
///
/// The meeting solves `F(u, v; t) = (t . (N - p), Q(N)) = 0`. The root's first-order motion
/// along the edge is taken out (`(u, v) = root + s (t - tm) + d`, `s = -C dF/dt` at the
/// middle), `F` at `d = 0` enclosed by its mean-value form in `t` over the box `B = root + s
/// h`, `F'` over `B + d`, and Krawczyk's operator proves `d` for every `t` of the piece. The
/// meeting must lie on the quadric's own nappe. Its offset from the edge point is, by the
/// mean-value form from the root, `N(root) - p(tm) + (N_u s_u + N_v s_v - p') h + N_u d_u +
/// N_v d_v`, the partials over the hull of the root and the proved box; the upper bound is
/// that vector's length, the lower its least length at the middle.
pub(super) fn section_quadric_meets(
    net: &Net<'_>,
    q: &Axial,
    over: &Moving,
    mid: &Moving,
    h: Ivl,
    guess: &mut Guess,
) -> Option<(f64, f64)> {
    let (mp, mt) = (middle(mid.p), middle(mid.t));
    let grad = |x: I3| value_and_gradient(q, array(x)).map(|(f, g)| (f, Vec3::from(g)));
    let at = |y: [f64; 2]| -> Result<scx_algo::krawczyk::Linearised<2>, Infallible> {
        let [u, v] = y;
        let Some((x, su, sv)) = net.at(u, v) else {
            return Ok(None);
        };
        let Some((f, g)) = grad(point(x)) else {
            return Ok(None);
        };
        let g = middle(g);
        Ok(Some((
            [(x - mp).dot(mt), f.mid()],
            [[mt.dot(su), g.dot(su)], [mt.dot(sv), g.dot(sv)]],
        )))
    };
    // Newton from the edge point's own parameters on the net (the meeting nearest it)
    let start = net.foot(mp, guess.section.unwrap_or(guess.foot))?;
    guess.section = Some(start);
    let root = sure(newton(start, at))?;
    let (x, _, _) = net.at(root[0], root[1])?;
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    // the root's rate along the edge (a choice of centre only)
    let f_t = (x - mp).dot(middle(mid.t_rate)) - mt.dot(middle(mid.p_rate));
    let [[c00, _], [c10, _]] = c;
    let rate = [-c00 * f_t, -c10 * f_t];
    if !rate.iter().all(|r| r.is_finite()) {
        return None;
    }
    let [ru, rv] = rate.map(Ivl::from);
    let [u0, v0] = root.map(Ivl::from);
    let (bu, bv) = (u0 + ru * h, v0 + rv * h);
    let (at_root, over_b) = (net.jet(u0, v0)?, net.jet(bu, bv)?);
    let ((q_root, _), (_, g_b)) = (grad(at_root.p)?, grad(over_b.p)?);
    let moves = scale(over_b.su, ru) + scale(over_b.sv, rv);
    let f0 = mid.t.dot(at_root.p - mid.p);
    let d0 = over.t_rate.dot(over_b.p - over.p) + over.t.dot(moves - over.p_rate);
    let d1 = g_b.dot(moves);
    let at_zero = [f0 + d0 * h, q_root + d1 * h];
    let value = |_: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, Infallible> { Ok(Some(at_zero)) };
    let jacobian = |y: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, Infallible> {
        let [du, dv] = y;
        let Some(jet) = net.jet(bu + du, bv + dv) else {
            return Ok(None);
        };
        Ok(grad(jet.p).map(|(_, g)| {
            [
                [over.t.dot(jet.su), g.dot(jet.su)],
                [over.t.dot(jet.sv), g.dot(jet.sv)],
            ]
        }))
    };
    let [du, dv] = sure(krawczyk([0.0; 2], c, value, jacobian))?;
    let (fu, fv) = (bu + du, bv + dv);
    let met = net.jet(fu, fv)?;
    if !on_nappe(q, array(met.p)) {
        return None;
    }
    // the partials over the hull of the root and the proved box
    let hull = net.jet(fu.hull(u0), fv.hull(v0))?;
    let along = scale(hull.su, ru) + scale(hull.sv, rv) - over.p_rate;
    let off = (at_root.p - mid.p) + scale(along, h) + scale(hull.su, du) + scale(hull.sv, dv);
    let upper = length_bound(off);
    let least = (at_root.p - mid.p).map(|x| Ivl::from(x.mig()));
    let lower = norm(array(least)).lo;
    upper.is_finite().then_some((upper, lower))
}

/// Grid points along a row that start Newton's steps on it (the pin's `GUESS_GRID`).
const GUESS_GRID: u32 = 8;

/// The root of the one equation `F(t) = 0` by Newton's steps from `start` (`at` gives `F`
/// and `F'`): a start for Krawczyk's box only.
fn newton1(start: f64, at: impl Fn(f64) -> Option<(f64, f64)>) -> Option<f64> {
    let mut t = start;
    let mut last = f64::INFINITY;
    for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
        let (f, d) = at(t)?;
        let step = f / d;
        if !step.is_finite() {
            return None;
        }
        #[allow(clippy::float_cmp)] // a step that changes nothing
        let settled = step == 0.0;
        if settled || step.abs() >= last {
            return Some(t);
        }
        t -= step;
        last = step.abs();
    }
    t.is_finite().then_some(t)
}

impl Net<'_> {
    /// The row of `side` (u = u0, u = u1, v = v0, v = v1) as its fixed parameter, whether
    /// it runs along u, and its parameter range.
    fn row(&self, side: usize) -> Option<(f64, bool, (f64, f64))> {
        let d = self.n.domain();
        let (u, v) = (d.x_interval(), d.y_interval());
        let ((u0, u1), (v0, v1)) = ((u.min(), u.max()), (v.min(), v.max()));
        Some(match side {
            0 => (u0, false, (v0, v1)),
            1 => (u1, false, (v0, v1)),
            2 => (v0, true, (u0, u1)),
            3 => (v1, true, (u0, u1)),
            _ => return None,
        })
    }

    /// The point and partial along the row of `side` at `t`, as numbers.
    fn on_row(&self, fixed: f64, along_u: bool, t: f64) -> Option<(Vec3, Vec3)> {
        let (x, su, sv) = if along_u {
            self.at(t, fixed)?
        } else {
            self.at(fixed, t)?
        };
        Some((x, if along_u { su } else { sv }))
    }

    /// The point and partial along the row of `side` over `t`, enclosed.
    fn row_jet(&self, fixed: f64, along_u: bool, t: Ivl) -> Option<(I3, I3)> {
        let j = if along_u {
            self.jet(t, Ivl::from(fixed))?
        } else {
            self.jet(Ivl::from(fixed), t)?
        };
        Some((j.p, if along_u { j.su } else { j.sv }))
    }

    /// The sides whose boundary row lies on `plane` within `tol`: every control point of
    /// the row within `tol` of it (`bound::plane_distance`, certified), the weights all
    /// positive, so the row, in their convex hull, is too (the pin's `rows_on`).
    fn rows_on(&self, plane: Tangent, tol: f64) -> Vec<usize> {
        if self
            .n
            .weights()
            .is_some_and(|w| !w.points().iter().all(|&x| x > 0.0))
        {
            return Vec::new();
        }
        let points = self.n.points();
        let (nu, nv) = (points.nrows(), points.ncols());
        let on = |i: usize, j: usize| {
            points
                .get(i, j)
                .is_some_and(|&[x, y, z]| plane_distance(Vec3::new(x, y, z), plane) <= tol)
        };
        let (lu, lv) = (nu.saturating_sub(1), nv.saturating_sub(1));
        [
            (0..nv).all(|j| on(0, j)),
            (0..nv).all(|j| on(lu, j)),
            (0..nu).all(|i| on(i, 0)),
            (0..nu).all(|i| on(i, lv)),
        ]
        .iter()
        .enumerate()
        .filter_map(|(side, &yes)| yes.then_some(side))
        .collect()
    }

    /// An upper bound on the distance from `p` of the row of `side` over its range: the
    /// enclosed distance of one point of it, from the grid point nearest `p` by Newton's
    /// steps (any point of the row bounds it from above; the pin's `row_near`).
    fn row_near(&self, side: usize, p: Vec3) -> Option<f64> {
        let (fixed, along_u, (r0, r1)) = self.row(side)?;
        let mut best: Option<(f64, f64)> = None;
        for i in 0..=GUESS_GRID {
            let t = r0 + (r1 - r0) * f64::from(i) / f64::from(GUESS_GRID);
            if let Some((x, _)) = self.on_row(fixed, along_u, t) {
                let d = (x - p).length();
                if d.is_finite() && best.is_none_or(|(b, _)| d < b) {
                    best = Some((d, t));
                }
            }
        }
        let (_, mut t) = best?;
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let (x, d) = self.on_row(fixed, along_u, t)?;
            let dd = d.dot(d);
            if !(dd.is_finite() && dd > 0.0) {
                break;
            }
            let next = (t - (x - p).dot(d) / dd).clamp(r0, r1);
            #[allow(clippy::float_cmp)] // a step that changes nothing
            let settled = next == t;
            t = next;
            if settled {
                break;
            }
        }
        let (x, _) = self.row_jet(fixed, along_u, Ivl::from(t))?;
        Some(length_bound(x - point(p)))
    }

    /// The sides whose boundary row lies on `plane` within `tol` and passes `p` within it:
    /// that row is where the plane meets the net at the vertex (the pin's `rows_through`).
    pub(super) fn rows_through(&self, plane: Tangent, tol: f64, p: Vec3) -> Vec<usize> {
        self.rows_on(plane, tol)
            .into_iter()
            .filter(|&side| self.row_near(side, p).is_some_and(|d| d <= tol))
            .collect()
    }

    /// Where the boundary row of `side`, continued past the box, crosses `plane`: an upper
    /// bound on the distance from `p` of a crossing proved by Krawczyk's test on
    /// `n . (G - o) = 0` along the row, or `None` (the pin's `row_meets`). Newton starts at
    /// the row's grid point nearest the plane (the point nearest the vertex may be where
    /// the row is tangent to the plane).
    pub(super) fn row_meets(&self, side: usize, plane: Tangent, p: Vec3) -> Option<f64> {
        let (fixed, along_u, (r0, r1)) = self.row(side)?;
        let (o, n) = (plane.point, plane.normal);
        let at = |t: f64| {
            self.on_row(fixed, along_u, t)
                .map(|(x, d)| ((x - o).dot(n), n.dot(d)))
        };
        let mut start: Option<(f64, f64)> = None;
        for i in 0..=GUESS_GRID {
            let t = r0 + (r1 - r0) * f64::from(i) / f64::from(GUESS_GRID);
            if let Some((f, _)) = at(t) {
                let d = f.abs();
                if d.is_finite() && start.is_none_or(|(b, _)| d < b) {
                    start = Some((d, t));
                }
            }
        }
        let root = newton1(start?.1, at)?;
        let (_, a) = at(root)?;
        let c = [[1.0 / a]];
        if !c[0][0].is_finite() {
            return None;
        }
        let (pn, po) = (point(n), point(o));
        let value = |y: [Ivl; 1]| -> Result<Option<[Ivl; 1]>, Infallible> {
            Ok(self
                .row_jet(fixed, along_u, y[0])
                .map(|(x, _)| [pn.dot(x - po)]))
        };
        let jacobian = |y: [Ivl; 1]| -> Result<Option<[[Ivl; 1]; 1]>, Infallible> {
            Ok(self
                .row_jet(fixed, along_u, y[0])
                .map(|(_, d)| [[pn.dot(d)]]))
        };
        let [t] = sure(krawczyk([root], c, value, jacobian))?;
        let (x, _) = self.row_jet(fixed, along_u, t)?;
        Some(length_bound(x - point(p)))
    }
}

/// How three surfaces stand at a corner (the pin's `CornerMeeting`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Corner {
    /// They meet within this distance of the vertex.
    Within(f64),
    /// They meet in no one point near it (planes parallel within the tangent angle, or
    /// parallel quadrics): the edges' meetings stand.
    Nowhere,
}

/// The line `x0 + tau u` (`u` a unit vector) where the planes `a` and `b` meet, `x0` the
/// point of it nearest `p` and `foot2` its squared distance (the pin's `planes_line` and
/// `line_of`): `x0 = p + alpha na + beta nb`, `alpha |na|^2 + beta c = ha`, `alpha c +
/// beta |nb|^2 = hb`, `c = na . nb`, `h` each plane's height over `p`, the determinant
/// `|na x nb|^2`. `None` where the planes are within `sine` of parallel or the determinant
/// is not proved apart from zero.
pub(super) fn planes_line(p: Vec3, a: Tangent, b: Tangent, sine: f64) -> Option<(I3, Ivl, I3)> {
    let pv = point(p);
    let (na, nb) = (point(a.normal), point(b.normal));
    let ha = (point(a.point) - pv).dot(na);
    let hb = (point(b.point) - pv).dot(nb);
    let (aa, bb, c) = (na.dot(na), nb.dot(nb), na.dot(nb));
    let d = na.cross(nb);
    let det = d.dot(d);
    let parallel = det.lo <= (sine * sine).max(1e-12) * aa.hi * bb.hi;
    if parallel || !det.lo.is_finite() || det.lo <= 0.0 {
        return None;
    }
    let alpha = (ha * bb - c * hb) / det;
    let beta = (hb * aa - c * ha) / det;
    let off = na * alpha + nb * beta;
    Some((pv + off, off.dot(off), d * (Ivl::from(1.0) / det.sqrt())))
}

/// Where the planes `a` and `b` and the net meet at the vertex `p` (the pin's
/// `corner_with_net`): where a boundary row of the net lies on one plane and passes the
/// vertex, each within `tol` ([`Net::rows_through`]), the corner is where it crosses the
/// other plane ([`Net::row_meets`]: the planes' line may run along the net there); else
/// where the planes' line meets the net ([`line_meets_piece`] on a piece of no width),
/// Newton from `foot`, the vertex's parameters on the net. `None` where not proved.
pub(super) fn corner_with_net(
    p: Vec3,
    a: Tangent,
    b: Tangent,
    n: &Net<'_>,
    sine: f64,
    tol: f64,
    foot: [f64; 2],
) -> Option<Corner> {
    let through = n
        .rows_through(a, tol, p)
        .into_iter()
        .map(|side| (side, b))
        .chain(n.rows_through(b, tol, p).into_iter().map(|side| (side, a)))
        .next();
    if let Some((side, other)) = through {
        return n
            .row_meets(side, other, p)
            .filter(|r| r.is_finite())
            .map(Corner::Within);
    }
    let Some((x0, foot2, u)) = planes_line(p, a, b, sine) else {
        return Some(Corner::Nowhere);
    };
    let zero = point(Vec3::ZERO);
    let piece = LinePiece {
        x0_mid: x0,
        u_mid: u,
        x0_over: x0,
        dx0_over: zero,
        u_over: u,
        du_over: zero,
        mid_x0: middle(x0),
        mid_u: middle(u),
        mid_dx0: Vec3::ZERO,
        mid_du: Vec3::ZERO,
        dt: Ivl::from(0.0),
    };
    let (tau, _) = line_meets_piece(n, &piece, &mut Guess::from(foot))?;
    // `|u|` enclosed about 1, as on an edge
    let along = Ivl::from(tau.mag()) * Ivl::from(length_bound(u));
    let reach = (Ivl::from(foot2.hi.max(0.0)) + along * along).sqrt().hi;
    reach.is_finite().then_some(Corner::Within(reach))
}

/// Where the plane `plane`, the quadric `q` and the net meet near the vertex `p`: an upper
/// bound on the distance from `p` of a meeting proved by Krawczyk's test on
/// `n . (N(u, v) - o) = 0`, `Q(N(u, v)) = 0` on the quadric's own nappe, Newton from
/// `start`, the vertex's parameters on the net; `None` where not proved (the pin's
/// `plane_quadric_and_net_meet`).
pub(super) fn plane_quadric_and_net_meet(
    net: &Net<'_>,
    q: &Axial,
    plane: Tangent,
    p: Vec3,
    start: [f64; 2],
) -> Option<f64> {
    let (o, n) = (plane.point, plane.normal);
    let grad = |x: I3| value_and_gradient(q, array(x)).map(|(f, g)| (f, Vec3::from(g)));
    let at = |y: [f64; 2]| -> Result<scx_algo::krawczyk::Linearised<2>, Infallible> {
        let [u, v] = y;
        let Some((x, su, sv)) = net.at(u, v) else {
            return Ok(None);
        };
        let Some((f, g)) = grad(point(x)) else {
            return Ok(None);
        };
        let g = middle(g);
        Ok(Some((
            [(x - o).dot(n), f.mid()],
            [[n.dot(su), g.dot(su)], [n.dot(sv), g.dot(sv)]],
        )))
    };
    let root = sure(newton(start, at))?;
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    let (pn, po) = (point(n), point(o));
    let value = |y: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, Infallible> {
        let [u, v] = y;
        Ok(net
            .jet(u, v)
            .and_then(|jet| grad(jet.p).map(|(f, _)| [pn.dot(jet.p - po), f])))
    };
    let jacobian = |y: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, Infallible> {
        let [u, v] = y;
        Ok(net.jet(u, v).and_then(|jet| {
            grad(jet.p).map(|(_, g)| {
                [
                    [pn.dot(jet.su), g.dot(jet.su)],
                    [pn.dot(jet.sv), g.dot(jet.sv)],
                ]
            })
        }))
    };
    let [u, v] = sure(krawczyk(root, c, value, jacobian))?;
    let jet = net.jet(u, v)?;
    on_nappe(q, array(jet.p)).then(|| length_bound(jet.p - point(p)))
}

/// Where the quadrics `a` and `b` and the net meet near the vertex `p`: an upper bound on
/// the distance from `p` of a meeting proved by Krawczyk's test on `A(N(u, v)) = 0`,
/// `B(N(u, v)) = 0` on both quadrics' own nappes, Newton from `start`, the vertex's
/// parameters on the net; `None` where not proved (the pin's `quadrics_and_net_meet`).
pub(super) fn quadrics_and_net_meet(
    net: &Net<'_>,
    a: &Axial,
    b: &Axial,
    p: Vec3,
    start: [f64; 2],
) -> Option<f64> {
    let both = |x: I3| {
        let one = |q: &Axial| value_and_gradient(q, array(x)).map(|(f, g)| (f, Vec3::from(g)));
        one(a).zip(one(b))
    };
    let at = |y: [f64; 2]| -> Result<scx_algo::krawczyk::Linearised<2>, Infallible> {
        let [u, v] = y;
        let Some((x, su, sv)) = net.at(u, v) else {
            return Ok(None);
        };
        let Some(((fa, ga), (fb, gb))) = both(point(x)) else {
            return Ok(None);
        };
        let (ga, gb) = (middle(ga), middle(gb));
        Ok(Some((
            [fa.mid(), fb.mid()],
            [[ga.dot(su), gb.dot(su)], [ga.dot(sv), gb.dot(sv)]],
        )))
    };
    let root = sure(newton(start, at))?;
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    let value = |y: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, Infallible> {
        let [u, v] = y;
        Ok(net
            .jet(u, v)
            .and_then(|jet| both(jet.p).map(|((fa, _), (fb, _))| [fa, fb])))
    };
    let jacobian = |y: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, Infallible> {
        let [u, v] = y;
        Ok(net.jet(u, v).and_then(|jet| {
            both(jet.p).map(|((_, ga), (_, gb))| {
                [
                    [ga.dot(jet.su), gb.dot(jet.su)],
                    [ga.dot(jet.sv), gb.dot(jet.sv)],
                ]
            })
        }))
    };
    let [u, v] = sure(krawczyk(root, c, value, jacobian))?;
    let jet = net.jet(u, v)?;
    let on = on_nappe(a, array(jet.p)) && on_nappe(b, array(jet.p));
    on.then(|| length_bound(jet.p - point(p)))
}

/// Where the plane `plane` and the nets `a` and `b` meet near the vertex `p`: an upper
/// bound on the distance from `p` of a meeting proved by Krawczyk's test on
/// `A(ua, va) - B(ub, vb) = 0`, `n . (A - o) = 0`, Newton from the vertex's parameters on
/// each net; `None` where not proved (the pin's `plane_and_nets_meet`).
pub(super) fn plane_and_nets_meet(
    a: &Net<'_>,
    b: &Net<'_>,
    plane: Tangent,
    p: Vec3,
    starts: [[f64; 2]; 2],
) -> Option<f64> {
    let (o, n) = (plane.point, plane.normal);
    let at = |y: [f64; 4]| -> Result<scx_algo::krawczyk::Linearised<4>, Infallible> {
        let [ua, va, ub, vb] = y;
        let (Some((pa, au, av)), Some((pb, bu, bv))) = (a.at(ua, va), b.at(ub, vb)) else {
            return Ok(None);
        };
        let d = pa - pb;
        let col = |s: Vec3| [s.x, s.y, s.z, n.dot(s)];
        Ok(Some((
            [d.x, d.y, d.z, (pa - o).dot(n)],
            [
                col(au),
                col(av),
                [-bu.x, -bu.y, -bu.z, 0.0],
                [-bv.x, -bv.y, -bv.z, 0.0],
            ],
        )))
    };
    let [[ua, va], [ub, vb]] = starts;
    let root = sure(newton([ua, va, ub, vb], at))?;
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    let (pn, po) = (point(n), point(o));
    let jets = |y: [Ivl; 4]| {
        let [ua, va, ub, vb] = y;
        a.jet(ua, va).zip(b.jet(ub, vb))
    };
    let value = |y: [Ivl; 4]| -> Result<Option<[Ivl; 4]>, Infallible> {
        Ok(jets(y).map(|(ja, jb)| {
            let d = ja.p - jb.p;
            [d.x, d.y, d.z, pn.dot(ja.p - po)]
        }))
    };
    let jacobian = |y: [Ivl; 4]| -> Result<Option<[[Ivl; 4]; 4]>, Infallible> {
        let zero = Ivl::from(0.0);
        Ok(jets(y).map(|(ja, jb)| {
            let col = |s: I3, h: Ivl| [s.x, s.y, s.z, h];
            [
                col(ja.su, pn.dot(ja.su)),
                col(ja.sv, pn.dot(ja.sv)),
                col(scale(jb.su, Ivl::from(-1.0)), zero),
                col(scale(jb.sv, Ivl::from(-1.0)), zero),
            ]
        }))
    };
    let [ua, va, _, _] = sure(krawczyk(root, c, value, jacobian))?;
    let jet = a.jet(ua, va)?;
    Some(length_bound(jet.p - point(p)))
}

#[cfg(test)]
pub(super) mod tests;
