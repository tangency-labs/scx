// Written for solidcorex. Apache-2.0.
//! A cylinder off a screw's axis cutting the screw-swept wall of a line, on the wall's net
//! (row PF2651: a thread's flanks against a bore whose axis crosses the thread's). Beyond the
//! pin, whose SMLib general intersector reads the pair on the net.
//!
//! The net is affine in the profile's `v` at each net parameter `t` ([`super::screw_plane`]):
//! with the boundary rows `X_0(t)` and `X_1(t)` at `v_0` and `v_1` (homogeneous `X_h / w`,
//! one weight `w`; read between the net's own edges, [`Ruled`]), a point is
//! `X_0 + s (X_1 - X_0)` for `s` in `[0, 1]`. A cylinder of radius `R` on the axis `C + h z` holds the points whose part `P x = x - z (z . x)` across
//! the axis is `R` long, so with `U = P (X_0h - C w)` and `V = P (X_1h - X_0h)`
//!
//! `w^2 (rho^2 - R^2) = G(t, s) = a s^2 + b s + c`, `a = V . V`, `b = 2 U . V`,
//! `c = U . U - R^2 w^2`,
//!
//! scalar quartics in each span's Bernstein form (products of the rows' quadratics), `rho` a
//! net point's distance from the axis. So
//!
//! - on a boundary row, `G(t, 0) = c` and `G(t, 1) = a + b + c` are `w^2 (rho^2 - R^2)`: the
//!   section crosses the strip exactly where they have opposite signs, once (a quadratic in
//!   `s` changing sign over `[0, 1]` has one root there), and ends on the rows at their roots;
//! - where both are negative (both rows inside the cylinder) the whole strip is inside: `G` is
//!   convex in `s`, `a = V . V >= 0`;
//! - where both are positive, `G = c (1 - s)^2 + 2 (c + b / 2) s (1 - s) + (a + b + c) s^2`
//!   has no root inside when its middle coefficient `c + b / 2` is positive too, proved by its
//!   Bernstein coefficients; elsewhere the strip may hold two crossings, and the pair goes the
//!   general way.
//!
//! On a crossing piece the root `s(t) = (-b +- sqrt(b^2 - 4 a c)) / 2 a` is no rational
//! function of `t`, so the curve is a polynomial `s~(t)` per piece (interpolated at the
//! Chebyshev-Lobatto points), and the point `X_0 + s~ (X_1 - X_0)` of the net at it: an
//! exact rational curve on the net whose pcurve on the wall is `(t, v_0 + s~ (v_1 - v_0))`. It
//! is certified, never sampled: with `e = G(t, s~)` and `d = G_s(t, s~)` as Bernstein
//! polynomials (exact products of the control data), `|e| <= E`, `|d| >= D` and `|a| <= A`
//! by their coefficients, the root nearest `s~` lies within `2 E / D` of it wherever
//! `D^2 > 4 A E` (the quadratic's discriminant at `s~` is `d^2 - 4 a e`), where `G_s` at that
//! root keeps `d`'s sign (`|2 a (r - s~)| <= 4 A E / D < D`). The rows' opposite signs leave
//! exactly one root inside the strip, at which `G_s` has the outer row's sign (`G` passes from
//! the inner row's sign to the outer's), and a quadratic's two roots have `G_s` of opposite
//! signs: so the root is the one inside the strip exactly where `d`'s sign is the outer
//! row's, however near the other root lies (a curve brushing a row, as a trimmed face's box
//! row does at the trim's extreme). That bound
//! times the rows' greatest distance apart is how far the curve stands from the net's
//! section, which is on the cylinder; the curve states the more of that and the net's own
//! distance from the wall ([`IntersectionCurve::on_surfaces`]). A piece whose bound is over the goal (half the room the net's bound
//! and the rounding leave under the tolerance) is halved and fitted again: refinement by a
//! stated error bound, decided by the certificate, at most [`DEPTH`] halvings deep.
//!
//! Curves are clipped to the cylinder's extent (its heights and, on a wedge, the half planes
//! at its angles, linear in the point: [`super::screw_plane::clip_curve`]) and run along
//! `n_wall x n_cylinder` for [`Order::PlaneSecond`] (the cylinder second). `Empty` only where
//! every patch point stands farther than the tolerance and the net's bound from the cylinder
//! by the coefficients of `G` against `w^2`. `None` (the general way) for a law, another
//! generator or motion, a row touching the cylinder, a strip that may hold two crossings, a
//! piece whose certificate fails, a net bound past the tolerance, or nothing inside both
//! extents. The cylinder's pcurve is not given (the caller fits one, as the cone's).

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{self, elevate, product_matrix};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Definition, Generator, Motion, Procedural, Surface};

use super::coaxial::{Form, Revolution};
use super::screw_plane::{Cutter, Ruled, clip_curve};
use super::section::Order;
use super::{GivenPcurve, Intersection, IntersectionCurve};

/// The degree of each piece's `s~(t)`.
const FIT: usize = 4;

/// The most halvings of one span's piece before the pair goes the general way.
const DEPTH: u32 = 16;

/// The three coordinates of a point.
const PICKS: [fn(&[f64; 3]) -> f64; 3] = [|x| x[0], |x| x[1], |x| x[2]];

/// One span of the rows over `[v_0, v_1]`: its parameters, the rows' homogeneous control
/// points and weights, and `G`'s coefficients `a`, `b`, `c` (module docs) as quartics, with how far
/// what they are worked out from lies, where the screw has carried it: `far` from the origin (the
/// wall's own rows and the cylinder's axis point), `off` from the cylinder's axis.
struct Span {
    t: [f64; 2],
    x0: [[f64; 3]; 3],
    x1: [[f64; 3]; 3],
    w: [f64; 3],
    a: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    far: f64,
    off: f64,
}

impl Span {
    /// `G` on the row `s = 0`.
    fn q0(&self) -> Vec<f64> {
        self.c.clone()
    }

    /// `G` on the row `s = 1`.
    fn q1(&self) -> Vec<f64> {
        sum(&[&self.a, &self.b, &self.c])
    }

    /// `G`'s middle coefficient in `s`, `c + b / 2`.
    fn middle(&self) -> Vec<f64> {
        self.c
            .iter()
            .zip(&self.b)
            .map(|(&c, &b)| c + 0.5 * b)
            .collect()
    }

    /// `w^2`, a quartic.
    fn w2(&self) -> Option<Vec<f64>> {
        mul(&self.w, &self.w)
    }
}

/// A screw-swept wall `wall` over `we` and a cylinder `cylinder` (the surface `c`) over `ce`,
/// within `tol` mm: the helices of [`super::screw::screw_cylinder`] where the cylinder is on
/// the screw's axis ([`super::screw::on_axis`]), else [`section`]. One route, chosen up front
/// from the axes; `None` for the general way.
pub(super) fn wall_cylinder(
    wall: &Procedural,
    we: &Extent2d,
    (c, cylinder): (&Surface, &Cylinder),
    ce: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    let rev = Revolution::of(c, ce)?;
    if super::screw::on_axis(m, &rev, tol).is_some() {
        let wall_first = matches!(order, Order::PlaneSecond);
        super::screw::screw_cylinder(
            wall,
            we,
            (c, cylinder),
            ce,
            (tol, wall_first, super::screw::On::Definition),
        )
    } else {
        section(wall, we, (c, cylinder), ce, tol, order)
    }
}

/// The wall `wall` over `we` cut by the cylinder `cylinder` (the surface `c`) over `ce`,
/// within `tol` mm (module docs). The curves run along `n_wall x n_cylinder` for
/// [`Order::PlaneSecond`] (the cylinder second), the other way for [`Order::PlaneFirst`].
fn section(
    wall: &Procedural,
    we: &Extent2d,
    (c, cylinder): (&Surface, &Cylinder),
    ce: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    let Generator::Line { origin, direction } = sweep.generator() else {
        return None;
    };
    if m.law().is_some() || !(tol > 0.0) {
        return None;
    }
    let rev = Revolution::of(c, ce)?;
    let Form::Cylinder { r } = rev.form else {
        return None;
    };
    let range = sweep.range();
    let (v0, v1) = (we.min().y.max(range.min()), we.max().y.min(range.max()));
    let turn = m.turn();
    let (u0, u1) = (we.min().x.max(turn.min()), we.max().x.min(turn.max()));
    if !(v1 > v0 && u1 > u0) {
        return None;
    }
    let line = Ruled::new(origin, direction, range);
    let places = [line.place(v0), line.place(v1)];
    let spans = spans_of(&line.rows(m)?, places, (rev.axes.o, rev.axes.z), r)?;
    // The rounding of the rows' points, as far as the screw carries them over the part asked for,
    // and of the wall's `v`, as large as the line is stated.
    // How far the points themselves are off for an axis given by a point far away, a long lead or
    // many turns is not in it: they are the net's own control points ([`Ruled`]), and
    // `wall.bound()`, which each curve's stated distance holds too, covers it. Counted here as a
    // plane's section counts it (`screw_plane`'s `cut`), times the turns, long screws would be refused.
    let cutter_reach = rev.reach + rev.axes.o.to_vec().length();
    let reach = spans
        .iter()
        .filter(|s| s.t[1] > u0 && s.t[0] < u1)
        .map(|s| s.far)
        .fold(line.reach([v0, v1], cutter_reach), f64::max);
    let rounding = 64.0 * f64::EPSILON * reach;
    // How far the wall's own rows and the cylinder lie, at least: what the rounding of `G` goes by
    // ([`Ctx::g_round`]).
    let whole = line.reach_between(places, cutter_reach) + r;
    let room = tol - wall.bound() - rounding;
    if !(room > 0.0) {
        return None;
    }
    let cutter = Cutter::Cylinder { cylinder, rev };
    let ctx = Ctx {
        spans: &spans,
        v: [v0, v1],
        wall,
        cutter,
        tol,
        rounding,
        whole,
        goal: 0.5 * room,
        order,
    };
    // Apart: every patch point farther than the tolerance and the net's bound outside the
    // cylinder (`rho - R > far`, `rho^2 - R^2 > far (2 R + far)`) or inside it.
    let far = tol + wall.bound();
    if ctx.clear(far * (2.0 * r + far), 1.0) || (far < r && ctx.clear(far * (2.0 * r - far), -1.0))
    {
        return Some(Intersection::Empty);
    }
    let cuts = ctx.cuts(u0, u1)?;
    let mut curves = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else {
            continue;
        };
        let mid = 0.5 * (a + b);
        let Some((q0, q1)) = ctx.rows_at(mid) else {
            // A row within the rounding of the cylinder: only the slop of the wall's box past
            // a row's root at an end of the extent is passed over ([`Ctx::slop`]).
            if (a == u0 || b == u1) && ctx.slop([a, b])? {
                continue;
            }
            return None;
        };
        if q0 * q1 < 0.0 {
            ctx.curve([a, b], q1.signum(), &mut curves)?;
        } else if !ctx.none_inside([a, b], q0.signum())? {
            return None;
        }
    }
    // Nothing inside both extents: the general intersector decides.
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// The rows' spans between the places `[s0, s1]` ([`Ruled::place`]) with `G`'s coefficients
/// against the cylinder on the axis `(o, z)` of radius `r`; `None` where the rows do not split
/// alike.
fn spans_of(
    rows: &[NurbsCurve<3>; 2],
    [s0, s1]: [f64; 2],
    (o, z): (Point3, Vec3),
    r: f64,
) -> Option<Vec<Span>> {
    let [so, sd] = rows.each_ref().map(bezier::bezier_spans);
    let (so, sd) = (so?, sd?);
    let knots: Vec<f64> = rows[0]
        .knot_vector()
        .breakpoints()
        .map(|(k, _)| k)
        .collect();
    if so.len() != sd.len() || knots.len() != so.len() + 1 {
        return None;
    }
    let across = |x: Vec3| x - z * z.dot(x);
    let mut out = Vec::with_capacity(so.len());
    for (i, (a, b)) in so.iter().zip(&sd).enumerate() {
        let a: [([f64; 3], f64); 3] = a.as_slice().try_into().ok()?;
        let b: [([f64; 3], f64); 3] = b.as_slice().try_into().ok()?;
        if !a.iter().zip(&b).all(|(p, q)| p.1 == q.1 && p.1 > 0.0) {
            return None;
        }
        let pairs = [(a[0], b[0]), (a[1], b[1]), (a[2], b[2])];
        let row = |s: f64| -> [[f64; 3]; 3] {
            pairs.map(|(p, q)| {
                let (p, q) = (Vec3::from_array(p.0), Vec3::from_array(q.0));
                (p * (1.0 - s) + q * s).to_array()
            })
        };
        let (x0, x1) = (row(s0), row(s1));
        let w = a.map(|p| p.1);
        let u: [Vec3; 3] = [(x0[0], w[0]), (x0[1], w[1]), (x0[2], w[2])]
            .map(|(x, wk)| across(Vec3::from_array(x) - o.to_vec() * wk));
        let d: [Vec3; 3] = [(x0[0], x1[0]), (x0[1], x1[1]), (x0[2], x1[2])]
            .map(|(p, q)| across(Vec3::from_array(q) - Vec3::from_array(p)));
        let dot = |f: &[Vec3; 3], g: &[Vec3; 3]| -> Option<Vec<f64>> {
            let parts: Vec<Vec<f64>> = PICKS
                .iter()
                .map(|pick| {
                    let fk: Vec<f64> = f.iter().map(|x| pick(&x.to_array())).collect();
                    let gk: Vec<f64> = g.iter().map(|x| pick(&x.to_array())).collect();
                    mul(&fk, &gk)
                })
                .collect::<Option<_>>()?;
            let refs: Vec<&Vec<f64>> = parts.iter().collect();
            Some(sum(&refs))
        };
        let qa = dot(&d, &d)?;
        let qb: Vec<f64> = dot(&u, &d)?.iter().map(|x| 2.0 * x).collect();
        let uu = dot(&u, &u)?;
        let ww = mul(&w, &w)?;
        let most = |x: [Vec3; 3]| {
            x.iter()
                .zip(&w)
                .map(|(x, wk)| x.length() / wk)
                .fold(0.0, f64::max)
        };
        let [pa, pb] = [&a, &b].map(|row| most(row.map(|p| Vec3::from_array(p.0))));
        let qc: Vec<f64> = uu.iter().zip(&ww).map(|(&x, &y)| x - r * r * y).collect();
        out.push(Span {
            t: [*knots.get(i)?, *knots.get(i + 1)?],
            x0,
            x1,
            w,
            a: qa,
            b: qb,
            c: qc,
            far: pa.max(pb) + o.to_vec().length() + r,
            off: most(u) + most(d) + r,
        });
    }
    Some(out)
}

/// What the pieces of one pair share.
struct Ctx<'a> {
    spans: &'a [Span],
    /// The window along the line, in the wall's own parameter.
    v: [f64; 2],
    wall: &'a Procedural,
    cutter: Cutter<'a>,
    tol: f64,
    rounding: f64,
    /// How far the line's own points lie along the wall, and the cylinder's: the least that
    /// [`Ctx::g_round`] counts for the points' own rounding.
    whole: f64,
    /// The most a curve may stand from the net's section (module docs).
    goal: f64,
    order: Order,
}

/// One fitted piece: the curve's homogeneous Bezier points (degree `FIT + 2`), the wall's
/// pcurve's (degree `FIT`, weights one), its parameters and how far it stands from the net's
/// section.
struct Piece {
    t: [f64; 2],
    curve: Vec<[f64; 4]>,
    on_wall: Vec<[f64; 2]>,
    near: f64,
}

impl Ctx<'_> {
    /// The span holding `t` and `t`'s place in it.
    fn locate(&self, t: f64) -> Option<(&Span, f64)> {
        let i = self.spans.partition_point(|s| s.t[1] < t);
        let s = self.spans.get(i.min(self.spans.len().checked_sub(1)?))?;
        Some((s, (t - s.t[0]) / (s.t[1] - s.t[0])))
    }

    /// The rounding of a value of `G` over the span `s`: a product of two lengths from the cylinder's
    /// axis, each off by the rounding of points as far from the origin as the wall's own rows. Both
    /// are taken where the screw has carried the points, which for an axis far from the cylinder is
    /// much farther than the line lies, and over the whole span: a coefficient of `G` near the
    /// cylinder holds products of the span's far points too. The lengths from the axis are the
    /// window's alone ([`Span`]): neither the cylinder's length nor the place of the pair counts.
    fn g_round(&self, s: &Span) -> f64 {
        64.0 * f64::EPSILON * self.whole.max(s.far) * s.off
    }

    /// `G` on both rows at `t`, over `w^2` (`rho^2 - R^2` of each row's point); `None` where
    /// either is within the rounding of nought (a row on the cylinder).
    fn rows_at(&self, t: f64) -> Option<(f64, f64)> {
        let (s, x) = self.locate(t)?;
        let w2 = at(&s.w2()?, x);
        let (q0, q1) = (at(&s.q0(), x), at(&s.q1(), x));
        let round = self.g_round(s) * w2;
        (q0.abs() > round && q1.abs() > round).then_some((q0 / w2, q1 / w2))
    }

    /// Whether every patch point has `sign (rho^2 - R^2) > k`, by the coefficients of
    /// `sign G - k w^2` in `t` and `s`.
    fn clear(&self, k: f64, sign: f64) -> bool {
        self.spans.iter().all(|s| {
            let Some(w2) = s.w2() else {
                return false;
            };
            let round = self.g_round(s);
            [s.q0(), s.middle(), s.q1()].iter().all(|g| {
                g.iter()
                    .zip(&w2)
                    .all(|(&g, &w)| sign * g - (k + round) * w > 0.0)
            })
        })
    }

    /// The parameters in `[u0, u1]` where the section meets a boundary row, in order; `None`
    /// where a row's roots are not isolated or a row lies on the cylinder.
    fn cuts(&self, u0: f64, u1: f64) -> Option<Vec<f64>> {
        let mut cuts = vec![u0, u1];
        for s in self.spans {
            let [ta, tb] = s.t;
            if tb <= u0 || ta >= u1 {
                continue;
            }
            for q in [s.q0(), s.q1()] {
                if q.iter().all(|&x| x == 0.0) {
                    return None;
                }
                let roots = bernstein_roots(&q, 0.0, 1.0, RootLimits::DEFAULT);
                if !roots.isolated {
                    return None;
                }
                for x in roots.places {
                    let t = ta + x * (tb - ta);
                    if t > u0 && t < u1 {
                        cuts.push(t);
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        Some(cuts)
    }

    /// The spans' parts over `[a, b]`, each with its place `[xa, xb]` in its span.
    fn parts(&self, [a, b]: [f64; 2]) -> Vec<(&Span, [f64; 2])> {
        self.spans
            .iter()
            .filter(|s| s.t[1] > a && s.t[0] < b)
            .map(|s| {
                let [ta, tb] = s.t;
                let x = [(a.max(ta) - ta) / (tb - ta), (b.min(tb) - ta) / (tb - ta)];
                (s, x)
            })
            .collect()
    }

    /// Whether the window `[a, b]` at an end of the extent, where a row stands within the
    /// rounding of the cylinder (a row's root ends the window), holds nothing the curves must
    /// carry: each row travels at most the goal over it (the projected control points of its
    /// parts within a box of that diagonal), and the other row is proved inside the cylinder
    /// (`G` convex in `s`, below its chord), or outside with `G`'s middle coefficient (`G`'s
    /// coefficients in `s` read `~0, +, +`), so the only section there is the one beside the
    /// near row, within the goal of the row's root, which ends the
    /// neighbouring window's curve. `None` where the parts cannot be had.
    fn slop(&self, ab: [f64; 2]) -> Option<bool> {
        let parts = self.parts(ab);
        let &[(s, x)] = parts.as_slice() else {
            return Some(false);
        };
        let w = part(&s.w, x)?;
        for rows in [bezier::part(&s.x0, x).ok()?, bezier::part(&s.x1, x).ok()?] {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for (p, &wk) in rows.iter().zip(&w) {
                if !(wk > 0.0) {
                    return Some(false);
                }
                for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                    *l = l.min(x / wk);
                    *h = h.max(x / wk);
                }
            }
            let travel = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length();
            if !(travel <= self.goal) {
                return Some(false);
            }
        }
        let w2 = part(&s.w2()?, x)?;
        let mid = part(&s.middle(), x)?;
        let round = self.g_round(s);
        let side = |c: &[f64], sign: f64| c.iter().zip(&w2).all(|(&g, &w)| sign * g > round * w);
        let rows = [part(&s.q0(), x)?, part(&s.q1(), x)?];
        Some(
            rows.iter()
                .any(|q| side(q, -1.0) || (side(q, 1.0) && side(&mid, 1.0))),
        )
    }

    /// Whether the strip holds no crossing over `[a, b]`, where both rows are on the side
    /// `sign`: inside the cylinder always (`G` convex in `s`), outside where the middle
    /// coefficient `c + b / 2` is outside too (module docs).
    fn none_inside(&self, ab: [f64; 2], sign: f64) -> Option<bool> {
        if sign < 0.0 {
            return Some(true);
        }
        for (s, x) in self.parts(ab) {
            let w2 = part(&s.w2()?, x)?;
            let mid = part(&s.middle(), x)?;
            let round = self.g_round(s);
            if !mid.iter().zip(&w2).all(|(&m, &w)| sign * m > round * w) {
                return Some(false);
            }
        }
        Some(true)
    }

    /// The section over `[a, b]`, where it crosses the strip once, as one rational curve on
    /// the net (module docs), clipped to the cylinder's extent; `rise` is `G`'s sign on the
    /// outer row.
    fn curve(&self, ab: [f64; 2], rise: f64, out: &mut Vec<IntersectionCurve>) -> Option<()> {
        let mut pieces = Vec::new();
        for (s, x) in self.parts(ab) {
            let lift = |c: &[f64]| part(c, x);
            let polys = Polys {
                a: lift(&s.a)?,
                b: lift(&s.b)?,
                c: lift(&s.c)?,
                x0: bezier::part(&s.x0, x).ok()?,
                x1: bezier::part(&s.x1, x).ok()?,
                w: part(&s.w, x)?,
                round: self.g_round(s),
            };
            let [ta, tb] = s.t;
            let t = [ta + x[0] * (tb - ta), ta + x[1] * (tb - ta)];
            self.fit(&polys, t, rise, 0, &mut pieces)?;
        }
        let near = pieces.iter().map(|p| p.near).fold(0.0, f64::max);
        let [a, b] = ab;
        let degree = FIT + 2;
        let mut pts: Vec<[f64; 4]> = Vec::new();
        let mut on_wall: Vec<[f64; 2]> = Vec::new();
        let mut knots = vec![a; degree + 1];
        let mut wall_knots = vec![a; FIT + 1];
        for (i, p) in pieces.iter().enumerate() {
            let skip = usize::from(i > 0);
            pts.extend(p.curve.iter().skip(skip));
            on_wall.extend(p.on_wall.iter().skip(skip));
            knots.extend(core::iter::repeat_n(p.t[1], degree));
            wall_knots.extend(core::iter::repeat_n(p.t[1], FIT));
        }
        knots.push(b);
        wall_knots.push(b);
        // The curve on a parameter of about its length, not the wall's turn (as the plane's
        // sections, `screw_plane`).
        let at3 = |x: &[f64; 4]| Point3::new(x[0] / x[3], x[1] / x[3], x[2] / x[3]);
        let length: f64 = pts
            .windows(2)
            .map(|w| match w {
                [p, q] => at3(p).distance(at3(q)),
                _ => 0.0,
            })
            .sum();
        if !(length > 0.0 && length.is_finite()) {
            return None;
        }
        let scale = length / (b - a);
        let map = |k: &f64| (k - a) * scale;
        let knots: Vec<f64> = knots.iter().map(map).collect();
        let wall_knots: Vec<f64> = wall_knots.iter().map(map).collect();
        let curve = NurbsCurve::from_homogeneous(
            KnotVector::new(degree, knots).ok()?,
            pts.iter().map(|p| [p[0], p[1], p[2]]).collect(),
            pts.iter().map(|p| p[3]).collect(),
        )
        .ok()?;
        let on_wall = NurbsCurve::from_homogeneous(
            KnotVector::new(FIT, wall_knots).ok()?,
            on_wall.clone(),
            vec![1.0; on_wall.len()],
        )
        .ok()?;
        // The direction at the middle: one sense over the whole piece, as the strip is
        // crossed once (`G_s` keeps its sign, so the surfaces never touch along it).
        let mid = 0.5 * length;
        let [p, dp] = curve.derivs::<2>(mid, Approach::Above).ok()?;
        let (p, dp) = (Point3::from_array(p), Vec3::from_array(dp));
        let uv = on_wall.point(mid, Approach::Above).ok()?;
        let nw = self
            .wall
            .normal(
                Point2::new(uv[0], uv[1]),
                [Approach::Above, Approach::Above],
            )?
            .as_vec();
        let nc = self.cutter.normal(p, Vec3::Z)?;
        let along = match self.order {
            Order::PlaneSecond => nw.cross(nc),
            Order::PlaneFirst => nc.cross(nw),
        };
        let forward = along.dot(dp);
        if !(forward.abs() > 0.0) {
            return None;
        }
        let spans = clip_curve(&self.cutter, self.tol, self.rounding, &curve, [0.0, length])?;
        let (curve, on_wall) = if forward > 0.0 {
            (curve, on_wall)
        } else {
            (curve.reversed(), on_wall.reversed())
        };
        let curve = Arc::new(curve);
        // The wall's pcurve lands on the net at the curve's point to rounding, the net within
        // its bound of the definition; the curve within `near` of the net's section, which is on
        // the cylinder. So the curve stands from the two surfaces by the more of the two.
        let wall_gap = self.wall.bound() + self.rounding;
        let on_wall = Some(GivenPcurve {
            curve: on_wall,
            gap: Length::from_mm(wall_gap),
        });
        let near = near.max(wall_gap);
        let pcurves = match self.order {
            Order::PlaneSecond => [on_wall, None],
            Order::PlaneFirst => [None, on_wall],
        };
        for [s0, s1] in spans {
            let span = if forward > 0.0 {
                Extent1d::new(s0, s1)?
            } else {
                Extent1d::new(-s1, -s0)?
            };
            out.push(IntersectionCurve {
                pcurves: pcurves.clone(),
                ..IntersectionCurve::beside(Curve::Nurbs(curve.clone()), span, near)
            });
        }
        Some(())
    }

    /// The pieces of the section over one span's part `polys` (parameters `t`), each
    /// certified within the goal of the net's section, halving where it is not (module
    /// docs); `None` where a certificate fails at the deepest halving.
    fn fit(
        &self,
        polys: &Polys,
        t: [f64; 2],
        rise: f64,
        depth: u32,
        out: &mut Vec<Piece>,
    ) -> Option<()> {
        if let Some(p) = self.fit_once(polys, t, rise)
            && p.near <= self.goal
        {
            out.push(p);
            return Some(());
        }
        if depth >= DEPTH {
            return None;
        }
        let (lo, hi) = polys.halves()?;
        let mid = 0.5 * (t[0] + t[1]);
        self.fit(&lo, [t[0], mid], rise, depth + 1, out)?;
        self.fit(&hi, [mid, t[1]], rise, depth + 1, out)
    }

    /// One fit of `s~` over `polys` and its certificate (module docs); `None` where the
    /// certificate fails.
    fn fit_once(&self, p: &Polys, t: [f64; 2], rise: f64) -> Option<Piece> {
        // `s` at the Chebyshev-Lobatto points, the root inside the strip.
        let nodes: Vec<f64> = (0..=FIT)
            .map(|j| {
                #[expect(clippy::cast_precision_loss, reason = "a small degree")]
                let x = (1.0 - scx_num::fmath::cos(PI * j as f64 / FIT as f64)) / 2.0;
                x
            })
            .collect();
        let values: Vec<f64> = nodes
            .iter()
            .map(|&x| root_inside(at(&p.a, x), at(&p.b, x), at(&p.c, x)))
            .collect::<Option<_>>()?;
        let beta = interpolate(&nodes, &values)?;
        // `e = a s~^2 + b s~ + c` and `d = 2 a s~ + b`, exact products in Bernstein form.
        let b2 = mul(&beta, &beta)?;
        let e = sum(&[
            &mul(&p.a, &b2)?,
            &raise(&mul(&p.b, &beta)?, FIT)?,
            &raise(&p.c, 2 * FIT)?,
        ]);
        let ab = mul(&p.a, &beta)?;
        let d: Vec<f64> = ab
            .iter()
            .zip(&raise(&p.b, FIT)?)
            .map(|(&x, &y)| 2.0 * x + y)
            .collect();
        let most = |c: &[f64]| c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let b_most = most(&beta).max(1.0);
        let round = p.round * (1.0 + b_most) * (1.0 + b_most);
        let big_e = most(&e) + round;
        let sign = d.first()?.signum();
        let big_d = d.iter().fold(f64::INFINITY, |m, &x| m.min(sign * x)) - round;
        let big_a = most(&p.a) + round;
        let disc = big_d * big_d - 4.0 * big_a * big_e;
        if !(big_d > 0.0 && disc > 0.0) {
            return None;
        }
        let delta = 2.0 * big_e / big_d * (1.0 + 8.0 * f64::EPSILON);
        // The root within `delta` is the one inside the strip (module docs).
        if sign != rise {
            return None;
        }
        // How far the rows stand apart: the most of `|X_1h - X_0h|` over the least weight.
        let apart =
            p.x0.iter()
                .zip(&p.x1)
                .map(|(a, b)| (Vec3::from_array(*b) - Vec3::from_array(*a)).length())
                .fold(0.0, f64::max);
        let least_w = p.w.iter().fold(f64::INFINITY, |m, &x| m.min(x));
        if !(least_w > 0.0) {
            return None;
        }
        let near = delta * apart / least_w + self.rounding;
        // The curve `X_0h + s~ (X_1h - X_0h)` over `w`, raised to one degree.
        let diff: Vec<[f64; 3]> =
            p.x0.iter()
                .zip(&p.x1)
                .map(|(a, b)| [b[0] - a[0], b[1] - a[1], b[2] - a[2]])
                .collect();
        let cols: Vec<Vec<f64>> = PICKS
            .iter()
            .map(|pick| {
                let dk: Vec<f64> = diff.iter().map(pick).collect();
                let ok: Vec<f64> = p.x0.iter().map(pick).collect();
                Some(
                    mul(&beta, &dk)?
                        .iter()
                        .zip(&raise(&ok, FIT)?)
                        .map(|(&x, &y)| x + y)
                        .collect::<Vec<f64>>(),
                )
            })
            .collect::<Option<_>>()?;
        let w = raise(&p.w, FIT)?;
        let curve: Vec<[f64; 4]> = (0..w.len())
            .map(|i| {
                Some([
                    *cols.first()?.get(i)?,
                    *cols.get(1)?.get(i)?,
                    *cols.get(2)?.get(i)?,
                    *w.get(i)?,
                ])
            })
            .collect::<Option<_>>()?;
        let [v0, v1] = self.v;
        let ts = raise(&t, FIT - 1)?;
        let on_wall: Vec<[f64; 2]> = ts
            .iter()
            .zip(&beta)
            .map(|(&u, &s)| [u, v0 + s * (v1 - v0)])
            .collect();
        Some(Piece {
            t,
            curve,
            on_wall,
            near,
        })
    }
}

/// One part of a span: `G`'s coefficients and the rows, as Bezier polynomials over it, with the
/// span's rounding of `G` ([`Ctx::g_round`]).
struct Polys {
    a: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    x0: Vec<[f64; 3]>,
    x1: Vec<[f64; 3]>,
    w: Vec<f64>,
    round: f64,
}

impl Polys {
    /// The two halves.
    fn halves(&self) -> Option<(Self, Self)> {
        let h = |c: &[f64]| Some((part(c, [0.0, 0.5])?, part(c, [0.5, 1.0])?));
        let h3 = |c: &[[f64; 3]]| bezier::split(c, 0.5).ok();
        let (a, b, c, x0, x1, w) = (
            h(&self.a)?,
            h(&self.b)?,
            h(&self.c)?,
            h3(&self.x0)?,
            h3(&self.x1)?,
            h(&self.w)?,
        );
        Some((
            Self {
                a: a.0,
                b: b.0,
                c: c.0,
                x0: x0.0,
                x1: x1.0,
                w: w.0,
                round: self.round,
            },
            Self {
                a: a.1,
                b: b.1,
                c: c.1,
                x0: x0.1,
                x1: x1.1,
                w: w.1,
                round: self.round,
            },
        ))
    }
}

/// The root inside `[0, 1]` (or nearest it) of `a s^2 + b s + c`, by the stable formula.
fn root_inside(a: f64, b: f64, c: f64) -> Option<f64> {
    let scale = a.abs().max(b.abs()).max(c.abs());
    if !(scale > 0.0 && scale.is_finite()) {
        return None;
    }
    let roots: Vec<f64> = if a.abs() <= f64::EPSILON * scale {
        vec![-c / b]
    } else {
        let disc = b * b - 4.0 * a * c;
        if disc < 0.0 {
            return None;
        }
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        if q == 0.0 {
            vec![0.0]
        } else {
            vec![q / a, c / q]
        }
    };
    let off = |s: f64| (s.clamp(0.0, 1.0) - s).abs();
    roots
        .into_iter()
        .filter(|s| s.is_finite())
        .min_by(|x, y| off(*x).total_cmp(&off(*y)))
}

/// The Bernstein coefficients of the polynomial of degree `nodes.len() - 1` through
/// `(nodes[j], values[j])` (Gaussian elimination with partial pivoting).
fn interpolate(nodes: &[f64], values: &[f64]) -> Option<Vec<f64>> {
    let n = nodes.len();
    let deg = n.checked_sub(1)?;
    let mut m: Vec<Vec<f64>> = nodes
        .iter()
        .zip(values)
        .map(|(&x, &y)| {
            let mut row: Vec<f64> = (0..=deg)
                .map(|k| bezier::bernstein(deg, k, x).unwrap_or(f64::NAN))
                .collect();
            row.push(y);
            row
        })
        .collect();
    for col in 0..n {
        let size = |i: usize| m.get(i).and_then(|r| r.get(col)).map_or(0.0, |x| x.abs());
        let pivot = (col..n).max_by(|&i, &j| size(i).total_cmp(&size(j)))?;
        m.swap(col, pivot);
        let prow = m.get(col)?.clone();
        let p = *prow.get(col)?;
        if !(p.abs() > 0.0) {
            return None;
        }
        for (i, row) in m.iter_mut().enumerate() {
            if i == col {
                continue;
            }
            let f = *row.get(col)? / p;
            for (x, &y) in row.iter_mut().zip(&prow).skip(col) {
                *x -= f * y;
            }
        }
    }
    m.iter()
        .enumerate()
        .map(|(i, row)| Some(row.get(n)? / row.get(i)?))
        .collect()
}

/// The value at `x` of a Bezier polynomial (de Casteljau).
fn at(c: &[f64], x: f64) -> f64 {
    let mut w = c.to_vec();
    while w.len() > 1 {
        w = w
            .windows(2)
            .map(|p| match *p {
                [a, b] => a * (1.0 - x) + b * x,
                _ => f64::NAN,
            })
            .collect();
    }
    w.first().copied().unwrap_or(f64::NAN)
}

/// The sum of Bezier polynomials of one degree.
fn sum(cs: &[&Vec<f64>]) -> Vec<f64> {
    let n = cs.first().map_or(0, |c| c.len());
    (0..n)
        .map(|k| cs.iter().map(|c| c.get(k).copied().unwrap_or(0.0)).sum())
        .collect()
}

/// The product of two Bezier polynomials (`product_matrix`).
fn mul(f: &[f64], g: &[f64]) -> Option<Vec<f64>> {
    let (p, q) = (f.len().checked_sub(1)?, g.len().checked_sub(1)?);
    let m = product_matrix(p, q).ok()?;
    Some(
        m.iter()
            .enumerate()
            .map(|(k, row)| {
                row.iter()
                    .enumerate()
                    .filter_map(|(i, &mk)| Some(mk * f.get(i)? * g.get(k.checked_sub(i)?)?))
                    .sum()
            })
            .collect(),
    )
}

/// A Bezier polynomial with its degree raised by `times`.
fn raise(c: &[f64], times: usize) -> Option<Vec<f64>> {
    if times == 0 {
        return Some(c.to_vec());
    }
    let pts: Vec<[f64; 1]> = c.iter().map(|&x| [x]).collect();
    Some(elevate(&pts, times).ok()?.iter().map(|x| x[0]).collect())
}

/// The part `x` of `[0, 1]` of a Bezier polynomial, on its own `[0, 1]` ([`bezier::part`]).
fn part(c: &[f64], x: [f64; 2]) -> Option<Vec<f64>> {
    let pts: Vec<[f64; 1]> = c.iter().map(|&v| [v]).collect();
    Some(bezier::part(&pts, x).ok()?.iter().map(|p| p[0]).collect())
}
