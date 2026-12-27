// Written for solidcorex. Apache-2.0.
//! A piece of the rest of a cone's and a cylinder's section that stands apart from the
//! crescent beside the generator they share (row PF3990, [`super`]): its exact cubic.
//!
//! **The curve.** The rest is `apex + N(c, s) / W(c, s)` at the direction `(c, s)` of the pencil
//! of planes, both homogeneous cubics, `W = den c (c^2 + s^2)`. Along the straight run of
//! directions from one end of the piece to the other each is a cubic in the run's parameter,
//! whose Bernstein coefficients are its polar form at the ends. Cut at the run's middle, the
//! bisector of two unit directions under a half turn apart, each half turns by less than a
//! quarter, so every weight there has `den`'s sign (`c > 0` inside a piece, and the product of
//! any two of its directions is positive). Both halves run on one parameter, so the curve is
//! as smooth across the middle knot as the cubic is.
//!
//! **Its distance from the walls.** What the caller keeps is the stored curve, so it is held to
//! the stored walls and not to the class: with `w = C - o` and `W` its weight, `|w x z|^2 - r^2`
//! (the cylinder) and `|w x z|^2 - (r + k w . z)^2` (the cone), times `W^2`, are polynomials of
//! degree six in the parameter. The quotient of one's and `W^2`'s Bernstein coefficients, in
//! interval arithmetic, bounds it over the whole piece; over the radius it bounds the
//! distance. The class's moves, the cut's and the net's rounding are all in it.
//!
//! **The section's distance from it.** Read off the stored curve and the stored walls alone, no
//! angle of the class. At a point `C` of the curve the wall's signed distance `(rho - r - k h) /
//! sqrt(1 + k^2)` (`k = 0` the cylinder's) has the unit gradient `(e_rho - k z) / sqrt(1 + k^2)`.
//! Times `rho` that is along `w - (w . z) z - k rho z`, whose `rho` is the wall's radius at the
//! height of `C` give or take the bound above (`gap`): over a run of the curve every such vector
//! is in the box of the control points' (their weights are positive), so the two walls' boxes
//! enclose the sine of the angle between the gradients there ([`Net::sine`]). A run whose boxes
//! are too wide to tell it is halved. `sin` is the least over the runs.
//! Newton's method on the two signed distances from `C`, in the plane of the two gradients there,
//! starts at most `sqrt 2 gap` from zero, its Jacobian's inverse at most `sqrt 2 / sin`. A signed
//! distance's second derivative is at most one over the distance from that wall's axis. With `m`
//! the least distance of the curve from either axis and `16 gap <= sin^2 m`, the ball of radius
//! `4 gap / sin <= m / 4` round `C` stays `3 m / 4` off both axes, so the second derivatives are
//! under `2 / m` each in all of it and the method converges in it (Kantorovich): a point of the
//! section stands within `4 gap / sin` of `C`. That is [`IntersectionCurve::near`], stated
//! however small: how far the class moved the cylinder and what the numbers round are both in it.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::super::Contact;
use super::super::clip::Clip;
use super::super::coaxial::{Form, Revolution};
use super::super::{IntersectionCurve, IntersectionPoint};
use super::{Generator, Span};

/// What a piece answers.
pub(super) enum Piece {
    /// Its curve, along `n_a x n_b`.
    Curve(Box<IntersectionCurve>),
    /// A piece no longer than the tolerance, as [`Clip::clip`] answers one.
    Point(IntersectionPoint),
}

/// The piece `span` of `g`'s rest (module docs), the walls meeting along it as `contact` says,
/// `walls` the cone and the cylinder as stored. `None` where a weight is not positive, or the section is not proved within the
/// tolerance of the curve.
pub(super) fn piece(
    g: &Generator,
    walls: [&Revolution; 2],
    (span, contact): (Span, Contact),
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Piece> {
    let mut net = Net::of(g, span)?;
    let mut curve = net.curve()?;
    let [p, d] = curve.derivs::<2>(0.5, Approach::Above).ok()?;
    if clip.backwards(Point3::from(p), Vec3::from(d)) {
        net.0.reverse();
        curve = net.curve()?;
    }
    let near = net.near(walls, tol)?;
    let mid = Point3::from(p);
    let [p0, p1] = [net.0.first()?.0, net.0.last()?.0];
    if p0.distance(mid) <= tol && p1.distance(mid) <= tol && p0.distance(p1) <= tol {
        return Some(Piece::Point(IntersectionPoint {
            point: mid,
            contact,
            narrow: false,
        }));
    }
    Some(Piece::Curve(Box::new(IntersectionCurve {
        near: Length::from_mm(near),
        ..IntersectionCurve::new(
            Curve::Nurbs(Arc::new(curve)),
            Extent1d::new(0.0, 1.0)?,
            contact,
        )
    })))
}

/// The curve's control points and weights: two cubic Bezier pieces, their joint shared.
pub(super) struct Net([(Point3, f64); 7]);

impl Net {
    /// The net of `g`'s rest over `span` (module docs), every weight positive.
    pub(super) fn of(g: &Generator, [p, q]: Span) -> Option<Self> {
        let unit = |[c, s]: [f64; 2]| {
            let l = fmath::hypot(c, s);
            [c / l, s / l]
        };
        let (p, q) = (unit(p), unit(q));
        let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
        let den = g.den_poly();
        let mut out = [(Point3::ORIGIN, 0.0); 7];
        let runs = [
            [p, p, p],
            [p, p, m],
            [p, m, m],
            [m, m, m],
            [m, m, q],
            [m, q, q],
            [q, q, q],
        ];
        for (slot, at) in out.iter_mut().zip(runs) {
            let f = polar(at);
            let mut n = Vec3::ZERO;
            let mut w = 0.0;
            for ((&a, &b), &k) in g.num.iter().zip(&den).zip(&f) {
                n += a * k;
                w += b * k;
            }
            // `den`'s sign off both.
            let weight = w * g.den.signum();
            if weight.is_nan() || weight <= 0.0 {
                return None;
            }
            *slot = (g.apex + n / w, weight);
        }
        Some(Self(out))
    }

    pub(super) fn curve(&self) -> Option<NurbsCurve<3>> {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
        let points = self.0.iter().map(|(p, _)| [p.x, p.y, p.z]).collect();
        let weights = self.0.iter().map(|(_, w)| *w).collect();
        NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, Some(weights)).ok()
    }

    /// The farthest the curve stands from `wall`, a cone or a cylinder (module docs), and the
    /// wall's least radius at the heights of the curve.
    fn off(&self, wall: &Revolution) -> Option<[f64; 2]> {
        let (r, k) = radius(wall)?;
        let iv = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
        let z = iv(wall.axes.z);
        let o = [wall.axes.o.x, wall.axes.o.y, wall.axes.o.z].map(Ivl::from);
        // Each control point's `W w x z`, the wall's radius at its height times `W`, and `W`.
        let mut rows = [([Ivl::from(0.0); 3], Ivl::from(0.0), Ivl::from(0.0)); 7];
        let mut least: Option<Ivl> = None;
        for (row, &(p, w)) in rows.iter_mut().zip(&self.0) {
            let w = Ivl::from(w);
            let [x, y, h] = [p.x, p.y, p.z].map(Ivl::from);
            let [x, y, h] = [x - o[0], y - o[1], h - o[2]];
            let cross = [
                y * z[2] - h * z[1],
                h * z[0] - x * z[2],
                x * z[1] - y * z[0],
            ];
            let radius = Ivl::from(r) + (x * z[0] + y * z[1] + h * z[2]).times_point(k);
            least = Some(least.map_or(radius, |l| l.hull(radius)));
            *row = (cross.map(|c| c * w), radius * w, w);
        }
        // The radius at every point is between the control points'.
        let least = least?.mig();
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let mut most = 0.0_f64;
        for piece in [rows.get(0..4)?, rows.get(3..7)?] {
            for order in 0..7_usize {
                let (mut f, mut ww) = (Ivl::from(0.0), Ivl::from(0.0));
                for (i, ((a, ra, wa), bi)) in piece.iter().zip(BINOMIAL).enumerate() {
                    let Some(j) = order.checked_sub(i) else {
                        continue;
                    };
                    let (Some((b, rb, wb)), Some(bj)) = (piece.get(j), BINOMIAL.get(j)) else {
                        continue;
                    };
                    let share = bi * bj;
                    let dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] - *ra * *rb;
                    f = f + dot.times_point(share);
                    ww = ww + (*wa * *wb).times_point(share);
                }
                // The two forms' common `1 / C(6, k)` drops out.
                if !ww.is_positive() {
                    return None;
                }
                most = most.max((f / ww).mag());
            }
        }
        let off = (Ivl::from(most) / Ivl::from(least)).hi;
        off.is_finite().then_some([off, least])
    }

    /// How far the walls' section may stand from the curve (module docs); `None` where it is not
    /// proved within `tol`.
    fn near(&self, walls: [&Revolution; 2], tol: f64) -> Option<f64> {
        let [[ga, ra], [gb, rb]] = [self.off(walls[0])?, self.off(walls[1])?];
        let gap = ga.max(gb);
        // The curve's least distance from either axis, taken down, as the sines and the answer,
        // by more than the few operations' rounding.
        let m = (ra.min(rb) - gap) * (1.0 - 1e-9);
        if m.is_nan() || m <= 0.0 {
            return None;
        }
        let need = (4.0 * (gap / m).sqrt()).max(4.0 * gap / tol) * (1.0 + 1e-9);
        let sin = self.sine(walls, gap, need)?;
        Some(4.0 * gap / sin * (1.0 + 1e-9))
    }

    /// A lower bound, at least `need`, of the sine the two walls' gradients part by along the
    /// curve, itself within `gap` of either wall (module docs); `None` where a run holds a place
    /// under `need`, or [`HALVINGS`] do not tell it from one.
    pub(super) fn sine(&self, walls: [&Revolution; 2], gap: f64, need: f64) -> Option<f64> {
        // Each control point's weight, times each wall's gradient there (the radius the wall's),
        // and the weight.
        let mut rows: [Row; 7] = [([[Ivl::from(0.0); 3]; 2], Ivl::from(0.0)); 7];
        // What the radius being read to `gap` only moves each gradient by.
        let mut slip = [[Ivl::from(0.0); 3]; 2];
        for (i, wall) in walls.into_iter().enumerate() {
            let (r, k) = radius(wall)?;
            let z = [wall.axes.z.x, wall.axes.z.y, wall.axes.z.z].map(Ivl::from);
            let o = wall.axes.o;
            let by = Ivl::new(-gap, gap).times_point(k);
            *slip.get_mut(i)? = z.map(|z| z * by);
            for (row, &(p, w)) in rows.iter_mut().zip(&self.0) {
                let w = Ivl::from(w);
                let q =
                    [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(p, o)| Ivl::from(p) - Ivl::from(o));
                let h = q[0] * z[0] + q[1] * z[1] + q[2] * z[2];
                let along = h + (Ivl::from(r) + h.times_point(k)).times_point(k);
                *row.0.get_mut(i)? = [
                    q[0] - z[0] * along,
                    q[1] - z[1] * along,
                    q[2] - z[2] * along,
                ]
                .map(|c| c * w);
                row.1 = w;
            }
        }
        let [a, b, c, d, e, f, g] = rows;
        let mut runs = vec![([a, b, c, d], HALVINGS), ([d, e, f, g], HALVINGS)];
        let mut least = 1.0_f64;
        while let Some((run, left)) = runs.pop() {
            let sin = sines(&run, &slip);
            if sin.lo >= need && (sin.lo >= least || sin.lo >= 0.5 * sin.hi) {
                least = least.min(sin.lo);
                continue;
            }
            if sin.hi.is_nan() || sin.hi < need {
                return None;
            }
            let left = left.checked_sub(1)?;
            runs.extend(halves(&run).map(|half| (half, left)));
        }
        Some(least)
    }
}

/// The most times a run is halved to tell the sine along it: one of a few thousandths of the
/// angle the walls turn by over the whole piece is told.
const HALVINGS: u32 = 12;

/// Two walls' gradients at a control point times its weight, and the weight.
type Row = ([[Ivl; 3]; 2], Ivl);

/// The radius of a cone or a cylinder at its axes' origin, and its slope.
fn radius(wall: &Revolution) -> Option<(f64, f64)> {
    match wall.form {
        Form::Cylinder { r } => Some((r, 0.0)),
        Form::Cone { r, k } => Some((r, k)),
        _ => None,
    }
}

/// The sines of the angles between the two walls' gradients along a run: any gradient of the
/// one's box, `slip` wider, with any of the other's.
fn sines(run: &[Row; 4], slip: &[[Ivl; 3]; 2]) -> Ivl {
    let [first, rest @ ..] = run;
    let at = |(n, w): &Row| n.map(|n| n.map(|c| c / *w));
    let mut boxes = at(first);
    for row in rest {
        for (b, n) in boxes.iter_mut().zip(at(row)) {
            for (b, c) in b.iter_mut().zip(n) {
                *b = b.hull(c);
            }
        }
    }
    for (b, s) in boxes.iter_mut().zip(slip) {
        for (b, s) in b.iter_mut().zip(s) {
            *b = *b + *s;
        }
    }
    let length = |[x, y, z]: [Ivl; 3]| (x.square() + y.square() + z.square()).sqrt();
    let [a, b] = boxes;
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    length(cross) / (length(a) * length(b))
}

/// The two halves of a run, by de Casteljau's rule.
fn halves(run: &[Row; 4]) -> [[Row; 4]; 2] {
    let mid = |(a, v): Row, (b, w): Row| -> Row {
        let half = |x: Ivl, y: Ivl| (x + y).times_point(0.5);
        let [[a0, a1, a2], [a3, a4, a5]] = a;
        let [[b0, b1, b2], [b3, b4, b5]] = b;
        (
            [
                [half(a0, b0), half(a1, b1), half(a2, b2)],
                [half(a3, b3), half(a4, b4), half(a5, b5)],
            ],
            half(v, w),
        )
    };
    let [a, b, c, d] = *run;
    let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    [[a, ab, abc, m], [m, bcd, cd, d]]
}

/// `C(3, i)`.
const BINOMIAL: [f64; 4] = [1.0, 3.0, 3.0, 1.0];

/// The polar forms at three directions of the monomials `c^3`, `c^2 s`, `c s^2`, `s^3`.
fn polar([[c0, s0], [c1, s1], [c2, s2]]: [[f64; 2]; 3]) -> [f64; 4] {
    [
        c0 * c1 * c2,
        (s0 * c1 * c2 + c0 * s1 * c2 + c0 * c1 * s2) / 3.0,
        (c0 * s1 * s2 + s0 * c1 * s2 + s0 * s1 * c2) / 3.0,
        s0 * s1 * s2,
    ]
}
