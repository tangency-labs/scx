// Written for solidcorex. Apache-2.0.
//! A certified bound of the Hausdorff distance between two curves that both run along one
//! circle, whatever their parameterisations: a circular arc's rational form and a curve
//! computed along it (research 88 PT902, area curve slice 4).
//!
//! Ported from solidcore `solidcore/crates/solidcore-kernel/src/nurbs/circle_deviation.rs`
//! (pin 08ddd4cd09), which has no upstream. [`crate::deviation`] compares two curves at equal
//! parameters, which an arc and a curve fitted along it do not share. Here each curve is
//! compared with a reference circle, and the two with each other through it.
//!
//! **Frame.** The circle's frame `M` (rows: its X axis, its Y axis and their computed cross
//! product) maps a point `p` to `M (p - c)`, where the circle is `x² + y² = r², z = 0`. `M` is
//! orthonormal up to `g`, the largest deviation of `M Mᵀ` from the identity, each entry
//! computed with its rounding. So `‖M Mᵀ - I‖₂ ≤ 3 g`, and for `3 g ≤ 1/2` distances change
//! between the spaces by at most `s = 1 + 3 g`. The bound is found in `M`'s space and
//! multiplied by `s`.
//!
//! **One curve.** Over its range the curve is cut at its knots, and each piece's homogeneous
//! Bezier points `(X, Y, Z, W)` are blossomed on its span ([`crate::length`]'s spans) and
//! mapped into the frame. Its points then satisfy:
//!
//! - `F = x² + y² - r² = N / W²` with `N = X² + Y² - r² W²`, of twice the degree, whose
//!   Bernstein coefficients are the products' (`N_k = Σ_(i+j=k) C(p,i) C(p,j) / C(2p,k)
//!   (X_i X_j + Y_i Y_j - r² W_i W_j)`), and likewise `W² = Σ V_k B_k` with every `V_k > 0`.
//!   So `F` is a weighted mean of the `N_k / V_k`: `|F| ≤ max |N_k| / V_k` and
//!   `F ≥ min N_k / V_k` on a piece. `N` and `V` are halved by de Casteljau while a piece's
//!   bound is well above the largest `|F|` seen at a piece's end, at most [`MAX_LEVEL`] times
//!   and [`MAX_ITEMS`] pieces per curve. Then `ρ = √(x² + y²) ≥ ρ_min = √(r² + min F)` and
//!   `|ρ - r| ≤ D_ρ = max|F| / (ρ_min + r)`.
//! - `|z| ≤ D_z`, the largest `|Z_i / W_i|` (the convex hull).
//! - Its ends' planar directions `u0`, `u1`, ordered so that `u0 × u1 > 0`. With
//!   `m = û0 + û1`, every control point has `m · p > 0`, so the polar angle about `m` is
//!   continuous in `(-π/2, π/2)`, and the ends lie on either side of `m`.
//! - `ℓ`, the largest signed distance of a control point past the half plane of `u1` or of
//!   `u0`: how far the curve runs past its ends' angles.
//!
//! The curve is then within `H = √((D_ρ + ℓ² / ρ_min)² + ℓ² + D_z²)` of the arc `A'` of the
//! circle between its ends' angles, both ways (the pin's module docs give the steps).
//!
//! **Two curves.** `H(a, b) ≤ H(a, A') + H(A', B') + H(B', b)`. With `b`'s ends on `a`'s side
//! (`m_a · u > 0`), all four ends' angles lie in one chart and the two arcs are within
//! `max(r |û_a0 - û_b0|, r |û_a1 - û_b1|)` of each other.
//!
//! **Rounding.** A blossomed Bezier point carries its span's rounding ([`crate::length`]:
//! `gamma(9p + 3)` of the span's size for the difference point, `gamma(9p)` of its largest
//! weight for the weight). Adding the span's origin back carries `gamma(2)` of the terms. A
//! homogeneous error `e` moves the point by at most `√3 e (1 + P) / W̃` (`P` its largest
//! coordinate, `W̃` the least weight less its rounding), counted as `2 e (1 + P) / W̃`. The
//! frame map carries `gamma(5)` of its terms and `16 · 2^-1074` for steps in the subnormal
//! range. `N_k` and `V_k` carry `gamma(2p + 12)` of their terms' largest sum, and each halving
//! level `n` more roundings of a degree-`n` polynomial.
//!
//! **Underflow.** A rational curve is first given weights scaled, exactly, by the power of two
//! that brings the largest into `[1, 2)` (no bound when that is not exact). A radius below
//! [`R_MIN`] has no bound. A planar product that underflows has no error bound (no bound).
//! `D_z`, `ℓ` and `D_ρ`'s sum are raised to [`FLOOR`] when positive and below it.
//!
//! Against the pin:
//!
//! - **Bezier points by blossoming,** where the pin inserted knots (`refine`, then
//!   `decompose_bez`, at `gamma(12 (I + 1))` of twice the size for `I` inserted knots). One
//!   extraction serves the length bracket and this, and its rounding does not grow with the
//!   knots inserted.
//! - **Unclamped knots** are taken: a span's blossoms do not need clamped ends. The pin
//!   refused them. A knot repeated past the degree inside the domain cannot occur
//!   (`NurbsCurve::new` refuses a curve that breaks), so the pin's refusal of it is not
//!   needed.
//! - **A degree past the pin's [`MAX_DEGREE`]** (17) has no bound: the binomials `C(2p, k)` are
//!   then not all exact. The pin's curves could not have one.
//! - **No proof-work hook** (`_with_work`): scx counts work by the caller's budget, not by
//!   allocation credits.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;

use crate::NurbsCurve;
use crate::length::{H, Span};

/// The most times a piece's `N` and `W²` are halved (the pin's constant).
pub const MAX_LEVEL: usize = 20;

/// The most pieces one curve's `F` bound looks at, halved ones included (the pin's constant).
pub const MAX_ITEMS: usize = 1 << 13;

/// The smallest radius a bound is given for (the pin's constant).
pub const R_MIN: f64 = 1e-90;

/// What `D_z`, `ℓ` and `D_ρ`'s sum are raised to when positive and below it, so that their
/// squares are normal (the pin's constant).
pub const FLOOR: f64 = 1e-150;

/// The highest degree a bound is given for: the pin's `MAX_DEGREE`, below which every
/// binomial `C(2p, k)` is an integer under `2^53` and so exact.
pub const MAX_DEGREE: usize = 17;

/// The reference circle: centre `center`, radius `radius`, in the plane of `x_axis` and
/// `y_axis` (unit and orthogonal up to rounding; the module docs count how far).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefCircle {
    /// The centre.
    pub center: Vec3,
    /// The unit X axis of the circle's plane.
    pub x_axis: Vec3,
    /// The unit Y axis of the circle's plane.
    pub y_axis: Vec3,
    /// The radius.
    pub radius: f64,
}

/// Why two curves have no bound and it is the input's fault.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CircleDeviationError {
    /// The radius is not finite and positive.
    Radius {
        /// The radius given.
        radius: f64,
    },
    /// The circle's numbers are not finite, or its axes are not unit and orthogonal.
    Axes,
    /// A range is not finite, of no length, or reaches past its curve's domain.
    Range {
        /// The range asked.
        range: Extent1d,
        /// The domain.
        domain: Extent1d,
    },
    /// The bound overflows.
    Overflow,
}

impl CircleDeviationError {
    /// The error's kind: [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Radius { .. } => "circle_deviation_radius",
            Self::Axes => "circle_deviation_axes",
            Self::Range { .. } => "circle_deviation_range",
            Self::Overflow => "circle_deviation_overflow",
        }
    }
}

impl fmt::Display for CircleDeviationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Radius { radius } => write!(f, "a circle of radius {radius}"),
            Self::Axes => f.write_str("a circle whose axes are not finite, unit and orthogonal"),
            Self::Range { range, domain } => write!(
                f,
                "the range [{}, {}] is of no length or not within the domain [{}, {}]",
                range.min(),
                range.max(),
                domain.min(),
                domain.max()
            ),
            Self::Overflow => f.write_str("the bound overflows"),
        }
    }
}

impl std::error::Error for CircleDeviationError {}

type Result<T> = core::result::Result<T, CircleDeviationError>;

/// A bound `d` such that every point of `a` over `ia` is within `d` of a point of `b` over
/// `ib`, and every point of `b` over `ib` within `d` of a point of `a` over `ia`, every
/// rounding included, found through `circle`, which both run along (module docs).
///
/// `Ok(None)` (no bound, an answer) when a curve does not run along the circle closely enough
/// for one: a point on its axis, a half turn or more, or ends not on one side; or when the
/// numbers leave the range the rounding is counted in (a radius below [`R_MIN`], a weight
/// scaling that is not exact, a degree past [`MAX_DEGREE`], a weight within its rounding of
/// zero).
///
/// # Errors
///
/// [`CircleDeviationError::Radius`] and [`CircleDeviationError::Axes`] for the circle,
/// [`CircleDeviationError::Range`] for a range, [`CircleDeviationError::Overflow`] when a
/// coefficient or the bound overflows.
pub fn hausdorff_about_circle(
    a: &NurbsCurve<3>,
    ia: Extent1d,
    b: &NurbsCurve<3>,
    ib: Extent1d,
    circle: &RefCircle,
) -> Result<Option<f64>> {
    let r = checked_radius(circle)?;
    check_range(a, ia)?;
    check_range(b, ib)?;
    if r < R_MIN {
        return Ok(None);
    }
    let frame = Frame::of(circle)?;
    let Some(na) = Near::of(a, ia, &frame, r)? else {
        return Ok(None);
    };
    let Some(nb) = Near::of(b, ib, &frame, r)? else {
        return Ok(None);
    };
    through(&na, &nb, &frame, r)
}

/// [`hausdorff_about_circle`] of the curve `a` over `ia` against itself: twice its distance
/// from the arc of `circle` between its ends' angles, both ways (module docs, "Two curves"
/// with `b` the same curve). The same bound, every rounding included, read off one pass over
/// the curve instead of two (row PF4518: `Curve::as_arc_within` proves each piece of a
/// rational quadratic this way).
///
/// # Errors
///
/// Those of [`hausdorff_about_circle`].
pub fn hausdorff_self_about_circle(
    a: &NurbsCurve<3>,
    ia: Extent1d,
    circle: &RefCircle,
) -> Result<Option<f64>> {
    let r = checked_radius(circle)?;
    check_range(a, ia)?;
    if r < R_MIN {
        return Ok(None);
    }
    let frame = Frame::of(circle)?;
    let Some(na) = Near::of(a, ia, &frame, r)? else {
        return Ok(None);
    };
    through(&na, &na, &frame, r)
}

/// The circle's radius, finite and above zero.
fn checked_radius(circle: &RefCircle) -> Result<f64> {
    let r = circle.radius;
    if r.is_finite() && r > 0.0 {
        Ok(r)
    } else {
        Err(CircleDeviationError::Radius { radius: r })
    }
}

/// The bound between the curves `na` and `nb` describe, through the circle of radius `r` in
/// `frame` (module docs, "Two curves").
fn through(na: &Near, nb: &Near, frame: &Frame, r: f64) -> Result<Option<f64>> {
    // `b`'s ends on `a`'s side, so that all four ends' angles share `a`'s chart
    if !(na.on_side(nb.u0) && na.on_side(nb.u1)) {
        return Ok(None);
    }
    let chord = |p: [f64; 2], q: [f64; 2]| -> Option<f64> {
        let (p, q) = (unit(p)?, unit(q)?);
        let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
        // each unit vector's components carry `gamma(4)`, the difference and norm more
        Some(r * ((dx * dx + dy * dy).sqrt() + 4.0 * gamma(4)) * (1.0 + gamma(4)))
    };
    let (Some(c0), Some(c1)) = (chord(na.u0, nb.u0), chord(na.u1, nb.u1)) else {
        return Ok(None);
    };
    let arcs = c0.max(c1);
    let s = frame.stretch;
    let moved = s * (na.real_moved + nb.real_moved) + na.frame_moved + nb.frame_moved;
    let bound = s * (na.h + nb.h + arcs + moved) * (1.0 + gamma(6));
    if !bound.is_finite() {
        return Err(CircleDeviationError::Overflow);
    }
    Ok(Some(bound))
}

/// A range that is finite, of some length and within the curve's domain.
fn check_range(c: &NurbsCurve<3>, range: Extent1d) -> Result<()> {
    let domain = c.domain();
    let (lo, hi) = (range.min(), range.max());
    if lo.is_finite() && hi.is_finite() && domain.min() <= lo && lo < hi && hi <= domain.max() {
        Ok(())
    } else {
        Err(CircleDeviationError::Range { range, domain })
    }
}

/// `v` divided by its length; `None` for a vector too short (or too long) to divide.
fn unit(v: [f64; 2]) -> Option<[f64; 2]> {
    let [x, y] = v;
    let n = (x * x + y * y).sqrt();
    if !(n.is_finite() && n > f64::MIN_POSITIVE) {
        return None;
    }
    Some([x / n, y / n])
}

/// The circle's frame: its rows, centre and stretch `s` (module docs).
struct Frame {
    rows: [Vec3; 3],
    center: Vec3,
    stretch: f64,
}

impl Frame {
    fn of(c: &RefCircle) -> Result<Self> {
        let (e1, e2) = (c.x_axis, c.y_axis);
        let n = Vec3::new(
            e1.y * e2.z - e1.z * e2.y,
            e1.z * e2.x - e1.x * e2.z,
            e1.x * e2.y - e1.y * e2.x,
        );
        let rows = [e1, e2, n];
        let fin = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
        if !(rows.iter().all(|&v| fin(v)) && fin(c.center)) {
            return Err(CircleDeviationError::Axes);
        }
        let mut g = 0.0_f64;
        for (i, p) in rows.iter().enumerate() {
            for (j, q) in rows.iter().enumerate() {
                let dot = p.x * q.x + p.y * q.y + p.z * q.z;
                let sum = (p.x * q.x).abs() + (p.y * q.y).abs() + (p.z * q.z).abs();
                let id = if i == j { 1.0 } else { 0.0 };
                g = g.max(((dot - id).abs() + gamma(4) * sum) * (1.0 + gamma(2)));
            }
        }
        let three_g = 3.0 * g * (1.0 + gamma(1));
        if three_g.is_nan() || three_g > 0.5 {
            return Err(CircleDeviationError::Axes);
        }
        Ok(Self {
            rows,
            center: c.center,
            stretch: (1.0 + three_g) * (1.0 + gamma(1)),
        })
    }

    /// The homogeneous point `(x, y, z, w)` in the frame, `M (x - w c)`, and the error bound
    /// of each of its coordinates (module docs).
    fn map(&self, p: [f64; 4]) -> ([f64; 4], f64) {
        let [x, y, z, w] = p;
        let d = [
            x - w * self.center.x,
            y - w * self.center.y,
            z - w * self.center.z,
        ];
        let m = [
            x.abs() + (w * self.center.x).abs(),
            y.abs() + (w * self.center.y).abs(),
            z.abs() + (w * self.center.z).abs(),
        ];
        let mut out = [0.0; 4];
        let mut err = 0.0_f64;
        for (o, e) in out.iter_mut().zip(&self.rows) {
            let [d0, d1, d2] = d;
            let [m0, m1, m2] = m;
            *o = e.x * d0 + e.y * d1 + e.z * d2;
            let sum = e.x.abs() * m0 + e.y.abs() * m1 + e.z.abs() * m2;
            err = err.max(gamma(5) * sum * (1.0 + gamma(4)) + 16.0 * f64::from_bits(1));
        }
        out[3] = w;
        (out, err)
    }
}

/// Whether `x y`, rounded, may have lost more than its relative rounding.
fn underflows(x: f64, y: f64) -> bool {
    x != 0.0 && y != 0.0 && (x * y).abs() < f64::MIN_POSITIVE
}

/// The error bound of `a ± b`, the rounded products `x0 y0` and `x1 y1`: `gamma(2)` of the
/// magnitudes' sum, or infinite when a product underflowed (no bound).
fn two_terms([x0, y0, x1, y1]: [f64; 4], a: f64, b: f64) -> f64 {
    if underflows(x0, y0) || underflows(x1, y1) {
        f64::INFINITY
    } else {
        gamma(2) * (a.abs() + b.abs())
    }
}

/// `p × q` (planar) and its error bound.
fn cross(p: [f64; 2], q: [f64; 2]) -> (f64, f64) {
    let (a, b) = (p[0] * q[1], p[1] * q[0]);
    (a - b, two_terms([p[0], q[1], p[1], q[0]], a, b))
}

/// `p · q` (planar) and its error bound.
fn dot(p: [f64; 2], q: [f64; 2]) -> (f64, f64) {
    let (a, b) = (p[0] * q[0], p[1] * q[1]);
    (a + b, two_terms([p[0], q[0], p[1], q[1]], a, b))
}

/// What one curve's comparison with the circle gives (module docs).
struct Near {
    /// Its ends' planar directions, `u0 × u1 > 0`.
    u0: [f64; 2],
    u1: [f64; 2],
    /// `m = û0 + û1`.
    m: [f64; 2],
    /// Its Hausdorff distance from the arc `A'` (in the frame).
    h: f64,
    /// How far rounding moved its points before they were mapped (real space) and after.
    real_moved: f64,
    frame_moved: f64,
}

impl Near {
    /// Whether the direction `u` is on `m`'s side, rounding included.
    fn on_side(&self, u: [f64; 2]) -> bool {
        let (d, e) = dot(u, self.m);
        d > e
    }

    fn of(c: &NurbsCurve<3>, range: Extent1d, frame: &Frame, r: f64) -> Result<Option<Self>> {
        let p = c.degree();
        if !(1..=MAX_DEGREE).contains(&p) {
            return Ok(None);
        }
        let Some(c) = c.weights_near_one() else {
            return Ok(None);
        };
        let c = &*c;
        // the Bezier points of each knot span's piece, absolute and homogeneous, with the
        // error of each coordinate (module docs)
        let (lo, hi) = (range.min(), range.max());
        let mut breaks = vec![lo];
        breaks.extend(c.knots().iter().copied().filter(|&t| lo < t && t < hi));
        breaks.push(hi);
        breaks.dedup();
        let mut mapped: Vec<Vec<[f64; 4]>> = Vec::new();
        let (mut e_ref, mut e_frame) = (0.0_f64, 0.0_f64);
        let (mut w_low, mut w_min) = (f64::INFINITY, f64::INFINITY);
        for w in breaks.windows(2) {
            let [a, b] = *w else { continue };
            if b <= a {
                continue;
            }
            let Some(span) = Span::of(c, 0.5 * (a + b)) else {
                return Ok(None);
            };
            if !(span.start <= a && b <= span.end) {
                return Ok(None);
            }
            w_low = w_low.min(span.w_min);
            let o = span.origin;
            let o_max = o.x.abs().max(o.y.abs()).max(o.z.abs());
            let mut pts = Vec::with_capacity(span.p + 1);
            for H { x, w } in span.bezier(a, b) {
                let h = [x.x + w * o.x, x.y + w * o.y, x.z + w * o.z, w];
                let terms = [
                    x.x.abs() + (w * o.x).abs(),
                    x.y.abs() + (w * o.y).abs(),
                    x.z.abs() + (w * o.z).abs(),
                ];
                let added = terms.iter().fold(0.0_f64, |m, &t| m.max(t));
                let e =
                    (span.rounding + span.rounding_w * o_max + gamma(2) * added) * (1.0 + gamma(2));
                e_ref = e_ref.max(e).max(span.rounding_w);
                w_min = w_min.min(w);
                let (q, ef) = frame.map(h);
                if !(q.iter().all(|x| x.is_finite()) && ef.is_finite()) {
                    return Err(CircleDeviationError::Overflow);
                }
                e_frame = e_frame.max(ef);
                pts.push(q);
            }
            mapped.push(pts);
        }
        if !(w_low > 0.0 && w_min > 0.0 && w_min.is_finite()) || e_ref.is_nan() {
            return Ok(None);
        }
        // the curve's largest coordinate: its control points', whose hull holds it
        let largest = c
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()))
            * (1.0 + gamma(1));
        let w_low = w_low * (1.0 - gamma(1));
        // multiplied by the frame's stretch where it is summed (`hausdorff_about_circle`)
        let real_moved = 2.0 * e_ref * (1.0 + largest) / w_low * (1.0 + gamma(4));
        let frame_moved = 2.0 * e_frame / w_min * (1.0 + gamma(2));

        // the ends' directions, ordered
        let first = mapped.first().and_then(|p| p.first()).copied();
        let last = mapped.last().and_then(|p| p.last()).copied();
        let (Some([x0, y0, _, _]), Some([x1, y1, _, _])) = (first, last) else {
            return Ok(None);
        };
        let (mut u0, mut u1) = ([x0, y0], [x1, y1]);
        let (turn, e) = cross(u0, u1);
        if !turn.is_finite() {
            return Err(CircleDeviationError::Overflow);
        }
        // an infinite `e`: a product underflowed, or the sum overflowed; no bound
        if turn.abs() <= e {
            return Ok(None);
        }
        if turn < 0.0 {
            std::mem::swap(&mut u0, &mut u1);
        }
        let (Some(h0), Some(h1)) = (unit(u0), unit(u1)) else {
            return Ok(None);
        };
        let m = [h0[0] + h1[0], h0[1] + h1[1]];
        let (c1, e1) = cross(m, u1);
        let (c0, e0) = cross(u0, m);
        if !(c1 > e1 && c0 > e0) {
            return Ok(None);
        }
        // the half plane, the height and the overrun past the ends' angles
        let (n0, n1) = (
            (u0[0] * u0[0] + u0[1] * u0[1]).sqrt() * (1.0 - gamma(3)),
            (u1[0] * u1[0] + u1[1] * u1[1]).sqrt() * (1.0 - gamma(3)),
        );
        let mut d_z = 0.0_f64;
        let mut over = 0.0_f64;
        for &[x, y, z, w] in mapped.iter().flatten() {
            let (d, e) = dot([x, y], m);
            if d <= e {
                return Ok(None);
            }
            let q = (z / w).abs() * (1.0 + gamma(1));
            d_z = d_z.max(if z != 0.0 && q < FLOOR { FLOOR } else { q });
            let (a, ea) = cross(u1, [x, y]);
            let (b, eb) = cross([x, y], u0);
            if !(ea.is_finite() && eb.is_finite()) {
                return Ok(None);
            }
            let past = ((a + ea) / n1).max((b + eb) / n0);
            if past > 0.0 {
                let o = past / w * (1.0 + gamma(3));
                over = over.max(if o < FLOOR { FLOOR } else { o });
            }
        }
        let Some((f_abs, f_low)) = f_bounds(&mapped, r)? else {
            return Ok(None);
        };
        let r2 = r * r;
        // `r² + min F`, rounded down
        let rho2 = if f_low < 0.0 {
            (r2 * (1.0 - gamma(1)) + f_low) * (1.0 - gamma(1))
        } else {
            (r2 + f_low) * (1.0 - gamma(2))
        };
        if rho2.is_nan() || rho2 <= 0.0 {
            return Ok(None);
        }
        let rho_min = rho2.sqrt() * (1.0 - gamma(1));
        let d_rho = f_abs / (rho_min + r) * (1.0 + gamma(2));
        let radial = ((d_rho + over * over / rho_min) * (1.0 + gamma(3))).max(FLOOR);
        let h = (radial * radial + over * over + d_z * d_z).sqrt() * (1.0 + gamma(5));
        if !h.is_finite() {
            return Err(CircleDeviationError::Overflow);
        }
        Ok(Some(Self {
            u0,
            u1,
            m,
            h,
            real_moved,
            frame_moved,
        }))
    }
}

/// One piece of `N` and `V = W²` being halved: their Bernstein coefficients and its level.
struct Item {
    n: Vec<f64>,
    v: Vec<f64>,
    level: usize,
    /// The largest sums of the terms' magnitudes of `N`'s and of `V`'s coefficients.
    s_n: f64,
    s_v: f64,
}

/// The halves of a Bernstein polynomial's coefficients (de Casteljau at 1/2).
fn halve(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut left = Vec::with_capacity(c.len());
    let mut right = Vec::with_capacity(c.len());
    let mut row = c.to_vec();
    while let Some(&first) = row.first() {
        left.push(first);
        if let Some(&last) = row.last() {
            right.push(last);
        }
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(a, b)| (a + b) * 0.5)
            .collect();
    }
    right.reverse();
    (left, right)
}

/// Bounds `(max |F|, min F)` of `F = x² + y² - r²` over the mapped pieces, every rounding
/// included (module docs). `None` for a weight within its rounding of zero.
fn f_bounds(pieces: &[Vec<[f64; 4]>], r: f64) -> Result<Option<(f64, f64)>> {
    let r2 = r * r;
    let mut stack: Vec<Item> = Vec::new();
    let mut seen = 0.0_f64;
    for pts in pieces.iter().rev() {
        let p = pts.len().saturating_sub(1);
        let deg = 2 * p;
        let (bp, b2p) = (
            scx_num::binomial::binomials(p),
            scx_num::binomial::binomials(deg),
        );
        let mut n = vec![0.0_f64; deg + 1];
        let mut v = vec![0.0_f64; deg + 1];
        let mut mag = vec![0.0_f64; deg + 1];
        for (i, (&[xi, yi, _, wi], &ci)) in pts.iter().zip(bp).enumerate() {
            for (j, (&[xj, yj, _, wj], &cj)) in pts.iter().zip(bp).enumerate() {
                let k = i + j;
                let Some(&ck) = b2p.get(k) else { continue };
                let beta = ci * cj / ck;
                let ww = wi * wj;
                let t = xi * xj + yi * yj - r2 * ww;
                let a = (xi * xj).abs() + (yi * yj).abs() + r2 * ww;
                if let (Some(nk), Some(vk), Some(mk)) = (n.get_mut(k), v.get_mut(k), mag.get_mut(k))
                {
                    *nk += beta * t;
                    *vk += beta * ww;
                    *mk += beta * a;
                }
            }
        }
        if !n.iter().chain(&v).chain(&mag).all(|x| x.is_finite()) {
            return Err(CircleDeviationError::Overflow);
        }
        let k0 = 2 * p + 12;
        let s_n = mag.iter().fold(0.0_f64, |m, &x| m.max(x)) * (1.0 + gamma(k0));
        let s_v = v.iter().fold(0.0_f64, |m, &x| m.max(x)) * (1.0 + gamma(k0));
        for (nv, vv) in [(n.first(), v.first()), (n.last(), v.last())] {
            if let (Some(&nv), Some(&vv)) = (nv, vv) {
                seen = seen.max((nv / vv).abs());
            }
        }
        stack.push(Item {
            n,
            v,
            level: 0,
            s_n,
            s_v,
        });
    }
    let (mut f_abs, mut f_low) = (0.0_f64, f64::INFINITY);
    let mut taken = 0usize;
    while let Some(item) = stack.pop() {
        taken += 1;
        let deg = item.n.len().saturating_sub(1);
        let k = (deg + 12).saturating_add(deg.saturating_mul(item.level));
        let (e_n, e_v) = (gamma(k) * item.s_n, gamma(k) * item.s_v);
        // `F = Σ N_k B_k / Σ V_k B_k` with every `V_k > 0`: a weighted mean of the `N_k / V_k`
        let mut upper = 0.0_f64;
        let mut lower = f64::INFINITY;
        for (&nk, &vk) in item.n.iter().zip(&item.v) {
            let den = vk - e_v;
            if den.is_nan() || den <= 0.0 {
                return Ok(None);
            }
            upper = upper.max((nk.abs() + e_n) / den * (1.0 + gamma(3)));
            let low = nk - e_n;
            lower = lower.min(if low < 0.0 {
                low / den * (1.0 + gamma(3))
            } else {
                low / (vk + e_v) * (1.0 - gamma(3))
            });
        }
        let n_abs = item.n.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        // the pin's test: halve while the bound is past a sixteenth over what is seen
        let split = item.level < MAX_LEVEL
            && taken + stack.len() + 2 <= MAX_ITEMS
            && upper > 1.0625 * seen
            && n_abs > 4.0 * e_n;
        if split {
            let (nl, nr) = halve(&item.n);
            let (vl, vr) = halve(&item.v);
            if let (Some(&nv), Some(&vv)) = (nl.last(), vl.last()) {
                seen = seen.max((nv / vv).abs());
            }
            let level = item.level + 1;
            let (s_n, s_v) = (item.s_n, item.s_v);
            stack.push(Item {
                n: nr,
                v: vr,
                level,
                s_n,
                s_v,
            });
            stack.push(Item {
                n: nl,
                v: vl,
                level,
                s_n,
                s_v,
            });
            continue;
        }
        f_abs = f_abs.max(upper);
        f_low = f_low.min(lower);
    }
    if !(f_abs.is_finite() && f_low.is_finite()) {
        return Err(CircleDeviationError::Overflow);
    }
    Ok(Some((f_abs, f_low)))
}
