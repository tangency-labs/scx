// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_sections.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). SolidCraft's loft
// section matching (`crates/kernel/src/ build.rs` `loft_numbered_loops`, `loft_pairing.rs`, and
// the circle re-splitting of `numbered.rs`), moved into the kernel so no application builds it.
// Changes: the curved segments of #16943 (`length`, `length_to`, `param_at`, `split_span`,
// `tangent`, `nearest`) for scx's two free-form kinds, an ellipse arc and a cubic Bézier, as one
// type both the pairing and the matching read. An ellipse arc is split by its angle, not by de
// Casteljau on a conic span. Areas and moments are in closed form (the pin summed sixteen Gauss
// pieces): an ellipse arc's by its antiderivatives, a cubic's by one eight-point Gauss rule,
// exact for its polynomial integrands. The nearest point is polished by Newton's method from
// the pin's chords (the pin took the chords' nearest point). A held conic (any weight but 1) is
// paired on its own rational form, as the pin's `Seg2::Conic` is (`span`, `split_span`, `conic`),
// its area and moments in closed form (scx-planar `conic_share_lift`; the pin summed them).

//! The free-form segments of a loft section (task PF19-a3; held conics and Béziers of
//! degree 4 to 9, swap seg2): conic arcs and polynomial Béziers, each over its own parameter
//! `s` in `[0, 1]`.
//!
//! - **An ellipse arc** is `c + u cos φ + v sin φ`, `φ = from + s sweep`: an affine image of a
//!   circular arc, so it maps, moves and splits by its angle as an arc does.
//! - **A held conic** (a hyperbola's arc, or an ellipse's arc whose axes were not certified)
//!   is its rational quadratic Bézier, split by de Casteljau on its homogeneous points (the
//!   pin's `Seg2::Conic`, any weight): no centre is worked out, so nothing cancels as the
//!   weight nears 1 (PF1627).
//! - **A Bézier** (a cubic, or degree 4 to 9) is its Bernstein form, split by de Casteljau.
//!
//! None's length is proportional to its parameter: the length is summed by eight-point
//! Gauss-Legendre on [`PIECES`] equal pieces of the parameter (the pin's), and the parameter
//! at a share of the length found by Newton's method inside a bisection bracket, to
//! [`LENGTH_TOL`] of the length (the pin's `param_at`). Areas and first moments (Green's
//! terms) are exact: an ellipse arc's from its antiderivatives, a held conic's from its
//! control triangle's share ([`scx_planar::conic_share_lift`]), a Bézier's integrands are
//! polynomials of degree at most `3 n - 1`, which the eight-point rule on `[0, 1]` sums exactly
//! up to degree 5 and the sixteen-point rule above.

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{MAX_BEZIER_CTRL, Segment, conic_share_lift};

pub(super) use scx_num::consts::GAUSS_LEGENDRE_8 as GAUSS_8;

/// The pieces a free-form segment's length is summed over (the pin's).
const PIECES: usize = 16;
/// How close the parameter at a length is found, as a share of the segment's length (the
/// pin's).
const LENGTH_TOL: f64 = 1e-12;
/// The chords a nearest point is first looked for on (the pin's `CHORDS`).
const CHORDS: usize = 8;
/// Newton steps polishing a nearest point.
const POLISH: usize = 8;

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The sixteen-point Gauss-Legendre rule on `[-1, 1]`: exact for polynomials of degree 31,
/// so for a Bézier's Green's terms up to degree [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE) (degree `3 n - 1`).
const GAUSS_16: [(f64, f64); 16] = [
    (-0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
    (-0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (-0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (-0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (-0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (-0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (-0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (-0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
];

/// The control points of a polynomial Bézier of degree 3 to [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE), held
/// inline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Controls {
    count: usize,
    p: [Point2; MAX_BEZIER_CTRL],
}

impl Controls {
    /// The Bézier of `points`; `None` unless there are 4 to [`MAX_BEZIER_CTRL`].
    pub(super) fn new(points: &[Point2]) -> Option<Self> {
        if !(4..=MAX_BEZIER_CTRL).contains(&points.len()) {
            return None;
        }
        let mut p = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &q) in p.iter_mut().zip(points) {
            *slot = q;
        }
        Some(Self {
            count: points.len(),
            p,
        })
    }

    /// The control points, one more than the degree.
    pub(super) fn points(&self) -> &[Point2] {
        self.p.get(..self.count).unwrap_or(&[])
    }

    /// The degree.
    pub(super) const fn degree(&self) -> usize {
        self.count.saturating_sub(1)
    }

    fn map(&self, f: impl Fn(Point2) -> Point2) -> Self {
        let mut p = self.p;
        for q in p.iter_mut().take(self.count) {
            *q = f(*q);
        }
        Self {
            count: self.count,
            p,
        }
    }

    /// The control points' differences `p[i + 1] - p[i]`, `order` times over.
    fn differences(&self, order: usize) -> ([Vec2; MAX_BEZIER_CTRL], usize) {
        let mut d = [Vec2::ZERO; MAX_BEZIER_CTRL];
        for (slot, q) in d.iter_mut().zip(self.points()) {
            *slot = q.to_vec();
        }
        let mut n = self.count;
        for _ in 0..order {
            n = n.saturating_sub(1);
            for i in 0..n {
                if let (Some(&a), Some(&b)) = (d.get(i), d.get(i + 1))
                    && let Some(slot) = d.get_mut(i)
                {
                    // `(b - a)` of points, as `p[i + 1] - p[i]` reads them
                    *slot = b.to_point() - a.to_point();
                }
            }
        }
        (d, n)
    }
}

// perf: the general Bézier (any count, its controls copied per evaluation) costs a cubic more
// than the old four-point closed form: measured +2.0% on the cubic loft test, +0.35% on
// loft_runs, +66% (1.7M -> 2.8M instructions) on loft_handles::a_profile_is_read; swap seg2
/// `Σ b[i] B_i(s)`, `B_i` the Bernstein polynomials of degree `b.len() - 1`, each weight
/// `C(n, i) (1 - s)^(n - i) s^i` formed left to right (for a cubic, the terms
/// `r r r, 3 r r s, 3 r s s, s s s` of `r = 1 - s`).
fn bernstein(b: &[Vec2], s: f64) -> Vec2 {
    let n = b.len().saturating_sub(1);
    let r = 1.0 - s;
    let mut c = 1.0;
    let mut sum = Vec2::ZERO;
    for (i, &q) in b.iter().enumerate() {
        let mut w = c;
        for _ in i..n {
            w *= r;
        }
        for _ in 0..i {
            w *= s;
        }
        sum += q * w;
        c = c * (n - i) as f64 / (i + 1) as f64;
    }
    sum
}

/// A free-form segment over `s` in `[0, 1]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Free {
    /// `c + u cos φ + v sin φ`, `φ` from `from` through `sweep` (signed).
    Ellipse {
        c: Point2,
        u: Vec2,
        v: Vec2,
        from: f64,
        sweep: f64,
    },
    /// The rational quadratic Bézier from `a` through the control point `apex` to `b`, of
    /// middle weight `w` (above 0, end weights 1): a held conic, [`Segment::Conic`] (the pin's
    /// `Seg2::Conic`). A part's weight may round to 1 (a parabola's, to rounding), which the
    /// form evaluates as it does any other.
    Rational {
        a: Point2,
        apex: Point2,
        b: Point2,
        w: f64,
    },
    /// The polynomial Bézier of its controls, of degree 3 to [`MAX_BEZIER_DEGREE`](scx_planar::MAX_BEZIER_DEGREE).
    Bezier(Controls),
}

impl Free {
    /// An ellipse arc, a held conic (any weight), a cubic or a Bézier as a free-form segment;
    /// `None` for any other kind.
    pub(super) fn of(seg: &Segment) -> Option<Self> {
        match *seg {
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (from, sweep) = seg.ellipse_angles()?;
                Some(Self::Ellipse {
                    c: centre,
                    u: major,
                    v: Vec2::new(-major.y, major.x) * ratio,
                    from,
                    sweep,
                })
            }
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => Some(Self::Rational {
                a: start,
                apex,
                b: end,
                w: weight,
            }),
            Segment::Cubic { start, c1, c2, end } => {
                Controls::new(&[start, c1, c2, end]).map(Self::Bezier)
            }
            Segment::Bezier(ref b) => Controls::new(b.controls()).map(Self::Bezier),
            _ => None,
        }
    }

    /// The cubic Bézier of `p`.
    #[cfg(test)]
    pub(super) fn cubic(p: [Point2; 4]) -> Self {
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, q) in all.iter_mut().zip(p) {
            *slot = q;
        }
        Self::Bezier(Controls { count: 4, p: all })
    }

    /// The degree of the segment's exact rational form: 2 for a conic arc, a Bézier's own.
    pub(super) const fn degree(&self) -> usize {
        match *self {
            Self::Ellipse { .. } | Self::Rational { .. } => 2,
            Self::Bezier(k) => k.degree(),
        }
    }

    /// The segment as a [`Segment`] from `a` to `b` (its given ends); `None` only where
    /// [`Segment::rational`] or [`Segment::bezier`] refuses or the parabola's points are not
    /// finite (a point not finite). A held conic stays one ([`Segment::rational`]), its parent's form; one whose
    /// part's weight came out 1 is the parabola's cubic ([`Segment::parabola`]), a
    /// form chosen by the weight computed, as scx-planar's own parts are.
    pub(super) fn segment(&self, a: Point2, b: Point2) -> Option<Segment> {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from: _,
                sweep,
            } => {
                // `v` is `u` turned a quarter turn either way; turned clockwise, the same
                // ellipse runs the other way round in `φ`.
                let ratio = v.length() / u.length();
                let ccw = cross(u, v) > 0.0;
                let sense = if (sweep > 0.0) == ccw {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Some(Segment::ellipse(c, u, ratio, [a, b], sense))
            }
            Self::Rational { apex, w, .. } => {
                if w == 1.0 {
                    let finite = [a, apex, b].iter().all(|p| p.is_finite());
                    finite.then(|| Segment::parabola(a, apex, b))
                } else {
                    Segment::rational(a, apex, b, w)
                }
            }
            Self::Bezier(k) => match *k.points() {
                [_, p1, p2, _] => Some(Segment::cubic(a, p1, p2, b)),
                ref all => {
                    let mut ends = Controls::new(all)?;
                    let last = ends.count.saturating_sub(1);
                    if let (Some(s), true) = (ends.p.first_mut(), last > 0) {
                        *s = a;
                    }
                    if let Some(e) = ends.p.get_mut(last) {
                        *e = b;
                    }
                    Segment::bezier(ends.points())
                }
            },
        }
    }

    /// The segment under the affine map taking a point by `point` and a vector by `vector`.
    pub(super) fn mapped(
        &self,
        point: impl Fn(Point2) -> Point2,
        vector: impl Fn(Vec2) -> Vec2,
    ) -> Self {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Ellipse {
                c: point(c),
                u: vector(u),
                v: vector(v),
                from,
                sweep,
            },
            Self::Rational { a, apex, b, w } => Self::Rational {
                a: point(a),
                apex: point(apex),
                b: point(b),
                w,
            },
            Self::Bezier(k) => Self::Bezier(k.map(point)),
        }
    }

    /// The point at the angle `φ` of the ellipse `c + u cos φ + v sin φ`.
    pub(super) fn ellipse_at(c: Point2, u: Vec2, v: Vec2, phi: f64) -> Point2 {
        let (s, co) = fmath::sin_cos(phi);
        c + u * co + v * s
    }

    /// A held conic's point and its first and second derivatives at `s`, by the quotient
    /// rule on its homogeneous form `H(s) = Σ B_i(s) (w_i p_i, w_i)`, weights `1, w, 1`;
    /// zeros for any other kind.
    fn rational(&self, s: f64) -> (Point2, Vec2, Vec2) {
        let Self::Rational { a, apex, b, w } = *self else {
            return (Point2::new(0.0, 0.0), Vec2::ZERO, Vec2::ZERO);
        };
        let r = 1.0 - s;
        let (b0, b1, b2) = (r * r, 2.0 * w * r * s, s * s);
        let den = b0 + b1 + b2;
        let num = a.to_vec() * b0 + apex.to_vec() * b1 + b.to_vec() * b2;
        let q = num / den;
        // H' = 2 (r (H1 - H0) + s (H2 - H1)), H'' = 2 (H2 - 2 H1 + H0)
        let (h1, h0, h2) = (apex.to_vec() * w, a.to_vec(), b.to_vec());
        let num1 = ((h1 - h0) * r + (h2 - h1) * s) * 2.0;
        let den1 = 2.0 * (r * (w - 1.0) + s * (1.0 - w));
        let num2 = (h2 - h1 * 2.0 + h0) * 2.0;
        let den2 = 2.0 * (2.0 - 2.0 * w);
        let d1 = (num1 - q * den1) / den;
        let d2 = (num2 - d1 * (2.0 * den1) - q * den2) / den;
        (q.to_point(), d1, d2)
    }

    /// The point at `s`.
    pub(super) fn point(&self, s: f64) -> Point2 {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::ellipse_at(c, u, v, from + sweep * s),
            Self::Rational { .. } => self.rational(s).0,
            Self::Bezier(k) => {
                let (d, n) = k.differences(0);
                bernstein(d.get(..n).unwrap_or(&[]), s).to_point()
            }
        }
    }

    /// The derivative by `s`.
    pub(super) fn derivative(&self, s: f64) -> Vec2 {
        match *self {
            Self::Ellipse {
                u, v, from, sweep, ..
            } => {
                let (sn, co) = fmath::sin_cos(from + sweep * s);
                (v * co - u * sn) * sweep
            }
            Self::Rational { .. } => self.rational(s).1,
            Self::Bezier(k) => {
                let (d, n) = k.differences(1);
                bernstein(d.get(..n).unwrap_or(&[]), s) * k.degree() as f64
            }
        }
    }

    /// The second derivative by `s`.
    fn second(&self, s: f64) -> Vec2 {
        match *self {
            Self::Ellipse {
                u, v, from, sweep, ..
            } => {
                let (sn, co) = fmath::sin_cos(from + sweep * s);
                -(u * co + v * sn) * (sweep * sweep)
            }
            Self::Rational { .. } => self.rational(s).2,
            Self::Bezier(k) => {
                let (d, n) = k.differences(2);
                let m = k.degree();
                bernstein(d.get(..n).unwrap_or(&[]), s) * (m * m.saturating_sub(1)) as f64
            }
        }
    }

    /// The unit tangent at `s`. Where the derivative is zero (a Bézier's control point
    /// repeated at an end), the limit of the tangent: toward the first control point apart
    /// from the start in the first half, from the last apart from the end in the second; else
    /// along the chord (the pin's `tangent`).
    pub(super) fn tangent(&self, s: f64) -> Vec2 {
        if let Some(t) = self.derivative(s).normalized() {
            return *t;
        }
        let chord = || (self.point(1.0) - self.point(0.0)).normalized();
        let held;
        let controls = match *self {
            Self::Bezier(ref k) => Some(k.points()),
            Self::Rational { a, apex, b, .. } => {
                held = [a, apex, b];
                Some(&held[..])
            }
            Self::Ellipse { .. } => None,
        };
        let found = match controls {
            Some(p) => match (p.first(), p.last()) {
                (Some(&p0), Some(_)) if s < 0.5 => {
                    p.iter().skip(1).find_map(|&q| (q - p0).normalized())
                }
                (Some(_), Some(&pn)) => p.iter().rev().skip(1).find_map(|&q| (pn - q).normalized()),
                _ => None,
            },
            None => chord(),
        };
        found.map_or(Vec2::new(1.0, 0.0), |t| *t)
    }

    /// The length from `s = 0` to `s`.
    pub(super) fn length_to(&self, s: f64) -> f64 {
        let mut sum = 0.0;
        let step = s / PIECES as f64;
        for k in 0..PIECES {
            let mid = step * (k as f64 + 0.5);
            for (x, w) in GAUSS_8 {
                sum += w * self.derivative(mid + 0.5 * step * x).length();
            }
        }
        sum * 0.5 * step
    }

    /// The whole length.
    pub(super) fn length(&self) -> f64 {
        self.length_to(1.0)
    }

    /// The parameter at the share `t` of the length `l` (the segment's), to [`LENGTH_TOL`].
    pub(super) fn param_at(&self, t: f64, l: f64) -> f64 {
        if !(t > 0.0 && t < 1.0 && l > 0.0) {
            return t.clamp(0.0, 1.0);
        }
        let d = t * l;
        let (mut lo, mut hi, mut s) = (0.0_f64, 1.0_f64, t);
        for _ in 0..100 {
            let f = self.length_to(s) - d;
            if !f.is_finite() {
                return t;
            }
            if f.abs() <= LENGTH_TOL * l {
                break;
            }
            if f > 0.0 {
                hi = s;
            } else {
                lo = s;
            }
            let next = s - f / self.derivative(s).length();
            s = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        s
    }

    /// The segment cut at `s`: the part before and the part after, meeting at one point (a
    /// Bézier by de Casteljau; a held conic by de Casteljau on its homogeneous points, each
    /// part's end weights brought back to 1, the pin's `split_span` and `conic`).
    pub(super) fn split(&self, s: f64) -> (Self, Self) {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => (
                Self::Ellipse {
                    c,
                    u,
                    v,
                    from,
                    sweep: sweep * s,
                },
                Self::Ellipse {
                    c,
                    u,
                    v,
                    from: from + sweep * s,
                    sweep: sweep * (1.0 - s),
                },
            ),
            Self::Rational { a, apex, b, w } => {
                // homogeneous `(x w, y w, w)`; the end weights are 1
                let h = [
                    [a.x, a.y, 1.0],
                    [apex.x * w, apex.y * w, w],
                    [b.x, b.y, 1.0],
                ];
                let mix = |p: [f64; 3], q: [f64; 3]| {
                    [
                        p[0] + (q[0] - p[0]) * s,
                        p[1] + (q[1] - p[1]) * s,
                        p[2] + (q[2] - p[2]) * s,
                    ]
                };
                let (d, e) = (mix(h[0], h[1]), mix(h[1], h[2]));
                let f = mix(d, e);
                // weights stay positive (convex mixes of positive ones): every part is finite
                let part = |p: [f64; 3], q: [f64; 3], r: [f64; 3]| Self::Rational {
                    a: Point2::new(p[0] / p[2], p[1] / p[2]),
                    apex: Point2::new(q[0] / q[2], q[1] / q[2]),
                    b: Point2::new(r[0] / r[2], r[1] / r[2]),
                    w: q[2] / (p[2] * r[2]).sqrt(),
                };
                (part(h[0], d, f), part(f, e, h[2]))
            }
            Self::Bezier(k) => {
                let lerp = |a: Point2, b: Point2| a + (b - a) * s;
                let n = k.count;
                let (mut row, mut left, mut right) = (k.p, k.p, k.p);
                for level in 1..n {
                    for i in 0..n - level {
                        if let (Some(&a), Some(&b)) = (row.get(i), row.get(i + 1))
                            && let Some(slot) = row.get_mut(i)
                        {
                            *slot = lerp(a, b);
                        }
                    }
                    if let (Some(l), Some(&first)) = (left.get_mut(level), row.first()) {
                        *l = first;
                    }
                    let last = n - 1 - level;
                    if let (Some(r), Some(&q)) = (right.get_mut(last), row.get(last)) {
                        *r = q;
                    }
                }
                (
                    Self::Bezier(Controls { count: n, p: left }),
                    Self::Bezier(Controls { count: n, p: right }),
                )
            }
        }
    }

    /// A bound on how far the segment reaches from the origin of its coordinates.
    pub(super) fn reach(&self) -> f64 {
        match *self {
            Self::Ellipse { c, u, v, .. } => c.to_vec().length() + u.length() + v.length(),
            // inside its control triangle (positive weight)
            Self::Rational { a, apex, b, .. } => [a, apex, b]
                .iter()
                .map(|q| q.to_vec().length())
                .fold(0.0, f64::max),
            Self::Bezier(k) => k
                .points()
                .iter()
                .map(|q| q.to_vec().length())
                .fold(0.0, f64::max),
        }
    }

    /// The segment run the other way.
    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => Self::Ellipse {
                c,
                u,
                v,
                from: from + sweep,
                sweep: -sweep,
            },
            Self::Rational { a, apex, b, w } => Self::Rational {
                a: b,
                apex,
                b: a,
                w,
            },
            Self::Bezier(k) => {
                let mut p = k.p;
                if let Some(head) = p.get_mut(..k.count) {
                    head.reverse();
                }
                Self::Bezier(Controls { count: k.count, p })
            }
        }
    }

    /// Green's terms, as [`Piece`](super::section::Piece)'s: `∮ x dy - y dx` (twice the signed
    /// area swept from the origin), `∮ x² dy` and `-∮ y² dx` (twice the first moments).
    /// An ellipse arc's are in closed form, and a held conic's: the triangle from the origin
    /// over its chord plus the region between chord and arc, `f` of its control triangle with
    /// its centroid `λ` up the median to the apex ([`conic_share_lift`]), less the rays'
    /// terms (the pin summed sixteen Gauss pieces). A Bézier's integrands are polynomials of degree at
    /// most `3 n - 1` (`n` its degree), which [`GAUSS_8`] sums exactly up to degree 5 and
    /// [`GAUSS_16`] above.
    pub(super) fn green(&self) -> (f64, f64, f64) {
        match *self {
            Self::Ellipse {
                c,
                u,
                v,
                from,
                sweep,
            } => {
                let (t0, t1) = (from, from + sweep);
                let (s0, c0) = fmath::sin_cos(t0);
                let (s1, c1) = fmath::sin_cos(t1);
                let (dc, ds) = (c1 - c0, s1 - s0);
                let (dx, dy) = (u.x * dc + v.x * ds, u.y * dc + v.y * ds);
                let area = c.x * dy - c.y * dx + cross(u, v) * sweep;
                // The antiderivatives' differences of the products of cos and sin.
                let p = Powers {
                    cc: 0.5 * sweep + 0.5 * (s1 * c1 - s0 * c0),
                    ss: 0.5 * sweep - 0.5 * (s1 * c1 - s0 * c0),
                    cs: 0.5 * (s1 * s1 - s0 * s0),
                    ccc: ds - (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    sss: -dc + (c1 * c1 * c1 - c0 * c0 * c0) / 3.0,
                    ccs: -(c1 * c1 * c1 - c0 * c0 * c0) / 3.0,
                    css: (s1 * s1 * s1 - s0 * s0 * s0) / 3.0,
                    dc,
                    ds,
                };
                let mx = p.square_times_slope([c.x, u.x, v.x], [u.y, v.y]);
                let my = -p.square_times_slope([c.y, u.y, v.y], [u.x, v.x]);
                (area, mx, my)
            }
            Self::Rational { a, apex, b, w } => {
                let (share, lambda) = conic_share_lift(w);
                // the sector from the origin: its triangle and the region off the chord
                let t_area = 0.5 * cross(a.to_vec(), b.to_vec());
                let t_moment = (a.to_vec() + b.to_vec()) * (t_area / 3.0);
                let s_area = 0.5 * cross(apex - a, b - a) * share;
                let mid = a + (b - a) * 0.5;
                let g = mid.to_vec() + (apex - mid) * lambda;
                let m = t_moment + g * s_area;
                // twice the sector's, less the rays' `∫ x² dy` and `-∫ y² dx` from the origin
                // to `a` and from `b` back
                (
                    2.0 * (t_area + s_area),
                    2.0 * m.x - (a.x * a.x * a.y - b.x * b.x * b.y) / 3.0,
                    2.0 * m.y - (b.y * b.y * b.x - a.y * a.y * a.x) / 3.0,
                )
            }
            Self::Bezier(k) => {
                let rule: &[(f64, f64)] = if 3 * k.degree() <= 16 {
                    &GAUSS_8
                } else {
                    &GAUSS_16
                };
                let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
                for &(x, w) in rule {
                    let s = 0.5 + 0.5 * x;
                    let (q, d) = (self.point(s), self.derivative(s));
                    area += w * (q.x * d.y - q.y * d.x);
                    mx += w * q.x * q.x * d.y;
                    my -= w * q.y * q.y * d.x;
                }
                (0.5 * area, 0.5 * mx, 0.5 * my)
            }
        }
    }

    /// The point nearest `q` and the unit tangent there.
    pub(super) fn closest(&self, q: Point2) -> (Point2, Vec2) {
        let s = self.nearest(q);
        (self.point(s), self.tangent(s))
    }

    /// The parameter of the point nearest `q`: the nearest point of the chords through the
    /// points at `k / CHORDS` (the pin's), polished by Newton's method on the distance's
    /// derivative and kept when it is nearer. A held conic's exactly instead
    /// ([`Free::rational_nearest`]): its parameter's speed can vary by `w²` along it, so equal
    /// steps of it leave chords far from the arc where Newton's method does not reach.
    pub(super) fn nearest(&self, q: Point2) -> f64 {
        if let Self::Rational { a, apex, b, w } = *self {
            return Self::rational_nearest([a, apex, b], w, q);
        }
        let mut best = (f64::INFINITY, 0.0);
        let mut a = self.point(0.0);
        for k in 0..CHORDS {
            let (t0, t1) = (k as f64 / CHORDS as f64, (k + 1) as f64 / CHORDS as f64);
            let b = self.point(t1);
            let d = b - a;
            let f = ((q - a).dot(d) / d.length_squared()).clamp(0.0, 1.0);
            let f = if f.is_finite() { f } else { 0.0 };
            let gap = (q - (a + d * f)).length();
            if gap < best.0 {
                best = (gap, t0 + (t1 - t0) * f);
            }
            a = b;
        }
        let mut s = best.1;
        let mut gap = (q - self.point(s)).length();
        for _ in 0..POLISH {
            let (p, d) = (self.point(s), self.derivative(s));
            let dd = self.second(s);
            let g = (p - q).dot(d);
            let gp = d.dot(d) + (p - q).dot(dd);
            if gp.is_nan() || gp <= 0.0 {
                break;
            }
            let next = (s - g / gp).clamp(0.0, 1.0);
            let next_gap = (q - self.point(next)).length();
            if next_gap.is_nan() || next_gap >= gap {
                break;
            }
            (s, gap) = (next, next_gap);
        }
        s
    }
}

impl Free {
    /// The parameter of the point of the rational quadratic `p` (middle weight `w`, end
    /// weights 1) nearest `q`: of the ends and the roots in `[0, 1]` of `(P - q) . P'`, whose
    /// numerator `(N - q W) . (W² P')` is a quartic, the one nearest (the first of equals).
    /// `W² P'` is the quadratic of Bernstein coefficients `2 w0 w1 (p1 - p0)`,
    /// `w0 w2 (p2 - p0)`, `2 w1 w2 (p2 - p1)`; `N - q W` that of `w_i (p_i - q)`; their product's
    /// coefficients are `Σ C(2, i) C(2, j) / C(4, i + j)` of theirs (Farin §5.2). Roots by
    /// [`bernstein_roots`] (where its limits leave a piece undecided, the piece's ends stand
    /// as candidates, each a point of the arc).
    fn rational_nearest(p: [Point2; 3], w: f64, q: Point2) -> f64 {
        const C2: [f64; 3] = [1.0, 2.0, 1.0];
        const C4: [f64; 5] = [1.0, 4.0, 6.0, 4.0, 1.0];
        let [p0, p1, p2] = p;
        let wt = [1.0, w, 1.0];
        let a = [(p0 - q) * wt[0], (p1 - q) * wt[1], (p2 - q) * wt[2]];
        let d = [(p1 - p0) * (2.0 * w), p2 - p0, (p2 - p1) * (2.0 * w)];
        let mut c = [0.0; 5];
        for (i, ai) in a.iter().enumerate() {
            for (j, dj) in d.iter().enumerate() {
                if let (Some(slot), Some(ci), Some(cj), Some(ck)) =
                    (c.get_mut(i + j), C2.get(i), C2.get(j), C4.get(i + j))
                {
                    *slot += ci * cj / ck * ai.dot(*dj);
                }
            }
        }
        let roots = bernstein_roots(&c, 0.0, 1.0, RootLimits::DEFAULT);
        let f = Self::Rational {
            a: p0,
            apex: p1,
            b: p2,
            w,
        };
        let mut best = (f64::INFINITY, 0.0);
        for s in [0.0, 1.0].into_iter().chain(roots.places) {
            let gap = (f.point(s) - q).length_squared();
            if gap < best.0 {
                best = (gap, s);
            }
        }
        best.1
    }
}

/// The differences of the antiderivatives of the products of `C = cos φ` and `S = sin φ` over
/// an ellipse arc, and of `C` and `S` themselves.
struct Powers {
    cc: f64,
    ss: f64,
    cs: f64,
    ccc: f64,
    sss: f64,
    ccs: f64,
    css: f64,
    dc: f64,
    ds: f64,
}

impl Powers {
    /// `∫ x² y' dφ` for `x = cx + ux C + vx S` and `y' = vy C - uy S`.
    fn square_times_slope(&self, [cx, ux, vx]: [f64; 3], [uy, vy]: [f64; 2]) -> f64 {
        // x² y' = cx² y' + 2 cx X y' + X² y', X = ux C + vx S.
        let y = uy * self.dc + vy * self.ds;
        let xy = ux * vy * self.cc + (vx * vy - ux * uy) * self.cs - vx * uy * self.ss;
        let xxy = ux * ux * vy * self.ccc
            + (2.0 * ux * vx * vy - ux * ux * uy) * self.ccs
            + (vx * vx * vy - 2.0 * ux * vx * uy) * self.css
            - vx * vx * uy * self.sss;
        cx * cx * y + 2.0 * cx * xy + xxy
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI};

    use scx_num::fmath;
    use scx_num::vector2d::{Point2, Vec2};

    use scx_planar::Segment;

    use super::Free;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The parabola `y = 1 - x² / 4` from `(2, 0)` to `(-2, 0)`: the quadratic Bézier
    /// `(2, 0), (0, 2), (-2, 0)` raised to a cubic.
    fn parabola() -> Free {
        Free::cubic([
            p(2.0, 0.0),
            p(2.0 / 3.0, 4.0 / 3.0),
            p(-2.0 / 3.0, 4.0 / 3.0),
            p(-2.0, 0.0),
        ])
    }

    /// A line's Green's terms, as [`Free::green`]'s.
    fn line_green(a: Point2, b: Point2) -> (f64, f64, f64) {
        (
            a.x * b.y - a.y * b.x,
            (b.y - a.y) / 3.0 * (a.x * a.x + a.x * b.x + b.x * b.x),
            -(b.x - a.x) / 3.0 * (a.y * a.y + a.y * b.y + b.y * b.y),
        )
    }

    /// The parabola's length is `2 (√2 + asinh 1)`, `asinh 1 = ln(1 + √2)`; with the chord back along the x axis it
    /// bounds `8 / 3` (two thirds of its box), its centroid at `(0, 2 / 5)`.
    #[test]
    fn a_parabola_has_its_closed_form_length_area_and_centroid() {
        let f = parabola();
        let root2 = 2.0_f64.sqrt();
        let len = 2.0 * (root2 + fmath::ln(1.0 + root2));
        assert!((f.length() - len).abs() < 1e-13, "{}", f.length() - len);
        let (a2, mx2, my2) = f.green();
        assert!((a2 / 2.0 - 8.0 / 3.0).abs() < 1e-14, "{a2}");
        assert!(
            (mx2 / a2).abs() < 1e-14 && (my2 / a2 - 0.4).abs() < 1e-14,
            "{mx2} {my2}"
        );
    }

    /// A quarter of the ellipse of half axes 3 and 2, about `(1, -2)` and turned by 0.4, with
    /// the two radii back to its centre: area `3π / 2`, its centroid `4 a / 3π` along each
    /// axis from the centre.
    #[test]
    fn a_quarter_ellipse_has_its_closed_form_area_and_centroid() {
        let (s, c) = fmath::sin_cos(0.4);
        let (ex, ey) = (Vec2::new(c, s), Vec2::new(-s, c));
        let centre = p(1.0, -2.0);
        let f = Free::Ellipse {
            c: centre,
            u: ex * 3.0,
            v: ey * 2.0,
            from: 0.0,
            sweep: FRAC_PI_2,
        };
        let (a, b) = (f.point(0.0), f.point(1.0));
        let (g0, g1, g2) = f.green();
        let (l0, l1, l2) = line_green(b, centre);
        let (k0, k1, k2) = line_green(centre, a);
        let area = (g0 + l0 + k0) / 2.0;
        assert!((area - 1.5 * PI).abs() < 1e-13, "{area}");
        let m = Vec2::new((g1 + l1 + k1) / 2.0, (g2 + l2 + k2) / 2.0) / area;
        let want = centre + ex * (4.0 * 3.0 / (3.0 * PI)) + ey * (4.0 * 2.0 / (3.0 * PI));
        assert!((p(m.x, m.y) - want).length() < 1e-13, "{m:?}");
        // A quarter of a circle is a quarter of its circumference long.
        let circle = Free::Ellipse {
            c: centre,
            u: ex * 3.0,
            v: ey * 3.0,
            from: 0.3,
            sweep: -FRAC_PI_2,
        };
        assert!((circle.length() - 1.5 * PI).abs() < 1e-13);
        assert!((circle.param_at(0.3, circle.length()) - 0.3).abs() < 1e-12);
    }

    /// The share of the length is found, a cut's halves add up to the whole and meet at the
    /// cut, and the point nearest a point on the curve is that point.
    #[test]
    fn a_free_segment_is_cut_and_found_by_its_length() {
        let f = parabola();
        let l = f.length();
        for t in [0.1, 0.25, 0.5, 0.9] {
            let s = f.param_at(t, l);
            assert!((f.length_to(s) - t * l).abs() < 1e-11 * l, "{t}");
            let (a, b) = f.split(s);
            assert!((a.length() + b.length() - l).abs() < 1e-12, "{t}");
            assert_eq!(a.point(1.0), b.point(0.0));
            assert!((a.point(1.0) - f.point(s)).length() < 1e-14);
            assert!((f.nearest(f.point(s)) - s).abs() < 1e-9, "{t}");
            // Off the curve along its normal, the foot is the same point.
            let n = f.tangent(s);
            let off = f.point(s) + Vec2::new(-n.y, n.x) * 0.1;
            assert!((f.nearest(off) - s).abs() < 1e-9, "{t}");
        }
        let r = f.reversed();
        assert!((r.length() - l).abs() < 1e-14);
        assert_eq!(r.point(0.0), f.point(1.0));
    }

    /// Green's terms by a fine composite Gauss sum, independent of the closed forms.
    fn summed(f: &Free) -> (f64, f64, f64) {
        let (mut a, mut mx, mut my) = (0.0, 0.0, 0.0);
        let pieces = 400.0;
        for k in 0..400_u32 {
            let (lo, hi) = (f64::from(k) / pieces, f64::from(k + 1) / pieces);
            for (x, w) in super::GAUSS_16 {
                let s = 0.5 * (lo + hi) + 0.5 * (hi - lo) * x;
                let (q, d) = (f.point(s), f.derivative(s));
                let w = w * 0.5 * (hi - lo);
                a += w * (q.x * d.y - q.y * d.x);
                mx += w * q.x * q.x * d.y;
                my -= w * q.y * q.y * d.x;
            }
        }
        (a, mx, my)
    }

    fn close(a: (f64, f64, f64), b: (f64, f64, f64), tol: f64) -> bool {
        (a.0 - b.0).abs() < tol && (a.1 - b.1).abs() < tol && (a.2 - b.2).abs() < tol
    }

    /// The held conics of the rational quadratic `(1, 0), (3, 2), (6, 1)`, a hyperbola's at
    /// weight 1.7 and near a parabola either side (`1 ± 1e-7`, where a centre would be
    /// about 1e7 chords away), and an ellipse's at 0.4: each runs from end to end through
    /// its rational form's points, comes back as the same apex and weight, and its Green's
    /// terms in closed form match a fine sum; its parts and its reverse keep the terms
    /// (PF1627).
    #[test]
    fn a_held_conic_is_its_rational_form() {
        for w in [1.7, 1.0 + 1e-7, 1.0 - 1e-7, 0.4] {
            held_conic_is_its_rational_form(w);
        }
    }

    fn held_conic_is_its_rational_form(w: f64) {
        let (a, apex, b) = (p(1.0, 0.0), p(3.0, 2.0), p(6.0, 1.0));
        let seg = Segment::rational(a, apex, b, w).unwrap();
        let f = Free::of(&seg).unwrap();
        assert!((f.point(0.0) - a).length() < 1e-14 && (f.point(1.0) - b).length() < 1e-13);
        // Every point of the rational form is on the arc.
        for i in 0..=10 {
            let t = f64::from(i) / 10.0;
            let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
            let q = p(
                (b0 * a.x + b1 * apex.x + b2 * b.x) / (b0 + b1 + b2),
                (b0 * a.y + b1 * apex.y + b2 * b.y) / (b0 + b1 + b2),
            );
            let s = f.nearest(q);
            assert!((f.point(s) - q).length() < 1e-12, "{i}");
        }
        let Some(Segment::Conic {
            apex: back, weight, ..
        }) = f.segment(a, b)
        else {
            panic!("not a held conic");
        };
        assert!(back == apex && weight == w, "{w}");
        assert!(
            close(f.green(), summed(&f), 1e-11),
            "{w}: {:?} {:?}",
            f.green(),
            summed(&f)
        );
        // The derivatives are the points' differences.
        let h = 1e-6;
        let d = (f.point(0.6 + h) - f.point(0.6 - h)) / (2.0 * h);
        assert!((d - f.derivative(0.6)).length() < 1e-7, "{w}");
        let dd = (f.derivative(0.6 + h) - f.derivative(0.6 - h)) / (2.0 * h);
        assert!((dd - f.second(0.6)).length() < 1e-5, "{w}");
        // Its parts and its reverse keep the terms.
        let (l, r) = f.split(0.3);
        let (gl, gr) = (l.green(), r.green());
        let g = f.green();
        assert!(
            close((gl.0 + gr.0, gl.1 + gr.1, gl.2 + gr.2), g, 1e-12),
            "{w}"
        );
        assert!((l.point(1.0) - f.point(0.3)).length() < 1e-14 && l.point(1.0) == r.point(0.0));
        assert!(
            (l.point(0.5) - f.point(f.nearest(l.point(0.5)))).length() < 1e-12,
            "{w}"
        );
        let back = f.reversed().green();
        assert!(close((-back.0, -back.1, -back.2), g, 1e-12), "{w}");
        assert!(
            (f.reversed().point(0.25) - f.point(0.75)).length() < 1e-14,
            "{w}"
        );
    }

    /// A straight part whose weight came out 1 keeps its parameter, by which it is paired: with
    /// its control at its end it is three quarters along halfway.
    #[test]
    fn a_straight_part_of_weight_1_keeps_its_parameter() {
        let (a, b) = (p(0.0, 0.0), p(4.0, 2.0));
        let part = Free::Rational {
            a,
            apex: b,
            b,
            w: 1.0,
        };
        let s = part.segment(a, b).unwrap();
        for k in 0..=8 {
            let t = f64::from(k) / 8.0;
            assert!((s.point_at(t) - part.point(t)).length() < 1e-14, "{t}");
        }
        assert!((s.point_at(0.5) - p(3.0, 1.5)).length() < 1e-14);
    }

    /// The pin's `a_cut_carried_to_a_conic_lands_at_its_share_of_the_length` and
    /// `two_cuts_of_one_conic_land_at_their_parameters`, in scx's terms (cuts are shares of
    /// the length, each later one taken on the earlier one's rest): cuts of held conics (the
    /// pin's two, and one 1e-7 below weight 1) at 0.5 and 0.75 of the length land at those
    /// shares, on the conic.
    #[test]
    fn cuts_of_a_held_conic_land_at_their_shares_of_the_length() {
        use super::super::pair::Mark;
        use super::super::section::{Cut, Piece, cut};
        let soft = |at: f64| Cut {
            at,
            mark: Mark::Soft,
        };
        for (apex, b, w) in [
            (p(8.0, -10.0), p(40.0, 0.0), 2.0),
            (p(1.0, 2.0), p(2.0, 0.0), 7.0),
            (p(1.0, 2.0), p(2.0, 0.0), 1.0 - 1e-7),
        ] {
            let a = p(0.0, 0.0);
            let f = Free::Rational { a, apex, b, w };
            let whole = f.length();
            let parts = cut(&[Piece::free(f, a, b)], &[vec![soft(0.5), soft(0.75)]]).unwrap();
            assert_eq!(parts.len(), 3);
            for (part, share) in parts.iter().skip(1).zip([0.5, 0.75]) {
                let q = part.start();
                let s = f.nearest(q);
                assert!((f.point(s) - q).length() < 1e-12 * whole, "{w}");
                assert!((f.length_to(s) / whole - share).abs() < 1e-9, "{w} {share}");
            }
            assert_eq!(parts.last().map(Piece::end), Some(b));
        }
    }

    /// A held conic's nearest point is the nearest of all its points: against the nearest of
    /// 20001 points evenly spread in its parameter, for weights 7, 0.05 and 1 + 1e-7 and points
    /// on a grid about it (on, inside and outside the arc), it is never farther.
    #[test]
    fn a_held_conic_s_nearest_point_is_its_nearest() {
        for w in [7.0, 0.05, 1.0 + 1e-7] {
            let f = Free::Rational {
                a: p(0.0, 0.0),
                apex: p(1.0, 2.0),
                b: p(2.0, 0.0),
                w,
            };
            for i in -2..=6 {
                for j in -2..=6 {
                    let q = p(f64::from(i) * 0.5, f64::from(j) * 0.5);
                    let found = (f.point(f.nearest(q)) - q).length();
                    let brute = (0..=20000)
                        .map(|k| (f.point(f64::from(k) / 20000.0) - q).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(found <= brute + 1e-12, "{w} {q:?}: {found} {brute}");
                }
            }
        }
    }

    /// A held conic below weight 1 is the ellipse arc it rationally is: its length, area and
    /// moments match the same arc as an ellipse (`Free::Ellipse`): the quarter of the
    /// ellipse of half axes 3 and 2 (weight `cos(π/4)`, its apex where the ends' tangents
    /// meet).
    #[test]
    fn a_held_conic_below_one_is_its_ellipse() {
        let e = Free::Ellipse {
            c: p(1.0, -2.0),
            u: Vec2::new(3.0, 0.0),
            v: Vec2::new(0.0, 2.0),
            from: 0.0,
            sweep: FRAC_PI_2,
        };
        let held = Free::Rational {
            a: p(4.0, -2.0),
            apex: p(4.0, 0.0),
            b: p(1.0, 0.0),
            w: 0.5_f64.sqrt(),
        };
        assert!((held.length() - e.length()).abs() < 1e-13);
        assert!(
            close(held.green(), e.green(), 1e-13),
            "{:?} {:?}",
            held.green(),
            e.green()
        );
        for i in 0..=8 {
            let q = held.point(f64::from(i) / 8.0);
            let s = e.nearest(q);
            assert!((e.point(s) - q).length() < 1e-13, "{i}");
        }
    }

    /// Béziers of degree 5 and 9: the de Casteljau halves meet and sum to the whole, the
    /// derivatives are the differences', and the Green's terms are exact (16 points past
    /// degree 5) against a fine sum.
    #[test]
    fn high_degree_beziers_are_cut_and_summed_exactly() {
        for n in [5_usize, 9] {
            let pts: Vec<Point2> = (0..=n)
                .map(|i| {
                    let t = i as f64 / n as f64;
                    p(4.0 * t, fmath::sin(5.0 * t) + 0.3 * (i % 2) as f64)
                })
                .collect();
            let f = Free::Bezier(super::Controls::new(&pts).unwrap());
            assert_eq!(f.degree(), n);
            assert!(close(f.green(), summed(&f), 1e-12), "{n}");
            let (l, r) = f.split(0.4);
            assert_eq!(l.point(1.0), r.point(0.0));
            assert!((l.point(1.0) - f.point(0.4)).length() < 1e-14);
            assert!((l.point(0.5) - f.point(0.2)).length() < 1e-14);
            let h = 1e-6;
            let d = (f.point(0.6 + h) - f.point(0.6 - h)) / (2.0 * h);
            assert!((d - f.derivative(0.6)).length() < 1e-7, "{n}");
            let dd = (f.derivative(0.6 + h) - f.derivative(0.6 - h)) / (2.0 * h);
            assert!((dd - f.second(0.6)).length() < 1e-5, "{n}");
            assert!((f.reversed().point(0.25) - f.point(0.75)).length() < 1e-14);
            let Some(Segment::Bezier(b)) = f.segment(pts[0], pts[n]) else {
                panic!("not a Bezier");
            };
            assert_eq!(b.controls(), &pts[..]);
        }
    }

    /// A cubic is evaluated by the same operations as before the general Bézier (the
    /// closed Bernstein terms `r r r, 3 r r s, 3 r s s, s s s`), bit for bit, so cubic lofts
    /// do not move.
    #[test]
    fn a_cubic_is_evaluated_bit_for_bit_as_before() {
        let f = parabola();
        let Free::Bezier(k) = f else { panic!() };
        let [p0, p1, p2, p3] = *k.points() else {
            panic!()
        };
        for i in 0..=16 {
            let s = f64::from(i) / 16.0 + 1e-3 * f64::from(i % 3);
            let r = 1.0 - s;
            let (b0, b1, b2, b3) = (r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s);
            let q = p(
                b0 * p0.x + b1 * p1.x + b2 * p2.x + b3 * p3.x,
                b0 * p0.y + b1 * p1.y + b2 * p2.y + b3 * p3.y,
            );
            assert_eq!(f.point(s), q);
            let (d0, d1, d2) = (p1 - p0, p2 - p1, p3 - p2);
            let d = (d0 * (r * r) + d1 * (2.0 * r * s) + d2 * (s * s)) * 3.0;
            assert_eq!(f.derivative(s), d);
            let (a, b) = ((p2 - p1) - (p1 - p0), (p3 - p2) - (p2 - p1));
            assert_eq!(f.second(s), (a * (1.0 - s) + b * s) * 6.0);
        }
    }
}
