// Written for solidcorex. Apache-2.0.
//! A curve's part of a plane region's area vector: `∫ (C(t) - O) × C'(t) dt` over an
//! extent (the pin's `offset_executive::step_gaps::curved_area_vector`, ported for every
//! kind).
//!
//! A closed boundary's parts sum to twice its area vector (Green's theorem); a straight side
//! `p q` gives `(p - O) × (q - O)`, Newell's term. A cap whose corners alone are collinear
//! can still bound an area where a side is curved (an arc and its chord), so the cap's area
//! test sums the curved sides' parts (the pin's `cap_gap_polygon`).
//!
//! - **Line, circle, ellipse, parabola, hyperbola:** in closed form. Each kind is
//!   `C(t) = o + P(t)`, `P` in the frame's `x`, `y`, so
//!   `∫ (C - O) × C' dt = (o - O) × (C(t1) - C(t0)) + ∫ P × P' dt`, and `P × P'` is
//!   `a b (x × y)` for `P = a cos t x + b sin t y` (a circle, an ellipse) and
//!   `P = a cosh t x + b sinh t y` (a hyperbola: `cosh² - sinh² = 1`), `-a b t² (x × y)` for
//!   `P = a t² x + b t y` (a parabola), and zero for a line. Every term is evaluated in
//!   outward-rounded intervals ([`Ivl`]), so the rounding is enclosed, not counted. The pin
//!   took none of these kinds (its sections are B-splines; a rational one gave no part).
//! - **NURBS, non-rational:** the pin's sum over the Bezier pieces of the curve moved by
//!   `-O` and cut to the extent: a piece of degree `n` with control points `Q_i` gives
//!   `Σ_i Σ_k ½ C(n, i) C(n - 1, k) / C(2n - 1, i + k) · Q_i × (Q_(k+1) - Q_k)`, from
//!   `Q' = n Σ_k (Q_(k+1) - Q_k) b_k^(n-1)` and
//!   `∫ b_i^n b_k^(n-1) dt = C(n, i) C(n - 1, k) / (2n C(2n - 1, i + k))`. The move rounds
//!   each coordinate once (`γ_1` of the largest moved coordinate `M`) and the cut's `I` knot
//!   insertions carry `γ_(12 (I + 1))` of `2 M` (the pin's count, after its
//!   `nurbs::crv_deviation`): with `e` their sum each control point is within `2 e` of its
//!   exact place. The points enter the sum as intervals that wide, the sum in intervals.
//! - **NURBS, rational** (the pin gave no part): with `P = w (C - O)` the homogeneous points
//!   of a piece, `(C - O) × C' = P × P' / w²`. About `m`, the middle of the piece's weights,
//!   `w = m (1 + d)` with `|d| <= r < 1`, and
//!   `1 / w² = m^-2 (Σ_(k <= K) (-1)^k (k + 1) d^k + R)`,
//!   `|R| <= r^(K+1) ((K + 2) - (K + 1) r) / (1 - r)²`. Each `P × P' d^k` is a polynomial, whose
//!   integral is the mean of its Bernstein coefficients; `R` is bounded with those of
//!   `P × P'`. A piece is halved until `R` is below what is asked, a double's rounding by default (halving halves `r` or
//!   better), at most [`HALVINGS`] halvings a piece, level by level, and what is left of `R` is in the bound.

use std::sync::Arc;

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::{bezier_spans, binomial};

use crate::Curve;

/// The most terms past the first of a rational piece's series (module docs): fewer where the
/// binomials of the products' degree pass the table.
const TERMS: usize = 8;
/// The most halvings a rational piece is cut by (module docs), the widest parts first: weights a
/// ratio `q` apart take about `log2 q` of them toward their light end. It ends the refinement and
/// decides nothing: the rest of the series stays in the part's rounding.
const HALVINGS: usize = 1023;

/// A curve's part of a closed boundary's area vector ([`Curve::area_part`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AreaPart {
    /// `∫ (C(t) - O) × C'(t) dt` over the extent: its part of twice the area vector.
    pub twice_area: Vec3,
    /// A bound on how far `twice_area` stands from the exact integral, every rounding
    /// counted.
    pub rounding: f64,
    /// No less than the curve's length over the extent (the pin's perimeter term: a
    /// B-spline's control polygon, an analytic kind's certified length bracket's top).
    pub length: f64,
}

/// The vector of intervals' middles, and a bound on their distance from every point of the box.
/// A middle is rounded, so it can stand nearer one end than the other (`[1, 1.next_up()]` has the
/// middle 1): each coordinate counts the farther end from the middle that is returned.
fn settled(v: Vec3<Ivl>) -> (Vec3, f64) {
    let at = v.map(Ivl::mid);
    let far = |i: Ivl, m: f64| scx_num::interval::round_up((i.hi - m).max(m - i.lo));
    let r = Vec3::new(far(v.x, at.x), far(v.y, at.y), far(v.z, at.z)).length();
    (at, r * (1.0 + gamma(4)))
}

fn lift(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

impl Curve {
    /// The curve's part of a closed boundary's area vector about `about` over `over`: the
    /// integral `∫ (C(t) - O) × C'(t) dt` (module docs). `None` for an extent past a NURBS
    /// curve's domain or one the cut refuses, a degree past the binomial table, and numbers not
    /// finite: the part is then not bounded.
    #[must_use]
    pub fn area_part(&self, about: Point3, over: Extent1d) -> Option<AreaPart> {
        self.area_part_to(about, over, f64::EPSILON)
    }

    /// [`Curve::area_part`] with a rational NURBS curve's pieces halved only until the rest of
    /// each one's series is `rest` of its integrand or less: what is left is in the part's
    /// rounding, so a larger `rest` is less work and a wider bound, as sound. Every other kind is
    /// read as there.
    #[must_use]
    pub fn area_part_to(&self, about: Point3, over: Extent1d, rest: f64) -> Option<AreaPart> {
        let (t0, t1) = (over.min(), over.max());
        let part = match self {
            Self::Line(l) => {
                let d = l.direction();
                let o = lift(l.origin() - about);
                let swept = lift(d) * (Ivl::from(t1) - Ivl::from(t0));
                let (twice_area, rounding) = settled(o.cross(swept));
                let length = scx_num::interval::round_up(d.length() * (t1 - t0)) * (1.0 + gamma(2));
                AreaPart {
                    twice_area,
                    rounding,
                    length,
                }
            }
            Self::Circle(c) => {
                let r = c.radius().mm();
                let b = r * c.sense().sign();
                let ends = |t: Ivl| c.point_over(t);
                conic(
                    c.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(r) * Ivl::from(b) * span(t0, t1),
                )
                .with_length(self, over)?
            }
            Self::Ellipse(e) => {
                let (a, b) = (e.semi_x().mm(), e.semi_y().mm() * e.sense().sign());
                let ends = |t: Ivl| e.point_over(t);
                conic(
                    e.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(a) * Ivl::from(b) * span(t0, t1),
                )
                .with_length(self, over)?
            }
            Self::Hyperbola(h) => {
                let (a, b) = (h.semi_x().mm(), h.semi_y().mm() * h.sense().sign());
                let ends = |t: Ivl| h.point_over(t);
                conic(
                    h.frame(),
                    about,
                    (t0, t1),
                    &ends,
                    Ivl::from(a) * Ivl::from(b) * span(t0, t1),
                )
                .with_length(self, over)?
            }
            Self::Parabola(p) => {
                let f = p.focal().mm();
                let (a, b) = (f, 2.0 * f * p.sense().sign());
                let cube = |t: f64| Ivl::from(t) * Ivl::from(t) * Ivl::from(t);
                let k = Ivl::from(0.0)
                    - Ivl::from(a) * Ivl::from(b) * (cube(t1) - cube(t0)) / Ivl::from(3.0);
                let ends = |t: Ivl| p.point_over(t);
                conic(p.frame(), about, (t0, t1), &ends, k).with_length(self, over)?
            }
            Self::Nurbs(n) => spline(n, about, over, rest)?,
        };
        let finite = part.twice_area.length().is_finite()
            && part.rounding.is_finite()
            && part.length.is_finite();
        finite.then_some(part)
    }
}

/// `t1 - t0` as an interval.
fn span(t0: f64, t1: f64) -> Ivl {
    Ivl::from(t1) - Ivl::from(t0)
}

/// The part of `o + P(t)` over `[t0, t1]` (module docs): `(o - O) × (C(t1) - C(t0))` plus
/// `k (x × y)`, `k = ∫ P × P'` along `x × y`; the length is filled in after.
fn conic(
    frame: &Frame,
    about: Point3,
    (t0, t1): (f64, f64),
    point_over: &dyn Fn(Ivl) -> Point3<Ivl>,
    k: Ivl,
) -> AreaPart {
    let o = lift(frame.origin() - about);
    let chord = point_over(Ivl::from(t1)) - point_over(Ivl::from(t0));
    let turn = lift(frame.x().as_vec()).cross(lift(frame.y().as_vec())) * k;
    let (twice_area, rounding) = settled(o.cross(chord) + turn);
    AreaPart {
        twice_area,
        rounding,
        length: 0.0,
    }
}

impl AreaPart {
    /// The part with its length: the top of the curve's certified length bracket over `over`.
    fn with_length(self, curve: &Curve, over: Extent1d) -> Option<Self> {
        let bracket = curve.length_bracket(over, 0.0).ok()?;
        Some(Self {
            length: bracket.upper,
            ..self
        })
    }
}

/// A NURBS curve's part: the sum over its Bezier pieces (module docs).
fn spline(n: &Arc<NurbsCurve<3>>, about: Point3, over: Extent1d, rest: f64) -> Option<AreaPart> {
    let degree = n.degree();
    if degree == 0 {
        return None;
    }
    let moved: Vec<[f64; 3]> = n
        .points()
        .iter()
        .map(|p| [p[0] - about.x, p[1] - about.y, p[2] - about.z])
        .collect();
    let largest = moved.iter().flatten().fold(0.0_f64, |m, &c| m.max(c.abs()));
    let weights = n.weights().map(<[f64]>::to_vec);
    let heaviest = n
        .weights()
        .map(|w| w.iter().fold(0.0_f64, |m, &c| m.max(c)));
    let moved = Arc::new(NurbsCurve::new(n.knot_vector().clone(), moved, weights).ok()?);
    let Curve::Nurbs(cut) = Curve::Nurbs(Arc::clone(&moved)).restrict(over).ok()? else {
        return None;
    };
    let pieces = bezier_spans(&cut)?;
    // Knots inserted: the cut's, at most `degree + 1` at each end where it cuts, and the
    // pieces' joined knot vector's past the cut curve's, `2 (n + 1) + (s - 1) n` (the pin's
    // count).
    let at_ends = if Arc::ptr_eq(&cut, &moved) {
        0
    } else {
        2 * (degree + 1)
    };
    let joined = pieces
        .len()
        .saturating_sub(1)
        .saturating_mul(degree)
        .saturating_add(2 * (degree + 1));
    let inserted = joined
        .saturating_sub(cut.knots().len())
        .saturating_add(at_ends);
    let cuts = 2.0 * gamma(inserted.saturating_add(1).saturating_mul(12));
    let within = |x: f64, e: f64| Ivl::checked(x - 2.0 * e, x + 2.0 * e);
    let mut sum = Vec3::splat(Ivl::from(0.0));
    let mut length = 0.0_f64;
    for piece in &pieces {
        if piece.len() != degree + 1 {
            return None;
        }
        if let Some(heaviest) = heaviest {
            // The homogeneous points: the move, the product with the weight (and, where the cut
            // divided by it, the product again), then the insertions, on points no larger than
            // `largest * heaviest`; the weights take the insertions only.
            let (ep, ew) = (
                (gamma(5) + cuts) * largest * heaviest,
                (gamma(4) + cuts) * heaviest,
            );
            let p: Vec<Vec3<Ivl>> = piece
                .iter()
                .map(|(p, _)| Vec3::new(within(p[0], ep), within(p[1], ep), within(p[2], ep)))
                .collect();
            let w: Vec<Ivl> = piece.iter().map(|&(_, w)| within(w, ew)).collect();
            if w.iter().any(|w| !w.is_positive()) {
                return None;
            }
            // The control polygon, no shorter than the curve (its weights are positive).
            let at: Vec<Vec3<Ivl>> = p.iter().zip(&w).map(|(p, &w)| p.map(|c| c / w)).collect();
            for (&a, &b) in at.iter().zip(at.iter().skip(1)) {
                let d = b - a;
                length += Vec3::new(d.x.mag(), d.y.mag(), d.z.mag()).length();
            }
            sum = sum + rational(p, w, rest)?;
            continue;
        }
        let e = gamma(1) * largest + cuts * largest;
        let q: Vec<Vec3<Ivl>> = piece
            .iter()
            .map(|(p, _)| Vec3::new(within(p[0], e), within(p[1], e), within(p[2], e)))
            .collect();
        for (a, b) in piece.iter().zip(piece.iter().skip(1)) {
            let d = Vec3::from(b.0) - Vec3::from(a.0);
            length += d.length() + 4.0 * e * 3.0_f64.sqrt();
        }
        sum = sum + mean(&swept(&q)?);
    }
    let (twice_area, rounding) = settled(sum);
    Some(AreaPart {
        twice_area,
        rounding,
        length: length * (1.0 + gamma(pieces.len().saturating_mul(degree).saturating_add(4))),
    })
}

/// The Bernstein coefficients of `P × P'` on `[0, 1]`, of degree `2 n - 1`, for the Bezier
/// piece `P` with the control points `p`, `n + 1` of them.
fn swept(p: &[Vec3<Ivl>]) -> Option<Vec<Vec3<Ivl>>> {
    let n = p.len().checked_sub(1).filter(|&n| n > 0)?;
    let mut out = vec![Vec3::splat(Ivl::from(0.0)); 2 * n];
    for (i, pi) in p.iter().enumerate() {
        for (k, (pk, pk1)) in p.iter().zip(p.iter().skip(1)).enumerate() {
            let c =
                Ivl::from(n as f64) * Ivl::from(binomial(n, i)?) * Ivl::from(binomial(n - 1, k)?)
                    / Ivl::from(binomial(2 * n - 1, i + k)?);
            let slot = out.get_mut(i + k)?;
            *slot = *slot + pi.cross(*pk1 - *pk) * c;
        }
    }
    Some(out)
}

/// The integral over `[0, 1]` of the polynomial with these Bernstein coefficients: their mean.
fn mean(c: &[Vec3<Ivl>]) -> Vec3<Ivl> {
    let sum = c.iter().fold(Vec3::splat(Ivl::from(0.0)), |s, &x| s + x);
    sum * (Ivl::from(1.0) / Ivl::from(c.len() as f64))
}

/// `∫ P × P' / w² dt` over a rational Bezier piece (module docs), `p` its homogeneous control
/// points and `w` its weights, all above zero.
fn rational(p: Vec<Vec3<Ivl>>, w: Vec<Ivl>, most: f64) -> Option<Vec3<Ivl>> {
    let n = p.len().checked_sub(1).filter(|&n| n > 0)?;
    let fits = |k: usize| {
        let degree = 2 * n - 1 + k * n;
        binomial(degree, degree / 2).is_some()
    };
    let terms = (0..=TERMS).rev().find(|&k| fits(k))?;
    let half = |a: Ivl, b: Ivl| (a + b) * Ivl::from(0.5);
    let mut sum = Vec3::splat(Ivl::from(0.0));
    let mut left = HALVINGS;
    let mut level = vec![(p, w)];
    while !level.is_empty() {
        let mut next = Vec::new();
        for (p, w) in level {
            let about = Middle::of(&w, terms)?;
            if about.rest > most && left > 0 {
                left -= 1;
                let [p0, p1] = halves(&p, |a, b| (a + b) * Ivl::from(0.5));
                let [w0, w1] = halves(&w, half);
                next.extend([(p0, w0), (p1, w1)]);
            } else {
                sum = sum + series(&p, &about, terms)?;
            }
        }
        level = next;
    }
    Some(sum)
}

/// A rational piece's weights `m (1 + d)` about their middle.
struct Middle {
    m: Ivl,
    /// The Bernstein coefficients of `d`.
    off: Vec<Ivl>,
    /// The bound on the rest `R` of the series of `1 / (1 + d)²` past its terms.
    rest: f64,
}

impl Middle {
    fn of(w: &[Ivl], terms: usize) -> Option<Self> {
        let m = Ivl::from(w.iter().copied().reduce(Ivl::hull)?.mid());
        let off: Vec<Ivl> = w.iter().map(|&w| w / m - Ivl::from(1.0)).collect();
        let r = off.iter().fold(0.0_f64, |r, d| r.max(d.mag()));
        let rest = if r < 1.0 {
            let (k, r) = (terms as f64, Ivl::from(r));
            let mut power = r;
            for _ in 0..terms {
                power = power * r;
            }
            let gap = Ivl::from(1.0) - r;
            (power * (Ivl::from(k + 2.0) - Ivl::from(k + 1.0) * r) / (gap * gap)).hi
        } else {
            f64::INFINITY
        };
        Some(Self { m, off, rest })
    }
}

/// [`rational`] over a part that is not halved: the series' terms, and its rest in the bound.
fn series(p: &[Vec3<Ivl>], about: &Middle, terms: usize) -> Option<Vec3<Ivl>> {
    if !about.rest.is_finite() {
        return None;
    }
    let swept = swept(p)?;
    let most = swept.iter().fold(Vec3::splat(0.0_f64), |m, c| {
        Vec3::new(m.x.max(c.x.mag()), m.y.max(c.y.mag()), m.z.max(c.z.mag()))
    });
    let mut sum = mean(&swept) + most.map(|c| Ivl::checked(-c, c) * Ivl::from(about.rest));
    // Scaled by their binomials, two polynomials' Bernstein coefficients multiply as a plain
    // convolution.
    let scaled = |n: usize| {
        (0..=n)
            .map(|i| binomial(n, i).map(Ivl::from))
            .collect::<Option<Vec<_>>>()
    };
    let n = about.off.len().checked_sub(1)?;
    let off: Vec<Ivl> = about
        .off
        .iter()
        .zip(scaled(n)?)
        .map(|(&d, c)| d * c)
        .collect();
    let mut term: Vec<Vec3<Ivl>> = swept
        .iter()
        .zip(scaled(swept.len().checked_sub(1)?)?)
        .map(|(&s, c)| s * c)
        .collect();
    for k in 1..=terms {
        let mut next = vec![Vec3::splat(Ivl::from(0.0)); term.len() + n];
        for (i, &a) in term.iter().enumerate() {
            for (slot, &d) in next.iter_mut().skip(i).zip(&off) {
                *slot = *slot + a * d;
            }
        }
        term = next;
        let degree = term.len().checked_sub(1)?;
        let whole = term
            .iter()
            .zip(scaled(degree)?)
            .fold(Vec3::splat(Ivl::from(0.0)), |s, (&a, c)| {
                s + a * (Ivl::from(1.0) / c)
            });
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        sum = sum + whole * (Ivl::from(sign * (k + 1) as f64) / Ivl::from((degree + 1) as f64));
    }
    Some(sum * (Ivl::from(1.0) / (about.m * about.m)))
}

/// A Bezier piece's control points cut at its middle, `half` the middle of two points.
fn halves<T: Copy>(points: &[T], half: impl Fn(T, T) -> T) -> [Vec<T>; 2] {
    scx_num::de_casteljau::split_by(points, |&a, &b| half(a, b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;

    use crate::{Circle, Line};

    /// The bound reaches both ends of the box from the middle it is given with, however the middle
    /// rounds: `[1, 1.next_up()]` has the middle 1, a whole ulp from its other end.
    #[test]
    fn a_settled_box_is_bounded_from_its_stored_middle() {
        let one = Ivl::new(1.0, 1.0_f64.next_up());
        let (at, r) = settled(Vec3::splat(one));
        assert!(at.x >= one.lo && at.x <= one.hi);
        assert!(
            r >= 3.0_f64.sqrt() * f64::EPSILON && r <= 2.0 * f64::EPSILON,
            "{r:e}"
        );
        let (at, r) = settled(Vec3::new(
            Ivl::from(2.0),
            Ivl::new(-3.0, 5.0),
            Ivl::from(0.0),
        ));
        assert_eq!(at, Vec3::new(2.0, 1.0, 0.0));
        assert!((4.0..4.0 + 1e-14).contains(&r), "{r:e}");
    }

    fn spline(points: &[[f64; 3]], degree: usize, knots: &[f64]) -> Curve {
        let k = KnotVector::new(degree, knots.to_vec()).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points.to_vec(), None).unwrap()))
    }

    /// The pin's `a_curved_side_bounds_area_its_corners_do_not` (`step_gaps`, review
    /// r4674266724): an arc from `(0, 0)` to `(2, 0)` through height 1 (a parabola, control
    /// point `(1, 2)`), closed back along its chord, bounds `4/3` (two thirds of base times
    /// height), though its corners are collinear. A polyline's part is Newell's sum.
    #[test]
    fn a_curved_side_bounds_area_its_corners_do_not() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let arc = spline(
            &[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]],
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        );
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let part = arc.area_part(origin, whole).unwrap();
        // the arc runs clockwise about +z, and the chord back through the origin adds nothing
        assert!((part.twice_area - Vec3::new(0.0, 0.0, -8.0 / 3.0)).length() <= 1.0e-14);
        assert!(part.rounding > 0.0 && part.rounding < 1.0e-12, "{part:?}");
        assert!(part.length >= 2.0 * 5.0_f64.sqrt() - 1.0e-12);
        // a polyline (degree 1) gives Newell's sum: (0,0) (1,1) (2,0) twice -2 about z
        let polyline = spline(
            &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
        );
        let part = polyline.area_part(origin, whole).unwrap();
        assert!((part.twice_area - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14);
    }

    /// A circle's half turn about its centre sweeps `π r²` twice-area along its axis; about
    /// a point of its own, `π r² / 2 · 2` plus the chord's moment. The cut of a spline to an
    /// extent is the part of the cut.
    #[test]
    fn closed_forms_and_cuts_give_green_s_parts() {
        let frame = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let r = 2.0;
        let circle = Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        let part = circle.area_part(Point3::new(1.0, 2.0, 3.0), half).unwrap();
        let want = core::f64::consts::PI * r * r;
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        assert!(
            part.length >= core::f64::consts::PI * r
                && part.length <= core::f64::consts::PI * r + 1.0e-9
        );
        // about the arc's start (3, 2, 3): the half disc twice plus nothing for the chord
        // back (it passes through the start), = pi r^2 again
        let part = circle.area_part(Point3::new(3.0, 2.0, 3.0), half).unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        // reversed, the part changes sign
        let back = circle.reversed();
        let neg = Extent1d::new(-core::f64::consts::PI, 0.0).unwrap();
        let part = back.area_part(Point3::new(3.0, 2.0, 3.0), neg).unwrap();
        assert!(
            (part.twice_area + Vec3::new(0.0, 0.0, want)).length() <= 1.0e-13,
            "{part:?}"
        );
        // a line's part is Newell's term
        let line =
            Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let part = line
            .area_part(Point3::new(0.0, 0.0, 0.0), Extent1d::new(0.0, 2.0).unwrap())
            .unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, 2.0)).length() <= 1.0e-15,
            "{part:?}"
        );
        // a polyline cut to its second leg: (1,1) to (2,0) about the origin, -2 along z
        let polyline = spline(
            &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
        );
        let part = polyline
            .area_part(Point3::new(0.0, 0.0, 0.0), Extent1d::new(0.5, 1.0).unwrap())
            .unwrap();
        assert!(
            (part.twice_area - Vec3::new(0.0, 0.0, -2.0)).length() <= 1.0e-14,
            "{part:?}"
        );
        // a rational quarter of the unit circle about its centre: pi / 2
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let rational = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                k,
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
                Some(vec![1.0, 0.5_f64.sqrt(), 1.0]),
            )
            .unwrap(),
        ));
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let part = rational
            .area_part(Point3::new(0.0, 0.0, 0.0), whole)
            .unwrap();
        let quarter = Vec3::new(0.0, 0.0, core::f64::consts::FRAC_PI_2);
        assert!(
            (part.twice_area - quarter).length() <= part.rounding + 1.0e-16
                && part.rounding <= 1.0e-11,
            "{part:?}"
        );
        assert!(part.length >= core::f64::consts::FRAC_PI_2 && part.length <= 2.0 + 1.0e-12);
        // its two cuts' parts sum to it
        let cut = |a: f64, b: f64| {
            rational
                .area_part(Point3::ORIGIN, Extent1d::new(a, b).unwrap())
                .unwrap()
        };
        let (a, b) = (cut(0.0, 0.3), cut(0.3, 1.0));
        assert!(
            (a.twice_area + b.twice_area - quarter).length() <= a.rounding + b.rounding + 1.0e-16,
            "{a:?} {b:?}"
        );
    }

    /// A line written rational, whatever its weights, sweeps its chord's part, within a bound
    /// that widens where the weights are far apart or the degree's products leave the series few
    /// terms (the halvings run out).
    #[test]
    fn a_rational_line_of_any_weights_sweeps_its_chord() {
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        for (degree, heavy, most) in [
            (1, 10.0, 1.0e-9),
            (1, 1.0e3, 1.0e-8),
            (1, 1.0e6, 1.0e-2),
            (3, 50.0, 1.0e-8),
            (12, 2.0, 1.0e-4),
        ] {
            let mut knots = vec![0.0; degree + 1];
            knots.extend(vec![1.0; degree + 1]);
            let at: Vec<[f64; 3]> = (0..=degree)
                .map(|i| [1.0, 2.0 * i as f64 / degree as f64, 0.0])
                .collect();
            let weights = (0..=degree)
                .map(|i| if i % 2 == 0 { 1.0 } else { heavy })
                .collect();
            let k = KnotVector::new(degree, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(k, at, Some(weights)).unwrap()));
            let part = c.area_part(Point3::ORIGIN, whole).unwrap();
            assert!(
                (part.twice_area - Vec3::new(0.0, 0.0, 2.0)).length() <= part.rounding
                    && part.rounding <= most,
                "{degree}: {part:?}"
            );
            // asked for less, it is wider and still holds the chord's
            let rough = c.area_part_to(Point3::ORIGIN, whole, 1.0e-3).unwrap();
            assert!(
                (rough.twice_area - Vec3::new(0.0, 0.0, 2.0)).length() <= rough.rounding
                    && rough.rounding <= 0.1,
                "{degree}: {rough:?}"
            );
        }
    }
}
