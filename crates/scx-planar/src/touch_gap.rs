// Written for solidcorex. Apache-2.0.
//! How far two segments of a drawing are from touching, on the numbers as they are stored, for
//! [`crate::drawn_touches`] (PF10442).
//!
//! Every gap here is computed in two numbers for each value ([`Twofold`]): the differences of
//! stored coordinates are exact, and a product or a sum loses about `2^-100` of its terms. Beside
//! a side 1e8 long that is some 1e-15 of what one stored step is worth, so neither the length of
//! a side, nor where a drawing lies, nor how its sides are split comes into the answer, and
//! nothing is moved first: a curve is read from its stored controls. The last quotient alone is
//! rounded to a double, which leaves a gap its own size to a few bits.

use scx_num::eft::{fast_two_sum, two_prod, two_sum};
use scx_num::vector2d::{Point2, Vec2};

use crate::segment::Segment;

/// A value as the sum of two doubles that do not overlap.
#[derive(Clone, Copy)]
pub(crate) struct Twofold(f64, f64);

impl Twofold {
    const ZERO: Self = Self(0.0, 0.0);

    /// `a - b`, exact.
    fn less(a: f64, b: f64) -> Self {
        let (s, e) = two_sum(a, -b);
        Self(s, e)
    }

    /// `a b`, exact.
    fn product(a: f64, b: f64) -> Self {
        let (p, e) = two_prod(a, b);
        Self(p, e)
    }

    fn plus(self, o: Self) -> Self {
        let (s, e) = two_sum(self.0, o.0);
        let (t, f) = two_sum(self.1, o.1);
        let (s, e) = fast_two_sum(s, e + t);
        let (s, e) = fast_two_sum(s, e + f);
        Self(s, e)
    }

    const fn negated(self) -> Self {
        Self(-self.0, -self.1)
    }

    fn minus(self, o: Self) -> Self {
        self.plus(o.negated())
    }

    fn times(self, o: Self) -> Self {
        let (p, e) = two_prod(self.0, o.0);
        let (p, e) = fast_two_sum(p, e + (self.0 * o.1 + self.1 * o.0));
        Self(p, e)
    }

    fn scaled(self, k: f64) -> Self {
        self.times(Self(k, 0.0))
    }

    /// `self / o`, for an `o` above zero.
    fn over(self, o: Self) -> Self {
        let q = self.0 / o.0;
        let rest = self.minus(o.scaled(q));
        let (q, e) = fast_two_sum(q, rest.0 / o.0);
        Self(q, e)
    }

    /// The nearest double.
    fn value(self) -> f64 {
        self.0 + self.1
    }
}

/// A vector in such values.
#[derive(Clone, Copy)]
pub(crate) struct Twofold2(Twofold, Twofold);

impl Twofold2 {
    /// From `o` to `p`, exact.
    pub(crate) fn between(o: Point2, p: Point2) -> Self {
        Self(Twofold::less(p.x, o.x), Twofold::less(p.y, o.y))
    }

    const fn of(v: Vec2) -> Self {
        Self(Twofold(v.x, 0.0), Twofold(v.y, 0.0))
    }

    fn plus(self, o: Self) -> Self {
        Self(self.0.plus(o.0), self.1.plus(o.1))
    }

    fn times(self, k: Twofold) -> Self {
        Self(self.0.times(k), self.1.times(k))
    }

    fn dot(self, o: Self) -> Twofold {
        self.0.times(o.0).plus(self.1.times(o.1))
    }

    fn cross(self, o: Self) -> Twofold {
        self.0.times(o.1).minus(self.1.times(o.0))
    }

    /// `o` moved by this, to the nearest doubles.
    pub(crate) fn from(self, o: Point2) -> Point2 {
        let x = self.0.plus(Twofold(o.x, 0.0));
        let y = self.1.plus(Twofold(o.y, 0.0));
        Point2::new(x.value(), y.value())
    }
}

/// An arc's or a circle's centre and the square of its radius: an arc's by its start and by its
/// end, which its stored numbers need not make one, and a gap to it is the larger of the two.
#[derive(Clone, Copy)]
pub(crate) struct Round {
    c: Point2,
    squared: [Twofold; 2],
}

impl Round {
    /// `None` for the other kinds.
    pub(crate) fn of(s: &Segment) -> Option<Self> {
        let squared = |c: Point2, p: Point2| {
            let v = Twofold2::between(c, p);
            v.dot(v)
        };
        match *s {
            Segment::Arc {
                centre: c,
                start,
                end,
                ..
            } => Some(Self {
                c,
                squared: [squared(c, start), squared(c, end)],
            }),
            Segment::Circle { centre, radius, .. } => Some(Self {
                c: centre,
                squared: [Twofold::product(radius, radius); 2],
            }),
            _ => None,
        }
    }

    /// The gap of a point `v` from the centre.
    pub(crate) fn to_point(self, v: Twofold2) -> f64 {
        let d2 = v.dot(v);
        let d = d2.value().sqrt();
        worst(self.squared.map(|r2| {
            let off = d2.minus(r2).value().abs();
            quotient(off, d + r2.value().sqrt())
        }))
    }

    /// The gap to the line through `s` and `e`: `|D| / l - r`, `D` the determinant of the line's
    /// two points and the centre, as `(D^2 - r^2 l^2) / (l (|D| + r l))`.
    pub(crate) fn to_line(self, [s, e]: [Point2; 2]) -> f64 {
        let d = Twofold2::between(s, e);
        let (l2, det) = (d.dot(d), d.cross(Twofold2::between(s, self.c)));
        let l = l2.value().sqrt();
        worst(self.squared.map(|r2| {
            let off = det.times(det).minus(r2.times(l2)).value().abs();
            let r = r2.value().sqrt();
            quotient(off, l * (det.value().abs() + r * l))
        }))
    }

    /// The gap to another, side by side or the smaller inside the larger, and which: whether they
    /// lie outside each other. `None` where an arc's two radii do not agree on that. With `d` the
    /// distance of the centres, `x = d^2 - r^2 - q^2` is `2 r q` where they touch from outside and
    /// `-2 r q` from inside, and `d^2 - (r +- q)^2 = (x^2 - 4 r^2 q^2) / (x +- 2 r q)`.
    pub(crate) fn to_round(self, o: Self) -> Option<(f64, bool)> {
        let v = Twofold2::between(o.c, self.c);
        let d2 = v.dot(v);
        let d = d2.value().sqrt();
        let (mut out, mut inside) = (false, false);
        let gaps = self.squared.map(|r2| {
            worst(o.squared.map(|q2| {
                let x = d2.minus(r2).minus(q2);
                let outside = x.value() > 0.0;
                out |= outside;
                inside |= !outside;
                let (r, q) = (r2.value().sqrt(), q2.value().sqrt());
                let off = x.times(x).minus(r2.times(q2).scaled(4.0)).value().abs();
                let sum = if outside { r + q } else { (r - q).abs() };
                quotient(off, (x.value().abs() + 2.0 * r * q) * (d + sum))
            }))
        });
        (out != inside).then(|| (worst(gaps), out))
    }
}

/// How much farther `q` is from `c` than `p` is, below 0 where it is nearer: as `(|q|^2 - |p|^2) /
/// (|q| + |p|)`, so that what two radii of nearly one size are apart is not lost in their own rounding.
pub(crate) fn farther(c: Point2, p: Point2, q: Point2) -> f64 {
    let squared = |p: Point2| {
        let v = Twofold2::between(c, p);
        v.dot(v)
    };
    let (p2, q2) = (squared(p), squared(q));
    let off = q2.minus(p2).value();
    let by = quotient(off.abs(), p2.value().sqrt() + q2.value().sqrt());
    if off < 0.0 { -by } else { by }
}

/// The area between the side from `s` to `e` and the two sides through `p` in its place.
pub(crate) fn bend([s, e]: [Point2; 2], p: Point2) -> f64 {
    let det = Twofold2::between(s, e).cross(Twofold2::between(s, p));
    0.5 * det.value().abs()
}

/// The gap of `p` from the line through `s` and `e`.
pub(crate) fn line_to_point([s, e]: [Point2; 2], p: Point2) -> f64 {
    line_to([s, e], Twofold2::between(s, p))
}

/// The gap of the point `v` from `s` to the line through `s` and `e`.
pub(crate) fn line_to([s, e]: [Point2; 2], v: Twofold2) -> f64 {
    let d = Twofold2::between(s, e);
    let l = d.dot(d).value().sqrt();
    quotient(d.cross(v).value().abs(), l)
}

/// The part of `v` across the direction `along`.
pub(crate) fn across(along: Vec2, v: Twofold2) -> f64 {
    let d = Twofold2::of(along);
    quotient(d.cross(v).value().abs(), along.length())
}

/// The point of the line through `s` and `e` nearest `c`: read from `c`, not from the line's
/// ends, so it is as near the line as it can be written however far off they are.
pub(crate) fn foot([s, e]: [Point2; 2], c: Point2) -> Point2 {
    let d = Twofold2::between(s, e);
    let back = d.cross(Twofold2::between(s, c)).over(d.dot(d)).negated();
    Twofold2(d.1.negated(), d.0).times(back).from(c)
}

/// The point of the general segment `s` at `t` in `[0, 1]`, from `o`, by its stored controls: a
/// Bezier curve's or a held conic's Bernstein sum, or an ellipse's centre and axes at the angle
/// there. `None` for the other kinds.
pub(crate) fn at(s: &Segment, t: f64, o: Point2) -> Option<Twofold2> {
    match s {
        Segment::Cubic { start, c1, c2, end } => bernstein(&[*start, *c1, *c2, *end], 1.0, t, o),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => bernstein(&[*start, *apex, *end], *weight, t, o),
        Segment::Bezier(b) => bernstein(b.controls(), 1.0, t, o),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => {
            let (from, sweep) = s.ellipse_angles()?;
            let (sin, cos) = scx_num::fmath::sin_cos(from + sweep * t);
            // the two doubles brought to `sin^2 + cos^2 = 1`, or the point is off the ellipse
            let squares = Twofold::product(sin, sin).plus(Twofold::product(cos, cos));
            let one = Twofold(1.0, 0.0);
            let k = one.plus(one.minus(squares).scaled(0.5));
            let minor = Twofold2(
                Twofold::product(-major.y, *ratio),
                Twofold::product(major.x, *ratio),
            );
            let on = Twofold2::of(*major)
                .times(k.scaled(cos))
                .plus(minor.times(k.scaled(sin)));
            Some(Twofold2::between(o, *centre).plus(on))
        }
        Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. } => None,
    }
}

/// The Bernstein sum of `controls` about `o` at `t`, every weight 1 but the inner ones, `mid`.
fn bernstein(controls: &[Point2], mid: f64, t: f64, o: Point2) -> Option<Twofold2> {
    let n = controls.len().checked_sub(1)?;
    let (up, down) = (Twofold(t, 0.0), Twofold::less(1.0, t));
    let mut sum = Twofold2(Twofold::ZERO, Twofold::ZERO);
    let mut weights = Twofold::ZERO;
    // `binomial(n, i) t^i`, and Horner's rule in `1 - t` for the rest
    let mut term = Twofold(1.0, 0.0);
    for (i, &c) in controls.iter().enumerate() {
        let w = if i == 0 || i == n { 1.0 } else { mid };
        let w = term.scaled(w);
        sum = sum.times(down).plus(Twofold2::between(o, c).times(w));
        weights = weights.times(down).plus(w);
        #[allow(clippy::cast_precision_loss, reason = "a degree is at most some tens")]
        let (left, next) = ((n - i) as f64, (i + 1) as f64);
        term = term.times(up).scaled(left).over(Twofold(next, 0.0));
    }
    Some(Twofold2(sum.0.over(weights), sum.1.over(weights)))
}

/// `off / by`; no gap is told where `by` is zero, and what is not a number is no touch.
fn quotient(off: f64, by: f64) -> f64 {
    if by > 0.0 { off / by } else { f64::INFINITY }
}

/// The larger of two gaps.
const fn worst([a, b]: [f64; 2]) -> f64 {
    if a > b { a } else { b }
}
