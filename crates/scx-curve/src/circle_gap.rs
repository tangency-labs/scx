// Written for solidcorex. Apache-2.0.
//! Closed-form distances of circles and conics: the range of a conic's signed distance from
//! a plane, and a bound on how far a circle's piece strays from another circle, with its
//! rounding bounded as it is made. Shared by the boolean (a curve along a circular edge) and
//! the checker (a coplanar circle scored against a face bounded by a circle, PF1179), so a tie
//! at the coincidence reach is decided once, kernel-wide.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::eft::{two_prod, two_sum};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{AXIS_TOLERANCE, Frame};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};

use crate::proximity::farthest;
use crate::{Circle, Curve, CurveError, Ellipse, Hyperbola, Parabola};

/// The signed distance of a circle or an ellipse from the plane through `o` with unit
/// normal `n`, as `d(s) = c + p cos s + q sin s`: `(c, p, q)`; `None` for other kinds.
#[must_use]
pub fn conic_terms(curve: &Curve, o: Point3, n: Vec3) -> Option<(f64, f64, f64)> {
    let (frame, rx, ry): (&Frame, f64, f64) = match curve {
        Curve::Circle(c) => (
            c.frame(),
            c.radius().mm(),
            c.radius().mm() * c.sense().sign(),
        ),
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
        ),
        _ => return None,
    };
    Some((
        (frame.origin() - o).dot(n),
        rx * frame.x().as_vec().dot(n),
        ry * frame.y().as_vec().dot(n),
    ))
}

/// `x`, where it is a number and has not overflowed.
fn finite(x: f64) -> Option<f64> {
    x.is_finite().then_some(x)
}

/// What a parabola's distance along `n` takes of its parameter's square and of the parameter.
fn lin_terms(c: &Parabola, n: Vec3) -> (f64, f64) {
    let (f, frame) = (c.focal().mm(), c.frame());
    (
        f * frame.x().as_vec().dot(n),
        2.0 * f * c.sense().sign() * frame.y().as_vec().dot(n),
    )
}

/// The range of the signed distance of `curve` over `t` from the plane through `o` with
/// normal `n` (times `n`'s length, where that is not 1): exact for a line, a circle, an
/// ellipse and a parabola, `None` for other kinds and where a term overflows. The work is the same for every
/// `t`, however long or far from zero.
#[must_use]
pub fn distance_range(curve: &Curve, t: Extent1d, o: Point3, n: Vec3) -> Option<(f64, f64)> {
    // each value is asked before it is compared: a comparison loses one that is not a number
    let lin = |p: Point3| finite((p - o).dot(n));
    if let Curve::Line(_) = curve {
        let (a, b) = (lin(curve.point(t.min()))?, lin(curve.point(t.max()))?);
        return Some((a.min(b), a.max(b)));
    }
    if let Curve::Parabola(c) = curve {
        // `d(t) = c + a t^2 + b t`, whose rate `2 a t + b` changes sign where it turns
        let (a, b) = lin_terms(c, n);
        let (d0, d1) = (lin(curve.point(t.min()))?, lin(curve.point(t.max()))?);
        let (mut lo, mut hi) = (d0.min(d1), d0.max(d1));
        let rate = |t: f64| finite(2.0 * a * t + b);
        let (r0, r1) = (rate(t.min())?, rate(t.max())?);
        if finite(2.0 * a).is_some() && (r0 < 0.0) != (r1 < 0.0) {
            let turn = finite(-b / (2.0 * a))?.clamp(t.min(), t.max());
            let d = lin(curve.point(turn))?;
            (lo, hi) = (lo.min(d), hi.max(d));
        }
        return Some((lo, hi));
    }
    let (c, p, q) = conic_terms(curve, o, n)?;
    if !(c.is_finite() && p.is_finite() && q.is_finite()) {
        return None;
    }
    // `d(s) = c + a cos(s - s0)`, with `a = hypot(p, q)` and `s0 = atan2(q, p)`.
    let a = fmath::hypot(p, q);
    let width = t.max() - t.min();
    let (least, most) = (finite(c - a)?, finite(c + a)?);
    if width >= TAU {
        return Some((least, most));
    }
    // The phase `s - s0` at the start, from the start's own sine and cosine, which are reduced
    // exactly at any magnitude. Counting `s0 + k pi` up to the start would lose the phase, and
    // then `k + 1` itself, far from zero. From a phase in `[-pi, pi]` an arc under a full turn
    // reaches no turning point but these four; one missed by rounding is within it of an end.
    let (sin0, cos0) = fmath::sin_cos(t.min());
    let (sin1, cos1) = fmath::sin_cos(t.max());
    let (d0, d1) = (
        finite(c + p * cos0 + q * sin0)?,
        finite(c + p * cos1 + q * sin1)?,
    );
    let (mut lo, mut hi) = (d0.min(d1), d0.max(d1));
    let phase = finite(fmath::atan2(p * sin0 - q * cos0, p * cos0 + q * sin0))?;
    for (at, v) in [(0.0, most), (PI, least), (TAU, most), (3.0 * PI, least)] {
        if phase <= at && at <= phase + width {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    Some((lo, hi))
}

/// Where the signed distances of a conic's piece from a plane lie, as [`conic_range`] encloses them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConicRange {
    /// Holds the distance of every point of the piece.
    pub holds: Ivl,
    /// The least and the most that points of the piece are shown to reach: each encloses the distance
    /// of one of its points.
    pub reached: [Ivl; 2],
}

/// `x`'s value: a point where it is a double.
fn value(x: &Expansion) -> Ivl {
    x.exact_double().map_or_else(|| x.enclosure(), Ivl::from)
}

/// The range of the signed distance of `curve` over `t` from the plane through `o` with normal `n`
/// (times `n`'s length), as [`distance_range`] reads it, enclosed. The centre's distance and the axes'
/// products are exact, and what turns about the centre is added to it exactly, so a centre and a radius
/// that cancel leave no rounding behind; the root and the sines' roundings are held. `None` for another
/// kind than a circle or an ellipse, and where a term or its square is past the doubles (a radius of
/// 1e155): an expansion takes finite terms only.
///
/// Over a piece of less than a quarter turn the distance `c + p cos s + q sin s` turns at most once,
/// at `c + r` where `p cos s + q sin s` is above zero at the piece's ends and at `c - r` where it is below
/// (`r = hypot(p, q)`). It turns inside where its slope is shown to change sign, and not where the slope
/// is shown to keep it. An end whose slope is not told from zero stands beside a turning point that may
/// lie on either side of it: the range then holds that point, and it is not said to be reached.
#[must_use]
pub fn conic_range(curve: &Curve, t: Extent1d, o: Point3, n: Vec3) -> Option<ConicRange> {
    let (frame, rx, ry): (&Frame, f64, f64) = match curve {
        Curve::Circle(c) => (
            c.frame(),
            c.radius().mm(),
            c.radius().mm() * c.sense().sign(),
        ),
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
        ),
        _ => return None,
    };
    let dot = |v: [Expansion; 3]| {
        let [x, y, z] = v;
        x.mul(&Expansion::of(n.x))
            .add(&y.mul(&Expansion::of(n.y)))
            .add(&z.mul(&Expansion::of(n.z)))
    };
    let axis = |v: Vec3, r: f64| dot([v.x, v.y, v.z].map(Expansion::of)).mul(&Expansion::of(r));
    let from = frame.origin();
    let c = dot(
        [(from.x, o.x), (from.y, o.y), (from.z, o.z)].map(|(a, b)| Expansion::difference(a, b))
    );
    let p = axis(frame.x().as_vec(), rx);
    let q = axis(frame.y().as_vec(), ry);
    let finite = |v: Ivl| v.is_finite().then_some(v);
    let square = p.mul(&p).add(&q.mul(&q));
    let r = {
        let r = finite(value(&square).sqrt_ulp())?;
        // the root itself, where it is a double
        let m = Expansion::of(r.mid());
        if m.mul(&m).sub(&square).sign() == 0 {
            Ivl::from(r.mid())
        } else {
            r
        }
    };
    // `c` and what turns about it, added exactly
    let about = |v: Ivl| {
        let v = finite(v)?;
        let end = |v: f64| value(&c.add(&Expansion::of(v)));
        finite(Ivl::new(end(v.lo).lo, end(v.hi).hi))
    };
    let (most, least) = (about(r)?, about(Ivl::new(-r.hi, -r.lo))?);
    let (p, q) = (finite(value(&p))?, finite(value(&q))?);
    let less_p = Ivl::new(-p.hi, -p.lo);
    let whole = ConicRange {
        holds: least.hull(most),
        reached: [least, most],
    };
    // more than a turn, whatever the difference rounds to
    if t.max() - t.min() > 7.0 {
        return Some(whole);
    }
    // the part turning about `c`, and its slope
    let at = |s: f64| {
        let (sin, cos) = Ivl::from(s).sin_cos();
        let sum = |a: Ivl, b: Ivl| a.mul_ulp(cos).add_ulp(b.mul_ulp(sin));
        (sum(p, q), sum(q, less_p))
    };
    let sign = |x: Ivl| {
        if x.lo > 0.0 {
            1
        } else if x.hi < 0.0 {
            -1
        } else {
            0
        }
    };
    let (mut a, mut end) = (t.min(), at(t.min()));
    let mut holds = about(end.0)?;
    let mut reached = [holds; 2];
    let reach = |d: Ivl, reached: &mut [Ivl; 2]| {
        if d.hi < reached[0].hi {
            reached[0] = d;
        }
        if d.lo > reached[1].lo {
            reached[1] = d;
        }
    };
    while a < t.max() {
        // less than a quarter turn
        let b = if t.max() - a > 1.5 { a + 1.5 } else { t.max() };
        if b <= a {
            // so far from zero that a step is lost: the turning points are not told
            return Some(ConicRange { reached, ..whole });
        }
        let next = at(b);
        let d = about(next.0)?;
        holds = holds.hull(d);
        reach(d, &mut reached);
        match (sign(end.1), sign(next.1)) {
            (1, 1) | (-1, -1) => {}
            (1, -1) => {
                holds = holds.hull(most);
                reach(most, &mut reached);
            }
            (-1, 1) => {
                holds = holds.hull(least);
                reach(least, &mut reached);
            }
            _ => {
                for v in [end.0, next.0] {
                    if v.hi >= 0.0 {
                        holds = holds.hull(most);
                    }
                    if v.lo <= 0.0 {
                        holds = holds.hull(least);
                    }
                }
            }
        }
        (a, end) = (b, next);
    }
    // the turning points bound every point, and an end's own value may be told less closely
    let within = |v: Ivl| {
        Ivl::new(
            v.lo.max(whole.holds.lo).min(whole.holds.hi),
            v.hi.min(whole.holds.hi).max(whole.holds.lo),
        )
    };
    Some(ConicRange {
        holds: within(holds),
        reached: reached.map(within),
    })
}

/// A bound on how far any point of `a` over `t` is from the circle `b`: exact but for rounding
/// where the planes agree. With `D` the centres' vector, a point of `a` stands `h` off `b`'s
/// plane and, in it, `rho` from `b`'s centre: `h` and `h^2 + rho^2 - |D|^2 - ra^2 = 2 D . (a - ca)`
/// are sinusoids of `a`'s angle, whose ranges over `t` are closed forms ([`distance_range`]).
/// Infinite where the bound lets the piece reach `b`'s axis.
///
/// Rounding is bounded as it is made, from the magnitudes each step reads (a running error
/// bound, `u` the unit roundoff): the centres' vector is one rounded difference, so nothing
/// is read at the centres' own coordinates, only at `|D|` and the radii. `h`'s range is off
/// by at most `12u |D| + 24u ra`; `rho^2 - rb^2` by the rounding of its three terms; `rho - rb`
/// is read at both ends of `rho^2 - rb^2`'s widened range (it is least at 0 and grows either
/// way, so its largest is at an end), and the sum's two parts in quadrature. Where the planes
/// agree and the centres coincide (a bore one tolerance inside a rim, `PF1179`) the bound is
/// the radii's difference within a few units in its own last place, well under the rounding
/// of copies the coincidence reach allows (`scx_num::tol::coincidence_reach_3d`), so a tie is decided as
/// every other site decides it.
///
/// The circles are the stored ones: `b`'s and `a`'s axes may be off unit length and square by up to
/// [`AXIS_TOLERANCE`], which moves a point of either by that much of its radius, past what the rounding of
/// copies leaves. So what they are off by is read ([`Skew`]) and counted: `ra^2` and `rb^2` in
/// `rho^2 - rb^2` each by its own plane's part, and `h` by the lean and length of `b`'s z axis. Axes that
/// are exact add nothing. Two circles with one stored image are 0 apart ([`one_image`]): the height already
/// holds the lean, which a second count of it would part from itself. Infinite where a term overflows.
#[must_use]
pub fn arc_gap(a: &Circle, t: Extent1d, b: &Circle) -> f64 {
    const U: f64 = f64::EPSILON / 2.0;
    let (ca, cb) = (a.frame().origin(), b.frame().origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    if one_image(a, b) {
        return 0.0;
    }
    let d = ca - cb;
    let piece = Curve::Circle(*a);
    let (Some((h0, h1)), Some((w0, w1))) = (
        distance_range(&piece, t, cb, b.frame().z().as_vec()),
        distance_range(&piece, t, ca, d),
    ) else {
        return f64::INFINITY;
    };
    let n = d.length();
    // `h`'s range: its constant `D . zb` (the difference and the dot), its amplitudes
    // `ra (xa . zb)` and `ra (ya . zb)`, and the sum at the angle.
    // Its steps are under half of that, which leaves the few roundings below their room.
    let (sa, sb) = (Skew::plane(a.frame()), Skew::of(b.frame()));
    let far = (h0.abs().max(h1.abs()) + 12.0 * U * n + 24.0 * U * ra + sb.lean * (n + ra))
        * (1.0 + 2.0 * (sa.size + sb.plane.size + sb.lean + sb.tall));
    // `rho^2 - rb^2 = |D|^2 + (ra - rb)(ra + rb) + 2 D . (a - ca) - h^2`.
    let base = d.dot(d) + (ra - rb) * (ra + rb);
    let w = w0.abs().max(w1.abs());
    let err = 6.0 * U * n * n
        + 3.0 * U * ((ra - rb) * (ra + rb)).abs()
        + 40.0 * U * ra * n
        + 4.0 * U * (base.abs() + 2.0 * w + far * far)
        + 8.0 * U * (ra * ra * sa.size + rb * rb * sb.plane.size);
    // What the axes add to `rho^2 - rb^2`.
    let (less, more) = (
        ra * ra * sa.lo - rb * rb * sb.plane.hi,
        ra * ra * sa.hi - rb * rb * sb.plane.lo,
    );
    // The least `b`'s stored circle is from its centre.
    let rb = rb * (1.0 - sb.plane.size);
    let off = |e: f64| {
        let rho2 = rb * rb + e;
        if rho2 > 0.0 && rho2.is_finite() {
            e.abs() / (rho2.sqrt() + rb)
        } else {
            f64::INFINITY
        }
    };
    let off =
        off(base + 2.0 * w0 - far * far - (err - less)).max(off(base + 2.0 * w1 + (err + more)));
    fmath::hypot(far, off * (1.0 + 8.0 * U)) * (1.0 + 4.0 * U)
}

/// Whether the two circles are one set of points as they are stored, to the bit: one centre and radius, and
/// each axis the other's or its reverse, which reverses y at most. Either sense.
fn one_image(a: &Circle, b: &Circle) -> bool {
    let along = |p: Vec3, q: Vec3| p == q || p == -q;
    let (f, g) = (a.frame(), b.frame());
    f.origin() == g.origin()
        && a.radius() == b.radius()
        && along(*f.x(), *g.x())
        && along(*f.z(), *g.z())
}

/// A lower bound on how far every point of `a` over `t` is from the circle `b` (row PF2921):
/// [`arc_gap`]'s closed forms read from below. With `h` a point's height off `b`'s plane and
/// `rho` its distance from `b`'s axis, its distance from `b` is `hypot(h, rho - rb)`, so at
/// least the least `|h|` over the piece and the least `|rho - rb|`, `rho^2 - rb^2` read as in
/// [`arc_gap`] with the same running rounding bound. Zero where either range reaches zero
/// (the piece may meet `b`), never more than the true least distance.
///
/// Two coplanar circles meet in at most two points and part monotonically between them, so
/// a piece of one standing inside or outside the other by a small gap (a shank's section
/// beside its hole's rim, `1e-5` across) is bounded from below over its whole length here,
/// where the piece's box would reach across the rim.
#[must_use]
pub fn arc_apart(a: &Circle, t: Extent1d, b: &Circle) -> f64 {
    const U: f64 = f64::EPSILON / 2.0;
    let (ca, cb) = (a.frame().origin(), b.frame().origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let d = ca - cb;
    let piece = Curve::Circle(*a);
    let (Some((h0, h1)), Some((w0, w1))) = (
        distance_range(&piece, t, cb, b.frame().z().as_vec()),
        distance_range(&piece, t, ca, d),
    ) else {
        return 0.0;
    };
    let n = d.length();
    let (sa, sb) = (Skew::plane(a.frame()), Skew::of(b.frame()));
    let herr = 12.0 * U * n + 24.0 * U * ra + sb.lean * (n + ra);
    let scale = 2.0 * (sa.size + sb.plane.size + sb.lean + sb.tall);
    let far = (h0.abs().max(h1.abs()) + herr) * (1.0 + scale);
    // The least `|h|`: zero where the range (widened by its rounding) holds zero.
    let near = if h0 > 0.0 || h1 < 0.0 {
        ((h0.abs().min(h1.abs()) - herr) * (1.0 - scale)).max(0.0)
    } else {
        0.0
    };
    let base = d.dot(d) + (ra - rb) * (ra + rb);
    let w = w0.abs().max(w1.abs());
    let err = 6.0 * U * n * n
        + 3.0 * U * ((ra - rb) * (ra + rb)).abs()
        + 40.0 * U * ra * n
        + 4.0 * U * (base.abs() + 2.0 * w + far * far)
        + 8.0 * U * (ra * ra * sa.size + rb * rb * sb.plane.size);
    // What the axes add to `rho^2 - rb^2`.
    let (less, more) = (
        ra * ra * sa.lo - rb * rb * sb.plane.hi,
        ra * ra * sa.hi - rb * rb * sb.plane.lo,
    );
    // The most `b`'s stored circle is from its centre.
    let rb = rb * (1.0 + sb.plane.size);
    // `rho^2 - rb^2 = base + 2 w - h^2` over the piece.
    let lo = base + 2.0 * w0.min(w1) - far * far - (err - less);
    let hi = base + 2.0 * w0.max(w1) - near * near + (err + more);
    let off = if hi < 0.0 {
        // Inside: `rb - rho = -e / (rho + rb)`, `rho <= rb`.
        -hi / (2.0 * rb)
    } else if lo > 0.0 {
        // Outside: `rho - rb = e / (rho + rb)`, `rho` at most `sqrt(rb^2 + hi)`.
        lo / ((rb * rb + hi).sqrt() + rb)
    } else {
        0.0
    };
    (near.max(off) * (1.0 - 8.0 * U)).max(0.0)
}

/// How far a frame's stored axes are from unit length and square, each read from the exact products
/// ([`Off`]): 0 for axes that are exact.
struct Skew {
    /// `|x cos s + y sin s|^2 - 1` at every `s`.
    plane: Off,
    /// A bound on the part of z along the plane of x and y.
    lean: f64,
    /// `||z|^2 - 1|`.
    tall: f64,
}

impl Skew {
    fn of(frame: &Frame) -> Self {
        let (x, y, z) = (*frame.x(), *frame.y(), *frame.z());
        Self {
            plane: Self::plane(frame),
            lean: Off::of(z, x, 0.0).size + Off::of(z, y, 0.0).size,
            tall: Off::of(z, z, 1.0).size,
        }
    }

    /// The first of the three alone: all a circle's own points need.
    fn plane(frame: &Frame) -> Off {
        let (x, y) = (*frame.x(), *frame.y());
        let (xx, yy) = (Off::of(x, x, 1.0), Off::of(y, y, 1.0));
        let xy = Off::of(x, y, 0.0).size;
        Off {
            lo: xx.lo.min(yy.lo) - xy,
            hi: xx.hi.max(yy.hi) + xy,
            size: xx.size.max(yy.size) + xy,
        }
    }
}

/// The range a small number stands in, and the most its size is.
#[derive(Clone, Copy)]
struct Off {
    lo: f64,
    hi: f64,
    size: f64,
}

impl Off {
    /// `p . q - want`, 0 where it is 0 term by term: the products and their sum are carried exactly, and only
    /// the sum of what they leave is rounded, by under 7 units of roundoff of its own terms. The rest of the
    /// 16 allowed is for the few steps that read it.
    fn of(p: Vec3, q: Vec3, want: f64) -> Self {
        let ((a, a1), (b, b1), (c, c1)) =
            (two_prod(p.x, q.x), two_prod(p.y, q.y), two_prod(p.z, q.z));
        let (s, s1) = two_sum(a, b);
        let (s, s2) = two_sum(s, c);
        let (s, s3) = two_sum(s, -want);
        let parts = [s, s1, s2, s3, a1, b1, c1];
        let sum: f64 = parts.iter().sum();
        let lost = 8.0 * f64::EPSILON * parts.iter().map(|x| x.abs()).sum::<f64>();
        Self {
            lo: sum - lost,
            hi: sum + lost,
            size: sum.abs() + lost,
        }
    }
}

/// Whether `a` over `ta` and `b` over `tb` are one circle within `reach`: each piece within
/// `reach` of the other's circle by [`arc_gap`], so a short arc that only touches another
/// circle is not taken for it. Either sense: the bound is on the point sets. The kernel's one
/// test of "two circles are one" (PF3005): the boolean's stage 2, face split and edge join and
/// the blend's touch read all call it or [`same_circle`].
#[must_use]
pub fn one_circle(a: &Circle, ta: Extent1d, b: &Circle, tb: Extent1d, reach: f64) -> bool {
    arc_gap(a, ta, b) <= reach && arc_gap(b, tb, a) <= reach
}

/// Whether `a` over `ta` and `b` over `tb` are one hyperbola within `reach`, as [`one_circle`] is
/// for circles, either way round: with `t` running the same way on both or, the least of the two,
/// opposite ways, the points at one `|t|` are apart by at most the origins' offset, `cosh t` times
/// that of the two arms to the turning points and `sinh t` times that of the arms across, each
/// bounded with its rounding in interval arithmetic and `t` the farthest of either range.
#[must_use]
pub fn one_hyperbola(a: &Hyperbola, ta: Extent1d, b: &Hyperbola, tb: Extent1d, reach: f64) -> bool {
    let far = [ta.min(), ta.max(), tb.min(), tb.max()]
        .into_iter()
        .fold(0.0, |m: f64, t| m.max(t.abs()));
    let arm = |v: Vec3, by: f64| {
        let by = Ivl::from(by);
        [v.x, v.y, v.z].map(|x| Ivl::from(x) * by)
    };
    let apart = |p: [Ivl; 3], q: [Ivl; 3]| {
        let ([px, py, pz], [qx, qy, qz]) = (p, q);
        let (x, y, z) = (px - qx, py - qy, pz - qz);
        (x * x + y * y + z * z).sqrt()
    };
    let arms = |h: &Hyperbola, way: f64| {
        let f = h.frame();
        let o = f.origin();
        (
            arm(Vec3::new(o.x, o.y, o.z), 1.0),
            arm(f.x().as_vec(), h.semi_x().mm()),
            arm(f.y().as_vec(), way * h.semi_y().mm() * h.sense().sign()),
        )
    };
    let (sinh, cosh) = Ivl::from(far).sinh_cosh();
    [1.0, -1.0].into_iter().any(|way| {
        let ((oa, xa, ya), (ob, xb, yb)) = (arms(a, 1.0), arms(b, way));
        let gap = apart(oa, ob) + cosh * apart(xa, xb) + sinh * apart(ya, yb);
        gap.hi <= reach
    })
}

/// [`one_circle`] over the whole of both circles.
#[must_use]
pub fn same_circle(a: &Circle, b: &Circle, reach: f64) -> bool {
    whole_gap(a, b) <= reach && whole_gap(b, a) <= reach
}

/// [`arc_gap`] over the whole of `a`: a bound on how far any point of the circle `a` is from
/// the circle `b`.
fn whole_gap(a: &Circle, b: &Circle) -> f64 {
    Extent1d::new(0.0, TAU).map_or(f64::INFINITY, |t| arc_gap(a, t, b))
}

/// Whether every point of `a` over `t` is within `reach` of `b` over `interval`: the piece
/// within `reach` of the circle `b` by [`arc_gap`], and its angles on `b` inside `interval`,
/// widened by what is left of `reach` at that gap ([`Arc`]). Only the piece counts: the two
/// circles may part beyond it (two pins overlapping by the resolution, `PF740`).
#[must_use]
pub fn circle_on_arc(a: &Circle, t: Extent1d, b: &Circle, interval: Extent1d, reach: f64) -> bool {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    if rb <= reach {
        return false;
    }
    let gap = arc_gap(a, t, b);
    // (written so that a bound that is not a number refuses)
    let within = gap <= reach;
    if !within {
        return false;
    }
    if interval.max() - interval.min() >= TAU {
        return true;
    }
    // The angle turns one way, so the piece's angles are those between its ends', and at most
    // `ra / (rb - reach)` times as fast as `a`'s own: over steps of less than half a turn
    // each turn is the short way between the step's ends.
    let len = t.max() - t.min();
    let rate = ra / (rb - reach);
    if len * rate > 2.0 * TAU || !turns_one_way(a, t, b) {
        return false;
    }
    let steps = (len * rate / 1.5).ceil().max(1.0);
    let on = Arc { b, interval };
    let first = on.local(&Curve::Circle(*a), t.min());
    let (mut from, mut s, mut turned) = (first, t.min(), Ivl::from(0.0));
    let mut k = 1.0;
    while k <= steps {
        let next = if k < steps {
            t.min() + len * (k / steps)
        } else {
            t.max()
        };
        // Far from zero the step's own ends are rounded.
        if (next - s) * rate > 3.0 {
            return false;
        }
        let to = on.local(&Curve::Circle(*a), next);
        turned = turned + turn(from, to);
        (from, s) = (to, next);
        k += 1.0;
    }
    // A point `gap` off the circle, its foot `u` past the arc's end, is within
    // `hypot(gap, u sqrt(rb (rb + gap)))` of that end.
    let left = Ivl::from(reach).square() - Ivl::from(gap).square();
    let slack =
        (Ivl::from(left.lo.max(0.0)) / (Ivl::from(rb) * (Ivl::from(rb) + Ivl::from(gap)))).sqrt();
    on.holds(first, turned, slack.lo)
}

/// Whether every point of the ellipse `a` over `t`, a short piece, is within `reach` of the circle `b`
/// over `interval`. The piece is within its sagitta of its chord (the larger semi-axis times
/// `1 - cos(sweep / 2)`); a point of the chord is no further from the chord between its ends' feet on `b`
/// than the further end is from its foot; and that chord is within `b`'s own sagitta of `b`. Their
/// sum is the bound, and what is left of `reach` may be spent past the arc's ends. `false` for a piece
/// that sweeps more than a quarter turn of either.
///
/// Every step is an enclosure ([`Arc`]), so a piece whose place is lost in rounding (an ellipse whose
/// centre and axis cancel) is not on the arc.
#[must_use]
pub fn ellipse_on_arc(
    a: &Ellipse,
    t: Extent1d,
    b: &Circle,
    interval: Extent1d,
    reach: f64,
) -> bool {
    let sweep = Ivl::from(t.max()) - Ivl::from(t.min());
    let rb = b.radius().mm();
    // (written so that a bound that is not a number refuses)
    let within = |x: f64, most: f64| x <= most;
    if !within(sweep.hi, FRAC_PI_2) || rb <= reach {
        return false;
    }
    let on = Arc { b, interval };
    let [first, last] = [t.min(), t.max()].map(|s| on.local(&Curve::Ellipse(*a), s));
    let turned = turn(first, last);
    if !within(turned.mag(), FRAC_PI_2) {
        return false;
    }
    let longer = Ivl::from(a.semi_x().mm().max(a.semi_y().mm())) * near(1.0);
    let ends = on.off(first).hi.max(on.off(last).hi);
    let gap =
        Ivl::from(ends) + sagitta(longer, sweep) + sagitta(Ivl::from(rb), Ivl::from(turned.mag()));
    let left = Ivl::from(reach) - Ivl::from(gap.hi);
    left.lo >= 0.0 && on.holds(first, turned, (left / Ivl::from(rb)).lo)
}

/// Whether every point of `a` over `t`, a short piece of any curve with a hull, is within `reach` of the
/// circle `b` over `interval`. As [`ellipse_on_arc`], with the hull's distance from the piece's chord for
/// the sagitta: a point of the piece is within that of the chord, the chord within its further end's
/// distance from `b` of the segment between its ends' feet, and that segment within `b`'s own sagitta of
/// `b`. What the sum leaves of `reach` may be spent past the arc's ends. `false` for a piece with no hull,
/// or whose ends stand more than a quarter turn apart on `b`.
///
/// The ends are read first, and a piece they already rule out is not walked. The hull is walked break by
/// break ([`Curve::walk_hull`]), charged before each and the stop asked, up to the first piece of it that
/// reaches too far. The list of a spline's knots is paid in one block before the walk, so a stop can wait for
/// that list.
///
/// # Errors
///
/// [`CurveError::Exhausted`] and [`CurveError::Stopped`], and no other.
pub fn piece_on_arc(
    a: &Curve,
    t: Extent1d,
    b: &Circle,
    interval: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let rb = b.radius().mm();
    if rb <= reach {
        return Ok(false);
    }
    let [p, q] = [t.min(), t.max()].map(|t| a.point(t));
    let on = Arc { b, interval };
    let [first, last] = [p, q].map(|p| on.place(p));
    let turned = turn(first, last);
    // (written so that a bound that is not a number refuses)
    let short = turned.mag() <= FRAC_PI_2;
    if !short {
        return Ok(false);
    }
    let far = on.off(first).hi.max(on.off(last).hi);
    let chord = Ivl::from(far) + sagitta(Ivl::from(rb), Ivl::from(turned.mag()));
    // whether the piece is on the arc if its hull goes no farther than `rho` from the chord
    let holds = |rho: f64| {
        let left = Ivl::from(reach) - Ivl::from((chord + Ivl::from(rho)).hi);
        left.lo >= 0.0 && on.holds(first, turned, (left / Ivl::from(rb)).lo)
    };
    if !holds(0.0) {
        return Ok(false);
    }
    let mut rho = 0.0_f64;
    let walked = a.walk_hull(t.min(), t.max(), budget, stop, |points, rounding| {
        let wide = if points.iter().all(|x| x.is_finite()) {
            farthest(points, rounding, p, q)
        } else {
            f64::INFINITY
        };
        if wide <= rho {
            return true;
        }
        rho = wide;
        holds(rho)
    })?;
    Ok(walked == Some(true))
}

/// How far an arc of radius `r` over `sweep`, at most half a turn, strays from its chord.
fn sagitta(r: Ivl, sweep: Ivl) -> Ivl {
    let (s, _) = (sweep * Ivl::from(0.25)).sin_cos();
    Ivl::from(2.0) * r * s.square()
}

/// `x`, a coordinate of a frame's axis, as an enclosure of that of an exact orthonormal frame the
/// stored one rounds. `x` and `z` are each within half of [`AXIS_TOLERANCE`] of unit length, and turned by
/// half of it each they are square, so `y`, their product, is within all of it and its own rounding.
fn near(x: f64) -> Ivl {
    Ivl::new(x - 2.0 * AXIS_TOLERANCE, x + 2.0 * AXIS_TOLERANCE)
}

/// `(sin t, cos t)`, each to its last place at any size of `t` (the reduction is exact), where an
/// interval's own sine gives up far from zero.
fn direction(t: f64) -> (Ivl, Ivl) {
    let (sin, cos) = fmath::sin_cos(t);
    (Ivl::checked(sin, sin), Ivl::checked(cos, cos))
}

/// The angle from the direction `p` to `q`, both in one circle's frame, the short way: all of
/// `[-pi, pi]` where they may stand opposite, or either may be on the axis.
fn turn(p: Vec3<Ivl>, q: Vec3<Ivl>) -> Ivl {
    Ivl::atan2(p.x * q.y - p.y * q.x, p.x * q.x + p.y * q.y)
}

/// An arc of a circle, and points and angles enclosed in its own frame: what is far from zero (a
/// centre, an angle's whole turns) is taken off first, and what rounding is left, the axes'
/// included, is held in the enclosure.
struct Arc<'a> {
    b: &'a Circle,
    interval: Extent1d,
}

impl Arc<'_> {
    /// The point of `curve`, a circle or an ellipse, at `t` in the circle's frame, its angle there
    /// growing with the circle's parameter; the whole line in each coordinate for any other curve.
    fn local(&self, curve: &Curve, t: f64) -> Vec3<Ivl> {
        let (frame, rx, ry): (&Frame, f64, f64) = match curve {
            Curve::Circle(c) => {
                let r = c.radius().mm();
                (c.frame(), r, r * c.sense().sign())
            }
            Curve::Ellipse(e) => (
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
            ),
            _ => return Vec3::from([Ivl::whole(); 3]),
        };
        let (sin, cos) = direction(t);
        let (x, y) = (frame.x().as_vec().map(near), frame.y().as_vec().map(near));
        self.framed(
            self.centred(frame.origin()) + x * (Ivl::from(rx) * cos) + y * (Ivl::from(ry) * sin),
        )
    }

    /// The point `p` in the circle's frame, as [`Self::local`] gives a curve's.
    fn place(&self, p: Point3) -> Vec3<Ivl> {
        self.framed(self.centred(p))
    }

    /// `p` from the circle's centre, in the world's axes.
    fn centred(&self, p: Point3) -> Vec3<Ivl> {
        p.to_vec().map(Ivl::from) - self.b.frame().origin().to_vec().map(Ivl::from)
    }

    /// `d`, from the circle's centre, in the circle's frame.
    fn framed(&self, d: Vec3<Ivl>) -> Vec3<Ivl> {
        let on = self.b.frame();
        let along = |axis: Vec3| d.dot(axis.map(near));
        Vec3::from([
            along(on.x().as_vec()),
            along(on.y().as_vec()) * Ivl::from(self.b.sense().sign()),
            along(on.z().as_vec()),
        ])
    }

    /// The distance from the circle of the point `p` ([`Self::local`]).
    fn off(&self, p: Vec3<Ivl>) -> Ivl {
        let rho = (p.x.square() + p.y.square()).sqrt();
        ((rho - Ivl::from(self.b.radius().mm())).square() + p.z.square()).sqrt()
    }

    /// Whether the angles from `first`'s on through `turned` are all proved inside the arc, an arc
    /// widened by `slack` at each end. They are read from the arc's middle, so no whole turn is
    /// counted at the size of its parameters.
    fn holds(&self, first: Vec3<Ivl>, turned: Ivl, slack: f64) -> bool {
        let (lo, hi) = (self.interval.min(), self.interval.max());
        if hi - lo >= TAU {
            return true;
        }
        let mid = self.interval.mid();
        let (sin, cos) = direction(mid);
        let at = turn(Vec3::from([cos, sin, Ivl::from(0.0)]), first);
        let slack = Ivl::from(slack);
        let before = Ivl::from(mid) - Ivl::from(lo) + slack;
        let after = Ivl::from(hi) - Ivl::from(mid) + slack;
        let least = at + Ivl::from(turned.lo.min(0.0)) + before;
        let most = after - at - Ivl::from(turned.hi.max(0.0));
        least.lo >= 0.0 && most.lo >= 0.0
    }
}

/// Whether the angle of `a`'s point about `b`'s axis is proved never to turn back over `t`: its rate's
/// sign is that of `((a - cb) x a') . zb = ra^2 (za . zb) + (a - ca) . ((zb x D) x za)`, a
/// sinusoid of `a`'s angle.
///
/// The stored axes put each coefficient off apart. That of `ra^2` is `(xa x ya) . (xb x yb)` in the stored
/// planes, and each product is off its z axis by about `31u` at most, by the length and square checks together
/// (`y` the rounded product): about `62u`. That of `ra |D|` is off by the same `31u` for `b`, and by at most
/// `32u` for `a`, whose tangent is read as `za` across the radius. Within the `128u` (8 [`AXIS_TOLERANCE`])
/// allowed of each, the rest is for the arithmetic. A sign it does not settle is no proof.
fn turns_one_way(a: &Circle, t: Extent1d, b: &Circle) -> bool {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let (ca, ra) = (a.frame().origin(), a.radius().mm());
    let d = ca - b.frame().origin();
    let m = zb.cross(d).cross(za);
    let rate = ra * ra * za.dot(zb);
    let lost = 8.0 * AXIS_TOLERANCE * ra * (ra + d.length());
    distance_range(&Curve::Circle(*a), t, ca, m)
        .is_some_and(|(lo, hi)| rate + lo > lost || rate + hi < -lost)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::{PI, TAU};

    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::tol::rounding_of_copies;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::{arc_apart, conic_range, distance_range, one_circle, one_hyperbola, same_circle};
    use crate::{Circle, Curve, Hyperbola, Parabola};

    fn circle(c: Point3, r: f64, z: Vec3) -> Circle {
        let frame = Frame::new(c, z, Vec3::X).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    }

    fn arc(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The enclosed range holds every sampled point of the arc and is the plain one to its rounding,
    /// and what it says is reached lies in it: with the turning points inside, just at an end or
    /// just past it, over more than a turn, and where a step is lost.
    #[test]
    fn a_conics_enclosed_range_holds_its_arc_and_no_more() {
        let lean = Vec3::new(0.36, 0.48, 0.8);
        let c = Curve::Circle(circle(Point3::new(3.0, -40.0, 7.0), 18.0, Vec3::Z));
        let from = Point3::new(1.0, 10.0, 20.0);
        // the angle at which the distance is most
        let top = fmath::atan2(lean.y, lean.x);
        let tiny = 1e-15;
        for (a, b) in [
            (top, top + 1.0),
            (top - tiny, top + 1.0),
            (top + tiny, top + 1.0),
            (top - 1.0, top),
            (top - PI, top),
            (top - 0.7, top + 0.7),
            (top + 0.1, top + 1.4),
            (top - 4.0, top + 2.0),
            (0.0, 20.0),
        ] {
            let t = arc(a, b);
            let got = conic_range(&c, t, from, lean).unwrap();
            let (lo, hi) = distance_range(&c, t, from, lean).unwrap();
            assert!(got.holds.lo <= lo && hi <= got.holds.hi, "{a} {b}");
            assert!(
                lo - got.holds.lo < 1e-12 && got.holds.hi - hi < 1e-12,
                "{a} {b}: {got:?} for {lo} {hi}"
            );
            for i in 0..=1000 {
                let d = (c.point(a + (b - a) * f64::from(i) / 1000.0) - from).dot(lean);
                assert!(got.holds.lo - 1e-13 <= d && d <= got.holds.hi + 1e-13);
            }
            for r in got.reached {
                assert!(got.holds.lo <= r.lo && r.hi <= got.holds.hi, "{a} {b}");
            }
        }
        // a step of 1.5 is nothing at 2^54, whose doubles stand 4 apart: the whole circle holds it
        let far = conic_range(
            &c,
            arc(1.8014398509481984e16, 1.8014398509481988e16),
            from,
            lean,
        )
        .unwrap();
        assert!(far.holds.hi - far.holds.lo > 21.0);
    }

    /// A parabola's range is its ends' and its turning point's, where that is on the piece.
    #[test]
    fn a_parabolas_range_holds_its_piece_and_no_more() {
        let at = Frame::new(Point3::new(3.0, -4.0, 7.0), Vec3::Z, Vec3::X).unwrap();
        let from = Point3::new(1.0, 1.0, 2.0);
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = Parabola::new(at, Length::from_mm(0.7), sense).unwrap();
            let c = Curve::Parabola(c);
            for n in [Vec3::new(0.36, 0.48, 0.8), Vec3::Y, Vec3::X, -Vec3::X] {
                for (a, b) in [(-2.0, 3.0), (0.5, 2.0), (-3.0, -0.2), (-0.4, 0.1)] {
                    let (lo, hi) = distance_range(&c, arc(a, b), from, n).unwrap();
                    let read = (0..=100_000)
                        .map(|i| (c.point(a + (b - a) * f64::from(i) / 100_000.0) - from).dot(n));
                    let (l, h) = read.fold((f64::MAX, f64::MIN), |r, d| (r.0.min(d), r.1.max(d)));
                    assert!(lo <= l + 1e-12 && h <= hi + 1e-12, "{n:?} {a} {b}");
                    assert!(l - lo < 1e-8 && hi - h < 1e-8, "{n:?} {a} {b}");
                }
            }
        }
    }

    /// t2's 1394Q: `d(t) = k (t^2 - t / 2)` is least at `t = 1/4`, `-k / 16`. At 1e308 twice `k` is no
    /// double, and the range was read as nothing but zero: there is none.
    #[test]
    fn a_range_whose_terms_overflow_is_none() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Parabola::new(at, Length::from_mm(1.0), Sense::Forward).unwrap();
        let c = Curve::Parabola(c);
        let read = |k: f64| {
            distance_range(
                &c,
                arc(0.0, 0.5),
                Point3::ORIGIN,
                Vec3::new(k, -k / 4.0, 0.0),
            )
        };
        for k in [1.0, 1e307] {
            let (lo, hi) = read(k).unwrap();
            assert!(
                (lo + k / 16.0).abs() <= 1e-15 * k && hi.abs() <= 1e-15 * k,
                "{k}"
            );
        }
        assert_eq!(read(1e308), None);
        // a term that is not a number is not passed over for the other end's
        let line = Curve::Line(crate::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let n = Vec3::new(1e308, 0.0, 0.0);
        assert_eq!(
            distance_range(&line, arc(0.0, 10.0), Point3::ORIGIN, n),
            None
        );
    }

    /// A range that is returned holds the arc, whatever its radius. At 1e155 (t2's 1290F)
    /// the radius is a double and its square is not: the root was read as the whole line, and the range
    /// as nothing but zero. There is none there now.
    #[test]
    fn a_conics_enclosed_range_is_none_where_the_square_is_past_the_doubles() {
        for (r, told) in [(18.0, true), (1e150, true), (1e155, false), (1e300, false)] {
            let c = Curve::Circle(circle(Point3::ORIGIN, r, Vec3::Z));
            for (a, b) in [(0.0, 1.0), (0.0, TAU + 0.1), (0.0, 20.0)] {
                let got = conic_range(&c, arc(a, b), Point3::ORIGIN, Vec3::X);
                assert_eq!(got.is_some(), told, "{r} over {a} to {b}");
                let Some(got) = got else { continue };
                for i in 0..=1000 {
                    let d = c.point(a + (b - a) * f64::from(i) / 1000.0).x;
                    let slack = 1e-14 * r;
                    assert!(
                        got.holds.lo - slack <= d && d <= got.holds.hi + slack,
                        "{r} over {a} to {b}: {d} in {got:?}"
                    );
                }
            }
        }
    }

    /// A unit circle's distance from the plane x = 0 is `cos s`. Its range is read in fixed work:
    /// on arcs with a turning point inside, over many turns, and so far from zero that
    /// `k + 1 = k` for the count `k` of half turns (t2's 1221zzTX: that count never ended).
    #[test]
    fn a_conics_range_is_bounded_work_at_any_parameter() {
        let unit = Curve::Circle(circle(Point3::ORIGIN, 1.0, Vec3::Z));
        let range = |lo: f64, hi: f64| {
            let t = Extent1d::new(lo, hi).unwrap();
            distance_range(&unit, t, Point3::ORIGIN, Vec3::X).unwrap()
        };
        let near = |got: (f64, f64), want: (f64, f64)| {
            assert!(
                (got.0 - want.0).abs() < 1e-15 && (got.1 - want.1).abs() < 1e-15,
                "{got:?} for {want:?}"
            );
        };
        let cos = fmath::cos;
        // One turning point inside, two, and none.
        near(range(3.0, 3.5), (-1.0, cos(3.5)));
        near(range(-0.5, 1.0), (cos(1.0), 1.0));
        near(range(3.0, 6.5), (-1.0, 1.0));
        near(range(0.5, 2.0), (cos(2.0), cos(0.5)));
        // Just short of a turn, a whole turn, and many.
        near(range(-0.01, TAU - 0.02), (-1.0, 1.0));
        near(range(0.0, TAU), (-1.0, 1.0));
        near(range(0.0, 1e12), (-1.0, 1.0));
        // 4 rad from 2^53 pi, rounded: from 5.180121533519488 past a whole number of turns (in
        // 60 digits), so past the top at 2 pi and short of the bottom at 3 pi.
        let far = range(28_296_951_008_113_760.0, 28_296_951_008_113_764.0);
        near(far, (-0.970_220_603_455_971_5, 1.0));
        // A plane whose normal stands at the angle atan2(0.8, 0.6) = 0.927 of the circle.
        let t = Extent1d::new(0.5, 1.5).unwrap();
        let oblique = distance_range(&unit, t, Point3::ORIGIN, Vec3::new(0.6, 0.8, 0.0));
        let end = 0.6 * cos(1.5) + 0.8 * fmath::sin(1.5);
        near(oblique.unwrap(), (end, 1.0));
    }

    /// SD283 (moved here from the boolean's stage 2 with the test it guards, PF3005): two
    /// rims that are arcs of one circle (025-flush-chord-layers-joined's radius 37, one made
    /// reversed and offset in angle) are one circle within the rounding of copies; a centre
    /// moved by 1e-9, a radius by 1e-9, a plane tilted by 1e-9 rad, a parallel plane 1e-9
    /// away, or a circle of another radius touching along a short arc, are not.
    #[test]
    fn arcs_of_one_circle_are_one_circle_and_others_are_not() {
        let o = Point3::new(0.0, 0.0, 1.2);
        let tol = rounding_of_copies(37.0).mm();
        let e = circle(o, 37.0, Vec3::Z);
        let (te, tg) = (arc(3.5, 3.86), arc(0.0, 0.35));
        // the same circle, turned about its axis: g's arc starts at angle 3.5 of e
        let turned =
            Frame::new(o, Vec3::Z, Vec3::new(fmath::cos(3.5), fmath::sin(3.5), 0.0)).unwrap();
        let g = Circle::new(turned, Length::from_mm(37.0), Sense::Forward).unwrap();
        assert!(one_circle(&e, te, &g, tg, tol));
        assert!(one_circle(&g, tg, &e, te, tol));
        // the same circle reversed
        let rev = Frame::new(o, -Vec3::Z, Vec3::X).unwrap();
        let back = Circle::new(rev, Length::from_mm(37.0), Sense::Forward).unwrap();
        assert!(one_circle(
            &e,
            te,
            &back,
            arc(2.0 * PI - 3.86, 2.0 * PI - 3.5),
            tol
        ));
        assert!(same_circle(&e, &back, tol) && same_circle(&e, &g, tol));
        let apart = [
            circle(Point3::new(1e-9, 0.0, 1.2), 37.0, Vec3::Z),
            circle(o, 37.0 + 1e-9, Vec3::Z),
            circle(o, 37.0, Vec3::new(1e-9, 0.0, 1.0)),
            circle(Point3::new(0.0, 0.0, 1.2 + 1e-9), 37.0, Vec3::Z),
            // radius 40 touching e from outside at angle 3.68 (inside: e lies within it)
            circle(
                o + Vec3::new(fmath::cos(3.68), fmath::sin(3.68), 0.0) * -3.0,
                40.0,
                Vec3::Z,
            ),
        ];
        for g in &apart {
            assert!(!one_circle(&e, te, g, te, tol), "{g:?}");
            assert!(!one_circle(g, te, &e, te, tol), "{g:?}");
            assert!(!same_circle(&e, g, tol), "{g:?}");
        }
    }

    /// PF3005's rims: a rod's end circle and a thread's start rim, radius 0.4 in one plane,
    /// the rod moved by `d` across or along: one circle exactly while `d` is within the reach
    /// (the farthest point of either is `d` off the other, to rounding), whichever way it moved.
    #[test]
    fn coplanar_rims_moved_by_d_are_one_circle_within_d() {
        let (o, r) = (Point3::new(5.5, 0.5, 0.0), 0.4);
        let rim = circle(o, r, Vec3::Z);
        for d in [1e-13, 1e-11, 1e-9, 1e-7, 3e-6] {
            for dir in [Vec3::X, Vec3::Y, Vec3::new(-0.6, 0.8, 0.0)] {
                let rod = circle(o + dir * d, r, Vec3::Z);
                // the move as written at 5.5 is `d` to within a unit there (9e-16)
                assert!(same_circle(&rim, &rod, d * 1.05), "{d} {dir:?}");
                assert!(!same_circle(&rim, &rod, d * 0.95), "{d} {dir:?}");
            }
        }
    }

    /// The distance of `p` from the circle `b`: `hypot(h, rho - rb)`, `h` its height off
    /// `b`'s plane and `rho` its distance from `b`'s axis.
    fn off_circle(p: Point3, b: &Circle) -> f64 {
        let v = p - b.frame().origin();
        let h = v.dot(b.frame().z().as_vec());
        let rho = (v - b.frame().z().as_vec() * h).length();
        fmath::hypot(h, rho - b.radius().mm())
    }

    /// The least of [`off_circle`] over 4001 points of `a` on `t`: at or above the true least.
    fn sampled(a: &Circle, t: Extent1d, b: &Circle) -> f64 {
        (0..=4000)
            .map(|k| {
                let s = t.min() + (t.max() - t.min()) * f64::from(k) / 4000.0;
                off_circle(a.point(s), b)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// PF2921: [`arc_apart`] never exceeds the least distance of a piece of one circle from
    /// another, over coplanar circles inside, outside and crossing each other (moved by 1e-5
    /// to 0.5), parallel planes 1e-6 to 0.1 apart and tilted planes, pieces 1e-4 to 2 rad long
    /// all round (to the rounding of the sampled distance itself, a few units of the radius);
    /// and where the piece crosses the other circle it is 0.
    #[test]
    fn arc_apart_is_a_lower_bound_on_the_distance() {
        let (o, r) = (Point3::new(0.3, -0.2, -3.0), 1.5);
        let hole = circle(o, r, Vec3::Z);
        let mut others = Vec::new();
        for d in [1e-5, 1.9e-5, 1e-3, 0.5] {
            for dir in [Vec3::X, Vec3::new(-0.6, 0.8, 0.0)] {
                for dr in [-2.0 * d, -0.5 * d, 0.0, 0.5 * d, 2.0 * d] {
                    others.push(circle(o + dir * d, r + dr, Vec3::Z));
                }
            }
        }
        for h in [1e-6, 1e-3, 0.1] {
            others.push(circle(o + Vec3::Z * h, r, Vec3::Z));
            others.push(circle(o + Vec3::new(1e-4, 0.0, -h), r - 1e-4, Vec3::Z));
        }
        for tilt in [1e-6, 1e-3, 0.3] {
            others.push(circle(o, r, Vec3::new(tilt, 0.0, 1.0)));
            others.push(circle(
                o + Vec3::Y * 2e-5,
                0.9 * r,
                Vec3::new(0.0, tilt, 1.0),
            ));
        }
        for g in &others {
            for len in [1e-4, 0.02, 0.5, 2.0] {
                let mut lo = 0.0;
                while lo < 2.0 * PI {
                    let t = arc(lo, lo + len);
                    let truth = sampled(g, t, &hole);
                    let bound = arc_apart(g, t, &hole);
                    // The sampled distance is itself rounded, by a few units of `r`.
                    assert!(
                        bound >= 0.0 && bound <= truth + 4.0 * f64::EPSILON * r,
                        "{g:?} {t:?}: {bound} > {truth}"
                    );
                    lo += 0.37;
                }
            }
        }
        // A piece through both of two crossing circles' meeting points reads 0.
        let moved = circle(o + Vec3::X * 1.9e-5, r, Vec3::Z);
        assert!(arc_apart(&moved, arc(0.0, 2.0 * PI), &hole) <= 0.0);
    }

    /// PF2921's crevice: a shank's section 1.9e-5 off its hole's rim (radius 1.5, one plane).
    /// On every piece 0.02 rad long the bound is within 1e-3 (or 1e-9 where it meets the rim) of the least distance (the
    /// pieces' boxes reach across the rim, so they bound nothing), so a piece standing more
    /// than the allowance (1.0136e-5) off the rim is decided by it.
    #[test]
    fn arc_apart_reads_a_crevice_s_width_closely() {
        let (o, r, d) = (Point3::new(0.0, 0.0, -3.0), 1.5, 1.9e-5);
        let hole = circle(o, r, Vec3::Z);
        let shank = circle(o + Vec3::new(0.0, -d, 0.0), r, Vec3::Z);
        let mut decided = 0;
        let mut lo = 0.0;
        while lo + 0.02 < 2.0 * PI {
            let t = arc(lo, lo + 0.02);
            let (truth, bound) = (sampled(&shank, t, &hole), arc_apart(&shank, t, &hole));
            assert!(
                bound <= truth + 4.0 * f64::EPSILON * r && bound >= truth * (1.0 - 1e-3) - 1e-9,
                "{t:?}: {bound} {truth}"
            );
            decided += usize::from(bound > 1.0136e-5);
            lo += 0.02;
        }
        // The gap, about `d |sin|` from the line of centres, passes the allowance over all
        // but about 4 asin(0.53) of the turn (about 200 of the 314 pieces).
        assert!(decided > 150, "{decided}");
    }

    /// The outline of an upright flat on a cone, `x = 100 cosh t`, `y = 50 sinh t`, is itself on
    /// a frame turned over, whichever way either runs; not moved, turned or resized by 1e-6.
    #[test]
    fn a_hyperbola_is_one_with_itself_turned_over_and_with_no_other() {
        let reach = 1e-9;
        let t = Extent1d::new(-1.3, 0.2).unwrap();
        let make = |o: [f64; 3], z: Vec3, x: Vec3, semis: [f64; 2], sense: Sense| {
            let frame = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
            let [a, b] = semis.map(Length::from_mm);
            Hyperbola::new(frame, a, b, sense).unwrap()
        };
        let (o, y, down) = ([0.0, 50.0, 200.0], Vec3::Y, -Vec3::Z);
        let a = make(o, y, down, [100.0, 50.0], Sense::Forward);
        let one = |b: &Hyperbola| {
            let both = [
                one_hyperbola(&a, t, b, t, reach),
                one_hyperbola(b, t, &a, t, reach),
            ];
            assert_eq!(both[0], both[1]);
            both[0]
        };
        for (z, sense) in [
            (y, Sense::Forward),
            (y, Sense::Reversed),
            (-y, Sense::Forward),
            (-y, Sense::Reversed),
        ] {
            assert!(
                one(&make(o, z, down, [100.0, 50.0], sense)),
                "{z:?} {sense:?}"
            );
        }
        let off = 1e-6;
        let tilted = down + Vec3::X * off;
        for (what, b) in [
            (
                "moved",
                make([off, 50.0, 200.0], y, down, [100.0, 50.0], Sense::Forward),
            ),
            ("turned", make(o, y, tilted, [100.0, 50.0], Sense::Forward)),
            (
                "longer",
                make(o, y, down, [100.0 + off, 50.0], Sense::Forward),
            ),
            (
                "wider",
                make(o, y, down, [100.0, 50.0 + off], Sense::Forward),
            ),
            (
                "the other branch",
                make(o, y, -down, [100.0, 50.0], Sense::Forward),
            ),
        ] {
            assert!(!one(&b), "{what}");
        }
    }
}
