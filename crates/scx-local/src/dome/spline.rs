// Written for solidcorex. Apache-2.0.
//! The B-spline work the dome needs, on `scx_nurbs::NurbsCurve<3>`: homogeneous points, the
//! exact NURBS form of an edge curve, an affine change of parameter, Bezier spans, and the
//! join of pieces into one curve.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

/// A homogeneous control point: its weighted coordinates and its weight.
pub(super) type Hom = ([f64; 3], f64);

/// Why a curve has no form here.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum FormFault {
    /// The knots or points were refused.
    Nurbs(NurbsError),
    /// A parabola, a hyperbola or another kind with no form here.
    Kind,
    /// An unclamped B-spline, which has no Bezier spans to read.
    Unclamped,
    /// The interval does not lie in the curve's domain.
    Interval,
}

impl From<NurbsError> for FormFault {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// The weighted control points of a curve, weight 1 for a non-rational one.
pub(super) fn homogeneous(c: &NurbsCurve<3>) -> Vec<Hom> {
    match (c.weighted_points(), c.weights()) {
        (Some(weighted), Some(weights)) => weighted
            .iter()
            .zip(weights)
            .map(|(&p, &w)| (p, w))
            .collect(),
        _ => c.points().iter().map(|&p| (p, 1.0)).collect(),
    }
}

/// The Cartesian control points of a curve with their weights.
pub(super) fn cartesian(c: &NurbsCurve<3>) -> Vec<([f64; 3], f64)> {
    let weights = c.weights();
    c.points()
        .iter()
        .enumerate()
        .map(|(i, &p)| (p, weights.and_then(|w| w.get(i)).copied().unwrap_or(1.0)))
        .collect()
}

/// The curve of `degree`, `knots` and homogeneous `points`.
pub(super) fn from_homogeneous(
    degree: usize,
    knots: Vec<f64>,
    points: &[Hom],
) -> Result<NurbsCurve<3>, NurbsError> {
    let kv = KnotVector::new(degree, knots)?;
    let weighted = points.iter().map(|&(p, _)| p).collect();
    let weights = points.iter().map(|&(_, w)| w).collect();
    NurbsCurve::from_homogeneous(kv, weighted, weights)
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at its
/// ends and at the break of each arc: a line's degree-1 form; a circle's or ellipse's
/// rational quadratic arcs, each at most a quarter turn of the angle, end weights 1; a
/// B-spline restricted to the interval.
pub(super) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (interval.min(), interval.max());
    let (centre, conic) = match curve {
        Curve::Line(_) => {
            let k = KnotVector::new(1, vec![t0, t0, t1, t1])?;
            let points = vec![curve.point(t0).to_array(), curve.point(t1).to_array()];
            return Ok(NurbsCurve::new(k, points, None)?);
        }
        Curve::Nurbs(_) => {
            return match curve.restrict(interval) {
                Ok(Curve::Nurbs(n)) => {
                    let n: NurbsCurve<3> = Arc::unwrap_or_clone(n);
                    if n.knot_vector().is_clamped() {
                        Ok(n)
                    } else {
                        Err(FormFault::Unclamped)
                    }
                }
                _ => Err(FormFault::Interval),
            };
        }
        Curve::Circle(c) => (c.frame().origin(), true),
        Curve::Ellipse(e) => (e.frame().origin(), true),
        _ => (Point3::ORIGIN, false),
    };
    if !conic {
        return Err(FormFault::Kind);
    }
    let quarter = core::f64::consts::FRAC_PI_2;
    let span = t1 - t0;
    let pieces = ((span / quarter).ceil() as usize).max(1);
    let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
    let half = 0.5 * span / pieces as f64;
    let w = fmath::cos(half);
    let mut knots = vec![t0, t0, t0];
    let mut points: Vec<Hom> = Vec::with_capacity(2 * pieces + 1);
    let pa = curve.point(t0).to_array();
    points.push((pa, 1.0));
    for k in 0..pieces {
        let (a, b) = (at(k), at(k + 1));
        let mid = curve.point(0.5 * (a + b));
        // the corner of the tangents at the arc's ends: on the ray from the centre through
        // the arc's middle, `1 / cos(half)` times as far
        let corner = centre + (mid - centre) * (1.0 / w);
        let pb = curve.point(b);
        points.push((weigh(corner.to_array(), w), w));
        points.push((pb.to_array(), 1.0));
        if k + 1 < pieces {
            knots.extend([b, b]);
        }
    }
    knots.extend([t1, t1, t1]);
    Ok(from_homogeneous(2, knots, &points)?)
}

fn weigh(p: [f64; 3], w: f64) -> [f64; 3] {
    p.map(|x| x * w)
}

/// `c` with its parameter replaced by `scale * t + shift`; a negative `scale` runs the
/// curve the other way.
pub(super) fn affine(
    c: &NurbsCurve<3>,
    scale: f64,
    shift: f64,
) -> Result<NurbsCurve<3>, NurbsError> {
    let mut knots: Vec<f64> = c.knots().iter().map(|&k| scale * k + shift).collect();
    let mut points = homogeneous(c);
    if scale < 0.0 {
        knots.reverse();
        points.reverse();
    }
    from_homogeneous(c.degree(), knots, &points)
}

/// The unit tangent of `c` at its start (`end` false) or end, `None` where it vanishes.
pub(super) fn end_tangent(c: &NurbsCurve<3>, end: bool) -> Option<[f64; 3]> {
    let (u, side) = if end {
        (c.domain().max(), Approach::Below)
    } else {
        (c.domain().min(), Approach::Above)
    };
    let [_, d] = c.derivs::<2>(u, side).ok()?;
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    (len > 0.0 && len.is_finite()).then(|| d.map(|x| x / len))
}

/// The pieces joined into one curve, in order. Each keeps its own parameter range, and the
/// ranges must abut: piece `i` ends where piece `i + 1` begins. Degrees are raised to the
/// largest. The joints are knots of multiplicity `degree`, so the curve is C0 there. Two pieces
/// share the point at their joint, so each later piece's weighted points are scaled to give it the
/// weight the piece before ends with (the pin's `join_pieces`, #35646): the same piece, point for
/// point, to rounding ([`Scale`]).
pub(super) fn join(pieces: &[NurbsCurve<3>]) -> Result<NurbsCurve<3>, JoinFault> {
    let degree = pieces.iter().map(NurbsCurve::degree).max().unwrap_or(1);
    let mut raised = Vec::with_capacity(pieces.len());
    for p in pieces {
        raised.push(if p.degree() < degree {
            p.elevate(degree - p.degree())?
        } else {
            p.clone()
        });
    }
    let count = raised.len();
    let mut knots: Vec<f64> = Vec::new();
    let mut points: Vec<Hom> = Vec::new();
    for (i, piece) in raised.iter().enumerate() {
        let full = piece.knots();
        let first = if i == 0 { 0 } else { degree + 1 };
        let end = if i + 1 == count {
            full.len()
        } else {
            full.len().saturating_sub(1)
        };
        knots.extend_from_slice(full.get(first..end).unwrap_or(&[]));
        let own = homogeneous(piece);
        let scale = match (points.last(), own.first()) {
            (Some(end), Some(start)) if end.1 != start.1 => Scale::between(start.1, end.1),
            _ => {
                points.extend(own.into_iter().skip(usize::from(i != 0)));
                continue;
            }
        };
        for ([x, y, z], w) in own.into_iter().skip(1) {
            let (Some(x), Some(y), Some(z), Some(w)) =
                (scale.of(x), scale.of(y), scale.of(z), scale.of(w))
            else {
                return Err(JoinFault::Range { piece: i });
            };
            points.push(([x, y, z], w));
        }
    }
    Ok(from_homogeneous(degree, knots, &points)?)
}

/// Why pieces do not join.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum JoinFault {
    /// The knots or points were refused.
    Nurbs(NurbsError),
    /// Scaled to the piece before it, this piece has a weight or a weighted coordinate that no
    /// normal double holds.
    Range {
        /// Its place in the pieces.
        piece: usize,
    },
}

impl From<NurbsError> for JoinFault {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// The factor `ratio * 2^power`, its power of two kept apart: the quotient of two weights can lie
/// past the doubles, or round among the subnormal ones, where its products with the weights of a
/// piece do not.
struct Scale {
    /// In `(1/2, 2)`.
    ratio: f64,
    power: i64,
}

impl Scale {
    /// The factor that takes the weight `from` to the weight `to`, both positive and finite.
    fn between(from: f64, to: f64) -> Self {
        let ((f, ef), (t, et)) = (split(from), split(to));
        Self {
            ratio: t / f,
            power: et - ef,
        }
    }

    /// `x` times the factor, rounded as if the exponent had no bounds; `None` where the result is
    /// neither zero nor a normal double.
    fn of(&self, x: f64) -> Option<f64> {
        if x == 0.0 {
            return Some(x);
        }
        let (m, e) = split(x);
        let (m, up) = split(m * self.ratio);
        let power = e + up + self.power;
        let biased = u64::try_from(power + 1023)
            .ok()
            .filter(|b| (1..=2046).contains(b))?;
        Some(m * f64::from_bits(biased << 52))
    }
}

/// `x`, finite and not zero, as `m * 2^e` with `|m|` in `[1, 2)`, exactly.
fn split(x: f64) -> (f64, i64) {
    const EXPONENT: u64 = 0x7ff << 52;
    // A subnormal number times 2^54 is normal, with the same digits.
    let (bits, low) = if x.is_subnormal() {
        ((x * 18_014_398_509_481_984.0).to_bits(), 54)
    } else {
        (x.to_bits(), 0)
    };
    let e = ((bits & EXPONENT) >> 52).cast_signed() - 1023 - low;
    (f64::from_bits((bits & !EXPONENT) | (1023 << 52)), e)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// A piece of weighted points over `[from, from + 1]`.
    fn piece(points: &[([f64; 3], f64)], from: f64) -> NurbsCurve<3> {
        let degree = points.len() - 1;
        let mut knots = vec![from; degree + 1];
        knots.extend(vec![from + 1.0; degree + 1]);
        let homogeneous: Vec<Hom> = points.iter().map(|&(p, w)| (weigh(p, w), w)).collect();
        from_homogeneous(degree, knots, &homogeneous).unwrap()
    }

    /// The pin's `join_pieces_preserves_geometry_when_adjacent_endpoint_weights_differ` (#35633,
    /// #35646): an eighth of a circle out of a quarter's net, whose end weight is
    /// `(1 + cos 45°) / 2`, then a line of weights 1, then a conic from weight 2.5 to 0.75. The
    /// joined curve is each piece over its own range.
    #[test]
    fn pieces_of_unequal_end_weights_join_as_they_are() {
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let end = 0.5 + 0.5 * half;
        // The quarter's net cut at its middle (de Casteljau).
        let arc = [
            ([1.0, 0.0, 0.0], 1.0),
            ([1.0, half / (1.0 + half), 0.0], end),
            ([half, half, 0.0], end),
        ];
        let line = [
            ([half, half, 0.0], 1.0),
            ([half - 1.0, half + 1.0, 0.0], 1.0),
        ];
        let conic = [
            ([half - 1.0, half + 1.0, 0.0], 2.5),
            ([half - 2.0, half + 1.5, 0.0], 1.25),
            ([half - 3.0, half + 1.2, 0.0], 0.75),
        ];
        let pieces = [piece(&arc, 0.0), piece(&line, 1.0), piece(&conic, 2.0)];
        let joined = join(&pieces).unwrap();
        for (i, p) in (0_u32..).zip(&pieces) {
            for s in 0..=20 {
                let t = f64::from(i) + f64::from(s) / 20.0;
                let side = if s == 20 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let ([a], [b]) = (
                    joined.derivs::<1>(t, side).unwrap(),
                    p.derivs::<1>(t, side).unwrap(),
                );
                let off = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
                assert!(off < 1e-12, "piece {i} at {t}: {a:?} against {b:?}");
            }
        }
    }

    fn power_of_two(n: i64) -> f64 {
        f64::from_bits(u64::try_from(1023 + n).unwrap() << 52)
    }

    /// Two parabolas that meet at the origin, one of weights `first`, one of weights `second`.
    fn two_parabolas(first: [f64; 3], second: [f64; 3]) -> [NurbsCurve<3>; 2] {
        let a = [[-2.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0; 3]];
        let b = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
        let net = |p: [[f64; 3]; 3], w: [f64; 3]| [(p[0], w[0]), (p[1], w[1]), (p[2], w[2])];
        [piece(&net(a, first), 0.0), piece(&net(b, second), 1.0)]
    }

    /// Weights whose quotient is past the doubles, either way, where every weight of the joined
    /// curve is a normal double: `2^-500` before `3 * 2^573`, whose quotient `(2/3) 2^-1074`
    /// rounds to `2^-1074` and bent the second piece's middle to (9/11, 3/11), and the reverse,
    /// whose quotient is infinite.
    #[test]
    fn weights_far_apart_join_as_they_are() {
        let (low, high) = (power_of_two(-500), 3.0 * power_of_two(573));
        for (first, second) in [(low, high), (high, low)] {
            let joined = join(&two_parabolas([first; 3], [second; 3])).unwrap();
            for (t, want) in [(0.5, [-1.0, 0.0]), (1.5, [0.75, 0.25]), (2.0, [1.0, 1.0])] {
                let [p] = joined.derivs::<1>(t, Approach::Below).unwrap();
                let off = (p[0] - want[0]).abs().max((p[1] - want[1]).abs());
                assert!(off < 1e-15, "{first:e} then {second:e} at {t}: {p:?}");
            }
            let weights = joined.weights().unwrap();
            assert!(weights.iter().all(|w| (w / first - 1.0).abs() < 1e-15));
        }
    }

    /// A second piece whose own weights fall or rise by `2^600` after a first at `2^-500` or
    /// `2^500`: one curve would need `2^-1100` or `2^1100`.
    #[test]
    fn weights_no_double_holds_are_refused() {
        for sign in [-1, 1] {
            let (end, far) = (power_of_two(500 * sign), power_of_two(600 * sign));
            let pieces = two_parabolas([end; 3], [1.0, 1.0, far]);
            assert_eq!(join(&pieces), Err(JoinFault::Range { piece: 1 }), "{sign}");
        }
    }

    /// The parts of a factor give back the plain product where that is a normal double.
    #[test]
    fn a_factor_in_two_parts_is_the_plain_product() {
        let tiny = f64::from_bits(3);
        assert_eq!(split(tiny), (1.5, -1073));
        assert_eq!(split(-0.75), (-1.5, -1));
        for (from, to) in [(1.0, 0.75), (2.5, 0.853), (0.3, 7.0)] {
            let scale = Scale::between(from, to);
            for x in [1.0, -3.7, 1e-9, 12345.678, from] {
                assert_eq!(scale.of(x), Some(x * (to / from)), "{x} by {to} / {from}");
            }
        }
        assert_eq!(Scale::between(1.0, 0.5).of(f64::MIN_POSITIVE), None);
        assert_eq!(Scale::between(0.5, 1.0).of(f64::MAX), None);
    }
}
