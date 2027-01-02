// Written for solidcorex. Apache-2.0.
//! Whether the curve of a turned or extruded wall is a conic, which goes on past its end as itself.
//!
//! A circle and an ellipse are held as such. A parabola and a hyperbola have no kind of their own there and are held as
//! splines, and so is an ellipse turned over more than a quarter of it, in several pieces. A spline is a conic where each of
//! its pieces is of the second degree, raised or not, and lies on the conic of the longest one. What is above that degree, or
//! off that conic, is the rounding of its controls and no more: a curve that is only near a conic is a free curve.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier_net::{H, Hb, spans};
use scx_surface::{Definition, Generator, Procedural};

/// The places at which a curve run on is compared with its conic, past each end.
const PLACES: u32 = 64;

/// How far a piece may be off the conic of another, as a part of the largest coordinate: some ten thousand roundings, for
/// a piece short beside the whole conic.
const ROUNDING: f64 = 1e-11;

/// The conic a wall is turned from or extruded on.
#[derive(Clone, Copy)]
pub(super) struct Conic {
    /// The first and the last piece of a spline that is one; `None` for a circle or an ellipse held as such.
    ends: Option<[Piece; 2]>,
}

/// A curve of the second degree, `(x, y, z) / w` of the sum of `c[k] s^k`, `s = (t - from) / length`, for the parameters
/// of one piece of a spline.
#[derive(Clone, Copy)]
struct Piece {
    from: f64,
    length: f64,
    c: [H; 3],
}

impl Conic {
    /// The conic of `p`; `None` for a wall on a line or a free curve, or of another kind.
    pub(super) fn of(p: &Procedural) -> Option<Self> {
        let generator = match p.definition() {
            Definition::Revolution(r) => r.generator(),
            Definition::Extrusion(e) => e.generator(),
            _ => return None,
        };
        match generator {
            Generator::Conic { .. } => Some(Self { ends: None }),
            Generator::Nurbs(n) => Self::of_spline(&n),
            _ => None,
        }
    }

    /// The conic all of `n` lies on.
    fn of_spline(n: &NurbsCurve<3>) -> Option<Self> {
        let weight = |i: usize| n.weights().and_then(|w| w.get(i).copied()).unwrap_or(1.0);
        let controls: Vec<Hb> = (n.points().iter().enumerate())
            .map(|(i, &[x, y, z])| {
                let w = weight(i);
                ([x * w, y * w, z * w, w], [0.0; 4])
            })
            .collect();
        let far = n.points().iter().flatten();
        let far = far.fold(0.0_f64, |m, x| m.max(x.abs()));
        let pieces: Vec<Piece> = spans(n.knot_vector().knots(), n.degree(), &controls)
            .into_iter()
            .map(|(a, b, q)| Piece::of((a, b), q.into_iter().map(|q| q.0).collect()))
            .collect::<Option<_>>()?;
        // the longest one tells its conic best: the rounding of a short one grows toward the far side
        let whole = (pieces.iter()).max_by(|a, b| a.across().total_cmp(&b.across()))?;
        // five points of a conic tell it from every other one
        let on = |piece: &Piece| {
            [0.0, 0.25, 0.5, 0.75, 1.0].iter().all(|s| {
                let at = piece.point(piece.from + s * piece.length);
                whole.off(at) <= ROUNDING * far
            })
        };
        if !pieces.iter().all(on) {
            return None;
        }
        Some(Self {
            ends: Some([*pieces.first()?, *pieces.last()?]),
        })
    }

    /// Whether the curve of `p`, this conic's wall run on, is the conic where it was run on, to a part of `zone`.
    pub(super) fn holds(&self, p: &Procedural, zone: f64) -> bool {
        let Some([first, last]) = &self.ends else {
            return true;
        };
        let curve = match p.definition() {
            Definition::Revolution(r) => r.generator_nurbs(),
            Definition::Extrusion(e) => e.generator_nurbs(),
            _ => None,
        };
        curve.is_some_and(|c| {
            let over = c.domain();
            let c = Curve::Nurbs(Arc::new(c));
            let ends = [
                (over.min(), first.from, first),
                (last.from + last.length, over.max(), last),
            ];
            ends.iter().all(|&(a, b, piece)| {
                (0..=PLACES).all(|i| {
                    let t = a + (b - a) * f64::from(i) / f64::from(PLACES);
                    // (a place that is not finite is not within it)
                    c.point(t).distance(piece.point(t)) <= zone / 16.0
                })
            })
        })
    }
}

impl Piece {
    /// The piece over `[a, b]` with the Bezier controls `row`, where it is of the second degree and no straight line.
    fn of((a, b): (f64, f64), mut row: Vec<H>) -> Option<Self> {
        let degree = row.len().checked_sub(1)?;
        if degree < 2 {
            return None;
        }
        let most = |some: core::ops::Range<usize>| {
            let all = (row.iter()).flat_map(|q| q.iter().take(some.end).skip(some.start));
            all.fold(0.0_f64, |m, x| m.max(x.abs()))
        };
        let (far, heavy) = (most(0..3), most(3..4));
        // the forward differences at the start; those above the second are 0 but for the rounding of the controls
        let mut c = [[0.0; 4]; 3];
        let (mut choose, mut grows) = (1.0, 1.0);
        for k in 0..=degree {
            let &[x, y, z, w] = row.first()?;
            if let Some(c) = c.get_mut(k) {
                *c = [x, y, z, w].map(|v| v * choose);
            } else {
                let off = 4.0 * f64::EPSILON * grows;
                if [x, y, z].iter().any(|v| v.abs() > off * far) || w.abs() > off * heavy {
                    return None;
                }
            }
            choose *= (degree - k) as f64 / (k + 1) as f64;
            grows *= 2.0;
            row = (row.iter().zip(row.iter().skip(1)))
                .map(|(a, b)| sum([(-1.0, a), (1.0, b), (0.0, b)]))
                .collect();
        }
        let found = Self {
            from: a,
            length: b - a,
            c,
        };
        let [p, m, q] = [0.0, 0.5, 1.0].map(|s| found.point(a + s * found.length));
        let (u, v) = (m - p, q - p);
        // a line run over unevenly turns back on itself where the curve it is does not
        let bent = u.cross(v).length() > 1e-9 * (u.dot(u) + v.dot(v));
        bent.then_some(found)
    }

    /// The point at the parameter `t`.
    fn point(&self, t: f64) -> Point3 {
        let s = (t - self.from) / self.length;
        let [a, b, c] = &self.c;
        place(&sum([(1.0, a), (s, b), (s * s, c)]))
    }

    /// How far apart its two ends are.
    fn across(&self) -> f64 {
        (self.point(self.from + self.length) - self.point(self.from)).length()
    }

    /// How far `p` is from the place of this piece's whole conic that it would be, were it on it.
    ///
    /// The conic is `u^2 Q0 + 2 u v Q1 + v^2 Q2` for its controls `Q` and every `u : v`. A point `a Q0 + b Q1 + g Q2` of its
    /// plane is on it where `b^2 = 4 a g`, and then `u : v` is `2 a + b : b + 2 g`.
    fn off(&self, p: Point3) -> f64 {
        let [a, b, c] = &self.c;
        let q = [
            *a,
            sum([(1.0, a), (0.5, b), (0.0, c)]),
            sum([(1.0, a), (1.0, b), (1.0, c)]),
        ];
        let [x, y, z] = [0, 1, 2].map(|i| q.get(i).map_or(Point3::ORIGIN, place));
        let n = (y - x).cross(z - x);
        let share = |a: Point3, b: Point3| (a - p).cross(b - p).dot(n);
        let [q0, q1, q2] = &q;
        let (a, b, g) = (
            share(y, z) / weight(q0),
            share(z, x) / weight(q1),
            share(x, y) / weight(q2),
        );
        let (u, v) = (2.0 * a + b, b + 2.0 * g);
        let most = u.abs().max(v.abs());
        let (u, v) = (u / most, v / most);
        place(&sum([(u * u, q0), (2.0 * u * v, q1), (v * v, q2)])).distance(p)
    }
}

/// The sum of three homogeneous points, each so many times.
fn sum(of: [(f64, &H); 3]) -> H {
    of.iter()
        .fold([0.0; 4], |[x, y, z, w], &(k, &[a, b, c, d])| {
            [x + k * a, y + k * b, z + k * c, w + k * d]
        })
}

/// The weight of a homogeneous point.
const fn weight(&[_, _, _, w]: &H) -> f64 {
    w
}

/// The place of a homogeneous point.
fn place(&[x, y, z, w]: &H) -> Point3 {
    Point3::new(x / w, y / w, z / w)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath::{cos, sin};
    use scx_nurbs::KnotVector;

    use super::*;

    /// The spline of one piece with the controls `pts` and the weights `w`.
    fn one(pts: &[[f64; 3]], w: Option<&[f64]>) -> NurbsCurve<3> {
        let knots = [vec![2.0; pts.len()], vec![5.0; pts.len()]].concat();
        let knots = KnotVector::new(pts.len() - 1, knots).unwrap();
        NurbsCurve::new(knots, pts.to_vec(), w.map(<[f64]>::to_vec)).unwrap()
    }

    /// `pts` one degree higher, the same curve but for rounding.
    fn raised(pts: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let n = pts.len() as f64;
        (0..=pts.len())
            .map(|i| {
                let k = i as f64 / n;
                let (a, b) = (pts[i.max(1) - 1], pts[i.min(pts.len() - 1)]);
                [0, 1, 2].map(|j| k * a[j] + (1.0 - k) * b[j])
            })
            .collect()
    }

    /// A parabola is one at any degree it is held in, and a hyperbola by its weight; each gives its own points back.
    #[test]
    fn a_spline_of_the_second_degree_is_a_conic() {
        let flat = [[103.1, 7.3, 0.1], [99.7, 11.9, 0.2], [91.3, 13.7, 0.7]];
        let third = raised(&flat);
        let fifth = raised(&raised(&third));
        let hyperbola = one(&flat, Some(&[1.0, 1.7, 1.0]));
        for c in [
            one(&flat, None),
            one(&third, None),
            one(&fifth, None),
            hyperbola,
        ] {
            let [found, _] = Conic::of_spline(&c).unwrap().ends.unwrap();
            let c = Curve::Nurbs(Arc::new(c));
            for t in [2.0, 2.9, 4.1, 5.0] {
                assert!(found.point(t).distance(c.point(t)) < 1e-12);
            }
        }
    }

    /// A cubic a ten-millionth off a parabola is a free curve, and so are a straight line and two parabolas that meet.
    #[test]
    fn a_curve_near_a_conic_is_none() {
        let flat = [[103.1, 7.3, 0.1], [99.7, 11.9, 0.2], [91.3, 13.7, 0.7]];
        let mut near = raised(&flat);
        near[1][0] += 1e-7;
        assert!(Conic::of_spline(&one(&near, None)).is_none());
        let line = [[1.0, 2.0, 0.0], [2.0, 3.0, 0.0], [5.0, 6.0, 0.0]];
        assert!(Conic::of_spline(&one(&line, None)).is_none());
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let [a, b, c] = flat;
        let two = NurbsCurve::new(knots, vec![a, b, c, [80.0, 12.0, 1.0]], None).unwrap();
        assert!(Conic::of_spline(&two).is_none());
    }

    /// An ellipse in three pieces of 50 degrees, leaned and far from the origin, is one; with a control of the last piece a
    /// ten-millionth off it is none.
    #[test]
    fn an_ellipse_in_pieces_is_a_conic() {
        let step = 50.0_f64.to_radians();
        let mut pts = Vec::new();
        let mut w = Vec::new();
        for i in 0..7 {
            let (mid, t) = (i % 2 == 1, 0.5 * step * f64::from(i));
            let scale = if mid { 1.0 / cos(0.5 * step) } else { 1.0 };
            let (x, y) = (70.0 * scale * cos(t), 30.0 * scale * sin(t));
            pts.push([800.0 + 0.6 * x, 300.0 + 0.8 * x, y - 40.0]);
            w.push(if mid { cos(0.5 * step) } else { 1.0 });
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let made = |pts: &Vec<[f64; 3]>| {
            let knots = KnotVector::new(2, knots.clone()).unwrap();
            NurbsCurve::new(knots, pts.clone(), Some(w.clone())).unwrap()
        };
        assert!(Conic::of_spline(&made(&pts)).is_some());
        pts[5][2] += 1e-7;
        assert!(Conic::of_spline(&made(&pts)).is_none());

        // and where the first piece is a thousandth of the other, which is 100 degrees
        let (short, long) = (0.1_f64.to_radians(), 100.0_f64.to_radians());
        let turns = [0.0, 0.5 * short, short, short + 0.5 * long, short + long];
        let (a, b) = (1.0 / cos(0.5 * short), 1.0 / cos(0.5 * long));
        let pts = turns.iter().zip([1.0, a, 1.0, b, 1.0]);
        let pts: Vec<_> = pts
            .map(|(&t, k)| [800.0 + 70.0 * k * cos(t), 300.0 + 30.0 * k * sin(t), 0.0])
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let w = vec![1.0, 1.0 / a, 1.0, 1.0 / b, 1.0];
        let two = NurbsCurve::new(knots, pts, Some(w)).unwrap();
        assert!(Conic::of_spline(&two).is_some());
    }
}
