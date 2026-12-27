// Written for solidcorex. Apache-2.0.
//! Which pairs of points are proved to be equally far apart.
//!
//! A search takes two shapes that lie level but for the rounding of their coordinates for level,
//! and lists every pair that may be nearest. The rate of the gap is that of the pairs that are, and
//! one pair 1e-13 nearer than the others is nearest alone. So a tie counts only where the stored
//! numbers prove it: by the exact sign of a dot product, or by differences without a rounding.

use core::cmp::Ordering;

use scx_curve::Curve;
use scx_num::eft::two_sum;
use scx_num::interval::Ivl;
use scx_num::predicates::dot_sign;
use scx_num::vector3d::{Point3, Vec3};

use super::section::Shared;
use super::shape::Shape;

/// What is proved of the distances of the pairs of one find.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Tie {
    /// Nothing: any one of them may be the nearest alone.
    Loose,
    /// They are equal.
    Level,
    /// They are all exactly this.
    Gap(f64),
}

impl Tie {
    /// Of the pairs over an area, two shapes that keep one distance.
    pub(super) fn of_area(s: &Shape, t: &Shape, gap: Ivl) -> Self {
        let level = match (*s, *t) {
            (Shape::Plane { n, .. }, Shape::Plane { n: m, .. }) => parallel(n, m),
            (Shape::Ball { o, .. }, Shape::Ball { o: p, .. }) => o == p,
            (Shape::Rod { .. }, Shape::Rod { .. }) => coaxial(s, t),
            (
                Shape::Cone { a, cos, sin, .. },
                Shape::Cone {
                    a: b,
                    cos: c,
                    sin: d,
                    ..
                },
            ) => cos == c && ((a == b && sin == d) || (a == -b && sin == -d)) && coaxial(s, t),
            (Shape::Ring { o, big, .. }, Shape::Ring { o: p, big: c, .. }) => {
                o == p && big == c && coaxial(s, t)
            }
            _ => false,
        };
        let known = match (*s, *t) {
            (Shape::Plane { o, n }, Shape::Plane { o: p, .. }) => {
                along_axis(n).and_then(|i| apart(o, p, i).map(f64::abs))
            }
            (Shape::Cone { .. }, _) => None,
            _ => less(s.radius(), t.radius()).map(f64::abs),
        };
        Self::made(level, known, gap)
    }

    /// Of the pairs along one line or circle of the section the two share.
    pub(super) fn of_section(shared: &Shared, s: &Shape, t: &Shape, gap: Ivl) -> Self {
        let level = match shared {
            Shared::Direction { .. } => colinear(s, t),
            Shared::Axis { .. } => coaxial(s, t),
        };
        Self::made(level, distance(s, t).or_else(|| distance(t, s)), gap)
    }

    /// Of the pair where the curves of two edges cross as seen along an axis of the coordinates that
    /// both are square to, or where a corner is over an edge or a corner so.
    pub(super) fn of_crossing(s: &Shape, t: &Shape, gap: Ivl) -> Self {
        let far = (0..3).find_map(|i| {
            let ((o, a), (p, b)) = (flat(s, i)?, flat(t, i)?);
            let d = apart(o, p, i)?.abs();
            let p = level_with(p, o, i)?;
            let cross = match (*s, *t) {
                (Shape::Rod { .. }, Shape::Rod { .. }) => {
                    let (a, b) = (a?, b?);
                    !parallel(a, b) || on_line(o, p, a)
                }
                (Shape::Rod { .. }, Shape::Ball { .. }) => on_line(o, p, a?),
                (Shape::Ball { .. }, Shape::Rod { .. }) => on_line(p, o, b?),
                (Shape::Ball { .. }, Shape::Ball { .. }) => o == p,
                // a line that is well inside the circle's radius cuts it
                (Shape::Rod { .. }, Shape::Ring { big, .. }) => {
                    (p - o).cross(a?).length() < INSIDE * big
                }
                (Shape::Ring { big, .. }, Shape::Rod { .. }) => {
                    (p - o).cross(b?).length() < INSIDE * big
                }
                (Shape::Ring { big, .. }, Shape::Ring { big: c, .. }) => {
                    let d = o.distance(p);
                    (big - c).abs() < INSIDE * d && d < INSIDE * (big + c)
                }
                _ => false,
            };
            cross.then_some(d)
        });
        // or a corner and what has one nearest point to it
        let far = far.or_else(|| match (s, t) {
            (Shape::Ball { .. }, Shape::Ball { .. } | Shape::Rod { .. } | Shape::Plane { .. })
            | (Shape::Rod { .. } | Shape::Plane { .. }, Shape::Ball { .. }) => {
                distance(s, t).or_else(|| distance(t, s))
            }
            _ => None,
        });
        Self::made(far.is_some(), far, gap).known()
    }

    /// A tie of no known distance is none for a single pair.
    fn known(self) -> Self {
        if self == Self::Level {
            Self::Loose
        } else {
            self
        }
    }

    fn made(level: bool, known: Option<f64>, gap: Ivl) -> Self {
        match known {
            _ if !level => Self::Loose,
            Some(d) if gap.lo <= d && d <= gap.hi => Self::Gap(d),
            _ => Self::Level,
        }
    }
}

/// Whether the stored numbers prove the line or circle `curve` to lie on `shape`.
pub(super) fn lies_on(curve: &Curve, shape: &Shape) -> bool {
    match (*shape, Shape::of_curve(curve)) {
        (Shape::Rod { o, a, r }, Some(Shape::Rod { o: p, .. })) => {
            curve.as_line().is_some_and(|l| parallel(l.direction(), a))
                && along_axis(a).and_then(|i| discs(o, r, p, 0.0, Some(i))) == Some(0.0)
        }
        (Shape::Ball { o, r }, Some(Shape::Ring { o: p, big, .. })) => o == p && r == big,
        (
            Shape::Ring { o, a, big, r },
            Some(Shape::Ring {
                o: p, a: b, big: c, ..
            }),
        ) => o == p && parallel(a, b) && less(c, big).is_some_and(|d| d.abs() == r),
        _ => false,
    }
}

/// Whether the stored numbers prove two lines along axes of the coordinates to be one as seen along
/// `n`, an axis too.
pub(super) fn runs_over(x: &Curve, y: &Curve, n: Vec3) -> bool {
    let line = |c: &Curve| {
        let l = c.as_line()?;
        along_axis(l.direction().normalized()?.as_vec())?;
        Some((l.origin(), l.direction()))
    };
    let (Some(i), Some((o, a)), Some((p, b))) = (along_axis(n), line(x), line(y)) else {
        return false;
    };
    parallel(a, b) && level_with(p, o, i).is_some_and(|p| on_line(o, p, a))
}

/// The share of a circle's radius a line is told to cut it within, short of all by far more than any
/// rounding.
const INSIDE: f64 = 1.0 - 1e-9;

/// A point of an edge or a corner square to the axis `i` of the coordinates, and the direction of a
/// line.
fn flat(s: &Shape, i: usize) -> Option<(Point3, Option<Vec3>)> {
    match *s {
        Shape::Ball { o, r: 0.0 } => Some((o, None)),
        Shape::Rod { o, a, r: 0.0 } => (*a.to_array().get(i)? == 0.0).then_some((o, Some(a))),
        Shape::Ring { o, a, r: 0.0, .. } => (along_axis(a) == Some(i)).then_some((o, None)),
        _ => None,
    }
}

/// `p` moved along the axis `i` to the height of `o`.
fn level_with(p: Point3, o: Point3, i: usize) -> Option<Point3> {
    let (mut p, o) = (p.to_vec().to_array(), o.to_vec().to_array());
    *p.get_mut(i)? = *o.get(i)?;
    let [x, y, z] = p;
    Some(Point3::new(x, y, z))
}

/// `a - b` where it has no rounding.
fn less(a: f64, b: f64) -> Option<f64> {
    let (d, off) = two_sum(a, -b);
    (off == 0.0).then_some(d)
}

/// `a - b` in the coordinate `i`, where it has no rounding.
fn apart(a: Point3, b: Point3, i: usize) -> Option<f64> {
    let [a, b] = [a, b].map(|p| p.to_vec().to_array());
    less(*a.get(i)?, *b.get(i)?)
}

/// The axis of the coordinates the unit `a` is along.
fn along_axis(a: Vec3) -> Option<usize> {
    match a.to_array().map(f64::abs) {
        [1.0, 0.0, 0.0] => Some(0),
        [0.0, 1.0, 0.0] => Some(1),
        [0.0, 0.0, 1.0] => Some(2),
        _ => None,
    }
}

/// Whether `b` is on the line through `a` along `v`.
fn on_line(a: Point3, b: Point3, v: Vec3) -> bool {
    [
        Vec3::new(0.0, v.z, -v.y),
        Vec3::new(-v.z, 0.0, v.x),
        Vec3::new(v.y, -v.x, 0.0),
    ]
    .iter()
    .all(|&w| dot_sign(a, b, w) == Ordering::Equal)
}

pub(super) fn parallel(a: Vec3, b: Vec3) -> bool {
    on_line(Point3::ORIGIN, Point3::ORIGIN + a, b)
}

fn square(a: Vec3, b: Vec3) -> bool {
    dot_sign(Point3::ORIGIN, Point3::ORIGIN + a, b) == Ordering::Equal
}

/// The point and the direction of the axis of a shape that has one alone.
fn axis(s: &Shape) -> Option<(Point3, Vec3)> {
    match *s {
        Shape::Rod { o, a, .. } | Shape::Cone { o, a, .. } | Shape::Ring { o, a, .. } => {
            Some((o, a))
        }
        Shape::Ball { .. } | Shape::Plane { .. } => None,
    }
}

/// Whether both are round about one line.
fn coaxial(s: &Shape, t: &Shape) -> bool {
    match (axis(s), axis(t)) {
        (Some((o, a)), Some((p, b))) => parallel(a, b) && on_line(o, p, a),
        (Some((o, a)), None) => round_about(t, o, a),
        (None, Some((o, a))) => round_about(s, o, a),
        (None, None) => match (s, t) {
            (Shape::Plane { n, .. }, Shape::Plane { n: m, .. }) => parallel(*n, *m),
            _ => true,
        },
    }
}

/// Whether a ball or a plane is round about the line through `o` along `a`.
fn round_about(s: &Shape, o: Point3, a: Vec3) -> bool {
    match *s {
        Shape::Ball { o: p, .. } => on_line(o, p, a),
        Shape::Plane { n, .. } => parallel(n, a),
        _ => false,
    }
}

/// Whether both keep their place when moved along one direction.
fn colinear(s: &Shape, t: &Shape) -> bool {
    match (*s, *t) {
        (Shape::Rod { a, .. }, Shape::Rod { a: b, .. }) => parallel(a, b),
        (Shape::Rod { a, .. }, Shape::Plane { n, .. })
        | (Shape::Plane { n, .. }, Shape::Rod { a, .. }) => square(a, n),
        (Shape::Plane { n, .. }, Shape::Plane { n: m, .. }) => parallel(n, m),
        _ => false,
    }
}

/// The distance of two shapes that share a section, where the stored numbers give it without a
/// rounding.
fn distance(s: &Shape, t: &Shape) -> Option<f64> {
    match (*s, *t) {
        (
            Shape::Plane { o, n },
            Shape::Ball { o: p, r } | Shape::Rod { o: p, r, .. } | Shape::Ring { o: p, r, .. },
        ) => {
            let i = along_axis(n)?;
            less(apart(p, o, i)?.abs(), r)
        }
        (Shape::Ball { o, r }, Shape::Ball { o: p, r: q }) => discs(o, r, p, q, None),
        (Shape::Rod { o, a, r }, Shape::Rod { o: p, r: q, .. } | Shape::Ball { o: p, r: q }) => {
            if on_line(o, p, a) {
                return less(r, q).map(f64::abs);
            }
            discs(o, r, p, q, Some(along_axis(a)?))
        }
        // a round edge about the middle of a ball
        (
            Shape::Ball { o, r },
            Shape::Ring {
                o: p, big, r: 0.0, ..
            },
        ) if o == p => less(r, big).map(f64::abs),
        // a round edge about the axis
        (
            Shape::Rod { o, a, r },
            Shape::Ring {
                o: p, big, r: 0.0, ..
            },
        ) if on_line(o, p, a) => less(r, big).map(f64::abs),
        _ => None,
    }
    .filter(|d| *d >= 0.0)
}

/// The distance of two circles or balls whose centres differ, but for the coordinate `free`, in
/// one coordinate at most.
fn discs(o: Point3, r: f64, p: Point3, q: f64, free: Option<usize>) -> Option<f64> {
    let mut d = 0.0;
    for i in (0..3).filter(|&i| Some(i) != free) {
        let by = apart(o, p, i)?.abs();
        if by != 0.0 && d != 0.0 {
            return None;
        }
        d += by;
    }
    let (wide, thin) = (r.max(q), r.min(q));
    if d >= wide {
        less(less(d, wide)?, thin)
    } else {
        less(less(wide, thin)?, d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const WIDE: Ivl = Ivl { lo: 0.0, hi: 10.0 };

    fn rod(x: f64, a: Vec3, r: f64) -> Shape {
        Shape::Rod {
            o: Point3::new(x, 0.0, 3.0),
            a,
            r,
        }
    }

    #[test]
    fn only_an_exact_axis_is_a_tie() {
        let bore = rod(0.0, Vec3::Z, 5.0);
        let tie = |t: &Shape| Tie::of_area(&bore, t, WIDE);
        assert_eq!(tie(&rod(0.0, -Vec3::Z, 4.5)), Tie::Gap(0.5));
        assert_eq!(tie(&rod(1e-300, Vec3::Z, 4.5)), Tie::Loose);
        assert_eq!(tie(&rod(0.0, Vec3::new(1e-300, 0.0, 1.0), 4.5)), Tie::Loose);
        // 5 - 1e-17 has a rounding
        assert_eq!(tie(&rod(0.0, Vec3::Z, 1e-17)), Tie::Level);
    }

    #[test]
    fn a_distance_is_known_without_a_rounding_or_not_at_all() {
        let ball = |x: f64| Shape::Ball {
            o: Point3::new(x, 0.0, 0.0),
            r: 1.0,
        };
        let wall = Shape::Plane {
            o: Point3::new(2.0, 7.0, 7.0),
            n: -Vec3::X,
        };
        assert_eq!(distance(&wall, &ball(0.0)), Some(1.0));
        assert_eq!(distance(&wall, &ball(0.25)), Some(0.75));
        assert_eq!(distance(&wall, &ball(1e-17)), None);
        assert_eq!(distance(&ball(0.0), &ball(5.0)), Some(3.0));
        assert_eq!(distance(&rod(0.5, Vec3::Z, 5.0), &ball(0.0)), Some(3.5));
    }
}
