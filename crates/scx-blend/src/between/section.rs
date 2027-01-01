// Written for solidcorex. Apache-2.0.
//! The section of two straight walls square to their axes: two circles, or a circle and the
//! straight line of a flat wall, and the balls that touch both from outside. Everything here is
//! a closed form in the plane whose origin is the first circle's centre, or the point of the
//! line nearest the circle, and whose x axis runs to the second's.

use scx_num::vector2d::{Point2, Vec2};

/// What a wall is square to the axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Shape {
    /// A circle of this radius about its axis.
    Round(f64),
    /// A straight line square to the way across the gap, with the material beyond it.
    Flat,
}

/// Two walls that stand apart, seen along their axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Pair {
    /// What the walls are; at least one of them is round.
    pub(super) shapes: [Shape; 2],
    /// The distance between their centres, or from the round wall's centre to the flat wall:
    /// below zero where that centre lies behind the wall.
    pub(super) apart: f64,
}

/// A ball that touches both walls from outside, on one side of the line through their
/// centres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Ball {
    /// Its radius.
    pub(super) radius: f64,
    /// Its centre.
    pub(super) centre: Point2,
    /// Where it touches the first and the second wall.
    pub(super) feet: [Point2; 2],
}

impl Shape {
    /// How far the wall reaches from its centre towards the other: a flat one not at all.
    pub(super) const fn radius(self) -> f64 {
        match self {
            Self::Round(r) => r,
            Self::Flat => 0.0,
        }
    }
}

impl Pair {
    /// The distance between the walls, negative where they cross.
    pub(super) fn gap(&self) -> f64 {
        let [a, b] = self.shapes.map(Shape::radius);
        self.apart - a - b
    }

    /// Whether two round walls touch, within `least` of standing apart or of crossing.
    pub(super) fn touch(&self, least: f64) -> bool {
        self.round() && self.gap().abs() <= least
    }

    /// Whether both walls are round.
    pub(super) fn round(&self) -> bool {
        !self.shapes.contains(&Shape::Flat)
    }

    /// Whether one circle holds the other, or lies all behind the flat wall, so no ball touches
    /// both from outside.
    pub(super) fn nested(&self) -> bool {
        match self.shapes {
            [Shape::Round(a), Shape::Round(b)] => self.apart <= (a - b).abs(),
            [Shape::Round(r), Shape::Flat] | [Shape::Flat, Shape::Round(r)] => self.apart <= -r,
            [Shape::Flat, Shape::Flat] => true,
        }
    }

    /// The distance along the centres' line of the centre of a ball of radius `r` that touches
    /// circles of radii `a` and `b`, as `at + rate r`.
    fn along(&self, [a, b]: [f64; 2]) -> [f64; 2] {
        [
            ((a - b) * (a + b) / self.apart + self.apart) / 2.0,
            (a - b) / self.apart,
        ]
    }

    /// The ball of radius `r` at positive y, or at negative y where `behind`; `None` where it
    /// does not reach from one wall to the other.
    pub(super) fn ball(&self, r: f64, behind: bool) -> Option<Ball> {
        let d = self.apart;
        // the centre's x, and the square of its y
        let (x, y2) = match self.shapes {
            [Shape::Round(a), Shape::Round(b)] => {
                let [at, rate] = self.along([a, b]);
                let x = at + rate * r;
                (x, (a + r - x) * (a + r + x))
            }
            // `r` from the line and `a + r` from the centre
            [Shape::Round(a), Shape::Flat] => (d - r, (a + d) * (a - d + 2.0 * r)),
            [Shape::Flat, Shape::Round(b)] => (r, (b + d) * (b - d + 2.0 * r)),
            [Shape::Flat, Shape::Flat] => return None,
        };
        if !(y2.is_finite() && y2 > 0.0) {
            return None;
        }
        let y = if behind { -y2.sqrt() } else { y2.sqrt() };
        let foot = |shape: Shape, at: f64| match shape {
            Shape::Round(a) => Point2::new(at + (x - at) * (a / (a + r)), y * (a / (a + r))),
            Shape::Flat => Point2::new(at, y),
        };
        let [first, second] = self.shapes;
        Some(Ball {
            radius: r,
            centre: Point2::new(x, y),
            feet: [foot(first, 0.0), foot(second, d)],
        })
    }

    /// The least radius up to `most` at which `open` holds, to the last bit, for an `open` that
    /// holds at every larger one too; `None` where it holds at none. A larger ball's arc lies
    /// farther out from the gap, so whether two arcs stay apart is such a question of either.
    pub(super) fn least(&self, most: f64, mut open: impl FnMut(f64) -> bool) -> Option<f64> {
        // below half the gap no ball reaches; where there is none any size may do
        let mut closed = (self.gap() / 2.0).max(most * f64::EPSILON);
        let mut at = (closed * 2.0).min(most);
        while !open(at) {
            if at >= most {
                return None;
            }
            closed = at;
            at = (at * 2.0).min(most);
        }
        loop {
            let mid = f64::midpoint(closed, at);
            if mid <= closed || mid >= at {
                return Some(at);
            }
            if open(mid) {
                at = mid;
            } else {
                closed = mid;
            }
        }
    }
}

/// The next number of three digits above `r`, a size above zero: `5.84` for `5.8333`.
pub(super) fn short_above(r: f64) -> f64 {
    let (mut up, mut down) = (1.0, 1.0);
    while r * up < 100.0 {
        up *= 10.0;
    }
    while r / down >= 1000.0 {
        down *= 10.0;
    }
    ((r * up / down).floor() + 1.0) * down / up
}

impl Ball {
    /// How far the ball's arc bows between its feet.
    pub(super) fn bow(&self) -> f64 {
        let [a, b] = self.feet;
        let half = (b - a).length() / 2.0;
        half * half
            / (self.radius
                + ((self.radius - half) * (self.radius + half))
                    .max(0.0)
                    .sqrt())
    }

    /// Whether the direction `to` from the centre is one the ball's arc between its feet
    /// covers (the shorter arc, which faces the gap).
    pub(super) fn faces(&self, to: Vec2) -> bool {
        let [a, b] = self.feet.map(|f| f - self.centre);
        let turn = a.cross(b);
        turn != 0.0 && a.cross(to) / turn >= 0.0 && to.cross(b) / turn >= 0.0
    }
}

/// The least distance between the arcs of `front` and `back` where they face each other:
/// negative where they cross, infinite where no line through both centres meets both arcs.
///
/// Neither ball enters a wall, so the arcs cross exactly where the balls overlap between the
/// walls. Two large balls beside unequal circles overlap again beyond the smaller circle, off
/// both arcs; that is no crossing.
pub(super) fn waist(front: &Ball, back: &Ball) -> f64 {
    let d = back.centre - front.centre;
    let far = d.length();
    let width = far - front.radius - back.radius;
    if width >= 0.0 {
        return if front.faces(d) && back.faces(-d) {
            width
        } else {
            f64::INFINITY
        };
    }
    // the circles' crossings, along and across the line of centres
    let along = (far + (front.radius - back.radius) * (front.radius + back.radius) / far) / 2.0;
    let across2 = (front.radius - along) * (front.radius + along);
    let crosses = [1.0, -1.0].into_iter().any(|side| {
        let q = d * (along / far) + Vec2::new(-d.y, d.x) * (side * across2.max(0.0).sqrt() / far);
        front.faces(q) && back.faces(q - d)
    });
    if crosses { width } else { f64::INFINITY }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The radius two equal balls, one on each side, must exceed for material to stay between
    /// their rounds: the one at which both touch the centres' line, so each other.
    ///
    /// With the centre at `(x0 + k r, y)`, `y = r` gives
    /// `k^2 r^2 - 2 (R - k x0) r + (x0^2 - R^2) = 0`; its smaller root is the touch between
    /// the circles, the larger one, where there is one, beyond the smaller circle.
    fn bridging(p: &Pair) -> f64 {
        let radii = p.shapes.map(Shape::radius);
        let a = radii[0];
        let [at, rate] = p.along(radii);
        let half = a - rate * at;
        let free = (at - a) * (at + a);
        let root = (half * half - rate * rate * free).max(0.0).sqrt();
        free / (half + root)
    }

    /// The issue's figures: `y0 = sqrt((R + r)^2 - c^2)` and `(c^2 - R^2) / (2 R)`.
    #[test]
    fn equal_circles_have_the_known_centre_and_least_radius() {
        let p = Pair {
            shapes: [Shape::Round(15.0), Shape::Round(15.0)],
            apart: 40.0,
        };
        let b = p.ball(10.0, false).unwrap();
        assert!((b.centre.x - 20.0).abs() < 1e-14 && (b.centre.y - 15.0).abs() < 1e-14);
        assert!((bridging(&p) - 175.0 / 30.0).abs() < 1e-14);
        assert!(p.ball(5.0, false).is_none(), "touches at the line itself");
        assert!(p.ball(4.0, true).is_none());
    }

    /// The search tries every radius up to `most` itself, though doubling steps past it.
    #[test]
    fn the_least_radius_may_lie_just_below_the_most() {
        // the gap is 10 wide: 10, 20 and 40 are tried first
        let p = Pair {
            shapes: [Shape::Round(15.0), Shape::Round(15.0)],
            apart: 40.0,
        };
        for (least, most, found) in [
            (30.0, 35.0, true),
            (35.0, 35.0, true),
            (36.0, 35.0, false),
            (30.0, 40.0, true),
            (7.0, 35.0, true),
            (7.0, 8.0, true),
            (9.0, 8.0, false),
        ] {
            let got = p.least(most, |r| r >= least);
            assert_eq!(got, found.then_some(least), "{least} {most}");
        }
    }

    /// The feet lie on their circles, a radius from the centre, and the least bridging radius
    /// is where the waist closes, at unequal radii too.
    #[test]
    fn the_waist_closes_at_the_bridging_radius() {
        for (a, b, apart) in [
            (15.0, 15.0, 40.0),
            (15.0, 10.0, 35.0),
            (3.0, 40.0, 50.0),
            (2.0, 1.0, 13.0),
        ] {
            let p = Pair {
                shapes: [Shape::Round(a), Shape::Round(b)],
                apart,
            };
            let least = bridging(&p);
            assert!(least > p.gap() / 2.0, "{a} {b}: {least}");
            for (r, open) in [(least * (1.0 - 1e-9), false), (least * (1.0 + 1e-9), true)] {
                let (f, k) = (p.ball(r, false).unwrap(), p.ball(r, true).unwrap());
                assert_eq!(waist(&f, &k) > 0.0, open, "{a} {b} {r}");
                for ball in [f, k] {
                    for (foot, (centre, radius)) in ball
                        .feet
                        .iter()
                        .zip([(Point2::new(0.0, 0.0), a), (Point2::new(apart, 0.0), b)])
                    {
                        assert!(((*foot - centre).length() - radius).abs() < 1e-12);
                        assert!(((*foot - ball.centre).length() - r).abs() < 1e-12);
                    }
                }
            }
        }
    }

    /// Beside a flat wall the ball stands `r` off the line and `R + r` off the axis, with the
    /// walls in either order. Two equal balls touch at `(D - R) / (1 + sqrt(2 R / (R + D)))`.
    #[test]
    fn a_ball_beside_a_flat_wall() {
        for (r, d) in [(15.0, 25.0), (6.0, 9.0), (20.0, 20.5), (0.5, 100.0)] {
            let first = Pair {
                shapes: [Shape::Round(r), Shape::Flat],
                apart: d,
            };
            let second = Pair {
                shapes: [Shape::Flat, Shape::Round(r)],
                apart: d,
            };
            assert_eq!(first.gap(), d - r);
            assert!(first.ball((d - r) / 2.0 * (1.0 - 1e-12), false).is_none());
            let least = (d - r) / (1.0 + (2.0 * r / (r + d)).sqrt());
            for (k, open) in [(1.0 + 1e-6, true), (1.0 - 1e-6, false), (3.0, true)] {
                let ball = least * k;
                let one = [false, true].map(|behind| first.ball(ball, behind).unwrap());
                let two = [false, true].map(|behind| second.ball(ball, behind).unwrap());
                for (a, b) in one.iter().zip(&two) {
                    let close = |a: f64, b: f64| assert!((a - b).abs() <= 1e-12 * (d + ball));
                    close(a.centre.x, d - ball);
                    close((a.centre - Point2::new(0.0, 0.0)).length(), r + ball);
                    close((a.feet[0] - Point2::new(0.0, 0.0)).length(), r);
                    close((a.feet[0] - a.centre).length(), ball);
                    assert_eq!(a.feet[1], Point2::new(d, a.centre.y));
                    // the same ball seen from the flat wall
                    close(b.centre.x, d - a.centre.x);
                    close(b.centre.y, a.centre.y);
                    assert_eq!(b.feet[0], Point2::new(0.0, b.centre.y));
                    close((b.feet[1] - Point2::new(d, 0.0)).length(), r);
                }
                assert_eq!(waist(&one[0], &one[1]) > 0.0, open, "{r} {d} {k}");
                assert_eq!(waist(&two[0], &two[1]) > 0.0, open, "{r} {d} {k}");
            }
        }
        let behind = |d: f64| Pair {
            shapes: [Shape::Round(5.0), Shape::Flat],
            apart: d,
        };
        assert!(behind(-5.0).nested() && !behind(-4.9).nested());
        assert!(behind(-4.9).gap() < 0.0);
    }

    /// Large balls beside unequal circles overlap beyond the smaller one, not between them.
    #[test]
    fn large_balls_that_meet_beyond_a_circle_do_not_cross() {
        let p = Pair {
            shapes: [Shape::Round(15.0), Shape::Round(10.0)],
            apart: 35.0,
        };
        for r in [100.0, 1e3, 1e5] {
            let (f, b) = (p.ball(r, false).unwrap(), p.ball(r, true).unwrap());
            assert!(waist(&f, &b) > 0.0, "{r}");
        }
    }

    /// A front round below the bridging radius builds beside a back one far enough away.
    #[test]
    fn unequal_balls_are_judged_together() {
        let p = Pair {
            shapes: [Shape::Round(15.0), Shape::Round(15.0)],
            apart: 40.0,
        };
        let (f, b) = (p.ball(5.5, false).unwrap(), p.ball(10.0, true).unwrap());
        assert!(waist(&f, &b) > 0.0);
        assert!(waist(&f, &p.ball(5.5, true).unwrap()) < 0.0);
    }

    /// The least radius is where the arcs come apart, whatever the other ball: every smaller
    /// ball crosses it or does not reach, every larger one stays clear.
    #[test]
    fn the_least_radius_parts_the_sizes() {
        let mut none = 0;
        for (a, b, apart) in [
            (15.0, 15.0, 40.0),
            (15.0, 10.0, 35.0),
            (3.0, 40.0, 50.0),
            (2.0, 1.0, 13.0),
        ] {
            let p = Pair {
                shapes: [Shape::Round(a), Shape::Round(b)],
                apart,
            };
            let like = |r: f64| p.ball(r, false).zip(p.ball(r, true));
            let both = p.least(1e8, |r| like(r).is_some_and(|(f, b)| waist(&f, &b) > 0.0));
            assert!((both.unwrap() / bridging(&p) - 1.0).abs() < 1e-9);
            for k in [1.001, 1.05, 1.3, 2.0, 10.0, 1e3] {
                let other = p.ball(p.gap() / 2.0 * k, true).unwrap();
                let open = |r| p.ball(r, false).is_some_and(|f| waist(&f, &other) > 1e-4);
                let Some(least) = p.least(1e8, open) else {
                    // thin walls far apart: the other ball bulges past them both
                    none += 1;
                    let mut r = p.gap() / 2.0;
                    while r < 1e8 {
                        assert!(!open(r), "{a} {b} {k}: {r}");
                        r *= 1.01;
                    }
                    continue;
                };
                for i in 1..200 {
                    let t = 1.0 + f64::from(i) * 0.02;
                    assert!(open(least * t), "{a} {b} {k}: {least} times {t}");
                    assert!(!open(least / t), "{a} {b} {k}: {least} over {t}");
                }
            }
        }
        assert!((1..12).contains(&none), "{none}");
    }

    /// Three digits, above the size and by no more than a hundredth of it.
    #[test]
    fn a_short_size_is_the_next_of_three_digits() {
        for (r, short) in [
            (175.0 / 30.0, 5.84),
            (5.84, 5.85),
            (5.0, 5.01),
            (99.96, 100.0),
            (0.012_34, 0.0124),
            (81_234.0, 81_300.0),
        ] {
            let got = short_above(r);
            assert!((got / short - 1.0).abs() < 1e-15, "{r}: {got}");
            assert!(got > r && got <= r * 1.0101, "{r}: {got}");
        }
    }
}
