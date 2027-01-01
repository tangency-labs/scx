// Written for solidcorex. Apache-2.0.
// Ported from solidcore `crates/geom/src/ball.rs` (pin 303f928276), which has no upstream.
// Changes: points are `Point3`; points that are not finite are skipped as there; very large and
// very small points are scaled first; the radius reaches the farthest point, and it is at most
// that of the ball about one of the points (the pin's ball leaves some points out, and it can be
// many times too large); the loops compare squares, which can choose another support where a
// distance is within the rounding of its limit. The centre is unchanged otherwise, and the radius
// to its last bits.
//! The smallest ball holding a set of points (Welzl's algorithm): a measure of a point set's
//! size that does not move with the points, whatever rigid motion carries them.

use scx_base::hash::Rng;
use scx_num::rational::scale_by_pow2;
use scx_num::vector3d::{Point3, Vec3, sqrt};

/// A ball: every point within `radius` of `center`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ball {
    /// The centre.
    pub center: Point3,
    /// The radius, never negative.
    pub radius: f64,
}

/// How much more than `radius` a point may lie from the centre and still count as inside: the
/// rounding of the centre's and radius' arithmetic, so a point the ball was made through is
/// never taken for one outside it (the pin's `ROUNDING`).
const ROUNDING: f64 = 1e-12;

/// The largest coordinates that are used as they are. The arithmetic takes products of five
/// lengths, which overflow above about 1e61 and lose their digits below about 1e-61.
const PLAIN: core::ops::RangeInclusive<f64> = 1e-60..=1e60;

/// The working radius (after any scale, also where there is none) below which its square has lost
/// digits, or is 0: the ball is then measured again, by [`Ball::about`].
const LEAST_SQUARED: f64 = 1e-145;

/// The power of two that is near `size`, the largest coordinate, or 0 where the coordinates
/// need no scale: `size` is in [`PLAIN`], is 0 or is not finite.
fn exponent(size: f64) -> i64 {
    if PLAIN.contains(&size) || size <= 0.0 || !size.is_finite() {
        return 0;
    }
    (size.to_bits() >> 52).cast_signed() - 1023
}

/// `p` times two to the power `exp`.
fn scaled(p: Point3, exp: i64) -> Point3 {
    let by = |x| scale_by_pow2(x, exp);
    Point3::new(by(p.x), by(p.y), by(p.z))
}

impl Ball {
    /// A ball that holds every finite point of `points` (points that are not finite are
    /// skipped), or `None` when there are none. Welzl's algorithm in its incremental form, the
    /// points taken in a fixed shuffled order: expected `O(n)`. In exact arithmetic it is the
    /// smallest ball, which is unique.
    ///
    /// With rounding it is nearly always the smallest ball to the last bits. Where points crowd
    /// together, the rounding can choose a wrong support, and the ball is then larger. Also where
    /// the points are very far from the origin for their size (from about 1e9 times), the ball is
    /// larger. These are true for each result, to the rounding of a distance:
    ///
    /// - no finite point is farther from the centre than the radius ([`Ball::holds`]);
    /// - the radius is at most twice that of the smallest ball.
    ///
    /// Points whose largest coordinate is above 1e60 or below 1e-60 are scaled by a power of two
    /// first, to avoid overflow and underflow from the overall scale. `None` also when a
    /// coordinate of the centre or the radius is larger than [`f64::MAX`]. Below about 1e-307 a
    /// double has fewer digits, and the radius can be larger by up to three of the least doubles,
    /// but not than that of the ball about the first point. Where the radius that is worked with,
    /// after that scale or without one, is below 1e-145, the ball is the one about the first point.
    #[must_use]
    pub fn enclosing(points: &[Point3]) -> Option<Ball> {
        // One block of memory: a list that grows point by point is slower.
        let mut p = points.to_vec();
        p.retain(|q| q.is_finite());
        let exp = exponent(p.iter().map(|q| q.max_dimension()).fold(0.0, larger));
        if exp != 0 {
            for q in &mut p {
                *q = scaled(*q, -exp);
            }
        }
        let near = Self::smallest(p)?;
        if near.radius < LEAST_SQUARED {
            // The squares, and at a scale the points too, lose or miss a distance that the points
            // as given have.
            return Self::about(points);
        }
        if exp == 0 {
            return Some(near);
        }
        let mut ball = near.scaled(exp);
        if ball.scaled(-exp) != near {
            // The scale moved each coordinate of the centre and the radius by less than the
            // least double. So a point is outside by less than three of them.
            ball.radius += f64::from_bits(3);
            // Those three can be more than the least ball itself.
            if let Some(first) = Self::about(points).filter(|b| b.radius < ball.radius) {
                ball = first;
            }
        }
        (ball.center.is_finite() && ball.radius.is_finite()).then_some(ball)
    }

    /// The ball about the first finite point of `points` that reaches the farthest of them. No
    /// square in it overflows or vanishes: each difference has a scale of its own.
    #[cold]
    fn about(points: &[Point3]) -> Option<Self> {
        let mut finite = points.iter().filter(|q| q.is_finite());
        let center = *finite.next()?;
        let radius = finite.map(|&q| length_up(q - center)).fold(0.0, larger);
        Some(Self { center, radius })
    }

    /// The ball times two to the power `exp`.
    fn scaled(self, exp: i64) -> Self {
        Self {
            center: scaled(self.center, exp),
            radius: scale_by_pow2(self.radius, exp),
        }
    }

    /// [`Ball::enclosing`] for finite points that need no scale.
    fn smallest(mut p: Vec<Point3>) -> Option<Ball> {
        shuffle(&mut p);
        let first = *p.first()?;
        let mut ball = Ball {
            center: first,
            radius: 0.0,
        };
        // The square of the limit of `covers` for `ball`. The loops keep it and compare squares,
        // because a root for each point is slow. No square overflows: `enclosing` scales the
        // points, so no coordinate of a point is above 1e60. A centre is at most about 1e7 times
        // farther away, because of the limits in `circumcentre3` and `circumcentre4`.
        let mut reach2 = ball.reach2();
        // One point, equal points, or points that are close together for their distance from the
        // origin: the loops change nothing.
        if p.iter()
            .skip(1)
            .all(|q| q.distance_squared(first) <= reach2)
        {
            return Some(with_center(first, &p));
        }
        // Each loop keeps the smallest ball holding the points before it with the points of
        // the loops outside it on its boundary (Welzl 1991): at most four are, in three
        // dimensions.
        for (i, &pi) in p.iter().enumerate().skip(1) {
            if pi.distance_squared(ball.center) <= reach2 {
                continue;
            }
            ball = Ball {
                center: pi,
                radius: 0.0,
            };
            reach2 = ball.reach2();
            for (j, &pj) in p.iter().enumerate().take(i) {
                if pj.distance_squared(ball.center) <= reach2 {
                    continue;
                }
                ball = through(&[pi, pj]);
                reach2 = ball.reach2();
                for (k, &pk) in p.iter().enumerate().take(j) {
                    if pk.distance_squared(ball.center) <= reach2 {
                        continue;
                    }
                    ball = through(&[pi, pj, pk]);
                    reach2 = ball.reach2();
                    for &pl in p.iter().take(k) {
                        if pl.distance_squared(ball.center) <= reach2 {
                            continue;
                        }
                        ball = through(&[pi, pj, pk, pl]);
                        reach2 = ball.reach2();
                    }
                }
            }
        }
        // The rounding can give the loops a wrong support, and no test looks again at the points
        // before the fourth one of a ball through four. So the radius reaches the farthest of all
        // points. The ball about one of the points is at most twice as large as the smallest one.
        let far2 = farthest2(ball.center, &p);
        // Whether a point is farther from the first point than `far2`: the ball about the first
        // point is then larger. The test stops at the first such point.
        let farther = p.iter().any(|q| q.distance_squared(first) > far2);
        Some(if farther {
            Ball {
                center: ball.center,
                radius: sqrt(far2),
            }
        } else {
            with_center(first, &p)
        })
    }

    /// Twice the radius.
    #[must_use]
    pub fn diameter(&self) -> f64 {
        2.0 * self.radius
    }

    /// Whether `p` lies in the ball, to the rounding of its arithmetic.
    #[must_use]
    pub fn holds(&self, p: Point3) -> bool {
        let size = p.max_dimension().max(self.center.max_dimension());
        match exponent(size.max(self.radius)) {
            0 => self.covers(p),
            exp => self.scaled(-exp).covers(scaled(p, -exp)),
        }
    }

    /// [`Ball::holds`] for coordinates that need no scale.
    fn covers(&self, p: Point3) -> bool {
        p.distance(self.center) <= self.reach()
    }

    /// The largest distance from the centre that counts as inside: the radius and [`ROUNDING`].
    fn reach(&self) -> f64 {
        self.radius + ROUNDING * (self.radius + self.center.to_vec().length())
    }

    /// The square of [`Ball::reach`].
    fn reach2(&self) -> f64 {
        let reach = self.reach();
        reach * reach
    }
}

/// The smallest ball with every one of `r` (two to four points) on its boundary; where they
/// are degenerate (three in a line, four in a plane, which exact arithmetic never asks for but
/// rounding can), the smallest ball through some of them that holds them all.
fn through(r: &[Point3]) -> Ball {
    let exact = match r {
        [a, b] => Some(a.midpoint(*b)),
        [o, b, c] => circumcentre3(*o, *b, *c),
        [o, b, c, d] => circumcentre4(*o, *b, *c, *d),
        _ => None,
    };
    match exact {
        Some(center) => with_center(center, r),
        None => smallest_holding(r),
    }
}

/// The ball about `center` reaching the farthest of `r`. The root of the largest square is the
/// largest distance to the last bit, because a rounded root never falls where its square grows.
fn with_center(center: Point3, r: &[Point3]) -> Ball {
    Ball {
        center,
        radius: sqrt(farthest2(center, r)),
    }
}

/// The square of the distance from `center` to the farthest of `r`, or 0 where `r` is empty.
fn farthest2(center: Point3, r: &[Point3]) -> f64 {
    let squares = r.iter().map(|q| q.distance_squared(center));
    squares.fold(0.0, larger)
}

/// The length of `v` at any size, to its last bits. Where the double nearest to it is below it
/// because doubles have fewer digits there, the next one.
fn length_up(v: Vec3) -> f64 {
    let exp = exponent(v.max_dimension());
    let length = scaled(v.to_point(), -exp).to_vec().length();
    let back = scale_by_pow2(length, exp);
    if scale_by_pow2(back, -exp) < length {
        back.next_up()
    } else {
        back
    }
}

/// The larger of the two, or `a` where `b` is a NaN. It is faster than [`f64::max`], which also
/// looks for a NaN in `a`.
fn larger(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

/// The centre of the circle through `o`, `b` and `c`, or `None` when they are (nearly) in a
/// line (the pin's `1e-14` of the sides' squared lengths).
fn circumcentre3(o: Point3, b: Point3, c: Point3) -> Option<Point3> {
    let (a, b) = (b - o, c - o);
    let n = a.cross(b);
    let n2 = n.length_squared();
    // Written as `>` so a NaN is degenerate too.
    if n2 > 1e-14 * a.length_squared() * b.length_squared() {
        Some(o + (b.cross(n) * a.length_squared() + n.cross(a) * b.length_squared()) / (2.0 * n2))
    } else {
        None
    }
}

/// The centre of the sphere through `o`, `b`, `c` and `d`, or `None` when they are (nearly)
/// in a plane (the pin's `1e-7` of the sides' lengths' product).
fn circumcentre4(o: Point3, b: Point3, c: Point3, d: Point3) -> Option<Point3> {
    let (a, b, c) = (b - o, c - o, d - o);
    let det = a.dot(b.cross(c));
    // Written as `>` so a NaN is degenerate too.
    if det.abs() > 1e-7 * a.length() * b.length() * c.length() {
        Some(
            o + (b.cross(c) * a.length_squared()
                + c.cross(a) * b.length_squared()
                + a.cross(b) * c.length_squared())
                / (2.0 * det),
        )
    } else {
        None
    }
}

/// The smallest of the balls through two or three of `r` that holds all of them; a ball about
/// their mean where none does (never, for two to four points).
fn smallest_holding(r: &[Point3]) -> Ball {
    let mut best: Option<Ball> = None;
    let mut consider = |ball: Ball| {
        if r.iter().all(|q| ball.covers(*q)) && best.is_none_or(|b| ball.radius < b.radius) {
            best = Some(ball);
        }
    };
    for (i, &a) in r.iter().enumerate() {
        for (j, &b) in r.iter().enumerate().skip(i + 1) {
            consider(with_center(a.midpoint(b), r));
            for &c in r.iter().skip(j + 1) {
                if let Some(c) = circumcentre3(a, b, c) {
                    consider(with_center(c, r));
                }
            }
        }
    }
    best.unwrap_or_else(|| {
        let sum = r.iter().fold(Vec3::ZERO, |s, q| s + q.to_vec());
        with_center((sum / (r.len().max(1) as f64)).to_point(), r)
    })
}

/// A Fisher–Yates shuffle from a fixed seed, so the same points give the same ball to the bit.
/// Another seed or generator takes them in another order, which changes the ball's last bits.
fn shuffle(p: &mut [Point3]) {
    let mut rng = Rng::new(0x9E37_79B9_7F4A_7C15);
    for i in (1..p.len()).rev() {
        p.swap(i, (rng.next_u64() % (i as u64 + 1)) as usize);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points from a fixed generator in the cube `[-1, 1]³`.
    fn cloud(n: usize, seed: u64) -> Vec<Point3> {
        let mut s = seed;
        let mut next = || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        (0..n)
            .map(|_| Point3::new(next(), next(), next()))
            .collect()
    }

    /// The smallest ball by brute force: of the balls through two, three or four of the
    /// points, the smallest that holds them all.
    fn brute(p: &[Point3]) -> f64 {
        let mut best = f64::INFINITY;
        let n = p.len();
        let mut try_ball = |b: Ball| {
            if p.iter()
                .all(|q| q.distance(b.center) <= b.radius * (1.0 + 1e-9))
            {
                best = best.min(b.radius);
            }
        };
        for i in 0..n {
            for j in i + 1..n {
                try_ball(through(&[p[i], p[j]]));
                for k in j + 1..n {
                    try_ball(through(&[p[i], p[j], p[k]]));
                    for l in k + 1..n {
                        try_ball(through(&[p[i], p[j], p[k], p[l]]));
                    }
                }
            }
        }
        best
    }

    #[test]
    fn the_smallest_ball_holds_every_point_and_matches_brute_force() {
        for seed in 1..40 {
            let p = cloud(3 + seed as usize % 9, seed);
            let ball = Ball::enclosing(&p).unwrap();
            assert!(
                p.iter().all(|q| ball.holds(*q)),
                "seed {seed}: a point outside"
            );
            let want = brute(&p);
            assert!(
                (ball.radius - want).abs() <= 1e-12 * want,
                "seed {seed}: {} against {want}",
                ball.radius
            );
        }
    }

    /// The order the points are taken in is a part of the result: the last bits depend on it.
    #[test]
    fn the_points_are_always_shuffled_the_same_way() {
        let mut p: Vec<Point3> = (0..12)
            .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
            .collect();
        shuffle(&mut p);
        let order: Vec<f64> = p.iter().map(|p| p.x).collect();
        assert_eq!(
            order,
            [3.0, 11.0, 6.0, 5.0, 8.0, 7.0, 10.0, 2.0, 9.0, 4.0, 1.0, 0.0]
        );
    }

    /// The loops test a point again only while they look for the first three points of the
    /// boundary. In this set, the ball through the last four of them left one point outside, by
    /// 1.3e-9 of the radius (`bug:enclosing-ball-leaves-a-point-out`).
    #[test]
    fn a_ball_through_four_points_holds_the_points_before_the_fourth() {
        let p = [
            Point3::new(-0.39264562, 0.83749747, -0.38003606),
            Point3::new(0.39248428, -0.83765481, 0.37985591),
            Point3::new(0.32920715, 0.2041121, -0.92193324),
            Point3::new(0.39271003, -0.8371887, 0.38064933),
            Point3::new(0.39276279, -0.83744521, 0.38003015),
        ];
        let ball = Ball::enclosing(&p).unwrap();
        for q in p {
            assert!(ball.holds(q), "{q:?} is outside {ball:?}");
            assert!(q.distance(ball.center) <= ball.radius);
        }
        let want = brute(&p);
        assert!((ball.radius - want).abs() <= 1e-8 * want);
    }

    /// Three crowds of points and one alone: the rounding gives the loops a wrong support, and
    /// the ball was 2.6 times as large as the smallest one
    /// (`bug:enclosing-ball-leaves-a-point-out`).
    #[test]
    fn the_ball_is_at_most_twice_as_large_as_the_smallest() {
        let p = [
            Point3::new(-0.107311, -0.761862, -0.6388),
            Point3::new(-0.604044, -0.788764, 0.114006),
            Point3::new(-0.107296, -0.761871, -0.638768),
            Point3::new(-0.72722, 0.686384, 0.003219),
            Point3::new(-0.107321, -0.761885, -0.638764),
            Point3::new(-0.604052, -0.788756, 0.114005),
            Point3::new(-0.727227, 0.686409, 0.003235),
        ];
        let ball = Ball::enclosing(&p).unwrap();
        assert!(p.iter().all(|&q| ball.holds(q)));
        let least = brute(&p);
        assert!(
            ball.radius <= 2.0 * least,
            "{} against {least}",
            ball.radius
        );
    }

    /// Where a double has few digits, the scale rounds the centre and the radius. The ball holds
    /// each point also then, and a ball that needs no rounding keeps its radius.
    #[test]
    fn the_ball_holds_points_of_the_least_doubles() {
        for exp in [-1020, -1035, -1050, -1060, -1070, -1074] {
            for seed in 1..40 {
                let p: Vec<Point3> = cloud(3 + seed as usize % 9, seed)
                    .iter()
                    .map(|&q| scaled(q, exp))
                    .collect();
                let ball = Ball::enclosing(&p).unwrap();
                assert!(p.iter().all(|&q| ball.holds(q)), "2^{exp}, seed {seed}");
            }
        }
        let least = f64::from_bits(1);
        let (a, b) = (Point3::ORIGIN, Point3::new(4.0 * least, 0.0, 0.0));
        let ball = Ball::enclosing(&[a, b]).unwrap();
        assert_eq!((ball.center.x, ball.radius), (2.0 * least, 2.0 * least));
        assert_eq!(Ball::enclosing(&[b]).unwrap().radius, 0.0);
    }

    /// Points that are close together for their distance from the origin, where the square of
    /// their distance vanishes or keeps few digits: the radius is still their distance, in either
    /// order, and also where the scale takes the difference away.
    #[test]
    fn a_distance_whose_square_vanishes_is_still_the_radius() {
        for (x, y) in [
            (1e200, 100.0),
            (1e300, 1e138),
            (1e300, 1.1e138),
            (1e300, 1e-20),
            (-1e308, 1e-300),
            (1.0, 1e-170),
            (1.0, 1e-161),
            (1e-60, 1e-300),
        ] {
            for z in [0.0, x, -0.3 * x] {
                let (a, b) = (Point3::new(x, 0.0, z), Point3::new(x, y, z));
                let c = Point3::new(x, 0.5 * y, z);
                for p in [vec![a, b], vec![b, a], vec![c, b, a], vec![a, c, a, b]] {
                    let ball = Ball::enclosing(&p).unwrap();
                    assert!(p.contains(&ball.center), "{x:e} {y:e}: {ball:?}");
                    let far = ball.center.y.max(y - ball.center.y);
                    assert!(
                        (ball.radius - far).abs() <= 1e-15 * far,
                        "{x:e} {y:e}: {ball:?}, not {far:e}"
                    );
                }
                for n in 1..4 {
                    let ball = Ball::enclosing(&vec![b; n]).unwrap();
                    assert_eq!((ball.center, ball.radius), (b, 0.0));
                }
            }
        }
        // the control: the same two points at the origin have the least ball
        for y in [100.0, 1e138, 1.1e138, 1e-20, 1e-300] {
            for p in [[0.0, y], [y, 0.0]] {
                let ball = Ball::enclosing(&p.map(|y| Point3::new(0.0, y, 0.0))).unwrap();
                assert!(
                    (ball.radius - 0.5 * y).abs() <= 1e-15 * y,
                    "{y:e}: {ball:?}"
                );
            }
        }
    }

    /// Among the least doubles the radius is not larger than that of the ball about the first
    /// point, rounded up.
    #[test]
    fn the_ball_of_the_least_doubles_is_not_larger_than_the_one_about_a_point() {
        let least = f64::from_bits(1);
        let at = |x: f64, y: f64| Point3::new(x * least, y * least, 0.0);
        for (p, most) in [
            (vec![at(0.0, 0.0), at(0.0, 1.0)], 1.0),
            (vec![at(0.0, 1.0), at(0.0, 0.0)], 1.0),
            (vec![at(0.0, 0.0), at(1.0, 1.0)], 2.0),
            (vec![at(3.0, 0.0), at(0.0, 0.0), at(3.0, 0.0)], 3.0),
        ] {
            let ball = Ball::enclosing(&p).unwrap();
            assert!(ball.radius <= most * least, "{p:?}: {ball:?}");
            assert!(p.iter().all(|&q| ball.holds(q)), "{p:?}: {ball:?}");
        }
    }

    /// Points times a power of two have the ball times that power, to rounding, where products of
    /// their coordinates would overflow or vanish. A ball whose radius is past the largest double
    /// is refused. Sizes where a double itself has fewer digits (below about 1e-307) are not here.
    #[test]
    fn the_ball_scales_with_its_points_at_any_size() {
        for exp in [-1000, -500, -300, -199, 199, 250, 300, 500, 1000, 1022] {
            for seed in 1..40 {
                let p = cloud(3 + seed as usize % 9, seed);
                let ball = Ball::enclosing(&p).unwrap();
                let far: Vec<Point3> = p.iter().map(|&q| scaled(q, exp)).collect();
                let got = Ball::enclosing(&far).unwrap();
                assert!(far.iter().all(|&q| got.holds(q)), "2^{exp}, seed {seed}");
                let back = got.scaled(-exp);
                assert!(
                    (back.radius - ball.radius).abs() <= 1e-12 * ball.radius,
                    "2^{exp}, seed {seed}: {back:?} against {ball:?}"
                );
                assert!(
                    p.iter().all(|&q| back.holds(q)),
                    "2^{exp}, seed {seed}: a point outside"
                );
                let out = scaled(ball.center + Vec3::X * (1.001 * ball.radius), exp);
                assert!(!got.holds(out), "2^{exp}, seed {seed}");
            }
        }
        let m = f64::MAX;
        let corners = [Point3::new(-m, -m, -m), Point3::new(m, m, m)];
        assert_eq!(Ball::enclosing(&corners), None);
        let one = Ball::enclosing(&corners[..1]).unwrap();
        assert_eq!((one.center, one.radius), (corners[0], 0.0));
    }

    #[test]
    fn known_balls() {
        let cube: Vec<Point3> = (0..8)
            .map(|i| {
                Point3::new(
                    f64::from(i & 1),
                    f64::from(i >> 1 & 1),
                    f64::from(i >> 2 & 1),
                )
            })
            .collect();
        let b = Ball::enclosing(&cube).unwrap();
        assert!(b.center.distance(Point3::new(0.5, 0.5, 0.5)) < 1e-15);
        assert!((b.radius - 3f64.sqrt() / 2.0).abs() < 1e-15);
        let s = 3f64.sqrt();
        let triangle = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-0.5, s / 2.0, 0.0),
            Point3::new(-0.5, -s / 2.0, 0.0),
        ];
        assert!((Ball::enclosing(&triangle).unwrap().radius - 1.0).abs() < 1e-15);
        // An obtuse triangle's ball is its longest side's.
        let obtuse = [
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 0.1, 0.0),
        ];
        assert!((Ball::enclosing(&obtuse).unwrap().radius - 1.0).abs() < 1e-15);
        let tetra = [
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(1.0, -1.0, -1.0),
            Point3::new(-1.0, 1.0, -1.0),
            Point3::new(-1.0, -1.0, 1.0),
        ];
        assert!((Ball::enclosing(&tetra).unwrap().radius - s).abs() < 1e-15);
        // Points in a line and in a plane, repeated points, one point, none.
        let line: Vec<Point3> = (0..10)
            .map(|i| Point3::new(f64::from(i), 2.0 * f64::from(i), 0.0))
            .collect();
        assert!((Ball::enclosing(&line).unwrap().diameter() - 9.0 * 5f64.sqrt()).abs() < 1e-12);
        let square: Vec<Point3> = (0..4)
            .flat_map(|i| [Point3::new(f64::from(i & 1), f64::from(i >> 1), 0.0); 3])
            .collect();
        assert!((Ball::enclosing(&square).unwrap().diameter() - 2f64.sqrt()).abs() < 1e-15);
        let x = Point3::new(1.0, 0.0, 0.0);
        assert_eq!(
            Ball::enclosing(&[x]),
            Some(Ball {
                center: x,
                radius: 0.0
            })
        );
        assert_eq!(Ball::enclosing(&[]), None);
        assert_eq!(Ball::enclosing(&[Point3::new(f64::NAN, 0.0, 0.0)]), None);
    }

    /// The ball's size is the set's own: a rigid motion leaves it, and points crowding one end
    /// do not stretch it (twice the farthest point's distance from the centroid would be
    /// nearly twice the diameter here).
    #[test]
    fn the_size_does_not_move_with_the_points_or_their_crowding() {
        let p = cloud(200, 7);
        let d = Ball::enclosing(&p).unwrap().diameter();
        let (c, s) = (scx_num::fmath::cos(0.7), scx_num::fmath::sin(0.7));
        let moved: Vec<Point3> = p
            .iter()
            .map(|q| {
                Point3::new(
                    c * q.x - s * q.y + 30.0,
                    s * q.x + c * q.y - 12.0,
                    q.z + 5.0,
                )
            })
            .collect();
        assert!((Ball::enclosing(&moved).unwrap().diameter() - d).abs() <= 1e-12 * d);
        let mut crowded = vec![Point3::ORIGIN; 99];
        crowded.push(Point3::new(1.0, 0.0, 0.0));
        assert!((Ball::enclosing(&crowded).unwrap().diameter() - 1.0).abs() < 1e-15);
    }
}
