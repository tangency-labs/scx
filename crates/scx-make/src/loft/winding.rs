// Written for solidcorex. Apache-2.0.
//! How far a curve turns about the straight line between two sections' middles.
//!
//! Seen along that line ([`Sight`]), each point is read off the line at its own height, so a rail
//! and the outlines of the two sections it runs between lie in one plane about one point. Read at
//! places, a rail that turns more than half round between two of them looks as if it turned the
//! other way. Here nothing is read at places: a piece's control points hold it, and where they
//! all lie to one side of the line the piece turns as its ends do, by less than half. Where they
//! don't, the piece is halved ([`Pieces::turn`]).

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::{HomogeneousSpan, bezier_spans_paid};

use super::error::LoftError;
use super::guide::pay;

/// How often a piece is halved at most: past the last bit of its parameter.
const HALVED: u32 = 60;

/// The look along the line between two sections' middles.
pub(super) struct Sight {
    from: Point3,
    /// What a point's vector from `from` is multiplied by for its two coordinates.
    across: [Vec3; 2],
    /// Nearer the line than this, nothing says which way round it a curve goes.
    res: f64,
}

/// A control point seen: its two coordinates times its weight, and the weight.
type Seen = [f64; 3];

impl Sight {
    /// From `from` to `to`, heights along `normal`; `None` where `to` is not above `from`.
    pub(super) fn between(from: Point3, to: Point3, normal: Vec3, res: f64) -> Option<Self> {
        let up = normal.normalized()?.as_vec();
        let way = to - from;
        let high = way.dot(up);
        if high.is_nan() || high <= res {
            return None;
        }
        let least = if up.x.abs() <= up.y.abs() && up.x.abs() <= up.z.abs() {
            Vec3::X
        } else if up.y.abs() <= up.z.abs() {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let x = up.cross(least).normalized()?.as_vec();
        let across = [x, up.cross(x)].map(|e| e - up * (e.dot(way) / high));
        Some(Self { from, across, res })
    }

    /// The angle from `a` to `b` about the line, the shorter way.
    pub(super) fn angle(&self, a: Point3, b: Point3) -> f64 {
        let ([ax, ay, _], [bx, by, _]) = (self.see(a.to_array(), 1.0), self.see(b.to_array(), 1.0));
        fmath::atan2(ax * by - ay * bx, ax * bx + ay * by)
    }

    /// How far `p` is from the line at its own height.
    pub(super) fn off(&self, p: Point3) -> f64 {
        let [x, y, _] = self.see(p.to_array(), 1.0);
        fmath::hypot(x, y)
    }

    fn see(&self, point: [f64; 3], weight: f64) -> Seen {
        let d = Vec3::from_array(point) - (self.from - Point3::ORIGIN) * weight;
        let [x, y] = self.across.map(|e| d.dot(e));
        [x, y, weight]
    }

    /// The angle the piece `p` turns by, where its control points lie to one side of the line by
    /// more than the resolution. A piece halved often enough does wherever the curve stays farther
    /// off than that, and lies [`Sight::on_the_line`] where it comes nearer, however it is cut.
    fn one_side(&self, p: &[Seen]) -> Option<f64> {
        let (&[ax, ay, _], &[bx, by, _]) = (p.first()?, p.last()?);
        let (a, b) = (fmath::hypot(ax, ay), fmath::hypot(bx, by));
        // (by their directions: a weight common to all, however small or large, is no part of it)
        let ([ax, ay], [bx, by]) = ([ax / a, ay / a], [bx / b, by / b]);
        // (half way between them)
        let (x, y) = (ax + bx, ay + by);
        let long = fmath::hypot(x, y);
        (p.iter())
            .all(|&[px, py, w]| (px * x + py * y) / long > self.res * w)
            .then(|| fmath::atan2(ax * by - ay * bx, ax * bx + ay * by))
    }

    /// Whether all of `p` lies within the resolution of the line.
    fn on_the_line(&self, p: &[Seen]) -> bool {
        (p.iter()).all(|&[x, y, w]| fmath::hypot(x, y) <= self.res * w)
    }
}

/// A curve by its polynomial (or rational) pieces.
pub(super) struct Pieces {
    /// Where they begin, and the last ends.
    at: Vec<f64>,
    spans: Vec<HomogeneousSpan<3>>,
}

impl Pieces {
    /// `None` for a curve not clamped.
    pub(super) fn of(
        c: &NurbsCurve<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let Some(spans) = bezier_spans_paid(c, &mut |n| pay(n, budget, stop))? else {
            return Ok(None);
        };
        let at: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
        Ok((at.len() == spans.len() + 1).then_some(Self { at, spans }))
    }

    /// The angle by which the curve turns about the line of `sight` from its parameter `from` to
    /// `to`, whole turns counted; `None` where it comes within the resolution of the line.
    pub(super) fn turn(
        &self,
        sight: &Sight,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LoftError> {
        let (lo, hi) = (from.min(to), from.max(to));
        let first = self.at.partition_point(|&x| x <= lo).saturating_sub(1);
        let mut turned = 0.0;
        let mut left: Vec<(Vec<Seen>, u32)> = Vec::new();
        for (ends, span) in self.at.windows(2).zip(&self.spans).skip(first) {
            let &[a, b] = ends else { continue };
            if a >= hi {
                break;
            }
            pay(work(span.len()), budget, stop)?;
            let seen: Vec<Seen> = span.iter().map(|&(p, w)| sight.see(p, w)).collect();
            let [s, e] = [lo, hi].map(|x| ((x - a) / (b - a)).clamp(0.0, 1.0));
            if e <= s {
                continue;
            }
            let seen = if e < 1.0 { halves(seen, e).0 } else { seen };
            let seen = if s > 0.0 { halves(seen, s / e).1 } else { seen };
            left.push((seen, HALVED));
            while let Some((p, more)) = left.pop() {
                pay(work(p.len()), budget, stop)?;
                if let Some(by) = sight.one_side(&p) {
                    turned += by;
                } else if more == 0 || sight.on_the_line(&p) {
                    return Ok(None);
                } else {
                    let (p, q) = halves(p, 0.5);
                    left.push((q, more - 1));
                    left.push((p, more - 1));
                }
            }
        }
        // (nothing past the largest number is taken for a turn)
        Ok((turned.is_finite()).then_some(if to < from { -turned } else { turned }))
    }
}

/// What cutting a piece of `n` control points reads.
fn work(n: usize) -> usize {
    n.saturating_mul(n)
}

/// The piece before and after `s` of its way (de Casteljau).
fn halves(mut p: Vec<Seen>, s: f64) -> (Vec<Seen>, Vec<Seen>) {
    let mut before = Vec::with_capacity(p.len());
    let mut after = Vec::with_capacity(p.len());
    while let (Some(&a), Some(&b)) = (p.first(), p.last()) {
        before.push(a);
        after.push(b);
        p = (p.iter().zip(p.iter().skip(1)))
            .map(|(&[ax, ay, aw], &[bx, by, bw])| {
                [(ax, bx), (ay, by), (aw, bw)].map(|(a, b)| a + (b - a) * s)
            })
            .collect();
    }
    after.reverse();
    (before, after)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::super::error::LoftError;
    use super::{Pieces, Sight};

    /// The straight line up from (3, -2, 1), leaning by (4, 5) in 10.
    fn sight() -> Sight {
        let from = Point3::new(3.0, -2.0, 1.0);
        let to = from + Vec3::new(4.0, 5.0, 10.0);
        Sight::between(from, to, Vec3::Z, 1e-5).expect("above")
    }

    /// The chords through `n + 1` places of the helix of radius 8 round that line from `from`
    /// degrees by `by`, each of degree `degree`.
    fn helix(from: f64, by: f64, n: usize, degree: usize) -> NurbsCurve<3> {
        let place = |i: usize| {
            let f = i as f64 / n as f64;
            let t = (from + by * f).to_radians();
            [
                3.0 + 4.0 * f + 8.0 * fmath::cos(t),
                -2.0 + 5.0 * f + 8.0 * fmath::sin(t),
                1.0 + 10.0 * f,
            ]
        };
        let (mut knots, mut points) = (vec![0.0; degree + 1], vec![place(0)]);
        for i in 0..n {
            let ([ax, ay, az], [bx, by, bz]) = (place(i), place(i + 1));
            for k in 1..=degree {
                let s = k as f64 / degree as f64;
                points.push([(ax, bx), (ay, by), (az, bz)].map(|(a, b)| a + (b - a) * s));
                knots.push((i + 1) as f64);
            }
        }
        knots.push(n as f64);
        NurbsCurve::new(KnotVector::new(degree, knots).expect("knots"), points, None)
            .expect("a curve")
    }

    /// Whole turns are counted however few chords make them, whatever the chords' degree, over a part
    /// of the curve and back along it.
    #[test]
    fn whole_turns_are_counted() {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        for degree in [1, 3] {
            for (by, n) in [(90.0, 1), (-225.0, 7), (585.0, 4), (-3600.0, 400)] {
                let curve = helix(17.0, by, n, degree);
                let run = Pieces::of(&curve, budget, stop)
                    .expect("runs")
                    .expect("clamped");
                let end = n as f64;
                for (from, to) in [(0.0, end), (end, 0.0)] {
                    let turned = run.turn(&sight(), [from, to], budget, stop);
                    let turned = turned.expect("runs").expect("off the line").to_degrees();
                    let want = by * (to - from) / end;
                    assert!((turned - want).abs() < 1e-9, "{degree} {by}: {turned}");
                }
                let halves = [[0.0, 0.3 * end], [0.3 * end, end]].map(|part| {
                    let turned = run.turn(&sight(), part, budget, stop);
                    turned.expect("runs").expect("off the line").to_degrees()
                });
                let [a, b] = halves;
                assert!((a + b - by).abs() < 1e-9, "{degree} {by}: {a} {b}");
            }
        }
    }

    /// A chord through the line has no turn about it, one beside it by ten times the resolution has.
    #[test]
    fn a_curve_through_the_line_has_no_turn() {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        for (beside, told) in [(0.0, false), (1e-4, true), (-1e-4, true)] {
            let ends = [[-5.0, -2.0 + beside, 1.0], [15.0, 3.0 + beside, 11.0]];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).expect("knots");
            let chord = NurbsCurve::new(knots, ends.to_vec(), None).expect("a chord");
            let run = Pieces::of(&chord, budget, stop)
                .expect("runs")
                .expect("clamped");
            let turned = run.turn(&sight(), [0.0, 1.0], budget, stop).expect("runs");
            assert_eq!(turned.is_some(), told, "{beside}: {turned:?}");
            // (over the one side or over the other)
            let over = turned.map_or(0.0, f64::signum);
            assert_eq!(over, if told { -f64::signum(beside) } else { 0.0 });
        }
    }

    /// A weight common to all control points is no part of the curve, nor of its turn.
    #[test]
    fn a_common_weight_changes_no_turn() {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        for n in [1, 6] {
            let curve = helix(0.0, 60.0 * n as f64, n, 1);
            for weight in [1.0, 1e-170, 1e-165, 1e160, 1e167] {
                let weights = Some(vec![weight; n + 1]);
                let knots = curve.knot_vector().clone();
                let curve = NurbsCurve::new(knots, curve.points().to_vec(), weights);
                let run = Pieces::of(&curve.expect("a curve"), budget, stop)
                    .expect("runs")
                    .expect("clamped");
                let turned = run.turn(&sight(), [0.0, n as f64], budget, stop);
                let turned = turned.expect("runs").expect("off the line").to_degrees();
                assert!(
                    (turned - 60.0 * n as f64).abs() < 1e-9,
                    "{weight} {n}: {turned}"
                );
            }
        }
    }

    /// Whether a line comes too near the middle to turn about it is told by how near it comes, one
    /// resolution, and not by how many chords it is drawn in.
    #[test]
    fn a_line_beside_the_middle_is_told_the_same_however_it_is_cut() {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let sight = Sight::between(Point3::ORIGIN, Point3::new(0.0, 0.0, 30.0), Vec3::Z, 1e-5)
            .expect("a line");
        for (beside, told) in [
            (4.9e-6, false),
            (5.1e-6, false),
            (7.5e-6, false),
            (9.9e-6, false),
            (1.01e-5, true),
            (2e-5, true),
        ] {
            for n in 1..=7_usize {
                let at = |i: usize| {
                    let f = i as f64 / n as f64;
                    [-8.0 + 16.0 * f, beside, 30.0 * f]
                };
                let mut knots = vec![0.0];
                knots.extend((0..=n).map(|i| i as f64));
                knots.push(n as f64);
                let knots = KnotVector::new(1, knots).expect("knots");
                let line = NurbsCurve::new(knots, (0..=n).map(at).collect(), None);
                let run = Pieces::of(&line.expect("a line"), budget, stop)
                    .expect("runs")
                    .expect("clamped");
                let turned = run.turn(&sight, [0.0, n as f64], budget, stop);
                assert_eq!(turned.expect("runs").is_some(), told, "{beside} {n}");
            }
        }
    }

    /// Every piece is paid for before it is read: four times the chords cost four times as much, the
    /// exact grant is enough, one less is not, and a stop comes out as a stop.
    #[test]
    fn a_long_curve_is_paid_for() {
        let stop = Stop::new();
        let cost = |n: usize| {
            let curve = helix(0.0, 3600.0, n, 1);
            let free = &mut Budget::unlimited();
            let run = Pieces::of(&curve, free, &stop)
                .expect("runs")
                .expect("clamped");
            let all = [0.0, n as f64];
            let mut budget = Budget::new(1 << 40);
            run.turn(&sight(), all, &mut budget, &stop).expect("runs");
            let used = budget.used();
            let mut exact = Budget::new(used);
            assert!(run.turn(&sight(), all, &mut exact, &stop).is_ok());
            for grant in [0, used / 2, used - 1] {
                let short = run.turn(&sight(), all, &mut Budget::new(grant), &stop);
                assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
            }
            let set = Stop::new();
            set.set();
            let stopped = run.turn(&sight(), all, &mut Budget::unlimited(), &set);
            assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
            used
        };
        assert_eq!(cost(4000), 4 * cost(1000));
    }
}
