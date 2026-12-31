// Written for solidcorex. Apache-2.0.
//! The turn of a swept wall's normal at a joint, where the rate the section is carried at jumps
//! (PF6801; [`Walk::creased`](crate::path_sweep) reads it).
//!
//! The section at the joint is the drawn profile's affine image `X(p) = o + x p_x + y p_y`,
//! one on both sides; what jumps is how it moves on, `V(p) = o' + x' p_x + y' p_y` per unit of
//! path ([`Rate`]), whatever law, rail or ramp moves it. With `T` the drawn outline's tangent,
//! `d = x T_x + y T_y` runs along the section and the wall's normal is along `N = d x V`
//! before and `N' = d x V'` after. Both are square to `d`, so `N x N' = d (d . (V x V'))`, and
//! the wall turns by the angle whose tangent is
//!
//! `|d| |d . (V x V')| / (N . N')`, less than a quarter turn where `N . N' > 0`.
//!
//! Nothing is dropped and no term is taken by size before they are added: what is common to
//! both sides leaves `d . (V x V')` by itself (a disc about the path twisted across a joint
//! where the path's curvature jumps keeps `V` and `V'` in the plane of `d` and the path's
//! tangent: exactly none). On a rational Bezier span of the outline (`p = P / W`, `T` along
//! `P' W - P W'`) the three are polynomials, read by their Bernstein coefficients over pieces
//! of the span, the rounding of their products charged ([`wall_turn`]).

use scx_num::certified::gamma;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::bezier::bezier_spans;
use scx_planar::Segment;

/// How a section moves per unit of the path's length: `V(p) = origin + x p_x + y p_y` at the
/// drawn point `p`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rate {
    pub(crate) origin: Vec3,
    pub(crate) x: Vec3,
    pub(crate) y: Vec3,
    /// How far rounding may put `origin` off, and each of `x` and `y`: the path's curvature, a
    /// rail's crossing and heading and the quotients they go through.
    pub(crate) unsure: [f64; 2],
}

impl Rate {
    /// Whether the section moves on by the very rate it came by. Any difference is [`wall_turn`]'s
    /// to read, on the outline: at a point drawn far off, or where the wall hardly leaves its
    /// section, a small one turns the wall by much.
    pub(crate) fn runs_on(&self, after: &Self) -> bool {
        self.origin == after.origin && self.x == after.x && self.y == after.y
    }

    /// The rate of the section `size` times as large about its origin, which grows by `grows` per unit
    /// of path: its axes are `size` times the whole one's `axes`.
    pub(crate) fn sized(&self, (size, grows): (f64, f64), axes: (Vec3, Vec3)) -> Self {
        let x = self.x * size + axes.0 * grows;
        let y = self.y * size + axes.1 * grows;
        let far = (axes.0.length() + axes.1.length()) * grows.abs();
        Self {
            origin: self.origin,
            x,
            y,
            unsure: [
                self.unsure[0],
                self.unsure[1] * size + gamma(8) * (far + x.length() + y.length()),
            ],
        }
    }

    /// How far the velocity may be off at `|p_x| + |p_y| = far`.
    pub(crate) fn off(&self, far: f64) -> f64 {
        self.unsure[0] + self.unsure[1] * far
    }
}

/// The drawn outline's rational Bezier spans, homogeneous `(W x, W y, W)`, and an open chain's
/// two free ends.
#[derive(Debug, Clone)]
pub(crate) struct Outline {
    spans: Vec<Vec<[f64; 3]>>,
    ends: Vec<Point2>,
}

/// A wall's turn at a joint, bounded over the outline ([`wall_turn`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct WallTurn {
    /// The tangent of the angle, at most.
    pub(crate) tangent: f64,
    /// How far the wall's own velocity steps off its tangent plane, at most.
    pub(crate) step: f64,
}

/// What [`wall_turn`] reads of a joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum JointTurn {
    /// Under the limit all round, proved.
    Under(WallTurn),
    /// At the limit or past it where the wall was read.
    Creased,
    /// Not told from the limit: cut as a crease is, and no crease is shown.
    Untold,
}

/// The pieces a span is halved into at most, as a depth: past it the turn is not told. The
/// bound is over by about a piece's share of the span, so only a turn within a few thousandths
/// of the limit goes so deep, and only where it is that near.
const DEPTH: usize = 12;

impl Outline {
    /// The outline of `loops`, `open` for a chain's one run; `None` where a segment has no rational form or a weight is not
    /// positive.
    pub(crate) fn of(loops: &[&[Segment]], open: bool) -> Option<Self> {
        let mut spans = Vec::new();
        for s in loops.iter().copied().flatten() {
            if let Segment::Line { start, end } = *s {
                spans.push(vec![[start.x, start.y, 1.0], [end.x, end.y, 1.0]]);
                continue;
            }
            let (curve, over) = s.to_curve().ok()?;
            for span in bezier_spans(&curve.nurbs_over(over)?)? {
                if span.iter().any(|&(_, w)| w.is_nan() || w <= 0.0) {
                    return None;
                }
                spans.push(span.into_iter().map(|([x, y], w)| [x, y, w]).collect());
            }
        }
        let mut ends = Vec::new();
        for run in loops.iter().filter(|_| open) {
            let (first, last) = (run.first()?, run.last()?);
            if !matches!(first, Segment::Circle { .. }) {
                ends.extend([first.start(), last.end()]);
            }
        }
        Some(Self { spans, ends })
    }

    /// The control points of every span: their hull holds the outline.
    fn controls(&self) -> impl Iterator<Item = Point2> + '_ {
        self.spans
            .iter()
            .flatten()
            .map(|&[x, y, w]| Point2::new(x / w, y / w))
    }
}

/// `n` choose `k`.
fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// The product of two polynomials in Bernstein form.
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.0; m + n + 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            if let Some(c) = out.get_mut(i + j) {
                *c += ai * bj * (choose(m, i) * choose(n, j) / choose(m + n, i + j));
            }
        }
    }
    out
}

/// A vector polynomial in Bernstein form, by components.
type Poly3 = [Vec<f64>; 3];

fn minus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a - b).collect()
}

fn dot([ax, ay, az]: &Poly3, [bx, by, bz]: &Poly3) -> Vec<f64> {
    let (x, y, z) = (times(ax, bx), times(ay, by), times(az, bz));
    x.iter()
        .zip(&y)
        .zip(&z)
        .map(|((x, y), z)| x + y + z)
        .collect()
}

fn cross([ax, ay, az]: &Poly3, [bx, by, bz]: &Poly3) -> Poly3 {
    [
        minus(&times(ay, bz), &times(az, by)),
        minus(&times(az, bx), &times(ax, bz)),
        minus(&times(ax, by), &times(ay, bx)),
    ]
}

fn components(points: impl Iterator<Item = Vec3>) -> Poly3 {
    let mut out: Poly3 = [Vec::new(), Vec::new(), Vec::new()];
    for v in points {
        out[0].push(v.x);
        out[1].push(v.y);
        out[2].push(v.z);
    }
    out
}

/// The two halves of a polynomial in Bernstein form (de Casteljau).
fn halved(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let [left, right] =
        scx_num::de_casteljau::split_by(c, |&a, &b| [a, b].into_iter().sum::<f64>() * 0.5);
    (left, right)
}

fn most(c: &[f64]) -> f64 {
    c.iter().fold(0.0, |m, x| m.max(x.abs()))
}

/// A bound of the turn of the walls of `outline` at a joint, their section carried by the
/// drawn plane's axes `x` and `y`, moving on at `before` and `after` on its two sides (module
/// docs), against `smooth`, the tangent of the angle under which walls run on ([`JointTurn`]).
///
/// Each span is read whole, then halved while its bound is not under `smooth`, or is over
/// twice the turn at its middle (three times at most for that: only the stations beside the
/// joint read how small the bound is).
pub(crate) fn wall_turn(
    outline: &Outline,
    (x, y): (Vec3, Vec3),
    [before, after]: [&Rate; 2],
    smooth: f64,
) -> JointTurn {
    let speed = outline
        .controls()
        .map(|p| (after.origin + after.x * p.x + after.y * p.y).length())
        .fold(0.0, f64::max);
    let mut turn = 0.0_f64;
    // a free end's track is an edge of the sheet: it may turn within the wall, which stays
    // smooth (a chain drawn in the path's own plane sweeps a flat sheet with a cornered edge)
    for p in &outline.ends {
        let at = |r: &Rate| r.origin + r.x * p.x + r.y * p.y;
        let (v0, v1) = (at(before), at(after));
        // each off by a few roundings of its terms before they cancel, and by its rate's own
        let far = p.x.abs() + p.y.abs();
        let off = |r: &Rate| {
            let size = r.origin.length() + r.x.length().max(r.y.length()) * far;
            gamma(16) * size + r.off(far)
        };
        let (e0, e1) = (off(before), off(after));
        let slack =
            gamma(16) * v0.length() * v1.length() + e0 * v1.length() + e1 * v0.length() + e0 * e1;
        let on = v0.dot(v1) - slack;
        let bound = (v0.cross(v1).length() + slack) / on * (1.0 + gamma(8));
        if !(on > 0.0 && bound < smooth) {
            let creased = v0.cross(v1).length() >= smooth * v0.dot(v1);
            return if creased {
                JointTurn::Creased
            } else {
                JointTurn::Untold
            };
        }
        turn = turn.max(bound);
    }
    for span in &outline.spans {
        let n = span.len() - 1;
        let px: Vec<f64> = span.iter().map(|&[x, _, _]| x).collect();
        let py: Vec<f64> = span.iter().map(|&[_, y, _]| y).collect();
        let w: Vec<f64> = span.iter().map(|&[_, _, w]| w).collect();
        let slope = |c: &[f64]| -> Vec<f64> {
            c.iter()
                .zip(c.iter().skip(1))
                .map(|(a, b)| (b - a) * n as f64)
                .collect()
        };
        // the drawn tangent's direction, `P' W - P W'`
        let along = |p: &[f64]| minus(&times(&slope(p), &w), &times(p, &slope(&w)));
        let (tx, ty) = (along(&px), along(&py));
        let d = components(tx.iter().zip(&ty).map(|(&a, &b)| x * a + y * b));
        let moved = |r: &Rate| {
            components(
                span.iter()
                    .map(|c| r.origin * c[2] + r.x * c[0] + r.y * c[1]),
            )
        };
        let (v0, v1) = (moved(before), moved(after));
        let (n0, n1) = (cross(&d, &v0), cross(&d, &v1));
        let (dd, across, on) = (dot(&d, &d), dot(&d, &cross(&v0, &v1)), dot(&n0, &n1));
        // the most each factor's own terms sum to before any cancels: the products' rounding
        // is within a few operations a coefficient of these
        let size = |r: &Rate| {
            span.iter()
                .map(|c| {
                    r.origin.length() * c[2] + r.x.length() * c[0].abs() + r.y.length() * c[1].abs()
                })
                .fold(0.0, f64::max)
        };
        let tangent = 4.0 * n as f64 * most(&w) * (x.length() * most(&px) + y.length() * most(&py));
        let (s0, s1) = (size(before), size(after));
        let velocity = s0 * s1;
        // the rates' own rounding, on the spans' homogeneous points
        let far = most(&px) + most(&py);
        let off = |r: &Rate| r.unsure[0] * most(&w) + r.unsure[1] * far;
        let (e0, e1) = (off(before), off(after));
        let unsure = e0 * s1 + e1 * s0 + e0 * e1;
        // operations deep: a product of Bernstein forms of degree `m`, `n` or less adds `n + 8`,
        // three in a row (`d`, a cross, a dot) with their sums under `3 n + 60`, each halving `2
        // n'` at the product's degree `n' <= 6 n`, [`DEPTH`] of them `144 n`; no triple product
        // of the factors has more than six terms, each at most the three sizes' product
        let rounding = gamma(60 + 147 * n);
        let (slack_across, slack_on) = (
            tangent * (6.0 * rounding * velocity + unsure),
            tangent * tangent * (6.0 * rounding * velocity + unsure),
        );
        let slack_dd = 3.0 * rounding * tangent * tangent;
        let mut pieces = vec![(dd, across, on, 0)];
        while let Some((dd, across, on, depth)) = pieces.pop() {
            let ahead = on.iter().copied().fold(f64::INFINITY, f64::min) - slack_on;
            let bound = (most(&dd) + slack_dd).sqrt() * (most(&across) + slack_across) / ahead
                * (1.0 + gamma(8));
            let told = ahead > 0.0 && bound < smooth;
            let (halves_dd, halves_across, halves_on) = (halved(&dd), halved(&across), halved(&on));
            let last = |c: &[f64]| c.last().copied().unwrap_or(f64::NAN);
            let middle = last(&halves_dd.0).max(0.0).sqrt() * last(&halves_across.0).abs()
                / last(&halves_on.0);
            let floor = slack_across * most(&dd).sqrt() / ahead;
            if told && (depth >= 3 || bound <= 2.0 * middle + 4.0 * floor) {
                turn = turn.max(bound);
                continue;
            }
            if !told && (last(&halves_on.0) <= 0.0 || middle >= smooth) {
                return JointTurn::Creased;
            }
            if !told && depth >= DEPTH {
                return JointTurn::Untold;
            }
            pieces.push((halves_dd.0, halves_across.0, halves_on.0, depth + 1));
            pieces.push((halves_dd.1, halves_across.1, halves_on.1, depth + 1));
        }
    }
    // `V'` steps off the tangent plane of `V` by `|N'| / |d|` times the sine, `|N'| <= |d| |V'|`
    JointTurn::Under(WallTurn {
        tangent: turn,
        step: turn * speed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;
    use scx_num::frame::Sense;

    const HALF_DEGREE: f64 = 0.5 * core::f64::consts::PI / 180.0;

    /// The most a wall of a disc of radius `r` turns by, read at 3600 of its points from the two
    /// velocities themselves.
    fn read(r: f64, (x, y): (Vec3, Vec3), sides: [&Rate; 2]) -> f64 {
        (0..3600_u32)
            .map(|i| {
                let (s, c) = fmath::sin_cos(f64::from(i) * core::f64::consts::PI / 1800.0);
                let d = y * c - x * s;
                let [a, b] = sides.map(|q| d.cross(q.origin + q.x * (r * c) + q.y * (r * s)));
                fmath::atan2(a.cross(b).length(), a.dot(b))
            })
            .fold(0.0, f64::max)
    }

    /// PF6801 (t2 1222zD): rates that differ by 1e-14 are not one on an outline drawn 1e12 away:
    /// there the wall's velocity steps by 0.01 of the path's, a turn of 0.57 degrees.
    #[test]
    fn a_hair_between_two_rates_turns_a_wall_drawn_far_off() {
        let far = 1e12;
        let wall = [Segment::line(Point2::new(far, 0.0), Point2::new(far, 1.0))];
        let outline = Outline::of(&[&wall], false).unwrap();
        let rate = |x: f64| Rate {
            origin: Vec3::X,
            x: Vec3::Z * x,
            y: Vec3::ZERO,
            unsure: [0.0; 2],
        };
        let (before, after) = (rate(0.0), rate(1e-14));
        assert!(before.runs_on(&before) && !before.runs_on(&after));
        let turn = wall_turn(
            &outline,
            (Vec3::Z, Vec3::Y),
            [&before, &after],
            fmath::tan(HALF_DEGREE),
        );
        assert_eq!(turn, JointTurn::Creased);
    }

    /// PF6801: the bound holds the turn read point by point, is less than twice it, and is
    /// told to a two hundredth of the limit, on a disc leaning off a straight that runs into a bend, twisted and sized or not, up to the
    /// half degree; past it none is given. Square to the path a twisted disc slides round in
    /// its own wall and turns by nothing.
    #[test]
    fn the_bound_of_a_wall_s_turn_is_the_turn() {
        let r = 1.54;
        let circle = [Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
        let outline = Outline::of(&[&circle], false).unwrap();
        let smooth = fmath::tan(HALF_DEGREE);
        let k = Vec3::Y * 0.195_712;
        for (twist, grow) in [(0.0, 0.0), (0.4, 0.0), (0.0, 0.05), (-0.7, -0.03)] {
            for lean in [0.0_f64, 0.3, 0.8, 1.0, 1.1, 1.15, 1.17, 1.3, 2.0, 70.0] {
                let (s, c) = fmath::sin_cos(lean.to_radians());
                let axes = (Vec3::Z, Vec3::new(c, s, 0.0).cross(Vec3::Z));
                let rate = |k: Vec3| {
                    let turn = Vec3::X.cross(k) + Vec3::X * twist;
                    let of = |v: Vec3| turn.cross(v) + (v - Vec3::X * v.x) * grow;
                    Rate {
                        origin: Vec3::X,
                        x: of(axes.0),
                        y: of(axes.1),
                        unsure: [0.0; 2],
                    }
                };
                let sides = [&rate(Vec3::ZERO), &rate(k)];
                let truth = read(r, axes, sides);
                let bound = wall_turn(&outline, axes, sides, smooth);
                let what = format!("{twist} {grow} {lean}: {} {bound:?}", truth.to_degrees());
                if truth >= HALF_DEGREE {
                    assert!(!matches!(bound, JointTurn::Under(_)), "{what}");
                } else if truth < 0.995 * HALF_DEGREE {
                    let JointTurn::Under(WallTurn { tangent: got, .. }) = bound else {
                        panic!("{what}");
                    };
                    assert!(got >= fmath::tan(truth), "{what}");
                    assert!(got <= 2.0 * fmath::tan(truth) + 1e-9, "{what}");
                }
            }
        }
    }
}
