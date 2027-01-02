// Written for solidcorex. Apache-2.0.
//! How far the offset of a Bezier piece moves when one of its ends is moved a little
//! ([`moved_end_bound`]): a sketch's Offset leaves out a piece too short to offset, moves its
//! neighbour's end over the gap, and may do so only while the offset stays within its tolerance.
//!
//! **The bound.** `B` has degree `n` and its last control point moves by `s`: the piece becomes
//! `B + t^n s` and its derivative `B' + n t^(n-1) s`. The offset is `B + d N`, `N` the unit normal to
//! the right of the unit tangent `T`, so a point of it moves by `t^n s + d (N~ - N)`. The normal
//! turns by the angle `a` the tangent does. While the change of the derivative is shorter than the
//! derivative, `a` is under a right angle and
//!
//! ```text
//! sin a = n t^(n-1) (T x s) / |B' + n t^(n-1) s|,    N~ - N = sin a T - (1 - cos a) N,
//! ```
//!
//! so the move is `t^n (s . T) + d sin a` along the tangent and `-t^n (T x s) - d (1 - cos a)` along
//! the normal. Each length and product here is enclosed over a stretch of the piece from the Bezier
//! points of `B'`, and the stretch with the largest bound is halved until the bound is within a
//! hundredth of a move the offset does make, or there are 256 of them. All of it is outward
//! rounded, from the exact difference of the end's two places, so it holds far from the origin too.
//!
//! **What is refused.** Neither piece may stop, and neither offset may have a cusp or run back:
//! there the offset is not one smooth curve, and what a trim of it leaves is not bounded by how far
//! its points move.

use core::fmt;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::fmath::{hypot, powi};
use scx_num::interval::Ivl;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::hermite::{P2, bends, halved, runs_on, take_one};
use crate::End;

/// Why [`moved_end_bound`] has no bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoBound {
    /// Fewer than two control points, more than [`MAX_MOVED_DEGREE`]` + 1`, or a number that is not
    /// finite.
    Input,
    /// The piece as given is not proved to run on with its offset: it may stop, or its offset may
    /// have a cusp.
    GivenFolds,
    /// The piece with its end moved is not proved to run on with its offset.
    MovedFolds,
    /// The move is no small one for this piece: somewhere it is not proved to change the piece's
    /// derivative by less than its size, so its direction may turn by any angle.
    MoveTooLarge,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
}

impl NoBound {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Input => "moved_end_input",
            Self::GivenFolds => "moved_end_given_folds",
            Self::MovedFolds => "moved_end_moved_folds",
            Self::MoveTooLarge => "moved_end_move_too_large",
            Self::Exhausted(e) => e.name(),
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for NoBound {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Input => f.write_str("the piece, its new end or the distance is no input"),
            Self::GivenFolds => f.write_str("the piece may stop, or its offset have a cusp"),
            Self::MovedFolds => {
                f.write_str("the piece with its end moved may stop, or its offset have a cusp")
            }
            Self::MoveTooLarge => f.write_str("the end moves too far for the size of the piece"),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped => Stopped.fmt(f),
        }
    }
}

impl std::error::Error for NoBound {}

/// The highest degree of a piece [`moved_end_bound`] takes. The proof that nothing folds weighs its
/// coefficients by the binomials of twice the degree, which are whole doubles up to here.
pub const MAX_MOVED_DEGREE: usize = 28;

/// The most stretches a piece is cut into for the bound.
const MAX_STRETCHES: usize = 256;

/// The most spans and halves the four proofs that nothing folds read, of one curve.
const MAX_FOLD_WORK: usize = 4096;

/// How near the bound is brought to a move the offset makes.
const NEAR: f64 = 1.01;

/// A stretch of the piece, `width` long up to `to`, with its derivative's Bezier points, and the bound over it.
struct Stretch {
    to: f64,
    width: f64,
    d1: Vec<[Ivl; 2]>,
    /// Infinite where the move is not proved small there.
    bound: f64,
}

/// The move asked about: the shift of the end, the piece's degree and the offset's distance.
struct Move {
    shift: [Ivl; 2],
    degree: usize,
    distance: f64,
}

fn dot(a: [Ivl; 2], b: [Ivl; 2]) -> Ivl {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: [Ivl; 2], b: [Ivl; 2]) -> Ivl {
    a[0] * b[1] - a[1] * b[0]
}

/// The larger of the two ends as a point.
fn top(x: Ivl) -> Ivl {
    Ivl::from(x.hi)
}

/// `x` to the power `n`.
fn power(x: Ivl, n: usize) -> Ivl {
    (0..n).fold(Ivl::from(1.0), |p, _| p * x)
}

impl Move {
    /// The farthest a point of the offset moves, over the stretch `[from, to]` where the derivative
    /// has the Bezier points `d1`.
    fn bound(&self, [from, to]: [f64; 2], d1: &[[Ivl; 2]]) -> f64 {
        let one = Ivl::from(1.0);
        let size = top(dot(self.shift, self.shift).sqrt());
        // the derivative keeps at least `ahead` along its mean way, and is no longer than its points
        let mean = d1
            .iter()
            .fold([0.0; 2], |s, q| [s[0] + q[0].mid(), s[1] + q[1].mid()]);
        let mean = mean.map(Ivl::from);
        let ahead = d1
            .iter()
            .map(|q| dot(*q, mean).lo)
            .fold(f64::INFINITY, f64::min);
        let least = (Ivl::from(ahead) / dot(mean, mean).sqrt()).lo;
        let most = d1.iter().map(|q| dot(*q, *q).sqrt().hi).fold(0.0, f64::max);
        let powers = |n: usize| power(from.into(), n).hull(power(to.into(), n));
        let rate = Ivl::from(self.degree as f64) * powers(self.degree - 1);
        let change = (rate * size).hi;
        let shortest = (Ivl::from(least) - Ivl::from(change)).lo;
        // not-a-number is no proof either
        if !(least > 0.0 && shortest > 0.0) {
            return f64::INFINITY;
        }
        let speed = Ivl::new(least, most.max(least));
        let moved = Ivl::new(shortest, (Ivl::from(speed.hi) + Ivl::from(change)).hi);
        // the shift along the tangent and across it: a mean of what it is to the Bezier points
        let to_shift = |f: fn([Ivl; 2], [Ivl; 2]) -> Ivl| {
            let all = d1.iter().map(|q| f(*q, self.shift)).reduce(Ivl::hull);
            (all.unwrap_or_else(Ivl::whole) / speed).narrowed(Ivl::new(-size.hi, size.hi))
        };
        let (along, across) = (to_shift(dot), to_shift(cross));
        let sine = (rate * across / moved).narrowed(Ivl::new(-1.0, 1.0));
        let cosine = (one - sine.square()).narrowed(Ivl::new(0.0, 1.0)).sqrt();
        // 1 - cos a = sin^2 a / (1 + cos a)
        let back = sine.square() / (one + cosine);
        let slip = Ivl::from(self.distance);
        let share = powers(self.degree);
        let ahead = share * along + slip * sine;
        let aside = share * across + slip * back;
        let bound = (Ivl::from(ahead.mag()).square() + Ivl::from(aside.mag()).square()).sqrt();
        if bound.hi >= 0.0 {
            bound.hi
        } else {
            f64::INFINITY
        }
    }

    /// How far the offset's point at `t` moves, the derivative there `d1`: no bound, a size to
    /// compare one with.
    fn at(&self, t: f64, d1: [Ivl; 2]) -> f64 {
        let s = self.shift.map(Ivl::mid);
        let d = d1.map(Ivl::mid);
        let raise = powi(t, i32::try_from(self.degree - 1).unwrap_or(0));
        let rate = self.degree as f64 * raise;
        let normal = |v: [f64; 2]| {
            let l = hypot(v[0], v[1]);
            [v[1] / l, -v[0] / l]
        };
        let (n, m) = (normal(d), normal([d[0] + rate * s[0], d[1] + rate * s[1]]));
        hypot(
            raise * t * s[0] + self.distance * (m[0] - n[0]),
            raise * t * s[1] + self.distance * (m[1] - n[1]),
        )
    }
}

/// The Bezier piece `controls` as a curve over `[0, 1]`.
fn piece(controls: &[P2]) -> Option<NurbsCurve<2>> {
    let n = controls.len();
    let knots = [vec![0.0; n], vec![1.0; n]].concat();
    NurbsCurve::new(
        KnotVector::new(n.checked_sub(1)?, knots).ok()?,
        controls.to_vec(),
        None,
    )
    .ok()
}

/// Whether nothing folds of `curve` and its offset, the work charged as it is done.
fn proved(curve: &NurbsCurve<2>, distance: f64, budget: &mut Budget) -> Result<bool, NoBound> {
    let have = usize::try_from(budget.remaining()).unwrap_or(usize::MAX);
    let most = have.min(MAX_FOLD_WORK);
    let mut left = most;
    let proved = runs_on(curve, distance, &mut || take_one(&mut left));
    budget.record((most - left) as u64);
    if !proved && left == 0 && have < MAX_FOLD_WORK {
        // what the budget cut short is not the curve's fault
        budget.charge(1).map_err(NoBound::Exhausted)?;
    }
    Ok(proved)
}

/// No less than the distance any point of a Bezier piece's offset moves when the piece's control
/// point at `end` is moved to `to`: for every parameter `t`, the point at `t` of the offset of the
/// moved piece is within the answer of the point at `t` of the offset of the piece as given. So
/// each of the two offsets lies whole within that of the other, and their ends within it too.
///
/// `controls` are the control points of a polynomial piece of any degree from 1, in the sketch's
/// units, and `distance` is the offset's, in the same: positive to the right of the way the piece
/// runs, negative to its left (as [`super::hermite`]). The answer is a length in those units, proved
/// with all rounding included, and brought to within a
/// hundredth of the farthest move (a larger one where 256 stretches are too few). It can be
/// added up over several moves of one piece.
///
/// The piece may be of degree [`MAX_MOVED_DEGREE`] at most; more control points are refused unread.
///
/// ```
/// use scx_curve::{End, offset_moved_end::moved_end_bound};
/// use scx_num::budget::{Budget, Stop};
///
/// // A straight piece 10 long, its end moved 0.001 aside: the offset by 2 turns with it.
/// let line = [[0.0, 0.0], [10.0, 0.0]];
/// let bound =
///     moved_end_bound(&line, End::End, [10.0, 1e-3], 2.0, &mut Budget::new(1_000), &Stop::new());
/// // the end moves 0.001 across and 2 sin(0.0001) along
/// let truth = 1e-3_f64.hypot(2e-4);
/// assert!((truth * (1.0 - 1e-6)..truth * 1.02).contains(&bound.unwrap()));
/// ```
///
/// # Errors
///
/// [`NoBound`]: the piece, before or after, may stop or its offset have a cusp; the move is not
/// small beside the piece; or the input, the budget or the caller ended it. The budget pays a unit
/// for each stretch looked at.
pub fn moved_end_bound(
    controls: &[P2],
    end: End,
    to: P2,
    distance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, NoBound> {
    // before the points are read or copied: there may be any number of them
    if !(2..=MAX_MOVED_DEGREE + 1).contains(&controls.len()) {
        return Err(NoBound::Input);
    }
    let finite = controls
        .iter()
        .chain([&to])
        .flatten()
        .all(|x| x.is_finite());
    let mut moved = controls.to_vec();
    let place = match end {
        End::Start => moved.first_mut(),
        End::End => moved.last_mut(),
    };
    let place = place
        .filter(|_| finite && distance.is_finite())
        .ok_or(NoBound::Input)?;
    let shift = [
        Ivl::difference(to[0], place[0]),
        Ivl::difference(to[1], place[1]),
    ];
    *place = to;
    let given = piece(controls).ok_or(NoBound::Input)?;
    let moved = piece(&moved).ok_or(NoBound::Input)?;
    for (curve, folds) in [(&given, NoBound::GivenFolds), (&moved, NoBound::MovedFolds)] {
        stop.check().map_err(|_| NoBound::Stopped)?;
        if !proved(curve, distance, budget)? {
            return Err(folds);
        }
    }
    if shift == [Ivl::from(0.0); 2] {
        return Ok(0.0);
    }
    let mut d1 = bends(&given, given.degree()).ok_or(NoBound::Input)?.d1;
    if end == End::Start {
        // run back from its other end: the same points and moves, the sides changed over
        d1.reverse();
        d1 = d1.into_iter().map(|q| q.map(|x| -x)).collect();
    }
    let asked = Move {
        shift,
        degree: given.degree(),
        distance: if end == End::Start {
            -distance
        } else {
            distance
        },
    };
    // the farthest move met at the end of a stretch
    let mut met = 0.0_f64;
    let mut open: Vec<Stretch> = Vec::new();
    let mut next = vec![(1.0, 1.0, d1)];
    loop {
        for (to, width, d1) in next {
            budget.charge(1).map_err(NoBound::Exhausted)?;
            stop.check().map_err(|_| NoBound::Stopped)?;
            let made = d1.last().map_or(0.0, |last| asked.at(to, *last));
            met = if made > met { made } else { met };
            let bound = asked.bound([to - width, to], &d1);
            open.push(Stretch {
                to,
                width,
                d1,
                bound,
            });
        }
        let bounds = open.iter().enumerate().map(|(i, s)| (i, s.bound));
        let widest = bounds.reduce(|a, b| if b.1 > a.1 { b } else { a });
        let bound = widest.map_or(0.0, |(_, bound)| bound);
        if bound <= NEAR * met || bound == 0.0 || open.len() >= MAX_STRETCHES {
            return if bound.is_finite() {
                Ok(bound)
            } else {
                Err(NoBound::MoveTooLarge)
            };
        }
        let Some(s) = widest.map(|(i, _)| open.swap_remove(i)) else {
            return Err(NoBound::Input);
        };
        let [l, r] = halved(&s.d1);
        let half = 0.5 * s.width;
        next = vec![(s.to - half, half, l), (s.to, half, r)];
    }
}
