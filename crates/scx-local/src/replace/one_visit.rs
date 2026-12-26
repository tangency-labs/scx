// Written for solidcorex. Apache-2.0.
//! Whether a closed NURBS curve comes near a point once: the parameters where it is within a
//! distance of the point are proved to be one interval, read round the closure
//! ([`comes_by_once`], row `PF9435`).
//!
//! With `N` and `w` a span's numerator about the point and its weight, both in Bernstein form,
//! the curve is within `near` exactly where `F = |N|^2 - near^2 w^2` is not above 0. `F` is a
//! polynomial, and one whose coefficients change sign at most once has at most one root inside
//! the piece (Descartes' rule), so the signs of `F` at the piece's two ends tell the whole piece: in
//! all along, out all along, or one crossing. A piece whose coefficients may change more often is
//! halved. The halves are taken in the span's own share, not in the curve's parameter, so a span with
//! no double inside it is halved as any other.
//!
//! The signs at the joints, in order round the loop, are then the visits: one visit is one way in
//! and one way out. A joint whose sign is not proved is passed only between an end in and an end
//! out, where it is on the crossing itself; anywhere else the curve may just reach the distance
//! there, and the answer is no.
//!
//! Two pieces that meet inside the curve read one value at their joint. The curve's two ends do
//! not: they may evaluate to the same doubles and stand, as stored, on different sides of the
//! distance. So a sign not proved there is taken for one only where the two ends are exactly one
//! point ([`shut_exactly`]); otherwise both must be proved, and the same.

use scx_curve::{CurveError, bezier_controls};
use scx_num::budget::{Budget, Stop};
use scx_num::eft::two_prod;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::binomial;

use crate::error::LocalError;

/// How often a span is halved at most. A piece this short is below the rounding of the span's
/// own control points (2^-53 of them), so halving it again shows nothing new.
const HALVINGS: u32 = 60;

/// How many pieces are looked at beside the spans themselves. A crossing takes two a halving,
/// and a visit has two crossings and a nearest place: a few hundred.
const PIECES: usize = 4096;

/// A Bezier piece's control points: the weighted point about the vertex, and the weight.
type Piece = Vec<([Ivl; 3], Ivl)>;

/// Whether the distance less `near` is proved below 0 (`In`), above 0 (`Out`), or neither.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    In,
    Out,
    Unproved,
}

/// Whether the closed curve `n` is proved to come within `near` of `point` on one run alone,
/// the run through its closure counted as one. `false` where it is not proved: a second visit, a
/// curve that never leaves or never comes, one that just reaches the distance, a weight not
/// positive, or the work limit.
///
/// # Errors
///
/// Only the budget running out, or a stop.
pub(super) fn comes_by_once(
    n: &NurbsCurve<3>,
    point: Point3,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let about = [point.x, point.y, point.z];
    let reach = Ivl::from(near).square();
    let mut joints: Vec<Side> = Vec::new();
    let mut pieces = PIECES;
    let d = n.domain();
    for (span, ends) in n.knots().windows(2).enumerate() {
        let &[a, b] = ends else { continue };
        if a >= b || a < d.min() || b > d.max() {
            continue;
        }
        let Some(whole) = bezier_controls(n, span, about) else {
            return Ok(false);
        };
        // the lower half next, so the joints come in order
        let mut todo = vec![(whole, 0)];
        while let Some((piece, halved)) = todo.pop() {
            stop.check().map_err(|_| LocalError::Stopped)?;
            budget.charge(1).map_err(CurveError::Exhausted)?;
            let Some(signs) = signs(&piece, reach) else {
                return Ok(false);
            };
            if changes(&signs) <= 1 {
                let (Some(&first), Some(&last)) = (signs.first(), signs.last()) else {
                    return Ok(false);
                };
                if !meet(&mut joints, first) {
                    return Ok(false);
                }
                joints.push(last);
                continue;
            }
            if halved == HALVINGS || pieces == 0 {
                return Ok(false);
            }
            pieces -= 1;
            let (low, high) = halves(piece);
            todo.push((high, halved + 1));
            todo.push((low, halved + 1));
        }
    }
    // the closure is one joint, where its two readings are of one point or both are proved
    let Some(last) = joints.pop() else {
        return Ok(false);
    };
    let Some(first) = joints.first_mut() else {
        return Ok(false);
    };
    if shut_exactly(n) {
        let Some(shut) = same_place(last, *first) else {
            return Ok(false);
        };
        *first = shut;
    } else if last != *first || last == Side::Unproved {
        return Ok(false);
    }
    Ok(one_run(&joints))
}

/// The signs of the coefficients of `|N|^2 - reach w^2` over `piece`, each coefficient times the
/// binomial it is over, which is positive. `None` for a weight not proved positive, or a
/// degree whose binomials are not doubles.
fn signs(piece: &Piece, reach: Ivl) -> Option<Vec<Side>> {
    let degree = piece.len().checked_sub(1)?;
    let mut sums = vec![Ivl::from(0.0); 2 * degree + 1];
    for (i, (p, w)) in piece.iter().enumerate() {
        if !w.is_positive() {
            return None;
        }
        let c = Ivl::from(binomial(degree, i)?);
        let own = p.iter().fold(Ivl::from(0.0), |s, x| s + x.square());
        *sums.get_mut(2 * i)? = *sums.get(2 * i)? + c * c * (own - reach * w.square());
        for (j, (q, v)) in piece.iter().enumerate().skip(i + 1) {
            let both = p
                .iter()
                .zip(q)
                .fold(Ivl::from(0.0), |s, (&x, &y)| s + x * y);
            let c = Ivl::from(2.0) * c * Ivl::from(binomial(degree, j)?);
            *sums.get_mut(i + j)? = *sums.get(i + j)? + c * (both - reach * *w * *v);
        }
    }
    let side = |s: Ivl| {
        if s.lo > 0.0 {
            Side::Out
        } else if s.hi < 0.0 {
            Side::In
        } else {
            Side::Unproved
        }
    };
    Some(sums.into_iter().map(side).collect())
}

/// The most changes of sign `signs` can have, each unproved one taken either way.
fn changes(signs: &[Side]) -> usize {
    // the most so far, for a run of signs that ends below 0 and for one that ends above
    let mut most = [Some(0), Some(0)];
    for s in signs {
        let [below, above] = most;
        let to = |same: Option<usize>, other: Option<usize>| same.max(other.map(|n| n + 1));
        most = [
            to(below, above).filter(|_| *s != Side::Out),
            to(above, below).filter(|_| *s != Side::In),
        ];
    }
    let [below, above] = most;
    // the start is not a change: it was counted from whichever side is not the first sign's
    below.max(above).map_or(0, |n| n.saturating_sub(1))
}

/// The two halves of `piece`, by de Casteljau's algorithm.
fn halves(mut piece: Piece) -> (Piece, Piece) {
    let half = Ivl::from(0.5);
    let mut low = Vec::with_capacity(piece.len());
    let mut high = Vec::with_capacity(piece.len());
    while let (Some(&first), Some(&last)) = (piece.first(), piece.last()) {
        low.push(first);
        high.push(last);
        piece = piece
            .iter()
            .zip(piece.iter().skip(1))
            .map(|((p, w), (q, v))| {
                let mut mid = *p;
                for (x, y) in mid.iter_mut().zip(q) {
                    *x = half * (*x + *y);
                }
                (mid, half * (*w + *v))
            })
            .collect();
    }
    high.reverse();
    (low, high)
}

/// Whether the first and the last point of `n` are exactly one point: clamped, and the stored
/// numerators over their weights the same number, `H w' = H' w` compared exactly.
fn shut_exactly(n: &NurbsCurve<3>) -> bool {
    if !n.knot_vector().is_clamped() {
        return false;
    }
    match (n.weighted_points(), n.weights()) {
        (Some([h, .., k]), Some([w, .., v])) => {
            h.iter().zip(k).all(|(&a, &b)| same_product(a, *v, b, *w))
        }
        (None, None) => matches!(n.points(), [h, .., k] if h == k),
        _ => false,
    }
}

/// Whether `a v` and `b w` are shown to be the same number. A product and its rounding are
/// exact only clear of underflow and overflow, so past those only two zeros are shown the same.
fn same_product(a: f64, v: f64, b: f64, w: f64) -> bool {
    if a == 0.0 || b == 0.0 {
        return a == b;
    }
    let (left, right) = (two_prod(a, v), two_prod(b, w));
    left == right && left.0.abs() > 1e-250 && left.0.is_finite()
}

/// Two readings of one place; `None` where they contradict each other.
fn same_place(a: Side, b: Side) -> Option<Side> {
    match (a, b) {
        (Side::Unproved, s) | (s, Side::Unproved) => Some(s),
        _ => (a == b).then_some(a),
    }
}

/// Takes `first`, the sign at a piece's start, to the joint the last piece ended at, or opens
/// `joints` with it. `false` where the two contradict each other.
fn meet(joints: &mut Vec<Side>, first: Side) -> bool {
    let Some(last) = joints.last_mut() else {
        joints.push(first);
        return true;
    };
    same_place(*last, first).map(|s| *last = s).is_some()
}

/// Whether the joints of a loop, in order and the last followed by the first, go in once and out
/// once, each unproved one alone between one in and one out.
fn one_run(joints: &[Side]) -> bool {
    let after = |k: usize| joints.iter().cycle().skip(k + 1);
    let mut crossings = 0;
    for (k, &s) in joints.iter().enumerate() {
        if s == Side::Unproved {
            continue;
        }
        let mut next = after(k);
        let Some(&then) = next.next() else {
            return false;
        };
        if then == Side::Unproved {
            // on the crossing, or not known
            if next.next().is_none_or(|&t| t == Side::Unproved || t == s) {
                return false;
            }
            crossings += 1;
        } else if then != s {
            crossings += 1;
        }
    }
    crossings == 2
}
